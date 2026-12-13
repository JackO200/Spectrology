"""Spectrology's loopback-only web host and small local raster job service.

The browser continues to run compact PLSR sessions locally. This optional
standard-library HTTP service hosts the same pages and exposes a tiny job API
for large GDAL/Rasterio work, so hyperspectral files can be processed in
bounded windows without Pyodide or a remote server. The service binds only to
127.0.0.1 and keeps uploads/results in a temporary directory removed at exit.

Start it with ``python local/spectrology_local.py --open`` or the included desktop
launcher. Directly opening index.html cannot start a Python process: browsers
intentionally prevent web pages from launching arbitrary local programs.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import uuid
import webbrowser
import zipfile
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path, PurePosixPath
from urllib.parse import parse_qs, quote, unquote, urlparse


ROOT = Path(__file__).resolve().parent.parent
HOST = "127.0.0.1"
PORT = 8765
UPLOAD_CHUNK_BYTES = 4 * 1024 * 1024
ACTIVE_UPLOADS: dict[str, dict] = {}
JOBS: dict[str, dict] = {}
MAPS: dict[str, dict] = {}
TRAIT_FILES: dict[str, dict] = {}
CUSTOM_JOBS: dict[str, dict] = {}
STATE_LOCK = threading.Lock()
JOB_SEMAPHORE = threading.Semaphore(1)
WORK_DIR = Path(tempfile.mkdtemp(prefix="spectrology-local-"))
CUSTOM_BUNDLE_LIMIT = 512 * 1024 * 1024
CUSTOM_SCRIPT_LIMIT = 1 * 1024 * 1024
CUSTOM_OUTPUT_LIMIT = 1024 * 1024 * 1024
CUSTOM_TIMEOUT_SECONDS = 30 * 60


def rasterio_info() -> dict:
    """Report optional local geospatial capabilities without importing on app start."""
    try:
        import rasterio
        return {"available": True, "version": rasterio.__version__, "gdal": rasterio.__gdal_version__}
    except Exception as exc:
        return {"available": False, "install": "python -m pip install -r geospatial/requirements.txt",
                "message": str(exc)}


def load_preparer():
    """Import the optional Rasterio helper only when a geospatial endpoint is used."""
    module_path = ROOT / "geospatial" / "prepare_hdf5.py"
    spec = importlib.util.spec_from_file_location("spectrology_prepare_hdf5", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError("The Rasterio preparation module could not be found.")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def load_mapper():
    """Import the optional windowed PLSR raster mapper only when needed."""
    module_path = ROOT / "geospatial" / "predict_raster.py"
    spec = importlib.util.spec_from_file_location("spectrology_predict_raster", module_path)
    if spec is None or spec.loader is None:
        raise RuntimeError("The local raster prediction module could not be found.")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def safe_filename(value: str, default: str = "scene") -> str:
    """Discard directory components and characters unsafe for a local output path."""
    name = Path(unquote(value)).name
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("._")
    return name or default


def json_bytes(value) -> bytes:
    """Serialize metadata while making GDAL/numpy scalar values JSON-safe."""
    return json.dumps(value, default=lambda item: item.item() if hasattr(item, "item") else str(item),
                      allow_nan=False).encode("utf-8")


def load_ace_reference(path: Path, class_column: str) -> dict:
    """Read a labeled reference table from disk without putting its rows in an API JSON body."""
    with path.open("r", encoding="utf-8-sig", newline="") as source:
        first_line = source.readline()
        if not first_line:
            raise ValueError("The reference table is empty.")
        delimiter = "\t" if "\t" in first_line else ","
        source.seek(0)
        reader = csv.reader(source, delimiter=delimiter)
        headers = [value.strip() for value in next(reader, [])]
        if len(headers) < 3 or len(set(headers)) != len(headers):
            raise ValueError("Reference table needs unique class and spectral column headers.")
        try:
            label_index = headers.index(class_column)
        except ValueError as exc:
            raise ValueError("The selected class column is not in the uploaded reference table.") from exc
        band_columns = []
        for index, header in enumerate(headers):
            if index == label_index:
                continue
            match = re.search(r"(?:(?:wave(?:length)?|wl|x)[_\s:-]*)?([+-]?(?:\d+(?:\.\d*)?|\.\d+))\s*(nm|nanometers?|um|µm|micrometers?)?", header, re.IGNORECASE)
            if match:
                band_columns.append((index, header, float(match.group(1))))
        if len(band_columns) < 2:
            raise ValueError("No numeric wavelength or band columns were found in the reference table.")
        labels, spectra = [], []
        valid_bands = [True] * len(band_columns)
        for row_number, row in enumerate(reader, start=2):
            if not row or all(not value.strip() for value in row):
                continue
            if len(row) != len(headers):
                raise ValueError(f"Reference row {row_number} has an inconsistent number of columns.")
            label = row[label_index].strip()
            if not label:
                continue
            values = []
            for band_index, (column_index, _, _) in enumerate(band_columns):
                try:
                    value = float(row[column_index])
                    if value != value or abs(value) == float("inf"):
                        raise ValueError
                except ValueError:
                    valid_bands[band_index] = False
                    value = 0.0
                values.append(value)
            labels.append(label)
            spectra.append(values)
    keep_bands = [index for index, valid in enumerate(valid_bands) if valid]
    band_columns = [band_columns[index] for index in keep_bands]
    spectra = [[row[index] for index in keep_bands] for row in spectra]
    if len(band_columns) < 2:
        raise ValueError("Fewer than two complete numeric wavelength columns remain in the reference table.")
    return {"labels": labels, "spectra": spectra,
            "wavelengths": [value for _, _, value in band_columns],
            "wavelength_headers": [header for _, header, _ in band_columns]}


class SpectrologyHandler(SimpleHTTPRequestHandler):
    """Serve the static workbench plus local-only JSON, upload, job, and download routes."""

    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(ROOT), **kwargs)

    def send_json(self, value, status=200):
        body = json_bytes(value)
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def read_json(self):
        length = int(self.headers.get("Content-Length", "0"))
        # A saved PLSR model stores one coefficient per spectral band/response.
        if not 0 < length <= 16 * 1024 * 1024:
            raise ValueError("The JSON request must be between 1 byte and 16 MB.")
        return json.loads(self.rfile.read(length))

    def do_GET(self):
        route = urlparse(self.path)
        if route.path.startswith("/api/") and not self.local_request_allowed():
            self.send_json({"error": "Local API requests must come from the Spectrology page on this computer."}, 403)
            return
        if route.path == "/api/health":
            self.send_json({"service": "spectrology-local", "status": "ready", "version": "0.2.0",
                            "rasterio": rasterio_info(), "jobs_supported": True,
                            "custom_analysis_supported": True})
            return
        match = re.fullmatch(r"/api/custom-analysis/jobs/([a-f0-9-]+)", route.path)
        if match:
            self.get_custom_analysis_job(match.group(1))
            return
        match = re.fullmatch(r"/api/custom-analysis/jobs/([a-f0-9-]+)/download", route.path)
        if match:
            self.download_custom_analysis_job(match.group(1))
            return
        match = re.fullmatch(r"/api/geospatial/uploads/([a-f0-9-]+)", route.path)
        if match:
            self.get_upload_metadata(match.group(1), parse_qs(route.query))
            return
        match = re.fullmatch(r"/api/geospatial/jobs/([a-f0-9-]+)", route.path)
        if match:
            with STATE_LOCK:
                job = JOBS.get(match.group(1))
                payload = dict(job) if job else None
            self.send_json(payload or {"error": "Unknown local job ID."}, 200 if payload else 404)
            return
        match = re.fullmatch(r"/api/geospatial/download/([a-f0-9-]+)", route.path)
        if match:
            self.download_job(match.group(1))
            return
        match = re.fullmatch(r"/api/geospatial/maps/([a-f0-9-]+)/preview", route.path)
        if match:
            self.map_preview(match.group(1), parse_qs(route.query))
            return
        match = re.fullmatch(r"/api/geospatial/maps/([a-f0-9-]+)/scene-preview", route.path)
        if match:
            self.map_scene_preview(match.group(1))
            return
        match = re.fullmatch(r"/api/geospatial/maps/([a-f0-9-]+)/pixel", route.path)
        if match:
            self.map_pixel(match.group(1), parse_qs(route.query))
            return
        match = re.fullmatch(r"/api/geospatial/maps/([a-f0-9-]+)", route.path)
        if match:
            self.map_metadata(match.group(1))
            return
        super().do_GET()

    def do_POST(self):
        if not self.local_request_allowed():
            self.send_json({"error": "Local API requests must come from the Spectrology page on this computer."}, 403)
            return
        route = urlparse(self.path)
        if route.path == "/api/geospatial/uploads":
            self.upload_scene()
            return
        if route.path == "/api/geospatial/jobs":
            self.start_job()
            return
        if route.path == "/api/geospatial/map-jobs":
            self.start_map_job()
            return
        if route.path == "/api/geospatial/ace-jobs":
            self.start_ace_job()
            return
        if route.path == "/api/trait-prediction/files":
            self.upload_trait_file()
            return
        if route.path == "/api/trait-prediction/run":
            self.run_trait_prediction()
            return
        if route.path == "/api/custom-analysis/jobs":
            self.start_custom_analysis_job()
            return
        if route.path == "/api/custom-analysis/format":
            self.format_custom_script()
            return
        match = re.fullmatch(r"/api/geospatial/maps/([a-f0-9-]+)/roi", route.path)
        if match:
            self.map_roi(match.group(1))
            return
        self.send_json({"error": "Unknown local API route."}, 404)

    def format_custom_script(self):
        """Format submitted Python source with the bundled Black formatter."""
        try:
            request = self.read_json()
            source = request.get("source") if isinstance(request, dict) else None
            if not isinstance(source, str) or not source.strip():
                raise ValueError("Enter Python code before formatting.")
            if len(source.encode("utf-8")) > CUSTOM_SCRIPT_LIMIT:
                raise ValueError("Python source must be 1 MB or smaller.")
            import black
            try:
                formatted = black.format_file_contents(source, fast=False, mode=black.FileMode())
            except black.NothingChanged:
                formatted = source
            self.send_json({"source": formatted})
        except ValueError as exc:
            self.send_json({"error": str(exc)}, 400)
        except Exception as exc:
            self.send_json({"error": f"Python formatting failed: {exc}"}, 400)

    def local_request_allowed(self) -> bool:
        """Reject cross-site browser requests and suspicious Host headers."""
        host = self.headers.get("Host", "").lower()
        if host not in {f"{HOST}:{PORT}", f"localhost:{PORT}"}:
            return False
        origin = self.headers.get("Origin")
        return origin is None or origin.lower() in {f"http://{HOST}:{PORT}", f"http://localhost:{PORT}"}

    def upload_scene(self):
        """Stream one user-selected local file to temporary disk in bounded chunks."""
        raster = rasterio_info()
        if not raster["available"]:
            self.send_json({"error": "Rasterio is not installed in Spectrology's local environment.",
                            "install": raster["install"]}, 503)
            return
        try:
            remaining = int(self.headers.get("Content-Length", "0"))
            if remaining <= 0:
                raise ValueError("No scene bytes were received.")
            free_bytes = shutil.disk_usage(WORK_DIR).free
            if remaining > free_bytes - min(256 * 1024 * 1024, free_bytes // 10):
                raise ValueError("There is not enough free disk space for a temporary local copy of this scene.")
            filename = safe_filename(self.headers.get("X-Spectrology-Filename", "scene.h5"))
            suffix = Path(filename).suffix[:12]
            if suffix.lower() not in {".h5", ".hdf5", ".nc", ".nc4", ".tif", ".tiff"}:
                raise ValueError("Choose an HDF5, NetCDF, or GeoTIFF scene file.")
            upload_id = str(uuid.uuid4())
            path = WORK_DIR / f"upload-{upload_id}{suffix}"
            with path.open("wb") as target:
                while remaining:
                    chunk = self.rfile.read(min(UPLOAD_CHUNK_BYTES, remaining))
                    if not chunk:
                        raise ValueError("The scene upload ended before all bytes arrived.")
                    target.write(chunk)
                    remaining -= len(chunk)
            try:
                with rasterio_open_root(path) as root:
                    subdatasets = list(root.subdatasets)
                    root_info = raster_dataset_info(root, path)
            except Exception:
                subdatasets, root_info = [], None
            preferred_subdataset = None
            if suffix.lower() in {".h5", ".hdf5"}:
                mapper = load_mapper()
                direct_cube = mapper.TANAGER_SR_SUBDATASET
                if mapper.has_tanager_ortho_cube(path):
                    if direct_cube not in subdatasets:
                        subdatasets.append(direct_cube)
                    preferred_subdataset = subdatasets.index(direct_cube) + 1
            with STATE_LOCK:
                ACTIVE_UPLOADS[upload_id] = {"path": path, "filename": filename,
                                             "subdatasets": subdatasets, "created": time.time()}
            self.send_json({"upload_id": upload_id, "filename": filename,
                            "bytes": path.stat().st_size, "subdatasets": subdatasets,
                            "preferred_subdataset": preferred_subdataset,
                            "root_metadata": root_info,
                            "note": "The Tanager orthorectified reflectance cube is selected directly and read by spatial windows; other HDF5 layers may be masks or ancillary data."}, 201)
        except ValueError as exc:
            self.send_json({"error": str(exc)}, 400)
        except Exception as exc:
            self.send_json({"error": f"Local scene upload failed: {exc}"}, 500)

    def upload_trait_file(self):
        """Stream a local CSV/TSV reference or unknown-spectrum table to disk."""
        try:
            remaining = int(self.headers.get("Content-Length", "0"))
            if remaining <= 0:
                raise ValueError("No table bytes were received.")
            free_bytes = shutil.disk_usage(WORK_DIR).free
            if remaining > free_bytes - min(256 * 1024 * 1024, free_bytes // 10):
                raise ValueError("There is not enough free disk space for this temporary table upload.")
            filename = safe_filename(self.headers.get("X-Spectrology-Filename", "spectra.csv"))
            suffix = Path(filename).suffix.lower()
            if suffix not in {".csv", ".tsv", ".txt"}:
                raise ValueError("Choose a CSV, TSV, or delimited TXT table.")
            upload_id = str(uuid.uuid4())
            path = WORK_DIR / f"trait-{upload_id}{suffix}"
            with path.open("wb") as target:
                while remaining:
                    chunk = self.rfile.read(min(UPLOAD_CHUNK_BYTES, remaining))
                    if not chunk:
                        raise ValueError("The table upload ended before all bytes arrived.")
                    target.write(chunk)
                    remaining -= len(chunk)
            with STATE_LOCK:
                TRAIT_FILES[upload_id] = {"path": path, "filename": filename, "created": time.time()}
            self.send_json({"upload_id": upload_id, "filename": filename, "bytes": path.stat().st_size}, 201)
        except ValueError as exc:
            self.send_json({"error": str(exc)}, 400)
        except Exception as exc:
            self.send_json({"error": f"Local table upload failed: {exc}"}, 500)

    def run_trait_prediction(self):
        """Fit a source-grouped multi-response PLSR model for selected traits."""
        try:
            request = self.read_json()
            reference = TRAIT_FILES.get(str(request.get("reference_upload_id", "")))
            unknown_id = str(request.get("unknown_upload_id", ""))
            unknown = TRAIT_FILES.get(unknown_id) if unknown_id else None
            if not reference or not reference["path"].exists():
                raise ValueError("Upload the labeled GreenHyperSpectra CSV first.")
            wavelength_profile = str(request.get("wavelength_profile", "standard"))
            if unknown and not unknown["path"].exists():
                raise ValueError("The uploaded spectra table expired. Select it again.")
            if not unknown and wavelength_profile != "tanager1":
                raise ValueError("Upload a table of unknown spectra, or choose the Tanager-1 scene profile.")
            predictor_path = ROOT / "local" / "trait_prediction.py"
            spec = importlib.util.spec_from_file_location("spectrology_trait_prediction", predictor_path)
            if spec is None or spec.loader is None:
                raise RuntimeError("The local trait prediction module could not be loaded.")
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            selected_traits = request.get("traits", request.get("trait", ["cab"]))
            if isinstance(selected_traits, str):
                selected_traits = [selected_traits]
            if not isinstance(selected_traits, list) or not selected_traits:
                raise ValueError("Select at least one GreenHyperSpectra trait to estimate.")
            result = module.fit_predict_multi(
                reference["path"], unknown["path"] if unknown else None,
                [str(trait) for trait in selected_traits],
                str(request.get("preprocessing", "vector")),
                request.get("sample_column"),
                wavelength_profile,
            )
            result["reference_filename"] = reference["filename"]
            result["unknown_filename"] = unknown["filename"] if unknown else "Tanager-1 scene profile"
            self.send_json(result)
        except ValueError as exc:
            self.send_json({"error": str(exc)}, 400)
        except Exception as exc:
            self.send_json({"error": f"Local trait prediction failed: {exc}"}, 500)

    def start_custom_analysis_job(self):
        """Receive a run-input ZIP and launch its selected Python pipeline locally."""
        bundle_path = None
        try:
            remaining = int(self.headers.get("Content-Length", "0"))
            if not 0 < remaining <= CUSTOM_BUNDLE_LIMIT:
                raise ValueError("The custom-analysis input bundle must be smaller than 512 MB.")
            free_bytes = shutil.disk_usage(WORK_DIR).free
            if remaining > free_bytes - min(256 * 1024 * 1024, free_bytes // 10):
                raise ValueError("There is not enough free disk space for the custom-analysis input bundle.")
            job_id = str(uuid.uuid4())
            bundle_path = WORK_DIR / f"custom-input-{job_id}.zip"
            with bundle_path.open("wb") as target:
                left = remaining
                while left:
                    chunk = self.rfile.read(min(UPLOAD_CHUNK_BYTES, left))
                    if not chunk:
                        raise ValueError("The custom-analysis upload ended before all bytes arrived.")
                    target.write(chunk)
                    left -= len(chunk)
            job_dir = WORK_DIR / f"custom-job-{job_id}"
            record = {"job_id": job_id, "kind": "custom_analysis", "state": "queued",
                      "stage": "queued", "progress": 0,
                      "message": "Custom pipeline received; waiting for the local Python runtime.",
                      "created": time.time(), "script_name": "spectrology_custom.py",
                      "job_dir": job_dir, "bundle_path": bundle_path}
            with STATE_LOCK:
                CUSTOM_JOBS[job_id] = record
            threading.Thread(target=self.run_custom_analysis_job,
                             args=(job_id, bundle_path, job_dir), daemon=True,
                             name=f"spectrology-custom-{job_id[:8]}").start()
            self.send_json({"job_id": job_id, "state": "queued",
                            "status_url": f"/api/custom-analysis/jobs/{job_id}",
                            "download_url": f"/api/custom-analysis/jobs/{job_id}/download"}, 202)
        except ValueError as exc:
            if bundle_path and bundle_path.exists():
                bundle_path.unlink(missing_ok=True)
            self.send_json({"error": str(exc)}, 400)
        except Exception as exc:
            if bundle_path and bundle_path.exists():
                bundle_path.unlink(missing_ok=True)
            self.send_json({"error": f"Could not start the custom pipeline: {exc}"}, 500)

    @staticmethod
    def _extract_custom_bundle(bundle_path: Path, job_dir: Path) -> tuple[Path, Path]:
        """Extract only the expected script and flat input files, with size/path checks."""
        inputs_dir = job_dir / "inputs"
        output_dir = job_dir / "outputs"
        inputs_dir.mkdir(parents=True, exist_ok=False)
        output_dir.mkdir(parents=True, exist_ok=True)
        script_path = job_dir / "spectrology_custom.py"
        required_inputs = {"run_manifest.json", "matched_raw_spectra.csv", "matched_responses.csv",
                          "nested_validation_predictions.csv"}
        seen: set[str] = set()
        total_size = 0
        script_seen = False
        with zipfile.ZipFile(bundle_path, "r") as archive:
            members = archive.infolist()
            if not 5 <= len(members) <= 64:
                raise ValueError("The bundle must contain one Python script and the expected PLSR inputs.")
            for member in members:
                if member.is_dir():
                    raise ValueError("Directory entries are not accepted in a custom-analysis bundle.")
                relative = PurePosixPath(member.filename)
                if relative.is_absolute() or ".." in relative.parts or len(relative.parts) not in {1, 2}:
                    raise ValueError("The bundle contains an unsafe path.")
                if member.filename in seen:
                    raise ValueError("The bundle contains duplicate file names.")
                seen.add(member.filename)
                if member.file_size > 256 * 1024 * 1024:
                    raise ValueError(f"Bundle file {member.filename} is larger than 256 MB.")
                total_size += member.file_size
                if total_size > CUSTOM_BUNDLE_LIMIT:
                    raise ValueError("The expanded custom-analysis input bundle exceeds 512 MB.")
                if member.file_size and member.compress_size == 0:
                    raise ValueError("The bundle contains an invalid compressed-size declaration.")
                if member.compress_size and member.file_size / member.compress_size > 1000:
                    raise ValueError("The bundle has an unusually high compression ratio and was rejected.")

                if relative.parts == ("spectrology_custom.py",):
                    if member.file_size > CUSTOM_SCRIPT_LIMIT:
                        raise ValueError("The custom Python script exceeds the 1 MB limit.")
                    target_path = script_path
                    script_seen = True
                elif len(relative.parts) == 2 and relative.parts[0] == "inputs":
                    filename = safe_filename(relative.parts[1], "input")
                    if filename != relative.parts[1]:
                        raise ValueError("An input file name contains unsupported path characters.")
                    target_path = inputs_dir / filename
                else:
                    raise ValueError("The bundle may contain only spectrology_custom.py and flat files under inputs/.")

                with archive.open(member, "r") as source, target_path.open("wb") as target:
                    shutil.copyfileobj(source, target, length=UPLOAD_CHUNK_BYTES)
        if not script_seen:
            raise ValueError("The bundle is missing spectrology_custom.py.")
        missing = required_inputs - {PurePosixPath(name).name for name in seen if name.startswith("inputs/")}
        if missing:
            raise ValueError("The bundle is missing required PLSR input files: " + ", ".join(sorted(missing)))
        return script_path, inputs_dir

    @staticmethod
    def _custom_output_files(output_dir: Path) -> list[dict]:
        """List ordinary output files without following links or exposing full paths."""
        files = []
        total_size = 0
        for path in sorted(output_dir.rglob("*")):
            if path.is_symlink():
                raise ValueError("Custom output contains a symbolic link; remove it and run again.")
            if not path.is_file():
                continue
            relative = path.relative_to(output_dir).as_posix()
            if relative.startswith("../") or Path(relative).is_absolute():
                raise ValueError("Custom output contains an unsafe path.")
            total_size += path.stat().st_size
            if total_size > CUSTOM_OUTPUT_LIMIT:
                raise ValueError("Custom pipeline outputs exceed the 1 GB download limit.")
            files.append({"name": relative, "path": path, "bytes": path.stat().st_size})
        if not files:
            raise ValueError("The pipeline completed without creating any files in context['output_dir'].")
        return files

    def run_custom_analysis_job(self, job_id: str, bundle_path: Path, job_dir: Path):
        """Run researcher code in a separate local Python process and package its outputs."""
        acquired = False
        try:
            with STATE_LOCK:
                CUSTOM_JOBS[job_id].update(stage="waiting_for_slot",
                                           message="Waiting for other local raster or custom jobs to finish.")
            JOB_SEMAPHORE.acquire()
            acquired = True
            with STATE_LOCK:
                CUSTOM_JOBS[job_id].update(state="running", stage="preparing_inputs", progress=5,
                                           message="Preparing the PLSR run files for the custom script.")
            job_dir.mkdir(parents=True, exist_ok=False)
            script_path, inputs_dir = self._extract_custom_bundle(bundle_path, job_dir)
            output_dir = job_dir / "outputs"
            logs_path = job_dir / "custom_run.log"
            with STATE_LOCK:
                CUSTOM_JOBS[job_id].update(stage="running_script", progress=15,
                                           message="Running spectrology_custom.py in Spectrology Local's Python environment.")
            runner = ROOT / "custom-analysis" / "runner.py"
            environment = {key: value for key, value in os.environ.items()
                           if key.upper() in {"PATH", "SYSTEMROOT", "WINDIR", "TEMP", "TMP", "TMPDIR"}}
            environment["PYTHONIOENCODING"] = "utf-8"
            with logs_path.open("w", encoding="utf-8", errors="replace") as log_file:
                completed = subprocess.run(
                    [sys.executable, "-I", str(runner), str(script_path), str(inputs_dir), str(output_dir)],
                    cwd=job_dir, env=environment, stdout=log_file, stderr=subprocess.STDOUT,
                    timeout=CUSTOM_TIMEOUT_SECONDS, check=False,
                )
            if completed.returncode != 0:
                log_tail = logs_path.read_text(encoding="utf-8", errors="replace")[-24_000:]
                raise RuntimeError(f"Custom script exited with status {completed.returncode}.\n{log_tail}")

            output_files = self._custom_output_files(output_dir)
            summary_path = output_dir / "custom_result.json"
            try:
                summary = json.loads(summary_path.read_text(encoding="utf-8")) if summary_path.exists() else {}
            except (OSError, json.JSONDecodeError):
                summary = {"note": "The script returned a summary that could not be read as JSON."}
            archive_path = job_dir / "spectrology_custom_outputs.zip"
            with zipfile.ZipFile(archive_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as archive:
                for item in output_files:
                    archive.write(item["path"], arcname=item["name"])
                if logs_path.exists():
                    archive.write(logs_path, arcname="custom_run.log")
            with STATE_LOCK:
                CUSTOM_JOBS[job_id].update(state="complete", stage="complete", progress=100,
                                           message=f"Custom pipeline completed and created {len(output_files)} output file(s).",
                                           summary=summary, outputs=[{"name": item["name"], "bytes": item["bytes"]}
                                                                     for item in output_files],
                                           download_path=archive_path)
        except subprocess.TimeoutExpired:
            with STATE_LOCK:
                CUSTOM_JOBS[job_id].update(state="failed", stage="timed_out", progress=100,
                                           message=f"The custom pipeline exceeded the {CUSTOM_TIMEOUT_SECONDS // 60}-minute time limit.")
        except Exception as exc:
            with STATE_LOCK:
                CUSTOM_JOBS[job_id].update(state="failed", stage="failed", progress=100,
                                           message=str(exc), error=str(exc))
        finally:
            bundle_path.unlink(missing_ok=True)
            if acquired:
                JOB_SEMAPHORE.release()

    @staticmethod
    def _public_custom_job(record: dict) -> dict:
        """Return only status, safe summary, and relative output names to the UI."""
        return {key: record[key] for key in ("job_id", "kind", "state", "stage", "progress",
                                             "message", "created", "script_name", "summary", "outputs")
                if key in record}

    def get_custom_analysis_job(self, job_id: str):
        with STATE_LOCK:
            record = CUSTOM_JOBS.get(job_id)
            payload = self._public_custom_job(record) if record else None
        self.send_json(payload or {"error": "Unknown custom-analysis job ID."}, 200 if payload else 404)

    def download_custom_analysis_job(self, job_id: str):
        with STATE_LOCK:
            record = CUSTOM_JOBS.get(job_id)
            archive_path = record.get("download_path") if record and record.get("state") == "complete" else None
        if not archive_path or not archive_path.exists():
            self.send_json({"error": "Custom outputs are not ready or this local session has expired."}, 404)
            return
        self.send_response(200)
        self.send_header("Content-Type", "application/zip")
        self.send_header("Content-Length", str(archive_path.stat().st_size))
        self.send_header("Content-Disposition", 'attachment; filename="spectrology_custom_analysis_outputs.zip"')
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        with archive_path.open("rb") as source:
            shutil.copyfileobj(source, self.wfile, length=UPLOAD_CHUNK_BYTES)

    def get_upload_metadata(self, upload_id: str, query: dict):
        """Inspect the chosen image subdataset without reading raster pixels."""
        upload = ACTIVE_UPLOADS.get(upload_id)
        if not upload or not upload["path"].exists():
            self.send_json({"error": "This temporary upload expired. Select the source file again."}, 404)
            return
        try:
            rasterio = import_rasterio()
            index = int(query.get("subdataset", ["0"])[0])
            if index < 0 or index > len(upload["subdatasets"]):
                raise ValueError(f"Choose a subdataset from 1 to {len(upload['subdatasets'])}, or 0 for the root raster.")
            target = upload["subdatasets"][index - 1] if index else upload["path"]
            if target == load_mapper().TANAGER_SR_SUBDATASET:
                mapper = load_mapper()
                with mapper.open_raster_source(upload["path"], target) as src:
                    info = mapper.inspect_source(src, upload["path"])
            else:
                with rasterio.open(target) as src:
                    info = raster_dataset_info(src, upload["path"])
            self.send_json({"upload_id": upload_id, "filename": upload["filename"],
                            "subdataset": index, "metadata": info})
        except Exception as exc:
            self.send_json({"error": f"Could not inspect that subdataset: {exc}"}, 400)

    def start_job(self):
        """Validate an explicit crop/resampling request and queue it as a local job."""
        try:
            request = self.read_json()
            upload_id = str(request.get("upload_id", ""))
            upload = ACTIVE_UPLOADS.get(upload_id)
            if not upload:
                raise ValueError("The selected source is no longer available. Upload it again.")
            index = int(request.get("subdataset", 0))
            if index < 0 or index > len(upload["subdatasets"]):
                raise ValueError("The selected subdataset number is not available in this file.")
            output_name = safe_filename(request.get("output_name", "spectrology_prepared_scene.tif"), "scene.tif")
            if Path(output_name).suffix.lower() not in {".tif", ".tiff"}:
                output_name += ".tif"
            job_id = str(uuid.uuid4())
            output_path = WORK_DIR / f"output-{job_id}.tif"
            job = {"job_id": job_id, "stage": "queued", "state": "queued", "progress": 0,
                   "message": "Validated local raster job; waiting for a processing slot.",
                   "filename": output_name, "created": time.time()}
            with STATE_LOCK:
                JOBS[job_id] = job
            threading.Thread(target=self.run_job, args=(job_id, upload, index, request, output_path),
                             daemon=True, name=f"spectrology-raster-{job_id[:8]}").start()
            self.send_json({"job_id": job_id, "state": "queued", "message": job["message"]}, 202)
        except (ValueError, TypeError, json.JSONDecodeError) as exc:
            self.send_json({"error": str(exc)}, 400)

    def start_ace_job(self):
        """Queue local pairwise ACE scene classification from labeled reference spectra."""
        try:
            request = self.read_json()
            upload = ACTIVE_UPLOADS.get(str(request.get("upload_id", "")))
            if not upload:
                raise ValueError("The selected scene upload expired. Select it again.")
            reference = TRAIT_FILES.get(str(request.get("reference_upload_id", "")))
            if not reference:
                raise ValueError("The reference table upload expired. Select the CSV file again.")
            index = int(request.get("subdataset", 0))
            if index < 0 or index > len(upload["subdatasets"]):
                raise ValueError("The selected raster subdataset is not available.")
            reference_data = load_ace_reference(reference["path"], str(request.get("class_column", "")))
            labels = reference_data["labels"]
            spectra = reference_data["spectra"]
            wavelengths = reference_data["wavelengths"]
            if len(labels) != len(spectra) or len(labels) < 2:
                raise ValueError("Provide at least two labeled reference spectra.")
            classes = sorted(set(str(value) for value in labels))
            if len(classes) < 2 or len(classes) > 32:
                raise ValueError("ACE classification needs 2–32 reference classes.")
            if len(wavelengths) < 2:
                raise ValueError("Reference spectra need at least two wavelength/band columns.")
            if any(len(row) != len(wavelengths) for row in spectra):
                raise ValueError("Every reference spectrum must have values for all spectral columns.")
            model = {"labels": [str(value) for value in labels], "spectra": spectra,
                     "wavelengths": wavelengths, "classes": classes}
            request["wavelength_headers"] = reference_data["wavelength_headers"]
            job_id = str(uuid.uuid4())
            output_path = WORK_DIR / f"classification-{job_id}.tif"
            with STATE_LOCK:
                JOBS[job_id] = {"job_id": job_id, "kind": "ace_classification", "state": "queued", "stage": "queued", "progress": 0, "message": "ACE references validated; waiting for a processing slot.", "filename": safe_filename(request.get("output_name", "spectrology_ace_classes.tif")), "created": time.time()}
            threading.Thread(target=self.run_ace_job, args=(job_id, upload, index, request, model, output_path), daemon=True, name=f"spectrology-ace-{job_id[:8]}").start()
            self.send_json({"job_id": job_id, "state": "queued", "message": "ACE classification queued."}, 202)
        except (ValueError, TypeError, json.JSONDecodeError) as exc:
            self.send_json({"error": str(exc)}, 400)

    @staticmethod
    def run_ace_job(job_id, upload, subdataset_index, request, model, output_path):
        JOB_SEMAPHORE.acquire()
        try:
            import numpy as np
            import rasterio
            from rasterio.windows import Window
            mapper = load_mapper()
            target = upload["subdatasets"][subdataset_index - 1] if subdataset_index else None
            with mapper.open_raster_source(upload["path"], target) as source:
                metadata = mapper.inspect_source(source, upload["path"])
                if not metadata["georeferenced"]:
                    raise ValueError(metadata["georeferencing_note"])
                scene_waves = metadata.get("wavelengths")
                ref_waves = model["wavelengths"]
                refs = np.asarray(model["spectra"], dtype=np.float64)
                if scene_waves and len(scene_waves) == source.count:
                    scene_axis = np.asarray(scene_waves, dtype=np.float64)
                    ref_axis = np.asarray(ref_waves, dtype=np.float64)
                    ref_headers = [str(value).lower() for value in request.get("wavelength_headers", [])]
                    ref_unit = "um" if any(("um" in value or "µm" in value or "micron" in value) for value in ref_headers) else "nm"
                    scene_unit = metadata.get("wavelength_unit") or "nm"
                    scene_nm = np.asarray(mapper._to_nm(scene_axis.tolist(), scene_unit), dtype=float)
                    ref_nm = np.asarray(mapper._to_nm(ref_axis.tolist(), ref_unit), dtype=float)
                    if request.get("allow_partial_range", True):
                        lo, hi = max(float(scene_nm.min()), float(ref_nm.min())), min(float(scene_nm.max()), float(ref_nm.max()))
                        if not lo < hi: raise ValueError("Reference and scene wavelength ranges do not overlap.")
                        keep = np.flatnonzero((scene_nm >= lo) & (scene_nm <= hi))
                        if len(keep) < 2: raise ValueError("The shared wavelength range contains fewer than two scene bands.")
                        indexes = (keep + 1).tolist()
                        refs = np.vstack([np.interp(scene_nm[keep], ref_nm[np.argsort(ref_nm)], row[np.argsort(ref_nm)]) for row in refs])
                        scene_waves = scene_nm[keep].tolist()
                    else:
                        if len(scene_nm) != len(ref_nm) or not np.allclose(scene_nm, ref_nm, rtol=0.002, atol=0.1):
                            raise ValueError("Wavelength grids differ. Enable shared-range matching or use exact matching references.")
                        indexes = list(range(1, source.count + 1))
                elif source.count == len(ref_waves) and request.get("confirm_band_order"):
                    indexes = list(range(1, source.count + 1))
                else:
                    raise ValueError("Scene wavelength metadata are unavailable or incompatible. Confirm exact band count and order to continue.")
                if not np.isfinite(refs).all(): raise ValueError("Reference spectra contain missing or non-finite values.")
                if not np.isfinite(refs).all(): raise ValueError("Reference spectra contain missing or non-finite values.")
                classes = model["classes"]
                # Pairwise ACE target signatures use the difference between class means;
                # covariance is regularized for numerical stability.
                means = {c: refs[np.array(model["labels"]) == c].mean(axis=0) for c in classes}
                background = refs - refs.mean(axis=0)
                cov = np.cov(background, rowvar=False) if len(refs) > 2 else np.eye(refs.shape[1])
                cov = np.atleast_2d(cov) + np.eye(refs.shape[1]) * max(float(np.trace(np.atleast_2d(cov))) / max(1, refs.shape[1]) * 1e-5, 1e-8)
                inv = np.linalg.pinv(cov)
                pairs = []
                for i, a in enumerate(classes):
                    for b in classes[i+1:]:
                        target_sig = means[a] - means[b]
                        denom = float(target_sig @ inv @ target_sig)
                        pairs.append((a, b, target_sig, denom))
                profile = source.profile.copy(); profile.update(driver="GTiff", count=2, dtype="float32", nodata=-9999.0, compress="deflate", tiled=True, BIGTIFF="IF_SAFER")
                tilew, tileh = min(256, source.width), min(128, source.height)
                total = ((source.width+tilew-1)//tilew)*((source.height+tileh-1)//tileh); done=0
                with rasterio.open(output_path, "w", **profile) as dst:
                    dst.set_band_description(1, "Predicted class ID"); dst.set_band_description(2, "Putative confidence (%)")
                    dst.update_tags(CANOPY_METHOD="Pairwise adaptive cosine estimator (ACE)", CANOPY_CLASSES=json.dumps({str(i+1): c for i,c in enumerate(classes)}), CANOPY_CONFIDENCE="Relative winner-vs-runner-up ACE margin; not a calibrated probability")
                    for top in range(0, source.height, tileh):
                        for left in range(0, source.width, tilew):
                            hh=min(tileh,source.height-top); ww=min(tilew,source.width-left); win=Window(left,top,ww,hh)
                            cube=source.read(indexes,window=win,masked=False); X=np.moveaxis(cube,0,-1).reshape(-1,len(indexes)).astype(np.float64)
                            valid=np.isfinite(X).all(axis=1)
                            if source.nodata is not None: valid &= ~(X==source.nodata).any(axis=1)
                            out=np.full((len(X),2),-9999,dtype=np.float32)
                            if valid.any():
                                centered=X[valid]-refs.mean(axis=0); scores=np.zeros((len(centered),len(classes)),dtype=np.float64)
                                for a,b,t,d in pairs:
                                    numerator=centered @ inv @ t
                                    denominator=np.sqrt(np.maximum((centered @ inv * centered).sum(axis=1)*d,1e-20))
                                    ace=np.clip(numerator/denominator,-1,1)
                                    ai,bi=classes.index(a),classes.index(b); scores[:,ai]+=ace; scores[:,bi]-=ace
                                order=np.argsort(scores,axis=1); winclass=order[:,-1]; topv=scores[np.arange(len(scores)),winclass]; runner=scores[np.arange(len(scores)),order[:,-2]]
                                margin=np.maximum(0,(topv-runner)/(np.abs(topv)+1e-12))*100
                                pos=np.flatnonzero(valid); out[pos,0]=winclass+1; out[pos,1]=np.clip(margin,0,100)
                            dst.write(out.reshape(hh,ww,2).transpose(2,0,1),window=win); done+=1
                            with STATE_LOCK: JOBS[job_id].update(state="running",stage="classifying",progress=round(done/total*100),message=f"Classified {done:,} of {total:,} raster windows with ACE.")
            with STATE_LOCK:
                JOBS[job_id].update(state="complete",stage="complete",progress=100,message="ACE class and putative confidence GeoTIFF is ready.",output_path=output_path,download_url=f"/api/geospatial/download/{job_id}",summary={"classes":classes,"width":source.width,"height":source.height,"crs":metadata["crs"]})
        except Exception as exc:
            output_path.unlink(missing_ok=True)
            with STATE_LOCK: JOBS[job_id].update(state="failed",stage="failed",message=str(exc),error=str(exc))
        finally: JOB_SEMAPHORE.release()

    def start_map_job(self):
        """Validate a saved model and queue native-resolution full-scene prediction."""
        try:
            request = self.read_json()
            upload_id = str(request.get("upload_id", ""))
            upload = ACTIVE_UPLOADS.get(upload_id)
            if not upload:
                raise ValueError("The selected scene upload expired. Select the scene file again.")
            index = int(request.get("subdataset", 0))
            if index < 0 or index > len(upload["subdatasets"]):
                raise ValueError("The selected raster subdataset is not available.")
            model = request.get("model")
            if not isinstance(model, dict):
                raise ValueError("Choose a Spectrology mapping-model JSON file.")
            mapper = load_mapper()
            mapper.validate_model(model)
            raw_response_indices = request.get("response_indices")
            if raw_response_indices is None:
                raw_response_indices = [request.get("response_index", 0)]
            if not isinstance(raw_response_indices, list) or not raw_response_indices:
                raise ValueError("Select at least one trait response to map.")
            response_indices = list(dict.fromkeys(int(value) for value in raw_response_indices))
            if any(not 0 <= value < len(model["response_names"]) for value in response_indices):
                raise ValueError("One or more selected traits are not contained in the saved model.")
            output_name = safe_filename(request.get("output_name", "spectrology_trait_predictions.tif"), "spectrology_trait_predictions.tif")
            if Path(output_name).suffix.lower() not in {".tif", ".tiff"}:
                output_name += ".tif"
            job_id = str(uuid.uuid4())
            output_path = WORK_DIR / f"prediction-{job_id}.tif"
            job = {"job_id": job_id, "kind": "mapping", "stage": "queued", "state": "queued", "progress": 0,
                   "message": f"Model and scene validated for {len(response_indices)} trait layer(s); waiting for a processing slot.",
                   "response_indices": response_indices,
                   "filename": output_name, "created": time.time()}
            with STATE_LOCK:
                JOBS[job_id] = job
            threading.Thread(target=self.run_map_job, args=(job_id, upload, index, request, output_path),
                             daemon=True, name=f"spectrology-map-{job_id[:8]}").start()
            self.send_json({"job_id": job_id, "state": "queued", "message": job["message"]}, 202)
        except (ValueError, TypeError, json.JSONDecodeError) as exc:
            self.send_json({"error": str(exc)}, 400)

    @staticmethod
    def run_map_job(job_id: str, upload: dict, subdataset_index: int, request: dict, output_path: Path):
        """Run a full-resolution map in bounded raster windows and register its inspector session."""
        JOB_SEMAPHORE.acquire()
        try:
            mapper = load_mapper()
            dataset_name = upload["subdatasets"][subdataset_index - 1] if subdataset_index else None
            model = request["model"]
            response_indices = request["response_indices"]
            with STATE_LOCK:
                JOBS[job_id].update(state="running", stage="predicting_native_grid", progress=0,
                                    message=f"Predicting {len(response_indices)} trait layer(s) over the native-resolution scene in bounded windows.")
            def update_progress(done, total):
                with STATE_LOCK:
                    JOBS[job_id].update(progress=round(done / max(total, 1) * 100),
                                        message=f"Mapped {done:,} of {total:,} raster windows for {len(response_indices)} trait layer(s) at full source resolution.")
            summary = mapper.predict_to_geotiff(
                upload["path"], dataset_name, output_path, model, response_indices,
                bool(request.get("confirm_band_order")),
                float(request.get("value_scale", 1.0)), float(request.get("value_offset", 0.0)),
                update_progress, bool(request.get("allow_partial_spectral_range")),
            )
            map_id = job_id
            map_record = {"map_id": map_id, "path": output_path, "source_path": upload["path"],
                          "source_filename": upload["filename"], "source_dataset": dataset_name,
                          "source_indexes": summary["selected_bands_1_based"], "model": model,
                          "response_indices": response_indices, "response_index": response_indices[0],
                          "value_scale": float(request.get("value_scale", 1.0)),
                          "value_offset": float(request.get("value_offset", 0.0)),
                          "summary": summary, "filename": safe_filename(request.get("output_name", "spectrology_trait_prediction.tif"))}
            with STATE_LOCK:
                MAPS[map_id] = map_record
                JOBS[job_id].update(state="complete", stage="complete", progress=100,
                                    message=f"Full-resolution {len(response_indices)}-trait GeoTIFF is ready. Open the map inspector to explore trait layers, pixels, and ROIs.",
                                    summary=summary, output_path=output_path,
                                    download_url=f"/api/geospatial/download/{job_id}",
                                    map_url=f"/api/geospatial/maps/{map_id}")
        except Exception as exc:
            output_path.unlink(missing_ok=True)
            with STATE_LOCK:
                JOBS[job_id].update(state="failed", stage="failed", message=str(exc), error=str(exc))
        finally:
            JOB_SEMAPHORE.release()

    def map_metadata(self, map_id: str):
        with STATE_LOCK:
            record = MAPS.get(map_id)
        if not record or not record["path"].exists():
            self.send_json({"error": "This map session has expired. Run the local mapping workflow again."}, 404)
            return
        self.send_json({"map_id": map_id, "filename": record["filename"],
                        "source_filename": record["source_filename"], "summary": record["summary"],
                        "model": {"format": record["model"].get("format"),
                                  "created_at": record["model"].get("created_at"),
                                  "selected_components": record["model"].get("selected_components"),
                                  "preprocessing": record["model"].get("preprocessing"),
                                  "training": record["model"].get("training")},
                        "download_url": f"/api/geospatial/download/{map_id}",
                        "preview_url": f"/api/geospatial/maps/{map_id}/preview",
                        "scene_preview_url": f"/api/geospatial/maps/{map_id}/scene-preview"})

    def map_preview(self, map_id: str, query: dict):
        with STATE_LOCK:
            record = MAPS.get(map_id)
        if not record or not record["path"].exists():
            self.send_json({"error": "This map session has expired."}, 404)
            return
        try:
            if query.get("layer", [""])[0] == "applicability":
                if not record["summary"].get("applicability", {}).get("available"):
                    raise ValueError(record["summary"].get("applicability", {}).get("note", "Applicability layer is unavailable."))
                output_band = len(record.get("response_indices", [record["response_index"]])) + 1
            else:
                response_index = int(query.get("response_index", [record["response_index"]])[0])
                if response_index not in record.get("response_indices", [record["response_index"]]):
                    raise ValueError("The selected trait layer is not included in this output map.")
                output_band = record.get("response_indices", [record["response_index"]]).index(response_index) + 1
            values, metadata = load_mapper().preview_values(record["path"], band_index=output_band)
            payload = values.astype("<f4", copy=False).tobytes()
            self.send_response(200)
            self.send_header("Content-Type", "application/octet-stream")
            self.send_header("Content-Length", str(len(payload)))
            self.send_header("Cache-Control", "no-store")
            for key, value in metadata.items():
                self.send_header("X-Spectrology-" + key.replace("_", "-"), str(value))
            self.end_headers()
            self.wfile.write(payload)
        except Exception as exc:
            self.send_json({"error": f"Could not build the display preview: {exc}"}, 500)

    def map_scene_preview(self, map_id: str):
        """Return a downsampled false-color view of the original spectral scene."""
        with STATE_LOCK:
            record = MAPS.get(map_id)
        if not record or not record["source_path"].exists():
            self.send_json({"error": "This source-scene session has expired."}, 404)
            return
        try:
            rgba, metadata = load_mapper().preview_scene(record["source_path"], record["source_dataset"])
            payload = rgba.tobytes()
            self.send_response(200)
            self.send_header("Content-Type", "application/octet-stream")
            self.send_header("Content-Length", str(len(payload)))
            self.send_header("Cache-Control", "no-store")
            for key, value in metadata.items():
                self.send_header("X-Spectrology-" + key.replace("_", "-"), str(value))
            self.end_headers()
            self.wfile.write(payload)
        except Exception as exc:
            self.send_json({"error": f"Could not build the source false-color preview: {exc}"}, 500)

    def map_pixel(self, map_id: str, query: dict):
        with STATE_LOCK:
            record = MAPS.get(map_id)
        if not record:
            self.send_json({"error": "Unknown or expired map session."}, 404)
            return
        try:
            row, col = int(query.get("row", [""])[0]), int(query.get("col", [""])[0])
            response_index = int(query.get("response_index", [record["response_index"]])[0])
            if response_index not in record.get("response_indices", [record["response_index"]]):
                raise ValueError("The selected trait layer is not included in this output map.")
            output_band = record.get("response_indices", [record["response_index"]]).index(response_index) + 1
            result = load_mapper().pixel_info(record["path"], record["source_path"],
                record["source_dataset"], record["source_indexes"], record["model"], row, col,
                record["value_scale"], record["value_offset"], record["summary"].get("band_plan"),
                output_band, response_index)
            self.send_json(result)
        except Exception as exc:
            self.send_json({"error": str(exc)}, 400)

    def map_roi(self, map_id: str):
        with STATE_LOCK:
            record = MAPS.get(map_id)
        if not record:
            self.send_json({"error": "Unknown or expired map session."}, 404)
            return
        try:
            request = self.read_json()
            result = load_mapper().roi_spectrum(record["source_path"], record["source_dataset"],
                record["source_indexes"], request.get("vertices", []),
                record["value_scale"], record["value_offset"], record["summary"].get("band_plan"))
            result["source_metadata"].update({"crs": record["summary"]["crs"],
                                               "bounds": record["summary"]["bounds"]})
            plan = record["summary"].get("band_plan") or {}
            model_axis = record["model"]["spectral"]["axis_values"]
            indexes = plan.get("model_indexes")
            wavelengths = [model_axis[index] for index in indexes] if indexes is not None else model_axis
            result.update({"wavelengths": wavelengths,
                           "wavelength_unit": record["model"]["spectral"]["axis_unit"]})
            self.send_json(result)
        except Exception as exc:
            self.send_json({"error": str(exc)}, 400)

    @staticmethod
    def run_job(job_id: str, upload: dict, subdataset_index: int, request: dict, output_path: Path):
        """Run one Rasterio preparation job and publish its status/results to the UI."""
        # Keep memory-heavy hyperspectral decoding serialized on this workstation.
        JOB_SEMAPHORE.acquire()
        try:
            helper = load_preparer()
            source_target = upload["subdatasets"][subdataset_index - 1] if subdataset_index else upload["path"]
            factor = int(request.get("factor", 1))
            if factor < 1:
                raise ValueError("The decimation factor must be a positive integer.")
            bands_text = str(request.get("bands", "")).strip()
            output_name = safe_filename(request.get("output_name", "spectrology_prepared_scene.tif"), "scene.tif")
            with import_rasterio().open(source_target) as source:
                indexes = [int(value.strip()) for value in bands_text.split(",") if value.strip()] if bands_text else list(range(1, source.count + 1))
                if not indexes or any(value < 1 or value > source.count for value in indexes):
                    raise ValueError(f"Bands must be comma-separated numbers from 1 to {source.count}.")
                raw_bounds = request.get("bounds")
                bounds = tuple(float(value) for value in raw_bounds) if raw_bounds else None
                crop = helper.clipped_window(source, bounds)
                with STATE_LOCK:
                    JOBS[job_id].update(state="running", stage="reading_windows", progress=0,
                                        message="Reading source windows and writing tiled output.")
                def update_progress(done, total):
                    with STATE_LOCK:
                        JOBS[job_id].update(progress=round(done / max(total, 1) * 100),
                                            message=f"Processed {done:,} of {total:,} raster windows.")
                summary = helper.write_windowed(source, output_path, indexes, crop, factor,
                                                request.get("resampling"), update_progress)
            summary.update({"source_file": upload["filename"], "subdataset": subdataset_index,
                            "rasterio": rasterio_info(), "created_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
            with STATE_LOCK:
                JOBS[job_id].update(state="complete", stage="complete", progress=100,
                                    message="GeoTIFF is ready to download and open in Spectrology.",
                                    summary=summary, download_url=f"/api/geospatial/download/{job_id}",
                                    output_path=output_path)
        except Exception as exc:
            with STATE_LOCK:
                JOBS[job_id].update(state="failed", stage="failed", message=str(exc), error=str(exc))
        finally:
            JOB_SEMAPHORE.release()

    def download_job(self, job_id: str):
        """Stream the completed tiled GeoTIFF to the browser without buffering it in RAM."""
        with STATE_LOCK:
            job = JOBS.get(job_id)
            output_path = job.get("output_path") if job and job.get("state") == "complete" else None
            filename = job.get("filename", "spectrology_scene.tif") if job else "spectrology_scene.tif"
        if not output_path or not output_path.exists():
            self.send_json({"error": "The output for this local job is not ready or has expired."}, 404)
            return
        self.send_response(200)
        self.send_header("Content-Type", "image/tiff")
        self.send_header("Content-Length", str(output_path.stat().st_size))
        self.send_header("Content-Disposition", f'attachment; filename="{quote(filename)}"')
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        with output_path.open("rb") as source:
            shutil.copyfileobj(source, self.wfile, length=UPLOAD_CHUNK_BYTES)

    def log_message(self, format, *args):
        sys.stderr.write(f"[Spectrology local] {self.address_string()} {format % args}\n")


def import_rasterio():
    """Raise a friendly capability-specific message if optional Rasterio is absent."""
    try:
        import rasterio
        return rasterio
    except Exception as exc:
        raise RuntimeError("Rasterio is not installed. Use the local launcher or install geospatial/requirements.txt.") from exc


def rasterio_open_root(path: Path):
    """Open a GDAL dataset lazily through Rasterio."""
    return import_rasterio().open(path)


def raster_dataset_info(source, source_path: Path | None = None) -> dict:
    """Collect compact scene metadata without reading image values."""
    info = {"width": source.width, "height": source.height, "bands": source.count,
            "crs": str(source.crs) if source.crs else None,
            "bounds": list(source.bounds), "transform": list(source.transform)[:6],
            "dtype": list(source.dtypes), "nodata": source.nodata,
            "descriptions": list(source.descriptions), "tags": source.tags()}
    try:
        info.update(load_mapper().inspect_source(source, source_path))
    except Exception:
        pass
    return info


def cleanup():
    """Remove temporary user uploads and generated scenes when the local app exits."""
    shutil.rmtree(WORK_DIR, ignore_errors=True)


def main():
    parser = argparse.ArgumentParser(description="Start Spectrology's loopback-only local web app and raster job service.")
    parser.add_argument("--host", default=HOST, help="Loopback host only; other network interfaces are not supported.")
    parser.add_argument("--port", type=int, default=PORT)
    parser.add_argument("--open", action="store_true", help="Open the local Spectrology page in the default browser.")
    args = parser.parse_args()
    if args.host not in {"127.0.0.1", "localhost"}:
        raise SystemExit("For safety, Spectrology local mode can bind only to 127.0.0.1.")
    try:
        server = ThreadingHTTPServer((HOST, args.port), SpectrologyHandler)
    except OSError as exc:
        raise SystemExit(f"Spectrology could not start on http://{HOST}:{args.port}: {exc}") from exc
    url = f"http://{HOST}:{args.port}/index.html"
    print(f"Spectrology local app: {url}")
    print("Local files stay on this computer. Press Ctrl-C in this terminal to stop.")
    status = rasterio_info()
    print(f"Rasterio: {status.get('version') if status['available'] else 'not installed (browser PLSR still works)'}")
    if args.open:
        threading.Timer(0.7, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever(poll_interval=0.5)
    except KeyboardInterrupt:
        print("\nStopping Spectrology local app…")
    finally:
        server.server_close()
        cleanup()


if __name__ == "__main__":
    main()
