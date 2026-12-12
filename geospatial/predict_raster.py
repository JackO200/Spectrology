"""Apply a saved Canopy PLSR calibration to a full-resolution raster by windows.

The output GeoTIFF retains the source raster's affine grid and CRS and contains
one Float32 predicted-trait band. Tanager orthorectified HDF-EOS5 products can
provide that grid through their embedded metadata when GDAL omits it. Only a
bounded number of pixels and spectral bands are held in memory at once. This
module does not warp or resample imagery; swaths still need orthorectification.
"""

from __future__ import annotations

import math
import re
import time
from pathlib import Path

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.enums import Resampling
from rasterio.transform import Affine, array_bounds
from rasterio.windows import Window


MODEL_FORMAT = "canopy-spatial-model"
MODEL_VERSION = 1
PIXELS_PER_CHUNK = 16_384
MAX_ROI_SAMPLES = 100_000


def _numbers(value: object) -> list[float]:
    """Parse comma/braced wavelength metadata while ignoring nonnumeric labels."""
    if isinstance(value, (list, tuple, np.ndarray)):
        return [float(item) for item in value]
    return [float(item) for item in re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", str(value))]


def wavelengths_from_dataset(source) -> tuple[list[float] | None, str | None]:
    """Find per-band centers in common GDAL, ENVI, and per-band tag locations."""
    count = source.count
    tags = {}
    for namespace in (None, "ENVI", "HDF5", "NETCDF"):
        try:
            tags.update(source.tags(ns=namespace) if namespace else source.tags())
        except Exception:
            continue
    folded = {str(key).lower().replace("_", "").replace(" ", ""): value for key, value in tags.items()}
    unit = next((str(value) for key, value in folded.items() if "wavelengthunit" in key or "wavelengthunits" in key), None)
    values = next((value for key, value in folded.items() if key in {"wavelength", "wavelengths", "bandwavelengths", "centerwavelengths", "centralwavelengths"}), None)
    parsed = _numbers(values) if values is not None else []
    if len(parsed) != count:
        parsed = []
        per_band_units = []
        for index in range(1, count + 1):
            try:
                band_tags = source.tags(index)
            except Exception:
                band_tags = {}
            band_folded = {str(key).lower().replace("_", "").replace(" ", ""): value for key, value in band_tags.items()}
            value = next((value for key, value in band_folded.items() if "wavelength" in key and "unit" not in key), None)
            if value is None and source.descriptions[index - 1]:
                match = re.search(r"([-+]?\d+(?:\.\d+)?)\s*(nm|um|µm|microns?)?", source.descriptions[index - 1], re.I)
                value = match.group(1) if match else None
                if match and match.group(2):
                    per_band_units.append(match.group(2))
            if value is None:
                parsed = []
                break
            try:
                parsed.append(float(value))
            except (TypeError, ValueError):
                parsed = []
                break
            per_band_units.append(next((str(v) for k, v in band_folded.items() if "wavelengthunit" in k), ""))
        if not unit and per_band_units and all(item == per_band_units[0] for item in per_band_units):
            unit = per_band_units[0] or None
    return (parsed if len(parsed) == count and all(math.isfinite(v) for v in parsed) else None), unit


def _to_nm(values: list[float], unit: str | None) -> list[float] | None:
    label = (unit or "").strip().lower().replace("μ", "µ")
    if label in {"nm", "nanometer", "nanometers", "nanometre", "nanometres"}:
        return values
    if label in {"um", "µm", "micron", "microns", "micrometer", "micrometers", "micrometre", "micrometres"}:
        return [value * 1000 for value in values]
    if label in {"cm-1", "cm^-1", "1/cm", "cm⁻¹", "wavenumber"}:
        return [1e7 / value for value in values if value > 0] if all(value > 0 for value in values) else None
    return None


def align_bands(source, model: dict, confirm_order: bool) -> tuple[list[int], str, list[float]]:
    """Match model bands to source bands by wavelength or explicit band order."""
    spectral = model["spectral"]
    model_axis = list(map(float, spectral["axis_values"]))
    model_unit = str(spectral["axis_unit"])
    source_wavelengths, source_unit = wavelengths_from_dataset(source)
    if source_wavelengths and model_unit in {"nm", "um", "cm1"}:
        raster_nm = _to_nm(source_wavelengths, source_unit)
        model_nm = _to_nm(model_axis, {"nm": "nm", "um": "um", "cm1": "cm-1"}[model_unit])
        if raster_nm is None or model_nm is None:
            raise ValueError(f"Could not convert raster wavelength units ({source_unit or 'unspecified'}) to nm.")
        ordered = sorted(raster_nm)
        steps = [b - a for a, b in zip(ordered, ordered[1:]) if b > a]
        tolerance = min(2.5, max(0.05, (min(steps) if steps else 1.0) * 0.24))
        selected, used = [], set()
        for wavelength in model_nm:
            index = min(range(len(raster_nm)), key=lambda i: abs(raster_nm[i] - wavelength))
            if abs(raster_nm[index] - wavelength) > tolerance or index in used:
                raise ValueError(f"Raster wavelengths do not match the calibration within {tolerance:.3g} nm. Harmonize the sensor bands before mapping.")
            selected.append(index + 1)
            used.add(index)
        return selected, f"wavelength match within {tolerance:.3g} nm", source_wavelengths
    if source.count != len(spectral["columns"]):
        raise ValueError(f"No usable wavelength metadata were found. The raster has {source.count} bands and the model has {len(spectral['columns'])}; equal band counts are required for explicit band-order matching.")
    if not confirm_order:
        raise ValueError("Raster wavelength metadata are unavailable. Confirm that the raster bands exactly match the saved model's band order.")
    return list(range(1, source.count + 1)), "user-confirmed identical band order", source_wavelengths or []


def validate_model(model: dict) -> None:
    """Check model file structure and finite matrix dimensions before mapping."""
    if model.get("format") != MODEL_FORMAT or model.get("version") != MODEL_VERSION:
        raise ValueError("This is not a supported Canopy spatial model JSON file.")
    spectral = model.get("spectral") or {}
    columns = spectral.get("columns") or []
    if not columns or len(columns) != len(spectral.get("axis_values") or []):
        raise ValueError("The saved model has inconsistent spectral band labels and coordinates.")
    if model.get("additional_predictors"):
        raise ValueError("This model uses additional field-level predictors. Raster mapping requires a spectral-only calibration.")
    bands = len(columns)
    x_mean = np.asarray(model.get("x_mean"), dtype=np.float64)
    center = np.asarray(model.get("spectral_center"), dtype=np.float64)
    coefficients = np.asarray(model.get("coefficients"), dtype=np.float64)
    y_mean = np.asarray(model.get("y_mean"), dtype=np.float64)
    responses = model.get("response_names") or []
    if x_mean.shape != (bands,) or center.shape != (bands,) or coefficients.shape != (bands, len(responses)) or y_mean.shape != (len(responses),):
        raise ValueError("Saved model coefficient dimensions do not match its spectral/response labels.")
    if not all(np.isfinite(array).all() for array in (x_mean, center, coefficients, y_mean)):
        raise ValueError("Saved model coefficients contain non-finite values.")
    if model.get("preprocessing") not in {"none", "center", "snv", "vector"}:
        raise ValueError("The saved model uses an unsupported spectral preprocessing method.")


def _tanager_ortho_georeferencing(source, source_path: Path | str | None) -> dict | None:
    """Recover an orthorectified Tanager HDF-EOS5 grid GDAL may not expose.

    Tanager ortho products store their grid dimensions and projected corner
    coordinates in StructMetadata.0, with the EPSG code on the HYP grid.
    Swath/Basic products are intentionally not handled as affine grids.
    """
    if not source_path or Path(str(source_path).split(":", 1)[0]).suffix.lower() not in {".h5", ".hdf5"}:
        return None
    try:
        import h5py
    except ImportError:
        return None
    try:
        with h5py.File(source_path, "r") as container:
            struct = container["HDFEOS INFORMATION/StructMetadata.0"][()]
            if isinstance(struct, bytes):
                struct = struct.decode("utf-8", errors="replace")
            elif isinstance(struct, np.ndarray) and struct.dtype.kind == "S":
                struct = b"".join(struct.reshape(-1).tolist()).decode("utf-8", errors="replace")
            elif isinstance(struct, np.ndarray) and struct.dtype.kind == "U":
                struct = "".join(struct.reshape(-1).tolist())
            elif isinstance(struct, np.ndarray) and struct.dtype.kind in {"u", "i"}:
                struct = bytes(struct.reshape(-1).astype(np.uint8)).decode("utf-8", errors="replace")
            else:
                struct = str(struct)
            grid_match = re.search(r"GROUP=GRID_1(.*?)END_GROUP=GRID_1", struct, re.S)
            if not grid_match or not re.search(r'GridName\s*=\s*"HYP"', grid_match.group(1)):
                return None
            grid = grid_match.group(1)
            def number(name):
                match = re.search(rf"{name}\s*=\s*\(?\s*([-+0-9.eE]+)", grid)
                return float(match.group(1)) if match else None
            xdim, ydim = number("XDim"), number("YDim")
            # Read both coordinates from the corner tuples.
            corners = re.search(r"UpperLeftPointMtrs\s*=\s*\(\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*\)", grid)
            lower = re.search(r"LowerRightMtrs\s*=\s*\(\s*([-+0-9.eE]+)\s*,\s*([-+0-9.eE]+)\s*\)", grid)
            if not (corners and lower and xdim and ydim):
                return None
            ulx, uly = map(float, corners.groups())
            lrx, lry = map(float, lower.groups())
            if int(xdim) != source.width or int(ydim) != source.height:
                return None
            grid_group = container.get("HDFEOS/GRIDS/HYP")
            epsg_value = grid_group.attrs.get("epsg_code") if grid_group is not None else None
            if epsg_value is None:
                return None
            epsg_value = np.asarray(epsg_value).reshape(-1)[0]
            if isinstance(epsg_value, bytes):
                epsg_value = epsg_value.decode("ascii", errors="ignore")
            epsg = int(epsg_value)
            if epsg <= 0:
                return None
            pixel_x, pixel_y = (lrx - ulx) / source.width, (lry - uly) / source.height
            transform = Affine(pixel_x, 0, ulx, 0, pixel_y, uly)
            if "CENTER" in grid.upper():
                transform = Affine(pixel_x, 0, ulx - pixel_x / 2, 0, pixel_y, uly - pixel_y / 2)
            return {"crs": CRS.from_epsg(epsg), "transform": transform,
                    "source": "Tanager HDF-EOS5 ortho grid metadata"}
    except (OSError, KeyError, TypeError, ValueError, OverflowError):
        return None


def inspect_source(source, source_path: Path | str | None = None) -> dict:
    """Return geospatial and spectral metadata without reading image values."""
    wavelengths, wavelength_unit = wavelengths_from_dataset(source)
    crs_obj, transform_obj = source.crs, source.transform
    georef_source = "Raster dataset" if crs_obj and not transform_obj.is_identity else None
    if not crs_obj or transform_obj.is_identity:
        recovered = _tanager_ortho_georeferencing(source, source_path)
        if recovered:
            crs_obj, transform_obj, georef_source = recovered["crs"], recovered["transform"], recovered["source"]
    affine_valid = crs_obj is not None and transform_obj is not None and not transform_obj.is_identity
    bounds = list(array_bounds(source.height, source.width, transform_obj)) if affine_valid else list(source.bounds)
    gcps, gcps_crs = source.gcps
    return {
        "width": source.width, "height": source.height, "bands": source.count,
        "crs": str(crs_obj) if crs_obj else None, "bounds": bounds, "transform": list(transform_obj)[:6],
        "dtype": list(source.dtypes), "nodata": source.nodata,
        "descriptions": list(source.descriptions), "tags": source.tags(),
        "wavelengths": wavelengths, "wavelength_unit": wavelength_unit,
        "georeferenced": bool(affine_valid), "georeferencing_source": georef_source, "gcp_count": len(gcps),
        "gcp_crs": str(gcps_crs) if gcps_crs else None,
        "georeferencing_note": None if affine_valid else "A CRS plus affine transform is required. Tanager ortho HDF-EOS5 grids are read from internal metadata; swath/Basic HDF5 scenes must first be orthorectified.",
    }


def _model_arrays(model: dict):
    return (np.asarray(model["spectral_center"], dtype=np.float64),
            np.asarray(model["x_mean"], dtype=np.float64),
            np.asarray(model["coefficients"], dtype=np.float64),
            np.asarray(model["y_mean"], dtype=np.float64))


def _predict(matrix: np.ndarray, model: dict, response_index: int,
             value_scale: float, value_offset: float) -> np.ndarray:
    """Apply signal scaling, saved per-spectrum preprocessing, and PLSR mapping."""
    x = matrix.astype(np.float64, copy=False) * value_scale + value_offset
    mode = model["preprocessing"]
    if mode == "center":
        x = x - np.asarray(model["spectral_center"], dtype=np.float64)
    elif mode == "snv":
        means = x.mean(axis=1, keepdims=True)
        deviations = x.std(axis=1, ddof=1, keepdims=True)
        deviations[deviations < 1e-12] = 1.0
        x = (x - means) / deviations
    elif mode == "vector":
        norms = np.linalg.norm(x, axis=1, keepdims=True)
        norms[norms < 1e-12] = 1.0
        x = x / norms
    spectral_center, x_mean, coefficients, y_mean = _model_arrays(model)
    del spectral_center
    return ((x - x_mean) @ coefficients + y_mean)[:, response_index]


def predict_to_geotiff(source_path: Path, dataset_name: str | None, output_path: Path,
                       model: dict, response_index: int, confirm_order: bool,
                       value_scale: float = 1.0, value_offset: float = 0.0,
                       progress_callback=None) -> dict:
    """Predict every valid source pixel at native dimensions, one bounded window at a time."""
    validate_model(model)
    if not math.isfinite(value_scale) or value_scale == 0 or not math.isfinite(value_offset):
        raise ValueError("Raster signal scale must be finite and nonzero; offset must be finite.")
    if not 0 <= response_index < len(model["response_names"]):
        raise ValueError("The selected response is not present in this saved model.")
    target = dataset_name or source_path
    with rasterio.open(target) as source:
        metadata = inspect_source(source, source_path)
        if not metadata["georeferenced"]:
            raise ValueError(metadata["georeferencing_note"])
        indexes, alignment, source_wavelengths = align_bands(source, model, confirm_order)
        free_bytes = __import__("shutil").disk_usage(output_path.parent).free
        estimated = source.width * source.height * 4
        if estimated > max(0, free_bytes - min(512 * 1024 * 1024, free_bytes // 10)):
            raise ValueError(f"The output may need about {estimated / 1e9:.2f} GB of uncompressed space; free disk space is insufficient.")
        profile = {
            "driver": "GTiff", "width": source.width, "height": source.height,
            "count": 1, "dtype": "float32", "crs": metadata["crs"],
            "transform": Affine(*metadata["transform"]), "nodata": -9999.0,
            "tiled": True, "blockxsize": 256, "blockysize": 256,
            "compress": "deflate", "predictor": 3, "BIGTIFF": "IF_SAFER",
        }
        response_name = model["response_names"][response_index]
        prediction_min, prediction_max, prediction_sum, valid_count = math.inf, -math.inf, 0.0, 0
        tile_width = min(256, source.width)
        tile_height = max(1, min(128, PIXELS_PER_CHUNK // tile_width))
        total = math.ceil(source.width / tile_width) * math.ceil(source.height / tile_height)
        completed = 0
        with rasterio.open(output_path, "w", **profile) as destination:
            destination.set_band_description(1, f"Predicted {response_name}")
            destination.update_tags(**{
                "CANOPY_PRODUCT": "PLSR trait prediction",
                "CANOPY_MODEL_FILE": str(model.get("model_name", "Canopy spatial model")),
                "CANOPY_RESPONSE": str(response_name),
                "CANOPY_PREPROCESSING": str(model["preprocessing"]),
                "CANOPY_BAND_ALIGNMENT": alignment,
                "CANOPY_VALUE_SCALE": str(value_scale),
                "CANOPY_VALUE_OFFSET": str(value_offset),
                "CANOPY_CREATED_UTC": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "CANOPY_NATIVE_RESOLUTION": "true",
            })
            for top in range(0, source.height, tile_height):
                rows = min(tile_height, source.height - top)
                for left in range(0, source.width, tile_width):
                    cols = min(tile_width, source.width - left)
                    window = Window(left, top, cols, rows)
                    raster = source.read(indexes, window=window, masked=False)
                    matrix = np.moveaxis(raster, 0, -1).reshape(-1, len(indexes))
                    invalid = ~np.isfinite(matrix).all(axis=1)
                    if source.nodata is not None:
                        invalid |= (matrix == source.nodata).any(axis=1)
                    prediction = np.full(matrix.shape[0], -9999.0, dtype=np.float32)
                    valid = ~invalid
                    if valid.any():
                        values = _predict(matrix[valid], model, response_index, value_scale, value_offset)
                        finite = np.isfinite(values)
                        valid_positions = np.flatnonzero(valid)
                        prediction[valid_positions[~finite]] = -9999.0
                        prediction[valid_positions[finite]] = values[finite].astype(np.float32)
                        finite_values = values[finite]
                        if finite_values.size:
                            prediction_min = min(prediction_min, float(finite_values.min()))
                            prediction_max = max(prediction_max, float(finite_values.max()))
                            prediction_sum += float(finite_values.sum(dtype=np.float64))
                            valid_count += int(finite_values.size)
                    destination.write(prediction.reshape(rows, cols), 1, window=window)
                    completed += 1
                    if progress_callback:
                        progress_callback(completed, total)
            factors = [factor for factor in (2, 4, 8, 16) if source.width // factor >= 1 and source.height // factor >= 1]
            if factors:
                destination.build_overviews(factors, Resampling.average)
                destination.update_tags(ns="rio_overview", resampling="average")
        if not valid_count:
            output_path.unlink(missing_ok=True)
            raise ValueError("No finite pixels could be predicted. Check raster nodata and signal scaling.")
        return {
            "width": source.width, "height": source.height, "bands": 1,
            "source_bands": source.count, "selected_bands_1_based": indexes,
            "crs": metadata["crs"], "bounds": metadata["bounds"],
            "transform": metadata["transform"], "nodata": -9999.0,
            "wavelengths": model["spectral"]["axis_values"],
            "wavelength_unit": model["spectral"]["axis_unit"],
            "source_wavelengths": source_wavelengths, "source_wavelength_unit": metadata["wavelength_unit"],
            "band_alignment": alignment, "response": response_name,
            "response_unit": model.get("response_units", {}).get(response_name),
            "preprocessing": model["preprocessing"], "value_scale": value_scale,
            "value_offset": value_offset, "valid_pixels": valid_count,
            "prediction_min": prediction_min, "prediction_max": prediction_max,
            "prediction_mean": prediction_sum / valid_count,
            "source_metadata": metadata,
        }


def preview_values(map_path: Path, max_width: int = 1200, max_height: int = 800) -> tuple[np.ndarray, dict]:
    """Read a small float overview for in-browser rendering, never the full map."""
    with rasterio.open(map_path) as source:
        scale = min(1.0, max_width / source.width, max_height / source.height)
        width, height = max(1, round(source.width * scale)), max(1, round(source.height * scale))
        values = source.read(1, out_shape=(height, width), resampling=Resampling.average).astype(np.float32)
        metadata = {"width": width, "height": height, "source_width": source.width,
                    "source_height": source.height, "bounds": list(source.bounds),
                    "crs": str(source.crs), "nodata": source.nodata}
    return values, metadata


def pixel_info(map_path: Path, source_path: Path, source_name: str | None,
               source_indexes: list[int], model: dict, row: int, col: int,
               value_scale: float, value_offset: float) -> dict:
    """Read one predicted map value and its aligned raw/calibration-scaled spectrum."""
    with rasterio.open(map_path) as output, rasterio.open(source_name or source_path) as source:
        if not (0 <= row < source.height and 0 <= col < source.width):
            raise ValueError("Pixel coordinates are outside this raster.")
        spectrum = source.read(source_indexes, window=Window(col, row, 1, 1), masked=False)[:, 0, 0].astype(float)
        prediction = float(output.read(1, window=Window(col, row, 1, 1))[0, 0])
        x, y = rasterio.transform.xy(output.transform, row, col, offset="center")
        tags = source.tags()
        valid_spectrum = np.isfinite(spectrum).all() and (source.nodata is None or not np.any(spectrum == source.nodata))
        return {"row": row, "column": col, "x": x, "y": y,
                "crs": str(output.crs), "sampled_spectrum": (spectrum * value_scale + value_offset).tolist() if valid_spectrum else [None] * len(spectrum),
                "wavelengths": model["spectral"]["axis_values"],
                "wavelength_unit": model["spectral"]["axis_unit"],
                "prediction": prediction if math.isfinite(prediction) and prediction != output.nodata else None,
                "source_metadata": tags}


def roi_spectrum(source_path: Path, dataset_name: str | None, source_indexes: list[int],
                 vertices: list[list[float]], value_scale: float, value_offset: float) -> dict:
    """Stream a polygon ROI over pixel space and return sampled mean/SD spectrum."""
    if len(vertices) < 3:
        raise ValueError("Draw at least three vertices to define a spectral ROI.")
    with rasterio.open(dataset_name or source_path) as source:
        cols = np.asarray([point[0] for point in vertices], dtype=float)
        rows = np.asarray([point[1] for point in vertices], dtype=float)
        left = max(0, int(math.floor(cols.min())))
        right = min(source.width, int(math.ceil(cols.max())))
        top = max(0, int(math.floor(rows.min())))
        bottom = min(source.height, int(math.ceil(rows.max())))
        if left >= right or top >= bottom:
            raise ValueError("The ROI lies outside the raster.")
        roi_width, roi_height = right - left, bottom - top
        area = roi_width * roi_height
        # Aspect-aware strides keep even very narrow, elongated ROIs near the
        # sample cap instead of applying a square-grid stride to only one axis.
        aspect = roi_width / roi_height
        stride_x = max(1, math.ceil(math.sqrt(area / MAX_ROI_SAMPLES * aspect)))
        stride_y = max(1, math.ceil(math.sqrt(area / MAX_ROI_SAMPLES / aspect)))
        x_centers = np.arange(left, right, stride_x, dtype=float) + 0.5
        y_centers = np.arange(top, bottom, stride_y, dtype=float) + 0.5
        sums = np.zeros(len(source_indexes), dtype=np.float64)
        sums_sq = np.zeros(len(source_indexes), dtype=np.float64)
        count = 0
        for y_center in y_centers:
            row = int(y_center - 0.5)
            for col_start in range(left, right, PIXELS_PER_CHUNK):
                col_stop = min(right, col_start + PIXELS_PER_CHUNK)
                in_chunk = (x_centers >= col_start + 0.5) & (x_centers < col_stop + 0.5)
                sample_x = x_centers[in_chunk]
                if not sample_x.size:
                    continue
                inside = np.zeros(sample_x.shape, dtype=bool)
                for i in range(len(vertices)):
                    x1, y1 = vertices[i]
                    x2, y2 = vertices[(i + 1) % len(vertices)]
                    crossing = ((y1 > y_center) != (y2 > y_center)) & (sample_x < (x2 - x1) * (y_center - y1) / ((y2 - y1) or 1e-30) + x1)
                    inside ^= crossing
                if not inside.any():
                    continue
                raster = source.read(source_indexes, window=Window(col_start, row, col_stop - col_start, 1), masked=False)
                local_cols = (sample_x - col_start - 0.5).astype(int)
                sample = raster[:, 0, local_cols][:, inside].astype(np.float64)
                valid = np.isfinite(sample).all(axis=0)
                if source.nodata is not None:
                    valid &= (sample != source.nodata).all(axis=0)
                if valid.any():
                    sample = sample[:, valid] * value_scale + value_offset
                    sums += sample.sum(axis=1)
                    sums_sq += np.square(sample).sum(axis=1)
                    count += sample.shape[1]
        if not count:
            raise ValueError("No valid spectra were found inside the selected ROI.")
        means = sums / count
        variance = np.maximum(0.0, (sums_sq - sums * sums / count) / max(1, count - 1))
        return {"sample_count": count, "spatial_stride_x": stride_x, "spatial_stride_y": stride_y,
                "mean": means.tolist(), "standard_deviation": np.sqrt(variance).tolist(),
                "source_metadata": {"crs": str(source.crs), "bounds": list(source.bounds),
                                    "width": source.width, "height": source.height}}
