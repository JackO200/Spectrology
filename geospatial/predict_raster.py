"""Apply a saved Spectrology PLSR calibration to a full-resolution raster by windows.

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
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import rasterio
from rasterio.crs import CRS
from rasterio.enums import Resampling
from rasterio.transform import Affine, array_bounds
from rasterio.windows import Window


MODEL_FORMAT = "canopy-spatial-model"
MODEL_VERSION = 2
PIXELS_PER_CHUNK = 16_384
MAX_ROI_SAMPLES = 100_000
TANAGER_SR_SUBDATASET = "CANOPY_TANAGER_ORTHO_SR::HDFEOS/GRIDS/HYP/Data Fields/surface_reflectance"


class TanagerOrthoCube:
    """Read the complete Tanager ortho reflectance cube by spatial HDF5 windows.

    GDAL can expose individual HDF-EOS layers as misleading one-band datasets.
    This adapter targets the documented 3D surface_reflectance array directly
    and presents the small Rasterio interface used by Spectrology's windowed mapper.
    """
    def __init__(self, path: Path | str):
        import h5py

        self._file = h5py.File(path, "r")
        try:
            self._dataset = self._file[TANAGER_SR_SUBDATASET.split("::", 1)[1]]
        except (KeyError, OSError):
            self._file.close()
            raise ValueError("This HDF5 file does not contain the Tanager ortho reflectance cube.")
        if self._dataset.ndim != 3:
            self._file.close()
            raise ValueError("Tanager surface_reflectance is not a 3D spectral cube.")
        self.count, self.height, self.width = map(int, self._dataset.shape)
        self.dtypes = (str(self._dataset.dtype),) * self.count
        self.nodata = -9999.0
        self._attrs = {str(key): value for key, value in self._dataset.attrs.items()}
        raw_wavelengths = next((value for key, value in self._attrs.items()
                                if str(key).lower().replace("_", "") in {"wavelength", "wavelengths"}), None)
        self._wavelengths = _numbers(raw_wavelengths) if raw_wavelengths is not None else None
        self.descriptions = tuple(f"{value:g} nm" for value in self._wavelengths) if self._wavelengths and len(self._wavelengths) == self.count else (None,) * self.count
        metadata = _tanager_ortho_georeferencing(self, path)
        if not metadata:
            self._file.close()
            raise ValueError("Tanager HDF5 does not contain a compatible orthorectified HYP grid and EPSG code.")
        self.crs, self.transform = metadata["crs"], metadata["transform"]
        self.georeferencing_source = metadata["source"]
        self.bounds = tuple(array_bounds(self.height, self.width, self.transform))

    def tags(self, band_index: int | None = None, ns: str | None = None) -> dict:
        if band_index is not None:
            return {}
        tags = {}
        for key, value in self._attrs.items():
            if isinstance(value, np.ndarray):
                value = value.tolist()
            elif isinstance(value, np.generic):
                value = value.item()
            tags[key] = value
        if self._wavelengths:
            tags["wavelengths"] = self._wavelengths
            tags["wavelength units"] = "nm"
        return tags

    @property
    def gcps(self):
        return [], None

    def read(self, indexes, window=None, masked=False, **kwargs):
        """Load only requested bands and spatial rows/columns from the cube."""
        if window is None:
            row_start, row_stop, col_start, col_stop = 0, self.height, 0, self.width
        else:
            row_start, col_start = int(window.row_off), int(window.col_off)
            row_stop = min(self.height, row_start + int(window.height))
            col_stop = min(self.width, col_start + int(window.width))
        if indexes == list(range(1, self.count + 1)):
            result = self._dataset[:, row_start:row_stop, col_start:col_stop]
            return np.ma.masked_equal(result, self.nodata) if masked else result
        result = np.empty((len(indexes), row_stop - row_start, col_stop - col_start), dtype=self._dataset.dtype)
        for output_index, band in enumerate(indexes):
            result[output_index] = self._dataset[int(band) - 1, row_start:row_stop, col_start:col_stop]
        if masked:
            return np.ma.masked_equal(result, self.nodata)
        return result

    def close(self):
        self._file.close()


@contextmanager
def open_raster_source(source_path: Path | str, dataset_name: str | None = None):
    """Open a Tanager cube directly or fall back to GDAL for other rasters."""
    if dataset_name == TANAGER_SR_SUBDATASET:
        source = TanagerOrthoCube(source_path)
        try:
            yield source
        finally:
            source.close()
    else:
        with rasterio.open(dataset_name or source_path) as source:
            yield source


def has_tanager_ortho_cube(path: Path | str) -> bool:
    """Return true only for an HDF5 file with the expected orthorectified cube."""
    try:
        source = TanagerOrthoCube(path)
        source.close()
        return True
    except (ImportError, OSError, KeyError, TypeError, ValueError):
        return False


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


def align_bands(source, model: dict, confirm_order: bool,
                allow_partial_range: bool = False) -> tuple[dict, str, list[float]]:
    """Build a source-to-calibration band plan using wavelengths or exact order.

    Partial-range mode is deliberately restricted to raw or mean-centered
    calibrations. Unavailable edge wavelengths are omitted from the linear
    predictor; raster values are interpolated only inside sensor coverage.
    """
    spectral = model["spectral"]
    model_axis = list(map(float, spectral["axis_values"]))
    model_unit = str(spectral["axis_unit"])
    source_wavelengths, source_unit = wavelengths_from_dataset(source)
    if source_wavelengths and model_unit in {"nm", "um", "cm1"}:
        raster_nm = _to_nm(source_wavelengths, source_unit)
        model_nm = _to_nm(model_axis, {"nm": "nm", "um": "um", "cm1": "cm-1"}[model_unit])
        if raster_nm is None or model_nm is None:
            raise ValueError(f"Could not convert raster wavelength units ({source_unit or 'unspecified'}) to nm.")
        ordered_indexes = np.argsort(raster_nm)
        ordered = [raster_nm[index] for index in ordered_indexes]
        steps = [b - a for a, b in zip(ordered, ordered[1:]) if b > a]
        tolerance = min(2.5, max(0.05, (min(steps) if steps else 1.0) * 0.24))
        selected, used = [], set()
        for wavelength in model_nm:
            ordered_index = min(range(len(ordered)), key=lambda i: abs(ordered[i] - wavelength))
            if abs(ordered[ordered_index] - wavelength) > tolerance or ordered_index in used:
                selected = []
                break
            selected.append(int(ordered_indexes[ordered_index]) + 1)
            used.add(ordered_index)
        if selected:
            plan = {"mode": "select", "read_indexes": selected, "lower": [], "upper": [],
                    "weight": [], "target_wavelengths": model_axis}
            return plan, f"wavelength match within {tolerance:.3g} nm", source_wavelengths
        partial = min(model_nm) < ordered[0] or max(model_nm) > ordered[-1]
        if partial and not allow_partial_range:
            raise ValueError(
                f"Calibration wavelengths span {min(model_nm):.1f}–{max(model_nm):.1f} nm, "
                f"but this scene spans {ordered[0]:.1f}–{ordered[-1]:.1f} nm. "
                "Spectrology will not extrapolate; train/export the calibration using wavelengths covered by this sensor."
            )
        if partial:
            if model.get("preprocessing") not in {"none", "center"}:
                raise ValueError("Shared wavelength-range mapping is currently supported only for raw or mean-centered calibration models. Refit using the sensor's wavelength range for SNV or vector preprocessing.")
            model_indexes = np.flatnonzero((np.asarray(model_nm) >= ordered[0]) & (np.asarray(model_nm) <= ordered[-1]))
            if len(model_indexes) < 2:
                raise ValueError("The scene and calibration share fewer than two model wavelengths; mapping cannot proceed.")
            target_nm = np.asarray(model_nm)[model_indexes]
        else:
            model_indexes = np.arange(len(model_nm))
            target_nm = np.asarray(model_nm)
        upper = np.searchsorted(ordered, target_nm, side="left").clip(0, len(ordered) - 1)
        lower = np.maximum(upper - 1, 0)
        exact = np.isclose(np.asarray(ordered)[upper], target_nm, atol=1e-9)
        lower[exact] = upper[exact]
        span = np.asarray(ordered)[upper] - np.asarray(ordered)[lower]
        weight = np.divide(target_nm - np.asarray(ordered)[lower], span,
                           out=np.zeros_like(target_nm), where=span != 0)
        alignment = (f"shared wavelength range {min(target_nm):.1f}–{max(target_nm):.1f} nm; "
                     f"{len(model_indexes):,}/{len(model_axis):,} calibration bands used; no extrapolation"
                     if partial else "linear wavelength interpolation onto the calibration grid (no extrapolation)")
        return ({"mode": "interpolate", "read_indexes": [int(i) + 1 for i in ordered_indexes],
                 "lower": lower.tolist(), "upper": upper.tolist(), "weight": weight.tolist(),
                 "target_wavelengths": [model_axis[int(i)] for i in model_indexes],
                 "model_indexes": model_indexes.tolist(),
                 "requested_model_bands": len(model_axis)},
                alignment, source_wavelengths)
    if source.count != len(spectral["columns"]):
        raise ValueError(f"No usable wavelength metadata were found. The raster has {source.count} bands and the model has {len(spectral['columns'])}; equal band counts are required for explicit band-order matching.")
    if not confirm_order:
        raise ValueError("Raster wavelength metadata are unavailable. Confirm that the raster bands exactly match the saved model's band order.")
    indexes = list(range(1, source.count + 1))
    return ({"mode": "select", "read_indexes": indexes, "lower": [], "upper": [],
             "weight": [], "target_wavelengths": model_axis},
            "user-confirmed identical band order", source_wavelengths or [])


def _apply_band_plan(matrix: np.ndarray, plan: dict) -> np.ndarray:
    """Reorder/select bands or linearly interpolate spectra onto the model grid."""
    if plan["mode"] == "select":
        return matrix
    lower = np.asarray(plan["lower"], dtype=np.intp)
    upper = np.asarray(plan["upper"], dtype=np.intp)
    weight = np.asarray(plan["weight"], dtype=np.float64)
    return matrix[:, lower] * (1 - weight) + matrix[:, upper] * weight


def validate_model(model: dict) -> None:
    """Check model file structure and finite matrix dimensions before mapping."""
    if model.get("format") != MODEL_FORMAT or model.get("version") not in {1, MODEL_VERSION}:
        raise ValueError("This is not a supported Spectrology spatial model JSON file.")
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
    applicability = model.get("applicability")
    if applicability is not None:
        projection = np.asarray(applicability.get("score_projection"), dtype=np.float64)
        loadings = np.asarray(applicability.get("x_loadings"), dtype=np.float64)
        score_mean = np.asarray(applicability.get("score_mean"), dtype=np.float64)
        score_scale = np.asarray(applicability.get("score_scale"), dtype=np.float64)
        if (projection.ndim != 2 or projection.shape[0] != bands or loadings.shape != projection.shape
                or score_mean.shape != (projection.shape[1],) or score_scale.shape != score_mean.shape
                or not np.isfinite(projection).all() or not np.isfinite(loadings).all()
                or not np.isfinite(score_mean).all() or not np.isfinite(score_scale).all()
                or not math.isfinite(float(applicability.get("t2_limit", 0)))
                or not math.isfinite(float(applicability.get("q_residual_limit", 0)))
                or float(applicability.get("t2_limit", 0)) <= 0
                or float(applicability.get("q_residual_limit", 0)) <= 0):
            raise ValueError("The saved model has invalid applicability-domain reference values.")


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
    georef_source = getattr(source, "georeferencing_source", "Raster dataset") if crs_obj and not transform_obj.is_identity else None
    if not crs_obj or transform_obj.is_identity:
        recovered = _tanager_ortho_georeferencing(source, source_path)
        if recovered:
            crs_obj, transform_obj, georef_source = recovered["crs"], recovered["transform"], recovered["source"]
    affine_valid = crs_obj is not None and transform_obj is not None and not transform_obj.is_identity
    bounds = list(array_bounds(source.height, source.width, transform_obj)) if affine_valid else list(source.bounds)
    wavelengths_nm = _to_nm(wavelengths, wavelength_unit) if wavelengths else None
    gcps, gcps_crs = source.gcps
    return {
        "width": source.width, "height": source.height, "bands": source.count,
        "crs": str(crs_obj) if crs_obj else None, "bounds": bounds, "transform": list(transform_obj)[:6],
        "dtype": list(source.dtypes), "nodata": source.nodata,
        "descriptions": list(source.descriptions), "tags": source.tags(),
        "wavelengths": wavelengths, "wavelength_unit": wavelength_unit,
        "wavelength_range_nm": [min(wavelengths_nm), max(wavelengths_nm)] if wavelengths_nm else None,
        "georeferenced": bool(affine_valid), "georeferencing_source": georef_source, "gcp_count": len(gcps),
        "gcp_crs": str(gcps_crs) if gcps_crs else None,
        "georeferencing_note": None if affine_valid else "A CRS plus affine transform is required. Tanager ortho HDF-EOS5 grids are read from internal metadata; swath/Basic HDF5 scenes must first be orthorectified.",
    }


def _model_arrays(model: dict):
    return (np.asarray(model["spectral_center"], dtype=np.float64),
            np.asarray(model["x_mean"], dtype=np.float64),
            np.asarray(model["coefficients"], dtype=np.float64),
            np.asarray(model["y_mean"], dtype=np.float64))


def _predict(matrix: np.ndarray, model: dict, response_indices: list[int],
             value_scale: float, value_offset: float,
             model_indexes: list[int] | None = None) -> np.ndarray:
    """Apply a saved PLSR model to a pixel block for the requested responses."""
    x = matrix.astype(np.float64, copy=False) * value_scale + value_offset
    mode = model["preprocessing"]
    indexes = np.asarray(model_indexes if model_indexes is not None else range(len(model["x_mean"])), dtype=np.intp)
    if x.shape[1] != len(indexes):
        raise ValueError("Aligned raster bands do not match the model's selected wavelength range.")
    if mode == "center":
        x = x - np.asarray(model["spectral_center"], dtype=np.float64)[indexes]
    elif mode == "snv":
        means = x.mean(axis=1, keepdims=True)
        deviations = x.std(axis=1, ddof=1, keepdims=True)
        deviations[deviations < 1e-12] = 1.0
        x = (x - means) / deviations
    elif mode == "vector":
        norms = np.linalg.norm(x, axis=1, keepdims=True)
        norms[norms < 1e-12] = 1.0
        x = x / norms
    _, x_mean, coefficients, y_mean = _model_arrays(model)
    selected_coefficients = coefficients[np.ix_(indexes, response_indices)]
    return (x - x_mean[indexes]) @ selected_coefficients + y_mean[response_indices]


def _applicability_score(matrix: np.ndarray, model: dict, value_scale: float,
                         value_offset: float) -> np.ndarray:
    """Return max(T2/reference, Q/reference); values above 1 flag novelty."""
    reference = model["applicability"]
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
    centered = x - np.asarray(model["x_mean"], dtype=np.float64)
    projection = np.asarray(reference["score_projection"], dtype=np.float64)
    loadings = np.asarray(reference["x_loadings"], dtype=np.float64)
    scores = centered @ projection
    score_z = (scores - np.asarray(reference["score_mean"], dtype=np.float64)) / np.asarray(reference["score_scale"], dtype=np.float64)
    t2_ratio = np.sum(score_z * score_z, axis=1) / float(reference["t2_limit"])
    q_ratio = np.linalg.norm(centered - scores @ loadings.T, axis=1) / float(reference["q_residual_limit"])
    return np.maximum(t2_ratio, q_ratio)


def predict_to_geotiff(source_path: Path, dataset_name: str | None, output_path: Path,
                       model: dict, response_indices: list[int], confirm_order: bool,
                       value_scale: float = 1.0, value_offset: float = 0.0,
                       progress_callback=None, allow_partial_range: bool = False) -> dict:
    """Map one or more traits in one source pass, writing a multiband GeoTIFF."""
    validate_model(model)
    if not math.isfinite(value_scale) or value_scale == 0 or not math.isfinite(value_offset):
        raise ValueError("Raster signal scale must be finite and nonzero; offset must be finite.")
    response_indices = list(dict.fromkeys(int(index) for index in response_indices))
    if not response_indices or any(not 0 <= index < len(model["response_names"]) for index in response_indices):
        raise ValueError("Select one or more responses present in the saved model.")
    with open_raster_source(source_path, dataset_name) as source:
        metadata = inspect_source(source, source_path)
        if not metadata["georeferenced"]:
            raise ValueError(metadata["georeferencing_note"])
        band_plan, alignment, source_wavelengths = align_bands(source, model, confirm_order, allow_partial_range)
        free_bytes = __import__("shutil").disk_usage(output_path.parent).free
        estimated = source.width * source.height * 4 * len(response_indices)
        if estimated > max(0, free_bytes - min(512 * 1024 * 1024, free_bytes // 10)):
            raise ValueError(f"The selected trait layers may need about {estimated / 1e9:.2f} GB of uncompressed space; free disk space is insufficient.")
        full_spectral_support = len(band_plan.get("model_indexes", range(len(model["spectral"]["columns"])))) == len(model["spectral"]["columns"])
        has_applicability = bool(model.get("applicability")) and full_spectral_support
        output_band_count = len(response_indices) + int(has_applicability)
        profile = {
            "driver": "GTiff", "width": source.width, "height": source.height,
            "count": output_band_count, "dtype": "float32", "crs": metadata["crs"],
            "transform": Affine(*metadata["transform"]), "nodata": -9999.0,
            "tiled": True, "blockxsize": 256, "blockysize": 256,
            "compress": "deflate", "predictor": 3, "BIGTIFF": "IF_SAFER",
        }
        response_names = [model["response_names"][index] for index in response_indices]
        response_min = np.full(len(response_indices), math.inf, dtype=np.float64)
        response_max = np.full(len(response_indices), -math.inf, dtype=np.float64)
        response_sum = np.zeros(len(response_indices), dtype=np.float64)
        response_counts = np.zeros(len(response_indices), dtype=np.int64)
        novelty_min, novelty_max, novelty_sum, novelty_count, novelty_flagged = math.inf, -math.inf, 0.0, 0, 0
        response_units = model.get("response_units", {})
        tile_width = min(256, source.width)
        # Bound decoded/interpolated spectral values as well as the output
        # response matrix, independently of full-scene dimensions.
        tile_height = max(1, min(128, 1_500_000 // (tile_width * max(source.count, len(model["spectral"]["columns"]), len(response_indices)))))
        total = math.ceil(source.width / tile_width) * math.ceil(source.height / tile_height)
        completed = 0
        with rasterio.open(output_path, "w", **profile) as destination:
            for output_band, response_name in enumerate(response_names, start=1):
                response_unit = response_units.get(response_name)
                destination.set_band_description(
                    output_band,
                    f"Predicted {response_name} ({response_unit})" if response_unit else f"Predicted {response_name} (unit not specified)",
                )
                destination.update_tags(output_band, CANOPY_RESPONSE=response_name,
                                         CANOPY_RESPONSE_INDEX=str(response_indices[output_band - 1]),
                                         CANOPY_RESPONSE_UNIT=str(response_unit or "unit not specified"))
            destination.update_tags(**{
                "CANOPY_PRODUCT": "PLSR trait predictions",
                "CANOPY_MODEL_FILE": str(model.get("model_name", "Spectrology spatial model")),
                "CANOPY_RESPONSE": response_names[0],
                "CANOPY_RESPONSES": " | ".join(response_names),
                "CANOPY_RESPONSE_COUNT": str(len(response_indices)),
                "CANOPY_PREPROCESSING": str(model["preprocessing"]),
                "CANOPY_BAND_ALIGNMENT": alignment,
                "CANOPY_MODEL_BANDS_USED": str(len(band_plan.get("model_indexes", range(len(model["spectral"]["columns"]))))),
                "CANOPY_MODEL_BANDS_OMITTED": str(len(model["spectral"]["columns"]) - len(band_plan.get("model_indexes", range(len(model["spectral"]["columns"]))))),
                "CANOPY_VALUE_SCALE": str(value_scale),
                "CANOPY_VALUE_OFFSET": str(value_offset),
                "CANOPY_CREATED_UTC": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                "CANOPY_NATIVE_RESOLUTION": "true",
                "CANOPY_APPLICABILITY_LAYER": "included" if has_applicability else "unavailable",
                "CANOPY_APPLICABILITY_NOTE": "Empirical spectral novelty diagnostic; values > 1 exceed the fitted calibration reference envelope. Not a probability or prediction interval." if has_applicability else "Unavailable for legacy models or reduced wavelength support.",
            })
            if has_applicability:
                diagnostic_band = len(response_indices) + 1
                destination.set_band_description(diagnostic_band, "Spectral novelty ratio (values > 1 exceed calibration reference)")
                destination.update_tags(diagnostic_band, CANOPY_PRODUCT="spectral applicability diagnostic", CANOPY_THRESHOLD="1.0", CANOPY_REFERENCE_PERCENTILE=str(model["applicability"].get("reference_percentile", 95)))
            for top in range(0, source.height, tile_height):
                rows = min(tile_height, source.height - top)
                for left in range(0, source.width, tile_width):
                    cols = min(tile_width, source.width - left)
                    window = Window(left, top, cols, rows)
                    raster = source.read(band_plan["read_indexes"], window=window, masked=False)
                    matrix = np.moveaxis(raster, 0, -1).reshape(-1, len(band_plan["read_indexes"]))
                    invalid = ~np.isfinite(matrix).all(axis=1)
                    if source.nodata is not None:
                        invalid |= (matrix == source.nodata).any(axis=1)
                    predictions = np.full((matrix.shape[0], len(response_indices)), -9999.0, dtype=np.float32)
                    novelty = np.full(matrix.shape[0], -9999.0, dtype=np.float32) if has_applicability else None
                    valid = ~invalid
                    if valid.any():
                        aligned = _apply_band_plan(matrix[valid], band_plan)
                        values = _predict(aligned, model, response_indices, value_scale, value_offset,
                                          band_plan.get("model_indexes"))
                        if has_applicability:
                            novelty_values = _applicability_score(aligned, model, value_scale, value_offset)
                            finite_novelty = np.isfinite(novelty_values)
                            novelty_positions = np.flatnonzero(valid)[finite_novelty]
                            novelty[novelty_positions] = novelty_values[finite_novelty].astype(np.float32)
                            if finite_novelty.any():
                                finite_diagnostic = novelty_values[finite_novelty]
                                novelty_min = min(novelty_min, float(finite_diagnostic.min()))
                                novelty_max = max(novelty_max, float(finite_diagnostic.max()))
                                novelty_sum += float(finite_diagnostic.sum(dtype=np.float64))
                                novelty_count += int(finite_diagnostic.size)
                                novelty_flagged += int(np.count_nonzero(finite_diagnostic > 1.0))
                        valid_positions = np.flatnonzero(valid)
                        for response_offset in range(len(response_indices)):
                            finite = np.isfinite(values[:, response_offset])
                            if not finite.any():
                                continue
                            finite_values = values[finite, response_offset]
                            predictions[valid_positions[finite], response_offset] = finite_values.astype(np.float32)
                            response_min[response_offset] = min(response_min[response_offset], float(finite_values.min()))
                            response_max[response_offset] = max(response_max[response_offset], float(finite_values.max()))
                            response_sum[response_offset] += float(finite_values.sum(dtype=np.float64))
                            response_counts[response_offset] += int(finite_values.size)
                    for response_offset in range(len(response_indices)):
                        destination.write(predictions[:, response_offset].reshape(rows, cols), response_offset + 1, window=window)
                    if has_applicability:
                        destination.write(novelty.reshape(rows, cols), len(response_indices) + 1, window=window)
                    completed += 1
                    if progress_callback:
                        progress_callback(completed, total)
            factors = [factor for factor in (2, 4, 8, 16) if source.width // factor >= 1 and source.height // factor >= 1]
            if factors:
                destination.build_overviews(factors, Resampling.average)
                destination.update_tags(ns="rio_overview", resampling="average")
        if not response_counts.all():
            output_path.unlink(missing_ok=True)
            missing = [response_names[index] for index, count in enumerate(response_counts) if not count]
            raise ValueError(f"No finite pixels could be predicted for: {', '.join(missing)}. Check raster nodata and signal scaling.")
        response_summaries = [{"response": name,
                               "response_unit": model.get("response_units", {}).get(name),
                               "band": offset + 1, "model_response_index": model_index,
                               "valid_pixels": int(response_counts[offset]),
                               "prediction_min": float(response_min[offset]),
                               "prediction_max": float(response_max[offset]),
                               "prediction_mean": float(response_sum[offset] / response_counts[offset])}
                              for offset, (name, model_index) in enumerate(zip(response_names, response_indices))]
        primary = response_summaries[0]
        applicability_summary = ({"available": True, "band": len(response_indices) + 1,
                                  "valid_pixels": novelty_count, "flagged_pixels": novelty_flagged,
                                  "flagged_percent": 100.0 * novelty_flagged / novelty_count if novelty_count else None,
                                  "novelty_min": novelty_min, "novelty_max": novelty_max,
                                  "novelty_mean": novelty_sum / novelty_count if novelty_count else None,
                                  "threshold": 1.0, "reference_percentile": model["applicability"].get("reference_percentile", 95),
                                  "reference_samples": model["applicability"].get("reference_samples"),
                                  "method": model["applicability"].get("method"),
                                  "note": "Empirical spectral novelty diagnostic; not a probability, confidence score, prediction interval, or guarantee of transferability."}
                                 if has_applicability else {"available": False,
                                  "note": "Applicability layer requires a Spectrology model with a full spectral range. It is unavailable for older model files or shared-range mapping that omits calibration wavelengths."})
        model_axis = model["spectral"]["axis_values"]
        used_model_indexes = band_plan.get("model_indexes", range(len(model_axis)))
        return {
            "width": source.width, "height": source.height, "bands": output_band_count,
            "source_bands": source.count, "selected_bands_1_based": band_plan["read_indexes"],
            "responses": response_summaries,
            "target_bands": len(used_model_indexes),
            "model_bands_omitted": len(model_axis) - len(used_model_indexes),
            "band_plan": band_plan,
            "crs": metadata["crs"], "bounds": metadata["bounds"],
            "transform": metadata["transform"], "nodata": -9999.0,
            "wavelengths": [model_axis[index] for index in used_model_indexes],
            "wavelength_unit": model["spectral"]["axis_unit"],
            "source_wavelengths": source_wavelengths, "source_wavelength_unit": metadata["wavelength_unit"],
            "band_alignment": alignment, "response": primary["response"],
            "response_unit": primary["response_unit"], "response_indices": response_indices,
            "preprocessing": model["preprocessing"], "value_scale": value_scale,
            "value_offset": value_offset, "valid_pixels": primary["valid_pixels"],
            "prediction_min": primary["prediction_min"], "prediction_max": primary["prediction_max"],
            "prediction_mean": primary["prediction_mean"],
            "source_metadata": metadata,
            "applicability": applicability_summary,
        }


def preview_values(map_path: Path, max_width: int = 1200, max_height: int = 800,
                   band_index: int = 1) -> tuple[np.ndarray, dict]:
    """Read one selected output-trait overview, never the full prediction map."""
    with rasterio.open(map_path) as source:
        if not 1 <= band_index <= source.count:
            raise ValueError("The requested prediction trait band is not present in this GeoTIFF.")
        scale = min(1.0, max_width / source.width, max_height / source.height)
        width, height = max(1, round(source.width * scale)), max(1, round(source.height * scale))
        values = source.read(band_index, out_shape=(height, width), resampling=Resampling.average).astype(np.float32)
        metadata = {"width": width, "height": height, "source_width": source.width,
                    "source_height": source.height, "bounds": list(source.bounds),
                    "crs": str(source.crs), "nodata": source.nodata,
                    "band_index": band_index, "band_name": source.descriptions[band_index - 1]}
    return values, metadata


def preview_scene(source_path: Path, dataset_name: str | None,
                  max_width: int = 1000, max_height: int = 600) -> tuple[np.ndarray, dict]:
    """Build a small display-only RGBA false-color preview of the source cube.

    The source raster and its georeferencing are untouched. For wavelengths
    spanning visible and NIR, RGB is NIR/red/green (800/660/550 nm); otherwise
    three wavelength-ordered bands are selected across the available spectrum.
    Each channel gets a 2–98 percentile display stretch for visual contrast.
    """
    with open_raster_source(source_path, dataset_name) as source:
        scale = min(1.0, max_width / source.width, max_height / source.height)
        out_width = max(1, round(source.width * scale))
        out_height = max(1, round(source.height * scale))
        wavelengths, unit = wavelengths_from_dataset(source)
        wavelength_nm = _to_nm(wavelengths, unit) if wavelengths else None
        if wavelength_nm and len(wavelength_nm) == source.count:
            order = np.argsort(wavelength_nm)
            ordered_nm = np.asarray(wavelength_nm)[order]
            if source.count >= 3 and ordered_nm[0] <= 550 and ordered_nm[-1] >= 800:
                targets = [800.0, 660.0, 550.0]
                selected = []
                for target in targets:
                    candidates = [int(index) for index in order if int(index) not in selected]
                    selected.append(min(candidates, key=lambda index: abs(wavelength_nm[index] - target)))
                composition = "False color RGB: NIR/red/green - " + "/".join(
                    f"{wavelength_nm[index]:.0f} nm" for index in selected)
            else:
                positions = [0.8, 0.55, 0.3]
                selected = [int(order[round((len(order) - 1) * position)]) for position in positions]
                composition = "False color RGB bands: " + "/".join(
                    f"band {index + 1} ({wavelength_nm[index]:.0f} nm)" for index in selected)
        else:
            positions = [0.8, 0.55, 0.3]
            selected = [round((source.count - 1) * position) for position in positions]
            composition = "False color RGB bands: " + "/".join(f"band {index + 1}" for index in selected)

        if isinstance(source, TanagerOrthoCube):
            rows = np.linspace(0, source.height - 1, out_height).astype(np.intp)
            cols = np.linspace(0, source.width - 1, out_width).astype(np.intp)
            bands = np.empty((3, out_height, out_width), dtype=np.float32)
            for channel, band_index in enumerate(selected):
                bands[channel] = np.stack([
                    np.asarray(source._dataset[band_index, int(row), cols], dtype=np.float32)
                    for row in rows
                ])
        else:
            sampled = source.read([index + 1 for index in selected],
                                  out_shape=(3, out_height, out_width),
                                  resampling=Resampling.average, masked=True).astype(np.float32)
            bands = sampled.filled(np.nan)
        nodata = source.nodata
        valid = np.isfinite(bands).all(axis=0)
        if nodata is not None:
            valid &= (bands != nodata).all(axis=0)
        if not valid.any():
            raise ValueError("No valid source pixels are available for a false-color preview.")
        rgba = np.zeros((out_height, out_width, 4), dtype=np.uint8)
        for channel in range(3):
            channel_values = bands[channel][valid]
            low, high = np.percentile(channel_values, [2, 98])
            if not math.isfinite(float(high)) or high <= low:
                high = low + 1.0
            rgba[:, :, channel] = np.clip((bands[channel] - low) / (high - low), 0, 1) * 255
        rgba[:, :, 3] = valid.astype(np.uint8) * 255
        metadata = {"width": out_width, "height": out_height,
                    "source_width": source.width, "source_height": source.height,
                    "composition": composition, "display_stretch": "per-channel 2nd-98th percentile"}
    return rgba, metadata


def pixel_info(map_path: Path, source_path: Path, source_name: str | None,
               source_indexes: list[int], model: dict, row: int, col: int,
               value_scale: float, value_offset: float, band_plan: dict | None = None,
               output_band: int = 1, response_index: int = 0) -> dict:
    """Read one predicted map value and its aligned raw/calibration-scaled spectrum."""
    with rasterio.open(map_path) as output, open_raster_source(source_path, source_name) as source:
        if not (0 <= row < source.height and 0 <= col < source.width):
            raise ValueError("Pixel coordinates are outside this raster.")
        spectrum = source.read(source_indexes, window=Window(col, row, 1, 1), masked=False)[:, 0, 0].astype(float)
        valid_spectrum = np.isfinite(spectrum).all() and (source.nodata is None or not np.any(spectrum == source.nodata))
        if band_plan:
            spectrum = _apply_band_plan(spectrum.reshape(1, -1), band_plan)[0]
        if not 1 <= output_band <= output.count:
            raise ValueError("The requested prediction trait band is not present in this GeoTIFF.")
        prediction = float(output.read(output_band, window=Window(col, row, 1, 1))[0, 0])
        applicability_score = None
        applicability = model.get("applicability")
        if applicability and output.count > 1 and "novelty ratio" in str(output.descriptions[-1] or "").lower():
            score = float(output.read(output.count, window=Window(col, row, 1, 1))[0, 0])
            applicability_score = score if math.isfinite(score) and score != output.nodata else None
        x, y = rasterio.transform.xy(output.transform, row, col, offset="center")
        tags = source.tags()
        valid_spectrum = valid_spectrum and np.isfinite(spectrum).all()
        return {"row": row, "column": col, "x": x, "y": y,
                "crs": str(output.crs), "sampled_spectrum": (spectrum * value_scale + value_offset).tolist() if valid_spectrum else [None] * len(spectrum),
                "wavelengths": band_plan["target_wavelengths"] if band_plan else model["spectral"]["axis_values"],
                "wavelength_unit": model["spectral"]["axis_unit"],
                "response": model["response_names"][response_index],
                "prediction": prediction if math.isfinite(prediction) and prediction != output.nodata else None,
                "spectral_novelty_ratio": applicability_score,
                "outside_calibration_reference": applicability_score > 1.0 if applicability_score is not None else None,
                "source_metadata": tags}


def roi_spectrum(source_path: Path, dataset_name: str | None, source_indexes: list[int],
                 vertices: list[list[float]], value_scale: float, value_offset: float,
                 band_plan: dict | None = None) -> dict:
    """Stream a polygon ROI over pixel space and return sampled mean/SD spectrum."""
    if len(vertices) < 3:
        raise ValueError("Draw at least three vertices to define a spectral ROI.")
    with open_raster_source(source_path, dataset_name) as source:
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
        output_band_count = len(band_plan["target_wavelengths"]) if band_plan else len(source_indexes)
        sums = np.zeros(output_band_count, dtype=np.float64)
        sums_sq = np.zeros(output_band_count, dtype=np.float64)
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
                    sample = sample[:, valid].T
                    if band_plan:
                        sample = _apply_band_plan(sample, band_plan)
                    sample = (sample * value_scale + value_offset).T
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
