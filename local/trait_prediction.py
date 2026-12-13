"""Local GreenHyperSpectra reference PLSR fitting and spectrum prediction.

The reference table is selected by the user and stays in Spectrology's temporary
local workspace. This module uses NumPy and the labeled CSV's published
``dataset`` source groups to report a grouped out-of-source validation score.
"""

from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path

import numpy as np


TRAITS = {
    "cab": {"label": "Leaf total chlorophyll a+b content (Cab)", "unit": "µg/cm²"},
    "cm": {"label": "Leaf mass per area (Cm)", "unit": "g/cm²"},
    "cw": {"label": "Equivalent water thickness (Cw)", "unit": "cm"},
    "LAI": {"label": "Leaf area index (LAI)", "unit": "m²/m²"},
    "cp": {"label": "Leaf protein content (Cp)", "unit": "g/cm²"},
    "cbc": {"label": "Carbon-based constituents (Cbc; derived)", "unit": "g/cm²"},
    "car": {"label": "Carotenoid content (Car)", "unit": "µg/cm²"},
    "anth": {"label": "Anthocyanin content (Anth)", "unit": "µg/cm²"},
}
ABSORPTION_GAPS_NM = ((1351, 1430), (1801, 2050), (2451, 2500))


def _axis_value(header: str) -> float | None:
    match = re.fullmatch(r"\s*([-+]?(?:\d+\.?\d*|\.\d+))\s*(?:nm|nanometers?)?\s*", header, re.I)
    return float(match.group(1)) if match else None


def _read_header(path: Path) -> tuple[str, list[str], list[float]]:
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        sample = stream.read(8192)
        stream.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
        except csv.Error:
            dialect = csv.excel
        reader = csv.reader(stream, dialect)
        header = next(reader, None)
    if not header:
        raise ValueError(f"{path.name} is empty or has no header row.")
    axis_columns = [(index, _axis_value(label)) for index, label in enumerate(header)]
    bands = [(index, value) for index, value in axis_columns if value is not None]
    if len(bands) < 20:
        raise ValueError(f"{path.name} needs at least 20 wavelength columns with numeric nm headers.")
    values = [value for _, value in bands]
    if len(set(values)) != len(values):
        raise ValueError(f"{path.name} has duplicate wavelength headers.")
    return header[0], header, values


def _usable_axis(axis: list[float], profile: str) -> list[float]:
    gaps = ABSORPTION_GAPS_NM
    if profile == "tanager1":
        # Includes the bad-wavelength spans flagged in the supplied Tanager
        # HDF-EOS metadata in addition to GreenHyperSpectra's atmospheric gaps.
        gaps = ((1340, 1450), (1780, 2050), (2451, 2500))
    return [value for value in sorted(axis)
            if 400 <= value <= 2450 and not any(low <= value <= high for low, high in gaps)]


def _read_unknown(path: Path, selected_axis: list[float], sample_column: str | None) -> tuple[list[str], np.ndarray, int]:
    first_header, header, wavelengths = _read_header(path)
    axis_columns = {_axis_value(label): index for index, label in enumerate(header) if _axis_value(label) is not None}
    if sample_column and sample_column in header:
        id_index = header.index(sample_column)
    else:
        id_index = next((index for index, value in enumerate(header)
                         if str(value).strip() and _axis_value(value) is None), None)
    ordered = sorted((value, axis_columns[value]) for value in selected_axis)
    if len(ordered) != len(selected_axis):
        raise ValueError("The selected wavelength axis does not match the uploaded spectra file.")
    ids, rows, dropped = [], [], 0
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        sample = stream.read(8192)
        stream.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
        except csv.Error:
            dialect = csv.excel
        reader = csv.reader(stream, dialect)
        next(reader, None)
        for row_number, row in enumerate(reader, 1):
            try:
                spectrum = [float(row[index]) for _, index in ordered]
                if not np.isfinite(spectrum).all():
                    raise ValueError
            except (IndexError, ValueError, TypeError):
                dropped += 1
                continue
            identifier = row[id_index].strip() if id_index is not None and id_index < len(row) else ""
            ids.append(identifier or f"sample_{row_number}")
            rows.append(spectrum)
            if len(rows) > 50000:
                raise ValueError("The unknown table exceeds 50,000 spectra. Split it into smaller files and run again.")
    if not rows:
        raise ValueError("No complete unknown spectra were found on the selected wavelength axis.")
    return ids, np.asarray(rows, dtype=np.float64), dropped


def _database_matrix(path: Path, traits: list[str], target_axis: list[float]):
    """Return complete spectra and responses for all selected traits on one shared axis."""
    source_name, header, _ = _read_header(path)
    folded = {name.strip().lower(): index for index, name in enumerate(header)}
    if "dataset" not in folded:
        raise ValueError("The labeled GreenHyperSpectra CSV needs its 'dataset' source-group column.")
    trait_indexes: dict[str, tuple[int, ...]] = {}
    for trait in traits:
        key = trait.lower()
        if key == "cbc":
            if not {"cm", "cp"}.issubset(folded):
                raise ValueError("Cbc is derived as Cm − Cp and requires both 'cm' and 'cp' columns.")
            trait_indexes[trait] = (folded["cm"], folded["cp"])
        elif key in folded:
            trait_indexes[trait] = (folded[key],)
        else:
            raise ValueError(f"The labeled GreenHyperSpectra table has no '{trait}' response column.")

    reference_axis = sorted((value, index) for index, name in enumerate(header)
                            if (value := _axis_value(name)) is not None)
    ref_wavelengths = np.asarray([value for value, _ in reference_axis], dtype=np.float64)
    ref_indexes = [index for _, index in reference_axis]
    target_values = np.asarray(target_axis, dtype=np.float64)
    target_indexes = np.searchsorted(ref_wavelengths, target_values)
    if np.any(target_indexes >= len(ref_wavelengths)):
        raise ValueError("Unknown data contain wavelengths outside the reference database range.")
    hi = target_indexes
    lo = np.maximum(hi - 1, 0)
    exact = np.isclose(ref_wavelengths[hi], target_values, atol=1e-9)
    lo[exact] = hi[exact]
    span = ref_wavelengths[hi] - ref_wavelengths[lo]
    weights = np.divide(target_values - ref_wavelengths[lo], span,
                        out=np.zeros(len(target_axis)), where=span != 0)
    group_index = folded["dataset"]
    needed_target_columns = sorted({index for indexes in trait_indexes.values() for index in indexes})
    rows, targets, groups = [], [], []
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        sample = stream.read(8192)
        stream.seek(0)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
        except csv.Error:
            dialect = csv.excel
        reader = csv.reader(stream, dialect)
        next(reader, None)
        for row in reader:
            needed_columns = [ref_indexes[-1], group_index, *needed_target_columns]
            if max(needed_columns) >= len(row):
                continue
            try:
                response_values = []
                for trait in traits:
                    indexes = trait_indexes[trait]
                    value = float(row[indexes[0]]) - float(row[indexes[1]]) if len(indexes) == 2 else float(row[indexes[0]])
                    if not math.isfinite(value):
                        raise ValueError
                    response_values.append(value)
                spectral = np.asarray([float(row[index]) for index in ref_indexes], dtype=np.float64)
                if not np.isfinite(spectral).all():
                    continue
                x = spectral[lo] + weights * (spectral[hi] - spectral[lo])
                if not np.isfinite(x).all():
                    continue
            except (ValueError, IndexError, TypeError):
                continue
            rows.append(x)
            targets.append(response_values)
            groups.append(row[group_index].strip() or "unknown")
    if len(rows) < 30:
        raise ValueError(f"Only {len(rows)} complete rows remain for the selected traits. At least 30 are needed.")
    if len(np.unique(groups)) < 2:
        raise ValueError("The complete rows for the selected traits need at least two distinct dataset source groups for validation.")
    return np.asarray(rows), np.asarray(targets), np.asarray(groups, dtype=object), source_name

def _preprocess(x: np.ndarray, mode: str) -> np.ndarray:
    if mode == "vector":
        norm = np.linalg.norm(x, axis=1, keepdims=True)
        norm[norm < 1e-12] = 1
        return x / norm
    if mode == "snv":
        mean = x.mean(axis=1, keepdims=True)
        sd = x.std(axis=1, ddof=1, keepdims=True)
        sd[sd < 1e-12] = 1
        return (x - mean) / sd
    return x.copy()


def _fit_pls(x: np.ndarray, y: np.ndarray, max_components: int):
    x_mean, y_mean = x.mean(axis=0), float(y.mean())
    rx, ry = x - x_mean, (y - y_mean).reshape(-1, 1)
    weights, loadings, y_loadings = [], [], []
    limit = max(1, min(max_components, len(x) - 1, x.shape[1]))
    for _ in range(limit):
        score_y = ry[:, 0].copy()
        weight = rx.T @ score_y
        norm = np.linalg.norm(weight)
        if norm < 1e-12:
            break
        weight /= norm
        score = rx @ weight
        ss = float(score @ score)
        if ss < 1e-12:
            break
        loading = rx.T @ score / ss
        y_loading = float(ry[:, 0] @ score / ss)
        rx -= np.outer(score, loading)
        ry -= np.outer(score, [y_loading])
        weights.append(weight)
        loadings.append(loading)
        y_loadings.append(y_loading)
    coeffs = []
    for n in range(1, len(weights) + 1):
        w = np.column_stack(weights[:n])
        p = np.column_stack(loadings[:n])
        q = np.asarray(y_loadings[:n])
        try:
            coeffs.append(w @ np.linalg.solve(p.T @ w, q))
        except np.linalg.LinAlgError:
            coeffs.append(w @ np.linalg.pinv(p.T @ w) @ q)
    return x_mean, y_mean, coeffs


def _fit_pls_multi(x: np.ndarray, y: np.ndarray, max_components: int):
    """Fit a shared-latent PLS2 model after standardizing each response for fitting."""
    x_mean = x.mean(axis=0)
    y_mean = y.mean(axis=0)
    # Use a finite scale for constant responses; the fit can still return their mean.
    y_scale = y.std(axis=0, ddof=1)
    y_scale[y_scale < 1e-12] = 1.0
    rx = x - x_mean
    ry = (y - y_mean) / y_scale
    weights, x_loadings, y_loadings = [], [], []
    limit = max(1, min(max_components, len(x) - 1, x.shape[1]))
    for _ in range(limit):
        cross_covariance = rx.T @ ry
        try:
            left, singular_values, _ = np.linalg.svd(cross_covariance, full_matrices=False)
        except np.linalg.LinAlgError:
            break
        if not len(singular_values) or singular_values[0] < 1e-12:
            break
        weight = left[:, 0]
        score = rx @ weight
        score_ss = float(score @ score)
        if score_ss < 1e-12:
            break
        x_loading = rx.T @ score / score_ss
        y_loading = ry.T @ score / score_ss
        rx -= np.outer(score, x_loading)
        ry -= np.outer(score, y_loading)
        weights.append(weight)
        x_loadings.append(x_loading)
        y_loadings.append(y_loading)
    coefficients = []
    for count in range(1, len(weights) + 1):
        w = np.column_stack(weights[:count])
        p = np.column_stack(x_loadings[:count])
        q = np.column_stack(y_loadings[:count])
        coefficients.append((w @ np.linalg.pinv(p.T @ w) @ q.T) * y_scale[None, :])
    return x_mean, y_mean, coefficients

def _folds(groups: np.ndarray, fold_count: int = 5):
    unique, inverse, counts = np.unique(groups, return_inverse=True, return_counts=True)
    if len(unique) < 2:
        raise ValueError("The reference data need at least two distinct dataset source groups for validation.")
    fold_count = min(fold_count, len(unique))
    order = np.argsort(-counts)
    sizes = [0] * fold_count
    assigned = [[] for _ in range(fold_count)]
    for group_index in order:
        target_fold = min(range(fold_count), key=lambda index: sizes[index])
        assigned[target_fold].append(group_index)
        sizes[target_fold] += int(counts[group_index])
    return [np.flatnonzero(np.isin(inverse, group_indexes)) for group_indexes in assigned]


def _canonical_traits(selected: list[str] | str) -> list[str]:
    values = [selected] if isinstance(selected, str) else list(selected)
    canonical = {key.lower(): key for key in TRAITS}
    traits = []
    for value in values:
        key = canonical.get(str(value).strip().lower())
        if key is None:
            raise ValueError(f"Unknown GreenHyperSpectra trait: {value}.")
        if key not in traits:
            traits.append(key)
    if not traits:
        raise ValueError("Select at least one trait to estimate.")
    return traits


def fit_predict_multi(reference_path: Path, unknown_path: Path | None, traits: list[str] | str,
                      preprocessing: str = "vector", sample_column: str | None = None,
                      wavelength_profile: str = "standard"):
    """Fit one shared multi-response PLSR calibration and predict each selected trait."""
    selected_traits = _canonical_traits(traits)
    if preprocessing not in {"none", "center", "snv", "vector"}:
        raise ValueError("Choose none, center, SNV, or vector preprocessing.")
    if wavelength_profile not in {"standard", "tanager1"}:
        raise ValueError("Choose the standard or Tanager-1 wavelength profile.")
    if unknown_path is None:
        if wavelength_profile != "tanager1":
            raise ValueError("Upload your spectra table, or choose the Tanager-1 profile to build a scene mapping model.")
        catalog_path = Path(__file__).resolve().parent.parent / "examples" / "tanager" / "tanager1-band-centers.json"
        try:
            catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
            unknown_axis = [value for value, good in zip(catalog["wavelengths"], catalog["good_wavelengths"]) if good]
        except (OSError, KeyError, TypeError, json.JSONDecodeError) as error:
            raise ValueError("The bundled Tanager-1 wavelength catalog could not be loaded.") from error
    else:
        _, _, unknown_axis = _read_header(unknown_path)
    selected_axis = _usable_axis(unknown_axis, wavelength_profile)
    if len(selected_axis) < 20:
        raise ValueError("Fewer than 20 usable shared bands remain after excluding GreenHyperSpectra absorption gaps.")
    if unknown_path is None:
        ids, unknown_x, dropped = [], np.empty((0, len(selected_axis)), dtype=np.float64), 0
    else:
        ids, unknown_x, dropped = _read_unknown(unknown_path, selected_axis, sample_column)
    x, y, groups, _ = _database_matrix(reference_path, selected_traits, selected_axis)
    x = _preprocess(x, preprocessing)
    unknown_x = _preprocess(unknown_x, preprocessing)
    max_components = min(12, x.shape[1], x.shape[0] - 1)
    validation_folds = _folds(groups, 5)
    errors = [[[] for _ in selected_traits] for _ in range(max_components)]
    for validation_indexes in validation_folds:
        training_mask = np.ones(len(y), dtype=bool)
        training_mask[validation_indexes] = False
        train_x, train_y = x[training_mask], y[training_mask]
        val_x, val_y = x[validation_indexes], y[validation_indexes]
        x_mean, y_mean, coefficients = _fit_pls_multi(train_x, train_y, max_components)
        for component_index, coefficient in enumerate(coefficients):
            predicted = (val_x - x_mean) @ coefficient + y_mean
            for trait_index in range(len(selected_traits)):
                errors[component_index][trait_index].extend((predicted[:, trait_index] - val_y[:, trait_index]).tolist())
    # Estimate transfer performance with an outer source-group holdout. Each
    # outer training split gets its own inner grouped CV for component selection;
    # the outer source groups never participate in that selection.
    unique_source_count = len(np.unique(groups))
    if unique_source_count < 3:
        raise ValueError("Nested source-group validation needs at least three distinct data sources.")
    nested_errors = [[] for _ in selected_traits]
    for outer_validation in validation_folds:
        outer_mask = np.ones(len(y), dtype=bool)
        outer_mask[outer_validation] = False
        outer_x, outer_y, outer_groups = x[outer_mask], y[outer_mask], groups[outer_mask]
        inner_folds = _folds(outer_groups, 5)
        inner_errors = [[[] for _ in selected_traits] for _ in range(max_components)]
        for inner_validation in inner_folds:
            inner_train_mask = np.ones(len(outer_y), dtype=bool)
            inner_train_mask[inner_validation] = False
            train_x, train_y = outer_x[inner_train_mask], outer_y[inner_train_mask]
            val_x, val_y = outer_x[inner_validation], outer_y[inner_validation]
            x_mean, y_mean, coefficients = _fit_pls_multi(train_x, train_y, max_components)
            for component_index, inner_coefficient in enumerate(coefficients):
                inner_predicted = (val_x - x_mean) @ inner_coefficient + y_mean
                for trait_index in range(len(selected_traits)):
                    inner_errors[component_index][trait_index].extend(
                        (inner_predicted[:, trait_index] - val_y[:, trait_index]).tolist()
                    )
        outer_scales = outer_y.std(axis=0, ddof=1)
        outer_scales[~np.isfinite(outer_scales) | (outer_scales < 1e-12)] = 1.0
        inner_losses = []
        for component_errors in inner_errors:
            response_rmse = [
                float(np.sqrt(np.mean(np.square(component_errors[index])))) if component_errors[index] else float("inf")
                for index in range(len(selected_traits))
            ]
            inner_losses.append(float(np.mean(np.asarray(response_rmse) / outer_scales)) if np.isfinite(response_rmse).all() else float("inf"))
        if not any(math.isfinite(value) for value in inner_losses):
            raise ValueError("An outer source-group split did not produce a valid inner PLSR fit.")
        outer_components = int(np.argmin(inner_losses))
        x_mean, y_mean, outer_coefficients = _fit_pls_multi(outer_x, outer_y, outer_components + 1)
        if len(outer_coefficients) <= outer_components:
            raise ValueError("A nested outer training split did not support its selected component count.")
        outer_predicted = (x[outer_validation] - x_mean) @ outer_coefficients[outer_components] + y_mean
        for trait_index in range(len(selected_traits)):
            nested_errors[trait_index].extend(
                (outer_predicted[:, trait_index] - y[outer_validation, trait_index]).tolist()
            )
    response_scales = y.std(axis=0, ddof=1)
    response_scales[response_scales < 1e-12] = 1.0
    component_rmse = []
    for component_errors in errors:
        values = [float(np.sqrt(np.mean(np.square(item)))) if item else float("inf") for item in component_errors]
        component_rmse.append(values)
    aggregate_rmse = [float(np.mean(np.asarray(values) / response_scales)) if np.isfinite(values).all() else float("inf")
                       for values in component_rmse]
    if not any(math.isfinite(value) for value in aggregate_rmse):
        raise ValueError("The selected traits did not produce a usable grouped cross-validation fit.")
    best_components = int(np.argmin(aggregate_rmse)) + 1
    final_x_mean, final_y_mean, final_coefficients = _fit_pls_multi(x, y, best_components)
    if len(final_coefficients) < best_components:
        raise ValueError("The selected trait responses do not support the component count chosen by grouped validation. Select fewer traits or use a different wavelength profile.")
    coefficient = final_coefficients[best_components - 1]
    predicted = (unknown_x - final_x_mean) @ coefficient + final_y_mean
    trait_metrics = {}
    for index, trait in enumerate(selected_traits):
        selected_errors = np.asarray(nested_errors[index], dtype=np.float64)
        denominator = float(np.sum((y[:, index] - np.mean(y[:, index])) ** 2))
        trait_metrics[trait] = {
            "nested_grouped_cv_rmse": float(np.sqrt(np.mean(selected_errors ** 2))),
            "nested_grouped_cv_r2": float(1 - (selected_errors @ selected_errors) / denominator) if denominator > 0 else None,
            "unit": TRAITS[trait]["unit"],
        }
    metrics = {
        "training_rows": int(len(y)), "group_count": int(len(np.unique(groups))),
        "components": best_components,
        "selection_metric": "mean response-standardized RMSE across selected traits",
        "performance_estimate": "nested source-group CV; outer data sources held out from inner component selection",
    }
    response_units = {trait: TRAITS[trait]["unit"] for trait in selected_traits}
    model = {
        "format": "canopy-spatial-model", "version": 1,
        "model_name": f"GreenHyperSpectra multi-trait PLSR · {', '.join(selected_traits)}",
        "response_names": selected_traits, "selected_components": best_components,
        "spectral": {"columns": [f"{value:g}" for value in selected_axis],
                     "axis_values": selected_axis, "axis_unit": "nm", "axis_label": "Wavelength (nm)"},
        "preprocessing": preprocessing,
        "spectral_center": final_x_mean.tolist() if preprocessing == "center" else [0.0] * len(selected_axis),
        "x_mean": (np.zeros_like(final_x_mean) if preprocessing == "center" else final_x_mean).tolist(),
        "coefficients": coefficient.tolist(), "y_mean": final_y_mean.tolist(),
        "response_units": response_units, "additional_predictors": [],
        "input_signal": {"measure": "Reflectance", "unit": "Unitless"},
        "training": {"samples": int(len(y)), "validation": "5-fold source-grouped cross-validation",
                     "group_column": "dataset", "cv_metrics": trait_metrics},
        "method": "Shared-latent PLS2 model fitted to the user-selected GreenHyperSpectra traits; grouped component selection",
    }
    prediction_header = ["sample_id"] + [f"{trait}_putative_prediction ({response_units[trait]})" for trait in selected_traits]
    result_rows = [prediction_header]
    result_rows.extend([[sample_id, *[f"{float(value):.10g}" for value in predictions]]
                        for sample_id, predictions in zip(ids, predicted)])
    output = [",".join('"' + str(value).replace('"', '""') + '"' for value in row) for row in result_rows]
    trait_info = [{"key": trait, "label": TRAITS[trait]["label"], "unit": response_units[trait]} for trait in selected_traits]
    primary_metrics = trait_metrics[selected_traits[0]]
    return {
        "trait": selected_traits[0], "trait_count": len(selected_traits), "trait_keys": selected_traits,
        "traits": trait_info, "trait_label": TRAITS[selected_traits[0]]["label"],
        "unit": response_units[selected_traits[0]], "trait_metrics": trait_metrics,
        "wavelength_profile": wavelength_profile, "wavelengths": len(selected_axis),
        "wavelength_min": min(selected_axis), "wavelength_max": max(selected_axis),
        "unknown_spectra": len(ids), "dropped_unknown_rows": dropped,
        "metrics": {**metrics, **primary_metrics},
        "component_cv": [{"components": index + 1, "mean_response_standardized_rmse": value}
                         for index, value in enumerate(aggregate_rmse) if math.isfinite(value)],
        "predictions_csv": "\n".join(output) + "\n", "mapping_model": model,
        "note": "Predictions are exploratory transfer estimates from a heterogeneous reference database, not locally validated trait measurements. All selected responses use complete-case reference rows, shared PLS2 latent components, and response-standardized component selection. Predictions are not clipped to their reference ranges.",
    }


def fit_predict(reference_path: Path, unknown_path: Path | None, trait: str,
                preprocessing: str = "vector", sample_column: str | None = None,
                wavelength_profile: str = "standard"):
    """Backward-compatible single-trait entry point."""
    return fit_predict_multi(reference_path, unknown_path, [trait], preprocessing,
                             sample_column, wavelength_profile)
