"""Local GreenHyperSpectra reference PLSR fitting and spectrum prediction.

The reference table is selected by the user and stays in Canopy's temporary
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


def _database_matrix(path: Path, trait: str, target_axis: list[float]):
    source_name, header, _ = _read_header(path)
    folded = {name.strip().lower(): index for index, name in enumerate(header)}
    trait_key = trait.lower()
    if trait_key != "cbc" and trait_key not in folded:
        raise ValueError(f"The labeled GreenHyperSpectra table has no '{trait}' response column.")
    if "dataset" not in folded:
        raise ValueError("The labeled GreenHyperSpectra CSV needs its 'dataset' source-group column.")
    if trait_key == "cbc" and not {"cm", "cp"}.issubset(folded):
        raise ValueError("Cbc is derived as Cm − Cp and requires both 'cm' and 'cp' columns.")
    reference_axis = [(index, _axis_value(name)) for index, name in enumerate(header)]
    reference = sorted((value, index) for index, value in reference_axis if value is not None)
    ref_wavelengths = np.asarray([value for value, _ in reference], dtype=np.float64)
    ref_indexes = [index for _, index in reference]
    target_indexes = np.searchsorted(ref_wavelengths, target_axis)
    if np.any(target_indexes >= len(ref_wavelengths)):
        raise ValueError("Unknown data contain wavelengths outside the reference database range.")
    hi = target_indexes
    lo = np.maximum(hi - 1, 0)
    exact = np.isclose(ref_wavelengths[hi], target_axis, atol=1e-9)
    lo[exact] = hi[exact]
    span = ref_wavelengths[hi] - ref_wavelengths[lo]
    weights = np.divide(np.asarray(target_axis) - ref_wavelengths[lo], span,
                        out=np.zeros(len(target_axis)), where=span != 0)
    trait_index = folded.get(trait_key)
    cm_index, cp_index = folded.get("cm"), folded.get("cp")
    group_index = folded["dataset"]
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
            needed_columns = [ref_indexes[-1], group_index]
            needed_columns.extend([cm_index, cp_index] if trait_key == "cbc" else [trait_index])
            if max(needed_columns) >= len(row):
                continue
            try:
                # GreenHyperSpectra defines Cbc as total dry matter Cm minus protein Cp.
                y = float(row[cm_index]) - float(row[cp_index]) if trait_key == "cbc" else float(row[trait_index])
                if not math.isfinite(y):
                    continue
                # Interpolate each database spectrum onto the unknown sensor's
                # wavelength centers; no unsupported wavelength extrapolation.
                spectral = np.asarray([float(row[index]) for index in ref_indexes], dtype=np.float64)
                if not np.isfinite(spectral).all():
                    continue
                x = spectral[lo] + weights * (spectral[hi] - spectral[lo])
                if not np.isfinite(x).all():
                    continue
            except (ValueError, IndexError, TypeError):
                continue
            rows.append(x)
            targets.append(y)
            groups.append(row[group_index].strip() or "unknown")
    if len(rows) < 30:
        raise ValueError(f"Only {len(rows)} complete labeled rows remain for {trait}. At least 30 are needed.")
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


def fit_predict(reference_path: Path, unknown_path: Path | None, trait: str,
                preprocessing: str = "vector", sample_column: str | None = None,
                wavelength_profile: str = "standard"):
    trait_key = trait.lower()
    if trait_key not in {key.lower() for key in TRAITS}:
        raise ValueError("Choose a trait listed in the GreenHyperSpectra labeled dataset.")
    if preprocessing not in {"none", "center", "snv", "vector"}:
        raise ValueError("Choose none, center, SNV, or vector preprocessing.")
    if wavelength_profile not in {"standard", "tanager1"}:
        raise ValueError("Choose the standard or Tanager-1 wavelength profile.")
    if unknown_path is None:
        if wavelength_profile != "tanager1":
            raise ValueError("Upload your spectra table, or choose the Tanager-1 profile to build a scene mapping model.")
        catalog_path = Path(__file__).resolve().parent / "examples" / "tanager" / "tanager1-band-centers.json"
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
    x, y, groups, _ = _database_matrix(reference_path, trait, selected_axis)
    x = _preprocess(x, preprocessing)
    unknown_x = _preprocess(unknown_x, preprocessing)
    max_components = min(12, x.shape[1], x.shape[0] - 1)
    validation_folds = _folds(groups, 5)
    errors = [[] for _ in range(max_components)]
    for validation_indexes in validation_folds:
        training_mask = np.ones(len(y), dtype=bool)
        training_mask[validation_indexes] = False
        train_x, train_y = x[training_mask], y[training_mask]
        val_x, val_y = x[validation_indexes], y[validation_indexes]
        x_mean, y_mean, coefficients = _fit_pls(train_x, train_y, max_components)
        for component_index, coefficient in enumerate(coefficients):
            predicted = (val_x - x_mean) @ coefficient + y_mean
            errors[component_index].extend((predicted - val_y).tolist())
    component_rmse = [float(np.sqrt(np.mean(np.square(values)))) if values else float("inf") for values in errors]
    best_components = int(np.argmin(component_rmse)) + 1
    final_x_mean, final_y_mean, final_coefficients = _fit_pls(x, y, best_components)
    coef = final_coefficients[best_components - 1]
    predicted = (unknown_x - final_x_mean) @ coef + final_y_mean
    cv_predictions = []
    for components, rmse in enumerate(component_rmse, 1):
        if math.isfinite(rmse):
            cv_predictions.append({"components": components, "rmse": rmse})
    selected_errors = np.asarray(errors[best_components - 1], dtype=np.float64)
    cv_rmse = float(np.sqrt(np.mean(selected_errors ** 2)))
    metrics = {"grouped_cv_rmse": cv_rmse,
               "grouped_cv_r2": float(1 - (selected_errors @ selected_errors) /
                                        np.sum((np.asarray(y) - np.mean(y)) ** 2)),
               "group_count": int(len(np.unique(groups))),
               "training_rows": int(len(y)), "components": best_components}
    model = {
        "format": "canopy-spatial-model", "version": 1,
        "model_name": f"GreenHyperSpectra PLSR · {trait}",
        "response_names": [trait], "selected_components": best_components,
        "spectral": {"columns": [f"{value:g}" for value in selected_axis],
                     "axis_values": selected_axis, "axis_unit": "nm", "axis_label": "Wavelength (nm)"},
        "preprocessing": preprocessing,
        "spectral_center": final_x_mean.tolist() if preprocessing == "center" else [0.0] * len(selected_axis),
        "x_mean": (np.zeros_like(final_x_mean) if preprocessing == "center" else final_x_mean).tolist(),
        "coefficients": coef.reshape(-1, 1).tolist(), "y_mean": [final_y_mean],
        "response_units": {trait: TRAITS[next(key for key in TRAITS if key.lower() == trait_key)]["unit"]},
        "additional_predictors": [],
        "input_signal": {"measure": "Reflectance", "unit": "Unitless"},
        "training": {"samples": int(len(y)), "validation": "5-fold source-grouped cross-validation",
                     "group_column": "dataset", "cv_metrics": {trait: metrics}},
        "method": "PLSR NIPALS trained from the user-selected GreenHyperSpectra labeled table; source-grouped component selection",
    }
    result_rows = [["sample_id", f"{trait}_putative_prediction"]]
    result_rows.extend([[sample_id, f"{float(value):.10g}"] for sample_id, value in zip(ids, predicted)])
    output = []
    for row in result_rows:
        output.append(",".join('"' + str(value).replace('"', '""') + '"' for value in row))
    return {"trait": trait, "trait_label": TRAITS[next(key for key in TRAITS if key.lower() == trait_key)]["label"],
            "unit": TRAITS[next(key for key in TRAITS if key.lower() == trait_key)]["unit"],
            "wavelength_profile": wavelength_profile,
            "wavelengths": len(selected_axis), "wavelength_min": min(selected_axis),
            "wavelength_max": max(selected_axis), "unknown_spectra": len(ids),
            "dropped_unknown_rows": dropped, "metrics": metrics,
            "component_cv": cv_predictions, "predictions_csv": "\n".join(output) + "\n",
            "mapping_model": model,
            "note": "Predictions are exploratory transfer estimates from a heterogeneous reference database, not locally validated trait measurements. PLSR predictions are not clipped to the reference trait range and can fall outside it."}
