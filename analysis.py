"""Numerical analysis engine for Canopy's browser application.

The UI sends parsed tables and explicit model settings to this module through
Pyodide. This module owns complete-case alignment, PLSR/NIPALS, resampling,
metrics, optional Wold-style VIP scores, and optional Pearson band–trait
correlations. It can also be imported from a regular Python environment with
NumPy installed.
"""

from __future__ import annotations

import math
import random
from collections import Counter
from typing import Any, Callable

import numpy as np


ProgressCallback = Callable[[int, int], None]


def _missing(value: Any) -> bool:
    """Match the input markers supported by the browser's CSV reader."""
    if value is None or not str(value).strip():
        return True
    return str(value).strip().lower() in {
        "na", "n/a", "nan", "null", "#n/a", "missing", "-9999"
    }


def _id_map(rows: list[dict[str, Any]], id_column: str) -> tuple[dict[str, dict], list[str]]:
    """Index nonblank IDs and return true repeated IDs for actionable errors."""
    indexed: dict[str, dict] = {}
    duplicates: set[str] = set()
    for row in rows:
        key = str(row.get(id_column, "")).strip()
        if not key:
            continue
        if key in indexed:
            duplicates.add(key)
        else:
            indexed[key] = row
    return indexed, sorted(duplicates)


def _finite_matrix(rows: list[dict[str, Any]], columns: list[str], label: str) -> np.ndarray:
    """Convert required fields to a finite floating point matrix."""
    try:
        matrix = np.asarray([[float(row[column]) for column in columns] for row in rows], dtype=float)
    except (TypeError, ValueError, KeyError) as error:
        raise ValueError(f"Nonnumeric value in required {label} fields: {error}") from error
    if not np.isfinite(matrix).all():
        raise ValueError(f"Required {label} fields contain non-finite values.")
    return matrix


def _preprocess(matrix: np.ndarray, mode: str) -> np.ndarray:
    """Apply the selected transform; SNV is computed separately per sample."""
    if mode == "snv":
        means = matrix.mean(axis=1, keepdims=True)
        deviations = matrix.std(axis=1, ddof=1, keepdims=True)
        deviations[deviations == 0] = 1.0
        return (matrix - means) / deviations
    if mode == "center":
        return matrix - matrix.mean(axis=0, keepdims=True)
    return matrix.copy()


def _fit_nipals(x: np.ndarray, y: np.ndarray, max_components: int) -> dict[str, Any]:
    """Fit a multi-response NIPALS PLSR model and retain latent matrices."""
    sample_count, predictor_count = x.shape
    response_count = y.shape[1]
    x_mean = x.mean(axis=0)
    y_mean = y.mean(axis=0)
    residual_x = x - x_mean
    residual_y = y - y_mean
    weights: list[np.ndarray] = []
    x_loadings: list[np.ndarray] = []
    y_loadings: list[np.ndarray] = []
    scores: list[np.ndarray] = []
    component_limit = max(1, min(max_components, sample_count - 1, predictor_count))

    for _ in range(component_limit):
        response_columns = residual_y.T
        y_score = response_columns[int(np.argmax(np.linalg.norm(response_columns, axis=1)))].copy()
        if np.linalg.norm(y_score) < 1e-10:
            break
        weight = residual_x.T @ y_score
        weight_norm = np.linalg.norm(weight)
        if weight_norm < 1e-10:
            break
        weight /= weight_norm
        score = residual_x @ weight
        score_ss = float(score @ score)
        if score_ss < 1e-12:
            break
        y_loading = (residual_y.T @ score) / score_ss
        x_loading = (residual_x.T @ score) / score_ss
        residual_x -= np.outer(score, x_loading)
        residual_y -= np.outer(score, y_loading)
        weights.append(weight)
        x_loadings.append(x_loading)
        y_loadings.append(y_loading)
        scores.append(score)

    return {
        "x_mean": x_mean,
        "y_mean": y_mean,
        "weights": weights,
        "x_loadings": x_loadings,
        "y_loadings": y_loadings,
        "scores": scores,
        "components": len(weights),
        "loadings": x_loadings[0] if x_loadings else np.zeros(predictor_count),
    }


def _predict(model: dict[str, Any], x: np.ndarray, components: int) -> np.ndarray:
    """Predict with the requested number of latent components."""
    actual = min(components, model["components"])
    if actual < 1:
        return np.tile(model["y_mean"], (len(x), 1))
    weights = np.column_stack(model["weights"][:actual])
    x_loadings = np.column_stack(model["x_loadings"][:actual])
    y_loadings = np.column_stack(model["y_loadings"][:actual])
    try:
        coefficients = weights @ np.linalg.solve(x_loadings.T @ weights, y_loadings.T)
    except np.linalg.LinAlgError:
        return np.tile(model["y_mean"], (len(x), 1))
    return (x - model["x_mean"]) @ coefficients + model["y_mean"]


def _metric(observed: np.ndarray, predicted: np.ndarray) -> dict[str, float | None]:
    """Report squared Pearson correlation, RMSE, bias, and response range."""
    obs_sd = float(np.sum((observed - observed.mean()) ** 2))
    pred_sd = float(np.sum((predicted - predicted.mean()) ** 2))
    if obs_sd and pred_sd:
        correlation = float(np.sum((observed - observed.mean()) * (predicted - predicted.mean())))
        r_squared: float | None = (correlation / math.sqrt(obs_sd * pred_sd)) ** 2
    else:
        r_squared = None
    errors = predicted - observed
    return {
        "r2": r_squared,
        "rmse": float(np.sqrt(np.mean(errors ** 2))),
        "bias": float(np.mean(errors)),
        "range": float(np.max(observed) - np.min(observed)),
    }


def _beta_fraction(a: float, b: float, x: float) -> float:
    """Evaluate the continued fraction used by the regularized beta function."""
    maximum_iterations, epsilon, floor = 200, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < floor:
        d = floor
    d = 1.0 / d
    result = d
    for iteration in range(1, maximum_iterations + 1):
        even = 2 * iteration
        coefficient = iteration * (b - iteration) * x / ((qam + even) * (a + even))
        d = 1.0 + coefficient * d
        if abs(d) < floor:
            d = floor
        c = 1.0 + coefficient / c
        if abs(c) < floor:
            c = floor
        d = 1.0 / d
        result *= d * c
        coefficient = -(a + iteration) * (qab + iteration) * x / ((a + even) * (qap + even))
        d = 1.0 + coefficient * d
        if abs(d) < floor:
            d = floor
        c = 1.0 + coefficient / c
        if abs(c) < floor:
            c = floor
        d = 1.0 / d
        delta = d * c
        result *= delta
        if abs(delta - 1.0) < epsilon:
            break
    return result


def _regularized_beta(x: float, a: float, b: float) -> float:
    """Compute the regularized incomplete beta without a SciPy dependency."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    factor = math.exp(
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log1p(-x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        result = factor * _beta_fraction(a, b, x) / a
    else:
        result = 1.0 - factor * _beta_fraction(b, a, 1.0 - x) / b
    return min(1.0, max(0.0, result))


def _pearson_p_value(correlation: float, sample_count: int) -> float | None:
    """Two-sided Pearson test p-value under the usual independent-pairs assumption."""
    if sample_count < 3:
        return None
    absolute_r = min(1.0, abs(correlation))
    if absolute_r >= 1.0:
        return 0.0
    degrees_freedom = sample_count - 2
    return _regularized_beta(1.0 - absolute_r**2, degrees_freedom / 2.0, 0.5)


def _correlation_matrix(x: np.ndarray, y: np.ndarray) -> dict[str, Any]:
    """Pearson correlations for every raw spectral band and selected response."""
    centered_x = x - x.mean(axis=0, keepdims=True)
    centered_y = y - y.mean(axis=0, keepdims=True)
    sum_x = np.sqrt(np.sum(centered_x**2, axis=0))
    sum_y = np.sqrt(np.sum(centered_y**2, axis=0))
    denominator = sum_x[:, None] * sum_y[None, :]
    cross_products = centered_x.T @ centered_y
    valid = denominator > 0
    correlations = np.full(denominator.shape, np.nan, dtype=float)
    correlations[valid] = np.clip(cross_products[valid] / denominator[valid], -1.0, 1.0)
    p_values = [
        [
            _pearson_p_value(float(correlations[row, column]), len(x))
            if valid[row, column] else None
            for column in range(y.shape[1])
        ]
        for row in range(x.shape[1])
    ]
    return {
        "r": [[float(value) if np.isfinite(value) else None for value in row] for row in correlations],
        "p": p_values,
        "n": int(len(x)),
    }


def _encode_metadata(
    rows: list[dict[str, Any]], specifications: list[dict[str, str]]
) -> tuple[np.ndarray, list[str]]:
    """Expand chosen numeric and categorical metadata into numeric design columns."""
    columns: list[np.ndarray] = []
    labels: list[str] = []
    for specification in specifications:
        name, kind = specification["column"], specification["kind"]
        values = [str(row[name]).strip() for row in rows]
        if kind == "numeric":
            try:
                columns.append(np.asarray([float(value) for value in values], dtype=float))
            except ValueError as error:
                raise ValueError(f"Additional predictor {name!r} is marked numeric but contains nonnumeric values.") from error
            labels.append(name)
            continue
        levels = sorted(set(values))
        if len(levels) > 250:
            raise ValueError(f"Categorical predictor {name!r} has {len(levels)} levels; select a lower-cardinality field or recode it first (maximum 250).")
        for level in levels:
            columns.append(np.asarray([1.0 if value == level else 0.0 for value in values]))
            labels.append(f"{name} = {level}")
    if not columns:
        return np.empty((len(rows), 0), dtype=float), labels
    return np.column_stack(columns), labels


def _scale_metadata_with_training(
    train: np.ndarray, test: np.ndarray, spectral_count: int
) -> tuple[np.ndarray, np.ndarray]:
    """Standardize only auxiliary predictors using statistics from each training fold."""
    if train.shape[1] == spectral_count:
        return train, test
    train_metadata = train[:, spectral_count:]
    test_metadata = test[:, spectral_count:]
    means = train_metadata.mean(axis=0)
    scales = train_metadata.std(axis=0, ddof=1) if len(train_metadata) > 1 else np.ones(train_metadata.shape[1])
    scales[~np.isfinite(scales) | (scales < 1e-12)] = 1.0
    standardized_train = (train_metadata - means) / scales
    standardized_test = (test_metadata - means) / scales
    return (
        np.column_stack((train[:, :spectral_count], standardized_train)),
        np.column_stack((test[:, :spectral_count], standardized_test)),
    )


def _vip(model: dict[str, Any], response_index: int, predictor_count: int) -> list[float]:
    """Calculate response-specific Wold-style VIP scores (same formula as R script)."""
    if not model["components"]:
        return [0.0] * predictor_count
    q = np.asarray([loading[response_index] for loading in model["y_loadings"]])
    sums_of_squares = np.asarray([
        float(score @ score) * q[index] ** 2
        for index, score in enumerate(model["scores"])
    ])
    total = float(sums_of_squares.sum())
    if not total:
        return [0.0] * predictor_count
    weight_matrix = np.column_stack(model["weights"])
    norms = np.linalg.norm(weight_matrix, axis=0)
    norms[norms == 0] = 1.0
    normalized = weight_matrix / norms
    return np.sqrt(predictor_count * ((normalized ** 2) @ sums_of_squares) / total).tolist()


def _folds_for_run(
    sample_count: int,
    group_values: list[str],
    group_column: str | None,
    fold_count: int,
    randomizer: random.Random,
) -> list[list[int]]:
    """Create random or greedy size-balanced group folds."""
    folds = [[] for _ in range(fold_count)]
    if not group_column:
        order = list(range(sample_count))
        randomizer.shuffle(order)
        for position, sample_index in enumerate(order):
            folds[position % fold_count].append(sample_index)
        return folds

    counts = Counter(group_values)
    groups = list(counts)
    randomizer.shuffle(groups)
    groups.sort(key=lambda group: counts[group], reverse=True)
    fold_sizes = [0] * fold_count
    for group in groups:
        fold_index = min(range(fold_count), key=lambda index: fold_sizes[index])
        members = [index for index, value in enumerate(group_values) if value == group]
        folds[fold_index].extend(members)
        fold_sizes[fold_index] += len(members)
    return folds


def run_analysis(payload: dict[str, Any], progress_callback: ProgressCallback | None = None) -> dict[str, Any]:
    """Align complete cases, fit PLSR across CV folds, select components, and return plots' data."""
    spectra = payload["spectra"]
    traits = payload["traits"]
    id_column = payload["id"]
    x_columns = payload["x_columns"]
    y_columns = payload["y_columns"]
    metadata_predictors = payload.get("metadata_predictors", [])
    metadata_columns = [item["column"] for item in metadata_predictors]
    group_column = payload.get("group_column") or None
    required_spectra = [id_column, *x_columns, *metadata_columns]
    required_traits = [id_column, *y_columns, *([group_column] if group_column else [])]

    blank_spectra_ids = sum(_missing(row.get(id_column)) for row in spectra["data"])
    blank_trait_ids = sum(_missing(row.get(id_column)) for row in traits["data"])
    usable_spectra = [
        row for row in spectra["data"]
        if not any(_missing(row.get(column)) for column in required_spectra)
    ]
    usable_traits = [
        row for row in traits["data"]
        if not any(_missing(row.get(column)) for column in required_traits)
    ]
    missing_x = len(spectra["data"]) - len(usable_spectra)
    missing_y = len(traits["data"]) - len(usable_traits)
    spectra_by_id, duplicate_spectra = _id_map(usable_spectra, id_column)
    traits_by_id, duplicate_traits = _id_map(usable_traits, id_column)
    duplicates = sorted(set(duplicate_spectra) | set(duplicate_traits))
    if duplicates:
        sample = ", ".join(duplicates[:5])
        raise ValueError(f"Repeated nonblank sample IDs after selected-field missing-value exclusions: {sample}.")

    matched_ids = [key for key in spectra_by_id if key in traits_by_id]
    if len(matched_ids) < 5:
        raise ValueError(f"Only {len(matched_ids)} complete matched sample IDs remain; at least 5 are needed.")
    x_rows = [spectra_by_id[key] for key in matched_ids]
    y_rows = [traits_by_id[key] for key in matched_ids]
    x_raw = _finite_matrix(x_rows, x_columns, "spectral")
    y = _finite_matrix(y_rows, y_columns, "response")
    metadata_raw, metadata_labels = _encode_metadata(x_rows, metadata_predictors)
    correlation_matrix = None
    if payload.get("correlation_enabled"):
        cell_count = x_raw.shape[1] * y.shape[1]
        correlation_matrix = (
            {"omitted": True, "cells": int(cell_count), "maximum_cells": 50_000}
            if cell_count > 50_000 else _correlation_matrix(x_raw, y)
        )
    spectral_x = _preprocess(x_raw, payload["preprocess"])
    x = np.column_stack((spectral_x, metadata_raw)) if metadata_raw.shape[1] else spectral_x

    sample_count, predictor_count = x.shape
    spectral_count = len(x_columns)
    predictor_labels = [*x_columns, *metadata_labels]
    group_values = [str(row[group_column]).strip() for row in y_rows] if group_column else [""] * sample_count
    unique_groups = set(group_values) if group_column else set()
    if group_column and len(unique_groups) < 2:
        raise ValueError("Grouped validation needs at least two distinct groups.")
    validation = payload["validation"]
    fold_count = sample_count if validation == "loo" and not group_column else (
        len(unique_groups) if validation == "loo" else min(int(payload["folds"]), len(unique_groups) if group_column else sample_count)
    )
    if fold_count < 2:
        raise ValueError("Cross-validation needs at least two folds or groups.")
    repeats = 1 if validation == "loo" else int(payload["repeats"])
    max_components = min(int(payload["components"]), sample_count - 2, predictor_count)
    if max_components < 1:
        raise ValueError("Too few samples or spectral bands for the requested model.")

    prediction_sums = np.zeros((max_components, sample_count, len(y_columns)), dtype=float)
    prediction_counts = np.zeros((max_components, sample_count), dtype=float)
    randomizer = random.Random(int(payload["seed"]))
    total_folds = repeats * fold_count
    completed_folds = 0

    for _repeat in range(repeats):
        folds = _folds_for_run(sample_count, group_values, group_column, fold_count, randomizer)
        for held_indices in folds:
            held_set = set(held_indices)
            train_indices = [index for index in range(sample_count) if index not in held_set]
            x_train = x[train_indices]
            y_train = y[train_indices]
            x_test = x[held_indices]
            x_train, x_test = _scale_metadata_with_training(x_train, x_test, spectral_count)
            if payload["preprocess"] == "center":
                means = x_train.mean(axis=0)
                x_train = x_train - means
                x_test = x_test - means
            model = _fit_nipals(x_train, y_train, max_components)
            for component_count in range(1, max_components + 1):
                prediction = _predict(model, x_test, component_count)
                prediction_sums[component_count - 1, held_indices, :] += prediction
                prediction_counts[component_count - 1, held_indices] += 1
            completed_folds += 1
            if progress_callback:
                progress_callback(completed_folds, total_folds)

    cv_predictions = prediction_sums / np.maximum(1, prediction_counts[:, :, None])
    score_by_response = [
        [_metric(y[:, response], prediction[:, response]) for prediction in cv_predictions]
        for response in range(len(y_columns))
    ]
    average_rmse = [
        float(np.mean([score_by_response[response][component]["rmse"] for response in range(len(y_columns))]))
        for component in range(max_components)
    ]
    best_component_index = int(np.argmin(average_rmse))
    best_components = best_component_index + 1
    best_predictions = cv_predictions[best_component_index]
    final_x, _ = _scale_metadata_with_training(x, x, spectral_count)
    if payload["preprocess"] == "center":
        final_x = _preprocess(final_x, "center")
    final_model = _fit_nipals(final_x, y, best_components)
    original_x_ids = {str(row.get(id_column, "")).strip() for row in spectra["data"] if not _missing(row.get(id_column))}
    original_y_ids = {str(row.get(id_column, "")).strip() for row in traits["data"] if not _missing(row.get(id_column))}
    raw_matched = original_x_ids & original_y_ids
    complete_matched = set(matched_ids)
    missing_matched = len(raw_matched - complete_matched)

    vip_enabled = bool(payload["vip_enabled"])
    return {
        "ids": matched_ids,
        "xCols": x_columns,
        "yCols": y_columns,
        "X": x.tolist(),
        "Xraw": x_raw.tolist(),
        "Y": y.tolist(),
        "predictions": best_predictions.tolist(),
        "allPredictions": cv_predictions.tolist(),
        "metrics": [_metric(y[:, index], best_predictions[:, index]) for index in range(len(y_columns))],
        "scores": score_by_response,
        "bestComp": best_components,
        "finalModel": {"loadings": np.asarray(final_model["loadings"]).tolist(), "components": final_model["components"]},
        "predictorLabels": predictor_labels,
        "metadataLabels": metadata_labels,
        "metadataPredictors": metadata_predictors,
        "seed": int(payload["seed"]),
        "folds": fold_count,
        "repeats": repeats,
        "validation": validation,
        "groupCol": group_column,
        "preprocess": payload["preprocess"],
        "joined": len(matched_ids),
        "unmatchedX": max(0, len(spectra_by_id) - len(matched_ids)),
        "unmatchedY": max(0, len(traits_by_id) - len(matched_ids)),
        "blankIdX": blank_spectra_ids,
        "blankIdY": blank_trait_ids,
        "missingSamples": missing_matched,
        "missingX": missing_x,
        "missingY": missing_y,
        "selectedResponses": y_columns,
        "vipEnabled": vip_enabled,
        "heatmapEnabled": bool(payload["heatmap_enabled"]),
        "vipScores": [_vip(final_model, index, predictor_count) for index in range(len(y_columns))] if vip_enabled else None,
        "correlationMatrix": correlation_matrix,
        "correlationEnabled": bool(payload.get("correlation_enabled")),
        "id": id_column,
    }
