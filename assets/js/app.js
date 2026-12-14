/*
 * SPECTROLOGY ANALYSIS SOURCE — Python numerical engine, embedded for inspection.
 * -------------------------------------------------------------------------
 * This is the canonical model implementation. Keep the Python source in this
 * clearly marked section so ecologists and developers can inspect the exact
 * calculations without searching through interface and plotting code.
 *
 * The browser bridge below sends this string to Pyodide, which runs it in a
 * generated Web Worker. This keeps numerical work off the interface thread and
 * avoids requesting a local worker or Python file when index.html is opened
 * directly. Pyodide and NumPy are still downloaded from jsDelivr on first run.
 *
 * Model map (search for these function names in this Python block):
 *   run_analysis       input validation, sample alignment, fit orchestration
 *   _missing           shared missing-marker detection (including -9999)
 *   _id_map            sample-ID validation and row indexing
 *   _finite_matrix     numeric conversion with clear invalid-cell errors
 *   _preprocess        fold-safe mean centering or sample-wise SNV
 *   _fit_nipals        iterative NIPALS PLSR fit and latent loadings
 *   _predict           predictions at a requested component count
 *   _metric            response-level R², RMSE, bias, and related summaries
 *   _correlation_matrix raw-band Pearson r, p-values, and significance flags
 *   _encode_metadata   numeric/categorical covariate feature construction
 *   _scale_metadata_with_training fold-local covariate scaling
 *   _vip               Wold-style variable-importance-in-projection scores
 *   _folds_for_run     repeatable random or group-aware validation folds
 *   run_analysis       complete alignment, validation, model and output flow
 *
 * Analysis source begins below. It is intentionally plain Python inside a
 * JavaScript template string; edits here are the code executed by Pyodide.
 */
const CANOPY_PYTHON_ANALYSIS = String.raw`"""Numerical analysis engine for Spectrology's browser application.

The UI sends parsed tables and explicit model settings to this module through
Pyodide. This module owns complete-case alignment, PLSR/NIPALS, resampling,
metrics, optional Wold-style VIP scores, and optional Pearson band–trait
correlations. This source is embedded in app.js and written into Pyodide's
in-memory filesystem at runtime; no separate analysis.py download is needed.
The implementation is plain Python so it remains inspectable and can be
copied into a standalone Python project when desired.
"""

from __future__ import annotations

import math
import random
from collections import Counter
from typing import Any, Callable

import numpy as np


ProgressCallback = Callable[..., None]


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
    if mode == "vector":
        norms = np.linalg.norm(matrix, axis=1, keepdims=True)
        norms[norms < 1e-12] = 1.0
        return matrix / norms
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


def _regression_coefficients(model: dict[str, Any], components: int) -> np.ndarray:
    """Return the centered-X regression matrix for mapping new image pixels."""
    actual = min(components, model["components"])
    if actual < 1:
        return np.zeros((len(model["x_mean"]), len(model["y_mean"])), dtype=float)
    weights = np.column_stack(model["weights"][:actual])
    x_loadings = np.column_stack(model["x_loadings"][:actual])
    y_loadings = np.column_stack(model["y_loadings"][:actual])
    return weights @ np.linalg.solve(x_loadings.T @ weights, y_loadings.T)


def _predict(model: dict[str, Any], x: np.ndarray, components: int) -> np.ndarray:
    """Predict with the requested number of latent components."""
    try:
        coefficients = _regression_coefficients(model, components)
    except np.linalg.LinAlgError:
        return np.tile(model["y_mean"], (len(x), 1))
    return (x - model["x_mean"]) @ coefficients + model["y_mean"]


def _applicability_reference(model: dict[str, Any], x: np.ndarray, components: int) -> dict[str, Any] | None:
    """Build a transparent PLS-score and residual envelope for map-domain flags.

    The resulting ratios are spectral novelty diagnostics, not probabilities or
    prediction intervals. Their limits are empirical 95th percentiles of the
    fitted calibration samples and are recorded with the exported model.
    """
    actual = min(components, model["components"])
    if actual < 1 or x.shape[1] != len(model["x_mean"]):
        return None
    weights = np.column_stack(model["weights"][:actual])
    loadings = np.column_stack(model["x_loadings"][:actual])
    score_projection = weights @ np.linalg.pinv(loadings.T @ weights)
    centered = x - model["x_mean"]
    scores = centered @ score_projection
    score_mean = scores.mean(axis=0)
    score_scale = scores.std(axis=0, ddof=1)
    score_scale[~np.isfinite(score_scale) | (score_scale < 1e-12)] = 1.0
    t2 = np.sum(((scores - score_mean) / score_scale) ** 2, axis=1)
    q_residual = np.linalg.norm(centered - scores @ loadings.T, axis=1)
    t2_limit = max(float(np.percentile(t2, 95)), 1e-12)
    q_limit = max(float(np.percentile(q_residual, 95)), 1e-12)
    return {
        "score_projection": score_projection.tolist(),
        "x_loadings": loadings.tolist(),
        "score_mean": score_mean.tolist(),
        "score_scale": score_scale.tolist(),
        "t2_limit": t2_limit,
        "q_residual_limit": q_limit,
    "sample_t2_ratio": (t2 / t2_limit).tolist(),
    "sample_q_residual_ratio": (q_residual / q_limit).tolist(),
    "sample_novelty_ratio": np.maximum(t2 / t2_limit, q_residual / q_limit).tolist(),
        "reference_percentile": 95,
        "reference_samples": int(x.shape[0]),
        "method": "maximum of normalized PLS score distance (T2) and orthogonal spectral residual (Q)",
    }


def _metric(observed: np.ndarray, predicted: np.ndarray) -> dict[str, float | None]:
    """Report predictive R², Pearson r, RMSE, bias, and response range."""
    obs_ss = float(np.sum((observed - observed.mean()) ** 2))
    pred_ss = float(np.sum((predicted - predicted.mean()) ** 2))
    correlation = float(np.sum((observed - observed.mean()) * (predicted - predicted.mean())))
    r: float | None = correlation / math.sqrt(obs_ss * pred_ss) if obs_ss and pred_ss else None
    r_squared: float | None = 1.0 - float(np.sum((observed - predicted) ** 2)) / obs_ss if obs_ss else None
    errors = predicted - observed
    return {
        "r2": r_squared,
        "correlation": r,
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


def _scale_response_with_training(
    train: np.ndarray, test: np.ndarray, enabled: bool
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Standardize Y using training rows only and return its inverse transform."""
    if not enabled:
        center = np.zeros(train.shape[1], dtype=float)
        scale = np.ones(train.shape[1], dtype=float)
    else:
        center = train.mean(axis=0)
        scale = train.std(axis=0, ddof=1) if len(train) > 1 else np.ones(train.shape[1])
        scale[~np.isfinite(scale) | (scale < 1e-12)] = 1.0
    return (train - center) / scale, (test - center) / scale, center, scale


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


def _mean_abs_smd(left: np.ndarray, right: np.ndarray) -> float | None:
    """Return mean absolute standardized mean difference across predictor columns."""
    if len(left) < 2 or len(right) < 2:
        return None
    pooled = np.sqrt((left.var(axis=0, ddof=1) + right.var(axis=0, ddof=1)) / 2.0)
    pooled[~np.isfinite(pooled) | (pooled < 1e-12)] = 1.0
    return float(np.mean(np.abs((left.mean(axis=0) - right.mean(axis=0)) / pooled)))


def _pairwise_group_transfer(
    x: np.ndarray,
    y: np.ndarray,
    group_values: list[str],
    stratum_values: list[str] | None,
    inner_group_values: list[str] | None,
    requested_components: int,
    preprocess: str,
    response_standardize: bool,
    spectral_count: int,
    seed: int,
    progress_callback: ProgressCallback | None = None,
    progress_offset: int = 0,
    progress_total: int = 0,
) -> list[dict[str, Any]]:
    """Evaluate directed source-group → target-group transfer, tuning only on source rows.

    The final production calibration is fit separately on all rows by run_analysis.
    This diagnostic asks a narrower question: how well does a model trained within
    one site/species/domain predict each other group? Optional inner groups keep
    replicate plants or plots together while selecting the component count.
    """
    unique_groups = sorted(set(group_values))
    if len(unique_groups) < 2:
        raise ValueError("Pairwise transfer needs at least two distinct groups in the selected grouping column.")
    records: list[dict[str, Any]] = []
    rng = random.Random(seed)
    for source_number, source in enumerate(unique_groups, start=1):
        source_indices = [index for index, value in enumerate(group_values) if value == source]
        source_x, source_y = x[source_indices], y[source_indices]
        local_inner_groups = [inner_group_values[index] for index in source_indices] if inner_group_values else None
        if local_inner_groups:
            unique_inner = set(local_inner_groups)
            if len(unique_inner) < 2:
                raise ValueError(f"Source group {source!r} needs at least two within-source groups for component selection, or choose sample-level component selection.")
            inner_fold_count = min(5, len(unique_inner))
            inner_folds = _folds_for_run(len(source_indices), local_inner_groups, "inner_group", inner_fold_count, rng)
        else:
            inner_fold_count = min(5, len(source_indices))
            if inner_fold_count < 2:
                raise ValueError(f"Source group {source!r} has too few samples for component selection.")
            inner_folds = _folds_for_run(len(source_indices), [""] * len(source_indices), None, inner_fold_count, rng)
        smallest_train = min(len(source_indices) - len(fold) for fold in inner_folds)
        source_max_components = min(requested_components, x.shape[1], smallest_train - 2)
        if source_max_components < 1:
            raise ValueError(f"Source group {source!r} does not have enough independent samples to select PLS components. Reduce the within-source group count or use sample-level folds.")

        inner_prediction_sums = np.zeros((source_max_components, len(source_indices), y.shape[1]), dtype=float)
        inner_prediction_counts = np.zeros((source_max_components, len(source_indices)), dtype=float)
        for held in inner_folds:
            held_set = set(held)
            train = [index for index in range(len(source_indices)) if index not in held_set]
            x_train, x_test = source_x[train], source_x[held]
            x_train, x_test = _scale_metadata_with_training(x_train, x_test, spectral_count)
            if preprocess == "center":
                center = x_train.mean(axis=0)
                x_train, x_test = x_train - center, x_test - center
            y_train_scaled, _, y_center, y_scale = _scale_response_with_training(source_y[train], source_y[held], response_standardize)
            model = _fit_nipals(x_train, y_train_scaled, source_max_components)
            for component_count in range(1, source_max_components + 1):
                prediction = _predict(model, x_test, component_count) * y_scale + y_center
                inner_prediction_sums[component_count - 1, held, :] += prediction
                inner_prediction_counts[component_count - 1, held] += 1
        inner_predictions = inner_prediction_sums / np.maximum(1, inner_prediction_counts[:, :, None])
        response_scales = source_y.std(axis=0, ddof=1)
        response_scales[~np.isfinite(response_scales) | (response_scales < 1e-12)] = 1.0
        losses = [float(np.mean([
            np.sqrt(np.mean((inner_predictions[component, :, response] - source_y[:, response]) ** 2)) / response_scales[response]
            for response in range(y.shape[1])
        ])) for component in range(source_max_components)]
        selected_components = int(np.argmin(losses)) + 1
        source_cv_predictions = inner_predictions[selected_components - 1]
        source_cv_rmse = np.sqrt(np.mean((source_cv_predictions - source_y) ** 2, axis=0))

        source_x_scaled, _ = _scale_metadata_with_training(source_x, source_x, spectral_count)
        source_center = source_x_scaled.mean(axis=0) if preprocess == "center" else np.zeros(source_x_scaled.shape[1], dtype=float)
        source_x_final = source_x_scaled - source_center
        source_y_scaled, _, source_y_center, source_y_scale = _scale_response_with_training(source_y, source_y, response_standardize)
        source_model = _fit_nipals(source_x_final, source_y_scaled, selected_components)
        for target in unique_groups:
            if target == source:
                continue
            target_indices = [index for index, value in enumerate(group_values) if value == target]
            target_x, target_y = x[target_indices], y[target_indices]
            target_x, _ = _scale_metadata_with_training(source_x, target_x, spectral_count)
            if preprocess == "center":
                target_x = target_x - source_center
            prediction = _predict(source_model, target_x, selected_components) * source_y_scale + source_y_center
            spectral_shift = _mean_abs_smd(source_x[:, :spectral_count], x[target_indices, :spectral_count])
            for response_index in range(y.shape[1]):
                response_name = str(response_index)
                observed = target_y[:, response_index]
                predicted = prediction[:, response_index]
                overall = _metric(observed, predicted)
                source_label_sd = float(np.std(source_y[:, response_index], ddof=1)) if len(source_y) > 1 else 0.0
                target_label_sd = float(np.std(observed, ddof=1)) if len(observed) > 1 else 0.0
                pooled_label_sd = math.sqrt((source_label_sd ** 2 + target_label_sd ** 2) / 2.0)
                label_shift = abs(float(np.mean(observed) - np.mean(source_y[:, response_index]))) / pooled_label_sd if pooled_label_sd > 1e-12 else None
                records.append({"trainGroup": source, "testGroup": target, "stratum": "All target samples", "responseIndex": response_index, "n": int(len(observed)), "sourceN": int(len(source_indices)), "components": selected_components, "spectralShift": spectral_shift, "labelShift": label_shift, "sourceCvRmse": float(source_cv_rmse[response_index]), "transferRmseGap": float(overall["rmse"] - source_cv_rmse[response_index]), **overall})
                if stratum_values:
                    target_strata = [stratum_values[index] for index in target_indices]
                    source_strata = [stratum_values[index] for index in source_indices]
                    for stratum in sorted(set(target_strata)):
                        selected = [index for index, value in enumerate(target_strata) if value == stratum]
                        if not selected:
                            continue
                        metric = _metric(observed[selected], predicted[selected])
                        source_selected = [index for index, value in enumerate(source_strata) if value == stratum]
                        source_stratum_y = source_y[source_selected, response_index] if source_selected else np.asarray([], dtype=float)
                        target_stratum_y = observed[selected]
                        target_stratum_sd = float(np.std(target_stratum_y, ddof=1)) if len(target_stratum_y) > 1 else 0.0
                        source_stratum_sd = float(np.std(source_stratum_y, ddof=1)) if len(source_stratum_y) > 1 else 0.0
                        pooled_sd = math.sqrt((source_stratum_sd ** 2 + target_stratum_sd ** 2) / 2.0)
                        stratum_label_shift = abs(float(np.mean(target_stratum_y) - np.mean(source_stratum_y))) / pooled_sd if len(source_stratum_y) and pooled_sd > 1e-12 else None
                        stratum_spectral_shift = _mean_abs_smd(source_x[source_selected, :spectral_count], x[[target_indices[index] for index in selected], :spectral_count]) if source_selected else None
                        source_stratum_cv_rmse = (float(np.sqrt(np.mean((source_cv_predictions[source_selected, response_index] - source_stratum_y) ** 2)))
                                                  if source_selected else None)
                        records.append({"trainGroup": source, "testGroup": target, "stratum": stratum, "responseIndex": response_index, "n": int(len(selected)), "sourceN": int(len(source_indices)), "sourceStratumN": int(len(source_selected)), "components": selected_components, "spectralShift": stratum_spectral_shift, "labelShift": stratum_label_shift, "sourceCvRmse": source_stratum_cv_rmse, "transferRmseGap": (float(metric["rmse"] - source_stratum_cv_rmse) if source_stratum_cv_rmse is not None else None), **metric})
        if progress_callback:
            progress_callback(progress_offset + source_number, progress_total, "pairwise_transfer")
    return records


def _group_spectral_analysis(x_raw: np.ndarray, labels: list[str], preprocess: str, seed: int) -> dict[str, Any]:
    """Compare categorical groups with spectra, PCA, one-hot PLS-DA CV, and band ANOVA."""
    classes = sorted(set(labels))
    if len(classes) < 2:
        raise ValueError("Grouped spectral comparison needs at least two distinct categories.")
    if len(classes) > 50:
        raise ValueError("Grouped spectral comparison supports at most 50 categories; combine rare levels first.")
    counts = {label: labels.count(label) for label in classes}
    means, deviations = [], []
    for label in classes:
        values = x_raw[np.asarray([value == label for value in labels])]
        means.append(values.mean(axis=0).tolist())
        deviations.append((values.std(axis=0, ddof=1) if len(values) > 1 else np.zeros(values.shape[1])).tolist())
    centered = x_raw - x_raw.mean(axis=0, keepdims=True)
    u, singular, right_vectors = np.linalg.svd(centered, full_matrices=False)
    scores = np.zeros((len(labels), 2), dtype=float)
    axes = min(2, len(singular))
    if axes:
        scores[:, :axes] = u[:, :axes] * singular[:axes]
    variance = singular ** 2
    explained = (variance / variance.sum() if variance.sum() > 0 else variance).tolist()

    grand = x_raw.mean(axis=0)
    between = np.zeros(x_raw.shape[1], dtype=float)
    within = np.zeros(x_raw.shape[1], dtype=float)
    for label in classes:
        group = x_raw[np.asarray([value == label for value in labels])]
        between += len(group) * (group.mean(axis=0) - grand) ** 2
        if len(group) > 1:
            within += ((group - group.mean(axis=0)) ** 2).sum(axis=0)
    df_between, df_within = len(classes) - 1, len(labels) - len(classes)
    f_scores = (between / max(1, df_between)) / np.maximum(within / max(1, df_within), 1e-15)
    top_bands = np.argsort(f_scores)[::-1][:min(20, len(f_scores))]

    # Stratify folds across class labels so each held-out fold includes examples
    # from common classes whenever replication allows it.
    fold_count = min(5, min(counts.values()))
    accuracy, confusion = None, [[0 for _ in classes] for _ in classes]
    if fold_count >= 2 and len(labels) >= 6:
        randomizer = random.Random(seed)
        folds = [[] for _ in range(fold_count)]
        for label in classes:
            indices = [i for i, value in enumerate(labels) if value == label]
            randomizer.shuffle(indices)
            for position, index in enumerate(indices):
                folds[position % fold_count].append(index)
        predicted = [None] * len(labels)
        one_hot = np.asarray([[1.0 if label == candidate else 0.0 for candidate in classes] for label in labels])
        for held in folds:
            if not held:
                continue
            train = [i for i in range(len(labels)) if i not in set(held)]
            x_train, x_test = x_raw[train].copy(), x_raw[held].copy()
            if preprocess == "snv" or preprocess == "vector":
                x_train, x_test = _preprocess(x_train, preprocess), _preprocess(x_test, preprocess)
            center = x_train.mean(axis=0) if preprocess == "center" else np.zeros(x_train.shape[1])
            model = _fit_nipals(x_train - center, one_hot[train], min(5, len(train) - 1, x_raw.shape[1]))
            estimates = _predict(model, x_test - center, model["components"])
            for local, index in enumerate(held):
                predicted[index] = classes[int(np.argmax(estimates[local]))]
        if all(value is not None for value in predicted):
            for actual, estimate in zip(labels, predicted):
                confusion[classes.index(actual)][classes.index(estimate)] += 1
            accuracy = sum(confusion[i][i] for i in range(len(classes))) / len(labels)
    loadings = np.zeros((x_raw.shape[1], 2), dtype=float)
    if axes:
        loadings[:, :axes] = right_vectors[:axes, :].T
    return {"column": "", "classes": classes, "counts": [counts[label] for label in classes],
            "means": means, "standardDeviations": deviations, "scores": scores.tolist(),
            "explainedVariance": explained[:2], "loadings": loadings.tolist(), "bandF": [float(f_scores[i]) for i in top_bands],
            "bandIndexes": [int(i) for i in top_bands], "plsdaAccuracy": accuracy,
            "plsdaFolds": fold_count if accuracy is not None else 0, "confusion": confusion,
            "sampleCount": len(labels), "sampleLabels": labels, "sampleIds": []}


def _run_group_only(payload: dict[str, Any]) -> dict[str, Any]:
    spectra, traits, id_column = payload["spectra"], payload["traits"], payload["id"]
    source = "x" if payload["group_analysis_column"].startswith("x::") else "y"
    field = payload["group_analysis_column"][3:] if source == "x" else payload["group_analysis_column"]
    x_columns = payload["x_columns"]
    usable_x = [row for row in spectra["data"] if not _missing(row.get(id_column)) and
                not any(_missing(row.get(column)) for column in [*x_columns, *([field] if source == "x" else [])])]
    usable_y = [row for row in traits["data"] if not _missing(row.get(id_column)) and
                not _missing(row.get(field) if source == "y" else row.get(id_column))]
    x_map, duplicate_x = _id_map(usable_x, id_column)
    y_map, duplicate_y = _id_map(usable_y, id_column)
    duplicates = sorted(set(duplicate_x) | set(duplicate_y))
    if duplicates:
        raise ValueError("Repeated nonblank sample IDs: " + ", ".join(duplicates[:5]) + ".")
    ids = [key for key in x_map if key in y_map]
    if len(ids) < 5:
        raise ValueError(f"Only {len(ids)} complete matched samples remain; at least 5 are needed.")
    x_rows = [x_map[key] for key in ids]
    group_rows = x_rows if source == "x" else [y_map[key] for key in ids]
    labels = [str(row.get(field, "")).strip() for row in group_rows]
    if len(set(labels)) < 2:
        raise ValueError("The selected comparison trait needs at least two distinct groups.")
    x_raw = _finite_matrix(x_rows, x_columns, "spectral")
    grouped = _group_spectral_analysis(x_raw, labels, payload["preprocess"], int(payload["seed"]))
    grouped["column"] = ("Spectral table · " if source == "x" else "") + field
    grouped["sampleIds"] = ids
    return {"groupOnly": True, "groupAnalysis": grouped, "ids": ids, "xCols": x_columns,
            "id": id_column, "groupAnalysisColumnKey": payload["group_analysis_column"],
            "groupCount": len(set(labels)), "seed": int(payload["seed"]),
            "preprocess": payload["preprocess"], "numpyVersion": np.__version__}

def run_analysis(payload: dict[str, Any], progress_callback: ProgressCallback | None = None) -> dict[str, Any]:
    """Align complete cases, fit PLSR across CV folds, select components, and return plots' data."""
    spectra = payload["spectra"]
    traits = payload["traits"]
    id_column = payload["id"]
    x_columns = payload["x_columns"]
    y_columns = payload["y_columns"]
    metadata_predictors = payload.get("metadata_predictors", [])
    group_analysis_column = payload.get("group_analysis_column") or None
    group_analysis_source = "x" if group_analysis_column and group_analysis_column.startswith("x::") else "y"
    group_analysis_field = group_analysis_column[3:] if group_analysis_source == "x" else group_analysis_column
    if payload.get("group_only"):
        if not group_analysis_column:
            raise ValueError("Choose a categorical trait before running a group-only comparison.")
        return _run_group_only(payload)
    metadata_columns = [item["column"] for item in metadata_predictors]
    group_column = payload.get("group_column") or None
    group_source = "x" if group_column and group_column.startswith("x::") else "y"
    group_field = group_column[3:] if group_source == "x" else group_column
    group_label = f"Spectral table · {group_field}" if group_source == "x" else group_field
    required_spectra = [id_column, *x_columns, *metadata_columns, *([group_field] if group_column and group_source == "x" else []), *([group_analysis_field] if group_analysis_column and group_analysis_source == "x" else [])]
    required_traits = [id_column, *y_columns, *([group_field] if group_column and group_source == "y" else []), *([group_analysis_field] if group_analysis_column and group_analysis_source == "y" else [])]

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
    group_analysis_rows = x_rows if group_analysis_source == "x" else y_rows
    group_analysis_labels = ([str(row.get(group_analysis_field, "")).strip() for row in group_analysis_rows] if group_analysis_column else [])
    if group_analysis_column and len(set(group_analysis_labels)) < 2:
        raise ValueError("The selected comparison trait needs at least two distinct groups.")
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
    # Mean centering is learned inside each training fold; row-wise SNV/vector
    # transforms can be applied independently before folds are constructed.
    spectral_x = x_raw.copy() if payload["preprocess"] == "center" else _preprocess(x_raw, payload["preprocess"])
    x = np.column_stack((spectral_x, metadata_raw)) if metadata_raw.shape[1] else spectral_x

    sample_count, predictor_count = x.shape
    spectral_count = len(x_columns)
    predictor_labels = [*x_columns, *metadata_labels]
    group_rows = x_rows if group_source == "x" else y_rows
    group_values = [str(row[group_field]).strip() for row in group_rows] if group_column else [""] * sample_count
    unique_groups = set(group_values) if group_column else set()
    transfer_enabled = bool(payload.get("pairwise_transfer_enabled"))
    transfer_strata_column = payload.get("transfer_strata_column") or None
    transfer_inner_group_column = payload.get("transfer_inner_group_column") or None
    strata_source = "x" if transfer_strata_column and transfer_strata_column.startswith("x::") else "y"
    strata_field = transfer_strata_column[3:] if strata_source == "x" else transfer_strata_column
    inner_source = "x" if transfer_inner_group_column and transfer_inner_group_column.startswith("x::") else "y"
    inner_field = transfer_inner_group_column[3:] if inner_source == "x" else transfer_inner_group_column
    transfer_strata_rows = x_rows if strata_source == "x" else y_rows
    transfer_inner_rows = x_rows if inner_source == "x" else y_rows
    transfer_strata_values = ([str(row.get(strata_field, "")).strip() or "(missing)" for row in transfer_strata_rows]
                              if transfer_strata_column else None)
    transfer_inner_groups = ([str(row.get(inner_field, "")).strip() for row in transfer_inner_rows]
                             if transfer_inner_group_column else None)
    if transfer_enabled and not group_column:
        raise ValueError("Choose a grouping column such as site or species before running pairwise transfer.")
    if transfer_enabled and transfer_inner_groups and any(_missing(value) for value in transfer_inner_groups):
        raise ValueError(f"The selected within-source grouping field {inner_field!r} has missing values among matched rows. Fill those values or choose sample-level component selection.")
    if group_column and len(unique_groups) < 2:
        raise ValueError("The selected grouping column needs at least two distinct groups.")
    cv_group_column = group_column
    if transfer_enabled and len(unique_groups) == 2:
        # Two groups are enough for A→B and B→A transfer, but not for nested
        # grouped CV. Keep the ordinary nested estimate sample-wise in this case.
        cv_group_column = None
    elif group_column and len(unique_groups) < 3:
        raise ValueError("Nested grouped validation needs at least three distinct groups. Pairwise transfer supports two groups.")
    validation = payload["validation"]
    response_standardize = bool(payload.get("response_standardize", True))
    fold_count = sample_count if validation == "loo" and not cv_group_column else (
        len(unique_groups) if validation == "loo" else min(int(payload["folds"]), len(unique_groups) if cv_group_column else sample_count)
    )
    if fold_count < 2:
        raise ValueError("Cross-validation needs at least two folds or groups.")
    repeats = 1 if validation == "loo" else int(payload["repeats"])
    max_components = min(int(payload["components"]), sample_count - 2, predictor_count)
    if max_components < 1:
        raise ValueError("Too few samples or spectral bands for the requested model.")

    # Inner repeated CV chooses the final component count on the complete table.
    # Its predictions are retained for the component diagnostic, not reported as
    # an unbiased performance estimate.
    prediction_sums = np.zeros((max_components, sample_count, len(y_columns)), dtype=float)
    prediction_counts = np.zeros((max_components, sample_count), dtype=float)
    randomizer = random.Random(int(payload["seed"]))
    validation_fold_total = repeats * fold_count
    transfer_source_total = len(unique_groups) if transfer_enabled else 0
    total_folds = validation_fold_total + transfer_source_total

    for _repeat in range(repeats):
        folds = _folds_for_run(sample_count, group_values, cv_group_column, fold_count, randomizer)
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
            y_train_scaled, _, y_center, y_scale = _scale_response_with_training(y_train, y[held_indices], response_standardize)
            model = _fit_nipals(x_train, y_train_scaled, max_components)
            for component_count in range(1, max_components + 1):
                prediction = _predict(model, x_test, component_count) * y_scale + y_center
                prediction_sums[component_count - 1, held_indices, :] += prediction
                prediction_counts[component_count - 1, held_indices] += 1

    cv_predictions = prediction_sums / np.maximum(1, prediction_counts[:, :, None])
    score_by_response = [
        [_metric(y[:, response], prediction[:, response]) for prediction in cv_predictions]
        for response in range(len(y_columns))
    ]
    response_scales = y.std(axis=0, ddof=1)
    response_scales[~np.isfinite(response_scales) | (response_scales < 1e-12)] = 1.0
    average_rmse = [float(np.mean([
        score_by_response[response][component]["rmse"] / response_scales[response]
        for response in range(len(y_columns))
    ])) for component in range(max_components)]
    best_component_index = int(np.argmin(average_rmse))
    best_components = best_component_index + 1

    # Outer folds provide held-out predictions. For each outer training set,
    # inner CV selects its component count; no outer-held sample contributes to
    # that choice. Group IDs stay intact in both resampling layers.
    outer_sum = np.zeros((sample_count, len(y_columns)), dtype=float)
    outer_counts = np.zeros(sample_count, dtype=float)
    outer_components: list[int] = []
    outer_randomizer = random.Random(int(payload["seed"]) + 1)
    for _repeat in range(repeats):
        outer_folds = _folds_for_run(sample_count, group_values, cv_group_column, fold_count, outer_randomizer)
        for held_indices in outer_folds:
            held_set = set(held_indices)
            train_indices = [index for index in range(sample_count) if index not in held_set]
            x_outer, y_outer = x[train_indices], y[train_indices]
            outer_groups = [group_values[index] for index in train_indices] if cv_group_column else [""] * len(train_indices)
            inner_group_count = len(set(outer_groups)) if cv_group_column else len(train_indices)
            inner_fold_count = min(5, inner_group_count)
            if inner_fold_count < 2:
                raise ValueError("Nested validation needs at least three samples or groups. Use more independent groups, or select an independent test set in a future run.")
            inner_sum = np.zeros((max_components, len(train_indices), len(y_columns)), dtype=float)
            inner_counts = np.zeros((max_components, len(train_indices)), dtype=float)
            inner_randomizer = random.Random(int(payload["seed"]) + len(outer_components) + 17)
            inner_folds = _folds_for_run(len(train_indices), outer_groups, cv_group_column, inner_fold_count, inner_randomizer)
            for inner_held in inner_folds:
                inner_held_set = set(inner_held)
                inner_train = [index for index in range(len(train_indices)) if index not in inner_held_set]
                ix_train, ix_test = x_outer[inner_train], x_outer[inner_held]
                iy_train, iy_test = y_outer[inner_train], y_outer[inner_held]
                ix_train, ix_test = _scale_metadata_with_training(ix_train, ix_test, spectral_count)
                if payload["preprocess"] == "center":
                    inner_mean = ix_train.mean(axis=0)
                    ix_train, ix_test = ix_train - inner_mean, ix_test - inner_mean
                iy_scaled, _, iy_center, iy_scale = _scale_response_with_training(iy_train, iy_test, response_standardize)
                inner_model = _fit_nipals(ix_train, iy_scaled, max_components)
                for component_count in range(1, max_components + 1):
                    inner_prediction = _predict(inner_model, ix_test, component_count) * iy_scale + iy_center
                    inner_sum[component_count - 1, inner_held, :] += inner_prediction
                    inner_counts[component_count - 1, inner_held] += 1
            inner_predictions = inner_sum / np.maximum(1, inner_counts[:, :, None])
            selection_scale = y_outer.std(axis=0, ddof=1)
            selection_scale[~np.isfinite(selection_scale) | (selection_scale < 1e-12)] = 1.0
            inner_losses = [float(np.mean([
                np.sqrt(np.mean((inner_predictions[component, :, response] - y_outer[:, response]) ** 2)) / selection_scale[response]
                for response in range(len(y_columns))
            ])) for component in range(max_components)]
            chosen = int(np.argmin(inner_losses)) + 1
            outer_components.append(chosen)
            ox_train, ox_test = x_outer, x[held_indices]
            ox_train, ox_test = _scale_metadata_with_training(ox_train, ox_test, spectral_count)
            if payload["preprocess"] == "center":
                outer_mean = ox_train.mean(axis=0)
                ox_train, ox_test = ox_train - outer_mean, ox_test - outer_mean
            oy_scaled, _, oy_center, oy_scale = _scale_response_with_training(y_outer, y[held_indices], response_standardize)
            outer_model = _fit_nipals(ox_train, oy_scaled, chosen)
            outer_sum[held_indices, :] += _predict(outer_model, ox_test, chosen) * oy_scale + oy_center
            outer_counts[held_indices] += 1
            if progress_callback:
                progress_callback(len(outer_components), total_folds)

    best_predictions = outer_sum / np.maximum(1, outer_counts[:, None])
    pairwise_transfers = _pairwise_group_transfer(
        x, y, group_values, transfer_strata_values, transfer_inner_groups,
        int(payload["components"]), payload["preprocess"], response_standardize,
        spectral_count, int(payload["seed"]) + 7919, progress_callback,
        validation_fold_total, total_folds
    ) if transfer_enabled else []
    final_x, _ = _scale_metadata_with_training(x, x, spectral_count)
    if payload["preprocess"] == "center":
        final_x = _preprocess(final_x, "center")
    final_y_scaled, _, final_y_center, final_y_scale = _scale_response_with_training(y, y, response_standardize)
    final_model = _fit_nipals(final_x, final_y_scaled, best_components)
    map_coefficients = _regression_coefficients(final_model, best_components) * final_y_scale[None, :]
    model_y_mean = final_y_center + final_model["y_mean"] * final_y_scale
    # Applicability is defined on spectral predictors only. Mixed spectral and
    # field-covariate models do not export a spectral-domain reference because
    # the auxiliary fields may not be present for every mapped pixel.
    applicability_reference = _applicability_reference(final_model, final_x[:, :spectral_count], best_components) if not metadata_labels else None
    spectral_center = x_raw.mean(axis=0) if payload["preprocess"] == "center" else np.zeros(spectral_count, dtype=float)
    original_x_ids = {str(row.get(id_column, "")).strip() for row in spectra["data"] if not _missing(row.get(id_column))}
    original_y_ids = {str(row.get(id_column, "")).strip() for row in traits["data"] if not _missing(row.get(id_column))}
    raw_matched = original_x_ids & original_y_ids
    complete_matched = set(matched_ids)
    missing_matched = len(raw_matched - complete_matched)

    vip_enabled = bool(payload["vip_enabled"])
    grouped_analysis = _group_spectral_analysis(x_raw, group_analysis_labels, payload["preprocess"], int(payload["seed"])) if group_analysis_column else None
    if grouped_analysis:
        grouped_analysis["column"] = f"Spectral table · {group_analysis_field}" if group_analysis_source == "x" else group_analysis_field
        grouped_analysis["sampleIds"] = matched_ids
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
        "finalModel": {"loadings": np.asarray(final_model["loadings"]).tolist(), "components": final_model["components"], "coefficients": map_coefficients.tolist(), "xMean": final_model["x_mean"].tolist(), "yMean": model_y_mean.tolist(), "spectralCenter": spectral_center.tolist()},
        "applicability": applicability_reference,
        "applicabilitySamples": ([{"sample_id": str(sample_id),
                                   "t2_ratio": applicability_reference["sample_t2_ratio"][index],
                                   "q_residual_ratio": applicability_reference["sample_q_residual_ratio"][index],
                                   "novelty_ratio": applicability_reference["sample_novelty_ratio"][index]}
                                  for index, sample_id in enumerate(matched_ids)] if applicability_reference else []),
        "predictorLabels": predictor_labels,
        "metadataLabels": metadata_labels,
        "metadataPredictors": metadata_predictors,
        "seed": int(payload["seed"]),
        "folds": fold_count,
        "repeats": repeats,
        "validation": validation,
        "evaluationValidation": "nested-" + validation,
        "responseStandardize": response_standardize,
        "outerComponentCounts": outer_components,
        "groupCol": group_label if group_column else None,
        "groupCount": len(unique_groups),
        "cvGroupCol": group_label if cv_group_column else None,
        "pairwiseTransfers": pairwise_transfers,
        "pairwiseTransferEnabled": transfer_enabled,
        "transferStrataColumn": (f"Spectral table · {strata_field}" if strata_source == "x" else strata_field) if transfer_strata_column else None,
        "transferStrataKey": transfer_strata_column,
        "transferInnerGroupColumn": (f"Spectral table · {inner_field}" if inner_source == "x" else inner_field) if transfer_inner_group_column else None,
        "transferInnerGroupKey": transfer_inner_group_column,
        "groupColumnKey": group_column,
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
        "groupAnalysis": grouped_analysis,
        "id": id_column,
        "numpyVersion": np.__version__,
    }
`;

(() => {
  // App bootstrap: keep the analysis state in memory; source files stay in this browser.
  const $ = (s) => document.querySelector(s);
  // The guided-examples page shares only the hero art; skip workbench-only setup there.
  if (!$('#runModel')) { initAsciiLandscapes(); return; }
  const { ensureGeoTIFF, inspectGeoTIFF, wavelengthNm } = window.SpectrologyGeoTIFF;
  window.addEventListener('error',event=>{const message=$('#runReadiness');if(message)message.textContent=`App error: ${event.message||'Could not initialize the analysis controls.'}`;});
  const state = { spectra: null, traits: null, combinedTable:false, result: null, files: {}, inputFiles:{spectra:null,traits:null}, manifest: null, raster: null, mapResult: null, uploadState: {spectra:'empty',traits:'empty'}, responseUnits:{}, batchQueue:[], batchExports:[], batchProgress:null, activeRunConfig:null };
  function setOutputVisibility(visible,include=[]){const results=$('#results');if(!results)return;results.hidden=!visible;results.setAttribute('aria-hidden',String(!visible));results.style.display=visible?'':'none';results.classList.toggle('has-analysis',visible);const cards=[...document.querySelectorAll('.output-card')];cards.forEach(card=>{card.hidden=true;});if(visible)include.forEach(selector=>{document.querySelectorAll(selector).forEach(card=>{if(card.classList.contains('output-card'))card.hidden=false;});});}
  function hideResults(){setOutputVisibility(false);const custom=$('#customAnalysis');if(custom)custom.hidden=true;}
  function showResults(include=[]){setOutputVisibility(true,include);}
  // The post-PLSR pipeline is available only through the loopback Spectrology Local service.
  let customScriptName = '', customScriptSource = '', customLocalReady = false, customJobRunning = false, customDownloadUrl = '';
  function updateCustomPipelineVisibility(){const section=$('#customAnalysis');if(section)section.hidden=!(customLocalReady&&state.result&&!state.result.groupOnly&&state.manifest);}
  // TRY releases are user supplied and stay in memory; this index is limited to the
  // species, trait values, units, dataset IDs, and citations needed for the lookup UI.
  const numeric = (v) => v !== '' && v != null && Number.isFinite(Number(v));
  const esc = (s) => String(s).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
  // CSV ingestion: detect delimiters and normalize imported text before building row objects.
  function findDelimiter(text){const first=text.split(/\r?\n/).find(line=>line.trim())||'';const counts={',':0,'\t':0,';':0};let quoted=false;for(let i=0;i<first.length;i++){const c=first[i];if(c==='"'&&first[i+1]==='"'){i++;continue;}if(c==='"')quoted=!quoted;else if(!quoted&&Object.hasOwn(counts,c))counts[c]++;}return Object.entries(counts).sort((a,b)=>b[1]-a[1])[0][1]?Object.entries(counts).sort((a,b)=>b[1]-a[1])[0][0]:',';}
  function normalizeCSVValue(value,delimiter){const v=value.trim().replace(/^\uFEFF/,'');return delimiter!==','&&/^[+-]?\d+,\d+(?:[eE][+-]?\d+)?$/.test(v)?v.replace(',','.'):v;}
  async function parseCSV(text,onProgress=()=>{}) {
    const delimiter=findDelimiter(text);const rows=[];let row=[],cell='',quoted=false,lastYield=0;
    for(let i=0;i<text.length;i++){
      const c=text[i];
      if(quoted){if(c==='"'&&text[i+1]==='"'){cell+='"';i++;}else if(c==='"')quoted=false;else cell+=c;}
      else if(c==='"')quoted=true;
      else if(c===delimiter){row.push(normalizeCSVValue(cell,delimiter));cell='';}
      else if(c==='\n'||c==='\r'){if(c==='\r'&&text[i+1]==='\n')i++;row.push(normalizeCSVValue(cell,delimiter));if(row.some(x=>x!==''))rows.push(row);row=[];cell='';}
      else cell+=c;
      if(i-lastYield>=350000){lastYield=i;onProgress(Math.min(95,Math.round(i/text.length*95)));await new Promise(resolve=>requestAnimationFrame(resolve));}
    }
    row.push(normalizeCSVValue(cell,delimiter));if(row.some(x=>x!==''))rows.push(row);
    if(rows.length<2)throw Error('CSV needs a header row and at least one data row.');
    const headers=rows[0].map((h,i)=>h||`column_${i+1}`);if(new Set(headers).size!==headers.length)throw Error('Column names must be unique.');
    const data=rows.slice(1).map((r,i)=>{while(r.length>headers.length&&r.at(-1)==='')r.pop();if(r.length>headers.length)throw Error(`Row ${i+2} has ${r.length} values; expected ${headers.length}. Check for an extra delimiter or malformed quoted field.`);while(r.length<headers.length)r.push('');return Object.fromEntries(headers.map((h,j)=>[h,r[j]]));});
    onProgress(100);return {headers,data};
  }
  // Input metadata and quality checks: establish the join key and wavelength/band axis.
  function setNotice(message,type=''){const n=$('#validationNotice');n.textContent=message;n.className=`notice ${type}`;n.hidden=false;}
  function clearNotice(){$('#validationNotice').hidden=true;}
  function detectId(table){if(!table)return '';const named=table.headers.find(h=>/^(sample_?id|plot_?id|id|specimen_?id)$/i.test(h));if(named)return named;return table.headers.find(h=>!/(species|taxon|genus|family|treatment|condition|community|functional.?group)/i.test(h)&&table.data.some(r=>r[h]!==''&&!numeric(r[h])))||'';}
  function parseBandHeader(header){
    const raw=String(header).trim();
    const band=raw.match(/^(?:band|b)[ _-]*(\d+)$/i);
    if(band)return {value:Number(band[1]),unit:'index',isIndex:true};
    const match=raw.match(/^(?:(?:x|λ|lambda|wave(?:length)?|wl|wavenumber|wn)[\s:_=-]*)?([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?)\s*(?:\(([^)]+)\)|((?:cm\s*(?:\^?\s*-?1|⁻¹|−1)|1\s*\/\s*cm|nanometers?|nm|micrometers?|micrometres?|[µμu]m|microns?)))?$/i);
    if(!match)return null;
    const value=Number(match[1]),unitText=(match[2]||match[3]||'').toLowerCase().replace(/\s/g,'');
    let unit='';
    if(/cm|1\/cm/.test(unitText))unit='cm1';else if(/µm|μm|um|micron|micromet(er|re)/.test(unitText))unit='um';else if(/nm|nanometer/.test(unitText))unit='nm';
    return Number.isFinite(value)?{value,unit,isIndex:false}:null;
  }
  /** Convert header labels to a consistent spectral axis and identify the instrument domain. */
  function bandAxis(table,id,choice='auto'){
    if(!table||!table.data.length)throw Error('Load the spectral table before selecting its band axis.');
    const numericColumns=getNumericColumns(table,id),labeledColumns=table.headers.filter(h=>h!==id&&parseBandHeader(h));
    if(choice==='index'){
      const labeledBands=labeledColumns.filter(h=>parseBandHeader(h).isIndex);
      const columns=labeledBands.length>=2?labeledBands:numericColumns;
      if(columns.length<2)throw Error('Band order mode needs at least two numeric spectral columns.');
      return {columns,values:columns.map((_,i)=>i+1),unit:'index',axisLabel:'Band index',domains:['Band order · wavelength not specified']};
    }
    const parsed=(labeledColumns.length>=2?labeledColumns:numericColumns).map(h=>({header:h,info:parseBandHeader(h)})).filter(x=>x.info);
    if(parsed.length<2){
      const numericBands=numericColumns.filter(header=>header!==id);
      if(numericBands.length<2)throw Error(`No spectral bands detected. This table has no numeric wavelength columns${table.headers.length===1?` and contains only “${table.headers[0]}” (likely sample IDs)`:''}. Upload the spectral measurement table, with one sample per row and numeric wavelength/band columns such as 400 nm or Band_1.`);
      throw Error('Could not identify at least two numeric spectral bands. Use physical wavelength/wavenumber headers, or choose “Band order” when columns are named channels.');
    }
    const indexCount=parsed.filter(x=>x.info.isIndex).length;
    if(indexCount&&indexCount!==parsed.length)throw Error('Band index labels and physical wavelength labels are mixed. Use one axis type per spectral file.');
    if(indexCount){if(choice!=='auto')throw Error('These headers are band labels without physical wavelengths. Choose “Band order · no physical units”.');return {columns:parsed.map(x=>x.header),values:parsed.map(x=>x.info.value),unit:'index',axisLabel:'Band index',domains:['Band order · wavelength not specified']};}
    const explicit=[...new Set(parsed.map(x=>x.info.unit).filter(Boolean))];
    if(parsed.some(x=>x.info.unit==='index'))throw Error('Numeric headers labeled as bands cannot be interpreted as a physical wavelength axis. Choose “Band order” or correct the headers.');
    if(choice==='auto'&&explicit.length>1)throw Error('Band headers contain mixed axis units. Convert the headers to one unit or choose a consistent axis.');
    if(choice!=='auto'&&explicit.some(unit=>unit!==choice))throw Error('The selected axis unit conflicts with units written in the band headers. Set the matching unit or correct the headers.');
    let unit=choice==='auto'?explicit[0]:choice;
    const vals=parsed.map(x=>x.info.value),lo=Math.min(...vals),hi=Math.max(...vals);
    if(!unit){
      if(lo>=0.05&&hi<=50)unit='um';
      else if(lo>=100&&hi<=2500)unit='nm';
      else throw Error(`Band headers span ${fmt(lo,3)}–${fmt(hi,3)} with no unit suffix. Select nm, µm, or cm⁻¹ in Spectral axis units before running.`);
    }
    const axisLabel=unit==='nm'?'Wavelength (nm)':unit==='um'?'Wavelength (µm)':'Wavenumber (cm⁻¹)';
    if(unit==='cm1'&&vals.some(v=>v<=0))throw Error('Wavenumber headers must be greater than zero.');
    const nm=vals.map(v=>unit==='nm'?v:unit==='um'?v*1000:1e7/v);
    const nlo=Math.min(...nm),nhi=Math.max(...nm),bands=[['UV',100,400],['Visible',400,700],['NIR',700,1400],['SWIR',1400,3000],['Mid-IR',3000,8000],['Long-wave IR',8000,15000],['Far-IR',15000,Infinity]];
    const domains=bands.filter(([,a,b])=>nhi>=a&&nlo<b).map(([name])=>name);
    return {columns:parsed.map(x=>x.header),values:vals,unit,axisLabel,domains:domains.length?domains:['Outside common UV–IR ranges'],min:lo,max:hi};
  }
  // Preserve chosen fields while rebuilding ID, response, and optional metadata controls.
  function metadataTypeHint(table,column){
    const values=table.data.map(row=>String(row[column]??'').trim()).filter(value=>!isMissingValue(value));
    const categoricalName=/(species|taxon|categor|class|group|site|plot|treatment|block|type|_id$|id$)/i.test(column);
    return values.length&&values.every(numeric)&&!categoricalName?'numeric':'categorical';
  }
  function selectedMetadataPredictors(){
    const id=$('#idColumn')?.value||autoSharedId(state.spectra,state.traits);
    const responses=new Set(selectedResponses(id));
    return [...($('#metadataColumns')?.querySelectorAll('input.metadata-check:checked')||[])].filter(input=>!responses.has(input.value)).map(input=>({column:input.value,kind:input.closest('.metadata-option').querySelector('select').value}));
  }
  function updateIdOptions(){
    const sel=$('#idColumn'),prior=sel.value,s=state.spectra,t=state.traits,oldMetadata=new Map(selectedMetadataPredictors().map(item=>[item.column,item]));

    sel.innerHTML='<option value="">Auto-detect</option>';
    const opts=[...new Set([...(s?s.headers.filter(h=>!numeric(h)):[]),...(t?t.headers.filter(h=>!numeric(h)):[])].filter(Boolean))];
    opts.forEach(value=>sel.add(new Option(value,value)));if(opts.includes(prior))sel.value=prior;
    const id=sel.value||autoSharedId(s,t)||detectId(s)||detectId(t);
    const analysisSelect=$('#groupAnalysisColumn'),analysisPrior=analysisSelect.value;analysisSelect.innerHTML='<option value="">Off · use standard trait analysis</option>';
    const analysisOptions=[];
    if(t)t.headers.filter(h=>h!==id&&t.data.some(row=>!isMissingValue(row[h]))&&metadataTypeHint(t,h)==='categorical').forEach(h=>analysisOptions.push({label:h,value:h}));
    if(s){let bandHeaders=new Set();try{bandHeaders=new Set(bandAxis(s,id,$('#axisUnits').value).columns);}catch{}s.headers.filter(h=>h!==id&&!bandHeaders.has(h)&&s.data.some(row=>!isMissingValue(row[h]))&&metadataTypeHint(s,h)==='categorical').forEach(h=>analysisOptions.push({label:`Spectral table · ${h}`,value:`x::${h}`}));}
    analysisOptions.forEach(option=>analysisSelect.add(new Option(option.label,option.value)));if(analysisOptions.some(option=>option.value===analysisPrior))analysisSelect.value=analysisPrior;
    const group=$('#groupColumn'),groupPrior=group.value;group.innerHTML='<option value="">No grouping · random split</option>';
    const groupOpts=t?t.headers.filter(h=>h!==id&&t.data.some(row=>row[h]!==''&&(!numeric(row[h])||/(species|taxon|group|site|plot|block|treatment)/i.test(h)))):[];
    groupOpts.forEach(value=>group.add(new Option(value,value)));if(groupOpts.includes(groupPrior))group.value=groupPrior;
    const spectraGroupOpts=s?s.headers.filter(h=>h!==id&&s.data.some(row=>row[h]!==''&&(!numeric(row[h])||/(species|taxon|group|site|plot|block|treatment)/i.test(h)))):[];
    spectraGroupOpts.forEach(value=>group.add(new Option(`Spectral table · ${value}`,`x::${value}`)));if(spectraGroupOpts.includes(groupPrior.replace(/^x::/,''))&&groupPrior.startsWith('x::'))group.value=groupPrior;
    const transferOptions=[...groupOpts.filter(value=>!selectedResponses(id).includes(value)),...spectraGroupOpts.map(value=>`x::${value}`)];
    const transferStrata=$('#transferStrata'),oldStrata=transferStrata.value;transferStrata.innerHTML='<option value="">All target samples</option>';
    transferOptions.filter(value=>value!==group.value).forEach(value=>transferStrata.add(new Option(value.startsWith('x::')?`Spectral table · ${value.slice(3)}`:value,value)));if(transferOptions.includes(oldStrata))transferStrata.value=oldStrata;
    const transferInner=$('#transferInnerGroup'),oldInner=transferInner.value;transferInner.innerHTML='<option value="">Sample-level folds</option>';
    transferOptions.filter(value=>value!==group.value).forEach(value=>transferInner.add(new Option(value.startsWith('x::')?`Spectral table · ${value.slice(3)}`:value,value)));if(transferOptions.includes(oldInner)&&oldInner!==group.value)transferInner.value=oldInner;
    const response=$('#responseColumns');
    if(response){
      $('#responseHelp').textContent='Choose measured numeric outcomes to predict from spectra (for example, leaf nitrogen or water content). PLSR predicts numeric values; use the categorical response/group selector for labels such as species or treatment. Units in headers such as leaf_N [mg/g] are detected automatically; verify them against the source documentation.';
      const old=selectedResponses(id);selectedResponseUnits();let responseBands=new Set();if(state.combinedTable&&s){try{responseBands=new Set(bandAxis(s,id,$('#axisUnits').value).columns);}catch{}}const numericTraits=t?t.headers.filter(h=>h!==id&&!responseBands.has(h)&&t.data.some(row=>numeric(row[h]))):[];response.innerHTML='';
      if(!numericTraits.length)response.innerHTML='<span class="response-empty">No numeric outcomes found. Categorical labels can be selected in the group comparison above.</span>';
      numericTraits.forEach(value=>{const label=document.createElement('label');label.className='response-option';const input=document.createElement('input');input.type='checkbox';input.value=value;input.checked=old.includes(value)||(!old.length&&value===numericTraits[0]);input.addEventListener('change',updateStatus);const text=document.createElement('span');text.className='response-name';text.textContent=value;const unit=document.createElement('input');unit.type='text';unit.className='response-unit';unit.dataset.response=value;unit.value=state.responseUnits[value]??headerUnit(value);unit.placeholder='unit';unit.title=`Measurement unit for ${value}`;unit.setAttribute('aria-label',`Measurement unit for ${value}`);unit.addEventListener('input',()=>{state.responseUnits[value]=unit.value.trim();});label.append(input,text,unit);response.append(label);});
    }
    const metadata=$('#metadataColumns');
    if(metadata){
      metadata.innerHTML='';
      if(!s){metadata.innerHTML='<span class="response-empty">Upload a spectral table to choose optional predictors.</span>';return;}
      let spectral=new Set(s.headers.filter(header=>header!==id&&parseBandHeader(header)));
      try{spectral=new Set(bandAxis(s,id,$('#axisUnits').value).columns);}catch{}
      const candidates=s.headers.filter(header=>header!==id&&!spectral.has(header)&&s.data.some(row=>!isMissingValue(row[header])));
      if(!candidates.length){metadata.innerHTML='<span class="response-empty">No additional non-spectral columns found.</span>';return;}
      candidates.forEach(column=>{const previous=oldMetadata.get(column),kind=previous?.kind||metadataTypeHint(s,column),label=document.createElement('label');label.className='metadata-option';const input=document.createElement('input');input.type='checkbox';input.className='metadata-check';input.value=column;input.checked=Boolean(previous);input.setAttribute('aria-label',`Use ${column} as an additional predictor`);input.addEventListener('change',updateStatus);const name=document.createElement('span');name.className='metadata-name';name.textContent=column;const type=document.createElement('select');type.className='metadata-kind';type.setAttribute('aria-label',`Encoding for ${column}`);type.add(new Option('Numeric','numeric'));type.add(new Option('Categorical','categorical'));type.value=kind;type.addEventListener('change',updateStatus);label.append(input,name,type);metadata.append(label);});
    }
  }
  function getNumericColumns(table,exclude=''){return table?table.headers.filter(h=>h!==exclude&&table.data.some(row=>numeric(row[h]))):[];}
  // Join and quality-control helpers: blank IDs are excluded; missing analytical rows are tracked.
  function isMissingMarker(value){return /^(?:na|n\/a|nan|null|#n\/a|missing|-9999)$/.test(String(value??'').trim().toLowerCase());}
  function isMissingValue(value){return !String(value??'').trim()||isMissingMarker(value);}
  function idValue(value){return isMissingValue(value)?'':String(value).trim();}
  // Count rows containing NA-like markers for upload feedback; actual exclusion depends on selected model fields.
  function countRowsWithNAMarkers(table){return table.data.filter(row=>Object.values(row).some(isMissingMarker)).length;}
  function indexById(table,id){const map=new Map(),duplicates=new Set();let blank=0;for(const row of table.data){const key=idValue(row[id]);if(!key){blank++;continue;}if(map.has(key)){duplicates.add(key);continue;}map.set(key,row);}return {map,blank,duplicates:[...duplicates]};}
  function completeSamples(ids,xCols,yCols,groupCol,sMap,tMap,metadataCols=[],analysisCol=""){const analysisSource=analysisCol?.startsWith("x::")?"x":"y",analysisName=analysisSource==="x"?analysisCol.slice(3):analysisCol,groupSource=groupCol?.startsWith('x::')?'x':'y',groupName=groupSource==='x'?groupCol.slice(3):groupCol,missingX=ids.filter(key=>[...xCols,...metadataCols,...(groupSource==='x'&&groupName?[groupName]:[]),...(analysisCol&&analysisSource==='x'?[analysisName]:[])].some(col=>isMissingValue(sMap.get(key)?.[col]))),missingY=ids.filter(key=>yCols.some(col=>isMissingValue(tMap.get(key)?.[col]))||(groupSource==='y'&&groupName&&isMissingValue(tMap.get(key)?.[groupName]))||(analysisCol&&analysisSource==='y'&&isMissingValue(tMap.get(key)?.[analysisName]))),removed=new Set([...missingX,...missingY]),usable=ids.filter(key=>!removed.has(key));const invalidX=xCols.filter(col=>usable.some(key=>!numeric(sMap.get(key)?.[col]))),invalidY=yCols.filter(col=>usable.some(key=>!numeric(tMap.get(key)?.[col])));return {ids:usable,removed:removed.size,missingX:missingX.length,missingY:missingY.length,invalidX,invalidY};}
  function selectedResponses(id){const select=$('#responseColumns');return select?[...select.querySelectorAll('input[type="checkbox"]:checked')].map(input=>input.value).filter(h=>h!==id):[];}
  function selectedResponseUnits(){const fields=[...($('#responseColumns')?.querySelectorAll('.response-unit')||[])];fields.forEach(field=>{state.responseUnits[field.dataset.response]=field.value.trim();});return Object.fromEntries(fields.filter(field=>field.closest('.response-option')?.querySelector('input[type="checkbox"]')?.checked).map(field=>[field.dataset.response,field.value.trim()]));}
  function headerUnit(header){const match=String(header).match(/[\[(]\s*([^\)\]]+?)\s*[\])]/);return match?.[1]?.trim()||'';}
  function autoSharedId(s,t){if(!s||!t)return '';const common=s.headers.filter(h=>t.headers.includes(h)),notSampleKey=h=>!/(species|taxon|genus|family|treatment|condition|community|functional.?group|site.?id)/i.test(h),unique=h=>[s,t].every(table=>{const values=table.data.map(row=>idValue(row[h])).filter(Boolean);return values.length>=5&&new Set(values).size===values.length;});const explicit=common.filter(h=>/^(sample|specimen|occurrence|individual|observation|scan|record)[_-]?id$/i.test(h));const generic=common.filter(h=>notSampleKey(h)&&/(^id$|_id$|^id_|plot.?id$)/i.test(h));return explicit[0]||generic.find(unique)||generic[0]||common.filter(notSampleKey).find(unique)||common.find(unique)||common[0]||'';}
  /** Validate the selected tables and describe the exact samples that can enter the model. */
  function inspectInputs(){
    const s=state.spectra,t=state.traits;
    if(!s||!t)return {ready:false,message:s?'Spectral measurements loaded · add the traits/reference CSV.':t?'Traits/reference loaded · add the spectral CSV.':'Choose both CSV files to enable analysis.'};
    const id=$('#idColumn').value||autoSharedId(s,t);
    if(!id||!s.headers.includes(id)||!t.headers.includes(id))return {ready:false,message:'Files loaded, but no shared sample ID column is selected. Choose a column present in both files.'};
    let axis;try{axis=bandAxis(s,id,$('#axisUnits').value);}catch(error){return {ready:false,message:`Files loaded · ${error.message}`};}
    const yCols=selectedResponses(id),analysisCol=$('#groupAnalysisColumn')?.value||'';if(!yCols.length&&!analysisCol)return {ready:false,message:'Choose a numeric response for PLSR, or select a categorical trait for grouped spectral comparison.'};
    const groupCol=yCols.length?$('#groupColumn').value:'',metadata=yCols.length?selectedMetadataPredictors():[],metadataCols=metadata.map(item=>item.column);
    const groupSource=groupCol?.startsWith('x::')?'x':'y',groupName=groupSource==='x'?groupCol.slice(3):groupCol,analysisSource=analysisCol.startsWith('x::')?'x':'y',analysisName=analysisSource==='x'?analysisCol.slice(3):analysisCol;
    const usableS={...s,data:s.data.filter(row=>[id,...axis.columns,...metadataCols,...(groupSource==='x'&&groupName?[groupName]:[]),...(analysisCol&&analysisSource==='x'?[analysisName]:[])].every(col=>!isMissingValue(row[col])))},usableT={...t,data:t.data.filter(row=>[id,...yCols,...(groupSource==='y'&&groupName?[groupName]:[]),...(analysisCol&&analysisSource==='y'?[analysisName]:[])].every(col=>!isMissingValue(row[col])))};
    const sx=indexById(usableS,id),ty=indexById(usableT,id),sMap=sx.map,tMap=ty.map;
    if(sx.duplicates.length||ty.duplicates.length){const duplicates=[...sx.duplicates,...ty.duplicates];return {ready:false,message:`Repeated nonblank IDs in “${id}” after selected-field missing-value exclusions (${duplicates.slice(0,3).join(', ')}${duplicates.length>3?'…':''}). Resolve these repeated IDs before modeling.`};}
    const ids=[...sMap.keys()].filter(key=>tMap.has(key));
    if(ids.length<5)return {ready:false,message:`Files loaded · only ${ids.length} matching sample IDs. Check the selected ID column; at least 5 matches are needed.`};
    const complete=completeSamples(ids,axis.columns,yCols,groupCol,sMap,tMap,metadataCols,analysisCol);
    if(complete.invalidX.length||complete.invalidY.length)return {ready:false,message:`Files loaded · nonnumeric values found in ${complete.invalidX.length} spectral bands and ${complete.invalidY.length} response columns after excluding missing-value rows. Correct these values before modeling.`};
    const invalidMetadata=metadata.filter(item=>item.kind==='numeric'&&complete.ids.some(key=>!numeric(sMap.get(key)?.[item.column])));
    if(invalidMetadata.length)return {ready:false,message:`Selected numeric predictor${invalidMetadata.length===1?'':'s'} ${invalidMetadata.map(item=>`“${item.column}”`).join(', ')} contain nonnumeric values. Change ${invalidMetadata.length===1?'its':'their'} encoding to categorical or correct the data.`};
    const highCardinality=metadata.filter(item=>item.kind==='categorical'&&new Set(complete.ids.map(key=>String(sMap.get(key)?.[item.column]??'').trim())).size>250);
    if(highCardinality.length)return {ready:false,message:`Categorical predictor${highCardinality.length===1?'':'s'} ${highCardinality.map(item=>`“${item.column}”`).join(', ')} exceed the 250-level encoding limit. Recode or omit ${highCardinality.length===1?'that field':'those fields'} before fitting.`};
    if(complete.ids.length<5)return {ready:false,message:`Only ${complete.ids.length} complete matched samples remain after excluding ${complete.removed} rows with NA/blank required values. At least 5 are needed.`};
    if(analysisCol){const source=analysisSource==='x'?sMap:tMap,levels=new Set(complete.ids.map(key=>String(source.get(key)?.[analysisName]??'').trim()));if(levels.size<2)return {ready:false,message:`The selected comparison trait “${analysisName}” needs at least two distinct groups.`};if(levels.size>50)return {ready:false,message:`The selected comparison trait has ${levels.size} groups; the limit is 50. Combine rare levels first.`};}
    if(yCols.length&&$('#transferMode').value==='pairwise'){
      if(!groupCol)return {ready:false,message:'Pairwise transfer selected · choose a grouping column such as site, species, or treatment.'};
      if(metadataCols.includes(groupName))return {ready:false,message:`Remove “${groupName}” from additional predictors before using it as the transfer grouping field.`};
      const groups=new Set(complete.ids.map(key=>String((groupSource==='x'?sMap:tMap).get(key)?.[groupName]??'').trim()));
      if(groups.size<2)return {ready:false,message:'Pairwise transfer needs at least two complete groups in the selected grouping column.'};
      const inner=$('#transferInnerGroup').value,innerSource=inner.startsWith('x::')?'x':'y',innerName=innerSource==='x'?inner.slice(3):inner,innerMap=innerSource==='x'?sMap:tMap;
      if(inner&&complete.ids.some(key=>isMissingValue(innerMap.get(key)?.[innerName])))return {ready:false,message:`The selected source-tuning field “${innerName}” has missing values among matched rows. Fill those values or use sample-level folds.`};
      const groupCounts=new Map();complete.ids.forEach(key=>{const value=String((groupSource==='x'?sMap:tMap).get(key)?.[groupName]??'').trim();groupCounts.set(value,(groupCounts.get(value)||0)+1);});
      if(!inner&&[...groupCounts.values()].some(count=>count<4))return {ready:false,message:'Each transfer source group needs at least four matched samples for sample-level component tuning. Choose a within-source grouping field only when its groups also leave enough training samples.'};
      if(inner){for(const value of groups){const members=complete.ids.filter(key=>String((groupSource==='x'?sMap:tMap).get(key)?.[groupName]??'').trim()===value),innerCounts=new Map();members.forEach(key=>{const item=String(innerMap.get(key)?.[innerName]??'').trim();innerCounts.set(item,(innerCounts.get(item)||0)+1);});if(innerCounts.size<2||members.length-Math.max(...innerCounts.values())<3)return {ready:false,message:`Source group “${value}” does not have enough independent within-source groups to tune components. Use sample-level folds or collect more replicates.`};}}
    }
    const blankNote=sx.blank||ty.blank?` · excluded ${sx.blank} spectra and ${ty.blank} response rows with blank IDs`:'';
    const missingX=s.data.length-usableS.data.length,missingY=t.data.length-usableT.data.length,missingNote=missingX||missingY?` · excluded source rows missing selected fields (${missingX} spectra, ${missingY} responses)`:'';
    const metadataNote=metadata.length?` · ${metadata.length} additional predictor${metadata.length===1?'':'s'}`:'';
    return {ready:true,message:`Ready · ${complete.ids.length} complete matched samples · ${axis.columns.length} bands${analysisCol?` · compare groups by ${analysisName}`:''}${yCols.length?` · ${yCols.length} selected response${yCols.length===1?'':'s'}`:' · group comparison only'} · ID: ${id}${metadataNote}${blankNote}${missingNote}`};
  }
  // Synchronize readiness messages, progress feedback, and the Run button state.
  function updateRunState(){
    const button=$('#runModel');
    const busy=state.uploadState?.spectra==='loading'||state.uploadState?.traits==='loading';
    const check=inspectInputs(),id=$('#idColumn').value||autoSharedId(state.spectra,state.traits),hasNumericResponses=selectedResponses(id).length>0,hasCategory=Boolean($('#groupAnalysisColumn')?.value);button.disabled=!check.ready||busy;
    button.innerHTML=hasCategory&&!hasNumericResponses?'Run classification & comparison <span>→</span>':hasCategory?'Run PLSR + group comparison <span>→</span>':hasNumericResponses?'Run PLSR analysis <span>→</span>':'Run analysis <span>→</span>';
    $('#runReadiness').textContent=busy?'Reading CSV file…':check.message;
  }
  function updateValidationGuidance(){
    const hint=$('#validationGuidance');if(!hint)return;
    const key=$('#groupColumn').value,hasResponses=selectedResponses($('#idColumn').value||autoSharedId(state.spectra,state.traits)).length>0;
    if(!key){hint.textContent='No grouping means sample-level folds: related plants, plots, sites, or repeat measurements can land in both training and validation. Choose the independent unit you want to generalize to. Classification comparison (PLS-DA) currently uses sample-level folds.';hint.classList.add('validation-caution');hint.classList.remove('validation-warning');return;}
    const source=key.startsWith('x::')?'spectra':'traits',field=key.startsWith('x::')?key.slice(3):key,table=state[source],other=source==='spectra'?state.traits:state.spectra,id=$('#idColumn').value||autoSharedId(state.spectra,state.traits);
    const otherIds=new Set((other?.data||[]).map(row=>String(row[id]??'').trim())),groups=new Set((table?.data||[]).filter(row=>otherIds.has(String(row[id]??'').trim())&&!isMissingValue(row[field])).map(row=>String(row[field]).trim()));
    const label=$('#groupColumn').selectedOptions[0]?.textContent||field,groupCount=groups.size;
    if(!hasResponses){hint.textContent=`${groupCount} matched ${label} groups detected. This grouping field does not change the classification comparison: PLS-DA currently uses sample-level folds, so related replicates can appear in both training and validation.`;hint.classList.add('validation-caution');hint.classList.remove('validation-warning');return;}
    if(hasResponses&&groupCount<3){hint.textContent=`${label}: ${groupCount} distinct matched groups. Nested grouped PLSR requires at least 3 groups; choose a broader grouping unit or use sample-level folds with the limitation clearly stated. PLS-DA remains sample-level.`;hint.classList.add('validation-warning');hint.classList.remove('validation-caution');return;}
    hint.textContent=`${hasResponses?'Nested PLSR validation':'Grouping selected'} will keep matched ${label} groups together${hasResponses?` across outer evaluation and inner component selection (${groupCount} groups detected)`:''}. Choose the level that matches your intended use; holding out sites tests site transfer, while holding out plants tests new-plant prediction. PLS-DA comparison still uses sample-level folds.`;
    hint.classList.remove('validation-caution','validation-warning');
  }
  function updateStatus(){
    const s=state.spectra, t=state.traits, loading=state.uploadState?.spectra==='loading'||state.uploadState?.traits==='loading';
    $('#statusCounts').textContent=s&&t?`${s.data.length} × ${Math.max(0,s.headers.filter(h=>parseBandHeader(h)).length)} bands · ${t.data.length} response rows`:s?`${s.data.length} spectra rows · ${Math.max(0,s.headers.filter(h=>parseBandHeader(h)).length)} bands`:t?`${t.data.length} response rows`:'0 samples · 0 bands';
    const check=inspectInputs();$('.status-card').classList.toggle('is-loading',loading);
    $('#statusText').textContent=state.result?'Analysis complete':loading?'Reading your file…':check.message;
    $('#statusLabel').textContent=state.result?'COMPLETE':loading?'LOADING':check.ready?'READY':s&&t?'CHECK INPUTS':s||t?'1 OF 2 FILES':'NOT STARTED';
    const progress=state.result||check.ready?100:loading?42:s&&t?70:s||t?50:0;$('#statusProgress').style.width=`${progress}%`;$('#statusProgress').parentElement.setAttribute('aria-valuenow',String(progress));
    updateRunState();updateValidationGuidance();$('#addBatchItem').disabled=!check.ready||!selectedResponses($('#idColumn').value||autoSharedId(state.spectra,state.traits)).length||Boolean(state.batchProgress);
  }
  // File picker and drag/drop upload path. FileReader avoids sending data to a server.
  function fileText(file,onProgress){return new Promise((resolve,reject)=>{const reader=new FileReader();reader.onprogress=e=>{if(e.lengthComputable)onProgress(Math.round(e.loaded/e.total*100));};reader.onload=()=>{try{const bytes=new Uint8Array(reader.result),encoding=bytes[0]===0xff&&bytes[1]===0xfe?'utf-16le':bytes[0]===0xfe&&bytes[1]===0xff?'utf-16be':'utf-8';resolve(new TextDecoder(encoding).decode(bytes));}catch(error){reject(new Error(`Could not decode this text file (${error.message}). Export it as UTF-8 CSV and try again.`));}};reader.onerror=()=>reject(new Error('The browser could not read this file. Try choosing it again.'));reader.onabort=()=>reject(new Error('File reading was cancelled.'));reader.readAsArrayBuffer(file);});}
  function showFileState(kind,status,file,progress,message){
    const key=kind==='spectra'?'spectra':'traits', meta=$(`#${key}Meta`), zone=$(`#${key}Drop`), bar=$(`#${key}Progress`);
    meta.className=`file-meta ${status==='loaded'?'loaded':''} ${status==='error'?'file-error':''}`;
    meta.textContent=message;
    if(bar){bar.hidden=status!=='loading';bar.classList.toggle('is-loading',status==='loading');bar.setAttribute('aria-valuenow',String(progress||0));bar.querySelector('span').style.width=`${progress||0}%`;}
    zone.classList.toggle('is-loading',status==='loading');zone.setAttribute('aria-busy',String(status==='loading'));
    zone.classList.toggle('file-ready',status==='loaded');
    zone.querySelector('strong').textContent=status==='loading'?'Reading your CSV…':status==='loaded'?file.name:status==='error'?'Could not load file':'Drop a CSV here or browse files';
    zone.querySelector('.upload-cloud').textContent=status==='loading'?'…':status==='loaded'?'✓':status==='error'?'!':'↑';
  }
  /** Read, parse, validate, and summarize one selected CSV/TSV/TXT table. */
  async function readFile(file,kind){
    if(!file)return;

    state.combinedTable=false;

    const label=kind==='spectra'?'Spectral measurements':'Traits/reference';
    if(!/\.(csv|tsv|txt)$/i.test(file.name)){state[kind]=null;state.files[kind]=null;state.inputFiles[kind]=null;state.result=null;state.uploadState[kind]='error';hideResults();showFileState(kind,'error',file,0,`${file.name} is not a supported text table. Choose a .csv, .tsv, or tabular .txt file; export Excel workbooks as CSV first.`);updateStatus();return;}
    state[kind]=null;state.files[kind]=null;state.inputFiles[kind]=null;state.uploadState[kind]='loading';state.result=null;hideResults();
    showFileState(kind,'loading',file,0,`Reading ${label.toLowerCase()} · ${file.name} · 0%`);updateStatus();clearNotice();
    try{
      const raw=await fileText(file,pct=>showFileState(kind,'loading',file,pct,`Reading ${label.toLowerCase()} · ${file.name} · ${pct}%`));
      showFileState(kind,'loading',file,100,`Parsing and checking ${label.toLowerCase()} · ${file.name}`);
      await new Promise(resolve=>requestAnimationFrame(resolve));
      const parsed=await parseCSV(raw,pct=>showFileState(kind,'loading',file,pct,`Parsing ${label.toLowerCase()} · ${file.name} · ${pct}%`));
      const clean=parsed,naRowsDetected=countRowsWithNAMarkers(clean);state[kind]=clean;state.inputFiles[kind]=file;state.files[kind]={name:file.name,bytes:file.size,rows:clean.data.length,naRowsDetected};state.uploadState[kind]='loaded';
      const id=detectId(clean),count=clean.data.length,missingNote=naRowsDetected?` · ${naRowsDetected.toLocaleString()} rows contain NA markers; checked against selected fields at run time`:'';
      const detail=kind==='spectra'?`${getNumericColumns(clean,id).filter(h=>parseBandHeader(h)).length} recognizable bands`:`${getNumericColumns(clean,id).length} numeric response columns`;
      showFileState(kind,'loaded',file,100,`✓ Upload complete · ${count.toLocaleString()} rows loaded${missingNote} · ${detail} · ID: ${id||'not detected'} · ${file.name}`);
      updateIdOptions();updateStatus();
    }catch(e){state[kind]=null;state.files[kind]=null;state.inputFiles[kind]=null;state.uploadState[kind]='error';showFileState(kind,'error',file,0,`Upload failed · ${e.message}`);updateStatus();setNotice(`${label}: ${e.message}`,'error');}
  }
  async function readCombinedFile(file){
    await readFile(file,'spectra');
    if(!state.spectra)return;
    state.traits=state.spectra;state.combinedTable=true;state.inputFiles.traits=file;state.files.traits=state.files.spectra;state.uploadState.traits='loaded';
    showFileState('traits','loaded',file,100,`✓ Combined table · using the same ${state.spectra.data.length.toLocaleString()} rows for spectra and response traits · ${file.name}`);
    updateIdOptions();updateStatus();
  }
  // Each upload button owns a hidden input and accepts direct file drops.
  ['spectra','traits'].forEach(kind=>{const input=$(`#${kind==='spectra'?'spectraFile':'traitsFile'}`),zone=$(`#${kind==='spectra'?'spectraDrop':'traitsDrop'}`);zone.addEventListener('click',()=>input.click());input.addEventListener('change',e=>{const file=e.currentTarget.files?.[0];e.currentTarget.value='';if(!file){setNotice('No file was selected. Choose a CSV, TSV, or TXT table to continue.','error');return;}kind==='spectra'&&(!state.traits||state.combinedTable)?readCombinedFile(file):readFile(file,kind);});['dragenter','dragover'].forEach(ev=>zone.addEventListener(ev,e=>{e.preventDefault();zone.classList.add('dragging');}));['dragleave','drop'].forEach(ev=>zone.addEventListener(ev,e=>{e.preventDefault();zone.classList.remove('dragging');}));zone.addEventListener('drop',e=>{e.preventDefault();e.stopPropagation();dragDepth=0;overlay.classList.remove('visible');overlay.setAttribute('aria-hidden','true');const files=[...(e.dataTransfer?.files||[])];if(files.length>1)handleDroppedFiles(files);else if(files.length===1)(kind==='spectra'&&(!state.traits||state.combinedTable)?readCombinedFile(files[0]):readFile(files[0],kind));else setNotice('The browser did not provide the dropped file. Use Browse files to select the CSV.','error');});});
  let dragDepth=0;
  // A page-level drop target supports dropping a spectra/trait pair anywhere in the work area.
  const overlay=$('#dropOverlay');
  function hasDraggedFiles(e){const transfer=e.dataTransfer;if(!transfer)return false;const types=[...(transfer.types||[])].map(type=>String(type).toLowerCase());return types.includes('files')||[...(transfer.items||[])].some(item=>item.kind==='file');}
  window.addEventListener('dragover',e=>{if(e.dataTransfer)e.preventDefault();},{capture:true});
  window.addEventListener('drop',e=>{if(e.dataTransfer)e.preventDefault();},{capture:true});
  document.addEventListener('dragenter',e=>{if(!hasDraggedFiles(e))return;e.preventDefault();dragDepth++;overlay.classList.add('visible');overlay.setAttribute('aria-hidden','false');});
  document.addEventListener('dragover',e=>{e.preventDefault();if(hasDraggedFiles(e)){overlay.classList.add('visible');overlay.setAttribute('aria-hidden','false');}});
  document.addEventListener('dragleave',e=>{if(!hasDraggedFiles(e))return;dragDepth=Math.max(0,dragDepth-1);if(!dragDepth){overlay.classList.remove('visible');overlay.setAttribute('aria-hidden','true');}});
  document.addEventListener('drop',e=>{e.preventDefault();dragDepth=0;overlay.classList.remove('visible');overlay.setAttribute('aria-hidden','true');const files=[...(e.dataTransfer?.files||[])];if(files.length)handleDroppedFiles(files);});
  // File-role detection lets paired drops be routed by recognizable band headers or filenames.
  function csvHeaderFields(text){const delimiter=findDelimiter(text);const fields=[];let field='',quoted=false;for(let i=0;i<text.length;i++){const c=text[i];if(quoted){if(c==='"'&&text[i+1]==='"'){field+='"';i++;}else if(c==='"')quoted=false;else field+=c;}else if(c==='"')quoted=true;else if(c===delimiter){fields.push(field.trim());field='';}else if(c==='\n'||c==='\r')break;else field+=c;}fields.push(field.trim());return fields;}
  async function classifyFile(file){
    const name=file.name.toLowerCase();
    if(/trait|reference|response|chem|target|ground.?truth|phenotyp/.test(name))return {file,kind:'traits',score:0,explicit:true};
    if(/spect|reflect|hyperspec|wavelength|band|infrared|\bnir\b|uv.?vis|ftir/.test(name))return {file,kind:'spectra',score:100,explicit:true};
    try{const preview=await fileText(file.slice(0,65536),()=>{}),headers=csvHeaderFields(preview);const numericHeaders=headers.filter(h=>parseBandHeader(h));return {file,kind:numericHeaders.length>=2?'spectra':'traits',score:numericHeaders.length};}
    catch{return {file,kind:null,score:0};}
  }
  /** Route one or more dropped tables to the spectra and response inputs. */
  async function handleDroppedFiles(files){
    const csvs=files.filter(file=>/\.(csv|tsv|txt)$/i.test(file.name));
    if(!csvs.length){setNotice('No supported text tables detected. Drop CSV, TSV, or tabular TXT files, or use Browse files.','error');return;}
    if(csvs.length===1){const file=csvs[0],guess=await classifyFile(file);if(guess.kind==='spectra'){await readCombinedFile(file);return;}const kind=guess.kind||(state.spectra?'traits':'spectra');await readFile(file,kind);return;}
    setNotice('Checking both CSV headers to identify spectra and response data…');const classified=await Promise.all(csvs.map(classifyFile));let spectra=classified.find(x=>x.kind==='spectra'),traits=classified.find(x=>x.kind==='traits');
    if(spectra&&traits&&spectra.file!==traits.file){await Promise.all([readFile(spectra.file,'spectra'),readFile(traits.file,'traits')]);return;}
    if(csvs.length===2&&!classified.some(x=>x.explicit)&&classified[0].score===classified[1].score){setNotice('Both files look structurally similar, so Spectrology could not safely assign their roles. Drop the spectra file on the Spectral measurements card and the other file on the Traits/reference card.','error');return;}
    const sorted=classified.sort((a,b)=>b.score-a.score);spectra=sorted[0];traits=sorted[1];
    if(spectra&&traits){await Promise.all([readFile(spectra.file,'spectra'),readFile(traits.file,'traits')]);return;}
    setNotice('Could not tell which file contains wavelengths and which contains traits. Drop each file onto its matching card.','error');
  }
  // Guided AraDiv loader: fetch the small, attributed practice pair and report transfer progress.
  async function fetchPracticeCsv(config){
    const response=await fetch(new URL(config.path,document.baseURI));
    if(!response.ok)throw new Error(`${config.name} returned HTTP ${response.status}`);
    const total=Number(response.headers.get('content-length'))||0,reader=response.body?.getReader();
    if(!reader)return new File([await response.blob()],config.name,{type:'text/csv'});
    const chunks=[];let loaded=0,part;
    while(!(part=await reader.read()).done){chunks.push(part.value);loaded+=part.value.length;const pct=total?Math.min(99,Math.round(loaded/total*100)):0;showFileState(config.kind,'loading',{name:config.name},pct,`Downloading AraDiv · ${config.name} · ${pct}%`);}
    return new File([new Blob(chunks,{type:'text/csv'})],config.name,{type:'text/csv'});
  }
  async function loadAraDiv(){
    const files=[{kind:'spectra',name:'aradiv_spectra_practice.csv',path:'examples/aradiv/aradiv_spectra_practice.csv'},{kind:'traits',name:'aradiv_traits_practice.csv',path:'examples/aradiv/aradiv_traits_practice.csv'}];
    state.result=null;state.spectra=null;state.traits=null;state.combinedTable=false;state.uploadState={spectra:'loading',traits:'loading'};hideResults();
    files.forEach(file=>showFileState(file.kind,'loading',{name:file.name},0,`Loading AraDiv practice file · ${file.name} · 0%`));updateStatus();clearNotice();
    try{const loaded=await Promise.all(files.map(fetchPracticeCsv));await Promise.all(loaded.map((file,i)=>readFile(file,files[i].kind)));$('#idColumn').value='verbatimOccurrenceID';$('#groupColumn').value='accession_group';updateStatus();}
    catch(error){state.spectra=null;state.traits=null;state.uploadState={spectra:'error',traits:'error'};files.forEach(file=>showFileState(file.kind,'error',{name:file.name},0,'Could not load practice file · download the two CSVs below and upload them manually.'));updateStatus();setNotice(`AraDiv practice data could not be fetched. Use the two download links in the guide and upload the CSVs manually. (${error.message})`,'error');}
  }
  if($('#loadAraDiv'))$('#loadAraDiv').addEventListener('click',loadAraDiv);
  // Interface-only demo data are synthetic; do not use them as ecological observations.
  function demo(){state.combinedTable=false;state.result=null;hideResults();const waves=Array.from({length:34},(_,i)=>400+i*60);const ids=Array.from({length:42},(_,i)=>`plot_${String(i+1).padStart(2,'0')}`);const spectra=ids.map((id,i)=>{const vigor=(i%7)/7+(Math.sin(i*1.73)+1)*.17,water=(i%5)/5;const row={sample_id:id};waves.forEach((w,j)=>{const greenPeak=.055*Math.exp(-Math.pow((w-550)/48,2)),blueAbsorption=.018*Math.exp(-Math.pow((w-445)/34,2)),redAbsorption=.032*Math.exp(-Math.pow((w-675)/24,2)),redEdge=.43/(1+Math.exp(-(w-715)/18)),swirDecline=w>1300?.12*(1-Math.exp(-(w-1300)/360)):0;let v=.045+vigor*.012+greenPeak-blueAbsorption-redAbsorption+redEdge-swirDecline;v-=.025*Math.exp(-Math.pow((w-970)/48,2))+.035*Math.exp(-Math.pow((w-1200)/62,2))+.105*Math.exp(-Math.pow((w-1450)/92,2))+.19*Math.exp(-Math.pow((w-1930)/138,2));v-=water*(.018*Math.exp(-Math.pow((w-970)/62,2))+.025*Math.exp(-Math.pow((w-1200)/75,2))+.055*Math.exp(-Math.pow((w-1450)/115,2))+.085*Math.exp(-Math.pow((w-1930)/165,2)));v-=.028*Math.exp(-Math.pow((w-2100)/75,2))+.022*Math.exp(-Math.pow((w-2300)/95,2));v+=.0025*Math.sin(j*.43+i*.22)+.0012*Math.cos(i*1.1+j*.2);row[String(w)]=Math.max(.005,v).toFixed(4);});return row;});const traits=ids.map((id,i)=>{const x=spectra[i],chl=1.1+Number(x['520'])*19+Number(x['700'])*1.6+(i%3)*.03,lma=42+Number(x['1600'])*98+(i%4)*.15,water=.22+Number(x['1900'])*1.3+(i%6)*.004;return {sample_id:id,demo_site:`demo_site_${String(Math.floor(i/7)+1).padStart(2,'0')}`,leaf_chlorophyll:chl.toFixed(3),LMA_g_m2:lma.toFixed(3),leaf_water_fraction:water.toFixed(4)};});state.spectra={headers:['sample_id',...waves.map(String)],data:spectra};state.traits={headers:['sample_id','demo_site','leaf_chlorophyll','LMA_g_m2','leaf_water_fraction'],data:traits};state.uploadState={spectra:'loaded',traits:'loaded'};state.files={spectra:{name:'example_leaf_spectra.csv',bytes:null,rows:spectra.length,naRowsDetected:0},traits:{name:'example_leaf_traits.csv',bytes:null,rows:traits.length,naRowsDetected:0}};$('#spectraMeta').textContent='✓ example_leaf_spectra.csv · 42 rows · ID: sample_id';$('#traitsMeta').textContent='✓ example_leaf_traits.csv · 42 rows · ID: sample_id';$('#spectraMeta').classList.add('loaded');$('#traitsMeta').classList.add('loaded');$('#spectraDrop strong').textContent='example_leaf_spectra.csv';$('#traitsDrop strong').textContent='example_leaf_traits.csv';$('#spectraDrop .upload-cloud').textContent='✓';$('#traitsDrop .upload-cloud').textContent='✓';$('#spectraDrop').classList.add('file-ready');$('#traitsDrop').classList.add('file-ready');updateIdOptions();$('#idColumn').value='sample_id';updateStatus();clearNotice();}
  function loadPeatlandSpeciesDemo(){
    const source=window.SPECTROLOGY_PEATLAND_DEMO;if(!source){setNotice('The peatland species sample did not load. Refresh the page and try again.','error');return;}
    const table={headers:source.headers,data:source.rows};state.result=null;hideResults();state.spectra=table;state.traits=table;state.combinedTable=true;state.inputFiles={spectra:null,traits:null};state.uploadState={spectra:'loaded',traits:'loaded'};
    const name='peatland_species_comparison_sample.csv';state.files={spectra:{name,bytes:null,rows:table.data.length,naRowsDetected:0},traits:{name,bytes:null,rows:table.data.length,naRowsDetected:0}};
    showFileState('spectra','loaded',{name},100,'Built-in sample · 144 leaf spectra · 16 species · adaxial reflectance');showFileState('traits','loaded',{name},100,'Combined sample · group trait: Species · unique key: Site + Sample_ID');
    updateIdOptions();$('#idColumn').value='Record_ID';updateIdOptions();$('#groupAnalysisColumn').value='Species';$('#groupColumn').value='';
    updateStatus();clearNotice();setNotice('Sample note: each species was collected at one site, so site and species effects are confounded. This is for exercising grouped analysis, not testing cross-site species transfer. The noisy 2,311–2,500 nm raw-data tail is omitted.');$('#workflow').scrollIntoView({behavior:'smooth',block:'start'});
  }
  if($('#loadExample'))$('#loadExample').addEventListener('click',demo);if($('#useDemo'))$('#useDemo').addEventListener('click',demo);
  $('#loadPeatlandDemo')?.addEventListener('click',loadPeatlandSpeciesDemo);
  // Numerical bridge: construct the worker from this file instead of fetching
  // analysis-worker.js. The Python source above is injected into the worker at
  // creation time, so opening index.html directly does not require local-file
  // fetch access. The worker still loads the pinned Pyodide runtime from CDN.
  let analysisWorker=null;
  function spectrologyWorkerMain(){
    // Keep the classic-worker-compatible Pyodide 0.29 line. Pyodide 314
    // removed classic workers, which broke Spectrology's generated file:// worker.
    const PYODIDE_VERSION='0.29.5';
    const PYODIDE_CDN=`https://cdn.jsdelivr.net/pyodide/v${PYODIDE_VERSION}/full/`;
    let runtimePromise;
    async function getRuntime(){
      if(!runtimePromise){
        // This legacy Pyodide release supports classic Web Workers, whose
        // importScripts loader can run from the Blob worker made by app.js.
        importScripts(`${PYODIDE_CDN}pyodide.js`);
        runtimePromise=(async()=>{
          const runtime=await loadPyodide({indexURL:PYODIDE_CDN});
          await runtime.loadPackage('numpy');
          runtime.FS.writeFile('/analysis.py',self.CANOPY_PYTHON_ANALYSIS);
          return runtime;
        })().catch(error=>{runtimePromise=undefined;throw error;});
      }
      return runtimePromise;
    }
    self.onmessage=async({data})=>{
      if(data?.type!=='run'&&data?.type!=='map_predict')return;
      try{
        const runtime=await getRuntime();
        if(data.type==='map_predict'){
          runtime.globals.set('map_payload_json',JSON.stringify(data.payload));
          const mapValues=runtime.toPy(data.values);runtime.globals.set('map_values',mapValues);
          const encoded=await runtime.runPythonAsync(`
import json, numpy as np
config = json.loads(map_payload_json)
x = np.asarray(map_values, dtype=float).reshape(config["rows"], config["bands"])
mode = config["preprocess"]
if mode == "center":
    x = x - np.asarray(config["spectral_center"], dtype=float)
elif mode == "snv":
    means = x.mean(axis=1, keepdims=True)
    deviations = x.std(axis=1, ddof=1, keepdims=True)
    deviations[deviations < 1e-12] = 1.0
    x = (x - means) / deviations
elif mode == "vector":
    norms = np.linalg.norm(x, axis=1, keepdims=True)
    norms[norms < 1e-12] = 1.0
    x = x / norms
prediction = (x - np.asarray(config["x_mean"], dtype=float)) @ np.asarray(config["coefficients"], dtype=float)
prediction += np.asarray(config["y_mean"], dtype=float)
json.dumps(prediction[:, config["response_index"]].tolist(), allow_nan=False)
`);
          const jsonText=encoded.toJs?encoded.toJs():String(encoded);if(encoded.destroy)encoded.destroy();
          runtime.globals.delete('map_payload_json');runtime.globals.delete('map_values');mapValues.destroy?.();
          self.postMessage({type:'map_result',id:data.id,values:JSON.parse(jsonText)});return;
        }
        runtime.globals.set('payload_json',JSON.stringify(data.payload));
        const encoded=await runtime.runPythonAsync(`
import json, sys
sys.path.insert(0, "/")
from analysis import run_analysis
from js import postMessage

def report_progress(completed, total, stage="nested_validation"):
    postMessage(json.dumps({"type": "progress", "completed": completed, "total": total, "stage": stage}))

result = run_analysis(json.loads(payload_json), report_progress)
json.dumps(result, allow_nan=False)
`);
        const jsonText=encoded.toJs?encoded.toJs():String(encoded);
        if(encoded.destroy)encoded.destroy();
        runtime.globals.delete('payload_json');
        self.postMessage({type:'result',result:JSON.parse(jsonText)});
      }catch(error){
        self.postMessage(data?.type==='map_predict'?{type:'map_error',id:data.id,message:error?.message||String(error)}:{type:'error',message:error?.message||String(error)});
      }
    };
  }
  function getAnalysisWorker(){
    if(!analysisWorker){
      // Blob workers inherit the document's origin and remove the request for a
      // separate local JS file that browsers reject under file:// URLs.
      const source=`self.CANOPY_PYTHON_ANALYSIS=${JSON.stringify(CANOPY_PYTHON_ANALYSIS)};\n(${spectrologyWorkerMain.toString()})();`;
      const blobUrl=URL.createObjectURL(new Blob([source],{type:'text/javascript'}));
      // Keep the object URL alive for the worker's lifetime; some browsers
      // resolve a Blob worker script asynchronously after the constructor.
      // Classic-worker mode preserves compatibility with Pyodide 0.29.5 and
      // supports loading the CDN script from this generated Blob worker.
      analysisWorker=new Worker(blobUrl);
      analysisWorker.addEventListener('error',event=>{console.error('Analysis worker error:',event.message);});
    }
    return analysisWorker;
  }
  function captureRunConfig(){
    const readiness=inspectInputs();if(!readiness.ready)throw new Error(readiness.message);
    const id=$('#idColumn').value||autoSharedId(state.spectra,state.traits),xAxis=bandAxis(state.spectra,id,$('#axisUnits').value),yCols=selectedResponses(id);
    if(!yCols.length&&!$('#groupAnalysisColumn').value)throw new Error('Select a numeric response for PLSR or a categorical trait for group comparison.');
    return {spectra:state.spectra,traits:state.traits,files:{...state.files},sourceFiles:{...state.inputFiles},uploadState:{...state.uploadState},
      id,xAxis,yCols,responseUnits:selectedResponseUnits(),groupAnalysisColumn:$('#groupAnalysisColumn').value||null,groupCol:yCols.length?($('#groupColumn').value||null):null,metadataPredictors:yCols.length?selectedMetadataPredictors():[],
      pairwiseTransferEnabled:$('#transferMode').value==='pairwise',transferStrataColumn:$('#transferStrata').value||null,transferInnerGroupColumn:$('#transferInnerGroup').value||null,
      preprocess:$('#preprocess').value,responseStandardize:$('#responseScaling').value==='standardize',validation:$('#validation').value,folds:Number($('#folds').value),
      repeats:Number($('#repeats').value),components:Number($('#components').value),seed:2026,
      vipEnabled:$('#vipEnabled').checked,heatmapEnabled:$('#heatmapEnabled').checked,correlationEnabled:$('#correlationEnabled').checked,
      signalMeasure:$('#signalMeasure').value,signalUnit:$('#signalUnit').value||null,axisChoice:$('#axisUnits').value};
  }
  async function runPythonAnalysis(runConfig=null){
    clearNotice();
    const config=runConfig||captureRunConfig();state.activeRunConfig=config;
    const {spectra,traits,id,xAxis,yCols,groupCol,metadataPredictors}=config;
    const payload={spectra,traits,id,x_columns:xAxis.columns,y_columns:yCols,
      metadata_predictors:metadataPredictors,group_column:groupCol,group_analysis_column:config.groupAnalysisColumn,group_only:!yCols.length,preprocess:config.preprocess,response_standardize:config.responseStandardize,validation:config.validation,
      folds:config.folds,repeats:config.repeats,components:config.components,seed:config.seed,
      vip_enabled:config.vipEnabled,heatmap_enabled:config.heatmapEnabled,correlation_enabled:config.correlationEnabled,
      pairwise_transfer_enabled:config.pairwiseTransferEnabled,transfer_strata_column:config.transferStrataColumn,transfer_inner_group_column:config.transferInnerGroupColumn};
    return new Promise((resolve,reject)=>{
      const worker=getAnalysisWorker();
      const onWorkerError=event=>{worker.removeEventListener('message',onMessage);worker.removeEventListener('error',onWorkerError);analysisWorker=null;const detail=event.message||event.error?.message||[event.filename,event.lineno].filter(Boolean).join(':')||'The browser blocked the worker script or its Pyodide runtime request.';reject(new Error(`Python worker could not start: ${detail}`));};
      const onMessage=event=>{
        let message=event.data;if(typeof message==='string'){try{message=JSON.parse(message);}catch{worker.removeEventListener('message',onMessage);worker.removeEventListener('error',onWorkerError);reject(new Error('The Python worker sent an unreadable progress message.'));return;}}
        if(message.type==='progress'){
          const localProgress=message.completed/Math.max(1,message.total),batch=state.batchProgress;
          const percent=batch?Math.round((batch.index+localProgress)/batch.total*100):Math.round(localProgress*100);
          $('#analysisProgressText').textContent=`${batch?`Batch ${batch.index+1} of ${batch.total} · `:''}${message.stage==='pairwise_transfer'?'Pairwise directed transfer · evaluating source groups':`Nested outer fold ${message.completed} of ${message.total}`}`;
          $('#analysisProgressBar').style.width=`${percent}%`;
          return;
        }
        worker.removeEventListener('message',onMessage);worker.removeEventListener('error',onWorkerError);
        if(message.type==='error'){reject(new Error(message.message));return;}
        if(message.type!=='result'){reject(new Error('The Python analysis worker returned an unexpected response.'));return;}
        const result=message.result;result.xAxis=xAxis;result.responseUnits=config.responseUnits||{};if(result.groupOnly){result.groupAnalysis.sampleIds=result.ids;state.result=result;render(result);resolve(result);return;}state.result=result;render(result);resolve(result);
      };
      worker.addEventListener('message',onMessage);worker.addEventListener('error',onWorkerError,{once:true});
      worker.postMessage({type:'run',payload});
      $('#analysisProgressText').textContent=state.batchProgress?`Batch ${state.batchProgress.index+1} of ${state.batchProgress.total} · starting Python and loading NumPy…`:'Starting Python and loading NumPy…';
    });
  }
  // Results view: metrics, plots, caveats, and a downloadable provenance manifest.
  function drawPairwiseTransfer(r){
    const card=$('#pairwiseTransferCard'),responseSelect=$('#transferResponse'),stratumSelect=$('#transferStratum');
    card.hidden=!r.pairwiseTransferEnabled||!r.pairwiseTransfers?.length;
    if(card.hidden)return;
    const previousResponse=responseSelect.value,previousStratum=stratumSelect.value;
    responseSelect.innerHTML=r.yCols.map((name,index)=>`<option value="${index}">${esc(name)}</option>`).join('');
    if(r.yCols[Number(previousResponse)])responseSelect.value=previousResponse;
    const strata=[...new Set(r.pairwiseTransfers.map(record=>record.stratum))].sort((a,b)=>a==='All target samples'?-1:b==='All target samples'?1:a.localeCompare(b));
    stratumSelect.innerHTML=strata.map(value=>`<option value="${esc(value)}">${esc(value)}</option>`).join('');
    if(strata.includes(previousStratum))stratumSelect.value=previousStratum;
    const responseIndex=Number(responseSelect.value)||0,stratum=stratumSelect.value;
    const records=r.pairwiseTransfers.filter(record=>record.responseIndex===responseIndex&&record.stratum===stratum);
    const groups=[...new Set(r.pairwiseTransfers.flatMap(record=>[record.trainGroup,record.testGroup]))].sort((a,b)=>String(a).localeCompare(String(b)));
    const lookup=new Map(records.map(record=>[`${record.trainGroup}\u0000${record.testGroup}`,record]));
    const table=`<div class="transfer-matrix-scroll"><table class="transfer-matrix-table"><thead><tr><th scope="col">Train ↓ / test →</th>${groups.map(group=>`<th scope="col">${esc(group)}</th>`).join('')}</tr></thead><tbody>${groups.map(source=>`<tr><th scope="row">${esc(source)}</th>${groups.map(target=>{if(source===target)return '<td class="transfer-diagonal">—</td>';const item=lookup.get(`${source}\u0000${target}`);if(!item)return '<td class="transfer-missing">Not available</td>';return `<td title="Source n=${item.sourceN}; selected components=${item.components}; bias=${fmt(item.bias,3)}"><b>R² ${fmt(item.r2,2)}</b><span>RMSE ${fmt(item.rmse,3)} · n ${item.n}</span><small>Spectral shift ${fmt(item.spectralShift,2)} · trait shift ${fmt(item.labelShift,2)} · ΔRMSE ${fmt(item.transferRmseGap,3)}</small></td>`;}).join('')}</tr>`).join('')}</tbody></table></div>`;
    $('#pairwiseTransferMatrix').innerHTML=table;
    $('#pairwiseTransferSummary').textContent=`${r.groupCol} transfer · ${groups.length} groups · ${groups.length*(groups.length-1)} directed source → target comparisons · ${r.transferInnerGroupColumn?`component selection grouped by ${r.transferInnerGroupColumn}`:'component selection uses sample-level folds within each source group'}. The final PLSR model is fitted on all ${r.joined} matched samples.`;
    $('#transferShiftNote').textContent=`Response: ${r.yCols[responseIndex]}${r.transferStrataColumn?` · breakdown: ${r.transferStrataColumn} = ${stratum}`:''}`;
    responseSelect.onchange=()=>drawPairwiseTransfer(r);stratumSelect.onchange=()=>drawPairwiseTransfer(r);
  }
  function renderApplicabilityDiagnostics(r){
    const card=$('#applicabilityCard'),host=$('#applicabilitySamples'),summary=$('#applicabilitySummary'),samples=r.applicabilitySamples||[];
    card.hidden=!r.applicability||!samples.length;
    if(card.hidden)return;
    const flagged=samples.filter(item=>item.novelty_ratio>1).length;
    summary.textContent=`${flagged} of ${samples.length} calibration spectra exceed the empirical reference envelope in the fitted PLS space. The threshold is a screening reference, not an error rate or guarantee.`;
    const ordered=samples.slice().sort((a,b)=>b.novelty_ratio-a.novelty_ratio).slice(0,30);
    host.innerHTML=`<div class="applicability-table-scroll"><table class="transfer-matrix-table applicability-table"><thead><tr><th scope="col">Sample ID</th><th scope="col">Novelty ratio</th><th scope="col">PLS score distance / limit</th><th scope="col">Q residual / limit</th><th scope="col">Screen</th></tr></thead><tbody>${ordered.map(item=>`<tr><th scope="row" title="${esc(item.sample_id)}">${esc(item.sample_id)}</th><td>${fmt(item.novelty_ratio,3)}</td><td>${fmt(item.t2_ratio,3)}</td><td>${fmt(item.q_residual_ratio,3)}</td><td>${item.novelty_ratio>1?'Beyond reference':'Within reference'}</td></tr>`).join('')}</tbody></table></div>`;
  }
  function renderGroupOnly(r){
    const grouped=r.groupAnalysis,groupKey=r.groupAnalysisColumnKey||state.activeRunConfig?.groupAnalysisColumn||'',groupLabel=grouped.column;
    state.manifest={app:'Spectrology Spectral Ecology Workbench',version:'0.1.0',created_at:new Date().toISOString(),software:{analysis:'Embedded PCA and PLS-DA spectral comparison',numpy:r.numpyVersion||null,browser:navigator.userAgent,source_file:'assets/js/app.js'},input_files:state.files,alignment:{id_column:r.id,matched_samples:r.ids.length},settings:{method:'Centered PCA, sample-level cross-validated PLS-DA, and per-band one-way ANOVA',group_column:groupLabel,group_column_key:groupKey,group_count:r.groupCount,preprocessing:r.preprocess,seed:r.seed,pls_da_split:'stratified sample-level folds'},grouped_spectral_comparison:{enabled:true,group_column:groupLabel,groups:Object.fromEntries(grouped.classes.map((name,index)=>[name,grouped.counts[index]])),pca_method:'centered raw-spectrum PCA',pls_da:{folds:grouped.plsdaFolds,accuracy:grouped.plsdaAccuracy,split:'stratified sample-level folds'},band_test:'one-way ANOVA F statistic by spectral band; nominal, unadjusted'},notes:['Classification metrics use sample-level folds. Related samples, plants, plots, or sites may occur in both training and validation unless the design itself prevents this.','PCA and per-band ANOVA are descriptive comparisons; they do not establish transfer to new sites or causal chemical mechanisms.','Input files were processed locally in the browser.']};
    showResults(['.results-header','#analysisRoadmap','#groupAnalysisCard','#reproducibility']);
    $('.results-actions').hidden=false;$('.results-actions').querySelectorAll(':scope > button:not(#downloadAnalysisReport)').forEach(button=>button.hidden=true);$('#toggleConfidenceBands').hidden=true;
    $('#resultSummary').textContent=r.ids.length+' matched samples · grouped spectral comparison only';
    $('#customAnalysis').hidden=true;
    renderGroupAnalysis(r);renderAnalysisRoadmap(r);
    $('#groupAnalysisCard').scrollIntoView({behavior:'smooth',block:'start'});
  }
  function render(r){
    if(r.groupOnly){renderGroupOnly(r);return;}
    $('.results-actions').hidden=false;
    if(!customJobRunning){customDownloadUrl='';$('#customPipelineResults').hidden=true;$('#customPipelineLogDetails').hidden=true;$('#customPipelineProgress').hidden=true;$('#customPipelineState').textContent=customScriptSource?'SCRIPT READY':'READY WHEN SCRIPT SELECTED';$('#customPipelineSummary').textContent='PLSR complete. Select a script that reads the named Spectrology inputs and writes results to its output directory.';}
    const outputCards=['.results-header','.mean-spectrum-card','.result-visuals','.results-lower','.caution-card','#reproducibility'];
    if(r.groupAnalysis)outputCards.push('#groupAnalysisCard');
    if(r.vipEnabled)outputCards.push('.vip-card');
    if(r.correlationEnabled)outputCards.push('.correlation-card');
    if(r.heatmapEnabled)outputCards.push('.heatmap-card');
    if(r.pairwiseTransferEnabled)outputCards.push('#pairwiseTransferCard');
    if(r.applicability)outputCards.push('#applicabilityCard');
    showResults(outputCards);
    const mappingModelButton=$('#downloadMappingModel'),mappingPackageButton=$('#downloadMappingPackage');if(mappingModelButton){mappingModelButton.disabled=Boolean(r.metadataPredictors?.length);mappingModelButton.title=r.metadataPredictors?.length?'Mapping models cannot contain additional field-level predictors.':'Save coefficients, preprocessing, response labels, and spectral-axis metadata for full-resolution local raster mapping.';}if(mappingPackageButton){mappingPackageButton.disabled=Boolean(r.metadataPredictors?.length);mappingPackageButton.title=r.metadataPredictors?.length?'Local raster mapping requires a spectral-only calibration.':'Export model, band catalog, matched calibration matrix, and run record for the local raster mapper.';}
      $('#resultSummary').textContent=`${r.joined} matched samples · ${r.xCols.length} bands · ${r.xAxis.domains.join(' / ')} · nested ${r.validation==='loo'?(r.cvGroupCol?'leave-one-group-out':'leave-one-out'):(r.cvGroupCol?'repeated '+r.folds+'-fold grouped CV':'repeated '+r.folds+'-fold CV')}${r.pairwiseTransferEnabled?' · pairwise transfer assessment':''} · ${r.bestComp} final components${r.metadataPredictors?.length?` · ${r.metadataPredictors.length} additional predictors`:''}${r.applicability?' · spectral-domain reference ready':''}`;
    const trait=$('#traitSelect');trait.innerHTML=r.yCols.map((name,i)=>`<option value="${i}">${esc(name)}${r.responseUnits?.[name]?` (${esc(r.responseUnits[name])})`:''}</option>`).join('');trait.onchange=()=>{renderTrait(r,Number(trait.value));drawPairwiseTransfer(r);};
    drawLoadings(r);renderTrait(r,0);renderGroupAnalysis(r);renderAnalysisRoadmap(r);
    drawPairwiseTransfer(r);
    renderApplicabilityDiagnostics(r);
    $('.correlation-card').hidden=!r.correlationEnabled;$('.heatmap-card').hidden=!r.heatmapEnabled;$('.vip-card').hidden=!r.vipEnabled;
    if(r.correlationEnabled)drawCorrelationMatrix(r);
    const warnings=[];
    if(r.unmatchedX||r.unmatchedY||r.blankIdX||r.blankIdY)warnings.push(`${r.unmatchedX} spectra and ${r.unmatchedY} response rows could not be aligned by ID; ${r.blankIdX} spectra and ${r.blankIdY} response rows had blank IDs.`);
    const naSpectra=state.files.spectra?.naRowsDetected||0,naTraits=state.files.traits?.naRowsDetected||0;
    if(r.missingX||r.missingY)warnings.push(`Excluded ${r.missingX} spectral and ${r.missingY} response rows missing required selected fields; ${naSpectra} and ${naTraits} rows contained NA markers in any field at upload.`);
    warnings.push('Reported metrics use nested validation: each outer fold was held out while inner folds selected its component count. This evaluates the chosen workflow within the supplied sampling design; independent transfer validation is still needed for new sites, seasons, species, or sensors.');
    setNotice(warnings.join(' '));$('#validationNotice').className='notice';updateStatus();if(!state.batchProgress)$('#results').scrollIntoView({behavior:'smooth',block:'start'});
    const custom=$('#customAnalysis');updateCustomPipelineVisibility();if(!custom.hidden){custom.classList.remove('custom-reveal');requestAnimationFrame(()=>custom.classList.add('custom-reveal'));}
    state.manifest={app:'Spectrology Spectral Ecology Workbench',version:'0.1.0',created_at:new Date().toISOString(),software:{analysis:'Embedded Python NIPALS PLSR via Pyodide',pyodide:'0.29.5',numpy:r.numpyVersion||null,browser:navigator.userAgent,source_file:'assets/js/app.js'},input_files:state.files,alignment:{id_column:r.id,matched_samples:r.joined,unmatched_spectra:r.unmatchedX,unmatched_responses:r.unmatchedY,blank_id_spectra:r.blankIdX,blank_id_responses:r.blankIdY,missing_value_samples_removed:r.missingSamples,missing_value_spectra_rows_excluded:r.missingX,missing_value_response_rows_excluded:r.missingY,na_marker_rows_detected_spectra:naSpectra,na_marker_rows_detected_responses:naTraits},validation_design:{strategy:r.evaluationValidation,split_unit:r.cvGroupCol?'groups':'matched samples',grouping_column:r.cvGroupCol||null,grouping_column_key:r.cvGroupCol?r.groupColumnKey:null,group_count:r.groupCount??null,interpretation:r.cvGroupCol?'Outer evaluation and inner component selection keep the selected groups intact.':'Sample-level folds may place related measurements in both training and validation; choose a grouping column matching the intended generalization target.'},settings:{method:'PLSR NIPALS, multiresponse',selected_responses:r.selectedResponses,response_units:r.responseUnits||{},signal_measure:state.activeRunConfig?.signalMeasure||$('#signalMeasure').value,signal_unit:state.activeRunConfig?.signalUnit??($('#signalUnit').value||null),validation:r.validation,performance_validation:r.evaluationValidation,outer_fold_selected_components:r.outerComponentCounts,group_column:r.groupCol||null,group_column_key:r.groupColumnKey||null,cross_validation_group_column:r.cvGroupCol||null,experimental_setup:{pairwise_group_transfer:r.pairwiseTransferEnabled,transfer_group_column:r.pairwiseTransferEnabled?r.groupCol:null,transfer_group_column_key:r.pairwiseTransferEnabled?r.groupColumnKey:null,breakdown_column:r.transferStrataColumn||null,breakdown_column_key:r.transferStrataKey||null,within_source_component_group_column:r.transferInnerGroupColumn||null,within_source_component_group_column_key:r.transferInnerGroupKey||null,final_model_fit:'all complete matched samples'},folds:r.folds,repeats:r.repeats,seed:r.seed,maximum_components:state.activeRunConfig?.components??Number($('#components').value),selected_components:r.bestComp,preprocessing:r.preprocess,additional_predictors:r.metadataPredictors.map(item=>({column:item.column,encoding:item.kind})),follow_on_analyses:{wold_style_vip:r.vipEnabled,prediction_heatmap:r.heatmapEnabled,spectral_trait_correlation_matrix:r.correlationEnabled,correlation_test:'two-sided Pearson, nominal p-values unadjusted for multiple comparisons'},selection_metric:'mean response-standardized RMSE across responses',response_scaling:state.activeRunConfig?.responseStandardize?'training-fold z-score for fitting; outputs inverse-transformed to original units':'raw response values',reported_r2:'predictive R2 = 1 - SSE/SST on nested held-out predictions; Pearson correlation is reported separately'},spectral_axis:{unit:r.xAxis.unit,label:r.xAxis.axisLabel,range:[Math.min(...r.xAxis.values),Math.max(...r.xAxis.values)],domains:r.xAxis.domains},dimensions:{samples:r.joined,spectral_bands:r.xCols.length,responses:r.yCols,additional_predictor_columns:r.metadataLabels.length,additional_predictor_features:r.metadataLabels,model_predictors:r.predictorLabels.length},metrics:Object.fromEntries(r.yCols.map((k,i)=>[k,{...r.metrics[i],unit:r.responseUnits?.[k]||null}])),notes:['Performance metrics use nested validation: outer held-out folds are scored after component count is selected using inner folds. Component diagnostic scores use repeated CV on the complete dataset and are not independent performance estimates.',r.cvGroupCol?`Nested validation kept ${r.cvGroupCol} groups intact.`:r.pairwiseTransferEnabled?`Nested performance validation used sample-level folds; directed pairwise transfer separately held out each ${r.groupCol} source/target pair.`:'Folds were randomly assigned without grouping by plot, site, campaign, or acquisition.','Pearson heatmap p-values are nominal and unadjusted for multiple comparisons; interpret as exploratory.',...(r.pairwiseTransferEnabled?['Pairwise transfer fits each source group only, selects components within that source, evaluates each other target group, and then fits the final production model on all complete matched samples. Spectral and trait shifts are standardized descriptive diagnostics; transfer RMSE gap is not a causal estimate of concept shift.']:[]),r.metadataPredictors.length?'Selected non-spectral fields were encoded as numeric columns or one-hot categorical levels; auxiliary predictors were standardized using each training fold.':'No additional non-spectral predictors were selected.','Rows with missing values in unused columns are retained; only fields selected for the run determine complete-case exclusions.','Response units are supplied by the user or inferred from the response header and are not independently validated.','Browser app; files were processed locally.']};state.manifest.spatial_mapping={enabled:false,status:'not run'};
    state.manifest.grouped_spectral_comparison=r.groupAnalysis?{enabled:true,group_column:r.groupAnalysis.column,groups:Object.fromEntries(r.groupAnalysis.classes.map((name,index)=>[name,r.groupAnalysis.counts[index]])),pca_method:"centered raw-spectrum PCA",pls_da:{folds:r.groupAnalysis.plsdaFolds,accuracy:r.groupAnalysis.plsdaAccuracy,split:"stratified sample-level folds"},band_test:"one-way ANOVA F statistic by spectral band; nominal, unadjusted"}:{enabled:false};
    state.manifest.applicability_domain=r.applicability?{available:true,method:r.applicability.method,reference_percentile:r.applicability.reference_percentile,reference_samples:r.applicability.reference_samples,t2_limit:r.applicability.t2_limit,q_residual_limit:r.applicability.q_residual_limit,interpretation:'Spectral novelty diagnostic only; values above the normalized reference envelope do not represent probabilities, prediction intervals, or guaranteed model failure.'}:{available:false,reason:'Not available for this model design.'};
    updateCustomPipelineControls();
  }

  // GeoTIFF reader, metadata parsing, and spectral-axis conversion are shared with
  // the browser GeoTIFF mapper via assets/js/geotiff-utils.js.
  function rasterBandAlignment(r,metadata){
    const bands=metadata.bands;if(r.metadataPredictors?.length)return {ok:false,message:'This calibration uses additional non-spectral predictors. To map this image, fit a spectral-only model because the GeoTIFF does not contain those field-level covariates.'};
    if(metadata.wavelengths&&['nm','um','cm1'].includes(r.xAxis.unit)){
      const rasterNm=metadata.wavelengths.map(value=>wavelengthNm(value,metadata.wavelengthUnit));if(rasterNm.some(value=>!Number.isFinite(value)))return {ok:false,message:`Raster wavelength metadata were found, but the wavelength unit “${metadata.wavelengthUnit||'unspecified'}” is not recognized. Export band wavelengths in nm or µm.`};
      const trainingNm=r.xAxis.values.map(value=>wavelengthNm(value,r.xAxis.unit));if(trainingNm.some(value=>!Number.isFinite(value)))return {ok:false,message:'Calibration spectral-axis units could not be converted to wavelength.'};
      const sorted=rasterNm.slice().sort((a,b)=>a-b),steps=sorted.slice(1).map((value,index)=>value-sorted[index]).filter(value=>value>0),tolerance=Math.min(2.5,Math.max(.05,(steps.length?Math.min(...steps):1)*.24)),order=[],used=new Set();
      for(const wavelength of trainingNm){let best=-1,distance=Infinity;rasterNm.forEach((candidate,index)=>{const delta=Math.abs(candidate-wavelength);if(delta<distance){best=index;distance=delta;}});if(distance>tolerance||used.has(best))return {ok:false,message:`Raster wavelengths do not contain every calibration band within ${fmtCompact(tolerance,2)} nm. Harmonize the image to the calibration band centers and try again.`};used.add(best);order.push(best);}
      return {ok:true,order,method:`wavelength match · ${metadata.bands} raster bands · tolerance ${fmtCompact(tolerance,2)} nm`};
    }
    if(bands!==r.xCols.length)return {ok:false,message:`No usable wavelength labels were found and the raster has ${bands} bands, while calibration X has ${r.xCols.length}. Spectrology needs matching wavelength metadata or an equal band count.`};
    if(!$('#mapBandOrderConfirm').checked)return {ok:false,message:'No wavelength labels were found. Confirm that the raster bands are in exactly the same order as calibration X.'};
    return {ok:true,order:Array.from({length:bands},(_,index)=>index),method:'user-confirmed identical band order'};
  }
  function updateSpatialReadiness(){const r=state.result,m=state.raster?.metadata,button=$('#runSpatialMap');if(!button)return;const status=$('#rasterMeta');if(!r){button.disabled=true;return;}if(r.metadataPredictors?.length){button.disabled=true;return;}if(!state.raster){button.disabled=true;return;}const alignment=rasterBandAlignment(r,m);button.disabled=!alignment.ok;if(alignment.ok)status.textContent=`GeoTIFF ready · ${m.width.toLocaleString()} × ${m.height.toLocaleString()} pixels · ${m.bands} bands · ${alignment.method}`;else if(!alignment.message.includes('confirm'))status.textContent=`GeoTIFF loaded · ${m.width.toLocaleString()} × ${m.height.toLocaleString()} · ${alignment.message}`;else status.textContent=`GeoTIFF loaded · ${m.width.toLocaleString()} × ${m.height.toLocaleString()} · wavelength metadata not detected; confirm band order below.`;}
  let mapRequestNumber=0;
  function predictRasterBlock(values,rows,r,responseIndex){return new Promise((resolve,reject)=>{const worker=getAnalysisWorker(),id=++mapRequestNumber,payload={rows,bands:r.xCols.length,preprocess:r.preprocess,spectral_center:r.finalModel.spectralCenter,x_mean:r.finalModel.xMean,coefficients:r.finalModel.coefficients,y_mean:r.finalModel.yMean,response_index:responseIndex},cleanup=()=>{worker.removeEventListener('message',onMessage);worker.removeEventListener('error',onError);},onMessage=event=>{const message=event.data;if(message.id!==id||!['map_result','map_error'].includes(message.type))return;cleanup();message.type==='map_error'?reject(new Error(message.message)):resolve(message.values);},onError=event=>{cleanup();reject(new Error(event.message||'The Python worker stopped while predicting raster pixels.'));};worker.addEventListener('message',onMessage);worker.addEventListener('error',onError,{once:true});worker.postMessage({type:'map_predict',id,payload,values},[values.buffer]);});}
  function mapColor(value,min,max){const ramp=[[40,78,71],[81,124,89],[159,177,119],[219,204,145],[176,113,73]],t=Math.max(0,Math.min(1,(value-min)/(max-min||1)))*(ramp.length-1),i=Math.floor(t),f=t-i,a=ramp[i],b=ramp[Math.min(i+1,ramp.length-1)];return [0,1,2].map(k=>Math.round(a[k]*(1-f)+b[k]*f));}
  function drawSpatialMap(result){const canvas=$('#spatialMapCanvas'),ctx=canvas.getContext('2d',{alpha:true}),{width,height,predictions}=result;canvas.width=width;canvas.height=height;const image=ctx.createImageData(width,height),valid=[];for(const value of predictions)if(Number.isFinite(value))valid.push(value);valid.sort((a,b)=>a-b);if(!valid.length)throw new Error('No valid pixel predictions were produced. Check the raster nodata value and band values.');const low=valid[Math.floor((valid.length-1)*.02)],high=valid[Math.floor((valid.length-1)*.98)]||low;for(let i=0;i<predictions.length;i++){const value=predictions[i],offset=i*4;if(!Number.isFinite(value)){image.data[offset+3]=0;continue;}const [red,green,blue]=mapColor(value,low,high);image.data[offset]=red;image.data[offset+1]=green;image.data[offset+2]=blue;image.data[offset+3]=255;}ctx.putImageData(image,0,0);$('#mapResultTitle').textContent=`Predicted ${result.response}${result.responseUnit?` (${result.responseUnit})`:''}`;const crs=result.crs?`EPSG:${result.crs}`:'CRS code not identified';$('#mapMetadataSummary').textContent=`${width.toLocaleString()} × ${height.toLocaleString()} pixels · ${result.validPixels.toLocaleString()} mapped · ${result.alignment} · ${crs} · ${result.boundsText}`;const unit=result.responseUnit?` ${result.responseUnit}`:'';$('#mapMinLabel').textContent=`${fmtCompact(low,4)}${unit}`;$('#mapMaxLabel').textContent=`${fmtCompact(high,4)}${unit}`;$('#mapPixelCount').textContent=`${result.validPixels.toLocaleString()} pixels · color limits are 2nd–98th percentiles`;$('#spatialResult').hidden=false;}
  async function runSpatialPrediction(){
    const r=state.result;if(!r||!state.raster)return;const button=$('#runSpatialMap'),progress=$('#spatialProgress');button.disabled=true;$('#runModel').disabled=true;progress.hidden=false;progress.textContent='Preparing GeoTIFF and checking metadata…';$('#spatialResult').hidden=true;
    try{
      const {image,metadata}=state.raster,alignment=rasterBandAlignment(r,metadata),sourceWidth=metadata.width,sourceHeight=metadata.height,sourcePixels=sourceWidth*sourceHeight;if(!alignment.ok)throw new Error(alignment.message);if(!Number.isSafeInteger(sourcePixels))throw new Error('The raster dimensions exceed safe browser indexing limits.');if(!metadata.origin||!metadata.resolution||!metadata.bbox||!metadata.georefTags.ModelPixelScale||!metadata.georefTags.ModelTiepoint)throw new Error('This TIFF is missing a supported georeferencing transform. Export it as a north-up GeoTIFF with ModelPixelScale and ModelTiepoint metadata.');
      // Keep the in-memory prediction layer bounded. Large source rasters are sampled onto
      // a coarser grid automatically; tiled reads still access the source file by windows.
      const maximumOutputPixels=8_000_000;let downsample=Math.max(1,Math.ceil(Math.sqrt(sourcePixels/maximumOutputPixels))),width,height;do{width=Math.ceil(sourceWidth/downsample);height=Math.ceil(sourceHeight/downsample);if(width*height>maximumOutputPixels)downsample++;}while(width*height>maximumOutputPixels);const scaleX=sourceWidth/width,scaleY=sourceHeight/height;
      let redIndex=-1,nirIndex=-1;if($('#mapVegetationMask').checked){if(!['nm','um'].includes(r.xAxis.unit))throw new Error('The vegetation mask requires calibration wavelength coordinates in nm or µm.');const waveNm=r.xAxis.values.map(value=>wavelengthNm(value,r.xAxis.unit));redIndex=waveNm.reduce((best,value,index)=>Math.abs(value-670)<Math.abs(waveNm[best]-670)?index:best,0);nirIndex=waveNm.reduce((best,value,index)=>Math.abs(value-804)<Math.abs(waveNm[best]-804)?index:best,0);if(Math.abs(waveNm[redIndex]-670)>35||Math.abs(waveNm[nirIndex]-804)>40)throw new Error('A red band near 670 nm and NIR band near 804 nm are required for the optional paper-inspired vegetation/shadow mask.');}
      const predictions=new Float32Array(width*height);predictions.fill(NaN);const bandCount=r.xCols.length,tileWidth=Math.min(512,width),tileRows=Math.max(1,Math.min(64,Math.floor(1_000_000/(tileWidth*bandCount)))),noData=metadata.noData,selected=alignment.order;let validPixels=0,tilesDone=0,tilesTotal=Math.ceil(width/tileWidth)*Math.ceil(height/tileRows);
      for(let left=0;left<width;left+=tileWidth){const right=Math.min(width,left+tileWidth),cols=right-left;for(let top=0;top<height;top+=tileRows){const bottom=Math.min(height,top+tileRows),rows=bottom-top,sourceLeft=Math.floor(left*scaleX),sourceRight=Math.min(sourceWidth,Math.ceil(right*scaleX)),sourceTop=Math.floor(top*scaleY),sourceBottom=Math.min(sourceHeight,Math.ceil(bottom*scaleY)),rasters=await image.readRasters({window:[sourceLeft,sourceTop,sourceRight,sourceBottom],width:cols,height:rows,samples:selected,interleave:false}),pixelMax=cols*rows,packedMax=new Float32Array(pixelMax*bandCount),indices=new Int32Array(pixelMax);let n=0;
          for(let local=0;local<pixelMax;local++){const row=new Array(bandCount);let okay=true;for(let band=0;band<bandCount;band++){const value=Number(rasters[band][local]);if(!Number.isFinite(value)||(noData!=null&&value===noData)){okay=false;break;}row[band]=value;}if(!okay)continue;if(redIndex>=0){const red=row[redIndex],nir=row[nirIndex],ndvi=(nir-red)/(nir+red||1);if(!(ndvi>.6&&nir>.06))continue;}indices[n]=(top+Math.floor(local/cols))*width+left+(local%cols);for(let band=0;band<bandCount;band++)packedMax[n*bandCount+band]=row[band];n++;}
          if(n){const packed=packedMax.slice(0,n*bandCount),mapped=await predictRasterBlock(packed,n,r,Number($('#mapTrait').value));for(let index=0;index<n;index++)predictions[indices[index]]=mapped[index];validPixels+=n;}
          tilesDone++;progress.textContent=`Predicting mapped grid · ${tilesDone.toLocaleString()} / ${tilesTotal.toLocaleString()} windows · ${validPixels.toLocaleString()} valid pixels${downsample>1?` · reduced ${downsample}× from source resolution`:''}`;await new Promise(resolve=>setTimeout(resolve,0));
        }}
      if(!validPixels)throw new Error('No valid pixels remained after nodata and vegetation-mask exclusions.');
      const response=r.yCols[Number($('#mapTrait').value)],responseUnit=r.responseUnits?.[response]||'',keys=metadata.keys||{},crs=keys.ProjectedCSTypeGeoKey||keys.GeographicTypeGeoKey||null,boundsText=metadata.bbox.map(value=>fmtCompact(value,5)).join(', '),georefTags={...metadata.georefTags};if(georefTags.ModelPixelScale){georefTags.ModelPixelScale=georefTags.ModelPixelScale.slice();georefTags.ModelPixelScale[0]*=scaleX;georefTags.ModelPixelScale[1]*=scaleY;}if(georefTags.ModelTransformation){georefTags.ModelTransformation=georefTags.ModelTransformation.slice();[0,4,8].forEach(index=>georefTags.ModelTransformation[index]*=scaleX);[1,5,9].forEach(index=>georefTags.ModelTransformation[index]*=scaleY);}const resolution=metadata.resolution?[metadata.resolution[0]*scaleX,metadata.resolution[1]*scaleY]:null,mapResult={width,height,sourceWidth,sourceHeight,downsampleX:scaleX,downsampleY:scaleY,predictions,validPixels,response,responseUnit,crs,bbox:metadata.bbox,origin:metadata.origin,resolution,geoKeys:keys,georefTags,noData:-9999,alignment:alignment.method,mask:$('#mapVegetationMask').checked,source:state.raster.file.name,boundsText};state.mapResult=mapResult;
      state.manifest.spatial_mapping={enabled:true,source_raster:mapResult.source,source_dimensions:{width:sourceWidth,height:sourceHeight},output_dimensions:{width,height},source_pixels:sourcePixels,valid_pixels:validPixels,downsample_x:scaleX,downsample_y:scaleY,crs:crs?`EPSG:${crs}`:null,bounding_box:metadata.bbox,pixel_origin:metadata.origin,output_pixel_resolution:resolution,band_alignment:alignment.method,response,response_unit:responseUnit||null,vegetation_shadow_mask:mapResult.mask?{ndvi_greater_than:0.6,nir_reflectance_greater_than:0.06,red_target_nm:670,nir_target_nm:804,assumed_reflectance_scale:'0–1'}:null,pixel_level_uncertainty:'not estimated; nested validation metrics describe calibration samples'};
      drawSpatialMap(mapResult);progress.hidden=true;clearNotice();
    }catch(error){progress.textContent=`Spatial prediction stopped: ${error.message}`;setNotice(`Spatial prediction stopped: ${error.message}`,'error');}finally{$('#runModel').disabled=false;updateStatus();updateSpatialReadiness();}
  }
  async function chooseRaster(file){if(!file)return;if(!/\.tiff?$/i.test(file.name)){setNotice('Choose a .tif or .tiff GeoTIFF image.','error');return;}const meta=$('#rasterMeta'),name=$('#rasterName'),button=$('#runSpatialMap');button.disabled=true;state.raster=null;state.mapResult=null;$('#spatialResult').hidden=true;name.textContent=file.name;meta.textContent=`Opening GeoTIFF metadata · ${file.name} · raster windows will be read on demand`;try{const library=await ensureGeoTIFF();const tiff=await library.fromBlob(file),image=await tiff.getImage(),metadata=await inspectGeoTIFF(image);if(metadata.bands<2)throw new Error('The image has fewer than two spectral bands. Choose a multispectral or hyperspectral reflectance raster.');if(!metadata.origin||!metadata.resolution||!metadata.bbox)throw new Error('No geospatial transform was found. Choose a georeferenced GeoTIFF.');state.raster={file,tiff,image,metadata};updateSpatialReadiness();}catch(error){meta.textContent=`Raster could not be read · ${error.message}`;state.raster=null;button.disabled=true;setNotice(`GeoTIFF: ${error.message}`,'error');}}
  async function spatialGeoTIFFBlob(result=state.mapResult){if(!result)throw new Error('Build a spatial prediction map first.');const library=await ensureGeoTIFF();if(typeof library.writeArrayBuffer!=='function')throw new Error('The GeoTIFF writer is unavailable.');const values=new Float32Array(result.predictions.length);for(let index=0;index<values.length;index++)values[index]=Number.isFinite(result.predictions[index])?result.predictions[index]:result.noData;const metadata={width:result.width,height:result.height,...result.georefTags,...result.geoKeys,ImageDescription:`Predicted ${result.response}${result.responseUnit?` (${result.responseUnit})`:''}`,GDAL_NODATA:String(result.noData)},arrayBuffer=await library.writeArrayBuffer(values,metadata);return new Blob([arrayBuffer],{type:'image/tiff'});}

  function fmt(n,d=2){return Number.isFinite(n)?n.toFixed(d):'—';}
  // Compact spectral-axis labels: retain useful precision without padded decimal zeros.
  function fmtCompact(n,d=5){if(!Number.isFinite(n))return '—';return n.toFixed(d).replace(/(?:\.0+|(?:(\.\d*?)0+))$/,'$1');}
  // Read the actual chart-host dimensions so each SVG's coordinate system and
  // axis layout can be rebuilt for the space available at this window size.
  function plotDimensions(selector,fallbackWidth,fallbackHeight){const box=$(selector)?.getBoundingClientRect();return {w:Math.max(640,Math.round(box?.width||fallbackWidth)),h:Math.max(120,Math.round(box?.height||fallbackHeight))};}
  // Native SVG chart builders keep the app dependency-free and expose units, ticks, and response-specific summaries.
  function renderTrait(r,j){
    const obs=r.Y.map(row=>row[j]),pred=r.predictions.map(row=>row[j]),m=r.metrics[j],trait=r.yCols[j];
    const responseUnit=r.responseUnits?.[trait]?.trim()||'unit not specified';
    $('#metricGrid').innerHTML=`<div class="metric"><label>NESTED CV PREDICTIVE R²</label><strong>${fmt(m.r2,3)}</strong><small>${esc(trait)} · 1 − SSE/SST · Pearson r ${fmt(m.correlation,3)}</small><details class="metric-explainer"><summary>How to read</summary><p>Predictive R² compares held-out prediction errors with predicting the response mean. 1 is perfect; 0 is no better than that baseline; values below 0 are worse. It is not the square of Pearson correlation.</p></details></div><div class="metric"><label>NESTED CV RMSE</label><strong>${fmt(m.rmse,3)}</strong><small>${esc(responseUnit)}</small><details class="metric-explainer"><summary>How to read</summary><p>Root mean squared error is the typical prediction error size, with larger errors weighted more. It uses the response’s units; lower is better when comparing the same trait and dataset.</p></details></div><div class="metric"><label>NESTED CV BIAS</label><strong>${fmt(m.bias,3)}</strong><small>${esc(responseUnit)} · predicted − observed</small><details class="metric-explainer"><summary>How to read</summary><p>Bias is the average predicted minus observed value. Positive values indicate overprediction on average; negative values indicate underprediction.</p></details></div><div class="metric"><label>N · FINAL COMPONENTS</label><strong>${r.joined} · ${r.bestComp}</strong><small>matched samples · selected by full-data inner CV</small><details class="metric-explainer"><summary>How to read</summary><p>The first number is the matched sample count. Components are compressed spectral patterns; their count is selected using the full-data inner cross-validation procedure and is not itself a measure of accuracy.</p></details></div>`;
    $('#scatterMetric').textContent=`Predictive R² ${fmt(m.r2,3)} · Pearson r ${fmt(m.correlation,3)} · RMSE ${fmt(m.rmse,3)} ${responseUnit} · bias ${fmt(m.bias,3)} ${responseUnit}`;
    const {w,h}=plotDimensions('#scatterPlot',640,380),axisFont=Math.max(8,Math.min(10,w/64)),lo=Math.min(...obs,...pred),hi=Math.max(...obs,...pred),span=hi-lo||1,min=lo-span*.06,max=hi+span*.06,ticks=niceTicks(min,max,Math.max(3,Math.min(7,Math.floor(w/75)))),tickChars=Math.max(...ticks.map(t=>fmt(t,2).length)),pad={l:Math.max(66,Math.min(96,tickChars*axisFont*.72+42)),r:22,t:18,b:68},x=v=>pad.l+(v-min)/(max-min)*(w-pad.l-pad.r),y=v=>h-pad.b-(v-min)/(max-min)*(h-pad.t-pad.b);
    let html=`<svg viewBox="0 0 ${w} ${h}" role="group" aria-label="Cross-validated observed versus predicted ${esc(trait)}; focus points for exact values"><line x1="${pad.l}" y1="${h-pad.b}" x2="${w-pad.r}" y2="${h-pad.b}" stroke="#758176"/><line x1="${pad.l}" y1="${pad.t}" x2="${pad.l}" y2="${h-pad.b}" stroke="#758176"/>`;
    ticks.forEach(t=>{html+=`<line x1="${pad.l}" y1="${y(t)}" x2="${w-pad.r}" y2="${y(t)}" stroke="#e8ece6"/><line x1="${x(t)}" y1="${h-pad.b}" x2="${x(t)}" y2="${h-pad.b+4}" stroke="#758176"/><text x="${pad.l-7}" y="${y(t)+axisFont*.4}" text-anchor="end" font-size="${axisFont}" fill="#738075">${fmt(t,2)}</text><text x="${x(t)}" y="${h-pad.b+axisFont*1.7}" text-anchor="middle" font-size="${axisFont}" fill="#738075">${fmt(t,2)}</text>`;});
    const meanObs=obs.reduce((sum,value)=>sum+value,0)/obs.length,meanPred=pred.reduce((sum,value)=>sum+value,0)/pred.length,slope=obs.reduce((sum,value,i)=>sum+(value-meanObs)*(pred[i]-meanPred),0)/(obs.reduce((sum,value)=>sum+(value-meanObs)**2,0)||1),intercept=meanPred-slope*meanObs;
    html+=`<line x1="${x(min)}" y1="${y(min)}" x2="${x(max)}" y2="${y(max)}" stroke="#d43f3a" stroke-width="2" stroke-dasharray="6 4"><title>1:1 reference line</title></line><line x1="${x(min)}" y1="${y(slope*min+intercept)}" x2="${x(max)}" y2="${y(slope*max+intercept)}" stroke="#356e4c" stroke-width="2"><title>Linear trend through observed and nested held-out predicted values</title></line><g font-size="9" font-family="Arial,sans-serif"><line x1="${w-pad.r-184}" y1="${pad.t+7}" x2="${w-pad.r-160}" y2="${pad.t+7}" stroke="#d43f3a" stroke-width="2" stroke-dasharray="6 4"/><text x="${w-pad.r-155}" y="${pad.t+10}" fill="#58695c">1:1 reference</text><line x1="${w-pad.r-184}" y1="${pad.t+23}" x2="${w-pad.r-160}" y2="${pad.t+23}" stroke="#356e4c" stroke-width="2"/><text x="${w-pad.r-155}" y="${pad.t+26}" fill="#58695c">PLSR fitted trend</text></g>`;
    obs.forEach((value,i)=>html+=`<circle tabindex="0" aria-label="Sample ${esc(r.ids[i])}: observed ${fmt(value,4)} ${esc(responseUnit)}, predicted ${fmt(pred[i],4)} ${esc(responseUnit)}" cx="${x(value)}" cy="${y(pred[i])}" r="3.4" fill="#477b5b" fill-opacity=".72"><title>${esc(r.ids[i])}: observed ${fmt(value,4)}, predicted ${fmt(pred[i],4)}</title></circle>`);
    html+=`<text x="${(pad.l+w-pad.r)/2}" y="${h-13}" text-anchor="middle" font-size="${Math.min(11,axisFont+1)}" fill="#58695c">Observed (${esc(responseUnit)})</text><text transform="translate(15 ${(pad.t+h-pad.b)/2}) rotate(-90)" text-anchor="middle" font-size="${Math.min(11,axisFont+1)}" fill="#58695c">Predicted (${esc(responseUnit)})</text></svg>`;$('#scatterPlot').innerHTML=html;
    if(r.vipEnabled)drawVIP(r,j);drawSpectrum(r,j);if(r.heatmapEnabled)drawPredictionHeatmap(r,j);
  }

  function renderAnalysisRoadmap(r){
    const host=$('#analysisRoadmap');if(!host)return;
    const steps=[{label:'Matched spectra and responses',detail:`${r.joined||r.ids?.length||0} matched samples · ${r.xCols.length} spectral bands`,ran:true,target:r.groupOnly?'#groupAnalysisCard':'#spectrumPlot'}];
    if(r.groupAnalysis)steps.push({label:`Compare groups by ${r.groupAnalysis.column}`,detail:`PCA, ${r.groupAnalysis.plsdaAccuracy==null?'PLS-DA unavailable':'cross-validated PLS-DA'}, and per-band ANOVA`,ran:true,target:'#groupAnalysisCard'});
    else steps.push({label:'Categorical group comparison',detail:'Not selected for this run',ran:false});
    if(!r.groupOnly){steps.push({label:'Numeric trait prediction',detail:`PLSR with nested cross-validation · ${r.yCols.length} response${r.yCols.length===1?'':'s'}`,ran:true,target:'#metricGrid'});if(r.vipEnabled)steps.push({label:'VIP band ranking',detail:'Calculated for selected response traits',ran:true,target:'#vipPlot'});if(r.correlationEnabled)steps.push({label:'Band–trait correlations',detail:'Per-band Pearson correlations',ran:true,target:'#correlationHeatmap'});if(r.heatmapEnabled)steps.push({label:'Observed/predicted diagnostic',detail:'Nested held-out predictions',ran:true,target:'#predictionHeatmap'});if(r.pairwiseTransferEnabled)steps.push({label:'Ecological scale transfer',detail:'Directed group-to-group validation',ran:true,target:'#pairwiseTransferCard'});if(r.applicabilitySamples?.length)steps.push({label:'Calibration spectral applicability',detail:'In-fit novelty diagnostics',ran:true,target:'#applicabilityCard'});}
    else steps.push({label:'Numeric trait prediction',detail:'Not selected for this run',ran:false});
    host.innerHTML='<div class="roadmap-heading"><span class="step-kicker">THIS RUN · ANALYSIS ROADMAP</span><span>Completed steps link to their outputs</span></div><ol>'+steps.map((step,index)=>`<li class="${step.ran?'is-complete':'is-skipped'}"><span class="roadmap-number">${step.ran?'✓':String(index+1).padStart(2,'0')}</span><div><b>${esc(step.label)}</b><small>${esc(step.detail)}</small></div>${step.ran?`<a href="${step.target}">View ↓</a>`:'<span class="roadmap-state">Not run</span>'}</li>`).join('')+'</ol>';
    host.hidden=false;
  }
  function renderGroupAnalysis(r){
    const card=$('#groupAnalysisCard'),a=r.groupAnalysis;
    card.hidden=!a;if(!a)return;
    $('#groupAnalysisTitle').textContent='Spectra by '+a.column;
    let selectionPanel=$('#groupSelectionDetails');if(!selectionPanel){selectionPanel=document.createElement('section');selectionPanel.id='groupSelectionDetails';selectionPanel.className='group-selection-details';selectionPanel.setAttribute('aria-live','polite');$('#groupAnalysisCard').append(selectionPanel);}selectionPanel.innerHTML='<h4>Selected samples and metadata</h4><p>Click a group in the legend to filter the PCA points, or click a PCA point to inspect its sample metadata.</p>';
    $('#groupAnalysisSummary').textContent=a.sampleCount+' matched samples across '+a.classes.length+' groups: '+a.classes.map((name,i)=>name+' (n='+a.counts[i]+')').join(' · ')+'. Grouped curves show raw spectral means and ±1 SD.';
    const accessiblePalette=['#0072B2','#E69F00','#009E73','#D55E00','#CC79A7','#56B4E9','#A6761D','#666666'];
    const palette=a.classes.map((_,i)=>accessiblePalette[i%accessiblePalette.length]);
    const w0=plotDimensions('#groupSpectrumPlot',720,300),w=w0.w,h=w0.h,p={l:72,r:22,t:22,b:52},waves=r.xAxis.values;
    const mins=a.means.map((m,g)=>m.map((v,i)=>v-a.standardDeviations[g][i])),maxs=a.means.map((m,g)=>m.map((v,i)=>v+a.standardDeviations[g][i]));
    let ymin=Math.min(...mins.flat()),ymax=Math.max(...maxs.flat()),yr=ymax-ymin||1;ymin-=yr*.06;ymax+=yr*.06;
    const xmin=Math.min(...waves),xmax=Math.max(...waves),x=v=>p.l+(v-xmin)/(xmax-xmin||1)*(w-p.l-p.r),y=v=>h-p.b-(v-ymin)/(ymax-ymin)*(h-p.t-p.b),xt=niceTicks(xmin,xmax,5),yt=niceTicks(ymin,ymax,5),order=waves.map((_,i)=>i).sort((i,j)=>waves[i]-waves[j]);
    let svg='<svg viewBox="0 0 '+w+' '+h+'" role="img" aria-label="Group mean spectra by '+esc(a.column)+'"><line x1="'+p.l+'" y1="'+(h-p.b)+'" x2="'+(w-p.r)+'" y2="'+(h-p.b)+'" stroke="#68786e"/><line x1="'+p.l+'" y1="'+p.t+'" x2="'+p.l+'" y2="'+(h-p.b)+'" stroke="#68786e"/>';
    yt.forEach(v=>svg+='<line x1="'+p.l+'" y1="'+y(v)+'" x2="'+(w-p.r)+'" y2="'+y(v)+'" stroke="#e8ece6"/><text x="'+(p.l-7)+'" y="'+(y(v)+3)+'" text-anchor="end" font-size="9" fill="#718075">'+fmtCompact(v)+'</text>');
    xt.forEach(v=>svg+='<text x="'+x(v)+'" y="'+(h-p.b+16)+'" text-anchor="middle" font-size="9" fill="#718075">'+fmtCompact(v)+'</text>');
    a.classes.forEach((label,g)=>{const color=palette[g%palette.length],mean=a.means[g],sd=a.standardDeviations[g],upper=order.map(i=>x(waves[i])+','+y(mean[i]+sd[i])).join(' '),low=order.slice().reverse().map(i=>x(waves[i])+','+y(mean[i]-sd[i])).join(' '),line=order.map(i=>x(waves[i])+','+y(mean[i])).join(' '),step=Math.max(1,Math.ceil(waves.length/Math.max(1,Math.floor(2500/a.classes.length))));svg+='<g data-spectral-group="'+g+'"><polygon class="confidence-band" points="'+upper+' '+low+'" fill="'+color+'" fill-opacity=".10"/><polyline points="'+line+'" fill="none" stroke="'+color+'" stroke-width="2"/>'+order.filter((_,k)=>k%step===0||k===order.length-1).map(i=>'<circle cx="'+x(waves[i])+'" cy="'+y(mean[i])+'" r="5" fill="transparent" tabindex="0" aria-label="'+esc(label)+' at '+fmtCompact(waves[i])+' '+esc(axisUnitLabel(r.xAxis.unit))+': mean '+fmtCompact(mean[i])+', SD '+fmtCompact(sd[i])+'"><title>'+esc(label)+' · '+fmtCompact(waves[i])+' '+esc(axisUnitLabel(r.xAxis.unit))+' · mean '+fmtCompact(mean[i])+' · SD '+fmtCompact(sd[i])+' · n='+a.counts[g]+'</title></circle>').join('')+'</g>';});
    svg+='<text x="'+((p.l+w-p.r)/2)+'" y="'+(h-10)+'" text-anchor="middle" font-size="10" fill="#58695c">'+esc(r.xAxis.axisLabel)+'</text><text transform="translate(14 '+((p.t+h-p.b)/2)+') rotate(-90)" text-anchor="middle" font-size="10" fill="#58695c">'+esc(state.activeRunConfig?.signalMeasure||'Signal')+'</text></svg>';
    $('#groupSpectrumPlot').innerHTML=svg;$('#groupLegend').innerHTML=a.classes.map((label,g)=>'<button type="button" data-toggle-group="'+g+'" aria-pressed="true"><i style="background:'+palette[g]+'"></i>'+esc(label)+' · n='+a.counts[g]+'</button>').join('')+'<button type="button" id="clearGroupFilter" class="outline-btn">Clear filter</button>';
    const sz=plotDimensions('#groupPcaPlot',720,300),pw=sz.w,ph=sz.h,q={l:62,r:20,t:22,b:48},xs=a.scores.map(v=>v[0]),ys=a.scores.map(v=>v[1]),xlo=Math.min(...xs),xhi=Math.max(...xs),ylo=Math.min(...ys),yhi=Math.max(...ys),xspan=xhi-xlo||1,yspan=yhi-ylo||1,px=v=>q.l+(v-(xlo-xspan*.08))/(xspan*1.16)*(pw-q.l-q.r),py=v=>ph-q.b-(v-(ylo-yspan*.08))/(yspan*1.16)*(ph-q.t-q.b);
    let psvg='<svg viewBox="0 0 '+pw+' '+ph+'" role="img" aria-label="PCA biplot of sample scores and wavelength loadings for '+esc(a.column)+'"><defs><marker id="pcaLoadingArrow" markerWidth="7" markerHeight="7" refX="6" refY="3.5" orient="auto"><path d="M0 0 7 3.5 0 7Z" fill="#405448"/></marker></defs><line x1="'+q.l+'" y1="'+(ph-q.b)+'" x2="'+(pw-q.r)+'" y2="'+(ph-q.b)+'" stroke="#68786e"/><line x1="'+q.l+'" y1="'+q.t+'" x2="'+q.l+'" y2="'+(ph-q.b)+'" stroke="#68786e"/>';
    a.scores.forEach((score,i)=>{const g=a.classes.indexOf(a.sampleLabels[i]);psvg+='<circle data-spectral-group="'+g+'" tabindex="0" aria-label="Sample '+esc(a.sampleIds[i])+', group '+esc(a.sampleLabels[i])+', PC1 '+fmt(score[0],4)+', PC2 '+fmt(score[1],4)+'" cx="'+px(score[0])+'" cy="'+py(score[1])+'" r="4" fill="'+palette[g%palette.length]+'" fill-opacity=".76"><title>'+esc(a.sampleIds[i])+' · '+esc(a.sampleLabels[i])+' · PC1 '+fmt(score[0],4)+' · PC2 '+fmt(score[1],4)+'</title></circle>';});
    const loadings=(a.loadings||[]).map((v,i)=>({i,x:v[0]||0,y:v[1]||0,magnitude:Math.hypot(v[0]||0,v[1]||0)})).sort((u,v)=>v.magnitude-u.magnitude).slice(0,10),maxLX=Math.max(...loadings.map(v=>Math.abs(v.x)),1e-12),maxLY=Math.max(...loadings.map(v=>Math.abs(v.y)),1e-12),arrowScale=Math.min(xspan*.24/maxLX,yspan*.24/maxLY);
    loadings.forEach(({i,x,y})=>{const x1=px(0),y1=py(0),x2=px(x*arrowScale),y2=py(y*arrowScale),label=String(r.xCols[i]);psvg+='<line class="pca-loading-vector" x1="'+x1+'" y1="'+y1+'" x2="'+x2+'" y2="'+y2+'" stroke="#405448" stroke-width="1.2" marker-end="url(#pcaLoadingArrow)"/><text class="pca-loading-label" x="'+(x2+4)+'" y="'+(y2-4)+'" font-size="9" fill="#405448"><title>'+esc(label)+' loading PC1 '+fmt(x,3)+' · PC2 '+fmt(y,3)+'</title>'+esc(label)+'</text>';});
    psvg+='<text x="'+((q.l+pw-q.r)/2)+'" y="'+(ph-10)+'" text-anchor="middle" font-size="10" fill="#58695c">PC1 · '+fmt((a.explainedVariance[0]||0)*100,1)+'%</text><text transform="translate(14 '+((q.t+ph-q.b)/2)+') rotate(-90)" text-anchor="middle" font-size="10" fill="#58695c">PC2 · '+fmt((a.explainedVariance[1]||0)*100,1)+'%</text>';
    psvg+='</svg>';$('#groupPcaPlot').innerHTML=psvg;
    const legend=$('#groupLegend');if(legend&&!legend.dataset.ready){legend.dataset.ready='true';legend.addEventListener('click',event=>{if(event.target.closest('#clearGroupFilter')){legend.querySelectorAll('[data-toggle-group]').forEach(item=>item.setAttribute('aria-pressed','true'));$('#groupPcaPlot').querySelectorAll('[data-spectral-group]').forEach(node=>node.style.opacity='');$('#groupPcaPlot').querySelectorAll('circle[data-sample-index]').forEach(node=>node.setAttribute('r','4'));const panel=$('#groupSelectionDetails');if(panel)panel.innerHTML='<h4>Selected samples and metadata</h4><p>Filter cleared. All groups and samples are shown.</p>';return;}const button=event.target.closest('[data-toggle-group]');if(!button)return;const group=Number(button.dataset.toggleGroup);$('#groupLegend').querySelectorAll('[data-toggle-group]').forEach(item=>item.setAttribute('aria-pressed',String(Number(item.dataset.toggleGroup)===group)));$('#groupPcaPlot').querySelectorAll('[data-spectral-group]').forEach(node=>node.style.opacity=Number(node.dataset.spectralGroup)===group?'':'0.08');const ids=a.sampleIds.filter((_,i)=>a.sampleLabels[i]===a.classes[group]);showGroupMetadata(r,a,ids,`Group: ${a.classes[group]} (${ids.length} samples)`);});}
    const pcaHost=$('#groupPcaPlot');if(pcaHost&&!pcaHost.dataset.selectionReady){pcaHost.dataset.selectionReady='true';pcaHost.addEventListener('click',event=>{const point=event.target.closest('circle[data-sample-index]');if(!point)return;const i=Number(point.dataset.sampleIndex);pcaHost.querySelectorAll('circle[data-sample-index]').forEach(node=>node.setAttribute('r',node===point?'7':'4'));showGroupMetadata(r,a,[a.sampleIds[i]],`Sample: ${a.sampleIds[i]} · ${a.classes[a.classes.indexOf(a.sampleLabels[i])]}`);});}
    const loadingRows=(a.loadings||[]).map((loading,index)=>({band:r.xCols[index],pc1:loading[0]||0,pc2:loading[1]||0,magnitude:Math.hypot(loading[0]||0,loading[1]||0)})).sort((left,right)=>right.magnitude-left.magnitude);
    $('#pcaLoadingTable').innerHTML='<table class="group-stats-table"><thead><tr><th>Band</th><th>PC1 loading</th><th>PC2 loading</th><th>Combined magnitude</th></tr></thead><tbody>'+loadingRows.map(row=>'<tr><th>'+esc(row.band)+'</th><td>'+fmt(row.pc1,4)+'</td><td>'+fmt(row.pc2,4)+'</td><td>'+fmt(row.magnitude,4)+'</td></tr>').join('')+'</tbody></table>';
    const accuracy=a.plsdaAccuracy==null?'PLS-DA cross-validation unavailable · at least two samples per group and six total are needed.':'PLS-DA sample-level '+a.plsdaFolds+'-fold cross-validated accuracy: <b>'+fmt(a.plsdaAccuracy*100,1)+'%</b> ('+Math.round(a.plsdaAccuracy*a.sampleCount)+'/'+a.sampleCount+' correct).';
    $('#plsdaSummary').innerHTML='<h4>Supervised group separation</h4><p>'+accuracy+'</p>'+(a.plsdaAccuracy==null?'':'<p>Confusion counts, rows = observed and columns = predicted:</p><div class="group-table-scroll"><table class="group-stats-table"><thead><tr><th>Observed / predicted</th>'+a.classes.map(name=>'<th>'+esc(name)+'</th>').join('')+'</tr></thead><tbody>'+a.classes.map((name,i)=>'<tr><th>'+esc(name)+'</th>'+a.confusion[i].map(value=>'<td>'+value+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>');
    const ranked=a.bandIndexes.map((index,i)=>({index:index,f:a.bandF[i]}));$('#bandAnova').innerHTML='<h4>Between-group spectral differences</h4><p>Highest one-way ANOVA F scores by band</p><div class="group-table-scroll"><table class="group-stats-table"><thead><tr><th>Band</th><th>'+esc(axisUnitLabel(r.xAxis.unit))+'</th><th>F score</th></tr></thead><tbody>'+ranked.map(item=>'<tr><th>'+esc(r.xCols[item.index])+'</th><td>'+fmtCompact(r.xAxis.values[item.index])+'</td><td>'+fmt(item.f,2)+'</td></tr>').join('')+'</tbody></table></div>';
  }
  function niceTicks(min,max,count=5){const span=max-min||1,rough=span/Math.max(1,count-1),power=10**Math.floor(Math.log10(rough)),scaled=rough/power,step=(scaled<1.5?1:scaled<3.5?2:scaled<7.5?5:10)*power,start=Math.ceil(min/step)*step,ticks=[];for(let t=start;t<=max+step*1e-8&&ticks.length<20;t+=step)ticks.push(t);return ticks.length?ticks:[min,max];}

  function axisUnitLabel(unit){return unit==='nm'?'nm':unit==='um'?'µm':unit==='cm1'?'cm⁻¹':'band';}
  // Collapse adjacent high-VIP wavelengths into shaded spectral intervals.
  function vipBandIntervals(r,responseIndex,xMap,plotTop,plotBottom){
    const scores=r.vipEnabled?r.vipScores?.[responseIndex]?.slice(0,r.xCols.length):null;if(!scores)return '';
    const sorted=r.xAxis.values.map((value,index)=>({value,index,score:scores[index]})).sort((a,b)=>a.value-b.value),intervals=[];let cursor=0;
    while(cursor<sorted.length){if(!(sorted[cursor].score>=1)){cursor++;continue;}const start=cursor;while(cursor+1<sorted.length&&sorted[cursor+1].score>=1)cursor++;const end=cursor,low=start===0?sorted[start].value-(sorted[start+1]?.value-sorted[start].value||1)/2:(sorted[start-1].value+sorted[start].value)/2,high=end===sorted.length-1?sorted[end].value+(sorted[end].value-sorted[end-1]?.value||1)/2:(sorted[end].value+sorted[end+1].value)/2;intervals.push({low,high,count:end-start+1});cursor++;}
    return intervals.map(interval=>`<rect x="${xMap(interval.low)}" y="${plotTop}" width="${Math.max(1,xMap(interval.high)-xMap(interval.low))}" height="${plotBottom-plotTop}" fill="#c47b50" fill-opacity=".13"><title>VIP ≥ 1 · ${fmtCompact(interval.low)}–${fmtCompact(interval.high)} · ${interval.count} bands</title></rect>`).join('');
  }
  function drawSpectrum(r,responseIndex=0){
    const {w,h}=plotDimensions('#spectrumPlot',720,300),p={l:78,r:22,t:18,b:58},axisFont=Math.max(8,Math.min(10,w/72)),waves=r.xAxis.values,source=r.Xraw||r.X,means=waves.map((_,j)=>source.reduce((sum,row)=>sum+row[j],0)/source.length),sd=waves.map((_,j)=>Math.sqrt(source.reduce((sum,row)=>sum+(row[j]-means[j])**2,0)/Math.max(1,source.length-1))),xmin=Math.min(...waves),xmax=Math.max(...waves);let ymin=Math.min(...means.map((v,i)=>v-sd[i])),ymax=Math.max(...means.map((v,i)=>v+sd[i]));const yr=ymax-ymin||1,padY=yr*.08;ymin-=padY;ymax+=padY;const x=v=>p.l+(v-xmin)/(xmax-xmin||1)*(w-p.l-p.r),y=v=>h-p.b-(v-ymin)/(ymax-ymin)*(h-p.t-p.b),xticks=niceTicks(xmin,xmax,Math.max(3,Math.min(7,Math.floor(w/90)))),yticks=niceTicks(ymin,ymax,5);const order=waves.map((v,i)=>i).sort((a,b)=>waves[a]-waves[b]);let line=order.map(i=>`${x(waves[i])},${y(means[i])}`).join(' '),upper=order.map(i=>`${x(waves[i])},${y(means[i]+sd[i])}`).join(' '),lower=order.slice().reverse().map(i=>`${x(waves[i])},${y(means[i]-sd[i])}`).join(' ');let axes=`<line x1="${p.l}" y1="${h-p.b}" x2="${w-p.r}" y2="${h-p.b}" stroke="#68786e"/><line x1="${p.l}" y1="${p.t}" x2="${p.l}" y2="${h-p.b}" stroke="#68786e"/>`;
    yticks.forEach(v=>{axes+=`<line x1="${p.l}" y1="${y(v)}" x2="${w-p.r}" y2="${y(v)}" stroke="#e5eae4"/><text x="${p.l-7}" y="${y(v)+axisFont*.4}" text-anchor="end" font-size="${axisFont}" fill="#718075">${fmtCompact(v)}</text>`;});
    xticks.forEach(v=>{axes+=`<line x1="${x(v)}" y1="${h-p.b}" x2="${x(v)}" y2="${h-p.b+4}" stroke="#68786e"/><text x="${x(v)}" y="${h-p.b+axisFont*1.7}" text-anchor="middle" font-size="${axisFont}" fill="#718075">${fmtCompact(v)}</text>`;});
    const signal=state.activeRunConfig?.signalMeasure||$('#signalMeasure').value,unit=state.activeRunConfig?(state.activeRunConfig.signalUnit||''):$('#signalUnit').value.trim(),signalLabel=`${signal} (${unit||'unit not specified'})`,vipScores=r.vipEnabled?r.vipScores?.[responseIndex]?.slice(0,r.xCols.length):null,vipIntervals='';if($('#spectrumHeading'))$('#spectrumHeading').textContent=r.groupAnalysis?`Average ${signal.toLowerCase()} spectra by ${r.groupAnalysis.column} group`:`Average ${signal.toLowerCase()} spectrum across samples`;
    const vipLegend=$('#spectrumVIPLegend');if(vipLegend){vipLegend.hidden=true;vipLegend.textContent='';}
    const hoverStep=Math.max(1,Math.ceil(waves.length/700)),hoverPoints=order.filter((_,k)=>k%hoverStep===0||k===order.length-1).map(i=>`<circle cx="${x(waves[i])}" cy="${y(means[i])}" r="5" fill="transparent" tabindex="0" aria-label="${fmtCompact(waves[i])} ${esc(axisUnitLabel(r.xAxis.unit))}: mean ${fmtCompact(means[i])}, SD ${fmtCompact(sd[i])}${vipScores?`, VIP ${fmt(vipScores[i],3)}`:''}"><title>${fmtCompact(waves[i])} ${esc(axisUnitLabel(r.xAxis.unit))} · mean ${fmtCompact(means[i])} · SD ${fmtCompact(sd[i])}${vipScores?` · VIP ${fmt(vipScores[i],3)}`:''}</title></circle>`).join('');
    $('#spectrumPlot').innerHTML=`<svg viewBox="0 0 ${w} ${h}" role="group" aria-label="Mean ${esc(signalLabel)} spectrum. Focus band points to hear exact mean, standard deviation, and VIP values."><polygon class="confidence-band" points="${upper} ${lower}" fill="#cedfcf" opacity=".68"/><g>${vipIntervals.replaceAll('<rect','<rect class="vip-band-mark"')}</g><g>${axes}</g><polyline points="${line}" fill="none" stroke="#356e4c" stroke-width="2.2" stroke-linejoin="round" stroke-linecap="round"/>${hoverPoints}<text x="${(p.l+w-p.r)/2}" y="${h-14}" text-anchor="middle" font-size="${Math.min(11,axisFont+1)}" fill="#58695c">${esc(r.xAxis.axisLabel)}</text><text transform="translate(14 ${(p.t+h-p.b)/2}) rotate(-90)" text-anchor="middle" font-size="${Math.min(11,axisFont+1)}" fill="#58695c">${esc(signalLabel)}</text></svg>`;
    $('#spectralRange').textContent=`${fmtCompact(xmin)}–${fmtCompact(xmax)} ${axisUnitLabel(r.xAxis.unit)}`;$('#domainTag').textContent=r.xAxis.domains.join(' · ');$('#domainTag').title=r.xAxis.axisLabel;
  }
  // Show non-spectral model effects in ranked lists while keeping wavelength lines spectral-only.
  function renderMetadataModelScores(targetId,labels,values,metricLabel){
    const target=$(`#${targetId}`);if(!target)return;
    if(!labels?.length){target.innerHTML='';return;}
    const items=labels.map((label,index)=>({label,value:values[index]})).sort((a,b)=>Math.abs(b.value)-Math.abs(a.value)),shown=items.slice(0,30);
    target.innerHTML=`<div class="metadata-score-heading">Additional predictor ${metricLabel}${items.length>30?` · top 30 of ${items.length}`:''}</div><div class="metadata-score-list">${shown.map(item=>`<div title="${esc(item.label)}"><span>${esc(item.label)}</span><b>${fmt(item.value,4)}</b></div>`).join('')}</div>`;
  }
  function drawLoadings(r){
    const {w,h}=plotDimensions('#loadingPlot',720,220),p={l:78,r:22,t:14,b:52},axisFont=Math.max(8,Math.min(10,w/72)),waves=r.xAxis.values,values=r.finalModel.loadings.slice(0,r.xCols.length),limit=Math.max(...values.map(Math.abs))||1,xmin=Math.min(...waves),xmax=Math.max(...waves),x=v=>p.l+(v-xmin)/(xmax-xmin||1)*(w-p.l-p.r),y=a=>p.t+(limit-a)/(2*limit)*(h-p.t-p.b),ticks=niceTicks(xmin,xmax,Math.max(3,Math.min(7,Math.floor(w/90)))),yticks=niceTicks(-limit,limit,5);const order=waves.map((v,i)=>i).sort((a,b)=>waves[a]-waves[b]);let d=order.map((i,k)=>`${k?'L':'M'}${x(waves[i])} ${y(values[i])}`).join(' '),html=`<svg viewBox="0 0 ${w} ${h}" role="img" aria-label="PLS component one dimensionless loadings by spectral wavelength"><line x1="${p.l}" y1="${p.t}" x2="${p.l}" y2="${h-p.b}" stroke="#68786e"/><line x1="${p.l}" y1="${h-p.b}" x2="${w-p.r}" y2="${h-p.b}" stroke="#68786e"/><line x1="${p.l}" y1="${y(0)}" x2="${w-p.r}" y2="${y(0)}" stroke="#bdc8bd" stroke-dasharray="4 3"/><path d="${d}" fill="none" stroke="#426f54" stroke-width="1.7"/>`;
    ticks.forEach(v=>html+=`<text x="${x(v)}" y="${h-p.b+16}" text-anchor="middle" font-size="${axisFont}" fill="#718075">${fmtCompact(v)}</text>`);yticks.forEach(v=>html+=`<line x1="${p.l}" y1="${y(v)}" x2="${w-p.r}" y2="${y(v)}" stroke="#e8ece6"/><text x="${p.l-8}" y="${y(v)+3}" text-anchor="end" font-size="${axisFont}" fill="#718075">${fmtCompact(v)}</text>`);html+=`<text x="${(p.l+w-p.r)/2}" y="${h-12}" text-anchor="middle" font-size="${Math.min(10,axisFont+1)}" fill="#58695c">${esc(r.xAxis.axisLabel)}</text><text transform="translate(14 ${(p.t+h-p.b)/2}) rotate(-90)" text-anchor="middle" font-size="${Math.min(10,axisFont+1)}" fill="#58695c">PLS loading (unitless)</text></svg>`;$('#loadingPlot').innerHTML=html;
    renderMetadataModelScores('metadataLoadingTable',r.metadataLabels,r.finalModel.loadings.slice(r.xCols.length),'component 1 loadings (unitless)');
  }
  function drawVIP(r,j){
    const allValues=r.vipScores?.[j];if(!allValues)return;
    const spectralValues=allValues.slice(0,r.xCols.length),ranked=spectralValues.map((score,index)=>({score,index,band:r.xCols[index],axis:r.xAxis.values[index]})).sort((a,b)=>b.score-a.score),important=spectralValues.filter(score=>score>=1).length,top=ranked.slice(0,12);
    $('#vipPlot').innerHTML=`<div class="vip-summary-head"><strong>${important} of ${spectralValues.length} spectral bands have VIP ≥ 1</strong><span>Response: ${esc(r.yCols[j])}</span></div><div class="vip-band-list">${top.map(item=>`<div class="vip-band-item" title="${esc(item.band)} · ${fmt(item.score,3)}"><span>${esc(item.band)}</span><small>${fmtCompact(item.axis)} ${esc(axisUnitLabel(r.xAxis.unit))}</small><b>${fmt(item.score,3)}</b></div>`).join('')}</div><p class="vip-summary-foot">Top 12 bands ranked by Wold VIP. The mean spectrum highlights contiguous bands at VIP ≥ 1; this threshold is a descriptive heuristic.</p>`;
    renderMetadataModelScores('metadataVIPTable',r.metadataLabels,allValues.slice(r.xCols.length),'VIP scores (unitless)');
  }
  // Rebuild SVG viewBoxes, margins, and tick counts when the physical plot boxes change size.
  let plotResizeFrame=0;
  function redrawSizedPlots(){const r=state.result;if(!r||$('#results').hidden)return;drawLoadings(r);renderTrait(r,Number($('#traitSelect').value)||0);renderGroupAnalysis(r);}
  function initPlotResizeObserver(){
    const hosts=['#spectrumPlot','#scatterPlot','#loadingPlot','#groupSpectrumPlot','#groupPcaPlot'].map(selector=>$(selector)).filter(Boolean);
    const schedule=()=>{cancelAnimationFrame(plotResizeFrame);plotResizeFrame=requestAnimationFrame(redrawSizedPlots);};
    if('ResizeObserver' in window){const observer=new ResizeObserver(schedule);hosts.forEach(host=>observer.observe(host));state.plotResizeObserver=observer;}
    else window.addEventListener('resize',schedule,{passive:true});
  }
  // Render the paper-inspired spectral-band by response Pearson correlation matrix.
  function drawCorrelationMatrix(r){
    const matrix=r.correlationMatrix;if(!matrix)return;const positiveOnly=$('#correlationFilter')?.value==='positive';
    if(matrix.omitted){$('#correlationHeatmap').innerHTML=`<p class="correlation-limit">This matrix contains ${Number(matrix.cells).toLocaleString()} band–response cells, above the browser display limit of ${Number(matrix.maximum_cells).toLocaleString()}. Deselect response variables to make the matrix smaller.</p>`;$('#correlationN').textContent=`${r.joined} complete matched samples · Pearson r and p values are unitless`;return;}
    const groups=[['UV',100,400],['Visible',400,700],['NIR',700,1400],['SWIR',1400,3000],['Mid-IR',3000,8000],['Long-wave IR',8000,15000],['Far-IR',15000,Infinity]];
    let bands=r.xCols.map((label,index)=>{const value=r.xAxis.values[index],nm=r.xAxis.unit==='nm'?value:r.xAxis.unit==='um'?value*1000:r.xAxis.unit==='cm1'?1e7/value:null;const group=nm==null?'Band order':(groups.find(([,low,high])=>nm>=low&&nm<high)?.[0]||'Other spectral range');return {label,index,nm,group};});
    if(r.xAxis.unit!=='index'&&r.xAxis.unit!=='auto')bands.sort((a,b)=>(a.nm??a.index)-(b.nm??b.index));
    if(positiveOnly){bands=bands.filter(band=>matrix.r[band.index].some(value=>value!=null&&value>0));if(!bands.length){$('#correlationHeatmap').innerHTML='<p class="correlation-limit">No positive correlations were found for the selected responses.</p>';$('#correlationN').textContent=`${matrix.n} complete matched samples`;$('#correlationFilterNote').textContent='Positive-only view: no bands had r > 0.';return;}}
    const colCount=r.yCols.length;let html=`<div class="correlation-table-scroll" tabindex="0" role="region" aria-label="Correlation matrix; scroll horizontally and vertically to explore the table"><table class="correlation-matrix" aria-label="Pearson correlation between spectral bands and selected responses"><thead><tr><th class="correlation-corner" scope="col">${esc(r.xAxis.axisLabel)}</th>${r.yCols.map(name=>`<th scope="col"><span>${esc(name)}${r.responseUnits?.[name]?` (${esc(r.responseUnits[name])})`:''}</span></th>`).join('')}</tr></thead><tbody>`;let previousGroup='';
    bands.forEach(band=>{if(band.group!==previousGroup){html+=`<tr class="correlation-domain"><th colspan="${colCount+1}" scope="colgroup">${esc(band.group)}</th></tr>`;previousGroup=band.group;}html+=`<tr><th class="correlation-band" scope="row" title="${esc(band.label)}">${esc(band.label)}</th>`;r.yCols.forEach((_,column)=>{const value=matrix.r[band.index][column],pValue=matrix.p[band.index][column];if(value==null||pValue==null){html+='<td class="correlation-unavailable" aria-label="Correlation unavailable"><span aria-hidden="true"></span></td>';return;}if(positiveOnly&&value<=0){html+='<td class="correlation-filtered" aria-label="Hidden by positive-only filter"></td>';return;}const significant=pValue<.05,strong=pValue<.001,sign=value>=0?'positive':'negative',classes=`correlation-value${significant?` is-significant is-${sign}`:''}${strong?' is-strong':''}`,details=`r = ${fmt(value,3)} · p = ${pValue<.001?'< 0.001':fmt(pValue,3)} · n = ${matrix.n}`;html+=`<td class="${classes}" title="${esc(band.label)} × ${esc(r.yCols[column])}: ${details}">${strong?`<strong>${fmt(value,1)}</strong>`:fmt(value,1)}</td>`;});html+='</tr>';});
    html+='</tbody></table></div>';$('#correlationHeatmap').innerHTML=html;$('#correlationN').textContent=`${matrix.n} complete matched samples · Pearson r and p values are unitless`;$('#correlationFilterNote').textContent=positiveOnly?'Positive-only view hides r ≤ 0 cells and bands with no positive response correlation.':'All calculated correlations are shown.';
  }
  // Diverging matrix colors show standardized values relative to the observed response mean.
  function heatColor(z){const neutral=[249,247,240],negative=[219,158,157],positive=[121,163,204],t=Math.min(1,Math.abs(z)/2),target=z<0?negative:positive;return `rgb(${neutral.map((value,index)=>Math.round(value+(target[index]-value)*t)).join(',')})`;}
  // A compact, labeled sample-by-prediction matrix inspired by ecological correlation heatmaps.
  function drawPredictionHeatmap(r,j){
    const observed=r.Y.map(row=>row[j]),predicted=r.predictions.map(row=>row[j]),mean=observed.reduce((sum,value)=>sum+value,0)/observed.length,sd=Math.sqrt(observed.reduce((sum,value)=>sum+(value-mean)**2,0)/Math.max(1,observed.length-1))||1;
    const unit=r.responseUnits?.[r.yCols[j]]||'unit not specified';let html=`<div class="prediction-matrix-scroll" tabindex="0" role="region" aria-label="Observed and predicted heatmap; scroll vertically to explore samples"><table class="prediction-matrix" aria-label="Observed and nested held-out predicted ${esc(r.yCols[j])} by sample"><thead><tr><th scope="col">Sample ID</th><th scope="col">Observed (${esc(unit)})</th><th scope="col">Nested held-out predicted (${esc(unit)})</th></tr></thead><tbody>`;
    r.ids.forEach((id,index)=>{const obs=observed[index],pred=predicted[index],obsZ=(obs-mean)/sd,predZ=(pred-mean)/sd;html+=`<tr><th scope="row" title="${esc(id)}">${esc(id)}</th><td style="--cell-color:${heatColor(obsZ)}" title="${esc(id)} · observed ${fmt(obs,5)} · ${(obsZ>=0?'above':'below')} mean by ${fmt(Math.abs(obsZ),2)} SD">${fmt(obs,5)}</td><td style="--cell-color:${heatColor(predZ)}" title="${esc(id)} · nested held-out predicted ${fmt(pred,5)} · ${(predZ>=0?'above':'below')} observed mean by ${fmt(Math.abs(predZ),2)} SD">${fmt(pred,5)}</td></tr>`;});
    html+=`</tbody></table></div><div class="heatmap-legend"><span>Below mean</span><i></i><span>Above mean</span><small>${esc(r.yCols[j])} (${esc(unit)}) · standardized color scale</small></div>`;$('#predictionHeatmap').innerHTML=html;
  }
  $('#runRecordNav').addEventListener('click',event=>{if(!state.result||!state.manifest){event.preventDefault();return;}$('#reproducibility').scrollIntoView({behavior:'smooth',block:'center'});});
  $('#correlationFilter').addEventListener('change',()=>{if(state.result?.correlationEnabled)drawCorrelationMatrix(state.result);});$('#idColumn').addEventListener('change',()=>{updateIdOptions();updateStatus();});$('#groupAnalysisColumn').addEventListener('change',updateStatus);$('#axisUnits').addEventListener('change',()=>{updateIdOptions();updateStatus();});$('#groupColumn').addEventListener('change',()=>{updateIdOptions();updateStatus();});$('#transferMode').addEventListener('change',updateStatus);$('#transferStrata').addEventListener('change',updateStatus);$('#transferInnerGroup').addEventListener('change',updateStatus);$('#selectAllResponses').addEventListener('click',()=>{$('#responseColumns').querySelectorAll('input[type="checkbox"]').forEach(input=>input.checked=true);updateStatus();});$('#clearResponses').addEventListener('click',()=>{$('#responseColumns').querySelectorAll('input[type="checkbox"]').forEach(input=>input.checked=false);updateStatus();});$('#selectAllMetadata').addEventListener('click',()=>{$('#metadataColumns').querySelectorAll('input.metadata-check').forEach(input=>input.checked=true);updateStatus();});$('#clearMetadata').addEventListener('click',()=>{$('#metadataColumns').querySelectorAll('input.metadata-check').forEach(input=>input.checked=false);updateStatus();});
  function batchSlug(value){return String(value).replace(/\.[^.]+$/,'').toLowerCase().replace(/[^a-z0-9_-]+/g,'_').replace(/^_+|_+$/g,'').slice(0,64)||'dataset';}
  function renderBatchQueue(){
    const list=$('#batchQueueList');list.replaceChildren();
    if(!state.batchQueue.length){const empty=document.createElement('li');empty.className='batch-empty';empty.textContent='No pairs queued. Load X and Y, select responses, then add the pair here.';list.append(empty);}
    state.batchQueue.forEach((item,index)=>{const li=document.createElement('li'),name=document.createElement('span'),detail=document.createElement('small'),remove=document.createElement('button');name.textContent=`${String(index+1).padStart(2,'0')} · ${item.label}`;detail.textContent=`${item.status||'waiting'} · ${item.config.yCols.length} response(s) · ${item.config.xAxis.columns.length} bands`;remove.type='button';remove.className='quiet-btn';remove.textContent='Remove';remove.disabled=Boolean(state.batchProgress);remove.setAttribute('aria-label',`Remove ${item.label} from batch`);remove.addEventListener('click',()=>{if(state.batchProgress)return;state.batchQueue.splice(index,1);renderBatchQueue();});li.append(name,detail,remove);list.append(li);});
    $('#batchQueueCount').textContent=`${state.batchQueue.length} queued ${state.batchQueue.length===1?'pair':'pairs'}`;$('#runBatch').disabled=!state.batchQueue.length||Boolean(state.batchProgress);$('#clearBatchQueue').disabled=!state.batchQueue.length||Boolean(state.batchProgress);
  }
  $('#addBatchItem').addEventListener('click',()=>{try{const config=captureRunConfig(),files=config.files,sourceFiles=config.sourceFiles,label=`${files.spectra?.name||'spectra'} + ${files.traits?.name||'responses'}`;if(!config.yCols.length)throw new Error('Group-only comparisons cannot be added to the PLSR batch queue.');if(!sourceFiles.spectra||!sourceFiles.traits)throw new Error('Reload the current pair from CSV files before adding it to a batch.');config.spectra=null;config.traits=null;state.batchQueue.push({label,config,sourceFiles,status:'waiting'});state.batchExports=[];$('#downloadBatch').disabled=true;$('#batchStatus').textContent=`Added ${label}. The files will be parsed when this run reaches the front of the queue.`;renderBatchQueue();}catch(error){$('#batchStatus').textContent=error.message;setNotice(error.message,'error');}});
  $('#clearBatchQueue').addEventListener('click',()=>{if(state.batchProgress)return;state.batchQueue=[];state.batchExports=[];$('#downloadBatch').disabled=true;$('#batchStatus').textContent='Queue cleared.';renderBatchQueue();});
  $('#downloadBatch').addEventListener('click',()=>{if(!state.batchExports.length)return;downloadBlob('spectrology_plsr_batch_outputs.zip',zipStored(state.batchExports));});
  $('#runBatch').addEventListener('click',async()=>{
    if(!state.batchQueue.length||state.batchProgress)return;
    const queue=state.batchQueue.slice(),total=queue.length,button=$('#runBatch'),panel=$('#analysisRunning'),single=$('#runModel');
    state.batchExports=[];state.result=null;state.manifest=null;state.activeRunConfig=null;hideResults();$('#customAnalysis').hidden=true;button.disabled=true;$('#addBatchItem').disabled=true;$('#clearBatchQueue').disabled=true;single.disabled=true;panel.hidden=false;$('#statusLabel').textContent='BATCH RUNNING';$('#analysisProgressBar').style.width='0%';
    let completed=0,failed=0,lastSuccess=null;
    for(let index=0;index<total;index++){
      const item=queue[index];state.batchProgress={index,total};item.status='loading files';state.result=null;state.manifest=null;state.activeRunConfig=item.config;
      $('#statusText').textContent=`Batch ${index+1} of ${total} · ${item.label}`;$('#analysisProgressText').textContent=`Batch ${index+1} of ${total} · reading paired CSV inputs…`;$('#analysisProgressBar').style.width=`${Math.round(index/total*100)}%`;renderBatchQueue();
      try{
        const parseSavedFile=async(file,kind)=>{const raw=await fileText(file,pct=>{$('#analysisProgressText').textContent=`Batch ${index+1} of ${total} · reading ${kind} · ${pct}%`;});return parseCSV(raw);};
        const [spectra,traits]=await Promise.all([parseSavedFile(item.sourceFiles.spectra,'spectral table'),parseSavedFile(item.sourceFiles.traits,'response table')]);
        item.config.spectra=spectra;item.config.traits=traits;state.spectra=spectra;state.traits=traits;state.files={...item.config.files};state.inputFiles={...item.sourceFiles};state.uploadState={...item.config.uploadState};state.activeRunConfig=item.config;item.status='running';renderBatchQueue();
        await runPythonAnalysis(item.config);item.status='complete';completed++;
        const prefix=`batch/${String(index+1).padStart(2,'0')}_${batchSlug(item.label)}/`;
        for(const output of outputFiles())state.batchExports.push({...output,name:prefix+output.name});
        lastSuccess={spectra:state.spectra,traits:state.traits,files:state.files,inputFiles:state.inputFiles,uploadState:state.uploadState,result:state.result,manifest:state.manifest,activeRunConfig:state.activeRunConfig};
      }catch(error){item.status=`failed · ${error.message}`;failed++;}
      item.config.spectra=null;item.config.traits=null;renderBatchQueue();
    }
    state.batchProgress=null;
    if(lastSuccess)Object.assign(state,lastSuccess);
    $('#analysisProgressBar').style.width='100%';$('#analysisProgressText').textContent=`Batch finished · ${completed} complete · ${failed} failed`;
    $('#batchStatus').textContent=`Finished ${total} queued pairs: ${completed} complete, ${failed} failed. Output names are grouped by input pair.`;$('#downloadBatch').disabled=!state.batchExports.length;
    panel.hidden=true;single.disabled=false;$('#addBatchItem').disabled=false;renderBatchQueue();$('#statusLabel').textContent=failed?'BATCH COMPLETE · CHECK FAILED RUNS':'BATCH COMPLETE';$('#statusText').textContent=`${completed} of ${total} sequential PLSR runs completed.`;updateStatus();
  });
  $('#runModel').addEventListener('click',async()=>{const button=$('#runModel'),panel=$('#analysisRunning');if(button.disabled||button.classList.contains('is-running'))return;state.result=null;state.manifest=null;state.raster=null;state.mapResult=null;hideResults();$('#customAnalysis').hidden=true;button.classList.add('is-running');button.disabled=true;button.innerHTML='Running analysis…';panel.hidden=false;$('#statusText').textContent=selectedResponses($('#idColumn').value||autoSharedId(state.spectra,state.traits)).length?'Fitting the selected PLSR model and optional group comparison…':'Comparing spectra across the selected groups…';$('#statusLabel').textContent='RUNNING';$('#analysisProgressBar').style.width='3%';$('#analysisProgressText').textContent='Preparing selected samples…';await new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));try{await runPythonAnalysis();$('#analysisProgressText').textContent='Analysis complete';$('#analysisProgressBar').style.width='100%';}catch(e){console.error(e);setNotice(`Analysis stopped: ${e.message}`,'error');}finally{button.classList.remove('is-running');button.innerHTML='Run analysis <span>→</span>';panel.hidden=true;updateStatus();}});
  renderBatchQueue();
  // Reproducibility exports: stable downloads, a full run manifest, and a portable ZIP bundle.
  let pendingSavePicker=null;
  document.addEventListener('click',event=>{const control=event.target.closest('button[id^="download"]');if(!control||!window.showSaveFilePicker)return;if(['downloadBundle','downloadGroupAnalysis'].includes(control.id))return;const names={downloadAnalysisReport:'spectrology_analysis_report.html',downloadPredictions:'spectrology_nested_validation_predictions.csv',downloadManifest:'spectrology_run_manifest.json',downloadMappingModel:'spectrology_spatial_model.json',downloadMappingPackage:'spectrology_local_mapping_inputs.zip',downloadBatch:'spectrology_plsr_batch_outputs.zip'},name=names[control.id];if(!name)return;pendingSavePicker=window.showSaveFilePicker({suggestedName:name}).then(handle=>({handle}),error=>({error}));},true);
  async function promptSaveLocation(name,blob){
    let dialog=$('#saveOutputDialog');if(!dialog){dialog=document.createElement('dialog');dialog.id='saveOutputDialog';dialog.className='save-output-dialog';dialog.innerHTML='<form method="dialog"><h2>Save output</h2><p>Choose a filename, then select where to save it.</p><label>Filename<input id="saveOutputFilename" type="text" autocomplete="off"></label><div class="save-output-actions"><button type="button" class="outline-btn" data-save-cancel>Cancel</button><button type="button" class="primary-btn" data-save-confirm>Choose location and save</button></div></form>';document.body.append(dialog);}
    const input=$('#saveOutputFilename'),cancel=dialog.querySelector('[data-save-cancel]'),confirm=dialog.querySelector('[data-save-confirm]');input.value=name;
    return new Promise(resolve=>{let settled=false;const finish=value=>{if(settled)return;settled=true;dialog.close();resolve(value);};cancel.onclick=()=>{downloadStatus('Save cancelled.',false);finish(null);};confirm.onclick=async()=>{const chosen=input.value.trim()||name;if(window.showSaveFilePicker){try{const handle=await window.showSaveFilePicker({suggestedName:chosen}),writer=await handle.createWritable();await writer.write(blob);await writer.close();downloadStatus(`Saved ${handle.name}`,false);finish(handle.name);return;}catch(error){if(error?.name==='AbortError'){downloadStatus('Save cancelled.',false);finish(null);return;}if(!['NotAllowedError','SecurityError','TypeError'].includes(error?.name)){downloadStatus(`Save failed: ${error.message}`,false);finish(null);return;}}}triggerBrowserDownload(chosen,blob);downloadStatus(`Download started as ${chosen}. Your browser controls the download folder.`,false);finish(chosen);};dialog.oncancel=()=>{downloadStatus('Save cancelled.',false);finish(null);};dialog.showModal();input.focus();input.select();});
  }
  function triggerBrowserDownload(name,blob){const url=URL.createObjectURL(blob),a=document.createElement('a');a.href=url;a.download=name;a.style.display='none';document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1500);}
  async function downloadBlob(name,blob){
    if(pendingSavePicker){const result=await pendingSavePicker;pendingSavePicker=null;if(result.error){if(result.error.name==='AbortError'){downloadStatus('Save cancelled.',false);return null;}if(['NotAllowedError','SecurityError','TypeError'].includes(result.error.name))return promptSaveLocation(name,blob);throw result.error;}else{const writer=await result.handle.createWritable();await writer.write(blob);await writer.close();downloadStatus(`Saved ${result.handle.name}`,false);return result.handle.name;}}
    if(window.showSaveFilePicker){
      try{const handle=await window.showSaveFilePicker({suggestedName:name,types:[{description:'Spectrology output',accept:{[blob.type||'application/octet-stream']:[`.${name.split('.').pop()}`]}}]}),writer=await handle.createWritable();await writer.write(blob);await writer.close();downloadStatus(`Saved ${handle.name}`,false);return handle.name;}
      catch(error){if(error?.name==='AbortError'){downloadStatus('Save cancelled.',false);return null;}if(['NotAllowedError','SecurityError','TypeError'].includes(error?.name))return promptSaveLocation(name,blob);throw error;}
    }
    return promptSaveLocation(name,blob);
  }
  function download(name,text,type='text/plain'){downloadBlob(name,new Blob([text],{type}));}
  function downloadStatus(message,working=false){let status=$('#downloadStatus');if(!status){status=document.createElement('div');status.id='downloadStatus';status.className='download-status';status.setAttribute('role','status');status.setAttribute('aria-live','polite');const actions=$('.results-actions');actions?.append(status);}status.hidden=false;status.textContent=message;status.classList.toggle('is-working',working);}
  async function withDownloadStatus(label,task){downloadStatus(`${label}: preparing…`,true);try{const result=await task();downloadStatus(`${label}: download started.`,false);return result;}catch(error){downloadStatus(`${label}: failed — ${error.message}`,false);throw error;}}
  function csvText(rows){return rows.map(row=>row.map(value=>`"${String(value??'').replaceAll('"','""')}"`).join(',')).join('\r\n');}
  function runSummaryText(manifest=state.manifest){
    if(!manifest)return '';
    const settings=manifest.settings||{},alignment=manifest.alignment||{},dimensions=manifest.dimensions||{},validation=manifest.validation_design||{},group=manifest.grouped_spectral_comparison,lines=[
      'SPECTROLOGY · ANALYSIS RUN SUMMARY',
      `Created: ${manifest.created_at||'not recorded'}`,
      `Analysis: ${settings.method||manifest.software?.analysis||'not recorded'}`,
      `Inputs: ${Object.values(manifest.input_files||{}).filter(Boolean).map(file=>typeof file==='string'?file:(file.name||file.filename||'unnamed input')).join(' + ')||'not recorded'}`,
      `Matched samples: ${alignment.matched_samples??dimensions.samples??'not recorded'}`,
      `Spectral bands: ${dimensions.spectral_bands??'not recorded'}`
    ];
    if(settings.selected_responses?.length)lines.push(`Responses: ${settings.selected_responses.join(', ')}`);
    if(settings.group_column)lines.push(`Comparison group: ${settings.group_column}`);
    if(alignment.unmatched_spectra!=null||alignment.unmatched_responses!=null)lines.push(`Alignment: ${alignment.id_column||'sample ID'} · unmatched spectra ${alignment.unmatched_spectra??0} · unmatched responses ${alignment.unmatched_responses??0} · removed for missing selected data ${alignment.missing_value_samples_removed??0}`);
    if(dimensions.responses!=null)lines.push(`Response count: ${dimensions.responses}`);
    if(dimensions.predictors!=null)lines.push(`Model predictor count: ${dimensions.predictors}`);
    if(settings.signal_measure)lines.push(`Signal: ${settings.signal_measure}${settings.signal_unit?` (${settings.signal_unit})`:''}`);
    if(settings.preprocessing)lines.push(`Preprocessing: ${settings.preprocessing}`);
    if(settings.selected_components!=null)lines.push(`Selected PLS components: ${settings.selected_components}`);
    if(settings.additional_predictors?.length)lines.push(`Additional predictors: ${settings.additional_predictors.map(item=>item.column).join(', ')}`);
    const transfer=settings.experimental_setup||{};
    lines.push(`Ecological group-transfer assessment: ${transfer.pairwise_group_transfer?'run':'not run'}`);
    if(transfer.pairwise_group_transfer){
      lines.push(`Transfer unit: ${transfer.transfer_group_column||settings.group_column||'not recorded'}`);
      lines.push(`Target breakdown: ${transfer.breakdown_column||'all target samples'}`);
      lines.push(`Within-source component selection grouped by: ${transfer.within_source_component_group_column||'samples'}`);
      lines.push('Transfer results are directional; see pairwise_group_transfer.csv for source → target metrics.');
    }
    if(settings.method?.includes('PLSR')){
      lines.push(`Validation: ${settings.performance_validation||settings.validation||'not recorded'}; split by ${validation.grouping_column||'matched samples'}`);
      if(settings.folds)lines.push(`CV folds / repeats: ${settings.folds} / ${settings.repeats||1}; seed: ${settings.seed??'not recorded'}`);
      if(settings.maximum_components!=null)lines.push(`Maximum component candidates: ${settings.maximum_components}`);
      if(settings.response_scaling)lines.push(`Response scaling: ${settings.response_scaling}`);
      lines.push(`Follow-on analyses run: ${Object.entries(settings.follow_on_analyses||{}).filter(([key,value])=>key!=='correlation_test'&&value===true).map(([key])=>key.replaceAll('_',' ')).join(', ')||'none'}`);
      for(const [name,metric] of Object.entries(manifest.metrics||{}))lines.push(`Metric · ${name}: predictive R² ${metric.r2??'—'}; Pearson r ${metric.correlation??'—'}; RMSE ${metric.rmse??'—'}${metric.unit?` ${metric.unit}`:''}; bias ${metric.bias??'—'}`);
    }
    if(group?.enabled){
      lines.push(`Group comparison: ${group.group_column||settings.group_column||'not recorded'}`);
      lines.push(`Groups: ${Object.entries(group.groups||{}).map(([name,count])=>`${name} (n=${count})`).join('; ')||'not recorded'}`);
      lines.push(`PCA: ${group.pca_method||'not recorded'}`);
      if(group.pls_da)lines.push(`PLS-DA: ${group.pls_da.folds||'—'} folds; accuracy ${group.pls_da.accuracy??'—'}; ${group.pls_da.split||'split not recorded'}`);
      lines.push(`Band test: ${group.band_test||'not recorded'}`);
    }
    if(manifest.applicability_domain)lines.push(`Applicability diagnostics: calibration novelty scores ${manifest.applicability_domain.samples??'available'}; see calibration_spectral_applicability.csv when included.`);
    if(manifest.spatial_mapping?.enabled)lines.push(`Spatial mapping: ${manifest.spatial_mapping.response||'run'} · ${manifest.spatial_mapping.valid_pixels??'—'} valid pixels · ${manifest.spatial_mapping.crs||'CRS not identified'}`);
    if(validation.interpretation)lines.push(`Validation interpretation: ${validation.interpretation}`);
    lines.push('', 'Caveats:');
    (manifest.notes||[]).forEach(note=>lines.push(`- ${note}`));
    lines.push('', 'See run_manifest.json for the complete machine-readable settings, alignment details, software context, and results.');
    return lines.join('\n');
  }
  /** Export the selected full-data PLSR fit in a portable format for the local Rasterio mapper. */
  function spatialModelObject(r=state.result){
    if(!r)throw new Error('Run a PLSR model before exporting a mapping model.');
    if(r.metadataPredictors?.length)throw new Error('Raster mapping requires a spectral-only model; this fit includes additional predictors.');
    const a=r.applicability;
    const applicability=a?Object.fromEntries(['score_projection','x_loadings','score_mean','score_scale','t2_limit','q_residual_limit','reference_percentile','reference_samples','method'].map(key=>[key,a[key]])):null;
    return {format:'canopy-spatial-model',version:2,model_name:'Spectrology PLSR mapping model',created_at:new Date().toISOString(),response_names:r.yCols,selected_components:r.bestComp,spectral:{columns:r.xCols,axis_values:r.xAxis.values,axis_unit:r.xAxis.unit,axis_label:r.xAxis.axisLabel},preprocessing:r.preprocess,spectral_center:r.finalModel.spectralCenter,x_mean:r.finalModel.xMean,coefficients:r.finalModel.coefficients,y_mean:r.finalModel.yMean,response_units:r.responseUnits||{},additional_predictors:[],applicability,input_signal:{measure:state.activeRunConfig?.signalMeasure||$('#signalMeasure').value,unit:state.activeRunConfig?.signalUnit??($('#signalUnit').value||null)},training:{samples:r.joined,source_manifest_created_at:state.manifest?.created_at,validation:r.validation,group_column:r.groupCol||null,cv_metrics:Object.fromEntries(r.yCols.map((name,index)=>[name,{...r.metrics[index],unit:r.responseUnits?.[name]||null}]))},method:'PLSR NIPALS; final calibration fit to complete matched samples using the selected component count'};
  }
  function predictionRows(r){const rows=[['sample_id',...r.yCols.flatMap(name=>{const label=r.responseUnits?.[name]?`${name} (${r.responseUnits[name]})`:name;return [`${label}_observed`,`${label}_nested_held_out_predicted`];})]];r.ids.forEach((id,i)=>rows.push([id,...r.yCols.flatMap((_,j)=>[r.Y[i][j],r.predictions[i][j]])]));return rows;}
  function groupReportSection(r){
    if(!r.groupAnalysis)return '';
    const a=r.groupAnalysis,svg=selector=>$(selector)?.querySelector('svg')?.outerHTML.replace('<svg ','<svg xmlns="http://www.w3.org/2000/svg" ')||'',spectrum=titledSvg(svg('#groupSpectrumPlot'),`Average spectra by ${a.column} group`),pca=titledSvg(svg('#groupPcaPlot'),`PCA scores and spectral loadings colored by ${a.column}`);
    return `<section><h2>Spectral comparison by ${esc(a.column)}</h2><p>${esc($('#groupAnalysisSummary')?.textContent||`${a.sampleCount} matched samples across ${a.classes.length} groups.`)}</p><figure><figcaption><b>Mean spectra by group</b><span>Lines show group means; shaded regions show ±1 SD. Colors are from a color-vision-friendly palette.</span></figcaption>${spectrum||'<p>Mean spectra plot is unavailable.</p>'}</figure><div class="two-col"><div><figure><figcaption><b>PCA biplot</b><span>Points are samples; arrows show the strongest wavelength loadings on PC1 and PC2.</span></figcaption>${pca||'<p>PCA biplot is unavailable.</p>'}</figure><h3>PCA wavelength loadings</h3>${$('#pcaLoadingTable')?.innerHTML||''}</div><div>${$('#plsdaSummary')?.innerHTML||''}${$('#bandAnova')?.innerHTML||''}</div></div><p class="caveat">PCA is unsupervised. PLS-DA accuracy uses sample-level cross-validation and is exploratory; related replicates can make it optimistic. Per-band ANOVA scores are descriptive and are not corrected for multiple comparisons.</p></section>`;
  }
  function groupOnlyReportHtml(r,manifest){
    const a=r.groupAnalysis,groupSection=groupReportSection(r),dark=false,colors={bg:'#fff',panel:'#fff',ink:'#25332c',muted:'#637166',line:'#dce4db',head:'#f1f5ef',note:'#f7f1e9'},styles=`<style>:root{color-scheme:light}body{font:15px/1.6 system-ui,sans-serif;max-width:1180px;margin:2rem auto;padding:0 1.25rem;color:${colors.ink};background:${colors.bg}}h1,h2,h3{line-height:1.25}h1{font-size:2rem}h2{margin-top:2.5rem;border-bottom:1px solid ${colors.line};padding-bottom:.4rem}h3{font-size:1.05rem;margin-top:1.4rem}figure{margin:1rem 0;border:1px solid ${colors.line};border-radius:8px;padding:.9rem;overflow:auto;background:${colors.panel}}figure svg{min-width:640px;width:100%;height:auto}figcaption{display:grid;gap:.2rem;color:${colors.muted};font-size:.9rem;margin-bottom:.6rem}figcaption b{color:${colors.ink}}.two-col{display:grid;grid-template-columns:1fr 1fr;gap:1rem}.group-stats-table{border-collapse:collapse;width:100%;font-size:.9rem}.group-stats-table th,.group-stats-table td{border:1px solid ${colors.line};padding:.45rem .6rem;text-align:left}.group-stats-table th{background:${colors.head}}.group-table-scroll{max-width:100%;max-height:320px;overflow:auto;overscroll-behavior:contain}.trait-report-section{margin:20px 0;padding:17px;border:1px solid ${colors.line};border-radius:8px;background:${colors.panel}}.trait-report-section h3{margin:0 0 6px;font-size:18px}.trait-report-section h3 small{color:${colors.muted};font-size:13px}.trait-report-section h4{margin:16px 0 6px;color:${colors.ink}}.trait-table-scroll{max-height:420px}.caveat{padding:1rem;background:${colors.note};border-left:3px solid #bd855a}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:${colors.panel};padding:1rem;border:1px solid ${colors.line};border-radius:6px}.report-print{position:fixed;right:1rem;top:1rem;padding:.7rem 1rem;border:1px solid ${colors.line};border-radius:6px;background:${colors.panel};color:${colors.ink};font:inherit;cursor:pointer}@media(max-width:760px){.two-col{grid-template-columns:1fr}}@media print{body{max-width:none;margin:.5in}.report-print{display:none}figure{break-inside:avoid}}</style>`;
    return `<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Spectrology · ${a?'group comparison':'analysis'} report</title>${styles}<body><button class="report-print" onclick="window.print()">Print / Save PDF</button><header><p>SPECTROLOGY · SPECTRAL ECOLOGY WORKBENCH</p><h1>Grouped spectral comparison report</h1><p>Generated ${esc(state.manifest?.created_at||new Date().toISOString())}</p></header><p>${a?.sampleCount||r.ids.length} matched samples · ${r.xCols.length} spectral bands · ${esc(r.xAxis.axisLabel||'spectral axis')}</p>${groupSection}<h2>Run summary</h2><pre>${esc(runSummaryText())}</pre><h2>Reproducibility record</h2><pre>${esc(manifest)}</pre></body></html>`;
  }
  function svgMarkupForExport(selector){
    const source=$(selector)?.querySelector('svg');if(!source)return '';
    const clone=source.cloneNode(true);
    clone.setAttribute('xmlns','http://www.w3.org/2000/svg');if(!clone.getAttribute('width'))clone.setAttribute('width',clone.viewBox.baseVal.width);if(!clone.getAttribute('height'))clone.setAttribute('height',clone.viewBox.baseVal.height);return new XMLSerializer().serializeToString(clone);
  }
  function titledSvg(markup,title){if(!markup)return '';const match=markup.match(/viewBox=["']0 0 ([\d.]+) ([\d.]+)["']/);if(!match)return markup;const width=Number(match[1]),height=Number(match[2]);return markup.replace(match[0],`viewBox="0 -30 ${width} ${height+30}"`).replace(/<svg\b([^>]*)>/,`<svg$1><text x="${width/2}" y="-9" text-anchor="middle" font-family="Arial,sans-serif" font-size="16" font-weight="600" fill="#2d3931">${esc(title)}</text>`);}
  async function svgPngBytes(markup,scale=3){
    const parsed=new DOMParser().parseFromString(markup,'image/svg+xml'),root=parsed.documentElement;if(root.localName!=='svg'||parsed.querySelector('parsererror'))throw new Error('The exported SVG markup is invalid.');
    const viewBox=(root.getAttribute('viewBox')||'').trim().split(/[ ,]+/).map(Number),width=Number(root.getAttribute('width'))||viewBox[2],height=Number(root.getAttribute('height'))||viewBox[3];
    if(!Number.isFinite(width)||!Number.isFinite(height)||width<=0||height<=0)throw new Error('The SVG has no usable dimensions.');
    root.setAttribute('xmlns','http://www.w3.org/2000/svg');root.setAttribute('width',String(width));root.setAttribute('height',String(height));root.setAttribute('viewBox',viewBox.length===4&&viewBox.every(Number.isFinite)?viewBox.join(' '):`0 0 ${width} ${height}`);
    const normalized=new XMLSerializer().serializeToString(root),blob=new Blob([normalized],{type:'image/svg+xml;charset=utf-8'}),url=URL.createObjectURL(blob);
    try{const image=new Image();image.src=url;await new Promise((resolve,reject)=>{image.onload=resolve;image.onerror=()=>reject(new Error('Browser could not decode the SVG image.'));});const canvas=document.createElement('canvas');canvas.width=Math.max(1,Math.round(width*scale));canvas.height=Math.max(1,Math.round(height*scale));const context=canvas.getContext('2d');context.fillStyle=getComputedStyle(document.body).backgroundColor||'#ffffff';context.fillRect(0,0,canvas.width,canvas.height);context.scale(scale,scale);context.drawImage(image,0,0,width,height);const png=await new Promise((resolve,reject)=>canvas.toBlob(result=>result?resolve(result):reject(new Error('PNG export failed.')),'image/png'));return new Uint8Array(await png.arrayBuffer());}finally{URL.revokeObjectURL(url);}
  }
  async function addPngFigures(files){
    const figures=files.filter(file=>file.name.endsWith('.svg'));
    for(const file of figures){const markup=typeof file.content==='string'?file.content:new TextDecoder().decode(file.content),relative=file.name.replace(/^figures\//,'').replace(/\.svg$/i,'');file.name=`figures/svg/${relative}.svg`;try{files.push({name:`figures/png/${relative}.png`,content:await svgPngBytes(markup)});}catch(error){throw new Error(`Could not convert ${file.name} to PNG: ${error.message}`);}}
    return files;
  }
  function organizeOutputFiles(files){
    const seen=new Set();
    for(const file of files){let name=file.name.replaceAll('\\','/');if(name.startsWith('figures/svg/')||name.startsWith('figures/png/')){file.name=name;continue;}if(name.startsWith('figures/')){file.name=name.endsWith('.svg')?name.replace(/^figures\//,'figures/svg/'):name;continue;}
      if(/^(spatial|local_mapping|data|reports|metadata|scripts|tables)\//.test(name)){file.name=name;continue;}
      if(name==='analysis_report.html'||name==='RUN_SUMMARY.txt'||name==='README.txt')name=`reports/${name}`;
      else if(name==='analysis_engine.py')name=`scripts/${name}`;
      else if(name==='run_manifest.json'||name.endsWith('.json'))name=`metadata/${name}`;
      else if(name.endsWith('.html'))name=`tables/${name}`;
      else if(/\.csv$/i.test(name))name=`data/${name}`;
      file.name=name;
    }
    for(const file of files){if(seen.has(file.name))throw new Error(`Duplicate output path: ${file.name}`);seen.add(file.name);}
    return files;
  }
  function outputFiles(){
    const r=state.result;if(!r)return [];
    const files=[],add=(name,content)=>files.push({name,content});
    const manifest=JSON.stringify(state.manifest,null,2);
    if(r.groupOnly){
      const a=r.groupAnalysis,ids=r.ids,groupKey=r.groupAnalysisColumnKey||state.activeRunConfig?.groupAnalysisColumn||'',groupSource=groupKey.startsWith('x::')?'spectra':'traits',groupField=groupKey.startsWith('x::')?groupKey.slice(3):groupKey,groupTable=state[groupSource],groupMap=new Map((groupTable?.data||[]).map(row=>[String(row[r.id]??'').trim(),row]));
      const spectrumMap=new Map((state.spectra?.data||[]).map(row=>[String(row[r.id]??'').trim(),row]));
      add('run_manifest.json',manifest);add('RUN_SUMMARY.txt',runSummaryText());add('analysis_engine.py',CANOPY_PYTHON_ANALYSIS);
      add('matched_raw_spectra.csv',csvText([[r.id,...r.xCols],...ids.map(id=>{const row=spectrumMap.get(String(id));return [id,...r.xCols.map(column=>row?.[column]??'')];})]));
      add('matched_group_labels.csv',csvText([[r.id,groupLabel],...ids.map(id=>[id,groupMap.get(String(id))?.[groupField]??''])]));
      add('grouped_spectral_comparison.json',JSON.stringify(a,null,2));
      add('group_spectra_means_sd.csv',csvText([['band','axis_value','axis_unit',...a.classes.flatMap(name=>[name+'_mean',name+'_sd'])],...r.xCols.map((band,index)=>[band,r.xAxis.values[index],r.xAxis.unit,...a.classes.flatMap((_,group)=>[a.means[group][index],a.standardDeviations[group][index]])])]));
      add('group_spectral_band_anova.csv',csvText([['band','axis_value','axis_unit','one_way_anova_f_score'],...a.bandIndexes.map((index,i)=>[r.xCols[index],r.xAxis.values[index],r.xAxis.unit,a.bandF[i]])]));
      const groupSpectrumSvg=svgMarkupForExport('#groupSpectrumPlot'),groupPcaSvg=svgMarkupForExport('#groupPcaPlot');if(groupSpectrumSvg)add('figures/group_mean_spectra.svg',titledSvg(groupSpectrumSvg,`Mean spectra by ${a.column}`));if(groupPcaSvg)add('figures/pca_biplot.svg',titledSvg(groupPcaSvg,`PCA scores and band loadings by ${a.column}`));
      add('analysis_report.html',groupOnlyReportHtml(r,manifest));
      add('README.txt','Spectrology group-comparison archive. run_manifest.json records the selected group, preprocessing, sample counts, and software context. matched_raw_spectra.csv and matched_group_labels.csv contain the matched rows used for the comparison; analysis_engine.py preserves the Python source executed by this release. Classification uses sample-level cross-validation; the archive does not imply independent-site validation.');
      return files;
    }
    const predictions=csvText(predictionRows(r));
    if(r.groupAnalysis){const a=r.groupAnalysis;add('grouped_spectral_comparison.json',JSON.stringify(a,null,2));add('group_spectra_means_sd.csv',csvText([['band','axis_value','axis_unit',...a.classes.flatMap(name=>[name+'_mean',name+'_sd'])],...r.xCols.map((band,index)=>[band,r.xAxis.values[index],r.xAxis.unit,...a.classes.flatMap((_,group)=>[a.means[group][index],a.standardDeviations[group][index]])])]));add('group_spectral_band_anova.csv',csvText([['band','axis_value','axis_unit','one_way_anova_f_score'],...a.bandIndexes.map((index,i)=>[r.xCols[index],r.xAxis.values[index],r.xAxis.unit,a.bandF[i]])]));[['figures/group_mean_spectra.svg','#groupSpectrumPlot',`Mean spectra by ${a.column}`],['figures/pca_biplot.svg','#groupPcaPlot',`PCA scores and band loadings by ${a.column}`]].forEach(([name,selector,title])=>{const markup=svgMarkupForExport(selector);if(markup)add(name,titledSvg(markup,title));});}
    add('run_manifest.json',manifest);add('RUN_SUMMARY.txt',runSummaryText());add('analysis_engine.py',CANOPY_PYTHON_ANALYSIS);add('nested_validation_predictions_by_sample.csv',predictions);
    add('matched_raw_spectra.csv',csvText([['sample_id',...r.xCols],...r.ids.map((id,index)=>[id,...r.Xraw[index]])]));
    add('matched_responses.csv',csvText([['sample_id',...r.yCols.map(name=>`${name}${r.responseUnits?.[name]?` (${r.responseUnits[name]})`:''}`)],...r.ids.map((id,index)=>[id,...r.Y[index]])]));
    const covariateKeys=[r.groupColumnKey,state.activeRunConfig?.groupAnalysisColumn,r.transferStrataKey,r.transferInnerGroupKey].filter(Boolean),metadataColumns=(r.metadataPredictors||[]).map(item=>item.column);
    const covariates=[...new Set([...metadataColumns,...covariateKeys])].map(key=>({key,source:key.startsWith('x::')?'spectra':'traits',column:key.startsWith('x::')?key.slice(3):key}));
    if(covariates.length){const rowsBySource={spectra:new Map((state.spectra?.data||[]).map(row=>[String(row[r.id]??'').trim(),row])),traits:new Map((state.traits?.data||[]).map(row=>[String(row[r.id]??'').trim(),row]))};add('matched_grouping_and_covariates.csv',csvText([['sample_id',...covariates.map(item=>item.key)],...r.ids.map(id=>[id,...covariates.map(item=>rowsBySource[item.source].get(String(id))?.[item.column]??'')])]));}
    if(r.applicabilitySamples?.length)add('calibration_spectral_applicability.csv',csvText([['sample_id','pls_score_distance_over_reference_limit','q_residual_over_reference_limit','novelty_ratio','outside_reference_envelope'],...r.applicabilitySamples.map(item=>[item.sample_id,item.t2_ratio,item.q_residual_ratio,item.novelty_ratio,item.novelty_ratio>1])]));
    if(r.pairwiseTransferEnabled)add('pairwise_group_transfer.csv',csvText([['train_group','test_group','response','response_unit','breakdown_field','breakdown_value','test_n','source_n','source_stratum_n','components','r2_predictive','pearson_r','rmse','bias','spectral_shift_mean_abs_smd','trait_label_shift_smd','source_cv_rmse','transfer_rmse_gap'],...r.pairwiseTransfers.map(item=>[item.trainGroup,item.testGroup,r.yCols[item.responseIndex],r.responseUnits?.[r.yCols[item.responseIndex]]||'',r.transferStrataColumn||'',item.stratum,item.n,item.sourceN,item.sourceStratumN??item.sourceN,item.components,item.r2,item.correlation,item.rmse,item.bias,item.spectralShift,item.labelShift,item.sourceCvRmse,item.transferRmseGap])]));
    add('matched_model_matrix.csv',csvText([['sample_id',...r.predictorLabels.map(label=>`X_${label}`),...r.yCols.map(label=>`Y_${label}${r.responseUnits?.[label]?` (${r.responseUnits[label]})`:''}`)],...r.ids.map((id,i)=>[id,...r.X[i],...r.Y[i]])]));
    if(!r.metadataPredictors?.length){
      add('spatial_model.json',JSON.stringify(spatialModelObject(r),null,2));
      add('local_mapping/spectral_band_catalog.csv',csvText([['band_order','source_column','axis_value','axis_unit'],...r.xCols.map((column,index)=>[index+1,column,r.xAxis.values[index],r.xAxis.unit])]));
      add('local_mapping/matched_calibration_matrix.csv',csvText([['sample_id',...r.xCols.map(name=>`X_${name}`),...r.yCols.map(name=>`Y_${name}${r.responseUnits?.[name]?` (${r.responseUnits[name]})`:''}`)],...r.ids.map((id,index)=>[id,...r.Xraw[index],...r.Y[index]])]));
      add('local_mapping/README.txt','Use spatial_model.json as the model file on Spectrology’s Full-resolution mapping page. The band catalog records calibration column order and spectral-axis coordinates. matched_calibration_matrix.csv preserves complete matched raw spectral and response inputs; run_manifest.json records validation and model settings. Raster mapping requires compatible scene band centers or a confirmed identical band order, signal scaling, and a spectral-only model.');
    }
    add('response_metrics.csv',csvText([['response','response_unit','nested_predictive_r2_unitless','pearson_r_unitless','nested_rmse','nested_bias','samples_n','components_n'],...r.yCols.map((name,i)=>[name,r.responseUnits?.[name]||'',r.metrics[i].r2,r.metrics[i].correlation,r.metrics[i].rmse,r.metrics[i].bias,r.joined,r.bestComp])]));
    add('component_validation_scores.csv',csvText([['response','response_unit','components_n','cv_r2_unitless','cv_rmse','cv_bias','selected'],...r.yCols.flatMap((name,j)=>r.scores[j].map((score,i)=>[name,r.responseUnits?.[name]||'',i+1,score.r2,score.rmse,score.bias,i+1===r.bestComp]))]));
    const allPredictionRows=[['sample_id','response','response_unit','components','observed','component_cv_predicted']];r.yCols.forEach((response,j)=>r.allPredictions.forEach((component,i)=>r.ids.forEach((id,k)=>allPredictionRows.push([id,response,r.responseUnits?.[response]||'',i+1,r.Y[k][j],component[k][j]]))));
    add('component_selection_cv_predictions_all_components.csv',csvText(allPredictionRows));
    add('nested_validation_predictions.csv',csvText([['sample_id','response','response_unit','observed','nested_held_out_predicted'],...r.yCols.flatMap((response,j)=>r.ids.map((id,i)=>[id,response,r.responseUnits?.[response]||'',r.Y[i][j],r.predictions[i][j]]))]));
    const means=r.xCols.map((band,j)=>{const values=(r.Xraw||r.X).map(row=>row[j]),mean=values.reduce((a,b)=>a+b,0)/values.length,sd=Math.sqrt(values.reduce((sum,value)=>sum+(value-mean)**2,0)/Math.max(1,values.length-1));return [band,r.xAxis.values[j],mean,sd,...(r.vipEnabled?r.yCols.map((_,i)=>r.vipScores?.[i]?.[j]??''):[])];});
    const signalUnit=state.activeRunConfig?.signalUnit||'';
    add('mean_spectrum_and_vip.csv',csvText([['spectral_band',r.xAxis.axisLabel,'mean_signal','mean_signal_unit','standard_deviation','standard_deviation_unit',...(r.vipEnabled?r.yCols.map(name=>`vip_${name}`):[])],...means.map(row=>[row[0],row[1],row[2],signalUnit,row[3],signalUnit,...row.slice(4)])]));
    add('pls_component_1_loadings.csv',csvText([['predictor','predictor_type','axis_value','axis_unit','loading_component_1_unitless'],...r.predictorLabels.map((label,i)=>[label,i<r.xCols.length?'spectral':'additional',i<r.xCols.length?r.xAxis.values[i]:'',i<r.xCols.length?r.xAxis.unit:'',r.finalModel.loadings[i]])]));
    if(r.vipEnabled)add('vip_scores.csv',csvText([['response','response_unit','predictor','predictor_type','axis_value','axis_unit','vip_unitless'],...r.yCols.flatMap((name,j)=>r.predictorLabels.map((label,i)=>[name,r.responseUnits?.[name]||'',label,i<r.xCols.length?'spectral':'additional',i<r.xCols.length?r.xAxis.values[i]:'',i<r.xCols.length?r.xAxis.unit:'',r.vipScores?.[j]?.[i]??'']))]));
    const matrix=r.correlationMatrix;
    if(r.correlationEnabled&&matrix){const rows=[['spectral_band','axis_value','axis_unit','response','response_unit','pearson_r_unitless','p_value','samples_n']];if(!matrix.omitted)r.xCols.forEach((band,i)=>r.yCols.forEach((response,j)=>rows.push([band,r.xAxis.values[i],r.xAxis.unit,response,r.responseUnits?.[response]||'',matrix.r[i][j],matrix.p[i][j],matrix.n])));add('band_trait_correlations.csv',csvText(rows));}
    const svg=selector=>svgMarkupForExport(selector.startsWith('#')?selector:`#${selector}`);
    // Export every SVG-backed result, including figures inside currently hidden cards.
    [['figures/mean_spectrum.svg','#spectrumPlot','Average spectrum across matched samples'],['figures/observed_vs_predicted.svg','#scatterPlot','Observed vs. predicted · '+r.yCols[Number($('#traitSelect')?.value)||0]],['figures/pls_loadings.svg','#loadingPlot','PLS component 1 spectral loadings'],['figures/group_mean_spectra.svg','#groupSpectrumPlot',`Average spectra by ${r.groupAnalysis?.column||'selected'} group`],['figures/pca_biplot.svg','#groupPcaPlot',`PCA scores and spectral loadings colored by ${r.groupAnalysis?.column||'group'}`]].forEach(([name,selector,title])=>{const markup=svg(selector);if(markup&&!files.some(file=>file.name===name))add(name,titledSvg(markup,title));});
    if(r.yCols.length>1){const traitSelect=$('#traitSelect'),previous=traitSelect?.value; r.yCols.forEach((response,index)=>{if(traitSelect)traitSelect.value=String(index);renderTrait(r,index);const markup=svg('#scatterPlot');if(markup)add(`figures/observed_vs_predicted/${String(response).replace(/[^a-z0-9_-]+/gi,'_')}.svg`,titledSvg(markup,`Observed vs. predicted · ${response}${r.responseUnits?.[response]?` (${r.responseUnits[response]})`:''}`));});if(traitSelect)traitSelect.value=previous||'0';renderTrait(r,Number(traitSelect?.value)||0);}
    const editableFigureCode=`# Editable Spectrology PLSR figure source
# Run with Python 3, pandas, and matplotlib. Edit TITLES/COLORS below to customize.
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

DATA = Path(__file__).resolve().parent.parent
COLORS = {'spectrum': '#356e4c', 'prediction': '#426f54', 'loading': '#426f54'}
TITLES = {'spectrum': 'Mean spectrum', 'prediction': 'Observed vs nested held-out predictions', 'loading': 'PLS component 1 loadings'}
SIGNAL_LABEL = ${JSON.stringify(`${state.activeRunConfig?.signalMeasure || $('#signalMeasure').value} (${state.activeRunConfig?.signalUnit || 'unit not specified'})`)}
AXIS_LABEL = ${JSON.stringify(r.xAxis.axisLabel)}
RESPONSE_UNITS = ${JSON.stringify(r.responseUnits || {})}

# Mean spectrum with standard deviation
spectrum = pd.read_csv(DATA / 'mean_spectrum_and_vip.csv')
fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
x = spectrum.iloc[:, 1]; mean = spectrum['mean_signal']; sd = spectrum['standard_deviation']
ax.plot(x, mean, color=COLORS['spectrum']); ax.fill_between(x, mean-sd, mean+sd, color=COLORS['spectrum'], alpha=.2)
ax.set_title(TITLES['spectrum']); ax.set_xlabel(AXIS_LABEL, labelpad=10); ax.set_ylabel(SIGNAL_LABEL, labelpad=10)
fig.savefig('mean_spectrum.png', dpi=300, bbox_inches='tight')

# Observed vs nested held-out predictions; component count selected within each outer training set
predictions = pd.read_csv(DATA / 'nested_validation_predictions.csv')
for response, group in predictions.groupby('response'):
    unit = RESPONSE_UNITS.get(response) or 'unit not specified'
    fig, ax = plt.subplots(figsize=(7, 6), constrained_layout=True)
    ax.scatter(group['observed'], group['nested_held_out_predicted'], color=COLORS['prediction'], label='Nested held-out predictions')
    low = min(group['observed'].min(), group['nested_held_out_predicted'].min())
    high = max(group['observed'].max(), group['nested_held_out_predicted'].max())
    ax.plot([low, high], [low, high], color='#d43f3a', linestyle='--', label='1:1 reference')
    slope, intercept = np.polyfit(group['observed'], group['nested_held_out_predicted'], 1)
    ax.plot([low, high], [slope*low+intercept, slope*high+intercept], color='#356e4c', label='PLSR fitted trend')
    ax.legend(frameon=False)
    ax.set_title(f"{TITLES['prediction']} · {response}")
    ax.set_xlabel(f"Observed · {response} ({unit})", labelpad=10)
    ax.set_ylabel(f"Nested held-out predicted · {response} ({unit})", labelpad=10)
    fig.savefig(f"observed_vs_predicted_{response}.png", dpi=300, bbox_inches='tight')

# Component 1 loadings are dimensionless; x uses the actual spectral coordinate.
loadings = pd.read_csv(DATA / 'pls_component_1_loadings.csv')
loadings = loadings[loadings['predictor_type'] == 'spectral']
fig, ax = plt.subplots(figsize=(8, 5), constrained_layout=True)
ax.plot(loadings['axis_value'], loadings['loading_component_1'], color=COLORS['loading'])
ax.set_title(TITLES['loading']); ax.set_xlabel(AXIS_LABEL, labelpad=10); ax.set_ylabel('PLS loading (unitless)', labelpad=10)
fig.savefig('pls_loadings.png', dpi=300, bbox_inches='tight')
`;
    add('figures/edit_figures.py',editableFigureCode);
    const metricTable=r.yCols.map((name,i)=>`<tr><th>${esc(name)}</th><td>${esc(r.responseUnits?.[name]||'Unit not specified')}</td><td>${fmt(r.metrics[i].r2,4)}</td><td>${fmt(r.metrics[i].correlation,4)}</td><td>${fmt(r.metrics[i].rmse,4)}</td><td>${fmt(r.metrics[i].bias,4)}</td></tr>`).join('');
    const tableStyles='<style>:root{color-scheme:light;--ink:#2d3931;--muted:#718077;--line:#dce5d9;--panel:#e9eee5;--surface:#fff;--green:#3e704e;--soft:#f7f8f3}*{box-sizing:border-box}html{scroll-behavior:smooth;scroll-padding-top:18px}body{font:15px/1.65 system-ui,-apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:var(--ink);background:#f4f6f0;margin:0}.report-shell{max-width:1180px;margin:36px auto;padding:0 22px}.report-header{padding:30px 34px;background:linear-gradient(135deg,#e9eee5,#fff);border:1px solid var(--line);border-radius:12px}.eyebrow{color:var(--green);font:600 11px ui-monospace,monospace;letter-spacing:.12em}.report-header h1{font:700 clamp(27px,4vw,40px)/1.15 system-ui,sans-serif;letter-spacing:-.04em;margin:10px 0}.report-header p{color:var(--muted);margin:6px 0}.report-toc,.report-section{margin-top:18px;padding:22px 24px;background:#fff;border:1px solid var(--line);border-radius:9px}.report-toc h2,.report-section h2{margin:0 0 13px;font-size:19px}.report-toc ol{display:grid;grid-template-columns:repeat(auto-fit,minmax(210px,1fr));gap:8px;list-style:none;padding:0;margin:0}.report-toc a{display:block;padding:10px 12px;border:1px solid var(--line);border-radius:6px;color:var(--green);text-decoration:none;background:#f7f8f3}.report-toc a:hover{border-color:#86a58a;background:#f0f5ed}.report-section h3{margin-top:18px}figure{margin:16px 0;padding:15px;border:1px solid var(--line);border-radius:8px;overflow:auto;background:#fff}figure svg{min-width:640px;width:100%;height:auto}figcaption{display:grid;gap:3px;color:var(--muted);font-size:13px;margin-bottom:8px}figcaption b{color:var(--ink);font-size:15px}.table-scroll{max-width:100%;overflow:auto;border:1px solid var(--line);border-radius:7px;margin:12px 0}.group-table-scroll{max-height:320px;overflow:auto;overscroll-behavior:contain}.correlation-table-scroll{max-height:460px;overflow:auto;overscroll-behavior:contain}.trait-table-scroll{max-height:420px}.trait-report-section{margin:20px 0;padding:17px;border:1px solid var(--line);border-radius:8px;background:#fbfcf9}.trait-report-section h3{margin:0 0 6px;font-size:18px}.trait-report-section h3 small{color:var(--muted);font-size:13px}.trait-report-section h4{margin:16px 0 6px;color:#405448}table{border-collapse:collapse;width:100%;font-size:13px}td,th{padding:8px 10px;border-bottom:1px solid #e7ece4;text-align:left}th{background:#f1f5ef;color:#405448;font-weight:600;position:sticky;top:0}tbody tr:nth-child(even){background:#fafbf8}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#f7f8f3;border:1px solid var(--line);padding:14px;border-radius:6px;font-size:12px}.data-table{border-collapse:collapse;margin:1rem 0;display:block;max-width:100%;overflow:auto}.data-table th,.data-table td{padding:.5rem .8rem;border:1px solid #dce4db;white-space:nowrap}.correlation-matrix th,.correlation-matrix td{font-size:12px}.correlation-matrix thead th{height:140px;min-width:110px;background:#f3f5ef}.correlation-domain th{background:#edf2eb}.correlation-value.is-positive{background:#dceadd}.correlation-value.is-negative{background:#f3dfd2}.prediction-matrix-scroll,.correlation-table-scroll{max-width:100%;overflow:auto}.correlation-matrix,.prediction-matrix{width:max-content;min-width:520px}.prediction-matrix td{background:var(--cell-color)}.report-print{position:fixed;right:18px;top:18px;padding:9px 14px;border:1px solid var(--line);border-radius:6px;background:#fff;color:var(--ink);font:inherit;cursor:pointer;box-shadow:0 2px 10px #26352c18}@media(max-width:680px){.report-shell{padding:0 10px;margin:14px auto}.report-header,.report-toc,.report-section{padding:17px}.report-toc ol{grid-template-columns:1fr}}@media print{body{background:#fff}.report-shell{max-width:none;margin:0;padding:0}.report-print{display:none}.report-header,.report-toc,.report-section{break-inside:avoid}figure{break-inside:avoid}}</style>';
    const correlationTable=r.correlationEnabled?($('#correlationHeatmap')?.innerHTML||''):'',predictionTable=r.heatmapEnabled?($('#predictionHeatmap')?.innerHTML||''):'';
    const figureCaptions={spectrumPlot:['Average spectrum across matched samples','Mean signal with ±1 SD across matched samples.'],scatterPlot:['Observed vs predicted','Points are nested held-out predictions; red dashed line = 1:1 reference, green line = fitted trend.'],loadingPlot:['PLS component 1 spectral loadings','Dimensionless band loadings show contributions to the first latent spectral pattern; they do not establish causal chemistry.'],groupSpectrumPlot:[`Average spectra by ${r.groupAnalysis?.column||'group'} group`,'Group means with ±1 SD.'],groupPcaPlot:[`PCA scores and spectral loadings colored by ${r.groupAnalysis?.column||'group'}`,'Points show samples and arrows show the strongest band loadings on PC1 and PC2.']};
    const figures=['spectrumPlot','groupSpectrumPlot','groupPcaPlot'].map(id=>{const markup=svg(id),caption=figureCaptions[id];return markup?`<figure><figcaption><b>${caption?.[0]||id}</b><span>${caption?.[1]||'Figure generated by this analysis.'}</span></figcaption>${titledSvg(markup,caption?.[0]||id)}</figure>`:''}).join('');
    const vipGraph=j=>{const scores=r.vipScores?.[j]?.slice(0,r.xCols.length);if(!r.vipEnabled||!scores)return '';const width=920,height=380,p={l:72,r:22,t:42,b:132},xs=r.xAxis.values,lo=Math.min(...xs),hi=Math.max(...xs),max=Math.max(1.2,...scores)*1.08,x=v=>p.l+(v-lo)/(hi-lo||1)*(width-p.l-p.r),y=v=>height-p.b-v/max*(height-p.t-p.b),order=xs.map((_,i)=>i).sort((a,b)=>xs[a]-xs[b]),top=scores.map((score,index)=>({score,index})).sort((a,b)=>b.score-a.score).slice(0,12),xticks=niceTicks(lo,hi,6),yticks=niceTicks(0,max,5);let out=`<svg viewBox="0 0 ${width} ${height}" role="img" aria-label="VIP scores by ${esc(r.xCols[j])}"><line x1="${p.l}" y1="${height-p.b}" x2="${width-p.r}" y2="${height-p.b}" stroke="#68786e"/><line x1="${p.l}" y1="${p.t}" x2="${p.l}" y2="${height-p.b}" stroke="#68786e"/><line x1="${p.l}" y1="${y(1)}" x2="${width-p.r}" y2="${y(1)}" stroke="#bd805a" stroke-dasharray="5 4"/><text x="${width/2}" y="20" text-anchor="middle" font-size="14" font-weight="600" fill="#2d3931">VIP spectral profile · ${esc(r.yCols[j])}</text>`;yticks.forEach(value=>{out+=`<line x1="${p.l}" y1="${y(value)}" x2="${width-p.r}" y2="${y(value)}" stroke="#e5eae4"/><text x="${p.l-8}" y="${y(value)+4}" text-anchor="end" font-size="10" fill="#718075">${fmtCompact(value,2)}</text>`;});xticks.forEach(value=>{out+=`<line x1="${x(value)}" y1="${height-p.b}" x2="${x(value)}" y2="${height-p.b+5}" stroke="#68786e"/><text x="${x(value)}" y="${height-p.b+19}" text-anchor="middle" font-size="10" fill="#718075">${fmtCompact(value)}</text>`;});let d=order.map((i,k)=>`${k?'L':'M'}${x(xs[i])} ${y(scores[i])}`).join('');out+=`<path d="${d}" fill="none" stroke="#3e704e" stroke-width="2"/>`;top.forEach(({index,score})=>{out+=`<line x1="${x(xs[index])}" y1="${p.t}" x2="${x(xs[index])}" y2="${height-p.b}" stroke="#c99a3d" stroke-width="1.4" stroke-dasharray="3 4"><title>Top VIP band ${esc(r.xCols[index])}: ${fmt(score,3)}</title></line><circle cx="${x(xs[index])}" cy="${y(score)}" r="3" fill="#c99a3d"/><text transform="translate(${x(xs[index])} ${height-p.b+35}) rotate(-58)" text-anchor="end" font-size="9" fill="#80632a"><title>${esc(r.xCols[index])} · VIP ${fmt(score,3)}</title>${esc(r.xCols[index])}</text>`;});out+=`<text x="${width/2}" y="${height-10}" text-anchor="middle" font-size="11" fill="#58695c">${esc(r.xAxis.axisLabel)}</text><text transform="translate(15 ${height/2}) rotate(-90)" text-anchor="middle" font-size="11" fill="#58695c">VIP score</text></svg>`;return titledSvg(out,`VIP spectral profile · ${r.yCols[j]} (top 12 bands labeled)`);};
    const responseSections=r.yCols.map((response,index)=>{const traitSelect=$('#traitSelect'),previous=traitSelect?.value;if(traitSelect)traitSelect.value=String(index);renderTrait(r,index);const markup=titledSvg(svg('scatterPlot'),`Observed vs. predicted · ${response}${r.responseUnits?.[response]?` (${r.responseUnits[response]})`:''}`),heatmap=r.heatmapEnabled?($('#predictionHeatmap')?.innerHTML||''):'',vip=r.vipEnabled?vipGraph(index):'',topVipRows=r.vipEnabled?(r.vipScores?.[index]||[]).slice(0,r.xCols.length).map((score,bandIndex)=>({score,band:r.xCols[bandIndex],axis:r.xAxis.values[bandIndex]})).sort((a,b)=>b.score-a.score).slice(0,12):[],vipTable=topVipRows.length?`<div class="table-scroll trait-table-scroll" role="region" aria-label="Top 12 VIP bands for ${esc(response)}" tabindex="0"><table><thead><tr><th>Rank</th><th>Band</th><th>${esc(r.xAxis.axisLabel)}</th><th>VIP score</th></tr></thead><tbody>${topVipRows.map((item,rank)=>`<tr><th>${rank+1}</th><td>${esc(item.band)}</td><td>${fmtCompact(item.axis)}</td><td>${fmt(item.score,3)}</td></tr>`).join('')}</tbody></table></div>`:'';if(vip)add(`figures/vip_by_response/${String(response).replace(/[^a-z0-9_-]+/gi,'_')}.svg`,vip);if(vipTable)add(`tables/vip_top_12_${String(response).replace(/[^a-z0-9_-]+/gi,'_')}.html`,`<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Top VIP bands · ${esc(response)}</title>${tableStyles}<body><main class="report-shell"><h1>Top 12 VIP bands · ${esc(response)}</h1><p>Ranked by Wold VIP score. Spectral coordinate: ${esc(r.xAxis.axisLabel)}. VIP is a descriptive ranking heuristic, not a significance test.</p>${vipTable}</main></body></html>`);return `<section class="trait-report-section"><h3>${esc(response)}${r.responseUnits?.[response]?` <small>(${esc(r.responseUnits[response])})</small>`:''}</h3><p>Nested held-out model performance for this response. Values below are evaluated in the original response units.</p>${markup?`<figure><figcaption><b>Observed vs. nested held-out predicted · ${esc(response)}</b><span>Each point is a held-out sample; the dashed line marks 1:1 agreement.</span></figcaption>${markup}</figure>`:''}${vip?`<h4>VIP spectral profile · top 12 bands marked</h4><figure>${vip}</figure><h4>Top 12 VIP bands · ${esc(response)}</h4>${vipTable}`:''}${heatmap?`<h4>Observed and predicted heatmap · ${esc(response)}</h4><div class="table-scroll prediction-matrix-scroll trait-table-scroll" role="region" aria-label="${esc(response)} prediction heatmap" tabindex="0">${heatmap}</div>`:''}<h4>PLS component 1 spectral loadings</h4><p>Shared spectral loadings for the selected multi-response model; loadings are dimensionless associations, not causal effects.</p><figure><figcaption><b>PLS component 1 loading profile · ${esc(response)}</b></figcaption>${titledSvg(svg('loadingPlot'),`PLS component 1 loadings · ${response}`)}</figure></section>`;}).join('');renderTrait(r,Number($('#traitSelect')?.value)||0);
    const inputRows=Object.entries(state.manifest?.input_files||{}).map(([role,file])=>{const value=typeof file==='string'?{name:file}:file||{};return `<tr><th>${esc(role)}</th><td>${esc(value.name||value.filename||'Input file')}</td><td>${esc(value.size?`${(value.size/1024).toFixed(1)} KB`:value.type||'Loaded locally')}</td></tr>`;}).join('');
    const inputSection=`<section class="report-section" id="inputs"><h2>Data inputs and alignment</h2><p>Files supplied for this run are listed below. Spectrology processed them locally in the browser. Analysis used ${r.joined} matched sample IDs and ${r.xCols.length} spectral bands${r.id?`, aligned on <b>${esc(r.id)}</b>`:''}.</p><div class="table-scroll"><table><thead><tr><th>Input role</th><th>Filename</th><th>File details</th></tr></thead><tbody>${inputRows||'<tr><td colspan="3">Input filenames were not recorded.</td></tr>'}</tbody></table></div><p>Unmatched spectra: ${state.manifest?.alignment?.unmatched_spectra??'—'} · unmatched responses: ${state.manifest?.alignment?.unmatched_responses??'—'} · samples excluded for missing selected fields: ${state.manifest?.alignment?.missing_value_samples_removed??'—'}.</p><p>Signal: ${esc(state.manifest?.settings?.signal_measure||'not recorded')}${state.manifest?.settings?.signal_unit?` (${esc(state.manifest.settings.signal_unit)})`:''} · spectral axis: ${esc(r.xAxis.axisLabel||'not recorded')} · preprocessing: ${esc(r.preprocess||'none')}.</p></section>`;
    const tocItems=[['executive-summary','Executive summary'],['inputs','Data inputs'],['metrics','Model metrics'],['figures','Figures by response'],...(r.groupAnalysis?[['groups','Group comparison']]:[]),...(r.correlationEnabled?[['correlations','Band–trait correlations']]:[]),...(r.heatmapEnabled?[['predictions','Prediction heatmap']]:[]),...(state.mapResult?[['spatial','Spatial prediction map']]:[]),['record','Reproducibility record']];
    const toc=`<nav class="report-toc" aria-label="Table of contents"><h2>Contents</h2><ol>${tocItems.map(([id,label])=>`<li><a href="#${id}">${label} <span aria-hidden="true">→</span></a></li>`).join('')}</ol></nav>`;
    const analysisNames=['PLSR calibration and nested validation',...(r.groupAnalysis?[`Categorical comparison by ${r.groupAnalysis.column} (PCA, PLS-DA, and band ANOVA)`]:[]),...(r.vipEnabled?['Wold-style VIP summary']:[]),...(r.correlationEnabled?['Spectral band–trait correlation analysis']:[]),...(r.heatmapEnabled?['Observed-versus-held-out prediction heatmap']:[]),...(r.pairwiseTransferEnabled?['Pairwise group transfer assessment']:[]),...(r.applicabilitySamples?.length?['Calibration spectral applicability diagnostics']:[])];
    const executiveSummary=`<section class="report-section executive-summary" id="executive-summary"><h2>Executive summary</h2><p>This run analyzed <b>${r.joined}</b> matched samples across <b>${r.xCols.length}</b> spectral bands to model <b>${r.yCols.length}</b> response${r.yCols.length===1?'':'s'} using ${esc(state.manifest?.settings?.method||'PLSR')}. The selected model used ${r.bestComp} PLS component${r.bestComp===1?'':'s'} with ${esc(state.manifest?.validation_design?.strategy||r.validation||'recorded validation')} validation${state.manifest?.validation_design?.grouping_column?` grouped by ${esc(state.manifest.validation_design.grouping_column)}`:''}. Analyses performed: ${analysisNames.map(esc).join('; ')}.</p><p>Reported metrics are calculated from nested held-out predictions. Component selection and any follow-on summaries have separate roles described below; validation estimates characterize this dataset and split design. Review the metric table, response-specific plots, and caveats before interpreting model performance.</p></section>`;
    const dark=$('#reportTheme')?.value==='dark',ink=dark?'#e9efe9':'#25332c',bg=dark?'#151d18':'#fff',line=dark?'#455649':'#dce4db',panel=dark?'#202c24':'#f1f5ef',roadmap=$('#analysisRoadmap')?.innerHTML||'';
    add('analysis_report.html',`<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Spectrology analysis report</title>${tableStyles}<body><button class="report-print" onclick="window.print()">Print / Save PDF</button><main class="report-shell"><header class="report-header"><span class="eyebrow">SPECTROLOGY · SPECTRAL ECOLOGY WORKBENCH</span><h1>Analysis report</h1><p>${r.joined} matched samples · ${r.xCols.length} spectral bands · ${r.bestComp} components</p><p>Generated ${esc(state.manifest?.created_at||new Date().toISOString())}</p></header>${toc}${executiveSummary}${inputSection}<section class="report-section" id="metrics"><h2>Nested held-out model metrics</h2><div class="table-scroll" role="region" aria-label="Model metrics table" tabindex="0"><table><thead><tr><th>Response</th><th>Response unit</th><th>Predictive R²</th><th>Pearson r</th><th>RMSE</th><th>Bias</th></tr></thead><tbody>${metricTable}</tbody></table></div></section><section class="report-section" id="figures"><h2>Figures</h2>${figures}${responseSections}</section>${r.groupAnalysis?`<section class="report-section" id="groups">${groupReportSection(r)}</section>`:''}${r.correlationEnabled?`<section class="report-section" id="correlations"><h2>Band–trait correlation matrix</h2><div class="table-scroll correlation-table-scroll" role="region" aria-label="Band trait correlation matrix" tabindex="0">${correlationTable}</div></section>`:''}${r.heatmapEnabled?`<section class="report-section" id="predictions"><h2>Observed and nested held-out values</h2><div class="table-scroll prediction-matrix-scroll" role="region" aria-label="Prediction heatmap table" tabindex="0">${predictionTable}</div></section>`:''}${state.mapResult?`<section class="report-section" id="spatial"><h2>Spatial prediction map</h2><img src="spatial/prediction_map_preview.png" alt="Spatial prediction map for ${esc(state.mapResult.response)}" style="max-width:100%;height:auto"><p>CRS: ${esc(state.mapResult.crs?`EPSG:${state.mapResult.crs}`:'not identified')} · ${state.mapResult.validPixels.toLocaleString()} valid pixels</p></section>`:''}<section class="report-section" id="record"><h2>Reproducibility record</h2><details open><summary>Full machine-readable run record</summary><pre>${esc(manifest)}</pre></details></section></main></body></html>`);
    if(r.correlationEnabled)add('tables/band_trait_correlations.html',`<!doctype html><meta charset="utf-8"><title>Band-trait correlations</title>${tableStyles}${correlationTable}`);
    if(r.heatmapEnabled)add('tables/prediction_heatmap.html',`<!doctype html><meta charset="utf-8"><title>Observed and predicted values</title>${tableStyles}${predictionTable}`);
    add('README.txt',`SPECTROLOGY · ANALYSIS OUTPUTS\n${'='.repeat(34)}\n\nPURPOSE\nThis archive preserves the inputs used for the completed analysis, its validation predictions and metrics, selected follow-on analyses, figures, and run provenance. Use reports/analysis_report.html for the narrative overview and metadata/run_manifest.json for complete machine-readable settings.\n\nRUN AT A GLANCE\n${runSummaryText().replaceAll('\n','\n')}\n\nFOLDER GUIDE\n  reports/       Executive report, run summary, and this guide.\n  figures/svg/   Editable vector plots.\n  figures/png/   High-resolution raster copies of exported plots.\n  data/          Matched data, model outputs, metrics, loadings, and scores.\n  tables/        HTML views of wide correlation and prediction matrices.\n  metadata/      Run manifest and structured analysis records.\n  scripts/       Embedded analysis source and editable plotting script.\n  local_mapping/ Band catalog and calibration matrix for compatible fits.\n  spatial/       Prediction GeoTIFF and preview when mapping was run.\n\nKEY DATA FILES\n  matched_raw_spectra.csv and matched_responses.csv are the complete matched rows used in fitting.\n  matched_model_matrix.csv contains the model-ready predictors and responses.\n  nested_validation_predictions.csv contains held-out predictions used for reported performance metrics.\n  component_selection_cv_predictions_all_components.csv and component_validation_scores.csv document component selection diagnostics; these are not independent performance estimates.\n  response_metrics.csv summarizes predictive R², Pearson r, RMSE, bias, sample count, and selected component count by response.\n  pls_component_1_loadings.csv contains first-component predictor loadings. Optional VIP and band-trait correlation files appear when enabled.\n\nFIGURES AND INTERPRETATION\nObserved-versus-predicted figures are generated per response and compare nested held-out predictions with measured values. Mean spectra show signal ±1 SD. Loadings, VIP, PCA, and correlation summaries describe model or data patterns; they do not establish causal chemistry. Heatmap tables can be very wide and are kept as scrollable HTML.\n\nOPTIONAL CONTENT\nGroup comparison, PLS-DA, band ANOVA, pairwise transfer, applicability diagnostics, mapping, and local mapping files are included only when relevant to the run. The local raster mapping package is available only for spectral-only fits. The ZIP omits unselected source-table columns; the matched analysis inputs are retained.\n\nRUN DETAILS AND CAVEATS\n${runSummaryText().split('\n').filter(line=>line.startsWith('Caveats:')||line.startsWith('- ')).join('\n')}\nRe-run using the settings and software context in metadata/run_manifest.json. Validation estimates apply to the selected sampling design and do not guarantee transfer to unobserved sites, seasons, species, or instruments.\n`);
    return files;
  }
  function zipStored(files){
    const encoder=new TextEncoder(),crcTable=Uint32Array.from({length:256},(_,n)=>{let c=n;for(let k=0;k<8;k++)c=c&1?0xedb88320^(c>>>1):c>>>1;return c>>>0;}),crc32=data=>{let crc=0xffffffff;for(const byte of data)crc=crcTable[(crc^byte)&255]^(crc>>>8);return (crc^0xffffffff)>>>0;},u16=(view,offset,value)=>view.setUint16(offset,value,true),u32=(view,offset,value)=>view.setUint32(offset,value>>>0,true),parts=[],central=[];let offset=0;
    for(const file of files){const name=encoder.encode(file.name),data=typeof file.content==='string'?encoder.encode(file.content):file.content instanceof Uint8Array?file.content:new Uint8Array(file.content),crc=crc32(data),local=new Uint8Array(30+name.length),lv=new DataView(local.buffer);u32(lv,0,0x04034b50);u16(lv,4,20);u16(lv,6,0x0800);u16(lv,8,0);u32(lv,14,crc);u32(lv,18,data.length);u32(lv,22,data.length);u16(lv,26,name.length);local.set(name,30);parts.push(local,data);
      const record=new Uint8Array(46+name.length),cv=new DataView(record.buffer);u32(cv,0,0x02014b50);u16(cv,4,20);u16(cv,6,20);u16(cv,8,0x0800);u16(cv,10,0);u32(cv,16,crc);u32(cv,20,data.length);u32(cv,24,data.length);u16(cv,28,name.length);u32(cv,42,offset);record.set(name,46);central.push(record);offset+=local.length+data.length;}
    const centralSize=central.reduce((sum,item)=>sum+item.length,0),end=new Uint8Array(22),ev=new DataView(end.buffer);u32(ev,0,0x06054b50);u16(ev,8,files.length);u16(ev,10,files.length);u32(ev,12,centralSize);u32(ev,16,offset);parts.push(...central,end);return new Blob(parts,{type:'application/zip'});
  }
  $('#downloadPredictions').addEventListener('click',()=>{const r=state.result;if(r)withDownloadStatus('Predictions export',async()=>download('spectrology_nested_validation_predictions.csv',csvText(predictionRows(r)),'text/csv')).catch(error=>setNotice(error.message,'error'));});
  $('#downloadGroupAnalysis').addEventListener('click',async()=>{if(!state.result?.groupAnalysis)return;try{await withDownloadStatus('Group comparison export',async()=>{const files=organizeOutputFiles(await addPngFigures(outputFiles()));downloadBlob('spectrology_group_comparison.zip',zipStored(files));});}catch(error){setNotice(`Could not export comparison figures: ${error.message}`,'error');}});
  $('#downloadMappingModel')?.addEventListener('click',()=>{try{download('spectrology_spatial_model.json',JSON.stringify(spatialModelObject(),null,2),'application/json');}catch(error){setNotice(error.message,'error');}});
  $('#downloadMappingPackage')?.addEventListener('click',()=>{try{const r=state.result,model=spatialModelObject(r),matrix=[['sample_id',...r.xCols.map(name=>`X_${name}`),...r.yCols.map(name=>`Y_${name}`)],...r.ids.map((id,index)=>[id,...r.Xraw[index],...r.Y[index]])],catalog=[['band_order','source_column','axis_value','axis_unit'],...r.xCols.map((column,index)=>[index+1,column,r.xAxis.values[index],r.xAxis.unit])],files=[{name:'spectrology_spatial_model.json',content:JSON.stringify(model,null,2)},{name:'spectral_band_catalog.csv',content:csvText(catalog)},{name:'matched_calibration_matrix.csv',content:csvText(matrix)},{name:'run_manifest.json',content:JSON.stringify(state.manifest,null,2)},{name:'RUN_SUMMARY.txt',content:runSummaryText()},{name:'README.txt',content:'Spectrology local mapping inputs\n\nSelect spectrology_spatial_model.json on the Full-resolution mapping page. The model applies the final full-data PLSR calibration to compatible georeferenced raster bands. spectral_band_catalog.csv documents the calibration band coordinates and ordering. matched_calibration_matrix.csv and run_manifest.json preserve the matched training inputs and analysis provenance. RUN_SUMMARY.txt gives a readable overview of this calibration run. Confirm raster signal scaling, nodata handling, band alignment, and the calibration domain before mapping. This package does not include the original raster scene.'}];downloadBlob('spectrology_local_mapping_inputs.zip',zipStored(files));}catch(error){setNotice(`Could not package local mapping inputs: ${error.message}`,'error');}});
  $('#downloadManifest').addEventListener('click',()=>{if(state.manifest)download('spectrology_run_manifest.json',JSON.stringify(state.manifest,null,2),'application/json');});
  $('#downloadAnalysisReport').addEventListener('click',()=>withDownloadStatus('Analysis report',async()=>{const report=outputFiles().find(file=>file.name==='analysis_report.html');if(report)download('spectrology_analysis_report.html',report.content,'text/html');}).catch(error=>setNotice(error.message,'error')));
  $('#downloadBundle').addEventListener('click',async()=>{try{await withDownloadStatus('All outputs export',async()=>{const files=outputFiles();if(!files.length)return;await addPngFigures(files);if(state.mapResult){const raster=await spatialGeoTIFFBlob(),mapCanvasBlob=await new Promise((resolve,reject)=>$('#spatialMapCanvas').toBlob(blob=>blob?resolve(blob):reject(new Error('Could not render the spatial map image.')),'image/png'));files.push({name:`spatial/${state.mapResult.response.replace(/[^a-z0-9_-]+/gi,'_')}_prediction.tif`,content:new Uint8Array(await raster.arrayBuffer())},{name:'spatial/prediction_map_preview.png',content:new Uint8Array(await mapCanvasBlob.arrayBuffer())});files[0].content=JSON.stringify(state.manifest,null,2);}downloadBlob('spectrology_plsr_outputs.zip',zipStored(organizeOutputFiles(files)));});}catch(error){setNotice(`Could not package all outputs: ${error.message}`,'error');}});
  $('#toggleConfidenceBands')?.addEventListener('click',event=>{const button=event.currentTarget,visible=button.getAttribute('aria-pressed')==='true';button.setAttribute('aria-pressed',String(!visible));button.textContent=visible?'Show ±1 SD bands':'Hide ±1 SD bands';$('#results')?.classList.toggle('confidence-bands-hidden',visible);});
  // Custom pipelines receive named Spectrology artifacts through run_spectrology(context).
  function updateCustomPipelineControls(){
    const button=$('#runCustomPipeline'),inputList=$('#customInputFiles'),engine=$('#customEngineStatus');if(!button)return;
    const hasRun=Boolean(state.result&&state.manifest&&!state.result.groupOnly);updateCustomPipelineVisibility();
    button.disabled=!customLocalReady||!hasRun||!customScriptSource||customJobRunning;
    if(inputList&&hasRun){
      const names=['run_manifest.json','matched_raw_spectra.csv','matched_responses.csv','matched_model_matrix.csv','nested_validation_predictions.csv','response_metrics.csv','component_validation_scores.csv','component_selection_cv_predictions_all_components.csv','pls_component_1_loadings.csv'];
      if(state.result.vipEnabled)names.push('vip_scores.csv');if(state.result.correlationEnabled)names.push('band_trait_correlations.csv');if(state.result.pairwiseTransferEnabled)names.push('pairwise_group_transfer.csv');
      inputList.replaceChildren(...names.map(name=>{const item=document.createElement('li');item.textContent=name;return item;}));
    }
    if(engine&&!customLocalReady)engine.textContent='Run Spectrology.command (macOS) or Spectrology.bat (Windows) to use local Python pipelines. This feature does not run on the browser-only site.';
    if(!hasRun&&!customJobRunning)$('#customPipelineSummary').textContent='Run a PLSR model first. Spectrology will then pass that run’s matched data and outputs to your script.';
  }
  async function initCustomPipeline(){
    const drop=$('#customScriptDrop'),picker=$('#customScriptFile'),run=$('#runCustomPipeline'),starter=$('#loadStarterScript'),editor=$('#customScriptEditor');if(!drop||!picker||!run)return;
    const setEditorSource=(source,disabled)=>{if(!editor)return;editor.value=source;editor.disabled=disabled;editor.dispatchEvent(new Event('input',{bubbles:true}));};
    try{const response=await fetch('/api/health',{cache:'no-store'}),health=response.ok?await response.json():null;customLocalReady=health?.service==='spectrology-local'&&health?.custom_analysis_supported===true;}
    catch{customLocalReady=false;}
    const engine=$('#customEngineStatus');if(customLocalReady){engine.textContent='Spectrology Local is ready. Your script will use this computer’s Python environment.';engine.classList.add('is-ready');}
    updateCustomPipelineControls();
    const acceptScript=async file=>{
      if(!file)return;
      if(!file.name.toLowerCase().endsWith('.py')){customScriptSource='';customScriptName='';setEditorSource('',true);$('#customScriptName').textContent='Choose a .py Python script.';$('#customPipelineState').textContent='SCRIPT REQUIRED';updateCustomPipelineControls();return;}
      if(file.size>1024*1024){customScriptSource='';customScriptName='';setEditorSource('',true);$('#customScriptName').textContent='Script must be 1 MB or smaller.';$('#customPipelineState').textContent='SCRIPT TOO LARGE';updateCustomPipelineControls();return;}
      try{customScriptSource=await file.text();customScriptName=file.name;setEditorSource(customScriptSource,false);$('#customScriptName').textContent=`${file.name} · ${(file.size/1024).toFixed(1)} KB`;$('#customPipelineState').textContent='SCRIPT READY';$('#customPipelineSummary').textContent='Script loaded. Review or edit it in the preview before running; it must define run_spectrology(context) and write outputs inside context["output_dir"].';}
      catch(error){customScriptSource='';customScriptName='';setEditorSource('',true);$('#customScriptName').textContent=`Could not read script: ${error.message}`;}
      updateCustomPipelineControls();
    };
    editor?.addEventListener('input',()=>{customScriptSource=editor.value;customScriptName=customScriptName||'Python script';$('#customScriptName').textContent=`${customScriptName} · edited in preview`;$('#customPipelineState').textContent='SCRIPT EDITED';$('#customPipelineSummary').textContent='The visible edited source will run when you start the custom step.';updateCustomPipelineControls();});
    starter?.addEventListener('click',async()=>{
      starter.disabled=true;starter.textContent='Loading starter script…';
      try{
        const source=$('#starterScriptTemplate')?.textContent?.trim();
        if(!source)throw new Error('The built-in starter template is missing.');
        await acceptScript(new File([source],'spectrology_starter.py',{type:'text/x-python'}));
      }catch(error){
        $('#customScriptName').textContent=`Could not load starter script: ${error.message}`;
        $('#customPipelineState').textContent='SCRIPT LOAD FAILED';
      }finally{starter.disabled=false;starter.textContent='↓ Load starter script';}
    });
    drop.addEventListener('click',()=>picker.click());picker.addEventListener('change',event=>{acceptScript(event.target.files?.[0]);picker.value='';});
    ['dragenter','dragover'].forEach(type=>drop.addEventListener(type,event=>{event.preventDefault();event.stopPropagation();drop.classList.add('dragging');}));
    ['dragleave','drop'].forEach(type=>drop.addEventListener(type,event=>{event.preventDefault();event.stopPropagation();drop.classList.remove('dragging');}));
    drop.addEventListener('drop',event=>acceptScript(event.dataTransfer?.files?.[0]));
    $('#downloadCustomOutputs').addEventListener('click',async()=>{if(!customDownloadUrl)return;try{downloadStatus('Preparing custom outputs…',true);const response=await fetch(customDownloadUrl);if(!response.ok)throw new Error(`Could not retrieve outputs (${response.status}).`);const blob=await response.blob(),name=decodeURIComponent(new URL(customDownloadUrl,location.href).pathname.split('/').pop()||'spectrology_custom_outputs.zip');await promptSaveLocation(name,blob);}catch(error){downloadStatus(`Custom output download failed: ${error.message}`,false);}});
    run.addEventListener('click',async()=>{
      const r=state.result;if(!r||!state.manifest||!customScriptSource||!customLocalReady||customJobRunning)return;
      customJobRunning=true;customDownloadUrl='';updateCustomPipelineControls();$('#customPipelineResults').hidden=true;$('#customPipelineLogDetails').hidden=true;$('#customPipelineProgress').hidden=false;$('#customPipelineProgressBar').style.width='3%';$('#customPipelinePercent').textContent='3%';$('#customPipelineState').textContent='PREPARING';$('#customPipelineStatus').textContent='Packaging the selected run and script…';$('#customPipelineSummary').textContent='Spectrology is preparing matched inputs for local Python processing.';
      try{
        const outputs=Object.fromEntries(outputFiles().map(file=>[file.name,file.content]));
        const inputFiles=[
          {name:'run_manifest.json',content:JSON.stringify(state.manifest,null,2)},
          {name:'matched_raw_spectra.csv',content:csvText([['sample_id',...r.xCols],...r.ids.map((id,index)=>[id,...r.Xraw[index]])])},
          {name:'matched_responses.csv',content:csvText([['sample_id',...r.yCols],...r.ids.map((id,index)=>[id,...r.Y[index]])])},
          ...['matched_model_matrix.csv','nested_validation_predictions.csv','response_metrics.csv','component_validation_scores.csv','component_selection_cv_predictions_all_components.csv','pls_component_1_loadings.csv','vip_scores.csv','band_trait_correlations.csv','pairwise_group_transfer.csv'].filter(name=>outputs[name]).map(name=>({name,content:outputs[name]}))
        ];
        const bundle=zipStored([{name:'spectrology_custom.py',content:customScriptSource},...inputFiles.map(file=>({name:`inputs/${file.name}`,content:file.content}))]);
        const response=await fetch('/api/custom-analysis/jobs',{method:'POST',headers:{'Content-Type':'application/zip','X-Spectrology-Filename':'spectrology_custom_inputs.zip'},body:bundle});
        const started=await response.json().catch(()=>({}));if(!response.ok)throw new Error(started.error||`Spectrology Local returned ${response.status}.`);
        customDownloadUrl=started.download_url;let job=null;
        while(true){const statusResponse=await fetch(started.status_url,{cache:'no-store'}),status=await statusResponse.json().catch(()=>({}));if(!statusResponse.ok)throw new Error(status.error||`Could not read local job status (${statusResponse.status}).`);job=status;$('#customPipelineProgressBar').style.width=`${Math.max(3,Number(job.progress)||0)}%`;$('#customPipelinePercent').textContent=`${Math.max(3,Number(job.progress)||0)}%`;$('#customPipelineStatus').textContent=job.message||job.stage||'Running custom analysis…';$('#customPipelineState').textContent=String(job.state||'RUNNING').replaceAll('_',' ').toUpperCase();if(job.state==='complete'||job.state==='failed')break;await new Promise(resolve=>setTimeout(resolve,1000));}
        if(job.state==='failed'){throw new Error(job.message||'Custom Python pipeline failed.');}
        $('#customPipelineProgressBar').style.width='100%';$('#customPipelinePercent').textContent='100%';$('#customPipelineSummary').textContent=job.message||'Custom analysis completed.';
        const outputsList=$('#customOutputFiles');outputsList.replaceChildren(...(job.outputs||[]).map(item=>{const li=document.createElement('li');li.textContent=`${item.name} · ${(item.bytes/1024).toFixed(1)} KB`;return li;}));$('#customPipelineResults').hidden=false;
        if(job.summary&&typeof job.summary==='object'&&Object.keys(job.summary).length){const pre=document.createElement('pre');pre.textContent=JSON.stringify(job.summary,null,2);$('#customPipelineSummary').append(document.createElement('br'),pre);}
        $('#customPipelineLogDetails').hidden=false;$('#customPipelineLog').textContent='The complete stdout/stderr log is included in the custom outputs ZIP as custom_run.log.';
      }catch(error){
        $('#customPipelineState').textContent='FAILED';$('#customPipelineSummary').textContent=error.message;$('#customPipelineLogDetails').hidden=false;$('#customPipelineLog').textContent=error.message;
      }finally{customJobRunning=false;updateCustomPipelineControls();}
    });
    updateCustomPipelineControls();
  }
  initCustomPipeline();
  $('#validation').addEventListener('change',e=>{$('#folds').disabled=e.target.value==='loo';$('#repeats').disabled=e.target.value==='loo';updateValidationGuidance();});
  // Reading carousel: keyboard/touch controls, auto-advance, and reduced-motion support.
  function initReadingCarousel(){
    const carousel=$('.reading-carousel'),viewport=$('#readingViewport'),track=$('#readingTrack'),position=$('#readingPosition');if(!carousel||!viewport||!track||!position)return;
    const cards=[...track.children],reduced=window.matchMedia('(prefers-reduced-motion: reduce)').matches;let index=0,timer=null,paused=false,scrollFrame=0;
    const label=()=>position.textContent=`${String(index+1).padStart(2,'0')} / ${String(cards.length).padStart(2,'0')}`;
    const maxIndex=()=>{const step=cards[0].getBoundingClientRect().width+(parseFloat(getComputedStyle(track).columnGap)||12);return Math.max(0,Math.round((viewport.scrollWidth-viewport.clientWidth)/step));};
    const go=next=>{const last=maxIndex();index=(next+last+1)%(last+1);const left=Math.min(cards[index].offsetLeft-cards[0].offsetLeft,viewport.scrollWidth-viewport.clientWidth);viewport.scrollTo({left,behavior:reduced?'auto':'smooth'});label();};
    const stop=()=>{if(timer){clearInterval(timer);timer=null;}};
    const start=()=>{stop();if(!reduced&&!paused)timer=setInterval(()=>go(index+1),6500);};
    $('#readingPrev').addEventListener('click',()=>{go(index-1);start();});$('#readingNext').addEventListener('click',()=>{go(index+1);start();});
    viewport.addEventListener('scroll',()=>{cancelAnimationFrame(scrollFrame);scrollFrame=requestAnimationFrame(()=>{const style=getComputedStyle(track),gap=parseFloat(style.columnGap)||12,step=cards[0].getBoundingClientRect().width+gap;index=Math.max(0,Math.min(maxIndex(),Math.round(viewport.scrollLeft/step)));label();});},{passive:true});
    carousel.addEventListener('mouseenter',()=>{paused=true;stop();});carousel.addEventListener('mouseleave',()=>{paused=false;start();});carousel.addEventListener('focusin',()=>{paused=true;stop();});carousel.addEventListener('focusout',()=>{setTimeout(()=>{paused=carousel.matches(':hover')||carousel.contains(document.activeElement);start();},80);});
    label();start();
  }
  function initHelpPopouts(){
    document.querySelectorAll('#workflow .field-hint').forEach((hint,index)=>{
      if(hint.closest('.help-popout'))return;
      const details=document.createElement('details');details.className='help-popout';
      const summary=document.createElement('summary');summary.textContent='Help';
      details.addEventListener('toggle',()=>{summary.textContent=details.open?'Hide help':'Help';});
      hint.parentNode.insertBefore(details,hint);details.append(summary,hint);
    });
  }
  initHelpPopouts();
  // Hero artwork: render the supplied four-scene ASCII landscape animation on a canvas.
  function initAsciiLandscapes(){
    const c=document.getElementById('asciiLandscape');if(!c)return;const ctx=c.getContext('2d'),W=150,H=49,cw=6,ch=10;
    let scene=0,t=0,paused=matchMedia('(prefers-reduced-motion: reduce)').matches,last=0;
    const names=['Forest','Coastline','Mountains','Alpine lake'],labels=['TEMPERATE FOREST','PACIFIC COASTLINE','ALPINE SUMMIT','MOUNTAIN WATERSHED'];
    const hash=(x,y)=>{let a=Math.sin(x*127.1+y*311.7)*43758.5453;return a-Math.floor(a)};
    const wave=x=>Math.sin(x*.047)+.5*Math.sin(x*.13+2)+.24*Math.sin(x*.29),ridge=(x,s)=>Math.sin(x*.045+s)*4+Math.sin(x*.091+s*2)*3+Math.sin(x*.21+s)*1.5,peak=(x,p,h,w)=>Math.max(0,h*(1-Math.abs(x-p)/w)),pick=(s,n)=>s[Math.floor(Math.abs(n)%1*s.length)];
    function tree(x,y,base,center,height,width,seed,time){let dy=base-y,dx=Math.abs(x-center-Math.sin(time*.9+seed)*dy*.025);if(dy>=0&&dy<height&&dx<.7&&dy<height*.22)return ['|','#886b47'];if(dy<0||dy>height)return null;let span=(1-dy/height)*width*(.55+.45*((dy%4)/4))+.4;if(dx>span)return null;let r=hash(x+seed,y);return [pick('^/\\*+%#',r+Math.floor(time*.65+r*5)*.031),dx<span*.5?'#438d5b':r>.65?'#a0c77a':'#286044']}
    function draw(){ctx.fillStyle='#080f13';ctx.fillRect(0,0,c.width,c.height);ctx.font='10px monospace';ctx.textBaseline='top';let cascade=true;for(let y=0;y<H;y++)for(let x=0;x<W;x++){let r=hash(x,y),a=' ',color='#233b46';let m1=25-Math.max(peak(x,31,18,39),peak(x,83,23,47),peak(x,129,16,32))+ridge(x,2)*.45,m2=31-Math.max(peak(x,15,12,30),peak(x,64,14,35),peak(x,115,11,30))+ridge(x,4)*.5;let cloud=Math.sin(x*.075+t*.11)+Math.sin(x*.035-y*.37)+Math.cos(y*.65+x*.012);if(r>.987){a='.';color='#a9bdc7'}if(y<18&&cloud>1.75){a=pick('..:-',r);color='#536a77'}let sx=scene===1?113:108,sy=scene===1?14:8;if(((x-sx)/8)**2+((y-sy)/4.5)**2<1){a=pick(':*#%',r);color=scene===1?'#e8b67b':'#e0caa0'}if(scene!==1){if(y>=m1){let snow=y<m1+4.5+r*2;a=pick(snow?'*+%#':'/\\:;*#',r);color=snow?'#c5dce1':r>.5?'#657e91':'#405b70'}if(y>=m2&&scene!==2){a=pick('.,:;i^',r);color=r>.5?'#416b68':'#2d514e'}}if(scene===0||scene===3){if(y>=39+wave(x)*1.5){a=pick('.,;v/\\:',r);color=r>.6?'#71904e':'#345a39'}for(let i=0;i<22;i++){let center=i*7+hash(i,2)*5;if(scene===3&&center>36&&center<119)continue;let tr=tree(x,y,36+hash(i,7)*7,center,8+hash(i,8)*17,3+hash(i,9)*4,i,t);if(tr){[a,color]=tr}}if(scene===0&&y>23&&Math.sin(x*.08+t*.23)+Math.cos(y*.8)>1.7&&r>.35){a=pick('.,:-',r);color='#70998a'}if(scene===3&&y>33&&x>25-(y-33)*1.5&&x<124+(y-33)*1.5){let w=Math.sin(y*1.4+x*.06-t*1.4)+Math.sin(x*.19+t*.4);a=pick('..-~=:',r);color=w>1?'#91c8ca':w>0?'#467f8d':'#254d62'}}if(scene===1){let cliff=26+wave(x)*2;if(x<56&&y>=cliff&&y<43-x*.1){a=pick('/\\#%:;',r);color=r>.5?'#9b876c':'#655f50'}if(x<56&&y>=cliff-1&&y<cliff+1){a=pick('v^*',r);color='#749a60'}if(y>=25&&(x>=56||y>=43-x*.1)){let w=Math.sin(y*1.2+x*.075-t*1.5)+Math.sin(x*.17+y*.25+t*.8);a=pick(w>1?'~=-*':'..:~-',r);color=w>1.25?'#c5e9de':w>0?'#4da9aa':'#225a75';if(Math.abs(y-(44-x*.08+Math.sin(x*.1-t)*1.5))<.8){a=pick('~*o.',r);color='#d8e7c7'}}}if(scene===2){if(y>=38+wave(x)*2){a=pick('.:;/\\#',r);color=r>.7?'#a0b4b5':'#526b70'}if(hash(x,Math.floor(y-t*2))>.988){a='*';color='#d5e7eb'}}if(cascade){let fall=(t*(2+hash(x,0)*4)+hash(x,1)*H)%H,d=(fall-y+H)%H;if(d<5&&hash(x,5)>.72&&a!==' '){a=pick('01:;*+|',hash(x,y+Math.floor(t*5)));if(d<1)color=scene===0?'#b5f5a4':scene===1?'#a9f2e6':'#d1edf2'}}if(a!==' '){ctx.fillStyle=color;ctx.fillText(a,x*cw,y*ch)}}}
    const sceneName=document.getElementById('asciiSceneName'),sceneCounter=document.getElementById('asciiSceneCounter');function select(i){scene=i;sceneName.textContent=labels[i];sceneCounter.textContent='0'+(i+1)+' / 0'+labels.length;draw()}select(0);document.addEventListener('visibilitychange',()=>{paused=document.hidden||matchMedia('(prefers-reduced-motion: reduce)').matches});function loop(now){let dt=Math.min((now-last)/1000,.06);last=now;if(!paused){t+=dt;draw();if(t>12){t=0;select((scene+1)%labels.length)}}requestAnimationFrame(loop)}requestAnimationFrame(loop);
  }
  initAsciiLandscapes();
  initReadingCarousel();
  initPlotResizeObserver();
  updateStatus();
  const example=new URLSearchParams(location.search).get('example');if(example==='aradiv')loadAraDiv();else if(example==='demo')demo();else if(example==='peatland')loadPeatlandSpeciesDemo();
})();
