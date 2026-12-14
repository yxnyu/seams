"""Scoring metrics, as plain functions on arrays.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

A metric is ``(y_true, y_pred) -> float``, higher is better, so the same
bootstrap machinery compares any two arms regardless of what the task
predicts.  Error-oriented metrics are therefore negated: ``neg_mae`` rather
than ``mae``.
"""

from __future__ import annotations

from collections.abc import Callable

import numpy as np

__all__ = [
    "METRIC_REGISTRY",
    "MetricFn",
    "MetricFactory",
    "auroc",
    "available_metrics",
    "metrics_for_task",
    "neg_mae",
    "pearson_r",
    "register_metric",
    "spearman_rho",
]

MetricFn = Callable[[np.ndarray, np.ndarray], float]


def pearson_r(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    """Pearson correlation, the quantity the published SKEMPI numbers report.

    Returns NaN for a constant input, which a resample can produce: the caller
    drops non-finite resamples rather than having them silently become zero.
    """
    if y_true.size < 2:
        return float("nan")
    if np.std(y_true) == 0.0 or np.std(y_pred) == 0.0:
        return float("nan")
    return float(np.corrcoef(y_true, y_pred)[0, 1])


def spearman_rho(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    """Rank correlation, robust to the heavy tail of measured ddG."""
    if y_true.size < 2:
        return float("nan")
    from scipy.stats import rankdata

    return pearson_r(rankdata(y_true), rankdata(y_pred))


def neg_mae(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    """Negated mean absolute error, so that higher is better."""
    if y_true.size == 0:
        return float("nan")
    return -float(np.mean(np.abs(y_true - y_pred)))


def auroc(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    """Area under the ROC curve, for a binary target.

    Computed from the rank-sum identity, so it needs no sklearn.  Returns NaN
    when a resample contains only one class, which the caller drops.
    """
    positives = y_true > 0.5
    n_pos = int(np.count_nonzero(positives))
    n_neg = int(y_true.size - n_pos)
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    from scipy.stats import rankdata

    ranks = rankdata(y_pred)
    return float((ranks[positives].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


METRIC_REGISTRY: dict[str, MetricFn] = {}


def register_metric(name: str, fn: MetricFn) -> MetricFn:
    """Add a metric to the registry, rejecting duplicate names."""
    if name in METRIC_REGISTRY:
        raise ValueError(f"metric already registered: {name}")
    METRIC_REGISTRY[name] = fn
    return fn


def MetricFactory(name: str) -> MetricFn:  # noqa: N802 - project factory convention
    """Look up a metric by name.

    Raises:
        KeyError: for an unregistered name, listing what is available.
    """
    try:
        return METRIC_REGISTRY[name]
    except KeyError as exc:
        raise KeyError(f"unknown metric {name!r}; available: {sorted(METRIC_REGISTRY)}") from exc


def available_metrics() -> tuple[str, ...]:
    return tuple(sorted(METRIC_REGISTRY))


def metrics_for_task(target_kind: str) -> tuple[str, ...]:
    """The metrics that apply to a task's target kind.

    Raises:
        ValueError: for an unknown target kind.
    """
    if target_kind == "regression":
        return ("pearson_r", "spearman_rho", "neg_mae")
    if target_kind == "binary":
        return ("auroc",)
    raise ValueError(f"unknown target kind {target_kind!r}")


register_metric("pearson_r", pearson_r)
register_metric("spearman_rho", spearman_rho)
register_metric("neg_mae", neg_mae)
register_metric("auroc", auroc)
