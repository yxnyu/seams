"""Analysis of model scores: paired, cluster-resampled, and power-aware.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.
"""

from __future__ import annotations

from .bootstrap import (
    ClusterStructure,
    ErrorDecomposition,
    PairedComparison,
    bootstrap_statistic,
    decompose_error,
    paired_delta,
)
from .metrics import (
    METRIC_REGISTRY,
    MetricFactory,
    MetricFn,
    auroc,
    available_metrics,
    metrics_for_task,
    neg_mae,
    pearson_r,
    register_metric,
    spearman_rho,
)
from .power import (
    ERROR_CORRELATION_GRID,
    PowerEstimate,
    minimum_detectable_delta,
    power_curve,
)

__all__ = [
    "ERROR_CORRELATION_GRID",
    "METRIC_REGISTRY",
    "ClusterStructure",
    "ErrorDecomposition",
    "MetricFactory",
    "MetricFn",
    "PairedComparison",
    "PowerEstimate",
    "auroc",
    "available_metrics",
    "bootstrap_statistic",
    "decompose_error",
    "metrics_for_task",
    "minimum_detectable_delta",
    "neg_mae",
    "paired_delta",
    "pearson_r",
    "power_curve",
    "register_metric",
    "spearman_rho",
]
