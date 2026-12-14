"""What this design can and cannot resolve, worked out before any model runs.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

There is a hard ceiling.  SKEMPI's ddG subset collapses to **129 clusters** at
60 % sequence identity, so no amount of extra measurement raises the effective
sample size above 129 for this task.  That alone decides which questions the
pilot can answer, and it is cheaper to know which ones before paying for
inference than after.

The resolution is *not* a single number, which is the part that is easy to get
wrong.  It depends on how correlated the two arms' errors are, and the paired
design converts that correlation directly into precision: the minimum
detectable difference falls from about 0.12 at uncorrelated errors to about
0.04 at a correlation of 0.9.  So the same ceiling makes a comparison of two
renderings of *identical* information -- where the errors should be strongly
correlated -- far more resolvable than a comparison of two genuinely different
amounts of information.

Which means the two axes cannot be ranked for answerability from the sample
size alone:

* the **granularity** axis has arms carrying different information, so lower
  error correlation and a coarser minimum detectable difference -- but a larger
  effect is expected, so it should still resolve;
* the **format** axis has arms carrying identical information, so a smaller
  expected effect but also, by the same token, the highest error correlation
  and the finest resolution.

Whether a format effect clears its own threshold is therefore an empirical
question, answered by measuring the error correlation on the pilot's own data
and reading the minimum detectable difference off at that value.  Assuming a
correlation in advance decides the answer by assumption.

A null result is publishable here, but only with the minimum detectable
difference stated beside it; without that it carries no information.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ..logging_utils import get_logger
from .bootstrap import ClusterStructure
from .metrics import MetricFn

__all__ = [
    "ERROR_CORRELATION_GRID",
    "PowerEstimate",
    "minimum_detectable_delta",
    "power_curve",
]

logger = get_logger(__name__)

# Error correlations to report at.  The top of the range is where two
# renderings of identical information are expected to sit.
ERROR_CORRELATION_GRID: tuple[float, ...] = (0.0, 0.5, 0.8, 0.9, 0.95, 0.99)

_SIM_RESAMPLES = 600
_SIM_REPEATS = 8


@dataclass(frozen=True)
class PowerEstimate:
    """The resolution of one comparison at one assumed error correlation."""

    metric: str
    n_clusters: int
    n_samples: int
    max_cluster_share: float
    error_correlation: float
    baseline_score: float
    ci_half_width: float

    @property
    def minimum_detectable_delta(self) -> float:
        """The smallest true difference whose interval would exclude zero."""
        return self.ci_half_width

    def as_row(self) -> dict[str, float | int | str]:
        return {
            "metric": self.metric,
            "n_clusters": self.n_clusters,
            "n_samples": self.n_samples,
            "max_cluster_share": round(self.max_cluster_share, 4),
            "assumed_error_correlation": self.error_correlation,
            "baseline_score": self.baseline_score,
            "minimum_detectable_delta": round(self.minimum_detectable_delta, 4),
        }


def minimum_detectable_delta(
    structure: ClusterStructure,
    metric: MetricFn,
    metric_name: str,
    error_correlation: float,
    baseline_score: float = 0.50,
    n_resamples: int = _SIM_RESAMPLES,
    repeats: int = _SIM_REPEATS,
    seed: int = 0,
) -> PowerEstimate:
    """Simulate the paired comparison on this exact cluster structure.

    Two synthetic arms are generated against a synthetic target: one reaching
    ``baseline_score``, one slightly worse, with their errors correlated at
    ``error_correlation``.  The paired cluster bootstrap runs on them, and the
    mean interval half-width is the smallest true difference this design would
    separate from zero.

    The real cluster structure is used rather than an idealised one, so cluster
    size imbalance is reflected: one dominant cluster costs resolution, and the
    harness's round-robin subset selection avoids that by construction.

    Raises:
        ValueError: for a correlation outside [-1, 1].
    """
    if not -1.0 <= error_correlation <= 1.0:
        raise ValueError(f"error correlation must be in [-1, 1], got {error_correlation}")

    rng = np.random.default_rng(seed)
    n = structure.n_samples
    worse = max(0.0, baseline_score - 0.05)
    half_widths: list[float] = []

    for repeat in range(repeats):
        target = rng.standard_normal(n)
        noise_a = rng.standard_normal(n)
        noise_b = error_correlation * noise_a + np.sqrt(
            max(0.0, 1.0 - error_correlation**2)
        ) * rng.standard_normal(n)
        pred_a = baseline_score * target + np.sqrt(max(0.0, 1.0 - baseline_score**2)) * noise_a
        pred_b = worse * target + np.sqrt(max(0.0, 1.0 - worse**2)) * noise_b

        inner = np.random.default_rng(seed + 1000 + repeat)
        draws = np.empty(n_resamples, dtype=np.float64)
        for b in range(n_resamples):
            picked = inner.integers(0, structure.n_clusters, size=structure.n_clusters)
            rows = np.concatenate([structure.groups[k] for k in picked])
            draws[b] = metric(target[rows], pred_a[rows]) - metric(target[rows], pred_b[rows])
        usable = draws[np.isfinite(draws)]
        if usable.size == 0:
            continue
        low, high = np.percentile(usable, [2.5, 97.5])
        half_widths.append((high - low) / 2.0)

    if not half_widths:
        raise ValueError("no usable simulation repeats; the metric is not estimable here")

    return PowerEstimate(
        metric=metric_name,
        n_clusters=structure.n_clusters,
        n_samples=structure.n_samples,
        max_cluster_share=structure.max_cluster_share,
        error_correlation=error_correlation,
        baseline_score=baseline_score,
        ci_half_width=float(np.mean(half_widths)),
    )


def power_curve(
    structure: ClusterStructure,
    metric: MetricFn,
    metric_name: str,
    correlations: tuple[float, ...] = ERROR_CORRELATION_GRID,
    baseline_score: float = 0.50,
    seed: int = 0,
) -> tuple[PowerEstimate, ...]:
    """Minimum detectable difference across a grid of error correlations."""
    curve = tuple(
        minimum_detectable_delta(
            structure=structure,
            metric=metric,
            metric_name=metric_name,
            error_correlation=rho,
            baseline_score=baseline_score,
            seed=seed,
        )
        for rho in correlations
    )
    logger.info(
        "%s on %d clusters: minimum detectable delta %.3f at uncorrelated errors, "
        "%.3f at correlation %.2f",
        metric_name,
        structure.n_clusters,
        curve[0].minimum_detectable_delta,
        curve[-1].minimum_detectable_delta,
        curve[-1].error_correlation,
    )
    return curve
