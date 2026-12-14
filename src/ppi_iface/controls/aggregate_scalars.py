"""Aggregate-scalar control arm.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

This reproduces the design choice Agent Rosetta states explicitly -- that pose
objects are impractical as raw context, so the agent receives six to eight
aggregate scalars instead -- and is the decisive control for this pilot.  The
eight scalars are exactly the ``interface_summary`` block; the per-residue
records are removed and the record counters are corrected to match.

If the frozen agent does no worse with these eight numbers than with the full
geometry, the premise of the project does not hold and the work should move to
the evaluation-protocol axis instead.
"""

from __future__ import annotations

from typing import Any

from .base import register_control

__all__ = ["AggregateScalarsControl"]


class AggregateScalarsControl:
    """Keep identifiers and the eight interface scalars; drop every record."""

    name = "aggregate_scalars"
    question = "Do the eight aggregate scalars already carry everything the agent can use?"
    renders_all_formats = True

    def build(self, canonical: dict[str, Any], seed: int) -> dict[str, Any]:
        sample = dict(canonical["sample"])
        sample["n_anchors"] = 0
        sample["n_neighbor_records"] = 0
        sample["n_records"] = 0
        return {
            "sample": sample,
            "interface_summary": dict(canonical["interface_summary"]),
            "anchors": [],
        }


register_control(AggregateScalarsControl())
