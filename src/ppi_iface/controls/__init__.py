"""Control arms for the format pilot.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Importing this package registers the two record-level arms.  The sequence-only
arm is a separate record shape and is exposed as a pair of functions.
"""

from __future__ import annotations

from .aggregate_scalars import AggregateScalarsControl
from .base import (
    CONTROL_REGISTRY,
    ControlArm,
    ControlFactory,
    available_controls,
    register_control,
)
from .distance_shuffled import (
    SCRAMBLED_FIELDS,
    DistanceShuffledControl,
    residual_true_pairings,
)
from .sequence_only import SEQUENCE_ONLY_QUESTION, parse_sequence_only, render_sequence_only

__all__ = [
    "CONTROL_REGISTRY",
    "SCRAMBLED_FIELDS",
    "SEQUENCE_ONLY_QUESTION",
    "AggregateScalarsControl",
    "ControlArm",
    "ControlFactory",
    "DistanceShuffledControl",
    "available_controls",
    "parse_sequence_only",
    "register_control",
    "render_sequence_only",
    "residual_true_pairings",
]
