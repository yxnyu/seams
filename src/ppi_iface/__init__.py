"""Harness for the SKEMPI 2.0 serialization-format pilot (Card A).

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The package produces, from one command, a paired sample set in four
information-equivalent serializations plus three control arms, cluster-based
cross-validation splits at four identity thresholds, and a token-cost table.
It calls no model API.
"""

from __future__ import annotations

from .pilot import ARMS, Arm, Cell, enumerate_cells, select_samples

__all__ = ["ARMS", "Arm", "Cell", "__version__", "enumerate_cells", "select_samples"]
__version__ = "0.1.0"
