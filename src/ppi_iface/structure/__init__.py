"""Structure parsing, SASA, contact typing and interface feature extraction.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.
"""

from __future__ import annotations

from .pdb_io import MetalSite, Residue, StructureModel, read_pdb
from .regions import REGIONS, classify_region
from .sasa import relative_sasa, residue_sasa

__all__ = [
    "REGIONS",
    "MetalSite",
    "Residue",
    "StructureModel",
    "classify_region",
    "read_pdb",
    "relative_sasa",
    "residue_sasa",
]
