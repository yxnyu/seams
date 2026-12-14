"""The judgements the card makes so the model does not have to.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Each function here turns numbers into a word from the structural-biology
vocabulary.  That is the card's whole premise: a frozen model has read
"buried at the interface core" ten thousand times and ``orientation_deg: 70.0``
never, and PROTEAN measures how badly it does the conversion itself --
spatial-relation planning fails about 60 % of the time.

The thresholds are stated here, in one place, because they are the assumptions
the card embeds and a reviewer will ask about each one.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .config import FeatureConfig
from .constants import HYDROPHOBIC_RESIDUES, RESIDUE_VOLUME, SIDE_CHAIN_ATOMS
from .structure.interface import ComplexFeatures

__all__ = [
    "cavity_volume",
    "critical_warning",
    "interface_character",
    "local_packing",
    "site_note",
]

# Interface area classes, from the distribution of published PPI interfaces.
_SMALL_INTERFACE_A2 = 500.0
_LARGE_INTERFACE_A2 = 1500.0

# Hydrophobic fraction of interface residues above/below which the composition
# is called one-sided rather than mixed.
_MOSTLY_HYDROPHOBIC = 0.60
_MOSTLY_POLAR = 0.35

# Local packing from heavy-atom density around the side chain: neighbouring
# heavy atoms within the contact cutoff, per side-chain atom.  Reported as a
# named class because the raw count means nothing to a frozen model.
#
# Deliberately *not* called "strained": telling strain from tight packing needs
# an energy function this harness does not have, so the vocabulary stops at how
# crowded the site is.
_PACKING_TIGHT = 12.0
_PACKING_LOOSE = 5.0


def interface_character(features: ComplexFeatures) -> tuple[str, str]:
    """Return (size class, one-phrase composition) for the whole interface."""
    area = features.interface_area_a2
    if area < _SMALL_INTERFACE_A2:
        size = "small"
    elif area > _LARGE_INTERFACE_A2:
        size = "large"
    else:
        size = "medium"

    residues = [features.model.residues[i] for i in features.interface_order]
    if not residues:
        return size, "no interface residues detected"
    hydrophobic = sum(1 for r in residues if r.resname in HYDROPHOBIC_RESIDUES) / len(residues)
    if hydrophobic >= _MOSTLY_HYDROPHOBIC:
        composition = "predominantly hydrophobic"
    elif hydrophobic <= _MOSTLY_POLAR:
        composition = "predominantly polar"
    else:
        composition = "mixed polar/hydrophobic"
    return size, f"{size}, {composition}"


def local_packing(features: ComplexFeatures, index: int, cfg: FeatureConfig) -> str:
    """Name how crowded the side chain is, from neighbouring heavy-atom density."""
    residue = features.model.residues[index]
    side_chain = [
        residue.coords[residue.atom_names.index(n)]
        for n in SIDE_CHAIN_ATOMS.get(residue.resname, ())
        if n in residue.atom_names
    ]
    if not side_chain:
        return "no_side_chain"
    points = np.asarray(side_chain, dtype=np.float64)
    # One hit list per query point.  scipy types the array-input form loosely,
    # so the nesting is flattened explicitly.
    hit_lists: Any = features.contact_index.tree.query_ball_point(points, cfg.contact_atom_cutoff)
    owners = features.contact_index.atom_owner
    nearby = {int(atom) for hits in hit_lists for atom in hits if owners[int(atom)] != index}
    density = len(nearby) / len(points)
    if density >= _PACKING_TIGHT:
        return "tightly_packed"
    if density <= _PACKING_LOOSE:
        return "loosely_packed"
    return "moderately_packed"


def cavity_volume(substitution: Any) -> float | None:
    """Volume the side chain vacates, when the replacement is smaller."""
    if substitution is None:
        return None
    delta = RESIDUE_VOLUME[substitution.wt_aa] - RESIDUE_VOLUME[substitution.mut_aa]
    return round(delta, 1) if delta > 0.0 else None


def site_note(n_across: int, region: str) -> str:
    """The one sentence a model most needs and cannot derive from the numbers."""
    if n_across == 0:
        return (
            "no contact across the interface: this residue supports the binding surface "
            "rather than touching the partner, so expect a smaller, indirect effect than "
            "for a residue that contacts the partner directly"
        )
    if region == "core":
        return "buried at the interface core and contacting the partner directly"
    if region == "rim":
        return "at the interface rim, still partly solvent-exposed in the complex"
    if region == "support":
        return "buried beneath the interface, supporting the binding surface from underneath"
    return f"region {region}, with {n_across} contact(s) across the interface"


def critical_warning(has_disulfide: bool, wt_resname: str, substitution: Any) -> str | None:
    """Flag the cases where binding-only reasoning gives the wrong answer."""
    if has_disulfide and substitution is not None and wt_resname == "CYS":
        return (
            "this cysteine forms a disulfide. Replacing it breaks a covalent crosslink, "
            "which can destabilise the fold globally rather than only perturbing the "
            "interface, so binding-only reasoning will underestimate the effect"
        )
    if substitution is not None and substitution.wt_aa == "P":
        return "proline removal changes backbone flexibility, not only side-chain contacts"
    if substitution is not None and substitution.mut_aa == "P":
        return "proline substitution constrains the backbone and may distort the local fold"
    return None
