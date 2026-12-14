"""Geometry-scrambling control arm.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Every neighbour record keeps its residue identity, chain, residue number, side
and burial.  The geometric and contact fields -- distances, orientation,
pseudo-dihedral, atom-contact count, contact type -- are moved as one bundle to
a different neighbour record, drawn without replacement from the same sample.
Each anchor's list is then re-sorted by its new distance and re-ranked, so the
text stays locally self-consistent and the token multiset is unchanged.

What survives is the surface form; what is destroyed is the association between
residue identity and geometry.  An agent that scores the same here was not
reading the geometry.

A plain shuffle is not a derangement: some records keep their own bundle, and
with distances binned to 0.5 A many bundles are value-identical anyway, so the
arm would silently retain a slice of true geometry.  After shuffling, every
record that still holds its original bundle is swapped with one that does not,
where such a swap exists.  What remains after that is irreducible -- a bundle
whose value occurs nowhere else cannot be moved to a different value -- and
:func:`residual_true_pairings` measures it so the control's floor is a reported
number rather than an assumption.
"""

from __future__ import annotations

import random
from typing import Any

from .base import register_control

__all__ = ["DistanceShuffledControl", "SCRAMBLED_FIELDS", "residual_true_pairings"]

SCRAMBLED_FIELDS: tuple[str, ...] = (
    "min_heavy_distance_a",
    "ca_distance_a",
    "orientation_deg",
    "pseudo_dihedral_deg",
    "n_atom_contacts",
    "contact_type",
)


class DistanceShuffledControl:
    """Permute geometry bundles across the sample's neighbour records."""

    name = "distance_shuffled"
    question = "Is the agent reading the geometry, or only the residue identities?"
    renders_all_formats = True

    def build(self, canonical: dict[str, Any], seed: int) -> dict[str, Any]:
        bundles = _bundles_of(canonical)
        rng = random.Random(f"{canonical['sample']['sample_id']}:{seed}")
        original = _bundles_of(canonical)
        rng.shuffle(bundles)
        _break_fixed_points(bundles, original)

        cursor = 0
        anchors: list[dict[str, Any]] = []
        for anchor in canonical["anchors"]:
            neighbors: list[dict[str, Any]] = []
            for neighbor in anchor["neighbors"]:
                neighbors.append({**neighbor, **bundles[cursor]})
                cursor += 1
            neighbors.sort(key=lambda n: (n["min_heavy_distance_a"], n["chain"], n["resnum"]))
            for rank, neighbor in enumerate(neighbors, start=1):
                neighbor["rank"] = rank
            anchors.append({**anchor, "neighbors": neighbors})

        return {
            "sample": dict(canonical["sample"]),
            "interface_summary": dict(canonical["interface_summary"]),
            "anchors": anchors,
        }


def _bundles_of(canonical: dict[str, Any]) -> list[dict[str, Any]]:
    return [
        {field: neighbor[field] for field in SCRAMBLED_FIELDS}
        for anchor in canonical["anchors"]
        for neighbor in anchor["neighbors"]
    ]


def _key(bundle: dict[str, Any]) -> tuple[Any, ...]:
    return tuple(bundle[field] for field in SCRAMBLED_FIELDS)


def _break_fixed_points(
    shuffled: list[dict[str, Any]], original: list[dict[str, Any]]
) -> None:
    """Swap away every record that kept its own bundle, where a swap exists.

    In place.  A record is a fixed point when the bundle it was dealt is
    value-identical to the one it started with, which a plain shuffle leaves in
    roughly one record in ten.
    """
    originals = [_key(b) for b in original]
    fixed = [i for i, b in enumerate(shuffled) if _key(b) == originals[i]]
    for i in fixed:
        if _key(shuffled[i]) != originals[i]:
            continue  # already resolved by an earlier swap
        for j in range(len(shuffled)):
            if j == i:
                continue
            # the swap must not create a new fixed point at j
            if _key(shuffled[i]) == originals[j] or _key(shuffled[j]) == originals[i]:
                continue
            shuffled[i], shuffled[j] = shuffled[j], shuffled[i]
            break


def residual_true_pairings(
    canonical: dict[str, Any], scrambled: dict[str, Any]
) -> tuple[int, int]:
    """Return (records keeping their true geometry, total records).

    The first number is the arm's floor: geometry the control could not move
    because its value occurs nowhere else in the sample.
    """
    before = {}
    for anchor in canonical["anchors"]:
        for neighbor in anchor["neighbors"]:
            before[(anchor["anchor_id"], neighbor["chain"], neighbor["resnum"])] = _key(neighbor)
    kept = total = 0
    for anchor in scrambled["anchors"]:
        for neighbor in anchor["neighbors"]:
            total += 1
            key = (anchor["anchor_id"], neighbor["chain"], neighbor["resnum"])
            if key in before and before[key] == _key(neighbor):
                kept += 1
    return kept, total


register_control(DistanceShuffledControl())
