"""Per-residue solvent-accessible surface area (Shrake-Rupley).

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Implemented directly on numpy arrays so that SASA can be computed for an
arbitrary subset of residues (the complex, or one binding partner alone)
without rebuilding a parser-specific entity tree three times per structure.

Validated against ``Bio.PDB.SASA.ShrakeRupley`` in
``tests/test_sasa_matches_biopython.py``.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from scipy.spatial import cKDTree

from ..constants import MAX_ACC_TIEN
from .pdb_io import Residue

__all__ = ["relative_sasa", "residue_sasa", "sphere_points"]


def sphere_points(n_points: int) -> np.ndarray:
    """Golden-spiral quasi-uniform points on the unit sphere, shape (n, 3)."""
    if n_points < 1:
        raise ValueError(f"n_points must be positive, got {n_points}")
    golden = np.pi * (3.0 - np.sqrt(5.0))
    indices = np.arange(n_points, dtype=np.float64)
    z = 1.0 - (2.0 * indices + 1.0) / n_points
    radius = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    theta = golden * indices
    return np.column_stack((radius * np.cos(theta), radius * np.sin(theta), z))


def residue_sasa(
    residues: Sequence[Residue],
    n_points: int = 100,
    probe_radius: float = 1.40,
) -> np.ndarray:
    """Return per-residue SASA in A^2, aligned with ``residues``.

    Only the atoms of ``residues`` occlude each other, so passing one partner's
    residues yields that partner's unbound-state SASA.
    """
    if not residues:
        return np.zeros(0, dtype=np.float64)

    coords = np.concatenate([res.coords for res in residues], axis=0)
    radii = np.concatenate([res.radii for res in residues]) + probe_radius
    owner = np.concatenate(
        [np.full(len(res.atom_names), i, dtype=np.int64) for i, res in enumerate(residues)]
    )

    unit = sphere_points(n_points)
    tree = cKDTree(coords)
    max_reach = float(np.max(radii))
    atom_area = np.empty(coords.shape[0], dtype=np.float64)

    for i in range(coords.shape[0]):
        candidates = tree.query_ball_point(coords[i], radii[i] + max_reach)
        neighbors = [j for j in candidates if j != i]
        test = coords[i] + unit * radii[i]
        if neighbors:
            idx = np.asarray(neighbors, dtype=np.int64)
            deltas = test[:, None, :] - coords[idx][None, :, :]
            inside = (deltas * deltas).sum(axis=2) < (radii[idx] ** 2)[None, :]
            accessible = int(np.count_nonzero(~inside.any(axis=1)))
        else:
            accessible = n_points
        atom_area[i] = 4.0 * np.pi * radii[i] ** 2 * accessible / n_points

    totals = np.zeros(len(residues), dtype=np.float64)
    np.add.at(totals, owner, atom_area)
    return totals


def relative_sasa(residues: Sequence[Residue], absolute: np.ndarray) -> np.ndarray:
    """Normalize absolute SASA by the Tien et al. (2013) theoretical maximum."""
    reference = np.array([MAX_ACC_TIEN[res.resname] for res in residues], dtype=np.float64)
    return absolute / reference
