"""Rotation- and translation-invariant geometric descriptors.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

No raw coordinate ever reaches a serialized record.  Every quantity exported
here is invariant under rigid-body motion of the whole complex: distances,
an orientation angle and a pseudo-dihedral.
"""

from __future__ import annotations

import numpy as np

from .pdb_io import Residue

__all__ = ["bin_value", "orientation_angle", "pseudo_dihedral", "virtual_cb"]

# trRosetta / AlphaFold virtual-CB construction coefficients.
_CB_A: float = -0.58273431
_CB_B: float = 0.56802827
_CB_C: float = -0.54067466


def virtual_cb(residue: Residue) -> np.ndarray | None:
    """Return CB, constructing an ideal one for glycine from N, CA and C."""
    real = residue.atom("CB")
    if real is not None:
        return real
    n = residue.atom("N")
    ca = residue.atom("CA")
    c = residue.atom("C")
    if n is None or ca is None or c is None:
        return None
    b = ca - n
    d = c - ca
    a = np.cross(b, d)
    return _CB_A * a + _CB_B * b + _CB_C * d + ca


def bin_value(value: float, width: float) -> float:
    """Snap ``value`` to the centre-free lower edge of a ``width``-wide bin."""
    if width <= 0.0:
        raise ValueError(f"bin width must be positive, got {width}")
    return float(np.floor(value / width) * width)


def orientation_angle(anchor: Residue, neighbor: Residue) -> float | None:
    """Angle in degrees between the anchor's CA->CB vector and CA->neighbour CA.

    Captures whether the neighbour sits on the side-chain face of the anchor or
    behind its backbone, without revealing any absolute frame.
    """
    ca = anchor.atom("CA")
    cb = virtual_cb(anchor)
    target = neighbor.atom("CA")
    if ca is None or cb is None or target is None:
        return None
    u = cb - ca
    v = target - ca
    norms = float(np.linalg.norm(u) * np.linalg.norm(v))
    if norms == 0.0:
        return None
    cosine = float(np.dot(u, v)) / norms
    return float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))


def pseudo_dihedral(anchor: Residue, neighbor: Residue) -> float | None:
    """Dihedral CB(anchor)-CA(anchor)-CA(neighbour)-CB(neighbour), in degrees.

    Distinguishes side chains that point towards each other from side chains
    that point the same way, which a distance alone cannot express.
    """
    points = [
        virtual_cb(anchor),
        anchor.atom("CA"),
        neighbor.atom("CA"),
        virtual_cb(neighbor),
    ]
    if any(p is None for p in points):
        return None
    p0, p1, p2, p3 = (np.asarray(p, dtype=np.float64) for p in points)
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    norm = float(np.linalg.norm(b1))
    if norm == 0.0:
        return None
    b1 = b1 / norm
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = float(np.dot(v, w))
    y = float(np.dot(np.cross(b1, v), w))
    return float(np.degrees(np.arctan2(y, x)))
