"""Residue-residue proximity and geometric contact typing.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Contact types are assigned from heavy-atom distances only.  The SKEMPI
structures carry no hydrogens, so hydrogen bonds cannot be checked for
donor-acceptor geometry; the criterion is a distance criterion and the
serialized records say so via the ``contact_type`` vocabulary documented in
``docs/leakage-protocol.md``.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.spatial import cKDTree

from ..config import FeatureConfig
from ..constants import (
    ANION_ATOMS,
    AROMATIC_RING_ATOMS,
    CATION_ATOMS,
    DISULFIDE_ATOM,
    HBOND_ATOMS,
    HYDROPHOBIC_RESIDUES,
    METAL_COORDINATING_ATOMS,
)
from .pdb_io import MetalSite, Residue, StructureModel

__all__ = [
    "CONTACT_TYPES",
    "ContactIndex",
    "NeighborContact",
    "build_contact_index",
    "classify_contact",
]

# Priority order, strongest and most specific first.  A disulfide is a
# covalent crosslink and must win: before this ordering existed, an S-S bond at
# 2.03 A satisfied the 3.5 A hydrogen-bond criterion and was reported as a
# hydrogen bond, which is not merely imprecise -- mutating a cysteine that
# forms a crosslink is a different physical event from mutating a free one, and
# an agent reading "hydrogen_bond" has no way to tell.
#
# "other_contact" means a heavy-atom pair inside contact_atom_cutoff that
# matched none of the chemical criteria; "no_contact" means the residue is a
# spatial neighbour with no heavy-atom pair inside that cutoff.
CONTACT_TYPES: tuple[str, ...] = (
    "disulfide",
    "metal_coordination",
    "salt_bridge",
    "pi_stacking",
    "hydrogen_bond",
    "hydrophobic",
    "other_contact",
    "no_contact",
)


@dataclass(frozen=True)
class NeighborContact:
    """Proximity of one residue to an anchor residue."""

    residue_index: int
    min_heavy_distance: float
    ca_distance: float | None
    n_atom_contacts: int
    contact_type: str
    sequence_offset: int | None


@dataclass(frozen=True)
class ContactIndex:
    """Atom-level spatial index over one structure."""

    model: StructureModel
    tree: cKDTree
    atom_owner: np.ndarray
    atom_coords: np.ndarray

    @property
    def metals(self) -> tuple[MetalSite, ...]:
        return self.model.metals

    def neighbors_of(self, anchor_index: int, cfg: FeatureConfig) -> list[NeighborContact]:
        """All residues with any heavy atom within ``neighbor_max_distance``."""
        anchor = self.model.residues[anchor_index]
        found = self.tree.query_ball_point(anchor.coords, cfg.neighbor_max_distance)
        candidate_atoms = sorted({j for hits in found for j in hits})
        if not candidate_atoms:
            return []
        atom_idx = np.asarray(candidate_atoms, dtype=np.int64)
        owners = self.atom_owner[atom_idx]
        keep = owners != anchor_index
        if cfg.exclude_sequence_adjacent:
            # Residues covalently bonded to the anchor sit at ~1.3 A and would
            # take the nearest slots for every anchor without carrying
            # interface information: they are already implied by the sequence.
            for position, residue_index in enumerate(owners.tolist()):
                offset = self.model.sequence_offset(anchor_index, residue_index)
                if offset is not None and abs(offset) <= cfg.sequence_adjacent_window:
                    keep[position] = False
        atom_idx, owners = atom_idx[keep], owners[keep]
        if atom_idx.size == 0:
            return []

        deltas = anchor.coords[:, None, :] - self.atom_coords[atom_idx][None, :, :]
        distances = np.sqrt((deltas * deltas).sum(axis=2))  # (anchor_atoms, candidates)
        per_atom_min = distances.min(axis=0)
        close = distances < cfg.contact_atom_cutoff

        out: list[NeighborContact] = []
        for residue_index in sorted(set(owners.tolist())):
            mask = owners == residue_index
            min_distance = float(per_atom_min[mask].min())
            if min_distance > cfg.neighbor_max_distance:
                continue
            other = self.model.residues[residue_index]
            out.append(
                NeighborContact(
                    residue_index=residue_index,
                    min_heavy_distance=min_distance,
                    ca_distance=_ca_distance(anchor, other),
                    n_atom_contacts=int(np.count_nonzero(close[:, mask])),
                    contact_type=classify_contact(
                        anchor, other, cfg, self.model.metals, self.model.ssbonds
                    ),
                    sequence_offset=self.model.sequence_offset(anchor_index, residue_index),
                )
            )
        return out


def _ca_distance(a: Residue, b: Residue) -> float | None:
    """CA-CA distance, or None when either residue has no CA atom.

    26 residues in the bundled structures are backbone fragments with no CA.
    Returning None rather than NaN keeps the value representable identically in
    all four serializations.
    """
    ca_a, ca_b = a.atom("CA"), b.atom("CA")
    if ca_a is None or ca_b is None:
        return None
    return float(np.linalg.norm(ca_a - ca_b))


def _atom_subset(residue: Residue, names: frozenset[str]) -> np.ndarray:
    mask = np.array([name in names for name in residue.atom_names], dtype=bool)
    return residue.coords[mask]


def _min_pair_distance(left: np.ndarray, right: np.ndarray) -> float:
    if left.size == 0 or right.size == 0:
        return float("inf")
    deltas = left[:, None, :] - right[None, :, :]
    return float(np.sqrt((deltas * deltas).sum(axis=2)).min())


def _ring_plane(residue: Residue) -> tuple[np.ndarray, np.ndarray] | None:
    """Return (centroid, unit normal) of an aromatic side-chain ring, else None."""
    names = AROMATIC_RING_ATOMS.get(residue.resname)
    if names is None:
        return None
    points = np.array(
        [residue.coords[residue.atom_names.index(n)] for n in names if n in residue.atom_names],
        dtype=np.float64,
    )
    if points.shape[0] < 3:
        return None
    centroid = points.mean(axis=0)
    # Best-fit plane normal: the least-significant right singular vector.
    _, _, vectors = np.linalg.svd(points - centroid)
    return centroid, vectors[2]


def _is_disulfide(
    a: Residue,
    b: Residue,
    cfg: FeatureConfig,
    ssbonds: frozenset[tuple[tuple[str, str], tuple[str, str]]],
) -> bool:
    """A declared SSBOND wins; otherwise infer from the SG-SG distance."""
    if tuple(sorted([a.key, b.key])) in ssbonds:
        return True
    if a.resname != "CYS" or b.resname != "CYS":
        return False
    sg_a, sg_b = a.atom(DISULFIDE_ATOM), b.atom(DISULFIDE_ATOM)
    if sg_a is None or sg_b is None:
        return False
    return float(np.linalg.norm(sg_a - sg_b)) <= cfg.disulfide_cutoff


def _shared_metal(
    a: Residue, b: Residue, cfg: FeatureConfig, metals: tuple[MetalSite, ...]
) -> bool:
    """True when both residues complete the same metal's coordination shell."""
    if not metals:
        return False
    left = _atom_subset(a, METAL_COORDINATING_ATOMS)
    right = _atom_subset(b, METAL_COORDINATING_ATOMS)
    if left.size == 0 or right.size == 0:
        return False
    for metal in metals:
        near_a = np.sqrt(((left - metal.coord) ** 2).sum(axis=1)).min()
        near_b = np.sqrt(((right - metal.coord) ** 2).sum(axis=1)).min()
        if near_a <= cfg.metal_coordination_cutoff and near_b <= cfg.metal_coordination_cutoff:
            return True
    return False


def _is_pi_stacking(a: Residue, b: Residue, cfg: FeatureConfig) -> bool:
    """Ring centroids close, and the planes either face-to-face or edge-to-face."""
    plane_a, plane_b = _ring_plane(a), _ring_plane(b)
    if plane_a is None or plane_b is None:
        return False
    centroid_a, normal_a = plane_a
    centroid_b, normal_b = plane_b
    if float(np.linalg.norm(centroid_a - centroid_b)) > cfg.pi_stacking_centroid_cutoff:
        return False
    cosine = abs(float(np.dot(normal_a, normal_b)))
    angle = float(np.degrees(np.arccos(np.clip(cosine, -1.0, 1.0))))
    return angle <= cfg.pi_stacking_parallel_angle or angle >= cfg.pi_stacking_tshaped_angle


def classify_contact(
    a: Residue,
    b: Residue,
    cfg: FeatureConfig,
    metals: tuple[MetalSite, ...] = (),
    ssbonds: frozenset[tuple[tuple[str, str], tuple[str, str]]] = frozenset(),
) -> str:
    """Assign a contact type by the priority in :data:`CONTACT_TYPES`.

    The returned value is always one of :data:`CONTACT_TYPES`; a test pins that,
    so the documented vocabulary cannot drift away from what is emitted.
    """
    if _is_disulfide(a, b, cfg, ssbonds):
        return "disulfide"

    if _shared_metal(a, b, cfg, metals):
        return "metal_coordination"

    for anion_table, cation_table in ((ANION_ATOMS, CATION_ATOMS), (CATION_ATOMS, ANION_ATOMS)):
        if a.resname in anion_table and b.resname in cation_table:
            distance = _min_pair_distance(
                _atom_subset(a, anion_table[a.resname]), _atom_subset(b, cation_table[b.resname])
            )
            if distance <= cfg.salt_bridge_cutoff:
                return "salt_bridge"

    if _is_pi_stacking(a, b, cfg):
        return "pi_stacking"

    # The lower bound matters: without it any covalently bonded heavy-atom pair
    # inside 3.5 A -- an S-S bond at 2.03 A, for instance -- passes as a
    # hydrogen bond, which no real hydrogen bond ever is at that distance.
    hbond = _min_pair_distance(_atom_subset(a, HBOND_ATOMS), _atom_subset(b, HBOND_ATOMS))
    if cfg.hbond_min_distance <= hbond <= cfg.hbond_cutoff:
        return "hydrogen_bond"

    if a.resname in HYDROPHOBIC_RESIDUES and b.resname in HYDROPHOBIC_RESIDUES:
        carbons = frozenset({n for n in a.atom_names if n.startswith("C")})
        other_carbons = frozenset({n for n in b.atom_names if n.startswith("C")})
        distance = _min_pair_distance(_atom_subset(a, carbons), _atom_subset(b, other_carbons))
        if distance <= cfg.hydrophobic_cutoff:
            return "hydrophobic"

    if _min_pair_distance(a.coords, b.coords) <= cfg.contact_atom_cutoff:
        return "other_contact"
    return "no_contact"


def build_contact_index(model: StructureModel) -> ContactIndex:
    """Build the atom-level KD-tree used for every anchor in one structure."""
    coords = np.concatenate([res.coords for res in model.residues], axis=0)
    owner = np.concatenate(
        [np.full(len(res.atom_names), i, dtype=np.int64) for i, res in enumerate(model.residues)]
    )
    return ContactIndex(model=model, tree=cKDTree(coords), atom_owner=owner, atom_coords=coords)
