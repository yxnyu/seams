"""Label-free interface feature extraction for one complex.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Anchor selection uses one criterion: the change in solvent-accessible surface
area between the bound and unbound states of the same chains.  No measured
affinity, published hotspot annotation, or SKEMPI location label (COR / RIM /
SUP / SUR / INT) is read anywhere in this module.  That is what makes the
resulting prompts usable in a leakage-corrected evaluation; see
``docs/leakage-protocol.md``.

Features are cached per complex because the interface is a property of the
structure, not of the mutation: one complex serves every mutation measured on
it, and the cap on how many anchors are serialized is applied later, at
rendering time.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ..config import FeatureConfig
from ..logging_utils import get_logger
from .contacts import ContactIndex, NeighborContact, build_contact_index
from .pdb_io import StructureModel, read_pdb
from .sasa import relative_sasa, residue_sasa

__all__ = ["ComplexFeatures", "extract_complex_features"]

logger = get_logger(__name__)


@dataclass(frozen=True)
class ComplexFeatures:
    """Mutation-independent interface description of one SKEMPI complex."""

    complex_id: str
    pdb_id: str
    group1_chains: str
    group2_chains: str
    model: StructureModel
    contact_index: ContactIndex
    delta_sasa: np.ndarray
    rel_sasa_complex: np.ndarray
    rel_sasa_unbound: np.ndarray
    interface_contacts: np.ndarray
    interface_order: tuple[int, ...]
    interface_area_a2: float
    # Per-anchor neighbour lists, memoized across the mutations of one complex.
    # The interface is a property of the structure, so two mutations on the same
    # complex share almost every anchor; without this the KD-tree query reruns
    # for each of them.  Excluded from equality and repr: it is a cache, not
    # part of the value.
    _neighbor_cache: dict[tuple[int, FeatureConfig], list[NeighborContact]] = field(
        default_factory=dict, compare=False, repr=False
    )

    def side_of(self, residue_index: int) -> str:
        chain = self.model.residues[residue_index].chain
        return "group1" if chain in set(self.group1_chains) else "group2"

    def neighbors_of(self, residue_index: int, cfg: FeatureConfig) -> list[NeighborContact]:
        """K nearest neighbours in canonical order: distance, then chain, then resnum.

        Memoized per (anchor, config).  ``FeatureConfig`` is frozen, so it is a
        sound cache key: a different configuration gets a different entry.
        """
        key = (residue_index, cfg)
        cached = self._neighbor_cache.get(key)
        if cached is None:
            found = self.contact_index.neighbors_of(residue_index, cfg)
            found.sort(key=lambda n: (n.min_heavy_distance, *self._tiebreak(n.residue_index)))
            cached = found[: cfg.knn]
            self._neighbor_cache[key] = cached
        return list(cached)

    def _tiebreak(self, residue_index: int) -> tuple[str, int, str]:
        residue = self.model.residues[residue_index]
        try:
            numeric = int("".join(ch for ch in residue.resnum if ch.isdigit() or ch == "-"))
        except ValueError:
            numeric = 0
        return (residue.chain, numeric, residue.resnum)


def extract_complex_features(
    pdb_path: Path,
    complex_id: str,
    group1_chains: str,
    group2_chains: str,
    cfg: FeatureConfig,
) -> ComplexFeatures:
    """Compute burial and contact features for the two declared chain groups.

    Raises:
        ValueError: if either chain group is absent from the structure.
    """
    full = read_pdb(pdb_path)
    missing = [c for c in group1_chains + group2_chains if c not in full.chain_sequences]
    if missing:
        raise ValueError(f"{complex_id}: chains absent from structure: {''.join(missing)}")

    model = full.subset(group1_chains + group2_chains)
    residues = model.residues
    group1 = set(group1_chains)
    in_group1 = np.array([res.chain in group1 for res in residues], dtype=bool)

    bound = residue_sasa(residues, cfg.sasa_n_points, cfg.sasa_probe_radius)
    unbound = np.zeros_like(bound)
    for mask in (in_group1, ~in_group1):
        indices = np.flatnonzero(mask)
        if indices.size == 0:
            continue
        unbound[indices] = residue_sasa(
            [residues[i] for i in indices], cfg.sasa_n_points, cfg.sasa_probe_radius
        )

    delta = unbound - bound
    interface_mask = delta > cfg.anchor_min_delta_sasa
    interface_order = tuple(
        sorted(np.flatnonzero(interface_mask).tolist(), key=lambda i: (-delta[i], i))
    )

    index = build_contact_index(model)
    contacts = np.zeros(len(residues), dtype=np.int64)
    for i in np.flatnonzero(interface_mask).tolist():
        anchor_group1 = in_group1[i]
        contacts[i] = sum(
            1
            for n in index.neighbors_of(i, cfg)
            if n.contact_type != "no_contact" and in_group1[n.residue_index] != anchor_group1
        )

    features = ComplexFeatures(
        complex_id=complex_id,
        pdb_id=full.pdb_id,
        group1_chains=group1_chains,
        group2_chains=group2_chains,
        model=model,
        contact_index=index,
        delta_sasa=delta,
        rel_sasa_complex=relative_sasa(residues, bound),
        rel_sasa_unbound=relative_sasa(residues, unbound),
        interface_contacts=contacts,
        interface_order=interface_order,
        interface_area_a2=float(delta[interface_mask].sum() / 2.0),
    )
    logger.debug(
        "%s: %d residues, %d interface residues, BSA/2 = %.0f A^2",
        complex_id,
        len(residues),
        len(interface_order),
        features.interface_area_a2,
    )
    return features
