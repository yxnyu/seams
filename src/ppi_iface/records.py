"""Construction of the canonical interface record.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The canonical record is one plain nested dict of JSON-safe scalars.  It is the
single source of truth for the format comparison: every serializer renders this
dict and nothing else, and every parser must return it unchanged.  Floats are
rounded here, once, so that a text round-trip is exact rather than
approximately exact.

The record deliberately contains no measured quantity.  Targets live in a
separate file (``targets.tsv``) and are never rendered into a prompt.

This module is task-agnostic: it consumes a :class:`~ppi_iface.query.QuerySpec`
and a :class:`~ppi_iface.structure.interface.ComplexFeatures` and has no
dependency on which quantity is being predicted or on which database the
samples came from.  See the layering section of the README.
"""

from __future__ import annotations

from typing import Any

from .config import FeatureConfig
from .constants import KYTE_DOOLITTLE, RESIDUE_CHARGE, RESIDUE_VOLUME
from .query import QuerySpec
from .schema import (
    ANCHOR_FIELDS,
    NEIGHBOR_FIELDS,
    SAMPLE_FIELDS,
    SEQUENCE_ONLY_FIELDS,
    SUMMARY_FIELDS,
)
from .structure.geometry import bin_value, orientation_angle, pseudo_dihedral
from .structure.interface import ComplexFeatures

__all__ = ["build_canonical", "build_sequence_only", "select_anchors"]


def _round(value: float, cfg: FeatureConfig) -> float:
    return round(float(value), cfg.float_precision)


def select_anchors(
    query: QuerySpec, features: ComplexFeatures, max_anchors: int
) -> tuple[list[int], int | None]:
    """Return anchor residue indices and the index of the query site.

    The query site is always anchor 1: it is the position the question is about,
    supplied by the question itself, not inferred from any label.  The remaining
    anchors are interface residues ranked by buried surface area, which is a
    purely geometric criterion.  ``max_anchors == 0`` keeps the whole interface.
    """
    query_index = features.model.index.get((query.chain, query.resnum))
    chosen: list[int] = []
    if query_index is not None:
        chosen.append(query_index)
    for residue_index in features.interface_order:
        if residue_index == query_index:
            continue
        if max_anchors and len(chosen) >= max_anchors:
            break
        chosen.append(residue_index)
    return chosen, query_index


def _neighbor_record(
    anchor_index: int,
    anchor_id: int,
    neighbor: Any,
    rank: int,
    features: ComplexFeatures,
    cfg: FeatureConfig,
) -> dict[str, Any]:
    anchor = features.model.residues[anchor_index]
    other = features.model.residues[neighbor.residue_index]
    angle = orientation_angle(anchor, other)
    dihedral = pseudo_dihedral(anchor, other)
    record = {
        "anchor_id": anchor_id,
        "rank": rank,
        "residue": other.resname,
        "aa1": other.aa1,
        "chain": other.chain,
        "resnum": other.resnum,
        "side": "self"
        if features.side_of(neighbor.residue_index) == features.side_of(anchor_index)
        else "partner",
        "min_heavy_distance_a": _round(
            bin_value(neighbor.min_heavy_distance, cfg.distance_bin), cfg
        ),
        "ca_distance_a": None
        if neighbor.ca_distance is None
        else _round(bin_value(neighbor.ca_distance, cfg.distance_bin), cfg),
        "orientation_deg": None if angle is None else _round(bin_value(angle, cfg.angle_bin), cfg),
        "pseudo_dihedral_deg": (
            None if dihedral is None else _round(bin_value(dihedral, cfg.dihedral_bin), cfg)
        ),
        "n_atom_contacts": int(neighbor.n_atom_contacts),
        "contact_type": neighbor.contact_type,
        "delta_sasa_a2": _round(features.delta_sasa[neighbor.residue_index], cfg),
        "rel_sasa_complex": _round(features.rel_sasa_complex[neighbor.residue_index], cfg),
    }
    if set(record) != set(NEIGHBOR_FIELDS):
        raise KeyError(
            f"neighbour record fields drifted from schema: {set(record) ^ set(NEIGHBOR_FIELDS)}"
        )
    return record


def _anchor_record(
    residue_index: int,
    anchor_id: int,
    selection_rank: int,
    is_query: bool,
    features: ComplexFeatures,
    cfg: FeatureConfig,
) -> dict[str, Any]:
    residue = features.model.residues[residue_index]
    neighbors = features.neighbors_of(residue_index, cfg)
    record = {
        "anchor_id": anchor_id,
        "residue": residue.resname,
        "aa1": residue.aa1,
        "chain": residue.chain,
        "resnum": residue.resnum,
        "side": features.side_of(residue_index),
        "is_query_site": is_query,
        "selection_rank": selection_rank,
        "delta_sasa_a2": _round(features.delta_sasa[residue_index], cfg),
        "rel_sasa_complex": _round(features.rel_sasa_complex[residue_index], cfg),
        "rel_sasa_unbound": _round(features.rel_sasa_unbound[residue_index], cfg),
        "burial_fraction": _round(
            1.0
            - features.rel_sasa_complex[residue_index]
            / max(features.rel_sasa_unbound[residue_index], 1e-9),
            cfg,
        ),
        "n_interface_contacts": int(features.interface_contacts[residue_index]),
        "n_partner_neighbors": sum(
            1
            for n in neighbors
            if features.side_of(n.residue_index) != features.side_of(residue_index)
        ),
    }
    if set(record) != set(ANCHOR_FIELDS):
        raise KeyError(
            f"anchor record fields drifted from schema: {set(record) ^ set(ANCHOR_FIELDS)}"
        )
    record["neighbors"] = [
        _neighbor_record(residue_index, anchor_id, n, rank, features, cfg)
        for rank, n in enumerate(neighbors, start=1)
    ]
    return record


def _summary(
    query: QuerySpec, features: ComplexFeatures, query_index: int | None, cfg: FeatureConfig
) -> dict[str, Any]:
    """The eight aggregate scalars, also used alone as the Agent Rosetta arm.

    The three substitution deltas are null when the task asks about a position
    rather than a substitution; the field set is unchanged either way.
    """
    substitution = query.substitution
    record = {
        "interface_area_a2": _round(features.interface_area_a2, cfg),
        "n_interface_residues": len(features.interface_order),
        "query_delta_sasa_a2": 0.0
        if query_index is None
        else _round(features.delta_sasa[query_index], cfg),
        "query_rel_sasa_complex": (
            0.0 if query_index is None else _round(features.rel_sasa_complex[query_index], cfg)
        ),
        "query_n_interface_contacts": (
            0 if query_index is None else int(features.interface_contacts[query_index])
        ),
        "query_hydrophobicity_delta": None
        if substitution is None
        else _round(
            KYTE_DOOLITTLE[substitution.mut_aa] - KYTE_DOOLITTLE[substitution.wt_aa], cfg
        ),
        "query_volume_delta_a3": None
        if substitution is None
        else _round(
            RESIDUE_VOLUME[substitution.mut_aa] - RESIDUE_VOLUME[substitution.wt_aa], cfg
        ),
        "query_charge_delta": None
        if substitution is None
        else RESIDUE_CHARGE.get(substitution.mut_aa, 0)
        - RESIDUE_CHARGE.get(substitution.wt_aa, 0),
    }
    if set(record) != set(SUMMARY_FIELDS):
        raise KeyError(f"summary fields drifted from schema: {set(record) ^ set(SUMMARY_FIELDS)}")
    return record


def build_canonical(
    query: QuerySpec, features: ComplexFeatures, cfg: FeatureConfig, max_anchors: int
) -> dict[str, Any]:
    """Assemble the canonical record for one (complex, mutation) sample.

    Raises:
        KeyError: if any produced field is absent from the declared schema,
            which would silently break the format-equivalence guarantee.
    """
    anchor_indices, query_index = select_anchors(query, features, max_anchors)
    anchors = [
        _anchor_record(
            residue_index=residue_index,
            anchor_id=anchor_id,
            selection_rank=0 if residue_index == query_index else rank,
            is_query=residue_index == query_index,
            features=features,
            cfg=cfg,
        )
        for anchor_id, (rank, residue_index) in enumerate(
            ((i, idx) for i, idx in enumerate(anchor_indices)), start=1
        )
    ]
    n_anchors = len(anchors)
    n_neighbors = sum(len(a["neighbors"]) for a in anchors)
    sample = {
        "sample_id": query.sample_id,
        "complex_id": query.complex_id,
        "pdb_id": query.pdb_id,
        "group1_chains": query.group1_chains,
        "group2_chains": query.group2_chains,
        "query_wt_aa": query.wt_aa,
        "query_chain": query.chain,
        "query_resnum": query.resnum,
        "query_mut_aa": query.mut_aa,
        "residue_numbering": query.numbering,
        "distance_units": "angstrom",
        "distance_bin": cfg.distance_bin,
        "n_anchors": n_anchors,
        "n_neighbor_records": n_neighbors,
        "n_records": n_anchors + n_neighbors,
    }
    if set(sample) != set(SAMPLE_FIELDS):
        raise KeyError(f"sample fields drifted from schema: {set(sample) ^ set(SAMPLE_FIELDS)}")
    return {
        "sample": sample,
        "interface_summary": _summary(query, features, query_index, cfg),
        "anchors": anchors,
    }


def build_sequence_only(query: QuerySpec, features: ComplexFeatures) -> dict[str, Any]:
    """The contamination-floor arm: identifiers, sequences, mutation, no geometry."""
    sequences = ";".join(
        f"{chain}:{features.model.chain_sequences[chain]}"
        for chain in sorted(features.model.chain_sequences)
    )
    record = {
        "sample_id": query.sample_id,
        "complex_id": query.complex_id,
        "pdb_id": query.pdb_id,
        "group1_chains": query.group1_chains,
        "group2_chains": query.group2_chains,
        "query_wt_aa": query.wt_aa,
        "query_chain": query.chain,
        "query_resnum": query.resnum,
        "query_mut_aa": query.mut_aa,
        "chain_sequences": sequences,
    }
    if set(record) != set(SEQUENCE_ONLY_FIELDS):
        raise KeyError(f"sequence-only fields drifted: {set(record) ^ set(SEQUENCE_ONLY_FIELDS)}")
    return {"sequence_only": record}
