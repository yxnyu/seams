"""Declared field schema for the canonical interface record.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The schema is the contract that makes the format comparison fair.  Every
serializer renders exactly these fields from the canonical dict, and every
parser coerces text back through the same declarations, so round-trip equality
is checked against a typed structure instead of against a string.

Types
-----
``str``   non-empty string, rendered verbatim
``int``   integer
``float`` float, already rounded by the extractor to ``float_precision``
``bool``  rendered as ``true`` / ``false`` in every format
A trailing ``?`` marks a nullable field, rendered as ``null`` (markdown-kv,
YAML, JSON) or as an empty cell (flat table).
"""

from __future__ import annotations

from typing import Any, Final

__all__ = [
    "ANCHOR_FIELDS",
    "CARD_CONTACT_FIELDS",
    "CARD_MUTATION_FIELDS",
    "CARD_OVERVIEW_FIELDS",
    "CARD_PROVENANCE_FIELDS",
    "CARD_QUERY_SITE_FIELDS",
    "BLOCK_ORDER",
    "NEIGHBOR_FIELDS",
    "SAMPLE_FIELDS",
    "SEQUENCE_ONLY_FIELDS",
    "SUMMARY_FIELDS",
    "coerce",
    "field_type",
    "render_scalar",
]

SAMPLE_FIELDS: Final[dict[str, str]] = {
    "sample_id": "str",
    "complex_id": "str",
    "pdb_id": "str",
    "group1_chains": "str",
    "group2_chains": "str",
    "query_wt_aa": "str?",
    "query_chain": "str",
    "query_resnum": "str",
    "query_mut_aa": "str?",
    "residue_numbering": "str",
    "distance_units": "str",
    "distance_bin": "float",
    "n_anchors": "int",
    "n_neighbor_records": "int",
    "n_records": "int",
}

# The eight aggregate scalars.  This block alone is the Agent Rosetta control
# arm ("Pose objects impractical as raw context" -> 6-8 aggregate scalars).
# The first five describe the interface and the query position and are
# task-agnostic; the last three describe the substitution and are null when the
# task asks about a position instead.  The field set never changes, so the
# format-equivalence contract is unaffected by which task produced the sample.
SUMMARY_FIELDS: Final[dict[str, str]] = {
    "interface_area_a2": "float",
    "n_interface_residues": "int",
    "query_delta_sasa_a2": "float",
    "query_rel_sasa_complex": "float",
    "query_n_interface_contacts": "int",
    # Null for a task that asks about a position rather than a substitution.
    "query_hydrophobicity_delta": "float?",
    "query_volume_delta_a3": "float?",
    "query_charge_delta": "int?",
}

ANCHOR_FIELDS: Final[dict[str, str]] = {
    "anchor_id": "int",
    "residue": "str",
    "aa1": "str",
    "chain": "str",
    "resnum": "str",
    "side": "str",
    "is_query_site": "bool",
    "selection_rank": "int",
    "delta_sasa_a2": "float",
    "rel_sasa_complex": "float",
    "rel_sasa_unbound": "float",
    "burial_fraction": "float",
    "n_interface_contacts": "int",
    "n_partner_neighbors": "int",
}

NEIGHBOR_FIELDS: Final[dict[str, str]] = {
    "anchor_id": "int",
    "rank": "int",
    "residue": "str",
    "aa1": "str",
    "chain": "str",
    "resnum": "str",
    "side": "str",
    "min_heavy_distance_a": "float",
    # Nullable: 26 residues in the SKEMPI bundle have no CA atom.  A NaN here
    # would render four different ways ("nan", ".nan", "NaN") and make the
    # nested-JSON arm invalid JSON, so the absence is explicit.
    "ca_distance_a": "float?",
    "orientation_deg": "float?",
    "pseudo_dihedral_deg": "float?",
    "n_atom_contacts": "int",
    "contact_type": "str",
    "delta_sasa_a2": "float",
    "rel_sasa_complex": "float",
}

SEQUENCE_ONLY_FIELDS: Final[dict[str, str]] = {
    "sample_id": "str",
    "complex_id": "str",
    "pdb_id": "str",
    "group1_chains": "str",
    "group2_chains": "str",
    "query_wt_aa": "str?",
    "query_chain": "str",
    "query_resnum": "str",
    "query_mut_aa": "str?",
    "chain_sequences": "str",
}

BLOCK_ORDER: Final[tuple[str, ...]] = ("sample", "interface_summary", "anchors")

_NULL_TOKEN: Final[str] = "null"


def field_type(block: str, name: str) -> str:
    """Return the declared type string for ``block.name``.

    Raises:
        KeyError: if the field is not declared, which is the intended failure
            mode: an undeclared field must never reach a serializer.
    """
    table = {
        "sample": SAMPLE_FIELDS,
        "interface_summary": SUMMARY_FIELDS,
        "anchor": ANCHOR_FIELDS,
        "neighbor": NEIGHBOR_FIELDS,
        "sequence_only": SEQUENCE_ONLY_FIELDS,
        "overview": CARD_OVERVIEW_FIELDS,
        "query_site": CARD_QUERY_SITE_FIELDS,
        "mutation_effect": CARD_MUTATION_FIELDS,
        "contacts": CARD_CONTACT_FIELDS,
        "provenance": CARD_PROVENANCE_FIELDS,
    }[block]
    return table[name]


def render_scalar(value: Any) -> str:
    """Render one scalar the same way in every text format."""
    if value is None:
        return _NULL_TOKEN
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def coerce(raw: str, declared: str) -> Any:
    """Parse one rendered scalar back to its declared type."""
    nullable = declared.endswith("?")
    base = declared[:-1] if nullable else declared
    text = raw.strip()
    if nullable and text in {"", _NULL_TOKEN}:
        return None
    if base == "str":
        return text
    if base == "int":
        return int(text)
    if base == "float":
        return float(text)
    if base == "bool":
        if text not in {"true", "false"}:
            raise ValueError(f"not a boolean literal: {raw!r}")
        return text == "true"
    raise ValueError(f"unknown declared type: {declared!r}")


# --------------------------------------------------------------------------
# Interface-card fields.
#
# The vocabulary is deliberately the vocabulary of the structural-biology
# literature -- region, buried, crosslink, across the interface -- and not raw
# geometry.  A frozen model has read tens of thousands of papers containing
# "rim residue" and "a buried salt bridge anchors the interface core"; it has
# read none containing ``pseudo_dihedral_deg: -10.0``, has no idea what the
# convention or the zero point is, and cannot be expected to turn one into the
# other.  PROTEAN measures that failure directly: spatial-relation planning
# fails about 60 % of the time and multi-constraint coordination 76-92 %.
#
# So every judgement that needs geometry is made here, in code, against
# published thresholds, and the card states the conclusion.
# --------------------------------------------------------------------------

CARD_OVERVIEW_FIELDS: Final[dict[str, str]] = {
    "sample_id": "str",
    "pdb_id": "str",
    "complex_id": "str",
    "partner_1": "str",
    "partner_2": "str",
    "interface_area_a2": "float",
    "n_interface_residues": "int",
    "interface_size": "str",
    "interface_character": "str",
}

CARD_QUERY_SITE_FIELDS: Final[dict[str, str]] = {
    "site": "str",
    "substitution": "str",
    "region": "str",
    "percent_exposed_unbound": "float",
    "percent_exposed_in_complex": "float",
    "percent_buried_on_binding": "float",
    "buried_area_a2": "float",
    "share_of_interface_percent": "float",
    "n_contacts_total": "int",
    "n_contacts_across_interface": "int",
    "n_contacts_within_own_chain": "int",
    "local_packing": "str",
    "site_note": "str",
}

CARD_MUTATION_FIELDS: Final[dict[str, str]] = {
    "volume_change_a3": "float?",
    "hydrophobicity_change": "float?",
    "charge_change": "int?",
    "n_contacts_lost": "int",
    "n_contacts_weakened": "int",
    "n_contacts_kept": "int",
    "cavity_volume_a3": "float?",
    "cavity_environment": "str?",
    "critical_warning": "str?",
}

CARD_CONTACT_FIELDS: Final[dict[str, str]] = {
    "rank": "int",
    "partner_site": "str",
    "interaction": "str",
    # What the same pair classifies as once the side chain is truncated to the
    # replacement residue.  Stating it is the point: asking a model to diff two
    # lists of contacts is the multi-value comparison it is worst at.
    "interaction_after_mutation": "str?",
    "distance_a": "float",
    "n_atom_contacts": "int",
    "across_interface": "bool",
    "status": "str",
    "note": "str?",
}

CARD_PROVENANCE_FIELDS: Final[dict[str, str]] = {
    "sasa_method": "str",
    "probe_radius_a": "float",
    "distance_binning": "str",
    "mutation_model": "str",
    "numbering": "str",
    "contact_typing_confidence": "str",
    "burial_confidence": "str",
    "disulfide_evidence": "str",
    "missing_heavy_atoms_near_site": "int",
}
