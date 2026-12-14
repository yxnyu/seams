"""Interface Card: per-residue but pre-interpreted.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

The design rule, from ``docs/interface-card-spec.md``: do the judgements a
frozen model is bad at in code, and leave it the ones it is good at.

* Bad at: turning numbers into geometric relations, comparing dozens of values
  at once, deciding whether 70 degrees is good packing.  PROTEAN quantifies it
  -- spatial-relation planning fails about 60 % of the time, multi-constraint
  coordination 76-92 %.
* Good at: reading a named chemical role, weighing a handful of labelled
  trade-offs, recognising a pattern it has read about, explaining itself.

So the card classifies instead of measuring, truncates instead of dumping,
precomputes the mutation difference instead of asking for a diff, and drops any
field a model has no feel for.  It sits between the eight aggregate scalars
(Agent Rosetta's choice) and the full geometry dump, which is the rung the
granularity axis was missing.

The card is a *granularity*, not a format: it renders through all four
serializers like every other record schema.
"""

from __future__ import annotations

from typing import Any

from .card_judgements import (
    cavity_volume,
    critical_warning,
    interface_character,
    local_packing,
    site_note,
)
from .config import FeatureConfig
from .constants import (
    BACKBONE_ATOMS,
    KYTE_DOOLITTLE,
    RESIDUE_CHARGE,
    RESIDUE_VOLUME,
    SIDE_CHAIN_ATOMS,
)
from .query import QuerySpec
from .record_schema import SchemaFactory
from .schema import (
    CARD_CONTACT_FIELDS,
    CARD_MUTATION_FIELDS,
    CARD_OVERVIEW_FIELDS,
    CARD_PROVENANCE_FIELDS,
    CARD_QUERY_SITE_FIELDS,
)
from .structure.contacts import classify_contact
from .structure.interface import ComplexFeatures
from .structure.pdb_io import Residue
from .structure.regions import LEVY_RASA_THRESHOLD, classify_region

__all__ = ["CARD_SCHEMA_NAME", "build_interface_card"]

CARD_SCHEMA_NAME = "interface_card"

_MAX_CARD_CONTACTS = 8
_MAX_PERTURBED_NEIGHBORS = 3


def _percent(value: float) -> float:
    return round(100.0 * float(value), 1)


def _site_label(chain: str, resname: str, resnum: str) -> str:
    return f"{chain}:{resname}{resnum}"


def _truncated_view(residue: Residue, mutant_resname: str) -> Residue:
    """The query residue as the replacement leaves it: shared atoms only.

    This is the truncation approximation -- the replacement's own side chain is
    not rebuilt or repacked, so atoms it would add are absent.  For a
    substitution to alanine, which is every alanine-scanning measurement and
    most of SKEMPI, truncation is exactly what happens.  For a substitution to
    a larger residue it under-reports what the mutant could gain, and the card
    says so in its provenance.
    """
    surviving = frozenset(SIDE_CHAIN_ATOMS.get(mutant_resname, ())) | BACKBONE_ATOMS
    keep = [i for i, name in enumerate(residue.atom_names) if name in surviving]
    return Residue(
        chain=residue.chain,
        resnum=residue.resnum,
        resname=mutant_resname,
        atom_names=tuple(residue.atom_names[i] for i in keep),
        coords=residue.coords[keep],
        radii=residue.radii[keep],
    )


def _contact_after(
    features: ComplexFeatures,
    index: int,
    other_index: int,
    mutant_resname: str,
    cfg: FeatureConfig,
) -> str:
    """Re-classify the pair with the side chain truncated to the replacement.

    Re-running the classifier is what makes the diff trustworthy: the "after"
    value comes from the same code path as the "before" value, so the two
    cannot disagree about what counts as a salt bridge.
    """
    mutant = _truncated_view(features.model.residues[index], mutant_resname)
    other = features.model.residues[other_index]
    return classify_contact(mutant, other, cfg, features.model.metals, features.model.ssbonds)


def build_interface_card(
    query: QuerySpec, features: ComplexFeatures, cfg: FeatureConfig
) -> dict[str, Any]:
    """Build the interface card for one sample.

    Raises:
        ValueError: if the query position is absent from the structure, which
            the dataset builder is supposed to have filtered out already.
        KeyError: if any produced field is absent from the declared schema.
    """
    index = features.model.index.get((query.chain, query.resnum))
    if index is None:
        raise ValueError(
            f"{query.sample_id}: position {query.chain}:{query.resnum} absent from {query.pdb_id}"
        )
    residue = features.model.residues[index]
    size, character = interface_character(features)
    rasa_unbound = float(features.rel_sasa_unbound[index])
    rasa_complex = float(features.rel_sasa_complex[index])
    buried = float(features.delta_sasa[index])
    own_side = features.side_of(index)

    # Counts come from every contacting residue, the table from the nearest
    # few.  Mixing the two would make "n_contacts_total" mean "total among the
    # eight nearest", which is not what the name says.
    all_contacting = [
        n
        for n in features.contact_index.neighbors_of(index, cfg)
        if n.contact_type != "no_contact"
    ]
    across = [n for n in all_contacting if features.side_of(n.residue_index) != own_side]
    contacting = [n for n in features.neighbors_of(index, cfg) if n.contact_type != "no_contact"]

    substitution = query.substitution

    contacts: list[dict[str, Any]] = []
    for rank, neighbor in enumerate(contacting[:_MAX_CARD_CONTACTS], start=1):
        other = features.model.residues[neighbor.residue_index]
        if substitution is None:
            after = None
            status = "present"
        else:
            after = _contact_after(
                features, index, neighbor.residue_index, _AA1_TO_AA3[substitution.mut_aa], cfg
            )
            if after == "no_contact":
                status = "lost"
            elif after != neighbor.contact_type:
                status = "weakened"
            else:
                status = "kept"
        note = None
        if neighbor.contact_type == "disulfide":
            note = "covalent crosslink"
        elif neighbor.contact_type == "metal_coordination":
            note = "both residues coordinate the same metal ion"
        contacts.append(
            {
                "rank": rank,
                "partner_site": _site_label(other.chain, other.resname, other.resnum),
                "interaction": neighbor.contact_type,
                "interaction_after_mutation": after,
                "distance_a": round(float(neighbor.min_heavy_distance), 2),
                "n_atom_contacts": int(neighbor.n_atom_contacts),
                "across_interface": features.side_of(neighbor.residue_index) != own_side,
                "status": status,
                "note": note,
            }
        )

    perturbed = [
        features.model.residues[n.residue_index]
        for n in contacting[_MAX_CARD_CONTACTS : _MAX_CARD_CONTACTS + _MAX_PERTURBED_NEIGHBORS]
    ]
    for offset, other in enumerate(perturbed, start=len(contacts) + 1):
        contacts.append(
            {
                "rank": offset,
                "partner_site": _site_label(other.chain, other.resname, other.resnum),
                "interaction": "other_contact",
                "interaction_after_mutation": None,
                "distance_a": 0.0,
                "n_atom_contacts": 0,
                "across_interface": False,
                "status": "perturbed_neighbor",
                "note": "listed without geometry; use zoom() for detail",
            }
        )

    n_lost = sum(1 for c in contacts if c["status"] == "lost")
    n_weakened = sum(1 for c in contacts if c["status"] == "weakened")
    n_kept = sum(1 for c in contacts if c["status"] == "kept")
    has_disulfide = any(c["interaction"] == "disulfide" for c in contacts)

    overview = {
        "sample_id": query.sample_id,
        "pdb_id": query.pdb_id,
        "complex_id": query.complex_id,
        "partner_1": f"chain {query.group1_chains}",
        "partner_2": f"chain {query.group2_chains}",
        "interface_area_a2": round(features.interface_area_a2, 1),
        "n_interface_residues": len(features.interface_order),
        "interface_size": size,
        "interface_character": character,
    }
    mutant_resname = None if substitution is None else _AA1_TO_AA3[substitution.mut_aa]
    region = classify_region(rasa_unbound, rasa_complex)
    query_site = {
        "site": _site_label(residue.chain, residue.resname, residue.resnum),
        "substitution": (
            "none" if mutant_resname is None else f"{residue.resname}->{mutant_resname}"
        ),
        "region": region,
        "percent_exposed_unbound": _percent(rasa_unbound),
        "percent_exposed_in_complex": _percent(rasa_complex),
        "percent_buried_on_binding": _percent(
            (rasa_unbound - rasa_complex) / max(rasa_unbound, 1e-9)
        ),
        "buried_area_a2": round(buried, 1),
        "share_of_interface_percent": round(
            100.0 * buried / max(2.0 * features.interface_area_a2, 1e-9), 2
        ),
        "n_contacts_total": len(all_contacting),
        "n_contacts_across_interface": len(across),
        "n_contacts_within_own_chain": len(all_contacting) - len(across),
        "local_packing": local_packing(features, index, cfg),
        "site_note": site_note(len(across), region),
    }
    mutation_effect = {
        "volume_change_a3": None
        if substitution is None
        else round(RESIDUE_VOLUME[substitution.mut_aa] - RESIDUE_VOLUME[substitution.wt_aa], 1),
        "hydrophobicity_change": None
        if substitution is None
        else round(KYTE_DOOLITTLE[substitution.mut_aa] - KYTE_DOOLITTLE[substitution.wt_aa], 1),
        "charge_change": None
        if substitution is None
        else RESIDUE_CHARGE.get(substitution.mut_aa, 0) - RESIDUE_CHARGE.get(substitution.wt_aa, 0),
        "n_contacts_lost": n_lost,
        "n_contacts_weakened": n_weakened,
        "n_contacts_kept": n_kept,
        "cavity_volume_a3": cavity_volume(substitution),
        "cavity_environment": None
        if substitution is None or cavity_volume(substitution) is None
        else ("buried" if rasa_complex < LEVY_RASA_THRESHOLD else "solvent_exposed"),
        "critical_warning": critical_warning(has_disulfide, residue.resname, substitution),
    }
    provenance = {
        "sasa_method": "Shrake-Rupley, protein heavy atoms only",
        "probe_radius_a": cfg.sasa_probe_radius,
        "distance_binning": "none in this card; distances are exact to 0.01 A",
        "mutation_model": "side-chain truncation; the replacement is not repacked",
        "numbering": query.numbering,
        "contact_typing_confidence": "high",
        "burial_confidence": "high",
        "disulfide_evidence": (
            "not_applicable"
            if not has_disulfide
            else (
                "ssbond_record"
                if features.model.ssbonds
                else "INFERRED from SG-SG distance; source has no SSBOND records"
            )
        ),
        "missing_heavy_atoms_near_site": _missing_heavy_atoms(features, index, cfg),
    }

    built: dict[str, dict[str, Any]] = {
        "overview": overview,
        "query_site": query_site,
        "mutation_effect": mutation_effect,
        "provenance": provenance,
    }
    declared: dict[str, dict[str, str]] = {
        "overview": CARD_OVERVIEW_FIELDS,
        "query_site": CARD_QUERY_SITE_FIELDS,
        "mutation_effect": CARD_MUTATION_FIELDS,
        "provenance": CARD_PROVENANCE_FIELDS,
    }
    for block, fields in declared.items():
        produced = built[block]
        if set(produced) != set(fields):
            raise KeyError(f"card block {block} drifted from schema: {set(produced) ^ set(fields)}")
    for contact in contacts:
        if set(contact) != set(CARD_CONTACT_FIELDS):
            raise KeyError(f"card contact drifted: {set(contact) ^ set(CARD_CONTACT_FIELDS)}")

    record = {
        "overview": overview,
        "query_site": query_site,
        "mutation_effect": mutation_effect,
        "contacts": contacts,
        "provenance": provenance,
    }
    SchemaFactory(CARD_SCHEMA_NAME)  # fail fast if the schema is not registered
    return record


def _missing_heavy_atoms(features: ComplexFeatures, index: int, cfg: FeatureConfig) -> int:
    """How many standard heavy atoms are absent from the queried region."""
    missing = 0
    for candidate in [index] + [n.residue_index for n in features.neighbors_of(index, cfg)]:
        residue = features.model.residues[candidate]
        expected = set(SIDE_CHAIN_ATOMS.get(residue.resname, ())) | {"N", "CA", "C", "O"}
        missing += len(expected - set(residue.atom_names))
    return missing


_AA1_TO_AA3: dict[str, str] = {
    "A": "ALA",
    "R": "ARG",
    "N": "ASN",
    "D": "ASP",
    "C": "CYS",
    "Q": "GLN",
    "E": "GLU",
    "G": "GLY",
    "H": "HIS",
    "I": "ILE",
    "L": "LEU",
    "K": "LYS",
    "M": "MET",
    "F": "PHE",
    "P": "PRO",
    "S": "SER",
    "T": "THR",
    "W": "TRP",
    "Y": "TYR",
    "V": "VAL",
}
