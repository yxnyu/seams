"""Text layout of the base (B) card: same lines, same order as the old 'v2' card.

The numbers on the card come from ``ppi_iface.cards.build_interface_card``.
This module only decides how they are written out.  The original layout
program (render_tiers.py) is not in the project tarball, so the layout was
copied from the old cards' lines; it is not the project's own text renderer.
"""

from __future__ import annotations

from typing import Any

from ppi_iface.query import QuerySpec

__all__ = ["render_card", "site_label"]

#: Interaction names rewritten on the card.
_TYPE_RENAME = {"other_contact": "van_der_Waals"}


def site_label(resmap: dict[str, list[Any]], token: str) -> tuple[str, str]:
    """``'F:PHE26'`` -> ``('PHE', 'M586')``: residue name and pseudo-chain + new number."""
    chain, rest = token.split(":", 1)
    resname, resnum = rest[:3], rest[3:]
    new_chain, number = resmap[f"{chain}|{resnum}"]
    return resname, f"{new_chain}{number}"


def _round_half(value: float) -> float:
    """Round to the nearest 0.5 (distances are printed in 0.5 A bins)."""
    return round(value * 2) / 2


def _header_lines(card: dict[str, Any], query: QuerySpec, resmap: dict[str, list[Any]], cpx_id: str) -> list[str]:
    overview, site, effect = card["overview"], card["query_site"], card["mutation_effect"]
    total = 2.0 * overview["interface_area_a2"]
    resname, label = site_label(resmap, site["site"])
    wt, mut = query.substitution.wt_aa, query.substitution.mut_aa
    return [
        f"INTERFACE CARD  {cpx_id}  M|U",
        f"interface     : {total:.0f} A^2 buried, {overview['n_interface_residues']} residues",
        "",
        f"QUERY SITE    : {resname} {label} -> {mut}",
        f"role          : {site['region'].upper()}   [core|rim|support|interior|surface]",
        f"burial        : {site['percent_exposed_unbound']:.0f}% exposed unbound -> "
        f"{site['percent_exposed_in_complex']:.0f}% in complex",
        f"contribution  : {site['buried_area_a2']:.0f} A^2 of {total:.0f} A^2 interface "
        f"({site['share_of_interface_percent']:.1f}%)",
        f"contacts      : {site['n_contacts_total']} residues in contact (heavy atoms < 5 A) -- "
        f"{site['n_contacts_across_interface']} across the interface, "
        f"{site['n_contacts_within_own_chain']} same side",
        f"substitution  : {wt}->{mut}  dVolume {effect['volume_change_a3']:+.0f} A^3, "
        f"dHydrophobicity {effect['hydrophobicity_change']:+.1f}, "
        f"dCharge {float(effect['charge_change']):+.1f}",
        "",
        "CONTACTS (nearest first, * = across the interface)",
    ]


def render_card(
    card: dict[str, Any], query: QuerySpec, resmap: dict[str, list[Any]], cpx_id: str
) -> str:
    """Write one card as text.

    Args:
        card: result of ``build_interface_card``.
        query: the mutation (site, wild type, mutant).
        resmap: ``'chain|resnum' -> [pseudo_chain, new_number]`` of this complex.
        cpx_id: opaque card id printed in the first line.
    """
    lines = _header_lines(card, query, resmap, cpx_id)
    for contact in card["contacts"]:
        if contact["status"] == "perturbed_neighbor":
            continue
        resname, label = site_label(resmap, contact["partner_site"])
        kind = _TYPE_RENAME.get(contact["interaction"], contact["interaction"])
        prefix = "  * " if contact["across_interface"] else "    "
        lines.append(
            f"{prefix}{resname} {label:<6} {kind:<14} {_round_half(contact['distance_a']):.1f} A "
            f"{contact['n_atom_contacts']:>4d} atom-contacts"
        )
    if card["query_site"]["n_contacts_across_interface"] == 0:
        lines += [
            "",
            "!! NO CROSS-INTERFACE CONTACT. This residue supports the binding",
            "   region rather than touching the partner.",
        ]
    if card["mutation_effect"]["critical_warning"]:
        lines += ["", "!! " + str(card["mutation_effect"]["critical_warning"])]
    return "\n".join(lines) + "\n"
