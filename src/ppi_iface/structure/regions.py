"""Structural region of an interface residue, after Levy (2010).

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Reference
---------
Levy, E. D. (2010). A simple definition of structural regions in proteins and
its use in analyzing interface evolution. *Journal of Molecular Biology*,
403(4), 660-670. https://doi.org/10.1016/j.jmb.2010.09.028

The definition uses only relative solvent accessibility in the bound and
unbound states of the same chains, with one threshold at 25 %.  Nothing here
reads a measured quantity or a published annotation, so the region of a residue
is derived, never looked up -- which is what makes it usable in a
leakage-corrected evaluation.  SKEMPI's own ``iMutation_Location(s)`` column
uses the same definition, so the agreement between this module's output and
that column is a check on the implementation rather than a source of labels;
``tests/test_regions.py`` measures it.

Regions, in Levy's terms:

=========  ============================================================
interior   buried in the unbound chain and not at the interface
surface    exposed in the unbound chain and not at the interface
support    buried in the unbound chain, buries further on binding
core       exposed when unbound, buried in the complex
rim        at the interface and still exposed in the complex
=========  ============================================================
"""

from __future__ import annotations

from typing import Final

__all__ = ["LEVY_RASA_THRESHOLD", "REGIONS", "SKEMPI_REGION_CODES", "classify_region"]

# Levy (2010) uses a single relative-accessibility cutoff of 25 %.
LEVY_RASA_THRESHOLD: Final[float] = 0.25

# Minimum buried area for a residue to count as part of the interface at all.
MIN_INTERFACE_DELTA_RASA: Final[float] = 0.0

REGIONS: Final[tuple[str, ...]] = ("core", "rim", "support", "interior", "surface")

# SKEMPI's abbreviations for the same five regions, for cross-checking only.
SKEMPI_REGION_CODES: Final[dict[str, str]] = {
    "COR": "core",
    "RIM": "rim",
    "SUP": "support",
    "INT": "interior",
    "SUR": "surface",
}


def classify_region(rasa_unbound: float, rasa_complex: float) -> str:
    """Return the Levy (2010) region from relative accessibilities.

    Args:
        rasa_unbound: relative SASA of the residue in its own chain group alone.
        rasa_complex: relative SASA of the same residue in the complex.

    Returns:
        One of :data:`REGIONS`.

    Raises:
        ValueError: if either accessibility is negative.
    """
    if rasa_unbound < 0.0 or rasa_complex < 0.0:
        raise ValueError(
            f"relative accessibility cannot be negative: "
            f"unbound={rasa_unbound}, complex={rasa_complex}"
        )

    delta = rasa_unbound - rasa_complex
    at_interface = delta > MIN_INTERFACE_DELTA_RASA

    if not at_interface:
        return "interior" if rasa_unbound < LEVY_RASA_THRESHOLD else "surface"
    if rasa_unbound < LEVY_RASA_THRESHOLD:
        return "support"
    if rasa_complex >= LEVY_RASA_THRESHOLD:
        return "rim"
    return "core"
