"""Amino-acid tables and geometric thresholds used by the feature extractor.

Layer: task-agnostic -- this module does not know which quantity is being
predicted, and must not import from ``acquire`` or ``tasks``.

Every constant here is label-free: nothing in this module depends on measured
binding affinity, published hotspot annotations, or any other experimental
outcome. See ``docs/leakage-protocol.md``.
"""

from __future__ import annotations

from typing import Final

__all__ = [
    "AA3_TO_AA1",
    "ANION_ATOMS",
    "AROMATIC_RING_ATOMS",
    "BACKBONE_ATOMS",
    "CATION_ATOMS",
    "DISULFIDE_ATOM",
    "HBOND_ATOMS",
    "HYDROPHOBIC_RESIDUES",
    "KYTE_DOOLITTLE",
    "MAX_ACC_TIEN",
    "METAL_COORDINATING_ATOMS",
    "METAL_RESNAMES",
    "RESIDUE_CHARGE",
    "RESIDUE_VOLUME",
    "SIDE_CHAIN_ATOMS",
    "STANDARD_AA3",
]

AA3_TO_AA1: Final[dict[str, str]] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

STANDARD_AA3: Final[frozenset[str]] = frozenset(AA3_TO_AA1)

# Tien et al. (2013) PLoS ONE 8:e80635, theoretical maximum accessible surface
# area of a residue in a Gly-X-Gly tripeptide, in A^2.
MAX_ACC_TIEN: Final[dict[str, float]] = {
    "ALA": 129.0,
    "ARG": 274.0,
    "ASN": 195.0,
    "ASP": 193.0,
    "CYS": 167.0,
    "GLN": 225.0,
    "GLU": 223.0,
    "GLY": 104.0,
    "HIS": 224.0,
    "ILE": 197.0,
    "LEU": 201.0,
    "LYS": 236.0,
    "MET": 224.0,
    "PHE": 240.0,
    "PRO": 159.0,
    "SER": 155.0,
    "THR": 172.0,
    "TRP": 285.0,
    "TYR": 263.0,
    "VAL": 174.0,
}

KYTE_DOOLITTLE: Final[dict[str, float]] = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "Q": -3.5,
    "E": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}

# Zamyatnin (1972) residue volumes, A^3.
RESIDUE_VOLUME: Final[dict[str, float]] = {
    "A": 88.6,
    "R": 173.4,
    "N": 114.1,
    "D": 111.1,
    "C": 108.5,
    "Q": 143.8,
    "E": 138.4,
    "G": 60.1,
    "H": 153.2,
    "I": 166.7,
    "L": 166.7,
    "K": 168.6,
    "M": 162.9,
    "F": 189.9,
    "P": 112.7,
    "S": 89.0,
    "T": 116.1,
    "W": 227.8,
    "Y": 193.6,
    "V": 140.0,
}

RESIDUE_CHARGE: Final[dict[str, int]] = {
    "D": -1,
    "E": -1,
    "K": 1,
    "R": 1,
    "H": 0,
}

HYDROPHOBIC_RESIDUES: Final[frozenset[str]] = frozenset(
    {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "CYS", "TYR"}
)

# Formally charged side-chain atoms, used for the salt-bridge criterion.
ANION_ATOMS: Final[dict[str, frozenset[str]]] = {
    "ASP": frozenset({"OD1", "OD2"}),
    "GLU": frozenset({"OE1", "OE2"}),
}
CATION_ATOMS: Final[dict[str, frozenset[str]]] = {
    "ARG": frozenset({"NE", "NH1", "NH2"}),
    "LYS": frozenset({"NZ"}),
    "HIS": frozenset({"ND1", "NE2"}),
}

DISULFIDE_ATOM: Final[str] = "SG"

BACKBONE_ATOMS: Final[frozenset[str]] = frozenset({"N", "CA", "C", "O", "OXT"})

# Standard side-chain heavy atoms per residue, IUPAC names.  Used to decide
# which contacts a substitution actually removes: a contact mediated by an atom
# the replacement residue does not have is lost, one mediated by the backbone
# or by a shared atom is kept.  That is a structural question with a definite
# answer, so the card states it instead of leaving the agent to infer it.
SIDE_CHAIN_ATOMS: Final[dict[str, tuple[str, ...]]] = {
    "ALA": ("CB",),
    "ARG": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "ASN": ("CB", "CG", "OD1", "ND2"),
    "ASP": ("CB", "CG", "OD1", "OD2"),
    "CYS": ("CB", "SG"),
    "GLN": ("CB", "CG", "CD", "OE1", "NE2"),
    "GLU": ("CB", "CG", "CD", "OE1", "OE2"),
    "GLY": (),
    "HIS": ("CB", "CG", "ND1", "CD2", "CE1", "NE2"),
    "ILE": ("CB", "CG1", "CG2", "CD1"),
    "LEU": ("CB", "CG", "CD1", "CD2"),
    "LYS": ("CB", "CG", "CD", "CE", "NZ"),
    "MET": ("CB", "CG", "SD", "CE"),
    "PHE": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "PRO": ("CB", "CG", "CD"),
    "SER": ("CB", "OG"),
    "THR": ("CB", "OG1", "CG2"),
    "TRP": ("CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    "TYR": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
    "VAL": ("CB", "CG1", "CG2"),
}

# Six-membered and five-membered side-chain rings, for pi-stacking geometry.
# Histidine's imidazole is included: it stacks, and its protonation state is
# unknown here anyway.
AROMATIC_RING_ATOMS: Final[dict[str, tuple[str, ...]]] = {
    "PHE": ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TYR": ("CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "TRP": ("CD2", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    "HIS": ("CG", "ND1", "CD2", "CE1", "NE2"),
}

# Monatomic metal ions that appear as HETATM in the SKEMPI structures.  They
# are read as cofactors rather than residues: they do not occlude surface and
# never appear as neighbours, but two residues coordinating the same ion is a
# real interaction between those residues.
METAL_RESNAMES: Final[frozenset[str]] = frozenset(
    {"ZN", "MG", "CA", "MN", "FE", "CU", "NI", "CO", "CD", "NA", "K", "FE2", "CU1", "HG"}
)

# Side-chain atoms that commonly complete a metal coordination shell.
METAL_COORDINATING_ATOMS: Final[frozenset[str]] = frozenset(
    {
        "OD1", "OD2", "OE1", "OE2", "OG", "OG1", "OH",
        "ND1", "NE2", "NZ", "NE", "NH1", "NH2",
        "SG", "SD", "O", "N",
    }
)

# Side-chain and backbone N/O treated as potential hydrogen-bond partners.
# Heavy-atom distance only: no hydrogens are present in the SKEMPI structures,
# so donor/acceptor geometry cannot be checked and the criterion stays a
# distance criterion, declared as such in the serialized records.
HBOND_ATOMS: Final[frozenset[str]] = frozenset(
    {
        "N",
        "O",
        "OXT",
        "OD1",
        "OD2",
        "OE1",
        "OE2",
        "OG",
        "OG1",
        "OH",
        "ND1",
        "ND2",
        "NE",
        "NE1",
        "NE2",
        "NH1",
        "NH2",
        "NZ",
        "SD",
        "SG",
        "OG2",
    }
)
