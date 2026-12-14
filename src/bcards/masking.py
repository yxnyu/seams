"""Anonymise one SKEMPI complex: pseudo-chains, random numbering offset, opaque ids.

Everything here is label-free: the inputs are a PDB file, the two chain groups
and a salt.  Nothing reads ddG, SKEMPI annotation columns or cluster files.
"""

from __future__ import annotations

import hashlib
import random
from collections.abc import Iterable
from pathlib import Path
from typing import Any

from ppi_iface.constants import STANDARD_AA3

__all__ = ["ACCEPTED_ALTLOC", "hid", "make_resmap", "masked_pdb_lines"]

#: Alternate-location codes kept by ``ppi_iface.structure.pdb_io.read_pdb``.
ACCEPTED_ALTLOC = frozenset({" ", "A", "1"})
#: PDB residue-number column holds four digits.
MAX_RESIDUE_NUMBER = 9999


def hid(salt: str, text: str, n: int) -> str:
    """Return ``n`` upper-case hex digits of ``sha256(salt:text)``."""
    return hashlib.sha256((salt + ":" + text).encode()).hexdigest()[:n].upper()


def _element_of(line: str, atom_name: str) -> str:
    """Element symbol of an ATOM line (column 77-78, else guessed from the atom name)."""
    element = line[76:78].strip().upper()
    return element or atom_name.lstrip("0123456789")[:1].upper()


def make_resmap(
    residues: Iterable[Any], group1: str, salt: str, complex_id: str
) -> dict[str, list[Any]]:
    """Map ``'chain|resnum'`` to ``[pseudo_chain, new_number]``.

    Chains of group 1 become pseudo-chain ``M``, all others ``U``.  Numbers run
    consecutively from a random per-complex offset seeded by ``salt:complex_id``.

    Raises:
        ValueError: if a new residue number would not fit the 4-digit PDB column.
    """
    rng = random.Random(f"{salt}:{complex_id}")
    base = {"M": rng.randint(50, 2500), "U": rng.randint(50, 2500)}
    count = {"M": 0, "U": 0}
    resmap: dict[str, list[Any]] = {}
    for res in residues:
        group = "M" if res.chain in group1 else "U"
        count[group] += 1
        resmap[f"{res.chain}|{res.resnum}"] = [group, base[group] + count[group]]
    if max(base["M"] + count["M"], base["U"] + count["U"]) >= MAX_RESIDUE_NUMBER:
        raise ValueError(f"{complex_id}: renumbered residues do not fit four digits")
    return resmap


def masked_pdb_lines(
    path: Path, group1: str, group2: str, resmap: dict[str, list[Any]]
) -> list[str]:
    """ATOM records of the two groups with new chain and number.

    Waters, ligands, ions, hydrogens, header and remarks are dropped.  Same
    acceptance rules as ``read_pdb``: standard residues, altloc in
    :data:`ACCEPTED_ALTLOC`, first occurrence of each atom name per residue.
    """
    keep = set(group1) | set(group2)
    seen: dict[tuple[str, str], tuple[str, set[str]]] = {}
    out: list[str] = []
    serial = 0
    with open(path, encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line.startswith("ATOM"):
                continue
            resname = line[17:20].strip().upper()
            if resname not in STANDARD_AA3 or line[16] not in ACCEPTED_ALTLOC:
                continue
            name = line[12:16].strip()
            if _element_of(line, name) in {"H", "D"} or line[21] not in keep:
                continue
            key = (line[21], line[22:27].strip())
            if key not in seen:
                seen[key] = (resname, set())
            if seen[key][0] != resname or name in seen[key][1]:
                continue
            seen[key][1].add(name)
            chain, number = resmap[f"{key[0]}|{key[1]}"]
            serial += 1
            out.append(
                f"ATOM  {serial:>5d} "
                + line[12:16]
                + " "
                + line[17:20]
                + " "
                + chain
                + f"{number:>4d}"
                + "    "
                + line[30:80].rstrip()
                + "\n"
            )
    out.append("END\n")
    return out
