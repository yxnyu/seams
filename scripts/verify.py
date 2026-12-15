"""Compare results/reproduced/* with results/original/* (the outputs of the original runs), line by line.

Text must be identical; every number must agree within 1.5 units of its last printed digit (integers must be equal).
Lines that legitimately differ between machines (paths, timings, logging) are skipped.

usage: python scripts/verify.py [name ...]        (no names = every output that has been reproduced)
exit code 0 = everything reproduced matches, 1 = a mismatch, 2 = nothing to compare
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORIGINAL, REPRODUCED = ROOT / "results" / "original", ROOT / "results" / "reproduced"

CHECKS = [
    "score_blind_output.txt",            # seams_ppi scoring report
    "score_blind_by_class_output.txt",   # seams_ppi by SKEMPI class (exploratory)
    "score_lines_output.txt",            # seams_ppi cluster bootstrap
    "score_lines_extra_output.txt",      # exploratory summaries
    "inspect_baselines_output.txt",      # structure and coverage of the four StaB-ddG files
    "check_sign_output.txt",             # sign convention of the baseline files
    "overlap_audit_output.txt",          # why the common set is small
    "our_exclusions_output.txt",         # what our own row filter dropped
    "compare_baselines_output.txt",      # the comparison with Flex ddG / FoldX / StaB-ddG
    "diagnose_baselines_output.txt",     # post hoc: the Flex ddG outlier, label agreement
    "pearson_without_outlier_output.txt",
    "ridge_lines_curve_output.txt",      # optional: needs scikit-learn
    "ridge_observer_lines_output.txt",   # optional: needs scikit-learn
]
SKIP = re.compile(r"^(arms loaded from|INFO|\s*\[\s*\d+s\])")
NUM = re.compile(r"[-+]?\d+(?:\.\d+)?")


def same(a: str, b: str) -> bool:
    if NUM.split(a) != NUM.split(b):
        return False
    na, nb = NUM.findall(a), NUM.findall(b)
    if len(na) != len(nb):
        return False
    for x, y in zip(na, nb):
        decimals = len(x.split(".")[1]) if "." in x else 0
        tol = 0.0 if decimals == 0 else 1.5 * 10 ** -decimals
        if abs(float(x) - float(y)) > tol + 1e-12:
            return False
    return True


def compare(name: str) -> tuple[str, int]:
    old, new = ORIGINAL / name, REPRODUCED / name
    if not new.is_file():
        return "not run", 0
    if not old.is_file():
        print(f"  {name}: missing matching reference {old}")
        return "MISMATCH", 1
    a = [l for l in old.read_text().splitlines() if not SKIP.match(l)]
    b = [l for l in new.read_text().splitlines() if not SKIP.match(l)]
    bad = [(i, x, y) for i, (x, y) in enumerate(zip(a, b), 1) if not same(x, y)]
    if len(a) != len(b):
        print(f"  {name}: line count differs ({len(a)} original, {len(b)} reproduced)")
        return "MISMATCH", 1
    for i, x, y in bad[:5]:
        print(f"  {name} line {i}:\n    original  : {x}\n    reproduced: {y}")
    return ("MISMATCH", len(bad)) if bad else ("match", len(a))


def main(argv: list[str]) -> int:
    names = argv or CHECKS
    failures = compared = 0
    for name in names:
        verdict, n = compare(name)
        print(f"{verdict:9s} {name}" + (f"  ({n} lines)" if verdict == "match" else ""))
        failures += verdict == "MISMATCH"
        compared += verdict in ("match", "MISMATCH")
    if not compared:
        print("nothing to compare: run  make score baselines  first")
        return 2
    print("VERIFY PASS" if not failures else f"VERIFY FAIL ({failures} file(s) differ)")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
