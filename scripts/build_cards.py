"""Rebuild every card from the SKEMPI PDB files: base (B) -> L10 (= D) and L5 -> L20.

  1. src/bcards             anonymised structures + base cards                      (needs the SKEMPI 2.0 PDB files)
  2. observer 1's module    its lines on every sample -> L10 cards; its items 1-3 only -> L5 cards
  3. observer 2's module    its lines appended after observer 1's -> L20 cards
Nothing in this chain reads a label, a cluster file or a prediction.

usage: python scripts/build_cards.py --pdb-dir <folder with <pdb_id>.pdb files> [--out build] [--complex ID ...] [--processes 4]

After the build, every card is compared with the one shipped in data/cards/ (same key, same text). The base cards are byte-identical. The observer
lines are identical except for one tie-sensitive part: the list of H-bond partner atoms at the end of the "best mutant rotamer" line (order, and
which three are shown when more qualify, vary with the hash seed and the numpy / scipy build). The check reports those cards separately; the exit
code is 1 only if a card differs anywhere else. The script fixes PYTHONHASHSEED=0 so that a rebuild is repeatable; the study's own seed was not recorded.
Timings of the original run on a laptop: base cards 454 s, observer 1 about 15 s, observer 2 about 173 s (4 processes).
"""
from __future__ import annotations

import argparse
import collections
import functools
import gzip
import importlib.util
import json
import multiprocessing as mp
import os
import re
import sys
import time
from pathlib import Path

if os.environ.get("PYTHONHASHSEED") is None and __name__ == "__main__":
    # Observer 1's module iterates over string-keyed containers, so one line of its output depends on the hash seed.
    # Fix the seed (re-exec once) so that a rebuild gives the same cards every time it is run.
    os.environ["PYTHONHASHSEED"] = "0"
    os.execv(sys.executable, [sys.executable, *sys.argv])

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from bcards import BuildConfig, build_cards  # noqa: E402

DATA = ROOT / "data"
OBS1 = ROOT / "src" / "observers" / "observer1_extra_lines.py"
OBS2 = ROOT / "src" / "observers" / "observer2_extra_lines.py"
# first words of each observer-1 line -> the observer's own item number (items 1-3 are the L5 card)
ITEM_PREFIX = {"atoms deleted": 1, "wt bonds ACROSS": 2, "wt polar bonds": 2, "mutant ": 3, "best mutant rotamer": 3,
               "charged D/E/K/R": 4, "backbone:": 5, "heavy atoms": 6, "own-chain neighbours": 7, "distance from interface": 8}


def item_of_line(line: str) -> int:
    return next((v for k, v in ITEM_PREFIX.items() if line.startswith(k)), 0)


def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def wild_type_name(card: str) -> str:
    return re.search(r"QUERY SITE\s*:\s*([A-Z]{3}) ", card).group(1)


def observer1(cards, fields, maps, structures: Path):
    """Observer 1's module on every sample (verbatim code). Returns (L10 cards, extra lines, failures, wt-name mismatches)."""
    mod = load_module(OBS1, "observer1_extra_lines")
    mod._load = functools.lru_cache(maxsize=4)(mod._load)       # parse each structure once; the function never mutates it
    cards10, extras, fails, mism = {}, {}, [], 0
    for S in sorted(fields, key=lambda s: (fields[s]["complex_id"], s)):
        f = fields[S]
        path = str(structures / (maps[f["complex_id"]]["file"] + ".pdb"))
        chain, resnum, wt3 = f["site_masked"][0], int(f["site_masked"][1:]), wild_type_name(cards[S])
        try:
            s = mod._load(path)
            idx = [i for i in range(len(s.chain)) if s.chain[i] == chain and s.resn[i] == resnum]
            if not idx or str(s.rname[idx[0]]) != wt3:
                mism += 1
            lines = mod.extra_lines(path, chain, resnum, wt3, f["mut"])
        except Exception as e:  # noqa: BLE001  (a sample whose module call fails gets no L10 card, as in the study)
            fails.append((S, repr(e)[:150]))
            continue
        extras[S] = lines
        cards10[S] = cards[S].rstrip("\n") + "\n\n" + "\n".join(lines) + "\n"
    return cards10, extras, fails, mism


_mod2 = None


def _init2() -> None:
    global _mod2
    _mod2 = load_module(OBS2, "observer2_extra_lines")
    _mod2._load = functools.lru_cache(maxsize=2)(_mod2._load)


def _work2(job):
    cx, items = job                      # items: [(S, path, chain, resnum, wt3, mut)]
    out = []
    for S, path, chain, resnum, wt3, mut in items:
        try:
            lines = _mod2.extra_lines(path, chain, resnum, wt3, mut)
            assert isinstance(lines, list) and all(isinstance(l, str) for l in lines)
            out.append((S, lines, None))
        except Exception as e:  # noqa: BLE001  (such a sample keeps its L10 card as its L20 card)
            out.append((S, None, repr(e)[:150]))
    return cx, out


def observer2(cards, cards10, fields, maps, structures: Path, processes: int):
    """Observer 2's module on every sample (verbatim code); its lines are appended after observer 1's."""
    jobs = {}
    for S in sorted(fields, key=lambda s: (fields[s]["complex_id"], s)):
        f = fields[S]
        path = str(structures / (maps[f["complex_id"]]["file"] + ".pdb"))
        jobs.setdefault(f["complex_id"], []).append((S, path, f["site_masked"][0], int(f["site_masked"][1:]), wild_type_name(cards[S]), f["mut"]))
    joblist = sorted(jobs.items(), key=lambda kv: -len(kv[1]))                         # big complexes first
    results = {}
    with mp.Pool(processes, initializer=_init2) as pool:
        for _, out in pool.imap_unordered(_work2, joblist):
            for S, lines, err in out:
                results[S] = (lines, err)
    extras2, cards20, fails = {}, {}, []
    for S in sorted(results):
        lines, err = results[S]
        if err is not None:
            fails.append((S, err))
            lines = []
        extras2[S] = lines
        cards20[S] = cards10[S].rstrip("\n") + ("\n" + "\n".join(lines) if lines else "") + "\n"
    return cards20, extras2, fails


def without_tie_list(card: str) -> str:
    """Drop the list of H-bond partner atoms from the 'best mutant rotamer' line (and nothing else).

    That list is the one tie-sensitive part of the observer-1 module: it names the first three partner atoms in the order its
    search returns them, and for equal distances that order depends on the hash seed and on the numpy / scipy build, so both the
    order and, when more than three qualify, the three that are shown can change from run to run. Every other character on
    every card is deterministic.
    """
    return "\n".join(l.split("*=partner): ", 1)[0] if l.startswith("best mutant rotamer") and "*=partner): " in l else l
                     for l in card.splitlines())


def compare(built: dict[str, str], name: str) -> tuple[int, int, int]:
    """Returns (cards built, cards that differ only in that partner list, cards that differ anywhere else)."""
    shipped = json.load(gzip.open(DATA / "cards" / f"cards_{name}.json.gz", "rt"))
    differing = sorted(k for k in built if shipped.get(k) != built[k])
    tie_only = [k for k in differing if k in shipped and without_tie_list(shipped[k]) == without_tie_list(built[k])]
    other = [k for k in differing if k not in set(tie_only)]
    print(f"  cards_{name:<4s} built {len(built):5d} | byte-identical to the shipped card: {len(built) - len(differing):5d} | "
          f"differ only in the tied H-bond partner list: {len(tie_only):3d} | differ elsewhere: {len(other)}" + (f"  e.g. {other[:3]}" if other else ""))
    return len(built), len(tie_only), len(other)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb-dir", type=Path, required=True, help="folder with <pdb_id>.pdb files (SKEMPI 2.0)")
    ap.add_argument("--out", type=Path, default=ROOT / "build", help="output folder (default: build/, git-ignored)")
    ap.add_argument("--complex", dest="complexes", action="append", default=[], help="build only this complex_id (repeatable)")
    ap.add_argument("--processes", type=int, default=4, help="processes for observer 2")
    args = ap.parse_args(argv)
    t0 = time.time()

    print("1/3 anonymised structures and base cards")
    result = build_cards(BuildConfig(samples_path=DATA / "samples_3945.tsv", pdb_dir=args.pdb_dir, out_dir=args.out,
                                     alias_path=DATA / "alias_S_to_sample_id.tsv", complexes=tuple(args.complexes)))
    print(f"    {result.n_complexes} complexes, {result.n_cards} cards, {len(result.failures)} failures ({time.time() - t0:.0f} s)")
    cards = json.load(open(args.out / "cards_base.json"))
    fields = json.load(open(args.out / "private" / "base_fields.json"))
    maps = json.load(open(args.out / "private" / "maps.json"))
    structures = args.out / "structures"

    print("2/3 observer 1: L10 and L5 cards")
    t1 = time.time()
    cards10, extras1, fails1, mism1 = observer1(cards, fields, maps, structures)
    cards5 = {}
    for S in sorted(cards10):
        lines = [l for l in extras1[S] if 1 <= item_of_line(l) <= 3]
        assert lines and lines == extras1[S][: len(lines)], S           # items 1-3 are always the first lines of the observer's output
        cards5[S] = cards[S].rstrip("\n") + "\n\n" + "\n".join(lines) + "\n"
    print(f"    {len(cards10)} samples, {len(fails1)} failures, {mism1} wild-type-name mismatches ({time.time() - t1:.0f} s)")

    print("3/3 observer 2: L20 cards")
    t2 = time.time()
    cards20, extras2, fails2 = observer2(cards, cards10, fields, maps, structures, args.processes)
    print(f"    {len(cards20)} samples, {len(fails2)} failures ({time.time() - t2:.0f} s)")

    (args.out / "private").mkdir(parents=True, exist_ok=True)
    for name, obj in (("cards_L10.json", cards10), ("cards_L5.json", cards5), ("cards_L20.json", cards20)):
        json.dump(obj, open(args.out / name, "w"))
    json.dump(extras1, open(args.out / "private" / "extras_obs1.json", "w"))
    json.dump(extras2, open(args.out / "private" / "extras_obs2.json", "w"))
    mean1 = sum(len(v) for v in extras1.values()) / max(len(extras1), 1)
    mean2 = sum(len(v) for v in extras2.values()) / max(len(extras2), 1)
    print(f"lines per card: observer 1 {mean1:.2f}, observer 2 {mean2:.2f}  (the study: 8.54 and 5.81)")
    print(f"written to {args.out}  ({time.time() - t0:.0f} s in total)\n\ncomparison with the shipped cards:")
    bad = 0
    for name, built in (("base", cards), ("L5", cards5), ("L10", cards10), ("L20", cards20)):
        bad += compare(built, name)[2]
    print("BUILD CHECK PASS" if not bad and not result.failures else "BUILD CHECK FAIL")
    return 0 if not bad and not result.failures else 1


if __name__ == "__main__":
    raise SystemExit(main())
