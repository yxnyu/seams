"""Regenerate the tester task files from the shipped cards and check them against the study.

For each arm (B, B2, D = L10, L5, L20) this runs scripts/tester/make_tasks.py into a temporary run folder and checks that
  1. the batch composition equals data/expected/batches.json (160 batches), and
  2. every task file is byte-identical to the one the testers read (sha256 in data/expected/task_files.sha256, computed after
     replacing the run-folder path inside the header line by <RUN_DIR>).

usage: python scripts/tester/check_tasks.py
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
# variant, card set, id list, shuffle seed (batch size 100 -> 99 samples per batch)
ARMS = [("B", "base", "ids_B1000.json", "B1"), ("B2", "base", "ids_B2_2945.json", "B2seed"), ("D", "L10", "ids_all_3945.json", "D1"),
        ("L5", "L5", "ids_all_3945.json", "L5seed"), ("L20", "L20", "ids_all_3945.json", "L20seed")]


def normalised(text: str) -> str:
    return re.sub(r"python3 -I \S+/submit\.py", "python3 -I <RUN_DIR>/submit.py", text)


def main() -> int:
    want_batches = json.load(open(DATA / "expected" / "batches.json"))
    want_sha = dict(line.split()[::-1] for line in (DATA / "expected" / "task_files.sha256").read_text().splitlines() if line.strip())
    bad_batches = bad_files = checked = 0
    with tempfile.TemporaryDirectory() as tmp:
        env = dict(os.environ, SEAMS_RUN_DIR=tmp)
        for variant, cards, ids, seed in ARMS:
            subprocess.run([sys.executable, str(ROOT / "scripts" / "tester" / "make_tasks.py"), variant, str(DATA / "cards" / f"cards_{cards}.json.gz"),
                            str(DATA / ids), "100", seed], check=True, env=env, capture_output=True)
        made = json.load(open(Path(tmp) / "expected.json"))
        bad_batches = sum(made.get(k) != v for k, v in want_batches.items()) + len(set(made) - set(want_batches))
        for name in sorted(want_batches):
            text = (Path(tmp) / "tasks" / f"task__{name}.md").read_text()
            checked += 1
            if hashlib.sha256(normalised(text).encode()).hexdigest() != want_sha[f"task__{name}.md"]:
                bad_files += 1
    print(f"batches: {len(want_batches) - bad_batches} of {len(want_batches)} have the study's composition")
    print(f"task files: {checked - bad_files} of {checked} are byte-identical to the ones the testers read")
    ok = not bad_batches and not bad_files
    print("TASK CHECK PASS" if ok else "TASK CHECK FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
