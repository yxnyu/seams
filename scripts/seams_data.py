"""Shared loaders for the scripts in this repository.

Every path is relative to the repository root, so the scripts run from any working directory.
Nothing here touches the network; the label table and the third-party baseline files are created
by scripts/fetch_external.sh and scripts/make_labels.py (see docs/REPRODUCE.md).
"""
from __future__ import annotations

import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
EXT = ROOT / "external"          # downloaded / derived locally, git-ignored
RESULTS = ROOT / "results"
SRC = ROOT / "src"
ARM_NAMES = ("seams_ppi",)

# The frozen v1 series number determines both the archive filenames
# and the original shuffle seed and task IDs.
V1_PPI_SERIES = 20
V1_PPI_STEM = f"L{V1_PPI_SERIES}"


def archive_path(path: Path) -> Path:
    """Prefer the current filename, accepting the matching frozen input."""
    if path.exists() or path.name not in {"seams_ppi.tsv", "cards_seams_ppi.json.gz"}:
        return path
    legacy = path.with_name(path.name.replace("seams_ppi", V1_PPI_STEM))
    return legacy if legacy.is_file() else path


def read_tsv(path: Path) -> list[dict[str, str]]:
    """Read a tab-separated table with a header row."""
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def load_arm_text(name: str) -> dict[str, str]:
    """{S_id: prediction exactly as stored (text)} for a saved prediction table."""
    return {r["S_id"]: r["pred_ddg"] for r in read_tsv(archive_path(DATA / "predictions" / f"{name}.tsv"))}


def load_arm(name: str) -> dict[str, float]:
    """{S_id: predicted ddG in kcal/mol} for one arm."""
    return {k: float(v) for k, v in load_arm_text(name).items()}


def _need_labels() -> Path:
    path = EXT / "labels.tsv"
    if not path.is_file():
        raise SystemExit(
            "external/labels.tsv is missing. Run, from the repository root:\n"
            "  bash scripts/fetch_external.sh\n  python scripts/make_labels.py"
        )
    return path


def load_labels() -> dict[str, float]:
    """{S_id: experimental ddG} (kcal/mol, positive = weaker binding)."""
    return {r["S_id"]: float(r["ddg_label"]) for r in read_tsv(_need_labels())}


def load_clusters() -> dict[str, str]:
    """{S_id: 60 %-identity sequence cluster}."""
    return {r["S_id"]: r["cluster_id_60pct"] for r in read_tsv(DATA / "clusters_60pct.tsv")}


def load_rows() -> list[dict[str, str]]:
    """The 3,945 benchmark rows, sorted by S_id, with the keys the analysis scripts use:
    S_id, sample_id, ddg_label (text), cluster_id_60pct. Predictions are loaded separately."""
    labels = {r["S_id"]: r["ddg_label"] for r in read_tsv(_need_labels())}
    rows = [
        {
            "S_id": r["S_id"],
            "sample_id": r["sample_id"],
            "ddg_label": labels[r["S_id"]],
            "cluster_id_60pct": r["cluster_id_60pct"],
        }
        for r in read_tsv(DATA / "clusters_60pct.tsv")
    ]
    rows.sort(key=lambda r: r["S_id"])
    return rows

def scoring_options(description, default_boot):
    """Allow optional comparison tables without requiring them for seams_ppi."""
    import argparse
    import re
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--boot", type=int, default=default_boot)
    parser.add_argument("--compare", action="append", default=[], metavar="NAME",
                        help="Also score data/predictions/NAME.tsv (repeatable)")
    args = parser.parse_args()
    names = list(ARM_NAMES)
    for name in args.compare:
        if not re.fullmatch(r"[A-Za-z0-9_]+", name) or name in names:
            parser.error("Use distinct alphanumeric table names with optional underscores")
        names.append(name)
    if args.boot < 1:
        parser.error("--boot must be positive")
    return names, args.boot
