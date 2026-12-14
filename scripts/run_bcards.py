"""Generate anonymised structures and base (B) cards.

Example (reproduces the 3,945 base cards used in the study):

    python scripts/run_bcards.py \\
        --samples data/samples_3945.tsv \\
        --alias data/alias_S_to_sample_id.tsv \\
        --pdb-dir <folder with the SKEMPI 2.0 PDB files, one <pdb_id>.pdb each> \\
        --out build

Without --alias the card key is the sample_id itself (card ids then differ).
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from bcards import BuildConfig, build_cards  # noqa: E402

logger = logging.getLogger("run_bcards")


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse the command line."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--samples", type=Path, required=True, help="TSV in the ppi_iface samples.tsv schema")
    parser.add_argument("--pdb-dir", type=Path, required=True, help="folder with <pdb_id>.pdb files")
    parser.add_argument("--out", type=Path, required=True, help="output folder (created if missing)")
    parser.add_argument("--alias", type=Path, default=None, help="TSV with columns S_id, sample_id (opaque card keys)")
    parser.add_argument("--salt", default="blind1", help="anonymisation salt; change it for a fresh numbering")
    parser.add_argument("--complex", dest="complexes", action="append", default=[], help="build only this complex_id (repeatable)")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Run the build and report counts; exit code 1 if no card was produced."""
    args = parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    cfg = BuildConfig(
        samples_path=args.samples,
        pdb_dir=args.pdb_dir,
        out_dir=args.out,
        alias_path=args.alias,
        salt=args.salt,
        complexes=tuple(args.complexes),
    )
    result = build_cards(cfg)
    logger.info(
        "done: %d complexes, %d cards, %d failures, %.0fs -> %s",
        result.n_complexes, result.n_cards, len(result.failures), result.seconds, args.out,
    )
    for item, reason in result.failures[:20]:
        logger.warning("failed %s: %s", item, reason)
    return 0 if result.n_cards else 1


if __name__ == "__main__":
    raise SystemExit(main())
