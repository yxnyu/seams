"""Self-test: rebuild three example complexes and compare byte-for-byte with the
cards and masked structures produced in the original experiment.

Run:  python scripts/selftest.py      (numpy and scipy only; a few seconds)

The optional libraries of the project (yaml, tiktoken, pandas, Bio) are blocked
on purpose, so a pass also shows that the generator does not need them.
"""

from __future__ import annotations

import json
import logging
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))
for _name in ("yaml", "tiktoken", "pandas", "Bio"):
    sys.modules[_name] = None  # type: ignore[assignment]

from bcards import BuildConfig, build_cards  # noqa: E402

logger = logging.getLogger("selftest")


def main() -> int:
    """Return 0 if every card and structure equals the stored original, else 1."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    example = ROOT / "examples" / "selftest"
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        result = build_cards(
            BuildConfig(
                samples_path=example / "samples.tsv",
                pdb_dir=example / "pdb",
                out_dir=out,
                alias_path=example / "alias_S_to_sample_id.tsv",
            )
        )
        expected = json.loads((example / "expected" / "cards_base.json").read_text(encoding="utf-8"))
        got = json.loads((out / "cards_base.json").read_text(encoding="utf-8"))
        bad_cards = sorted(k for k in expected if got.get(k) != expected[k])
        extra_cards = sorted(set(got) - set(expected))
        expected_structures = sorted((example / "expected" / "structures").glob("*.pdb"))
        bad_structures = [
            p.name
            for p in expected_structures
            if not (out / "structures" / p.name).exists()
            or (out / "structures" / p.name).read_bytes() != p.read_bytes()
        ]
    logger.info("built %d complexes, %d cards, %d failures", result.n_complexes, result.n_cards, len(result.failures))
    logger.info("cards identical to the original: %d of %d", len(expected) - len(bad_cards), len(expected))
    logger.info("masked structures identical to the original: %d of %d", len(expected_structures) - len(bad_structures), len(expected_structures))
    if bad_cards or extra_cards or bad_structures or result.failures:
        logger.error("SELFTEST FAIL  cards differing=%s extra=%s structures differing=%s failures=%s",
                     bad_cards[:5], extra_cards[:5], bad_structures, list(result.failures)[:3])
        return 1
    logger.info("SELFTEST PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
