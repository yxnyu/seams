"""Write external/labels.tsv (S_id, sample_id, ddg_label) for the 3,945 benchmark variants.

ddG = RT ln(Kd_mut / Kd_wt) in kcal/mol; positive = the mutation weakens binding. The values come from the SKEMPI 2.0 table
(external/skempi/skempi_v2.csv) through the row filter of the original study, which is the project's own code
(src/ppi_iface/acquire/skempi.py: single-point rows only, both affinities present, temperature 270-340 K, duplicate
measurements of one variant averaged in ddG space). The benchmark samples are the rows of data/alias_S_to_sample_id.tsv.

The labels are not shipped with this repository because SKEMPI is a third-party database. Instead the sha256 of the label
vector is checked against data/expected/labels.sha256, so a successful run proves the labels equal the ones used in the study.

usage: python scripts/make_labels.py
"""
from __future__ import annotations

import hashlib
import logging
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seams_data import DATA, EXT, ROOT, read_tsv  # noqa: E402

sys.path.insert(0, str(ROOT / "src"))
from ppi_iface.acquire.skempi import load_skempi  # noqa: E402
from ppi_iface.config import FilterConfig  # noqa: E402

logging.disable(logging.INFO)


def main() -> int:
    csv_path = EXT / "skempi" / "skempi_v2.csv"
    if not csv_path.is_file():
        print("missing external/skempi/skempi_v2.csv: run  bash scripts/fetch_external.sh  first", file=sys.stderr)
        return 2
    entries, ledger = load_skempi(csv_path, FilterConfig())
    ddg_of = {e.sample_id: e.ddg_kcal_mol for e in entries}
    print(f"SKEMPI rows {ledger.total_rows} -> {len(entries)} unique single-point samples after the row filter")

    alias = read_tsv(DATA / "alias_S_to_sample_id.tsv")
    missing = [r["sample_id"] for r in alias if r["sample_id"] not in ddg_of]
    if missing:
        print(f"{len(missing)} benchmark samples are absent from the SKEMPI table, e.g. {missing[:3]}", file=sys.stderr)
        return 1
    # rounded to 4 decimals and written the way Python prints it (5.115, 0.0), which is how the study stored them
    rows = sorted(((r["S_id"], r["sample_id"], str(round(ddg_of[r["sample_id"]], 4))) for r in alias), key=lambda t: t[0])

    out = EXT / "labels.tsv"
    out.write_text("S_id\tsample_id\tddg_label\n" + "".join(f"{s}\t{sid}\t{v}\n" for s, sid, v in rows), encoding="utf-8")
    print(f"wrote {out.relative_to(ROOT)}  ({len(rows)} labels)")

    digest = hashlib.sha256("".join(f"{s}\t{v}\n" for s, _, v in rows).encode()).hexdigest()
    want = (DATA / "expected" / "labels.sha256").read_text().split()[0]
    if digest == want:
        print(f"label checksum OK  {digest}")
        return 0
    print(f"LABEL CHECKSUM MISMATCH  got {digest}\n                        want {want}", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
