"""Merge the per-batch prediction files written by submit.py into one table per arm (the format of data/predictions/*.tsv).

usage: python scripts/tester/merge_predictions.py --preds-dir runs/exp/preds --prefix B --prefix B2 --out data/predictions/B.tsv
  --prefix picks the files  pred__<prefix>_b*.tsv  (the arm B of the study is the union of the prefixes B and B2; L10 was run under the prefix D).
"""
import argparse, csv, glob, sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, read_tsv  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--preds-dir', type=Path, required=True)
    ap.add_argument('--prefix', action='append', required=True)
    ap.add_argument('--out', type=Path, required=True)
    a = ap.parse_args()
    sample_of = {r['S_id']: r['sample_id'] for r in read_tsv(DATA / 'alias_S_to_sample_id.tsv')}
    merged = {}
    for p in a.prefix:
        for fn in sorted(glob.glob(str(a.preds_dir / f'pred__{p}_b*.tsv'))):
            batch = Path(fn).stem.replace('pred__', '')
            for r in csv.DictReader(open(fn), delimiter='\t'):
                if r['sample_id'] in merged: sys.exit(f'duplicate prediction for {r["sample_id"]}')
                merged[r['sample_id']] = (r['pred_ddg'], batch)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, 'w') as f:
        f.write('S_id\tsample_id\tpred_ddg\tbatch\n')
        for s in sorted(merged): f.write(f'{s}\t{sample_of[s]}\t{merged[s][0]}\t{merged[s][1]}\n')
    print(f'{len(merged)} predictions -> {a.out}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
