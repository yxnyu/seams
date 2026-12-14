"""EXPLORATORY (post hoc, not pre-registered): arm O vs arm D (= L10) by SKEMPI complex class (Hold_out_type).
The class column is used only to stratify the report. Cluster bootstrap over 60 %-identity clusters inside each class (1,000 reps, seed 0).
usage: python scripts/score_round1_by_class.py
"""
import collections, csv, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seams_data import DATA, EXT, load_arm, load_clusters, load_labels, read_tsv  # noqa: E402

def pear(a, b): return float(np.corrcoef(a, b)[0, 1])

Y = load_labels(); CL = load_clusters(); ARMS = {'O': load_arm('O'), 'D': load_arm('L10')}
HT = {}
with open(EXT / 'skempi' / 'skempi_v2.csv', encoding='utf-8-sig') as f:
    for r in csv.DictReader(f, delimiter=';'): HT[r['#Pdb']] = r['Hold_out_type']
sid_of = {r['S_id']: r['sample_id'] for r in read_tsv(DATA / 'clusters_60pct.tsv')}
cls = {s: HT.get('_'.join(sid_of[s].split('_')[:3]), '?') for s in sid_of}
groups = collections.defaultdict(list)
for s in sorted(Y): groups[cls[s]].append(s)
print({k: len(v) for k, v in groups.items()})
def stats(ids):
    y = np.array([Y[s] for s in ids]); o = np.array([ARMS['O'][s] for s in ids]); d = np.array([ARMS['D'][s] for s in ids])
    cl = np.array([CL[s] for s in ids]); uc = sorted(set(cl)); idxs = [np.where(cl == c)[0] for c in uc]
    rng = np.random.default_rng(0); diffs = []
    for _ in range(1000):
        ix = np.concatenate([idxs[i] for i in rng.integers(0, len(uc), len(uc))])
        if y[ix].std() > 0 and o[ix].std() > 0 and d[ix].std() > 0: diffs.append(pear(d[ix], y[ix]) - pear(o[ix], y[ix]))
    return len(ids), len(uc), pear(o, y), pear(d, y), pear(d, y) - pear(o, y), np.percentile(diffs, 2.5), np.percentile(diffs, 97.5), np.abs(o - y).mean(), np.abs(d - y).mean()
print('%-10s %5s %4s | Pearson O  D     D-O [95%% CI]          | MAE O   D' % ('class', 'n', 'cl'))
for k in sorted(groups, key=lambda k: -len(groups[k])):
    n, nc, po, pd_, dd, lo, hi, mo, md = stats(groups[k])
    print('%-10s %5d %4d |  %.3f  %.3f  %+.3f [%+.3f, %+.3f]%s | %.2f  %.2f' % (k, n, nc, po, pd_, dd, lo, hi, ' *' if lo > 0 or hi < 0 else '', mo, md))
