"""Exploratory seams_ppi statistics by SKEMPI class. Bootstrap whole clusters within class.
Optional comparison tables are evaluated on the same cases.
"""
import collections, csv, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seams_data import DATA, EXT, load_arm, load_clusters, load_labels, read_tsv, scoring_options  # noqa: E402

def pear(a, b): return float(np.corrcoef(a, b)[0, 1])

names, nb = scoring_options(__doc__, 1000)
Y = load_labels()
CL = load_clusters()
ARMS = {name: load_arm(name) for name in names}
HT = {}
with open(EXT / 'skempi' / 'skempi_v2.csv', encoding='utf-8-sig') as f:
    for r in csv.DictReader(f, delimiter=';'): HT[r['#Pdb']] = r['Hold_out_type']
sid_of = {r['S_id']: r['sample_id'] for r in read_tsv(DATA / 'clusters_60pct.tsv')}
cls = {s: HT.get('_'.join(sid_of[s].split('_')[:3]), '?') for s in sid_of}
groups = collections.defaultdict(list)
for s in sorted(Y): groups[cls[s]].append(s)
print({k: len(v) for k, v in groups.items()})

def stats(ids, name):
    y = np.array([Y[s] for s in ids])
    pred = np.array([ARMS[name][s] for s in ids])
    reference = np.array([ARMS["seams_ppi"][s] for s in ids])
    cl = np.array([CL[s] for s in ids])
    clusters = [np.where(cl == c)[0] for c in sorted(set(cl))]
    rng = np.random.default_rng(0)
    samples = []
    for _ in range(nb):
        ix = np.concatenate([clusters[i] for i in rng.integers(0, len(clusters), len(clusters))])
        if y[ix].std() == 0 or pred[ix].std() == 0:
            continue
        value = pear(pred[ix], y[ix])
        if name != "seams_ppi":
            if reference[ix].std() == 0:
                continue
            value -= pear(reference[ix], y[ix])
        samples.append(value)
    lo, hi = np.percentile(samples, [2.5, 97.5]) if samples else (np.nan, np.nan)
    label = "Pearson" if name == "seams_ppi" else "delta vs seams_ppi"
    print(f"{name} n={len(ids)} clusters={len(clusters)} Pearson={pear(pred,y):.3f} "
          f"MAE={np.abs(pred-y).mean():.3f} {label} 95% CI [{lo:.3f}, {hi:.3f}]")


for k in sorted(groups, key=lambda k: -len(groups[k])):
    print(k or "other")
    for name in names:
        stats(groups[k], name)
