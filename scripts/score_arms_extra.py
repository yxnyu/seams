"""Exploratory summaries for seams_ppi and optional comparison tables.
The same resampled clusters are used for paired differences.
"""
import collections, csv, json, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from seams_data import DATA, EXT, load_arm, load_rows, scoring_options
names, NB = scoring_options(__doc__, 1000)

def pear(a, b): return float(np.corrcoef(a, b)[0, 1])
rows = load_rows()
ids = [r['S_id'] for r in rows]; y = np.array([float(r['ddg_label']) for r in rows]); g = np.array([r['cluster_id_60pct'] for r in rows])
def load(name):
    d = load_arm(name)
    return np.array([d[s] for s in ids])
P = {name: load(name) for name in names}

def boot(ix, fns, nb=NB, seed=0):
    cl = g[ix]; uc = sorted(set(cl)); idxs = [ix[np.where(cl == c)[0]] for c in uc]; rng = np.random.default_rng(seed); res = collections.defaultdict(list)
    for _ in range(nb):
        sel = np.concatenate([idxs[i] for i in rng.integers(0, len(uc), len(uc))])
        for k, f in fns.items(): res[k].append(f(sel))
    return {k: (np.percentile(v, 2.5), np.percentile(v, 97.5)) for k, v in res.items()}


def report(title, ix):
    values = dict(P)
    if len(P) > 1:
        values["mean(all)"] = np.mean(list(P.values()), axis=0)
    fns = {name: (lambda s, v=v: pear(v[s], y[s])) for name, v in values.items()}
    for name, v in values.items():
        if name != "seams_ppi":
            fns[name + " minus seams_ppi"] = lambda s, v=v: pear(v[s], y[s]) - pear(P["seams_ppi"][s], y[s])
    ci = boot(ix, fns)
    print(f"{title} n={len(ix)} clusters={len(set(g[ix]))}")
    for label, fn in fns.items():
        print("  %s Pearson %.3f [%.3f, %.3f]" % (label, fn(ix), *ci[label]))


report("All samples", np.arange(len(ids)))
HT = {}
with open(EXT / 'skempi' / 'skempi_v2.csv', encoding='utf-8-sig') as f:
    for r in csv.DictReader(f, delimiter=';'): HT[r['#Pdb']] = r['Hold_out_type']
sid_of = {r['S_id']: r['sample_id'] for r in rows}
cls = np.array([HT.get('_'.join(sid_of[s].split('_')[:3]), '?') or 'other' for s in ids])
for k in sorted(set(cls), key=lambda c: -(cls == c).sum()):
    ix = np.where(cls == k)[0]
    if len(ix) >= 300:
        report(k, ix)

split = DATA / "ids_B1000.json"
if split.is_file():
    subset = set(json.loads(split.read_text()))
    for label, include in (("control subset", True), ("remaining samples", False)):
        ix = np.array([i for i, s in enumerate(ids) if (s in subset) == include])
        if len(ix) > 1:
            report(label, ix)
