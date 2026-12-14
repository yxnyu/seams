"""Our card arms vs Flex ddG / FoldX / StaB-ddG (predictions shipped in LDeng0205/StaB-ddG, commit b19a5d72637a6b581b16f38af39383658e5ae1a5)
on the SAME variants.

RULES FIXED BEFORE ANY CARD-vs-BASELINE NUMBER WAS LOOKED AT
 R1 key        = (#Pdb, Mutation(s)_cleaned), single substitutions; all 3,945 of ours match the SKEMPI file; no duplicate keys in any baseline file.
 R2 label      = OUR ddg_label for every method (RT ln(Kd_mut/Kd_wt), + = weaker binding). The baseline files use the opposite sign
                 (checked: median |our + file ddG| = 0.00008; each file's own prediction correlates positively with its own label), so
                 their prediction is used as -ddG_pred.
 R3 same points= PRIMARY: variants present in all three baseline files (Flex ddG & FoldX & StaB-ddG).  SECONDARY: Flex & FoldX; FoldX alone; StaB alone.
 R4 metrics    = Spearman (primary), Pearson; pooled. Secondary: antibody-antigen subset; mean within-complex Spearman (complexes with >= 10 variants).
 R5 intervals  = bootstrap over whole 60 % clusters (2,000 reps, seed 0); paired differences use the SAME resample. No multiplicity correction.
 R6 arms       = L20 (primary, 'SEAMS' in the draft), then B, L5, L10, O. One run per sample per arm (as in the earlier rounds).
 R7 'advantage'= the paired difference (arm - baseline) has a 95 % interval that excludes 0; otherwise 'tie'. No arm or baseline is tuned or re-run.
usage: python scripts/baselines/compare_baselines.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, EXT, ROOT, load_arm, load_rows  # noqa: E402
import ast, collections, csv, glob, os
import numpy as np
from scipy.stats import rankdata

D = str(EXT)
NB = 2000

def read(path, delim=','):
    with open(path, encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f, delimiter=delim))
def pear(a, b): return float(np.corrcoef(a, b)[0, 1])
def spear(a, b): return pear(rankdata(a), rankdata(b))

rows = load_rows()
ids = [r['S_id'] for r in rows]; N = len(ids)
y = np.array([float(r['ddg_label']) for r in rows]); g = np.array([r['cluster_id_60pct'] for r in rows])
okey = [('_'.join(r['sample_id'].split('_')[:3]), r['sample_id'].split('_')[3]) for r in rows]
cx = np.array([k[0] for k in okey])

def load(prefixes):
    name = {('L20',): 'L20', ('D',): 'L10', ('L5',): 'L5', ('B', 'B2'): 'B'}[tuple(prefixes)]
    d = load_arm(name)
    return np.array([d[s] for s in ids])

ARMS = {'L20': load(['L20']), 'L10': load(['D']), 'L5': load(['L5']), 'B': load(['B', 'B2']), 'O': np.array([float(r['claude_card_masked_v2_pred']) for r in rows])}

def baseline(path, name):
    out = {}
    for r in read(path):
        pdb = r['#Pdb'] or r.get('Name', '')
        mut = r['Mutation(s)_cleaned'] if 'Mutation(s)_cleaned' in r else ','.join(ast.literal_eval(r['Mutation']))
        if name == 'StaB-ddG': mut = ','.join(ast.literal_eval(r['Mutation']))
        if ',' not in mut: out[(pdb, mut)] = -float(r['ddG_pred'])      # R2: flip to our sign convention
    return np.array([out.get(k, np.nan) for k in okey])

BASE = {'Flex ddG': baseline(D + '/flexddg/flexddg.csv', 'Flex ddG'), 'FoldX': baseline(D + '/foldx/foldx.csv', 'FoldX'), 'StaB-ddG': baseline(D + '/stabddg/StaB-ddG.csv', 'StaB-ddG')}
METHODS = {**{k: v for k, v in BASE.items()}, **ARMS}
have = {k: ~np.isnan(v) for k, v in BASE.items()}

HT = {r['#Pdb']: r['Hold_out_type'] for r in read(D + '/skempi/skempi_v2.csv', ';')}
ab = np.array([HT.get(c, '').startswith('AB/AG') for c in cx])

def boot(ix, fns, nb=NB, seed=0):
    cl = g[ix]; uc = sorted(set(cl)); idxs = [ix[np.where(cl == c)[0]] for c in uc]; rng = np.random.default_rng(seed); res = collections.defaultdict(list)
    for _ in range(nb):
        sel = np.concatenate([idxs[i] for i in rng.integers(0, len(uc), len(uc))])
        for k, f in fns.items(): res[k].append(f(sel))
    return {k: tuple(np.percentile(v, [2.5, 97.5])) for k, v in res.items()}

def report(title, ix, names, base_names, extra_note=''):
    print('\n' + '=' * 100); print('%s | n=%d variants, %d clusters, %d complexes %s' % (title, len(ix), len(set(g[ix])), len(set(cx[ix])), extra_note))
    fns = {}
    for m in names:
        v = METHODS[m]
        fns[('S', m)] = lambda s, v=v: spear(v[s], y[s]); fns[('P', m)] = lambda s, v=v: pear(v[s], y[s])
    for a in ARMS:
        if a not in names: continue
        for b in base_names:
            va, vb = METHODS[a], METHODS[b]
            fns[('dS', a, b)] = lambda s, va=va, vb=vb: spear(va[s], y[s]) - spear(vb[s], y[s])
            fns[('dP', a, b)] = lambda s, va=va, vb=vb: pear(va[s], y[s]) - pear(vb[s], y[s])
    ci = boot(ix, fns)
    print('  %-9s | Spearman [95%% CI]        | Pearson [95%% CI]' % 'method')
    for m in names:
        v = METHODS[m]
        print('  %-9s | %.3f [%.3f, %.3f]    | %.3f [%.3f, %.3f]' % (m, spear(v[ix], y[ix]), *ci[('S', m)], pear(v[ix], y[ix]), *ci[('P', m)]))
    print('  paired differences (arm - baseline), * = interval excludes 0:')
    for a in ARMS:
        if a not in names: continue
        for b in base_names:
            va, vb = METHODS[a], METHODS[b]
            ds, dp = spear(va[ix], y[ix]) - spear(vb[ix], y[ix]), pear(va[ix], y[ix]) - pear(vb[ix], y[ix])
            cs, cp = ci[('dS', a, b)], ci[('dP', a, b)]
            print('   %-4s - %-9s dSpearman %+.3f [%+.3f, %+.3f]%s   dPearson %+.3f [%+.3f, %+.3f]%s' % (a, b, ds, *cs, '*' if (cs[0] > 0 or cs[1] < 0) else ' ', dp, *cp, '*' if (cp[0] > 0 or cp[1] < 0) else ' '))

ALL = np.arange(N)
S3 = np.where(have['Flex ddG'] & have['FoldX'] & have['StaB-ddG'])[0]
S2 = np.where(have['Flex ddG'] & have['FoldX'])[0]
SF = np.where(have['FoldX'])[0]; SS = np.where(have['StaB-ddG'])[0]
print('arms loaded from data/predictions | N =', N, '| coverage: Flex %d, FoldX %d, StaB %d | Flex&FoldX %d | all three %d' % (have['Flex ddG'].sum(), have['FoldX'].sum(), have['StaB-ddG'].sum(), len(S2), len(S3)))
print('reference, all 3,945: ' + ' | '.join('%s Spearman %.3f' % (a, spear(v, y)) for a, v in ARMS.items()))

report('PRIMARY: the variants all three baselines cover', S3, ['Flex ddG', 'FoldX', 'StaB-ddG', 'L20', 'L10', 'B', 'O'], ['Flex ddG', 'FoldX', 'StaB-ddG'])
report('SECONDARY 1: Flex ddG & FoldX cover', S2, ['Flex ddG', 'FoldX', 'L20', 'L10', 'L5', 'B', 'O'], ['Flex ddG', 'FoldX'])
report('SECONDARY 2: FoldX covers', SF, ['FoldX', 'L20', 'B', 'O'], ['FoldX'])
report('SECONDARY 3: StaB-ddG covers', SS, ['StaB-ddG', 'L20', 'B', 'O'], ['StaB-ddG'])
ix_ab = np.array([i for i in S2 if ab[i]])
report('SECONDARY 4: antibody-antigen, Flex & FoldX cover', ix_ab, ['Flex ddG', 'FoldX', 'L20', 'B', 'O'], ['Flex ddG', 'FoldX'])
ix_ab_f = np.array([i for i in SF if ab[i]])
report('SECONDARY 5: antibody-antigen, FoldX covers', ix_ab_f, ['FoldX', 'L20', 'B', 'O'], ['FoldX'])

# within-complex ranking (complexes with >= 10 variants inside the Flex & FoldX set)
cnt = collections.Counter(cx[S2]); big = sorted(c for c, n in cnt.items() if n >= 10)
idx = {c: S2[cx[S2] == c] for c in big}; cl_of = {c: g[idx[c][0]] for c in big}; clusters = sorted(set(cl_of.values()))
by_cl = {k: [c for c in big if cl_of[c] == k] for k in clusters}
def mean_rho(cs, v):
    vals = [spear(v[idx[c]], y[idx[c]]) for c in cs if np.std(y[idx[c]]) > 0 and np.std(v[idx[c]]) > 0]
    return float(np.mean(vals))
print('\n' + '=' * 100); print('SECONDARY 6: mean within-complex Spearman, complexes with >= 10 variants inside the Flex & FoldX set | %d complexes, %d variants, %d clusters' % (len(big), sum(cnt[c] for c in big), len(clusters)))
rng = np.random.default_rng(0); boots = [rng.integers(0, len(clusters), len(clusters)) for _ in range(NB)]
names6 = ['Flex ddG', 'FoldX', 'L20', 'B', 'O']; res6 = {m: [] for m in names6}
for b in boots:
    cs = [c for i in b for c in by_cl[clusters[i]]]
    for m in names6: res6[m].append(mean_rho(cs, METHODS[m]))
for m in names6:
    print('  %-9s mean within-complex Spearman %.3f [%.3f, %.3f]' % (m, mean_rho(big, METHODS[m]), *np.percentile(res6[m], [2.5, 97.5])))
for a in ('L20', 'B', 'O'):
    for b in ('Flex ddG', 'FoldX'):
        d = np.array(res6[a]) - np.array(res6[b]); pt = mean_rho(big, METHODS[a]) - mean_rho(big, METHODS[b]); lo, hi = np.percentile(d, [2.5, 97.5])
        print('   %-4s - %-9s %+.3f [%+.3f, %+.3f]%s' % (a, b, pt, lo, hi, '*' if (lo > 0 or hi < 0) else ' '))

# how different are the covered variants from the rest? (is 'same points' an easier subset?)
print('\n' + '=' * 100); print('Covered vs not covered by Flex & FoldX (our arms, Spearman):')
rest = np.setdiff1d(ALL, S2)
for a, v in ARMS.items(): print('   %-4s covered (n=%d) %.3f | not covered (n=%d) %.3f | all %.3f' % (a, len(S2), spear(v[S2], y[S2]), len(rest), spear(v[rest], y[rest]), spear(v, y)))
print('   class mix: covered AB/AG %d of %d (%.1f %%) | not covered AB/AG %d of %d (%.1f %%)' % (ab[S2].sum(), len(S2), 100 * ab[S2].mean(), ab[rest].sum(), len(rest), 100 * ab[rest].mean()))
