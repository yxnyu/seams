"""Why only 900 'common' points? Set sizes and overlaps between our 3,945 variants and the three StaB-ddG baseline files.

Read-only; counts and compositions only, no metric of any card arm.
usage: python scripts/baselines/overlap_audit.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from seams_data import DATA, EXT, ROOT, load_arm, load_rows  # noqa: E402
import ast, collections, csv
import numpy as np

T = str(EXT)
OURS = str(DATA / 'clusters_60pct.tsv')
def read(path, delim=','):
    with open(path, encoding='utf-8-sig', newline='') as f: return list(csv.DictReader(f, delimiter=delim))

sk = read(T + '/skempi/skempi_v2.csv', ';')
ours_rows = read(OURS, '\t')
okey = [('_'.join(r['sample_id'].split('_')[:3]), r['sample_id'].split('_')[3]) for r in ours_rows]; OURS_SET = set(okey)
HT = {r['#Pdb']: r['Hold_out_type'] for r in sk}
cls = lambda pdb: ('AB/AG' if HT.get(pdb, '').startswith('AB/AG') else HT.get(pdb) or 'other')

skey = [(r['#Pdb'], r['Mutation(s)_cleaned']) for r in sk]
sk_single = {k for k in skey if ',' not in k[1]}; sk_multi_rows = sum(',' in k[1] for k in skey)
print('## SKEMPI v2 file: %d rows | single-mutation rows %d (unique keys %d) | multi-mutation rows %d | complexes (#Pdb) %d' % (len(sk), sum(',' not in k[1] for k in skey), len(sk_single), sk_multi_rows, len({k[0] for k in skey})))
print('   ours: %d variants in %d complexes | %d of the unique single keys of SKEMPI are NOT in ours' % (len(OURS_SET), len({k[0] for k in OURS_SET}), len(sk_single - OURS_SET)))

def baseline_keys(path, stab=False):
    rows = read(path); keys = []
    for r in rows:
        mut = ','.join(ast.literal_eval(r['Mutation'])) if stab else r['Mutation(s)_cleaned']
        keys.append((r['#Pdb'], mut))
    return keys
B = {'Flex ddG': baseline_keys(T + '/flexddg/flexddg.csv'), 'FoldX': baseline_keys(T + '/foldx/foldx.csv'), 'StaB-ddG': baseline_keys(T + '/stabddg/StaB-ddG.csv', True)}

print('\n## each baseline file against ours')
print('  %-9s %6s %7s %6s | singles in ours %-14s | singles NOT in ours | ours covered' % ('file', 'rows', 'singles', 'multi', ''))
SINGLES = {}
for name, keys in B.items():
    singles = {k for k in keys if ',' not in k[1]}; SINGLES[name] = singles
    inn = singles & OURS_SET
    print('  %-9s %6d %7d %6d | %4d (%.1f %% of its singles) | %4d | %4d of %d (%.1f %%)' % (name, len(keys), len(singles), len(keys) - len(singles), len(inn), 100 * len(inn) / len(singles), len(singles - OURS_SET), len(inn), len(OURS_SET), 100 * len(inn) / len(OURS_SET)))
print('  nesting: StaB singles inside FoldX singles: %d of %d | Flex singles inside FoldX singles: %d of %d | StaB inside Flex: %d of %d' % (
    len(SINGLES['StaB-ddG'] & SINGLES['FoldX']), len(SINGLES['StaB-ddG']), len(SINGLES['Flex ddG'] & SINGLES['FoldX']), len(SINGLES['Flex ddG']), len(SINGLES['StaB-ddG'] & SINGLES['Flex ddG']), len(SINGLES['StaB-ddG'])))
common = SINGLES['Flex ddG'] & SINGLES['FoldX'] & SINGLES['StaB-ddG']
print('  singles in all three files: %d | of which in ours: %d' % (len(common), len(common & OURS_SET)))

print('\n## the singles of each file that are NOT in our 3,945: are they in SKEMPI at all, and is their complex in ours?')
our_pdbs = {k[0] for k in OURS_SET}
for name, s in SINGLES.items():
    miss = s - OURS_SET
    in_sk = sum(k in sk_single for k in miss); cx_in = sum(k[0] in our_pdbs for k in miss)
    top = collections.Counter(k[0] for k in sorted(miss)).most_common(5)
    print('  %-9s %4d not in ours | %d of them are single rows of SKEMPI v2 | %d sit in a complex that IS in ours | top complexes: %s' % (name, len(miss), in_sk, cx_in, top))

print('\n## our 3,945 not covered by FoldX / Flex: complex-level or variant-level?')
for name in ('FoldX', 'Flex ddG', 'StaB-ddG'):
    cov = collections.Counter(); tot = collections.Counter()
    for k in OURS_SET:
        tot[k[0]] += 1; cov[k[0]] += k in SINGLES[name]
    zero = [c for c in tot if cov[c] == 0]; full = [c for c in tot if cov[c] == tot[c]]; part = [c for c in tot if 0 < cov[c] < tot[c]]
    print('  %-9s complexes: %d with NO variant covered (%d variants), %d fully covered (%d variants), %d partly covered (%d of %d variants covered)' % (
        name, len(zero), sum(tot[c] for c in zero), len(full), sum(tot[c] for c in full), len(part), sum(cov[c] for c in part), sum(tot[c] for c in part)))

print('\n## class mix (SKEMPI Hold_out_type) of our variants and of each covered subset')
def mix(keys):
    c = collections.Counter(cls(k[0]) for k in keys); n = len(keys)
    return ' | '.join('%s %d (%.0f%%)' % (a, c[a], 100 * c[a] / n) for a in ('other', 'Pr/PI', 'AB/AG', 'TCR/pMHC') if c[a])
print('  ours (3,945)            : ' + mix(list(OURS_SET)))
for name in ('FoldX', 'Flex ddG', 'StaB-ddG'): print('  %-24s: %s' % (name + ' ∩ ours (%d)' % len(SINGLES[name] & OURS_SET), mix(list(SINGLES[name] & OURS_SET))))
print('  all three ∩ ours (%d)   : %s' % (len(common & OURS_SET), mix(list(common & OURS_SET))))
cc = collections.Counter(k[0] for k in sorted(common & OURS_SET))
print('  common set: %d complexes; the 6 largest: %s' % (len(cc), cc.most_common(6)))
