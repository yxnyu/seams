"""Write tester task files for one variant (B = base card only, D = base + observer lines).

usage: python scripts/tester/make_tasks.py <variant> <cards.json[.gz]> <ids.json> <batch_size> <seed>
  cards.json : {S_id: full card text}   (already includes any extra lines)
  The run folder is $SEAMS_RUN_DIR (default: <repo>/runs/exp); it receives tasks/, preds/, expected.json and a copy of submit.py.
  ids.json   : list of S_ids to run
Task header = the original C-arm header (same numeric hint, no guidance); D adds one neutral sentence.
"""
import gzip, json, os, random, shutil, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
EXP = Path(os.environ.get('SEAMS_RUN_DIR', ROOT / 'runs' / 'exp')).resolve()
SEP = '-' * 60

def header(variant, b, nb, n, name):
    extra = ''
    if not variant.startswith('B'):          # B / B2: base card only; D, L5, L20: cards that end with program-computed lines
        extra = ('\nEach card ends with extra lines computed by a program from the 3D structure (some are model-based estimates, e.g. a mutant side chain placed on the fixed wild-type structure); each line names its quantity.\n')
    return (f"# ddG prediction task -- batch {b} of {nb} ({n} samples)\n\n"
            "Predict the change in binding free energy on mutation, ddG, in kcal/mol, for each\nprotein-protein interface mutation below.\n\n"
            "POSITIVE ddG = the mutation WEAKENS binding. NEGATIVE = it strengthens binding.\nMost values fall between -1 and +3; a strong hotspot can exceed +4.\n\n"
            "Every identifier is an opaque code with no external meaning. All physical\nquantities are real and unaltered. Judge from the physics.\n"
            + extra + "\n"
            "Answer EVERY sample with one number to one decimal place.\n"
            f"Submit your answers, and nothing else, by piping a TSV with header exactly `sample_id\\tpred_ddg` and {n} data rows into:\n  python3 -I {EXP}/submit.py {name}\n"
            "=====================================================================\n\n")

def main(variant, cards_path, ids_path, bs, seed):
    cards = json.load(gzip.open(cards_path, 'rt') if str(cards_path).endswith('.gz') else open(cards_path)); ids = sorted(json.load(open(ids_path)))
    random.Random(seed).shuffle(ids)
    nb = -(-len(ids) // bs); size = -(-len(ids) // nb)          # near-equal batches
    (EXP / 'tasks').mkdir(parents=True, exist_ok=True); (EXP / 'preds').mkdir(exist_ok=True)
    shutil.copy(Path(__file__).with_name('submit.py'), EXP / 'submit.py')
    expf = EXP / 'expected.json'
    expected = json.load(open(expf)) if expf.exists() else {}
    for b in range(nb):
        chunk = ids[b * size:(b + 1) * size]; name = f'{variant}_b{b+1:02d}'
        expected[name] = chunk
        body = ''.join(f'### sample_id: {s}\n{cards[s].rstrip(chr(10))}\n\n{SEP}\n\n' for s in chunk)
        (EXP / 'tasks' / f'task__{name}.md').write_text(header(variant, b + 1, nb, len(chunk), name) + body)
    json.dump(expected, open(expf, 'w'))
    print(variant, 'batches', nb, 'size', size, 'samples', len(ids))

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5])
