"""When a tester agent declines to run submit.py (it says it is 'read-only') but returns its predictions in its final message:
take the numbers from that agent's own transcript (not from the HTML-escaped notification) and pass them, unchanged, through the same
validating wrapper.  Disclose every use in RESULTS_lines.md.

usage: python scripts/tester/submit_from_transcript.py "B2 batch 17" B2_b17
needs the Claude Code session folder of the run: $CLAUDE_SUBAGENT_DIR (its <session>/subagents folder) and $SEAMS_RUN_DIR. Not exercised in this repository.
"""
import glob, json, os, re, subprocess, sys
from pathlib import Path

META = os.environ['CLAUDE_SUBAGENT_DIR'].rstrip('/') + '/'
EXP = str(Path(os.environ.get('SEAMS_RUN_DIR', Path(__file__).resolve().parents[2] / 'runs' / 'exp')).resolve()) + '/'
desc, name = sys.argv[1], sys.argv[2]
jl = [f[:-10] + '.jsonl' for f in glob.glob(META + '*.meta.json') if json.load(open(f)).get('description') == desc]
assert len(jl) == 1, f'expected one agent with description {desc!r}, found {len(jl)}'
final = None
for line in open(jl[0], encoding='utf-8', errors='replace'):
    try: o = json.loads(line)
    except ValueError: continue
    m = o.get('message') or {}
    if m.get('role') == 'assistant' and isinstance(m.get('content'), list):
        t = [b.get('text', '') for b in m['content'] if isinstance(b, dict) and b.get('type') == 'text']
        if t: final = '\n'.join(t)
rows = re.findall(r'^(S\d{5})[ \t]+(-?\d+(?:\.\d+)?)[ \t]*$', final or '', re.M)
print(f'{desc}: {len(rows)} prediction rows found in the agent\'s final message, {len(set(r[0] for r in rows))} distinct ids')
tsv = 'sample_id\tpred_ddg\n' + ''.join(f'{s}\t{v}\n' for s, v in rows)
p = subprocess.run([sys.executable, '-I', EXP + 'submit.py', name], input=tsv, capture_output=True, text=True)
print(p.stdout.strip(), p.stderr.strip()[-300:])
