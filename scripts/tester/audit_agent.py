"""List every tool call an agent made and flag absolute paths outside the folders it was allowed to touch.

usage: python scripts/tester/audit_agent.py <agent_id> <allowed_prefix> [<allowed_prefix> ...]
needs the Claude Code session transcripts of the run (~/.claude/projects/*/*/subagents); they are not part of this repository.
Reads the sub-agent transcript (read-only). Prints counts, any flagged paths and any bash command mentioning '..'.
"""
import sys, json, re, glob, collections, os

agent, allowed = sys.argv[1], sys.argv[2:]
paths = glob.glob(os.path.expanduser(f'~/.claude/projects/*/*/subagents/agent-{agent}.jsonl'))
if not paths:
    print('transcript not found'); sys.exit(1)
calls = []
for line in open(paths[0]):
    try: d = json.loads(line)
    except Exception: continue
    c = (d.get('message') or {}).get('content')
    if not isinstance(c, list): continue
    for b in c:
        if isinstance(b, dict) and b.get('type') == 'tool_use':
            calls.append((b['name'], b['input']))
print('transcript', paths[0].split('/')[-1], 'tool calls', len(calls), dict(collections.Counter(n for n, _ in calls)))
flag = []
for n, inp in calls:
    s = json.dumps(inp, ensure_ascii=False)
    for p in re.findall(r'(/[A-Za-z0-9_.\-/]{3,})', s):
        if any(p.startswith(a) for a in allowed): continue
        if p in ('/dev/null', '/bin/sh', '/usr/bin/env') or p.startswith('/tmp/'): continue
        flag.append((n, p))
    if n == 'Bash' and re.search(r'(^|\s)(ls|find|cat|grep|head|tail)\s[^|;&]*\.\.', inp.get('command', '')):
        flag.append((n, 'DOTDOT: ' + inp['command'][:120]))
print('flagged', len(flag))
for f in collections.Counter(flag).most_common(30): print(' ', f)
