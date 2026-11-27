"""build_register.py: every file of code/ ACCOUNTED FOR, and CHANGES.md. Generated, never typed.
  docs/SCRIPT_REGISTER.tsv   one row per file: state (wired / module of a wired stage / optional / decision / external / lane / retired /
                             v5.0 tool), the stage(s) that call it, where it came from, whether it was edited, the reason
  CHANGES.md                 for every file: source path, md5 of the source, md5 now, what changed (from tools/EDITS.tsv)
State of a file = the strongest state of the stages whose commands (or whose 'reason' text) name it; a module imported, directly or
through other modules, by such a script inherits that state. Everything else is a LANE script: in the tree, reached by no stage; its
recommendation comes from the review tables (review/G*_contracts.tsv, first sentence of the notes).
usage: python -B -P -X utf8 tools/build_register.py"""
import collections, csv, hashlib, os, re, sys, tomllib
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code')
csv.field_size_limit(1 << 30)
RANK = ['wired', 'optional', 'decision', 'external', 'retired']
NEW = {'satchain_v5.py': 'the driver', 'sc5.py': 'config access for stage code', 'sizerule.py': 'the one size and routing rule', 'fork_route.py': 'the fork', 'xsp_library.py': 'cross-species library',
       'locus_table.py': 'the merge', 'gates_v50.py': 'gates, genome-parametric', 'stage_tools.py': 'glue steps of the old shell drivers', 'wsl_03_v50.sh': 'step-03 launcher', 'e_compound_scan.py': 'compound scan from the fork table'}


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


def rd(p):
    return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t')) if os.path.exists(p) else []


files = []
for dp, dn, fn in os.walk(CODE):
    dn[:] = [d for d in dn if d != '__pycache__']
    for f in fn:
        if f.endswith(('.py', '.sh', '.R')): files.append(os.path.relpath(os.path.join(dp, f), CODE).replace(os.sep, '/'))
files.sort()
stages = tomllib.load(open(os.path.join(ROOT, 'dag', 'stages.toml'), 'rb'))['stage']
state, used_by = {}, collections.defaultdict(list)
def mark(f, st, sid):
    if f not in files: return
    used_by[f].append(sid)
    if f not in state or RANK.index(st) < RANK.index(state[f]): state[f] = st
for s in stages:
    for c in s.get('cmds', []):
        for t in c:
            m = re.search(r'\{code\}/([\w./-]+\.(?:py|sh))', t)
            if m: mark(m.group(1), s['state'], s['id'])
    for m in re.finditer(r'([\w-]+\.(?:py|sh))', s.get('reason', '') + ' ' + s.get('title', '') + ' ' + s.get('source', '')):
        for f in files:
            if f == m.group(1) or f.endswith('/' + m.group(1)): mark(f, s['state'] if s['state'] != 'wired' else 'wired', s['id'] + ' (named)') if s['state'] != 'wired' else None
    for m in re.finditer(r'\b([a-z0-9]+)[_*]\*\.py|\(([\w*, .]+\.py[\w*, .]*)\)', s.get('reason', '')):   # patterns like sm0*.py, p1_*
        pass
# patterns named in decision / optional stages
PAT = {'e_periodic': r'^eh_', 'e_hmm': r'^(ehmm_|emsa_)', 'hor': r'^(62_|65_|hor0|hor_)', 'chains': r'^(61|61b|63|64|chains|60a|53c)[_.]', 'supermatrix': r'^(sm0|sv0)', 'recurrence': r'^mp0',
       'v48_layers': r'^(p[13589]_|p4_|family_versions|letter_trees|loss_|ed_levels_figures|build_levels_table|array_versions|positional_pilot)', 'retired_drivers': r'^(run_|wsl_03(?!_v50)|wsl_stop|preflight|gates_v49b|run03)',
       'retired_famnew_blast': r'^(wsl_famnew|double_fa)'}
sid_state = {s['id']: s['state'] for s in stages}
for sid, pat in PAT.items():
    for f in files:
        if re.search(pat, os.path.basename(f)): mark(f, sid_state[sid], sid)
# imports: modules inherit the state of their importers
imp = collections.defaultdict(set); base = {os.path.basename(f)[:-3]: f for f in files if f.endswith('.py') and not f.startswith('upstream_v45/')}
for f0 in ('satchain_v5.py', 'memguard.py'): mark(f0, 'wired', 'driver')
for f0 in files:   # scripts a wired shell launcher calls
    if f0.endswith('.sh') and state.get(f0) == 'wired':
        for m in re.finditer(r'/([\w.-]+\.py)', open(os.path.join(CODE, f0), encoding='utf-8').read()): mark(m.group(1), 'wired', f'called by {f0}')
for f in files:
    if not f.endswith('.py'): continue
    try: src = open(os.path.join(CODE, f), encoding='utf-8', errors='replace').read()
    except OSError: continue
    for m in re.finditer(r'^\s*(?:import|from)\s+([\w.]+)|__import__\(\'(\w+)\'\)|import ([\w, ]+)', src, re.M):
        for name in re.split(r'[,\s]+', (m.group(1) or m.group(2) or m.group(3) or '')):
            name = name.split('.')[0]
            if name in base and base[name] != f: imp[f].add(base[name])
            if name == 'satutils': imp[f] |= {x for x in files if x.startswith('satutils/')}
            if name == 'satutils_contrib': imp[f] |= {x for x in files if x.startswith('satutils_contrib/')}
    for m in re.finditer(r"'(\w+\.py)'", src):
        if m.group(1) in files and m.group(1) != f: imp[f].add(m.group(1))   # exec(open(...)), importlib and subprocess calls of a sibling script
changed = True
while changed:
    changed = False
    for f, mods in imp.items():
        if f not in state: continue
        for m in mods:
            if m not in state or RANK.index(state[f]) < RANK.index(state[m]):
                state[m] = state[f]; used_by[m].append(f'module of {f}'); changed = True
notes = {}
for p in sorted(os.listdir(os.path.join(ROOT, 'review'))):
    if p.endswith('_contracts.tsv'):
        for r in rd(os.path.join(ROOT, 'review', p)):
            n = os.path.basename(r.get('script', '').split(' ')[0])
            if n: notes.setdefault(n, (r.get('notes', '')[:260], p.split('_')[0]))
src = {}
for t in ('SOURCES.tsv', 'SOURCES_lanes.tsv'):
    for r in rd(os.path.join(HERE, t)): src[r['v5_path']] = r
edits = collections.defaultdict(list)
for r in rd(os.path.join(HERE, 'EDITS.tsv')): edits[r['file']].append(r['change'])
rows = []
for f in files:
    b = os.path.basename(f); s = src.get('code/' + f, {}); now = md5(os.path.join(CODE, f)); sm = s.get('source_md5', '')
    if b in NEW and not sm: st, why = state.get(f, 'wired'), 'NEW in v5.0: ' + NEW[b]
    elif b in NEW: st, why = state.get(f, 'wired'), 'v5.0: ' + NEW[b]
    elif f in state: st, why = state[f], ''
    elif f.startswith('upstream_v45/'): st, why = 'optional', 'kept v4.5 script, reached by no v5.0 stage: ' + notes.get(b, ('', ''))[0]
    elif b.startswith(('amb_', 'abl_')): st, why = 'optional', 'NEW in v5.0: ambiguity rule / evidence state / ablation (report-only; docs/SPEC_ambiguity_ablation_v5.0.md)'
    else: st, why = 'lane', notes.get(b, ('side-lane, pilot or helper script: in the tree, reached by no v5.0 stage', ''))[0]
    if not why: why = notes.get(b, ('', ''))[0]
    rows.append(dict(file='code/' + f, state=st, stages=' ; '.join(dict.fromkeys(used_by.get(f, []))), source_tree=s.get('source_tree', 'v5.0' if not sm else ''), source_path=s.get('source_path', ''),
                     source_md5=sm, md5_now=now, edited='new' if not sm else 'yes' if sm != now else 'no', n_edits=len(edits.get(f, [])), why_this_copy=s.get('why_this_copy', ''), other_copies=s.get('other_copies', ''),
                     note=why.replace('\t', ' ').replace('\n', ' ')))
os.makedirs(os.path.join(ROOT, 'docs'), exist_ok=True)
cols = list(rows[0])
with open(os.path.join(ROOT, 'docs', 'SCRIPT_REGISTER.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
    fh.write('\t'.join(cols) + '\n')
    for r in rows: fh.write('\t'.join(str(r[c]) for c in cols) + '\n')
ret = [r for r in rd(os.path.join(HERE, 'SOURCES.tsv')) if r['v5_path'].startswith('retired/')]
c = collections.Counter(r['state'] for r in rows); e = collections.Counter(r['edited'] for r in rows)
L = ['# CHANGES: SatChain v5.0 against the trees it was assembled from', '',
     'Generated by `tools/build_register.py` on 2026-11-25 from `tools/SOURCES.tsv`, `tools/SOURCES_lanes.tsv` and `tools/EDITS.tsv`. Do not edit by hand: rerun the tool.', '',
     f'- Files in `code/`: {len(rows)} ({", ".join(f"{k} {v}" for k, v in c.most_common())}).',
     f'- Unchanged copies: {e["no"]}; edited for v5.0: {e["yes"]}; new files: {e["new"]}. Retired v4.5 scripts, unchanged, in `retired/retired_v45_scripts.zip`: {len(ret)}.',
     '- Version rule: repository > v4.9b > v4.9 > v4.8 fresh > v4.5 by CONTENT (22 names had differing copies), with one override: `array_architecture.py` from the v4.9 tree (the only copy with the 2026-11-24 gap fix).',
     '- Step 03 is frozen: `03_monomer_copies.py`, `v49_fixes.py`, `kmer_rescue.py`, `unit_reduction.py`, `56_path_hmm.py`, `03c_architecture.py` are byte-identical to freeze 2 (`code/step03_freeze/`).',
     '- Every edit was made by a script in `tools/patch_*.py` (exact, counted replacements), so each one can be read and repeated.', '',
     '## Edited files: what changed', '']
for r in rows:
    if r['edited'] == 'yes' or (r['edited'] == 'new' and edits.get(r['file'][5:])):
        L.append(f'### `{r["file"]}`' + (f'  (from `{r["source_path"]}`, md5 {r["source_md5"][:8]} -> {r["md5_now"][:8]})' if r['source_md5'] else '  (new)'))
        for x in dict.fromkeys(edits.get(r['file'][5:], ['edited: see the file header'])): L.append(f'- {x}')
        L.append('')
L += ['## New files', '']
for r in rows:
    if r['edited'] == 'new': L.append(f'- `{r["file"]}` (md5 {r["md5_now"][:8]}): {r["note"]}')
L += ['', '## Every file: source, md5, state', '', '| file | state | source tree | source md5 | md5 now | edited | source path |', '|---|---|---|---|---|---|---|']
for r in rows: L.append(f'| `{r["file"][5:]}` | {r["state"]} | {r["source_tree"]} | {r["source_md5"][:8]} | {r["md5_now"][:8]} | {r["edited"]} | `{r["source_path"]}` |')
L += ['', '## Retired, not in `code/` (unchanged in `retired/retired_v45_scripts.zip`)', '', '| script | source md5 | source path | reason |', '|---|---|---|---|']
for r in ret:
    b = os.path.basename(r['v5_path'].split(':')[-1]); L.append(f'| `{b}` | {r["source_md5"][:8]} | `{r["source_path"]}` | {notes.get(b, ("retired v4.5 script", ""))[0].split("||")[0].strip()} |')
open(os.path.join(ROOT, 'CHANGES.md'), 'w', encoding='utf-8', newline='\n').write('\n'.join(L) + '\n')
print(f'{len(rows)} files: ' + ', '.join(f'{k} {v}' for k, v in c.most_common()) + f'; edited {e["yes"]}, new {e["new"]}, unchanged {e["no"]}')
print('wired files missing from code/:', [t for s in stages if s['state'] == 'wired' for c2 in s.get('cmds', []) for t in c2 if '{code}/' in t and not os.path.exists(os.path.join(CODE, t.split('{code}/')[1]))])
