"""check_wiring.py: the DAG against the CODE, by program. For every wired stage the file names its scripts mention (string literals
ending in a data extension, in the script and in the sibling modules it imports) are compared with what dag/stages.toml declares.
  review/WIRING_static.tsv     one row per (stage, file name): how the script uses it (read / write) and how the DAG declares it
      read_declared            fine
      read_from_upstream       read, not declared, but an upstream stage declares it as output (add it to inputs: cosmetic)
      READ_FROM_NON_UPSTREAM   read, and the only stages that write it are NOT upstream: an order problem or a missing 'after'
      read_unknown_producer    read, declared by no stage (an input of record, an optional file, or a name built at run time)
      DECLARED_NOT_IN_CODE     declared as input, the name never appears in the stage's code (a folder argument can explain it)
      write_declared / write_not_declared
      DECLARED_OUTPUT_NOT_IN_CODE   declared as output, the name never appears in the code
  review/WIRING_consumers.tsv  one row per declared output: the stages that declare it as input. An output with no consumer, or a
      stage whose outputs are consumed only by a gate, is how a 'side branch' shows up (the fork before 2026-11-26).
Static and approximate: names built with f-strings from variables are normalised ({G} / {g} / {tag} -> *), names passed only as
arguments are invisible. It finds candidates for a human or a second reader; it proves nothing by silence.
usage: python -B -P -X utf8 tools/check_wiring.py"""
import collections, os, re, tomllib
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); REV = os.path.join(ROOT, 'review')
EXT = r'(?:tsv|tsv\.gz|bed|bed\.gz|fa|fai|txt|pkl|pkl\.gz|json|npy|gff3\.gz|md5|pdf|png)'
LIT = re.compile(r'''(?P<q>['"])(?P<s>[^'"\n]*?[\w}*]\.''' + EXT + r''')(?P=q)''')
WR = re.compile(r'''open\([^)]*['"][wa]b?['"]|['"]w['"]\s*,|write_table|write_tsv|\.to_csv|savefig|wr\(|W\(|json\.dump|np\.save|PdfPages|shutil\.copy|os\.replace''')
st = tomllib.load(open(os.path.join(ROOT, 'dag', 'stages.toml'), 'rb'))['stage']; by = {s['id']: s for s in st}
def norm(x):
    x = os.path.basename(x.replace('\\', '/').lstrip('?'))
    if x.startswith('@each:'): x = x[6:]
    x = os.path.basename(x)
    return re.sub(r'\{[^}]*\}', '*', x)
def anc(i, memo={}):
    if i not in memo:
        memo[i] = set()
        for d in by[i].get('after', []): memo[i] |= {d} | anc(d)
    return memo[i]
mods = {f[:-3]: f for f in os.listdir(CODE) if f.endswith('.py')}
def sources(script, seen=None):
    seen = seen or set()
    if script in seen or not os.path.exists(os.path.join(CODE, script)): return seen
    seen.add(script)
    if script.endswith('.py'):
        t = open(os.path.join(CODE, script), encoding='utf-8', errors='replace').read()
        for m in re.finditer(r'^\s*(?:import|from)\s+([\w., ]+)', t, re.M):
            for n in re.split(r'[,\s]+', m.group(1)):
                n = n.split('.')[0]
                if n in mods and n not in ('sc5', 'satpaths'): sources(mods[n], seen)
        for m in re.finditer(r"(\w+)\.py", t):
            if m.group(1) + '.py' in mods.values() and ('exec(open' in t or 'importlib' in t) and m.group(1) + '.py' != script: sources(m.group(1) + '.py', seen)
    else:
        t = open(os.path.join(CODE, script), encoding='utf-8', errors='replace').read()
        for m in re.finditer(r'/([\w.-]+\.py)', t): sources(m.group(1), seen)
    return seen
def literals(script):
    R, W = set(), set()
    for f in sources(script):
        for line in open(os.path.join(CODE, f), encoding='utf-8', errors='replace'):
            if line.lstrip().startswith('#'): continue
            for m in LIT.finditer(line):
                n = norm(re.sub(r'\{[^}]*\}', '*', m.group('s')))
                if len(n) < 6 or n.startswith('*.'): continue
                (W if WR.search(line) else R).add(n)
    return R - W, W
prod = collections.defaultdict(set); cons = collections.defaultdict(set)
for s in st:
    if s['state'] != 'wired': continue
    for o in s.get('outputs', []) + s.get('updates', []): prod[norm(o)].add(s['id'])
    for i in s.get('inputs', []): cons[norm(i)].add(s['id'])
rows = []
import fnmatch
def solid(x): return '.' in x and len(x.replace('*', '').split('.')[0]) >= 3   # a real file name, not a bare template or folder
def match(name, pool): return [p for p in pool if solid(p) and solid(name) and (p == name or fnmatch.fnmatch(name, p) or fnmatch.fnmatch(p, name))]
for s in st:
    if s['state'] != 'wired' or not s.get('cmds'): continue
    scripts = list(dict.fromkeys(t.split('{code}/')[1] for c in s['cmds'] for t in c if '{code}/' in t and t.endswith(('.py', '.sh')) and 'stage_tools.py' not in t and 'gates_v50.py' not in t))
    if not scripts: continue
    R, W = set(), set()
    for sc in scripts:
        r, w = literals(sc); R |= r; W |= w
    din = {norm(x) for x in s.get('inputs', [])}; dout = {norm(x) for x in s.get('outputs', []) + s.get('updates', [])}; up = anc(s['id'])
    for n in sorted(R):
        if match(n, din): kind = 'read_declared'
        elif match(n, dout) or match(n, W): continue
        else:
            ps = set().union(*[prod[p] for p in match(n, prod)]) if match(n, prod) else set()
            if not ps: kind = 'read_unknown_producer'
            elif ps & (up | {s['id']}): kind = 'read_from_upstream'
            else: kind = 'READ_FROM_NON_UPSTREAM'
        rows.append((s['id'], ' ; '.join(scripts), n, kind, ' ; '.join(sorted(set().union(*[prod[p] for p in match(n, prod)]))) if match(n, prod) else ''))
    for n in sorted(W):
        rows.append((s['id'], ' ; '.join(scripts), n, 'write_declared' if match(n, dout) else 'write_not_declared', ''))
    allnames = R | W
    for n in sorted(din):
        if '.' in n and not match(n, allnames) and not n.endswith(('.fa', '.fai', '.bed', '.gz')): rows.append((s['id'], ' ; '.join(scripts), n, 'DECLARED_NOT_IN_CODE', ''))
    for n in sorted(dout):
        if '.' in n and not match(n, allnames): rows.append((s['id'], ' ; '.join(scripts), n, 'DECLARED_OUTPUT_NOT_IN_CODE', ''))
with open(os.path.join(REV, 'WIRING_static.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
    fh.write('stage\tscripts\tfile_name\tfinding\tproducers\n'); [fh.write('\t'.join(r) + '\n') for r in rows]
crow = []
for s in st:
    if s['state'] != 'wired': continue
    users = set()
    for o in s.get('outputs', []) + s.get('updates', []):
        n = norm(o); u = set().union(*[cons[c] for c in match(n, cons)]) - {s['id']} if match(n, cons) else set(); users |= u
        crow.append((s['id'], o, len(u), ' ; '.join(sorted(u))))
    real = {u for u in users if not by[u].get('gate')}
    crow.append((s['id'], '(stage as a whole)', len(real), ' ; '.join(sorted(real)) or ('ONLY GATES' if users else 'NO CONSUMER (end product, or a side branch)')))
with open(os.path.join(REV, 'WIRING_consumers.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
    fh.write('stage\toutput\tn_consuming_stages\tconsuming_stages\n'); [fh.write('\t'.join(map(str, r)) + '\n') for r in crow]
c = collections.Counter(r[3] for r in rows)
print('findings: ' + ', '.join(f'{k} {v}' for k, v in c.most_common()))
for k in ('READ_FROM_NON_UPSTREAM',):
    for r in rows:
        if r[3] == k: print(f'  {k}: {r[0]} reads {r[2]} written by {r[4]}')
print('stages whose outputs no non-gate stage consumes: ' + ', '.join(r[0] for r in crow if r[1] == '(stage as a whole)' and r[2] == 0))
