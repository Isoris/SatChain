#!/usr/bin/env python3
"""speed_scan.py (NEW 2026-12-18): reads EVERY python script of code/ (syntax tree, nothing is run) and lists places that are often slow.
A hit is a place to look at, not a proven loss: whether it matters depends on how often the line runs. Scripts are ranked by the recorded
minutes of the steps that call them (--run), so a hit in a script that runs in seconds stays at the bottom.

Patterns
  table_row_loop        pandas iterrows / itertuples / apply(axis=1): one python call per row
  grow_in_loop          pandas concat / append or numpy append / concatenate / vstack inside a loop: copies everything at every step
  subprocess_in_loop    a program started once per item
  file_read_in_loop     open / read_csv / json.load inside a loop inside another loop
  regex_in_loop         re.compile, or re.* with a pattern that is not a constant, inside a loop
  list_search_in_loop   `x in [list literal built in the function]`, .index() or .count() inside a nested loop
  deep_python_loop      three or more nested for / while loops
  alignment_in_loop     edlib.align or a pairwise aligner inside a nested loop
  sort_in_loop          sorted / .sort inside a nested loop
Columns workers_in_script (a pool is made in the script) and reads_big_table (name of a copy-level or locus-level table in the script).
usage: speed_scan.py [--run RUN_ROOT] --out DIR     -> SPEED_SCAN_HITS.tsv, SPEED_SCAN_SCRIPTS.tsv"""
import argparse, ast, collections, csv, glob, json, os, re, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, 'tools')); import freeze_lib as F
BIG = ('03_monomer_copies', 'locus_objects', 'feature_layers', 'interval_labels', '01_trf_calls', 'COMBINED_LIBRARY', 'scan57')
LOOP = (ast.For, ast.While, ast.AsyncFor); COMP = (ast.ListComp, ast.SetComp, ast.DictComp, ast.GeneratorExp)


def dotted(n):
    out = []
    while isinstance(n, ast.Attribute): out.append(n.attr); n = n.value
    return '.'.join(reversed(out + [n.id if isinstance(n, ast.Name) else '()']))


def scan(src):
    tree = ast.parse(src); lines = src.splitlines(); hits = []; mods = {}
    for n in ast.walk(tree):
        if isinstance(n, ast.Import): mods.update({(a.asname or a.name).split('.')[0]: a.name for a in n.names})
        elif isinstance(n, ast.ImportFrom): mods.update({a.asname or a.name: f'{n.module}.{a.name}' for a in n.names})
    def hit(k, n, d): hits.append((k, n.lineno, d, lines[n.lineno - 1].strip()[:160]))
    def go(n, d, fn):
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.Lambda)): d, fn = 0, getattr(n, 'name', '<lambda>')
        if isinstance(n, LOOP):
            d += 1
            if d == 3: hit('deep_python_loop', n, d)
        if isinstance(n, COMP): d += len(n.generators)
        if isinstance(n, ast.Call):
            name = dotted(n.func); root = name.split('.')[0]; last = name.split('.')[-1]; full = mods.get(root, root) + name[len(root):]
            if last in ('iterrows', 'itertuples') or (last == 'apply' and any(k.arg == 'axis' and getattr(k.value, 'value', 0) == 1 for k in n.keywords)): hit('table_row_loop', n, d)
            if d >= 1:
                if full in ('pandas.concat', 'numpy.append', 'numpy.concatenate', 'numpy.vstack', 'numpy.hstack', 'numpy.r_'): hit('grow_in_loop', n, d)
                if full.startswith('subprocess.') and last in ('run', 'call', 'Popen', 'check_output', 'check_call') or full == 'os.system': hit('subprocess_in_loop', n, d)
                if full == 're.compile' or (full.startswith('re.') and last in ('match', 'search', 'sub', 'findall', 'fullmatch', 'split', 'finditer') and n.args and not isinstance(n.args[0], ast.Constant)): hit('regex_in_loop', n, d)
            if d >= 2:
                if name == 'open' or last in ('read_csv', 'read_table') or full in ('json.load', 'gzip.open'): hit('file_read_in_loop', n, d)
                if isinstance(n.func, ast.Attribute) and last in ('index', 'count') and len(n.args) == 1: hit('list_search_in_loop', n, d)
                if full.startswith('edlib.') or last in ('globalxx', 'localms', 'globalms'): hit('alignment_in_loop', n, d)
                if name == 'sorted' or last == 'sort': hit('sort_in_loop', n, d)
        for c in ast.iter_child_nodes(n): go(c, d, fn)
    go(tree, 0, ''); pool = bool(re.search(r'ProcessPoolExecutor|multiprocessing|ThreadPoolExecutor|\bPool\(|joblib', src)); return sorted(set(hits), key=lambda h: h[1]), pool, [b for b in BIG if b in src]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--run'); ap.add_argument('--out', required=True); a = ap.parse_args()
    code = os.path.join(ROOT, 'code'); mins, steps = collections.Counter(), collections.defaultdict(set); clo = {}
    for p in glob.glob(os.path.join(a.run, 'logs', 'done', '*.json')) if a.run else []:
        with open(p, encoding='utf-8') as fh: d = json.load(fh)
        direct = {m for c in d['cmds'] for t in c for m in re.findall(r'/code/([\w./-]+\.(?:py|sh))', t.replace('\\', '/'))}; k = tuple(sorted(direct))
        if k not in clo: clo[k] = {os.path.relpath(x, code).replace('\\', '/') for x in F.closure([os.path.join(code, x) for x in k if os.path.isfile(os.path.join(code, x))], code)}
        for s in clo[k]: mins[s] += d['minutes']; steps[s].add(d['stage'])
    H, S, bad = [], [], []
    for p in sorted(glob.glob(os.path.join(code, '**', '*.py'), recursive=True)):
        s = os.path.relpath(p, code).replace('\\', '/')
        with open(p, encoding='utf-8', errors='replace') as fh: src = fh.read()
        try: h, pool, big = scan(src)
        except (SyntaxError, RecursionError) as e: bad.append((s, type(e).__name__)); continue
        c = collections.Counter(x[0] for x in h); S.append([s, round(mins[s], 1), ';'.join(sorted(steps[s])[:12]), len(h), ';'.join(f'{k}={v}' for k, v in c.most_common()), 'yes' if pool else 'no', ';'.join(big), src.count('\n')])
        H += [[s, round(mins[s], 1), *x] for x in h]
    os.makedirs(a.out, exist_ok=True)
    for f, head, rows in (('SPEED_SCAN_SCRIPTS.tsv', ['script', 'minutes_of_steps_that_load_it', 'steps', 'hits', 'patterns', 'workers_in_script', 'reads_big_table', 'lines'], S), ('SPEED_SCAN_HITS.tsv', ['script', 'minutes_of_steps_that_load_it', 'pattern', 'line', 'loop_depth', 'text'], H)):
        with open(os.path.join(a.out, f), 'w', encoding='utf-8', newline='') as fh: x = csv.writer(fh, delimiter='\t', lineterminator='\n'); x.writerow(head); x.writerows(sorted(rows, key=lambda r: -r[1]))
    t = collections.Counter(h[2] for h in H); print(f'{len(S)} scripts read, {len(bad)} not readable {bad[:5]}; {sum(r[1] > 0 for r in S)} of them belong to recorded steps; {len(H)} places: ' + ', '.join(f'{k} {v}' for k, v in t.most_common()))


if __name__ == '__main__': main()
