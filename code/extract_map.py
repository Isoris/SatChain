"""Read-only: for each pipeline script, list header, argparse arguments + defaults, environment switches, UPPERCASE constants,
literal table names (*.tsv/*.bed/*.fa) and the other local modules it imports. Source of the PIPELINE_MAP appendix."""
import ast, io, os, re, sys, hashlib, time

SC = 'F:/data/SatChain_classify/satchain'
C9b = 'C:/satchain_v4.9b_2026-11-22/code'
EX = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras'


def src(p):
    return io.open(p, encoding='utf-8', errors='replace').read()


def info(p):
    s = src(p)
    out = dict(path=p, lines=s.count('\n') + 1, md5=hashlib.md5(open(p, 'rb').read()).hexdigest()[:8],
               mtime=time.strftime('%Y-%m-%d', time.localtime(os.path.getmtime(p))))
    try:
        t = ast.parse(s)
    except SyntaxError as e:
        out['error'] = str(e)
        return out
    out['doc'] = (ast.get_docstring(t) or '').strip()
    if not out['doc']:
        out['doc'] = '\n'.join(l.lstrip('# ') for l in s.split('\n')[:25] if l.startswith('#') and not l.startswith('#!'))
    args, env, const, mods = [], [], [], set()
    for n in ast.walk(t):
        if isinstance(n, ast.Call):
            f = ast.unparse(n.func)
            if f.endswith('add_argument'):
                names = [a.value for a in n.args if isinstance(a, ast.Constant)]
                kw = {k.arg: ast.unparse(k.value) for k in n.keywords if k.arg in ('default', 'action', 'required', 'choices', 'nargs')}
                args.append((' '.join(map(str, names)), kw))
            if f in ('os.environ.get', 'os.getenv') and n.args and isinstance(n.args[0], ast.Constant):
                env.append((n.args[0].value, ast.unparse(n.args[1]) if len(n.args) > 1 else 'unset'))
        if isinstance(n, ast.Import):
            mods.update(a.name for a in n.names)
        if isinstance(n, ast.ImportFrom) and n.module:
            mods.add(n.module)
    for n in t.body:
        if isinstance(n, ast.Assign):
            for tg in n.targets:
                names = [tg] if isinstance(tg, ast.Name) else (tg.elts if isinstance(tg, ast.Tuple) else [])
                if names and all(isinstance(x, ast.Name) and x.id.isupper() for x in names):
                    v = ast.unparse(n.value)
                    if re.search(r'\d', v) and len(v) < 90 and not re.search(r'[A-Za-z]:/|/mnt/', v):
                        const.append(f"{', '.join(x.id for x in names)} = {v}")
    local = {f[:-3] for d in (os.path.dirname(p), SC, C9b) if os.path.isdir(d) for f in os.listdir(d) if f.endswith('.py')}
    out.update(args=args, env=sorted(set(env)), const=const, imports=sorted(m for m in mods if m in local),
               tables=sorted(set(re.findall(r"['\"/{}]([A-Za-z0-9_\-{}]+\.(?:tsv\.gz|tsv|bed|fa|json|hmm))\b", s)))[:40])
    return out


def dump(p, full_doc=False, doc_lines=14):
    i = info(p)
    print(f"\n##### {os.path.basename(p)}  [{i['lines']} lines, md5 {i['md5']}, {i['mtime']}]")
    if 'error' in i:
        print('PARSE ERROR', i['error']); return
    d = i['doc'].split('\n')
    print('\n'.join(d if full_doc else d[:doc_lines]))
    if i['args']:
        print('ARGS: ' + '; '.join(n + (f" [{', '.join(f'{k}={v}' for k, v in kw.items())}]" if kw else '') for n, kw in i['args']))
    if i['env']:
        print('ENV: ' + '; '.join(f'{k}={v}' for k, v in i['env']))
    if i['const']:
        print('CONST: ' + '; '.join(i['const'][:30]))
    if i['imports']:
        print('IMPORTS: ' + ', '.join(i['imports']))
    if i['tables']:
        print('TABLE NAMES: ' + ', '.join(i['tables']))


if __name__ == '__main__':
    base = {'SC': SC, 'C': C9b, 'EX': EX, 'V45': 'F:/data/satellite_FISH/pipeline_v4_5_fixed/scripts'}
    n = int(os.environ.get('DOCLINES', '14'))
    for a in sys.argv[1:]:
        k, rel = a.split(':', 1)
        dump(f'{base[k]}/{rel}', doc_lines=n)
