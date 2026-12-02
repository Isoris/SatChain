#!/usr/bin/env python3
"""step03_config.py (SatChain v5.0, 2026-12-03): the selected configuration of step 03, read and enforced.

Record: config/selected_configuration.toml (configuration name, exact values, md5 of every code file, fingerprint, calibration evidence,
scorecard, limitations, approval). The FINGERPRINT is the sha256 of exactly three things: [values] (switches), [options] (command-line
options of 03_monomer_copies.py) and [code_md5]. check() compares what a run WOULD use with the record:
  - the record exists, parses, and its own fingerprint is the hash of its own contents
  - the defaults of the code (step03_defaults.py: switches, options, name) = the record
  - the md5 of every code file of the configuration = the record, and no file of step03_defaults.FILES is missing from it
  - no SATCHAIN_* step-03 switch of the process environment or of a stage env has another value
  - approval: approved_by, date, source and approved_fingerprint (= this fingerprint) are all present
A DEVELOPMENT run root (holds DEVELOPMENT_RUN_ROOT.txt; may carry lines SATCHAIN_X=value that replace values) is the only way to run
something else; the driver never accepts it as a run of record. Standard library only (tomllib, or pip's tomli on Python 3.10).

usage: step03_config.py check  [--record R] [--code D]          exit 0 = may start, 11 = refused (every reason is printed)
       step03_config.py env    [--record R] [--code D] [--run-root D]   the shell lines of the launcher (exports, options, name, fingerprint)
       step03_config.py fingerprint [--code D]                    fingerprint and md5 of the code as it is (used to write the record)"""
import ast, hashlib, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
EXTRA_FILES = ('step03_config.py', 'wsl_03_v50.sh')
MARKER = 'DEVELOPMENT_RUN_ROOT.txt'
EXIT_REFUSED = 11


def record_path(code_dir=HERE): return os.path.join(os.path.dirname(os.path.abspath(code_dir)), 'config', 'selected_configuration.toml')


def load_toml(p):
    try: import tomllib as t
    except ImportError:
        try: import tomli as t
        except ImportError: from pip._vendor import tomli as t
    with open(p, 'rb') as fh: return t.load(fh)


def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''): h.update(b)
    return h.hexdigest()


def code_defaults(code_dir=HERE):
    """CONFIG, SWITCHES, OPTIONS, FILES of step03_defaults.py, read from its syntax tree (nothing is executed)"""
    out = {}
    with open(os.path.join(code_dir, 'step03_defaults.py'), encoding='utf-8') as fh: tree = ast.parse(fh.read())
    for n in tree.body:
        if isinstance(n, ast.Assign) and getattr(n.targets[0], 'id', '') in ('CONFIG', 'SWITCHES', 'OPTIONS', 'FILES'): out[n.targets[0].id] = ast.literal_eval(n.value)
    return out


def code_md5(code_dir=HERE):
    """md5 of every file of the configuration; a missing file has the value MISSING"""
    names = tuple(code_defaults(code_dir)['FILES']) + EXTRA_FILES
    return {n: (md5(os.path.join(code_dir, n)) if os.path.isfile(os.path.join(code_dir, n)) else 'MISSING') for n in names}


def fingerprint(values, options, codes):
    t = json.dumps({'values': {k: str(v) for k, v in values.items()}, 'options': {k: str(v) for k, v in options.items()}, 'code_md5': dict(codes)},
                   sort_keys=True, separators=(',', ':'))
    return hashlib.sha256(t.encode('utf-8')).hexdigest()


def check(code_dir=HERE, record=None, envs=()):
    """-> (problems, record dict or None). envs = [(name of the source, dict)] whose SATCHAIN_* step-03 switches would reach step 03"""
    record = record or record_path(code_dir); pr = []
    if not os.path.isfile(record): return [f'no selected-configuration record: {record} does not exist'], None
    try: R = load_toml(record)
    except Exception as e: return [f'{record} does not parse ({type(e).__name__}: {e})'], None
    val, opt, codes = R.get('values', {}), R.get('options', {}), R.get('code_md5', {}); name = R.get('name', '')
    if not (name and val and opt and codes): pr.append('the record lacks name / [values] / [options] / [code_md5]')
    fp = fingerprint(val, opt, codes)
    if R.get('fingerprint') != fp: pr.append(f'the fingerprint of the record ({str(R.get("fingerprint"))[:16]}) is not the hash of its own values, options and code md5 ({fp[:16]}): the record was edited')
    try: d = code_defaults(code_dir)
    except Exception as e: return pr + [f'{code_dir}/step03_defaults.py cannot be read ({type(e).__name__}: {e})'], R
    if d.get('CONFIG') != name: pr.append(f'configuration name: code {d.get("CONFIG")}, record {name}')
    for what, a, b in (('switch', d.get('SWITCHES', {}), val), ('option', d.get('OPTIONS', {}), opt)):
        for k in sorted(set(a) | set(b)):
            if str(a.get(k, 'absent')) != str(b.get(k, 'absent')): pr.append(f'{what} {k}: the code would use {a.get(k, "absent")}, the approved record says {b.get(k, "absent")}')
    now = code_md5(code_dir)
    for k in sorted(set(now) | set(codes)):
        if now.get(k) != codes.get(k): pr.append(f'code file {k}: md5 {str(now.get(k, "absent"))[:12]}, the approved record says {str(codes.get(k, "absent"))[:12]}')
    for src, e in envs:
        for k in sorted(e):
            if k in val and str(e[k]) != str(val[k]): pr.append(f'{src} sets {k}={e[k]}, the approved record says {val[k]}')
            elif k == 'SATCHAIN_SD_CACHE' and e[k]: pr.append(f'{src} sets SATCHAIN_SD_CACHE: no cache of decomposition rows in production')
    A = R.get('approval', {}); miss = [k for k in ('approved_by', 'date', 'source', 'approved_fingerprint') if not str(A.get(k, '')).strip()]
    if miss: pr.append('the record has no complete approval: missing ' + ', '.join(miss))
    elif A['approved_fingerprint'] != R.get('fingerprint') or A['approved_fingerprint'] != fp:
        pr.append(f'the approval is for fingerprint {A["approved_fingerprint"][:16]}, the record has {fp[:16]}')
    return pr, R


def summary(code_dir=HERE, record=None, envs=()):
    """the fields of the record for the freeze manifest and the run receipt, with the result of the check"""
    record = record or record_path(code_dir); pr, R = check(code_dir, record, envs); R = R or {}
    return dict(record=record.replace('\\', '/'), record_sha256=hashlib.sha256(open(record, 'rb').read()).hexdigest() if os.path.isfile(record) else '', check='PASS' if not pr else 'REFUSED', problems=pr, name=R.get('name', ''),
                fingerprint=R.get('fingerprint', ''), values=R.get('values', {}), options=R.get('options', {}), code_md5=R.get('code_md5', {}), tools=R.get('tools', {}),
                evidence=R.get('evidence', []), scorecard=R.get('scorecard', {}), limitations=R.get('limitations', {}), approval=R.get('approval', {}))


def is_development(run_root): return bool(run_root) and os.path.isfile(os.path.join(run_root, MARKER))


def env_lines(code_dir, record, run_root):
    """shell lines for the launcher: (lines, problems)"""
    dev = is_development(run_root); pr, R = ([], None) if dev else check(code_dir, record)
    if pr: return [], pr
    d = code_defaults(code_dir); val = dict(R['values'] if R else d['SWITCHES']); opt = dict(R['options'] if R else d['OPTIONS']); codes = code_md5(code_dir)
    if dev:
        with open(os.path.join(run_root, MARKER), encoding='utf-8') as fh:
            for l in fh:
                k, s, v = l.strip().partition('=')
                if s and k in val: val[k] = v.strip()
                elif s and k.startswith('SATCHAIN_'): return [], [f'{MARKER}: {k} is not a switch of step 03']
    fp = fingerprint(val, opt, codes); name = 'DEVELOPMENT' if dev else R['name']
    o = []
    for k, v in opt.items():
        if isinstance(v, bool): o.append(f'--{k}' if v else f'--no-{k}')
        else: o.append(f'--{k} {v}')
    o.sort(key=lambda x: ['--min-array-bp', '--pool-low', '--kmer-rescue', '--sd-big-threads', '--edge-fix', '--split-multiples'].index(x.split()[0].replace('--no-', '--')))
    L = [f'export {k}="{v}"' for k, v in val.items()] + [f'CONFIG_NAME="{name}"', f'CONFIG_FP="{fp}"', f'S03_OPTIONS="{" ".join(o)}"', f'SWITCH_KEYS="{" ".join(val)}"']
    t = (R or {}).get('tools', {})
    L += [f'TOOL_DP_MD5="{t.get("dp_md5", "")}"', f'TOOL_MODEL_MD5="{t.get("model_md5", "")}"']
    return L, []


def main(argv):
    if not argv or argv[0] not in ('check', 'env', 'fingerprint'): print(__doc__); return 2
    g = lambda k, dflt: argv[argv.index(k) + 1] if k in argv else dflt
    code = os.path.abspath(g('--code', HERE)); rec = g('--record', None) or record_path(code)
    if argv[0] == 'fingerprint':
        d = code_defaults(code); c = code_md5(code); print(json.dumps(dict(name=d['CONFIG'], values=d['SWITCHES'], options=d['OPTIONS'], code_md5=c, fingerprint=fingerprint(d['SWITCHES'], d['OPTIONS'], c)), indent=1)); return 0
    if argv[0] == 'check':
        pr, R = check(code, rec, [('the environment', dict(os.environ))])
        if pr: print('!! SELECTED CONFIGURATION REFUSED:\n' + '\n'.join('   ' + p for p in pr)); return EXIT_REFUSED
        print(f'selected configuration {R["name"]} fingerprint {R["fingerprint"]} approved by {R["approval"]["approved_by"]} {R["approval"]["date"]}'); return 0
    L, pr = env_lines(code, rec, g('--run-root', ''))
    if pr: print('!! SELECTED CONFIGURATION REFUSED:\n' + '\n'.join('   ' + p for p in pr), file=sys.stderr); return EXIT_REFUSED
    print('\n'.join(L)); return 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
