"""build_zenodo_v50.py (2026-11-27): the Zenodo deposit folder for SatChain v5.0 (code record). Nothing is uploaded.

Reads this tree, never writes into it. Writes to OUT (default D:/satchain_v5.0_zenodo_2026-11-27):
  SatChain_v5.0_code.zip             code, DAG, config, tools, tests, docs, retired, top-level docs (root folder SatChain_v5.0/)
  SatChain_v5.0_inputs_of_record.zip inputs/ (step-02 tables, intervals, v4.5 library, seeds, step-56 parameters) + their md5 files
  MANIFEST.tsv                       every member of every zip: archive, path, bytes, md5, scrubbed (yes/no)
  MD5SUMS.txt                        md5 of every file of the deposit folder (except itself)
  REQUIREMENTS_detected.txt          third-party imports found in code/ (not the standard library, not local modules)
  SCRUB_LOG.tsv                      every replacement made in the copies (personal paths)
Left out: review/ (internal code-review records), OPEN_DECISIONS*, NEXT_WEEK_*, docs/MANUSCRIPT_COVERAGE.tsv (manuscript map),
__pycache__. The zips are deterministic: sorted members, fixed time stamp.
Run: python -B -P -X utf8 tools/build_zenodo_v50.py [--out DIR]
"""
import argparse, ast, hashlib, io, os, re, sys, zipfile

R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
STAMP = (2026, 11, 27, 0, 0, 0)
ROOT = 'SatChain_v5.0'
TEXT = {'.py', '.md', '.tsv', '.toml', '.txt', '.sh', '.mmd', '.svg', '.html', '.json', '.csv', '.cff', '.patch', '.bed', '.fa'}
EXCL_TOP = {'review', 'OPEN_DECISIONS', 'OPEN_DECISIONS.md', 'inputs', '__pycache__'}
EXCL_PREFIX = ('NEXT_WEEK_',)
EXCL_REL = {'docs/MANUSCRIPT_COVERAGE.tsv'}
HOME = re.compile(r'C:(?:\\\\|\\|/)Users(?:\\\\|\\|/)(?!Public\b)[A-Za-z0-9._-]+', re.I)


def md5b(b): return hashlib.md5(b).hexdigest()


def walk(base, rel0=''):
    for d, dirs, files in os.walk(base):
        dirs[:] = sorted(x for x in dirs if x != '__pycache__')
        for f in sorted(files):
            p = os.path.join(d, f)
            yield p, os.path.relpath(p, R).replace('\\', '/')


def scrub(rel, b, log):
    if os.path.splitext(rel)[1].lower() not in TEXT: return b, False
    try: s = b.decode('utf-8')
    except UnicodeDecodeError: return b, False
    if rel == 'code/eg_common.py':
        s2 = re.sub(r"SP = r'C:\\Users\\[A-Za-z0-9._-]+(\\[^']*)'", r"SP = _os0.path.expanduser(r'~\1')", s)
        if s2 != s: s2 = s2.replace('import sys\nSP =', 'import sys\nimport os as _os0\nSP =', 1)
    else:
        s2 = s
    n = len(HOME.findall(s2))
    s2 = HOME.sub('<USER_HOME>', s2)
    if s2 == s: return b, False
    log.append((rel, n + (1 if rel == 'code/eg_common.py' else 0)))
    return s2.encode('utf-8'), True


def add(z, rel, b):
    zi = zipfile.ZipInfo(f'{ROOT}/{rel}', STAMP); zi.compress_type = zipfile.ZIP_DEFLATED; zi.external_attr = 0o644 << 16
    z.writestr(zi, b)


def third_party_imports():
    local = set()
    for d, _, files in os.walk(os.path.join(R, 'code')):
        local |= {os.path.splitext(f)[0] for f in files if f.endswith('.py')}
        local |= {os.path.basename(d)}
    for d in os.listdir(os.path.join(R, 'code')):
        if os.path.isdir(os.path.join(R, 'code', d)): local.add(d)
    found = {}
    for p, rel in walk(os.path.join(R, 'code')):
        if not p.endswith('.py'): continue
        try: tree = ast.parse(io.open(p, encoding='utf-8', errors='replace').read())
        except SyntaxError: continue
        for n in ast.walk(tree):
            names = [a.name for a in n.names] if isinstance(n, ast.Import) else ([n.module] if isinstance(n, ast.ImportFrom) and n.module and n.level == 0 else [])
            for m in names:
                top = m.split('.')[0]
                if top in sys.stdlib_module_names or top in local or top.startswith('_'): continue
                found.setdefault(top, set()).add(rel)
    return found


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', default='D:/satchain_v5.0_zenodo_2026-11-27'); a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    man, log = [], []
    # code zip
    zc = os.path.join(a.out, 'SatChain_v5.0_code.zip')
    with zipfile.ZipFile(zc, 'w') as z:
        for top in sorted(os.listdir(R)):
            if top in EXCL_TOP or top.startswith(EXCL_PREFIX): continue
            p0 = os.path.join(R, top)
            items = walk(p0) if os.path.isdir(p0) else [(p0, top)]
            for p, rel in items:
                if rel in EXCL_REL: continue
                b = open(p, 'rb').read(); b, sc = scrub(rel, b, log)
                add(z, rel, b); man.append(('SatChain_v5.0_code.zip', f'{ROOT}/{rel}', len(b), md5b(b), 'yes' if sc else 'no'))
        for extra in ('CITATION.cff', 'LICENSE_TO_CHOOSE.txt'):
            ep = os.path.join(a.out, '_into_zip', extra)
            if os.path.exists(ep):
                b = open(ep, 'rb').read(); add(z, extra, b); man.append(('SatChain_v5.0_code.zip', f'{ROOT}/{extra}', len(b), md5b(b), 'no'))
    # inputs zip
    zi_ = os.path.join(a.out, 'SatChain_v5.0_inputs_of_record.zip')
    with zipfile.ZipFile(zi_, 'w') as z:
        for p, rel in walk(os.path.join(R, 'inputs')):
            b = open(p, 'rb').read(); b, sc = scrub(rel, b, log)
            add(z, rel, b); man.append(('SatChain_v5.0_inputs_of_record.zip', f'{ROOT}/{rel}', len(b), md5b(b), 'yes' if sc else 'no'))
    # side files
    with io.open(os.path.join(a.out, 'MANIFEST.tsv'), 'w', encoding='utf-8', newline='\n') as f:
        f.write('archive\tpath\tbytes\tmd5\tscrubbed\n')
        for r in man: f.write('\t'.join(map(str, r)) + '\n')
    with io.open(os.path.join(a.out, 'SCRUB_LOG.tsv'), 'w', encoding='utf-8', newline='\n') as f:
        f.write('path\treplacements\twhat\n')
        for rel, n in log: f.write(f'{rel}\t{n}\tpersonal home path -> <USER_HOME> (eg_common.py: expanduser)\n')
    tp = third_party_imports()
    with io.open(os.path.join(a.out, 'REQUIREMENTS_detected.txt'), 'w', encoding='utf-8', newline='\n') as f:
        f.write('# third-party Python imports found in code/ (static scan, 2026-11-27); versions not pinned here\n')
        for m in sorted(tp): f.write(f'{m}\t# {len(tp[m])} files, e.g. {sorted(tp[m])[0]}\n')
    with io.open(os.path.join(a.out, 'MD5SUMS.txt'), 'w', encoding='utf-8', newline='\n') as f:
        for n in sorted(os.listdir(a.out)):
            p = os.path.join(a.out, n)
            if n == 'MD5SUMS.txt' or os.path.isdir(p): continue
            f.write(f'{md5b(open(p, "rb").read())}  {n}\n')
    # verify: reopen zips, test CRCs, compile every .py from the zip
    bad = []
    for zp in (zc, zi_):
        with zipfile.ZipFile(zp) as z:
            if z.testzip(): bad.append(zp)
            for n in z.namelist():
                if n.endswith('.py'):
                    try: compile(z.read(n), n, 'exec')
                    except SyntaxError as e: bad.append(f'{n}: {e}')
                if os.path.splitext(n)[1] in TEXT and HOME.search(z.read(n).decode('utf-8', 'replace')): bad.append(f'{n}: home path left')
    n_code = sum(1 for r in man if r[0].endswith('code.zip')); n_in = len(man) - n_code
    print(f'code zip {n_code} members {os.path.getsize(zc)/1e6:.1f} MB; inputs zip {n_in} members {os.path.getsize(zi_)/1e6:.1f} MB; '
          f'scrubbed files {len(log)}; third-party imports {len(tp)}; problems {len(bad)}')
    for x in bad[:20]: print('  !!', x)


if __name__ == '__main__':
    main()
