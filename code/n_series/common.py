"""n_series.common (2026-12-17, branch n-series): readers, writers and small helpers shared by the N-series stages.
No project path inside the functions: every stage takes --run (the run root it READS) and --out (the root it WRITES; default = --run).
A run of record is read only: give --out <overlay root> and nothing is written under --run (code/n_series/run_overlay.py does this for a
whole group of stages).
  read_tsv / write_tsv     TSV and TSV.gz; '#' lines skipped on reading; gzip written with mtime 0 so the bytes are reproducible
  scan_namespace()         the functions and constants of e_compound_scan.py WITHOUT a genome run (the same loader as c4_common.scanner):
                           the entry rule (gid, MATCH = 80, NEST = 90, cluster, LBINS) is taken from the scan, never copied
  canonical_motif / is_self_rc   motif helpers"""
import csv, gzip, hashlib, io as _io, os, sys

CODE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if CODE not in sys.path: sys.path.insert(0, CODE)
from satutils.seq import rc      # noqa: E402  (the one reverse complement of the tree)

csv.field_size_limit(1 << 30)
SCAN = os.path.join(CODE, 'e_compound_scan.py')


def md5(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(chunk), b''): h.update(b)
    return h.hexdigest()


def content_md5(path):
    """md5 of the CONTENT of a table (a .gz is decompressed first), so that two files compare by what they say"""
    op = gzip.open if path.endswith('.gz') else open
    h = hashlib.md5()
    with op(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 22), b''): h.update(b)
    return h.hexdigest()


def read_tsv(path):
    """rows of a TSV / TSV.gz as dicts; '#' comment lines skipped"""
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt', encoding='utf-8', newline='') as fh:
        return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def write_tsv(path, rows, cols, gz=False, comments=()):
    """rows = list of dicts; cols = the columns written, in order; None -> ''. comments = '#' lines before the header (none in a .gz of record)"""
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    op = (lambda p: gzip.GzipFile(p, 'wb', mtime=0)) if gz else (lambda p: open(p, 'wb'))
    with op(path) as raw:
        fh = _io.TextIOWrapper(raw, encoding='utf-8', newline='')
        for c in comments: fh.write('# ' + c + '\n')
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(cols)
        for r in rows: w.writerow(['' if r.get(c) is None else r.get(c) for c in cols])
        fh.flush(); fh.detach()


def check_row(name, genome, n_tested, n_fail, detail, info=False):
    return dict(check=name, genome=genome, n_tested=n_tested, n_fail=n_fail, result='INFO' if info else ('PASS' if n_fail == 0 else 'FAIL'), detail=detail)


CHECK_COLUMNS = ['check', 'genome', 'n_tested', 'n_fail', 'result', 'detail']


def scan_namespace():
    """the function block of e_compound_scan.py (everything before the genome loop), executed in 'functions' mode: no genome is read and
    nothing is written. Gives gid(), cluster(), consensus(), MATCH, NEST, LBINS, lbin(), canonical(), primitive()."""
    argv = sys.argv; sys.argv = [argv[0], 'functions']; ns = {'__name__': 'n_series_scanner', '__file__': SCAN}
    try: exec(compile(open(SCAN, encoding='utf-8').read().split('fa_cache = {}')[0], SCAN, 'exec'), ns)
    finally: sys.argv = argv
    return ns


def canonical_motif(m):
    r = rc(m); return min([m[i:] + m[:i] for i in range(len(m))] + [r[i:] + r[:i] for i in range(len(r))])


def is_self_rc(m):
    """True when the reverse complement of the motif is one of its own rotations (AT, CG, AATT, ...): the two strands of such a tract
    cannot be told apart, so the motif reading of a copy has no defined strand"""
    r = rc(m); return any(r == m[i:] + m[:i] for i in range(len(m)))


def input_manifest(paths):
    """[(path, md5, bytes)] of the files that exist, and one md5 over the list (the input_manifest_hash of the result contract)"""
    rows = [dict(path=p.replace('\\', '/'), md5=md5(p), bytes=os.path.getsize(p)) for p in paths if p and os.path.isfile(p)]
    h = hashlib.md5('\n'.join(f"{os.path.basename(r['path'])}\t{r['md5']}" for r in sorted(rows, key=lambda r: r['path'])).encode()).hexdigest()
    return rows, h


def git_commit():
    """short commit of the code tree ('' when git is not available); '+dirty' when the tree has uncommitted changes"""
    import subprocess
    try:
        root = os.path.dirname(CODE)
        c = subprocess.run(['git', '-C', root, 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()
        d = subprocess.run(['git', '-C', root, 'status', '--porcelain', '--untracked-files=no'], capture_output=True, text=True).stdout.strip()
        return c + ('+dirty' if c and d else '')
    except Exception: return ''


def log_to(t0):
    import time
    return lambda *x: print(f'[{time.time() - t0:7.1f}s]', *x, flush=True)
