"""loss_common.py (2026-11-17, pipeline loss audit M095): shared helpers. READ-ONLY on every pipeline output."""
import os, csv, gzip, collections, bisect
import numpy as np
csv.field_size_limit(1 << 30)
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))).replace(os.sep, '/')   # v4.9 copy 2026-11-18: root = parent of code/ (was the v4.8 tree)
SC = 'F:/data/SatChain_classify/satchain'
RUN = V + '/run_75pct_2026-11-16'
AUD = V + '/pipeline_loss_audit_2026-11-17'
WORK = AUD + '/work'
FA = 'F:/data/fClaHyb_func_annotation_v1.0'
OVL = 'F:/data/satellite_FISH/annotation_overlays'
PROV = 'SatChain v4.8 fresh run (out/, new03_<G>/, definitions denovo_final_2026-11-17); chain = run_75pct_2026-11-16; loss audit M095, 2026-11-17'


def genome(G): return f'{FA}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'


def fai(G):
    d = collections.OrderedDict()
    for l in open(genome(G) + '.fai'):
        f = l.split(); d[f[0]] = tuple(map(int, f[1:5]))
    return d


class Seq:
    """random access to the genome through the .fai (bytes, upper case)"""
    def __init__(s, G): s.f = fai(G); s.fh = open(genome(G), 'rb')

    def get(s, c, a, b):
        L, off, lb, lB = s.f[c]; a = max(0, a); b = min(L, b)
        if b <= a: return b''
        s.fh.seek(off + (a // lb) * lB + a % lb)
        return s.fh.read(int((b - a) * lB / lb) + 2 * lB).replace(b'\n', b'').replace(b'\r', b'')[:b - a].upper()


def union(iv):
    m = []
    for s, e in sorted(iv):
        if m and s <= m[-1][1]:
            if e > m[-1][1]: m[-1][1] = e
        else: m.append([s, e])
    return m


def ubp(m): return sum(e - s for s, e in m)


def inter(X, Y):
    """intersection of two merged sorted lists -> merged list"""
    out = []; j = 0
    for s, e in X:
        while j < len(Y) and Y[j][1] <= s: j += 1
        k = j
        while k < len(Y) and Y[k][0] < e:
            a = max(s, Y[k][0]); b = min(e, Y[k][1])
            if b > a: out.append([a, b])
            k += 1
    return out


def subtract(X, Y):
    out = []; j = 0
    for s, e in X:
        cur = s
        while j < len(Y) and Y[j][1] <= s: j += 1
        k = j
        while k < len(Y) and Y[k][0] < e:
            if Y[k][0] > cur: out.append([cur, Y[k][0]])
            cur = max(cur, Y[k][1]); k += 1
        if cur < e: out.append([cur, e])
    return out


class Cover:
    """per chromosome merged intervals; cov(c, s, e) = bp of [s, e) covered"""
    def __init__(s, d):
        s.d = {c: union(v) for c, v in d.items()}; s.st = {c: [x[0] for x in v] for c, v in s.d.items()}
        s.cum = {c: np.concatenate(([0], np.cumsum([x[1] - x[0] for x in v]))) for c, v in s.d.items()}

    def bp(s): return sum(ubp(v) for v in s.d.values())

    def cov(s, c, a, b):
        v = s.d.get(c)
        if not v: return 0
        i = bisect.bisect_right(s.st[c], a) - 1; t = 0
        if i < 0: i = 0
        while i < len(v) and v[i][0] < b:
            t += max(0, min(b, v[i][1]) - max(a, v[i][0])); i += 1
        return t

    def covvec(s, c, A, B):
        """vectorised cov for arrays A, B (starts, ends)"""
        v = s.d.get(c)
        if not v: return np.zeros(len(A), np.int64)
        st = np.array(s.st[c]); en = np.array([x[1] for x in v]); cum = s.cum[c]

        def upto(x):          # covered bp in [0, x)
            i = np.searchsorted(st, x, side='right') - 1; ok = i >= 0; ii = np.where(ok, i, 0)
            return np.where(ok, cum[ii] + np.minimum(x, en[ii]) - st[ii], 0)
        return upto(np.asarray(B)) - upto(np.asarray(A))


def rd(p): return csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t')


def bed(p, cols=4):
    out = []
    for l in open(p):
        if l.startswith(('#', 'track')) or not l.strip(): continue
        f = l.rstrip('\n').split('\t'); out.append((f[0], int(f[1]), int(f[2])) + tuple(f[3:cols]))
    return out


def bychrom(rows):
    d = collections.defaultdict(list)
    for r in rows: d[r[0]].append([r[1], r[2]])
    return d


def a02(G):
    """{array_id: (chrom, start, end, period, set)} for existing + new"""
    d = {}
    for st, p in (('existing', f'{V}/out/fClaHyb_{G}_satellites/02_satellite_arrays.tsv'), ('new', f'{V}/new03_{G}/02_satellite_arrays.tsv')):
        for r in rd(p): d[r['array_id']] = (r['chrom'], int(r['start_0based']), int(r['end']), int(float(r['period_mode_bp'] or 0)), st)
    return d


def load_tiles(G):
    z = np.load(f'{WORK}/tiles_{G}.npz', allow_pickle=False)
    return {k: z[k] for k in z.files}


def gene_tracks(G):
    """the gene classes exactly as 59b reads them (59b_gene_arrays.load_tracks): ({class: {chrom: merged [(s, e)]}}, {class: median length})"""
    import importlib.util
    spec = importlib.util.spec_from_file_location('ga', SC + '/59b_gene_arrays.py'); ga = importlib.util.module_from_spec(spec); spec.loader.exec_module(ga)
    return ga.load_tracks(G, f'{OVL}/{G}')


def catalogue(G, run=None):
    return list(rd(f'{run or RUN}/cat59/59_catalogue_{G}.tsv'))
