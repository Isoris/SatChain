"""epm_common.py (2026-11-23): shared paths + helpers for the period-aware E / compound-module lane (exploratory, v4 catalogue).
Run every script with the Windows Python 3.11 in isolated mode (python -I); user site-packages are added here explicitly.
Read-only inputs outside this lane; all outputs go to <lane>/RESULTS and <lane>/png."""
import sys, os, site, gzip, csv
sys.path.append(site.getusersitepackages())
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5
V9 = sc5.run_root()                 # v5.0: the run root
EX = f'{V9}/epath'
LANE = f'{EX}/modules'
RES = LANE
PNG = f'{LANE}/png'
OLD = f'{EX}/hosts'
E_TABLE_IN = f'{OLD}/E_GENOME_TABLE_2026-11-22.tsv'
DETECTOR = f'{EX}/detector/detector_scan_{{G}}.tsv.gz'
HMM_INDEX = f'{EX}/hmm/library/LIBRARY_INDEX.tsv'
C4 = f'{EX}/compounds'
CAT59 = f'{V9}/run/cat59/59_catalogue_{{G}}.tsv'
STEP03 = f'{EX}/step03_both/{{G}}'   # v5.0: main + new set together (stage e_step03_both); was the main set only
class _Fa:
    def format(self, G): return sc5.fasta(G)
FA = _Fa()
ACN = f'{EX}/acn_split_check'
GENOMES = tuple(sc5.genomes())
SPECIES = {G: sc5.short_label(G).rsplit(' (', 1)[0] for G in sc5.all_genomes()}
STAMP = 'SatChain v5.0 E path (compound scan from the fork table)'
TAB, NL = chr(9), chr(10)
WIN = 300            # +-bp window for the local period
FLANK_WIN = 1000     # +-bp window for flank tract lengths (cap)
MAXLAG = 300
MIN_LAG_ID = 0.50    # local period accepted when lag identity >= 0.50
HOST_CLASSES = ('microsatellite', 'minisatellite', 'satellite', 'no_period_detected')


def host_class(p):
    if p is None or p != p or p <= 0: return 'no_period_detected'
    return 'microsatellite' if p <= 9 else ('minisatellite' if p <= 99 else 'satellite')


def opn(path, mode='r'):
    return gzip.open(path, mode + 't', encoding='utf-8', newline='') if path.endswith('.gz') else open(path, mode, encoding='utf-8', newline='')


def read_tsv(path, comment='#'):
    csv.field_size_limit(10 ** 9)
    with opn(path) as fh:
        lines = [l for l in fh if not l.startswith(comment)]
    return list(csv.DictReader(lines, delimiter=TAB))


def write_tsv(path, rows, header=None, comments=()):
    header = header or (list(rows[0].keys()) if rows else [])
    with opn(path, 'w') as fh:
        for c in comments: fh.write('# ' + c + NL)
        fh.write(TAB.join(header) + NL)
        for r in rows: fh.write(TAB.join('' if r.get(k) is None else str(r.get(k)) for k in header) + NL)


def rc(s):
    return s.translate(str.maketrans('ACGTacgtN-', 'TGCAtgcaN-'))[::-1]


def canon(m):
    """canonical motif: lexicographically smallest rotation over both strands"""
    if not m: return m
    rots = [x[k:] + x[:k] for x in (m, rc(m)) for k in range(len(m))]
    return min(rots)


def primitive(m):
    """smallest unit whose repetition gives m"""
    n = len(m)
    for p in range(1, n + 1):
        if n % p == 0 and m[:p] * (n // p) == m: return m[:p]
    return m


class Fai:
    def __init__(self, G):
        self.path = FA.format(G=G); self.idx = {}
        for l in open(self.path + '.fai'):
            f = l.split('\t'); self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))

    def chrom(self, c):
        L, off, lb, lw = self.idx[c]
        nlines = (L + lb - 1) // lb
        with open(self.path, 'rb') as fh:
            fh.seek(off); raw = fh.read(nlines * lw)
        s = raw.replace(b'\n', b'').replace(b'\r', b'')[:L]
        return s.upper()


CODE = np.full(256, 4, dtype=np.int8)
for i, b in enumerate(b'ACGT'): CODE[b] = i


def encode(bs):
    return CODE[np.frombuffer(bs, dtype=np.uint8)]


def lag_profile(a, valid, maxlag=MAXLAG, min_cmp=30):
    """a = int8 codes (4 = N), valid = bool mask; returns identity per lag 1..maxlag (nan when < min_cmp comparisons)"""
    W = len(a); K = min(maxlag, W // 2); out = np.full(maxlag + 1, np.nan)
    v = valid & (a < 4)
    for k in range(1, K + 1):
        vv = v[:-k] & v[k:]; n = int(vv.sum())
        if n >= min_cmp: out[k] = float(((a[:-k] == a[k:]) & vv).sum()) / n
    return out


def pick_period(prof, tol=0.05):
    if np.all(np.isnan(prof)): return None, float('nan')
    best = np.nanmax(prof)
    for k in range(1, len(prof)):
        if prof[k] == prof[k] and prof[k] >= best - tol: return k, float(prof[k])
    return None, float('nan')


def unit_consensus(a, valid, p, start_phase=0):
    """majority base per phase (phase 0 = position start_phase in window)"""
    v = valid & (a < 4); s = []
    for ph in range(p):
        idx = np.arange((start_phase + ph) % p, len(a), p); idx = idx[v[idx]]
        if len(idx) == 0: s.append('N'); continue
        s.append('ACGT'[int(np.bincount(a[idx], minlength=4).argmax())])
    return ''.join(s)


def informative_bases(seq, motif):
    """identical rule to E_genome_map_graph_2026-11-22/code/eg_common.py (copied so this lane stays self-contained)"""
    s = seq.upper(); n = len(s); m = [False] * n
    for p in (1, 2, 3):
        i = 0
        while i < n - p:
            j = i
            while j + p < n and s[j] == s[j + p]: j += 1
            L = j + p - i
            if j > i and L >= 6:
                for k in range(i, min(n, j + p)): m[k] = True
            i = max(i + 1, j)
    mo = motif.upper(); p = len(mo)
    if p > 3:
        need = max(6, int(1.5 * p + 0.999)); rots = set()
        for x in (mo, rc(mo)):
            for k in range(p): rots.add(x[k:] + x[:k])
        for i in range(n):
            if s[i:i + p] in rots:
                j = i
                while j + p < n and s[j] == s[j + p]: j += 1
                if j + p - i >= need:
                    for k in range(i, j + p): m[k] = True
    masked = n - sum(m)
    ham = n
    for x in (mo, rc(mo)):
        for k in range(p):
            per = ((x[k:] + x[:k]) * (n // p + 2))[:n]
            ham = min(ham, sum(1 for u, v in zip(s, per) if u != v))
    return min(masked, ham)


def setup_plot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 11, 'axes.titlesize': 13, 'axes.labelsize': 12, 'xtick.labelsize': 10, 'ytick.labelsize': 10,
                         'legend.fontsize': 10, 'font.family': 'DejaVu Sans', 'axes.spines.top': False, 'axes.spines.right': False,
                         'pdf.fonttype': 42})
    return plt


HC_COL = {'microsatellite': '#3b75af', 'minisatellite': '#d1803a', 'satellite': '#5b9e4d', 'no_period_detected': '#9a9a9a'}
