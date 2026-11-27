"""mp_common.py - shared helpers of the MSSP / recurrence lane (v4.9 coordinates; read-only on all sources)."""
import os, numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); EXTRAS = os.path.dirname(LANE); ROOT = os.path.dirname(EXTRAS)
RES = os.path.join(LANE, 'RESULTS')
SM = os.path.join(EXTRAS, 'supermatrix_all_loci_2026-11-23', 'RESULTS')
ARCH = os.path.join(ROOT, 'architecture_v49')
FA = {'Gar': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.fa',
      'Mac': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa'}
GAPBED = {'Gar': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.gaps.fromFASTA.bed',
          'Mac': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.gaps.fromFASTA.bed'}
LUT = np.full(256, 4, dtype=np.int8)
for i, c in enumerate(b'ACGT'):
    LUT[c] = i
    LUT[c + 32] = i


class Fasta:
    def __init__(self, path):
        self.fh = open(path, 'rb'); self.idx = {}
        for line in open(path + '.fai'):
            f = line.split('\t'); self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))

    def codes(self, chrom, s, e):
        """int8 array A,C,G,T = 0..3, N / other = 4"""
        n, off, lw, lb = self.idx[chrom]; s = max(0, s); e = min(n, e)
        a = off + (s // lw) * lb + s % lw; b = off + ((e - 1) // lw) * lb + (e - 1) % lw + 1
        self.fh.seek(a); raw = self.fh.read(b - a)
        arr = np.frombuffer(raw, dtype=np.uint8)
        arr = arr[(arr != 10) & (arr != 13)]
        return LUT[arr]


def window_shuffle(codes, rng, w=100):
    """NEG-: permute bases inside consecutive w-bp windows (preserves local and global base composition; destroys order)."""
    n = len(codes); m = (n // w) * w
    out = codes.copy()
    if m:
        x = codes[:m].reshape(-1, w)
        keys = rng.random(x.shape)
        o = np.argsort(keys, axis=1)
        out[:m] = np.take_along_axis(x, o, axis=1).reshape(-1)
    if n > m:
        out[m:] = rng.permutation(codes[m:])
    return out


def bh(p):
    p = np.asarray(p, dtype=float); n = len(p); o = np.argsort(p); q = np.empty(n)
    prev = 1.0
    for rank in range(n, 0, -1):
        i = o[rank - 1]; prev = min(prev, p[i] * n / rank); q[i] = prev
    return q


def markov_null(codes, rng, order=2):
    """NEG- (sequence-composition matched): order-2 Markov sequence trained on the locus itself (preserves GC, dinucleotide / low-complexity and simple-repeat
    composition at <= 5-mer scale; has no memory of blocks >= 16 bp).  N positions are kept as N."""
    n = len(codes); c = codes.astype(np.int64); ok = c < 4
    seq = c[ok]
    m = len(seq)
    if m <= order + 10:
        return codes.copy()
    nctx = 4 ** order
    ctx = np.zeros(m, dtype=np.int64)
    for t in range(order):
        ctx[order:] = ctx[order:] * 4 + seq[t:m - order + t]
    cnt = np.ones((nctx, 4))  # +1 smoothing
    np.add.at(cnt, (ctx[order:], seq[order:]), 1)
    cdf = np.cumsum(cnt / cnt.sum(axis=1, keepdims=True), axis=1).tolist()
    u = rng.random(m).tolist()
    out = [0] * m
    out[:order] = seq[:order].tolist()
    mask = nctx - 1
    cx = 0
    for b in out[:order]: cx = ((cx << 2) | b) & mask
    for i in range(order, m):
        r = cdf[cx]; x = u[i]
        b = 0 if x < r[0] else (1 if x < r[1] else (2 if x < r[2] else 3))
        out[i] = b; cx = ((cx << 2) | b) & mask
    res = np.full(n, 4, dtype=np.int8)
    res[ok] = np.array(out, dtype=np.int8)
    return res


# ---- corrected Gar architecture (gaps.fromFASTA.bed); the Gar detgaps.bed was deleted because it did not match the FASTA
import pandas as _pd
GAR_FIX = os.path.join(LANE, 'inputs_Gar_fastagaps_arch')


def arch_table(name, **kw):
    """architecture table with Gar rows taken from the FASTA-gap rerun (Mac rows from architecture_v49)"""
    a = _pd.read_csv(os.path.join(ARCH, name), sep='	', **kw)
    p = os.path.join(GAR_FIX, name)
    if os.path.exists(p) and 'genome' in a.columns:
        b = _pd.read_csv(p, sep='	', **kw)
        a = _pd.concat([a[a.genome != 'Gar'], b[b.genome == 'Gar']], ignore_index=True)
    return a


def load_loci():
    """supermatrix loci.tsv with the corrected Gar class (arch_class_v49 keeps the old label)"""
    L = _pd.read_csv(os.path.join(SM, 'loci.tsv'), sep='	')
    c = _pd.read_csv(os.path.join(GAR_FIX, 'loci.tsv'), sep='	', usecols=['locus_id', 'arch_class']).set_index('arch_class' if False else 'locus_id').arch_class
    L['arch_class_v49'] = L.arch_class
    m = L.species == 'Gar'
    L.loc[m, 'arch_class'] = L.loc[m, 'locus_id'].map(c).fillna(L.loc[m, 'arch_class'])
    return L
