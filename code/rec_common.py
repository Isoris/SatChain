"""rec_common.py (SatChain v5.0, 2026-11-26): shared helpers of the repaired recurrence analysis (rec_*.py), the v5.0 successor of the
v4.9 MSSP lane (mp01-mp07, kept UNCHANGED in this folder as the baseline).

What is imported from the baseline and what is new
  imported, unchanged : mp_common.Fasta / window_shuffle / markov_null / bh ; mp01_recurrence.kmer_codes / anchors / chain_blocks /
                        block_metrics / union_len / merge_iv / window_scores / profile ; mp02_token_indices.* ; mp05 planting functions
  new here            : window_identity (the mp01 window statistic, all windows in one FFT batch: same numbers, see test_rec_v50),
                        own-locus nulls, the sequential (adaptive) Monte-Carlo P, BH per family with the right column names, md5, seeds,
                        explicit input paths (mp_common derives its paths from the folder it sits in, which is wrong outside the lane).
Inputs (read only): by default the v4.9 lane tables; every path can be replaced by an environment variable or by --arguments of the
callers, so the same code runs on the v5.0 architecture tables once they exist ({s.arch}/loci.tsv, features.tsv).
Seeds: every random draw comes from seed_for(base, *key): a stable hash of the object's name, never from the job order or the worker.
"""
import os, sys, json, time, hashlib, zlib
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
import mp_common as MC            # noqa: E402  (baseline, unchanged)
import mp01_recurrence as R1      # noqa: E402  (baseline, unchanged)
import evidence_status as ES      # noqa: E402

DATE = '2026-11-26'
VERSION = 'rec_v50.1'
BASE_SEED = 20261126
V49 = os.environ.get('SATCHAIN_REC_V49', 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18')
LANE49 = os.path.join(V49, 'extras', 'mssp_recurrence_2026-11-23')
PATHS = dict(
    loci=os.environ.get('SATCHAIN_REC_LOCI', os.path.join(V49, 'extras', 'supermatrix_all_loci_2026-11-23', 'RESULTS', 'loci.tsv')),
    loci_gar_fix=os.environ.get('SATCHAIN_REC_LOCI_FIX', os.path.join(LANE49, 'inputs_Gar_fastagaps_arch', 'loci.tsv')),
    features=os.environ.get('SATCHAIN_REC_FEATURES', os.path.join(V49, 'architecture_v49', 'features.tsv')),
    features_gar_fix=os.environ.get('SATCHAIN_REC_FEATURES_FIX', os.path.join(LANE49, 'inputs_Gar_fastagaps_arch', 'features.tsv')),
    baseline=os.environ.get('SATCHAIN_REC_BASELINE', os.path.join(LANE49, 'RESULTS')),
)
FA = dict(MC.FA)
if os.environ.get('SATCHAIN_REC_GENOMES'):
    # inside the v5.0 chain: SATCHAIN_REC_GENOMES="Gar Mac ..." takes the FASTA of each genome from config/genomes.toml (sc5), no species in the code
    import sc5 as _sc5
    # "@driver" = the genomes of the driver call (SATCHAIN_GENOMES, set by satchain_v5.py for every stage)
    _gl = os.environ['SATCHAIN_REC_GENOMES']; _gl = os.environ.get('SATCHAIN_GENOMES', '') if _gl.strip() == '@driver' else _gl
    FA = {_g: _sc5.fasta(_g) for _g in (_gl.replace(',', ' ').split() or _sc5.genomes())}
for _k in list(FA):
    FA[_k] = os.environ.get('SATCHAIN_REC_FASTA_' + _k, FA[_k])
OUT = os.environ.get('SATCHAIN_REC_OUT', 'D:/satchain_v5.0_tests_2026-11-25/mssp_v50')
W, STEP, LMAX = R1.W, R1.STEP, R1.LMAX
Fasta, window_shuffle, markov_null, bh = MC.Fasta, MC.window_shuffle, MC.markov_null, MC.bh
ALPHA = 0.05


def outdir(*parts):
    p = os.path.join(OUT, *parts); os.makedirs(p, exist_ok=True); return p


def seed_for(*key):
    """deterministic 32-bit seed from names (independent of job order, worker and platform)"""
    return zlib.crc32(('|'.join(str(k) for k in key)).encode()) ^ BASE_SEED


def rng_for(*key): return np.random.default_rng(seed_for(*key))


def md5(path, block=1 << 20):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(block), b''): h.update(b)
    return h.hexdigest()


def write_tsv(df, path):
    # gzip header time fixed at 0 (2026-11-27): the same table gives the same bytes, so a resumed run can be compared by md5
    df.to_csv(path, sep='\t', index=False, compression=dict(method='gzip', mtime=0) if str(path).endswith('.gz') else None)
    return path


# ------------------------------------------------------------------------------------------------ progressive saving (2026-11-27)
def _plain(v):
    """numpy scalars / arrays / tuples -> JSON types (NaN stays a float NaN)"""
    if isinstance(v, dict): return {str(k): _plain(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)): return [_plain(x) for x in v]
    if isinstance(v, np.ndarray): return [_plain(x) for x in v.tolist()]
    if isinstance(v, (bool, np.bool_)): return bool(v)
    if isinstance(v, (int, np.integer)): return int(v)
    if isinstance(v, (float, np.floating)): return float(v)
    if v is None or isinstance(v, str): return v
    if v is pd.NA or v is pd.NaT: return None
    return str(v)


def cp_value(v):
    """the value exactly as a resumed run will read it back from the checkpoint (JSON round trip): a run that was never interrupted and a
    resumed run then build their final tables from identical values"""
    return json.loads(json.dumps(_plain(v)))


def code_md5(*modules):
    """md5 of the given module files (names without .py, in this folder) and of rec_common itself"""
    out = {}
    for m in ('rec_common',) + tuple(modules):
        p = os.path.join(HERE, m + '.py')
        out[m] = md5(p) if os.path.exists(p) else 'absent'
    return out


def input_fingerprint(keys=('loci', 'loci_gar_fix'), fasta=True, extra=()):
    """md5 of the input tables named in keys (PATHS), size:mtime of the FASTA files (large); extra = further small files (md5)"""
    import checkpoint as _cp
    out = {k: (md5(PATHS[k]) if PATHS[k] and os.path.exists(PATHS[k]) else 'absent') for k in keys}
    if fasta: out.update({f'fasta_{g}': (_cp.stat_of(p) if os.path.exists(p) else 'absent') for g, p in sorted(FA.items())})
    for p in extra:
        if p: out[os.path.basename(str(p))] = md5(p) if os.path.exists(p) else 'absent'
    return out


def settings_fingerprint():
    return dict(version=VERSION, base_seed=BASE_SEED, rounds=list(ROUNDS), h_stop=H_STOP, alpha=ALPHA, window=W, step=STEP, lmax=LMAX)


def load_loci():
    """the 425 architecture loci; Gar class from the FASTA-gap rerun, as mp_common.load_loci (same rule, explicit paths)"""
    L = pd.read_csv(PATHS['loci'], sep='\t')
    if 'species' not in L.columns and 'genome' in L.columns: L['species'] = L.genome          # architecture loci.tsv of the chain names the column genome
    if 'span_bp' not in L.columns: L['span_bp'] = L.end - L.start0
    if 'dominant_family' not in L.columns: L['dominant_family'] = ''
    L['arch_class_v49'] = L.arch_class
    if PATHS['loci_gar_fix'] and os.path.exists(PATHS['loci_gar_fix']):
        c = pd.read_csv(PATHS['loci_gar_fix'], sep='\t', usecols=['locus_id', 'arch_class']).set_index('locus_id').arch_class
        m = L.species == 'Gar'
        L.loc[m, 'arch_class'] = L.loc[m, 'locus_id'].map(c).fillna(L.loc[m, 'arch_class'])
    return L


def load_features(usecols=None):
    """architecture features; Gar rows from the FASTA-gap rerun (as mp_common.arch_table)"""
    a = pd.read_csv(PATHS['features'], sep='\t', usecols=usecols)
    p = PATHS['features_gar_fix']
    if p and os.path.exists(p):
        b = pd.read_csv(p, sep='\t', usecols=usecols)
        a = pd.concat([a[a.genome != 'Gar'], b[b.genome == 'Gar']], ignore_index=True)
    return a


# ------------------------------------------------------------------------------------------------ window statistic (local periodicity)
INV_LO, INV_HI = 299, 899      # range of s = i + j of the inverted reading (centres 149.5 .. 449.5 of the 600-bp window)


def window_identity(codes, chunk=200, keep_ident=True, inverted=True):
    """The mp01 window statistic for every window at once.  600-bp windows (step 300); identity at lags 2..300 by FFT autocorrelation,
    N positions excluded from the pair counts.  Same arithmetic as mp01.window_scores (agreement about 1e-13, tests/test_rec_v50.py); the
    four base spectra are summed before ONE inverse transform, and the callable-pair count is analytic when a chunk has no N.
    Returns dict: starts, ident (windows x 299, float32; None when keep_ident is False), base2 (sum of squared base frequencies), valid
    (callable share >= 0.8), lag (best lag), excess (best-lag identity - base2; NaN where not valid).  Shorter than one window: 0 windows.
    Added 2026-11-27 (the values above are not changed by it): ex23 (best excess at lags 2-3); and, with inverted=True, the inverted
    reading: inv_excess = best over symmetry centres of (share of mirror pairs i, j about the centre whose bases are complementary) minus
    its composition expectation 2 (pA pT + pC pG); inv_centre (s = i + j of the best centre); inv_ident (windows x 601, float32).
    A tandem array of head-to-head units (U, reverse complement of U, U, ...) has such a centre at every junction; a direct array of a
    unit that is not its own reverse complement has none."""
    import scipy.fft as sf
    n = len(codes)
    if n < W:
        z = np.zeros(0)
        return dict(starts=z.astype(int), ident=np.zeros((0, LMAX - 1), np.float32), base2=z, valid=z.astype(bool), lag=z.astype(int), excess=z, n=n,
                    ex23=z, inv_excess=z, inv_centre=z.astype(int), inv_base=z, inv_ident=np.zeros((0, INV_HI - INV_LO + 1), np.float32))
    starts = np.arange(0, n - W + 1, STEP)
    sw = np.lib.stride_tricks.sliding_window_view(codes, W)[::STEP]
    nw = len(starts)
    ident = np.empty((nw, LMAX - 1), np.float32) if keep_ident else None
    base2 = np.empty(nw); valid = np.empty(nw, bool); lag = np.empty(nw, int); best = np.empty(nw)
    full = (W - np.arange(2, LMAX + 1)).astype(np.float64)
    # strand-aware addition (2026-11-27): inverted reading. s = i + j of a pair of positions; the pairs of one s are mirror images about
    # the centre s / 2. A pair matches when one base is the complement of the other. Centres INV_LO / 2 .. INV_HI / 2 (the middle 300 bp
    # of the window, so that the windows of step 300 cover every centre) have >= 150 mirror pairs.
    ex23 = np.empty(nw); inv_best = np.empty(nw); inv_c = np.empty(nw, int); inv_base = np.empty(nw)
    inv_ident = np.empty((nw, INV_HI - INV_LO + 1), np.float32) if (keep_ident and inverted) else None
    sgrid = np.arange(INV_LO, INV_HI + 1); even = (sgrid % 2 == 0)
    inv_full = (np.minimum(sgrid + 1, 2 * W - 1 - sgrid) - even).astype(np.float64)       # ordered pairs i != j with i + j = s
    for c0 in range(0, nw, chunk):
        X = sw[c0:c0 + chunk]; m = len(X)
        ps = 0.0; cnts = np.zeros((m, 4)); F = [None] * 4
        for b in range(4):
            v = (X == b)
            cnts[:, b] = v.sum(axis=1)
            fv = sf.rfft(v.astype(np.float32), 2 * W, axis=1)
            ps = ps + (fv.real ** 2 + fv.imag ** 2)
            F[b] = fv
        # the correlation is a COUNT of matching pairs (an integer <= 600): single-precision transforms (error about 1e-4) are rounded
        # to the nearest integer, which gives the exact count
        corr = np.rint(sf.irfft(ps, 2 * W, axis=1)[:, 2:LMAX + 1]).astype(np.float64)
        ncall = cnts.sum(axis=1)
        if (ncall == W).all():
            cnt = full[None, :]
        else:
            fc = sf.rfft((X < 4).astype(np.float32), 2 * W, axis=1)
            cnt = np.maximum(np.rint(sf.irfft(fc.real ** 2 + fc.imag ** 2, 2 * W, axis=1)[:, 2:LMAX + 1]).astype(np.float64), 1)
        idn = corr / cnt
        j = idn.argmax(axis=1)
        lag[c0:c0 + m] = j + 2; best[c0:c0 + m] = idn[np.arange(m), j]
        if keep_ident: ident[c0:c0 + m] = idn
        p = cnts / np.maximum(1, ncall[:, None])
        base2[c0:c0 + m] = (p ** 2).sum(axis=1)
        valid[c0:c0 + m] = ncall / W >= 0.8
        ex23[c0:c0 + m] = idn[:, :2].max(axis=1)                 # best identity at lags 2 and 3 (dinucleotide-level reading)
        if inverted:
            # matches of base b at i with its complement at j, i + j = s: convolution of the indicators (A with T, C with G), both orders
            mm = 2.0 * np.rint(sf.irfft(F[0] * F[3] + F[1] * F[2], 2 * W, axis=1)[:, INV_LO:INV_HI + 1]).astype(np.float64)
            if (ncall == W).all():
                npair = inv_full[None, :]
            else:
                cs = np.rint(sf.irfft(fc * fc, 2 * W, axis=1)[:, INV_LO:INV_HI + 1]).astype(np.float64)
                mid = np.zeros_like(cs); mid[:, even] = (X[:, sgrid[even] // 2] < 4)
                npair = np.maximum(cs - mid, 1)
            ii = mm / npair
            jj = ii.argmax(axis=1)
            inv_c[c0:c0 + m] = jj + INV_LO; inv_best[c0:c0 + m] = ii[np.arange(m), jj]
            inv_base[c0:c0 + m] = 2.0 * (p[:, 0] * p[:, 3] + p[:, 1] * p[:, 2])
            if inv_ident is not None: inv_ident[c0:c0 + m] = ii
    ex = best - base2
    ex[~valid] = np.nan
    out = dict(starts=starts, ident=ident, base2=base2, valid=valid, lag=lag, excess=ex, n=n, ex23=ex23 - base2)
    if inverted:
        ie = inv_best - inv_base; ie[~valid] = np.nan
        out.update(inv_excess=ie, inv_centre=inv_c, inv_base=inv_base, inv_ident=inv_ident)
    return out


def kmer_codes_fast(codes, K=16):
    """mp01.kmer_codes for K = 16 by doubling (2 -> 4 -> 8 -> 16 bases): the same canonical codes, positions and strand signs in a
    quarter of the passes (equality is asserted in tests/test_rec_v50.py)"""
    assert K == 16
    n = len(codes)
    if n < K: return np.array([], dtype=np.int64), np.array([], dtype=np.int64), np.array([], dtype=np.int8)
    c = codes.astype(np.int64); valid = c < 4
    f = np.where(valid, c, 0); r = 3 - f
    w = 1
    while w < K:
        f = (f[:-w] << (2 * w)) | f[w:]
        r = r[:-w] | (r[w:] << (2 * w))
        w *= 2
    cs = np.concatenate(([0], np.cumsum(~valid)))
    ok = (cs[K:] - cs[:-K]) == 0
    canon = np.minimum(f, r); sign = np.where(f <= r, 1, -1).astype(np.int8)
    pos = np.nonzero(ok)[0]
    return canon[pos], pos.astype(np.int64), sign[pos]


def merge_windows(per):
    """periodic windows -> subregions, the mp01 rule (windows at most 2 steps apart are joined). Returns [(first, last)] window indices"""
    idx = np.nonzero(per)[0]; subs = []
    if len(idx):
        cur = [idx[0], idx[0]]
        for t in idx[1:]:
            if t - cur[1] <= 2: cur[1] = t
            else: subs.append(tuple(cur)); cur = [t, t]
        subs.append(tuple(cur))
    return subs


# ------------------------------------------------------------------------------------------------ sequential Monte-Carlo P
H_STOP = 10                      # null draws >= observed after which a P is resolved (relative error about 1/sqrt(10))
ROUNDS = (99, 999, 9999)         # cumulative number of draws per round; the last one is the stated cap (P floor 1e-4)


class SeqP:
    """exceedance counter of one statistic of one object: P = (1 + h) / (1 + n)"""
    __slots__ = ('obs', 'h', 'n', 'nulls')

    def __init__(self, obs, keep=64):
        self.obs = obs; self.h = 0; self.n = 0; self.nulls = []

    def add(self, v):
        if v is None or (isinstance(v, float) and np.isnan(v)): return
        self.n += 1
        if v >= self.obs - 1e-12: self.h += 1
        if len(self.nulls) < 200: self.nulls.append(float(v))

    @property
    def p(self): return (1 + self.h) / (1 + self.n) if self.n else np.nan

    @property
    def resolved(self): return self.h >= H_STOP


def needs_more(P, resolved, n_draws, cap, alpha=ALPHA, final_floor=None):
    """which objects of ONE test family go to the next round: not yet rejected by BH at alpha, P not resolved (fewer than H_STOP null
    draws >= observed) and below the cap.  An object already rejected, or with a resolved P, gets no more draws.
    final_floor (the smallest P each object can reach at its own cap): when given, an object is dropped as well when it could not be
    rejected even if it and every other candidate reached that floor (more draws could not change its status)."""
    P = np.asarray(P, float); ok = ~np.isnan(P)
    q = np.full(len(P), np.nan)
    if ok.any(): q[ok] = bh(P[ok])
    cand = ok & (q > alpha) & (~np.asarray(resolved, bool)) & (np.asarray(n_draws) < cap)
    if final_floor is not None and cand.any():
        Ph = P.copy(); Ph[cand] = np.minimum(Ph[cand], np.broadcast_to(np.asarray(final_floor, float), P.shape)[cand])
        qh = np.full(len(P), np.nan); qh[ok] = bh(Ph[ok])
        cand &= qh <= alpha
    return cand


def bh_by(df, pcol, by=None):
    """BH q of column pcol inside each family (by); NaN P stays NaN"""
    q = pd.Series(np.nan, index=df.index)
    m = df[pcol].notna()
    if by is None:
        if m.any(): q[m] = bh(df.loc[m, pcol].values)
    else:
        for _, ix in df[m].groupby(by).groups.items():
            q[ix] = bh(df.loc[ix, pcol].values)
    return q


def qname(pcol):
    """name of the q column of a P column: only the final '_P' is replaced (mp03 used str.replace, which turned FCS_w_PN_P into FCS_w_qN_q)"""
    assert pcol.endswith('_P'), pcol
    return pcol[:-2] + '_q'


def p_threshold_bh(P, alpha=ALPHA):
    """largest P rejected by BH at alpha in this family (0 when nothing is rejected): the per-test threshold that the run really applied"""
    P = np.asarray(P, float); P = P[~np.isnan(P)]
    if len(P) == 0: return 0.0
    q = bh(P); r = P[q <= alpha]
    return float(r.max()) if len(r) else 0.0


def p_threshold_new_test(P, alpha=ALPHA):
    """the P that ONE more test needs to be rejected by BH if it joined this family: alpha x (k + 1) / (m + 1), k = tests rejected now,
    m = tests of the family. This is the threshold a planted control is read at (a family with no rejection gives alpha / (m + 1),
    not alpha)."""
    P = np.asarray(P, float); P = P[~np.isnan(P)]
    if len(P) == 0: return alpha
    k = int((bh(P) <= alpha).sum())
    return alpha * (k + 1) / (len(P) + 1)


def rss_mb():
    try:
        import psutil
        return psutil.Process().memory_info().rss / 1e6
    except Exception:
        return float('nan')
