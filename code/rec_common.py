"""rec_common.py (SatChain v5.0, 2026-11-26): shared helpers of the repaired recurrence analysis (rec_*.py), the v5.0 successor of the
v4.9 MSSP lane (mp01-mp07, kept UNCHANGED in this folder as the baseline).

What is imported from the baseline and what is new
  imported, unchanged : mp_common.Fasta / window_shuffle / markov_null / bh ; mp01_recurrence.kmer_codes / anchors / chain_blocks /
                        block_metrics / union_len / merge_iv / window_scores / profile ; mp02_token_indices.* ; mp05 planting functions
  new here            : window_identity (the mp01 window statistic, all windows in one FFT batch: same numbers, see test_rec_v50),
                        own-locus nulls, the sequential (adaptive) Monte-Carlo P, BH per family with the right column names, md5, seeds,
                        explicit input paths (mp_common derives its paths from the folder it sits in, which is wrong outside the lane).
Inputs (read only): the architecture tables of THE RUN ({s.arch}/loci.tsv, features.tsv through sc5, or the environment variables the
stage sets). Since 2026-11-29 no path of an older tree and no fixed date is in this module (see PATHS / DATE below).
Seeds: every random draw comes from seed_for(base, *key): a stable hash of the object's name, never from the job order or the worker.
"""
import os, sys, json, time, hashlib, zlib
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
import mp_common as MC            # noqa: E402  (baseline, unchanged)
import mp01_recurrence as R1      # noqa: E402  (baseline, unchanged)
import evidence_status as ES      # noqa: E402

VERSION = 'rec_v50.2'
BASE_SEED = 20261126
RUN_DATE = time.strftime('%Y-%m-%d')          # the date of THIS call: written in RUN_INFO_recurrence.tsv and in the manifests, never taken from an older run
# De novo rule (author, 2026-11-29): no path of an older tree and no fixed date in this module.
#  - output names carry NO date by default (the stage DAG declares fixed names; the date of the run is in RUN_INFO_recurrence.tsv).
#    SATCHAIN_REC_DATE=<date> adds '_<date>' to every table name (the names of the 2026-11-26 runs are reproduced with that date).
#  - the input tables come from the run: SATCHAIN_REC_LOCI / SATCHAIN_REC_FEATURES (set by the stage), else {s.arch}/loci.tsv and
#    features.tsv of the run root that sc5 names (SATCHAIN_ROOT, else config/settings.toml [paths] run_root). Nothing else is tried.
#  - the *_FIX tables and the baseline folder (v1 readings of an older run) exist ONLY when their environment variable names them:
#    an optional, named regression input that is skipped when absent.
DATE = os.environ.get('SATCHAIN_REC_DATE', '').strip()
try:
    import sc5 as _sc5
except Exception:                               # pragma: no cover  (sc5 sits beside this file)
    _sc5 = None


def _from_run(*parts):
    """a path inside the run that sc5 names, or '' when no run root is configured (tests on synthetic input)"""
    try:
        base = _sc5.run_root() if parts[0] == '@run' else _sc5.path(parts[0])
        return os.path.join(base, *parts[1:]).replace('\\', '/')
    except Exception: return ''


def setting(key, default=None):
    """a key of config/settings.toml [recurrence]; SATCHAIN_REC_<KEY> in the environment wins ('true' / 'false' and numbers are converted)"""
    e = os.environ.get('SATCHAIN_REC_' + key.upper())
    if e is not None:
        if e.strip().lower() in ('true', 'false'): return e.strip().lower() == 'true'
        try: return type(default)(e) if isinstance(default, (int, float)) and not isinstance(default, bool) else e
        except ValueError: return e
    try: return _sc5.settings().get('recurrence', {}).get(key, default)
    except Exception: return default


PATHS = dict(
    loci=os.environ.get('SATCHAIN_REC_LOCI') or _from_run('arch', 'loci.tsv'),
    loci_gar_fix=os.environ.get('SATCHAIN_REC_LOCI_FIX', ''),
    features=os.environ.get('SATCHAIN_REC_FEATURES') or _from_run('arch', 'features.tsv'),
    features_gar_fix=os.environ.get('SATCHAIN_REC_FEATURES_FIX', ''),
    baseline=os.environ.get('SATCHAIN_REC_BASELINE', ''),
)
FA = {}
try:
    # the FASTA of each genome comes from the genome config of the call (sc5; SATCHAIN_CONFIG is exported by the driver).
    # SATCHAIN_REC_GENOMES="Gar Mac" narrows the list; "@driver" = the genomes of the driver call (SATCHAIN_GENOMES)
    _gl = os.environ.get('SATCHAIN_REC_GENOMES', '@driver'); _gl = os.environ.get('SATCHAIN_GENOMES', '') if _gl.strip() == '@driver' else _gl
    for _g in (_gl.replace(',', ' ').split() or _sc5.genomes()):
        try: FA[_g] = _sc5.fasta(_g)
        except KeyError: pass
except Exception:
    FA = {}
for _k in [k[len('SATCHAIN_REC_FASTA_'):] for k in os.environ if k.startswith('SATCHAIN_REC_FASTA_')]:
    FA[_k] = os.environ['SATCHAIN_REC_FASTA_' + _k]
OUT = os.environ.get('SATCHAIN_REC_OUT') or _from_run('@run', 'recurrence')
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


def fname(stem, ext='.tsv'):
    """name of an output table: <stem><ext>, or <stem>_<date><ext> when SATCHAIN_REC_DATE is set"""
    return f'{stem}_{DATE}{ext}' if DATE else f'{stem}{ext}'


def table_files(out, stem, ext='.tsv'):
    """the files of one table in a folder: <stem><ext> and / or <stem>_<yyyy-mm-dd><ext> (dated names of earlier code are still read)"""
    import glob
    f = [os.path.join(out, stem + ext)] if os.path.exists(os.path.join(out, stem + ext)) else []
    return sorted(set(f + glob.glob(os.path.join(out, f'{stem}_[0-9][0-9][0-9][0-9]-[0-9][0-9]-[0-9][0-9]{ext}'))))


def scope_files(out, stem, ext='.tsv.gz'):
    """the per-scope files of a table: <stem>_<scope><ext>, with or without the date"""
    import glob, re as _re
    rx = _re.compile(_re.escape(stem) + r'_[A-Za-z0-9.+-]+?(_[0-9]{4}-[0-9]{2}-[0-9]{2})?' + _re.escape(ext) + '$')
    return sorted(x for x in glob.glob(os.path.join(out, f'{stem}_*{ext}')) if rx.match(os.path.basename(x)))


def read_tables(out, stem, ext='.tsv', scoped=False):
    f = scope_files(out, stem, ext) if scoped else table_files(out, stem, ext)
    return pd.concat([pd.read_csv(x, sep='\t') for x in f], ignore_index=True) if f else None


def run_info(out, step, **kw):
    """one row per step of this folder: the date of the run, the version, the input tables and their md5 (replaces the date in the names)"""
    p = os.path.join(out, fname('RUN_INFO_recurrence')); rows = []
    if os.path.exists(p): rows = [r for r in pd.read_csv(p, sep='\t', dtype=str).fillna('').to_dict('records') if r.get('step') != step]
    r = dict(step=step, run_date=RUN_DATE, finished=time.strftime('%Y-%m-%d %H:%M:%S'), rec_version=VERSION, base_seed=BASE_SEED, rounds=','.join(map(str, ROUNDS)),
             loci=PATHS['loci'], loci_md5=md5(PATHS['loci']) if PATHS['loci'] and os.path.exists(PATHS['loci']) else 'absent',
             features=PATHS['features'], features_md5=md5(PATHS['features']) if PATHS['features'] and os.path.exists(PATHS['features']) else 'absent',
             genomes=' '.join(f'{g}={p_}' for g, p_ in sorted(FA.items())), baseline=PATHS['baseline'] or 'none')
    r.update({k: str(v) for k, v in kw.items()}); rows.append(r)
    write_tsv(pd.DataFrame(rows).fillna(''), p); return p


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
    return dict(version=VERSION, base_seed=BASE_SEED, rounds=list(ROUNDS), h_stop=H_STOP, alpha=ALPHA, window=W, step=STEP, lmax=LMAX,
                tail=[TAIL_ON, TAIL_KEEP, TAIL_EXC, TAIL_MIN_DRAWS, TAIL_MIN_DISTINCT, TAIL_MAX_CV, TAIL_FLOOR_FACTOR],
                mc_schedule=MC_SCHEDULE, seq=[list(SEQ_LOOKS), SEQ_EPS, SEQ_ALWAYS])


def load_loci():
    """the architecture loci of the run (every row of its loci table). An optional *_FIX table (environment only) replaces classes."""
    if not PATHS['loci'] or not os.path.exists(PATHS['loci']):
        raise SystemExit(f"rec_common: no locus table ({PATHS['loci'] or 'SATCHAIN_REC_LOCI not set and no run root configured'}); "
                         'the recurrence steps read {s.arch}/loci.tsv of the run, nothing of an older tree')
    L = pd.read_csv(PATHS['loci'], sep='\t')
    if 'species' not in L.columns and 'genome' in L.columns: L['species'] = L.genome          # architecture loci.tsv of the chain names the column genome
    if 'span_bp' not in L.columns: L['span_bp'] = L.end - L.start0
    if 'dominant_family' not in L.columns: L['dominant_family'] = ''
    L['arch_class_v49'] = L.arch_class
    if PATHS['loci_gar_fix'] and os.path.exists(PATHS['loci_gar_fix']):
        c = pd.read_csv(PATHS['loci_gar_fix'], sep='\t', usecols=['locus_id', 'arch_class']).set_index('locus_id').arch_class
        L['arch_class'] = L.locus_id.map(c).fillna(L.arch_class)
    return L


def load_features(usecols=None):
    """architecture features of the run; an optional *_FIX table (environment only) replaces the rows of its genomes"""
    if not PATHS['features'] or not os.path.exists(PATHS['features']):
        raise SystemExit(f"rec_common: no feature table ({PATHS['features'] or 'SATCHAIN_REC_FEATURES not set and no run root configured'})")
    a = pd.read_csv(PATHS['features'], sep='\t', usecols=usecols)
    p = PATHS['features_gar_fix']
    if p and os.path.exists(p):
        b = pd.read_csv(p, sep='\t', usecols=usecols)
        a = pd.concat([a[~a.genome.isin(set(b.genome))], b], ignore_index=True)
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
ROUNDS = (99, 499)               # cumulative number of draws per round; the last one is the stated cap. CHANGED 2026-11-29 (author: the
                                 # permutations of a run must take minutes): was (99, 999, 9999). In the 'tail499' schedule a P that 499
                                 # draws cannot resolve is read from a fitted tail (tail_p below). F8c: that tail P is an EXTRAPOLATION
                                 # (anti-conservative on skewed nulls, mc_tail.py): tail499 is a named NON-DEFAULT mode of the token step
                                 # and its rows never go above SUPPORTED_PROVISIONAL. The fixed schedules of rec01 / rec04 / rec06 / rec07
                                 # read the empirical P of these rounds, never a tail P.
ROUNDS_EXHAUSTIVE = (99, 999, 9999)   # the old schedule: kept for the comparison test (tests/test_rec_tail.py) and for a rerun on request
# ---- tail approximation of a permutation P: ONE copy, in mc_tail.py (a module without side effects, also used outside this lane).
# The names stay available here (C.tail_p, C.TAIL_*); rec03 reads the switch as C.TAIL_ON.
from mc_tail import TAIL_ON, TAIL_KEEP, TAIL_EXC, TAIL_MIN_DRAWS, TAIL_MIN_DISTINCT, TAIL_MAX_CV, TAIL_FLOOR_FACTOR, tail_p     # noqa: E402,F401


# ---- sequential decision under BH with a stated error bound (2026-11-29 night; author decision 2.2: "a statistically valid sequential
# Monte Carlo procedure or conservative stopping bounds, with unresolved cases explicitly retained when the budget is reached").
# Method: Gandy and Hahn 2014 (MMCTest, Scand. J. Stat. 41:1083) with a fixed look schedule. At look r a statistic with h null values
# >= observed among n draws has the Clopper-Pearson interval [lo, hi] of its exact P at one-sided error eps / (2 m R) (m statistics in
# the BH family, R looks: Bonferroni, so with probability >= 1 - eps EVERY interval of every look covers, whatever the dependence
# between the tests and whatever rule chose who was drawn further). BH is monotone, hence on that event
#     BH(upper bounds)  is a subset of  BH(exact P)  is a subset of  BH(lower bounds)
# 'rejected' = in BH(hi); 'not_rejected' = not in BH(lo); 'undecided' = the rest: they get the next look, and what is still undecided
# when the looks or the wall-time budget end is UNRESOLVED (never an absence). No decision reads a fitted tail.
MC_SCHEDULE = str(setting('mc_schedule', 'sequential_ci'))     # 'sequential_ci' (default since 2026-11-29 night) | 'tail499' (the schedule of 2026-11-29 day: ROUNDS + tail P)
SEQ_LOOKS = tuple(int(x) for x in str(setting('seq_looks', '24,99,499,1999,4999,9999,19999,49999,99999,199999')).split(','))   # PROPOSAL: cumulative draws at the looks
SEQ_EPS = float(setting('seq_error', 0.01))                    # PROPOSAL: probability that any decided statistic of a family differs from BH on the exact P (MMCTest used 0.01)


def cp_bounds(h, n, tail):
    """Clopper-Pearson bounds of a binomial proportion, one-sided error `tail` on each side (arrays). n = 0 gives [0, 1]."""
    from scipy.stats import beta
    h = np.asarray(h, float); n = np.asarray(n, float); lo = np.zeros(h.shape); hi = np.ones(h.shape)
    a = (h > 0) & (n > 0); b = (h < n) & (n > 0)
    lo[a] = beta.ppf(tail, h[a], n[a] - h[a] + 1); hi[b] = beta.ppf(1 - tail, h[b] + 1, n[b] - h[b])
    return lo, hi


def bh_reject(p, alpha=ALPHA):
    """BH step-up rejection set (bool array) of a family; NaN is not in the family"""
    p = np.asarray(p, float); ok = ~np.isnan(p); out = np.zeros(len(p), bool); m = int(ok.sum())
    if not m: return out
    s = np.sort(p[ok]); k = np.nonzero(s <= alpha * np.arange(1, m + 1) / m)[0]
    if len(k): out[ok] = p[ok] <= alpha * (k[-1] + 1) / m
    return out


def seq_bounds(h, n, exact_p=None, m=None, looks=None, eps=None):
    """[lo, hi] of every statistic of ONE BH family from its counts. exact_p: array with the exact P where it is known (orders
    enumerated, P = 1 by construction), NaN elsewhere: lo = hi = that P. m = family size (default: len(h))."""
    h = np.asarray(h, float); n = np.asarray(n, float); m = m or len(h); looks = looks or SEQ_LOOKS; eps = SEQ_EPS if eps is None else eps
    lo, hi = cp_bounds(h, n, eps / (2.0 * max(1, m) * len(looks)))
    if exact_p is not None:
        e = ~np.isnan(np.asarray(exact_p, float)); lo[e] = np.asarray(exact_p, float)[e]; hi[e] = lo[e]
    return lo, hi


def seq_classify(lo, hi, alpha=ALPHA):
    """decision per statistic of one family: array of 'rejected' | 'not_rejected' | 'undecided' (see the block comment above)"""
    rej = bh_reject(hi, alpha); poss = bh_reject(lo, alpha)
    return np.where(rej, 'rejected', np.where(poss, 'undecided', 'not_rejected'))


SEQ_ALWAYS = int(setting('seq_always_draws', 9999))            # PROPOSAL: looks up to this many draws are always taken by an undecided statistic (the cap of the reference schedule)


def seq_plan(h, n, exact_p=None, m=None, looks=None, eps=None, alpha=ALPHA, always=None, at=None, cap=None):
    """one step of the sequential procedure for ONE family. Returns (decision, lo, hi, next): next = the number of draws (a look) the
    undecided statistics of this family go to, or None when the family is finished (nothing undecided, or the last look is reached,
    or no later look can certify one more rejection even if no further null value reached the observed one: then the remaining
    statistics stay undecided = UNRESOLVED and no draw is spent on a certification that cannot happen). Looks <= `always` are taken
    whenever a statistic is undecided. The choice of the next look never changes the validity of a decision (every interval of every
    look covers together, see above). at = draws made for each statistic (default n; n is smaller when some draws gave no value).
    cap = the largest number of draws each statistic may get (cost rule of its pair); a statistic at its cap draws no further."""
    looks = list(looks or SEQ_LOOKS); always = SEQ_ALWAYS if always is None else always
    h = np.asarray(h, float); n = np.asarray(n, float); m = m or len(h); at = n if at is None else np.asarray(at, float)
    lo, hi = seq_bounds(h, n, exact_p, m, looks, eps); dec = seq_classify(lo, hi, alpha); und = dec == 'undecided'
    capv = np.full(len(h), float(looks[-1])) if cap is None else np.asarray(cap, float)
    und = und & (at < capv)
    if not und.any(): return dec, lo, hi, None
    cur = at[und].min(); later = [N for N in looks if N > cur]
    if not later: return dec, lo, hi, None
    nrej = int((dec == 'rejected').sum())
    for N in later:
        if N <= always: return dec, lo, hi, N
        n2 = np.where(und & (at < N), n + (np.minimum(N, capv) - at), n); _, hi2 = seq_bounds(h, n2, exact_p, m, looks, eps)
        if int(bh_reject(hi2, alpha).sum()) > nrej: return dec, lo, hi, N
    return dec, lo, hi, None


def bc_p(h, n, h_stop=None):
    """the Besag-Clifford (1991) sequential P of a statistic drawn until h_stop null values >= observed or a cap: h / n when stopped by
    h_stop, (h + 1) / (n + 1) at the cap. (The column _Pemp of the 'tail499' and 'exhaustive' schedules is (1 + h) / (1 + n) in both
    cases: never smaller than this P, hence valid and slightly conservative.)"""
    h_stop = H_STOP if h_stop is None else h_stop
    return h / n if (n and h >= h_stop) else (h + 1.0) / (n + 1.0)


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


# ------------------------------------------------------------------------------------------------ control cells: called / TESTED (F8c)
CTRL_MIN_TESTED_SHARE = float(setting('control_min_tested_share', 0.5))    # PROPOSAL: a NEG- cell with fewer tested planted cases than this share of the planted ones cannot pass


def _truthy(v): return str(v).strip().lower() in ('true', '1', '1.0')


def stat_tested(P, degenerate=False):
    """THE definition of 'tested' of the recurrence lane (F8d; it was written twice and differently): a statistic is TESTED when it has a
    P AND its null is not degenerate (a null whose every draw equals the observed value says nothing). A P = 1 by construction (exact:
    no shared label) IS tested. Used by rec05.pair_evidence (status NOT_TESTED otherwise), rec03.control_power and rec07.control_power
    (n_tested), hence by validate_tested and the gate recompute. Scalars give a bool, arrays a boolean Series.
    F8e, stated so nobody reads more into it: (a) a statistic with a DEGENERATE null keeps its P (1) in the pair table and therefore
    stays in the BH denominator m of its family, but counts as NOT tested here: conservative on both sides (m is not shrunk, and the
    pair is no evidence of a correct non-call). (b) A P = 1 BY CONSTRUCTION counts as tested although it can never be called: a NEG-
    cell made only of such pairs passes trivially, so the control tables carry n_by_construction and the validation rows count those
    cells (neg_cells_only_by_construction). The rule itself is not changed."""
    if np.ndim(P) == 0: return bool(pd.notna(P) and not _truthy(degenerate))
    P = pd.to_numeric(pd.Series(P), errors='coerce'); t = P.notna()
    if np.ndim(degenerate) != 0: t = t & ~pd.Series(degenerate, index=P.index).map(_truthy).astype(bool)
    elif _truthy(degenerate): t = t & False
    return t


def validate_tested(pos, neg, col, pos_keys, neg_keys=('control',), tested_col='n_tested', min_share=None):
    """evidence_status.validate_frame with the false-call rate of the NEG- controls read as called / TESTED (verifier, 2026-11-29: a
    planted negative that could not be tested was counted as 'not called', which dilutes the rate: 14 of 48 unrelated groups tested).
      NEG-  the rows of one control type are added as before, with n = the number of planted cases that were TESTED;
            a NEG- cell (row) with tested < min_share x planted (or none tested) is 'too few tested': the validation is then at most
            PROVISIONAL (never VALIDATED on cases that were mostly not tested). A FAILED_VALIDATION stays (a false call is a false call).
      POS-  unchanged: recovered / PLANTED per cell (a planted positive the method cannot test is a positive it does not recover).
      NOT FINISHED (column n_not_finished: planted cases cut by the wall-time budget; F8d, corrected F8e).
            UNIT: the call is one value per GROUP = the frames passed in (rec03: one index x size; rec07: components x structures),
            the unit that carries method_validation; inside it every POS- cell and every NEG- type is judged alone, as always.
            A failure that the finished cases already make CERTAIN stands: cells are judged in the best case for the unfinished
            ones (a cut POS- case counted as recovered, a cut NEG- case as tested and not called); what fails even so is
            FAILED_VALIDATION, its failing cells stay listed and the unfinished cells are listed beside them. Only a group with no
            such failure and at least one unfinished case is PROVISIONAL ('not finished within the budget'); it never passes.
    A table without the column tested_col is read as before (n). Returns the dict of validate_frame plus neg_tested, neg_planted,
    too_few (labels of the NEG- cells with too few tested cases)."""
    min_share = CTRL_MIN_TESTED_SHARE if min_share is None else min_share
    def _nf(d): return pd.to_numeric(d['n_not_finished'], errors='coerce').fillna(0).astype(int) if ('n_not_finished' in d.columns and len(d)) else pd.Series(0, index=d.index, dtype=int)
    neg = neg.copy(); neg0 = neg.copy(); few = []
    # way back: control_min_tested_share < 0 gives the reading of before F8c (called / planted, no 'too few tested' rule).
    # KNOWN CONSEQUENCE (open decision for the author): a NEG- control type that is untestable BY DESIGN (unrelated loci without a shared
    # label, one-label-pair groups with a degenerate null) has few or no tested cases, so every cell that holds it reads PROVISIONAL.
    if tested_col in neg.columns and len(neg) and min_share >= 0:
        nt = pd.to_numeric(neg[tested_col], errors='coerce').fillna(0).astype(int); n0 = pd.to_numeric(neg['n'], errors='coerce').fillna(0).astype(int)
        keys = [k for k in dict.fromkeys(tuple(neg_keys) + tuple(pos_keys)) if k in neg.columns]
        few = [' '.join(f'{k}={r[k]}' for k in keys) + f': {t} of {n} tested' for (_, r), t, n in zip(neg.iterrows(), nt, n0) if t == 0 or t < min_share * n]
        planted = int(n0.sum()); neg['n'] = nt + _nf(neg); neg = neg[neg['n'] > 0]             # best case for the cut NEG- cases: tested, not called
    else: planted = int(pd.to_numeric(neg['n'], errors='coerce').fillna(0).sum()) if len(neg) else 0
    unfin = [' '.join(f'{k}={r[k]}' for k in dict.fromkeys(tuple(neg_keys) + tuple(pos_keys)) if k in d.columns) + f': {int(u)} of {int(r["n"])} not finished'
             for d, src in ((pos, pos), (neg, neg0)) for (_, r), u in zip(src.iterrows(), _nf(src)) if u > 0]
    if len(pos) and _nf(pos).sum(): pos = pos.copy(); pos[col] = pd.to_numeric(pos[col], errors='coerce').fillna(0) + _nf(pos)      # best case for the cut POS- cases: recovered
    V = dict(ES.validate_frame(pos, neg, col, pos_keys, neg_keys))
    if few and V['validation'] == 'VALIDATED':
        V['validation'] = 'PROVISIONAL'; V['failing'] = list(V.get('failing') or []) + [f'NEG- cells with too few tested cases (< {min_share:g} of the planted): ' + '; '.join(few)]
    # F8e (round-3 review): a FAILED_VALIDATION that holds in the best case for the cut cases STANDS and keeps its failing cells; the
    # unfinished cells are listed beside them. Without such a failure a group with cut cases is PROVISIONAL, never VALIDATED.
    nf = int(_nf(pos).sum() + _nf(neg0).sum())
    if nf:
        txt = f'{nf} planted cases not finished within the wall-time budget (run again to finish them): ' + '; '.join(unfin)
        if V['validation'] == 'FAILED_VALIDATION': V['failing'] = list(V.get('failing') or []) + [txt]
        else: V['validation'] = 'PROVISIONAL'; V['failing'] = [x for x in (V.get('failing') or []) if 'too few tested' in x] + [txt]
    V.update(neg_tested=int(neg0[tested_col].sum()) if (tested_col in neg0.columns and len(neg0) and min_share >= 0) else (int(neg['n'].sum()) if len(neg) else 0), neg_planted=planted, too_few=few, not_finished=nf, unfinished=unfin)
    return V


def rss_mb():
    try:
        import psutil
        return psutil.Process().memory_info().rss / 1e6
    except Exception:
        return float('nan')
