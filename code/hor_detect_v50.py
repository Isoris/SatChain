#!/usr/bin/env python3
"""hor_detect_v50.py (SatChain v5.0, 2026-11-26): higher-order repeats (HOR) on the copy chain of every catalogue run, with planted
controls stored next to every result and an evidence status per run (vocabulary: evidence_status.py).

The case this step is for: the library stores the SHORT monomer and its variants follow a fixed order along the copy chain (Mac LG20
type). Stored units that are n x a shorter unit belong to step 03 (03_unit_reduction), variant memory to 53b, units made of several
families to multi_family_units / the architecture layer: their results are JOINED here per run, not recomputed.

REPAIRS of 62_hor_detect.py / hor01-03 (those files are unchanged; the old behaviour stays visible in columns):
 1 order      62 returned the FIRST passing lag (call_hor: `if ok: return n`). Here every lag is kept with its statistics
              (hor_lags_<G>.tsv). A lag PASSES when identity(n) - identity(1) >= MIN_EXCESS and identity(n) > the null p99 of that lag.
              A lag is a CANDIDATE order when it passes, lag 2n passes with >= half the excess limit (lag 3n is the column lag_3n),
              and the mean identity at lags n, 2n, 3n exceeds the mean at the other lags up to 3n by >= MIN_EXCESS / 2. The order is the
              SMALLEST candidate whose excess is comparable to the largest candidate excess (>= COMPARABLE x max, minus 2 null sd):
              a true order n peaks at n, 2n, 3n and not at its proper divisors; a divisor that passes with comparable identity IS
              the order; a divisor that passes with clearly lower identity is written to `subperiod_lags` (partial similarity
              between slots). `order_first_pass_v62` = 62's own call_hor() (imported) on the same profile cut to 62's lag cap.
 2 cap        62: max_lag = min(40, copies // 3), orders to max_lag // 3. Here a lag is tested while >= MIN_PAIRS_PER_LAG usable copy
              pairs exist (to MAX_LAG) and an order needs lag 2n: max_order_testable = lags tested // 2, a column per run. The k-mer
              interval spectrum tests units to SPECTRUM_MAX_INT bp independently of the copy count (max_order_testable_spectrum).
              Beyond both, the run is NOT TESTED (`scope_tested`), never 'absent'.
 3 unit bp    never order x nominal unit. `unit_bp_genomic_*` = genomic distance between the starts of copy i and copy i + order
              (median, IQR, n) and `unit_bp_spectrum` = the long peak of the k-mer interval spectrum; `unit_bp_agree` says whether
              they agree within UNIT_BP_TOL. 62's old estimate is kept as `hor_bp_estimate_v62` for comparison only.
 4 65         pattern mining is a cross-check column set, never a call. Its informative range is a cut DERIVED from the NEG-
              controls of this run (smallest pattern length at or above which <= MAX_FALSE of the NEG- arrays show a pattern above
              the shuffled null; default MINE65_DEFAULT_MIN_LENGTH when no control was mined).
 5 controls   POS- / NEG- arrays are generated with fixed seeds and analysed by the SAME function as the real runs
              (hor_controls.tsv, hor_power.tsv, hor_method.json). The status of a real run uses the power of ITS cell.
 6 domains    a run >= WINDOW_MIN_RUN copies is also tested in windows of WINDOW copies (step WINDOW_STEP): a HOR that covers a
              part of a run (LG20 in the v4.9 runs) is found as a domain (>= DOMAIN_MIN_WINDOWS consecutive windows, same order).
 7 chain      62 tests the confident copies in order, so a monomer that is weak or truncated in some units shifts the register. Here
              two chains are tested when a run has such tiles: 'usable_copies' (62's chain; usable = complete and identity >=
              CONF_MIN_IDENTITY) and 'all_tiles' (every tile keeps its place; identity still only between usable copies). See
              analyse_chain for the choice; both orders are written, and the unit in bp is what must agree between them.
 8 decision   per run: lag rule AND p_order <= P_MAX_CALL. Order statistic = the smaller excess of lag n and lag 2n; its null = the
              maximum of that statistic over every testable order in PERM draws of the exchangeable null (62: p of the largest single
              lag excess, then Benjamini-Hochberg over the runs of one call). A rule that depends on the run set cannot be applied
              to a control, so q_bh (of 62's p_max) is written as a column and does not decide. The excess is standardised by the
              null sd of its lag (lags with few pairs are noisy). A domain with another order replaces the run-level order (repair 6). The comb contrast uses lags 1..3n
              only, because real arrays lose the register with distance (copy indels).
 9 identity   1 - edit distance / longer length (edlib). 62: (matches - gaps) / longer length (Biopython). Equal for copies without
              indels; with indels 62's value is lower (a gap counts twice). Without edlib the 62 function is used.

FROM 62_hor_detect.py, imported unchanged: null_draws (null of the lag medians and of the maximum excess), call_hor (old first-pass
order), bh, Fasta. Re-implemented with the same definition, vectorised: the k-mer interval spectrum (spectrum_hist; the unit test
compares it with 62.spectrum). FROM 65_hor_mining.py, imported unchanged: louvain, coverage_of (HTRM), null_coverage, choose_t, expand.

Gene arrays are tested like every run (`is_gene_array`). Runs below MIN_COPIES usable copies or MIN_UNIT_BP are NOT_TESTED with reason.

PROGRESSIVE SAVING (checkpoint.py, 2026-11-27): `controls` saves every analysed control array (unit = control_id) and `run` every
analysed catalogue run (unit = run_id: result row, lag rows, window rows) to <dest>/_checkpoint/ as soon as it is done; a restart skips
the saved units. The fingerprint holds the settings, the md5 of this script, 62, 65 and evidence_status.py, and the md5 / size+mtime
of the inputs; a checkpoint written with another fingerprint is moved aside, never mixed. Every unit is seeded from its own key
(seed_of(control_id / run_id), as before), so the order of work does not matter; only the parent process writes; BH, the joins,
the statuses and the sorting run after loading. The final tables are built from the saved units in both cases (fresh or resumed),
so an interrupted-then-resumed run gives byte-identical tables (tests/test_hor_v50.py, part 8). --fresh starts again.

usage:  hor_detect_v50.py controls --dest <dir> [--reps 10] [--workers 2] [--quick] [--fresh]
        hor_detect_v50.py run --genome <G> --catalogue <59 catalogue> --copies <03 copies> [...] --fasta <genome fa> --dest <dir>
                 [--o2 <53b_o2_runs.tsv>] [--reduction <03_unit_reduction.tsv> ...] [--level1 <level1_runs.tsv>]
                 [--multi-family <multi_family_units.tsv>] [--workers 2] [--runs id,...] [--fresh]
outputs <dest>/: hor_controls.tsv hor_power.tsv hor_controls_summary.tsv hor_mine65_controls.tsv hor_method.json   (controls)
                 hor_calls_<G>.tsv (ONE row per catalogue run) hor_lags_<G>.tsv hor_windows_<G>.tsv hor_promoted_<G>.tsv hor_summary_<G>.tsv
"""
import argparse, bisect, collections, csv, importlib.util, json, os, random, sys, time, zlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import evidence_status as ES
import checkpoint as CK
try: import edlib
except ImportError: edlib = None
csv.field_size_limit(1 << 30)

METHOD = 'hor_lag_v50'
SEED = 5062
# ---- the chain
MIN_COPIES = 20            # usable copies needed to test a run: order PLAUSIBLE_ORDER needs lag 2 x 6 with MIN_PAIRS_PER_LAG pairs
PLAUSIBLE_ORDER = 6        # the order of the one HOR of the submitted thesis; a NOT_DETECTED statement must cover the control orders up to it
MIN_UNIT_BP = 20           # below: copies too short for a between-variant identity (micro-satellites); NOT_TESTED
CONF_MIN_IDENTITY = 80.0   # usable copy = complete and identity >= this (the catalogue's confident class, as 62)
# ---- the lag test
MAX_LAG = 80               # lags tested per run (62: 40)
MIN_PAIRS_PER_LAG = 8      # a lag is tested while this many usable pairs exist
PAIRS = 60                 # pairs sampled per lag (62: 150)
POOL = 600                 # random pairs of the exchangeable null (62: 2000)
PERM = 1000                # null draws
P_MAX_CALL = 0.001         # needs p_max = 1 / (PERM + 1): the observed maximum excess above every null draw
MIN_EXCESS = 0.03          # identity(n) - identity(1), as 62
HARMONIC_EXCESS_FRACTION = 0.5   # lags 2n, 3n need this share of MIN_EXCESS, as 62
COMPARABLE = 0.75          # a candidate whose excess is >= this share of the largest candidate excess is 'comparable'
V62_MAX_LAG = 40           # 62's cap, used only for order_first_pass_v62
# ---- domains
WINDOW = 120; WINDOW_STEP = 60; WINDOW_MIN_RUN = 240; WINDOW_MAX_LAG = 40; WINDOW_PAIRS = 40; WINDOW_POOL = 300; DOMAIN_MIN_WINDOWS = 2
MAX_WINDOWS = 60           # windows per run (evenly spaced when a run has more; windows_possible is written)
# ---- unit length
UNIT_BP_TOL = 0.02         # genomic and spectrum unit agree within this fraction
SPECTRUM_KS = (15, 21, 31); SPECTRUM_DECIDE_K = 31
SPECTRUM_MAX_INT = 20000   # bp, as 62
SPECTRUM_MAX_BP = 400000   # bp of a run read for the spectrum (the first part; written when cut)
SPECTRUM_MIN_REPEATS = 3   # a unit must fit this many times in the analysed sequence
SPECTRUM_MIN_SHARE = 0.15  # share of the k-mer intervals at the long peak (within UNIT_BP_TOL) needed for a spectrum signal
SPECTRUM_MIN_KMERS = 200
# ---- 65 cross-check
MINE65_MAX_COPIES = 150; MINE65_T = (0.90, 0.92, 0.94, 0.96, 0.98, 0.99); MINE65_NULL = 10; MINE65_MAX_UNIT = 40; MINE65_MIN_REPEATS = 3
MINE65_DEFAULT_MIN_LENGTH = 4
# ---- controls: the grid. A power cell = unit tier x noise tier x between-slot divergence x copies x order
ORDERS = (2, 3, 4, 6, 8, 12, 20)
BETWEEN = (0.05, 0.15, 0.30)                      # divergence between the slot consensuses
COPIES = (20, 40, 100, 300, 600)                  # 40-600 asked; 20 added because runs are tested from MIN_COPIES
NOISE = {'A': (0.01, 0.05), 'B': (0.08, 0.15)}    # divergence of a copy from its slot consensus. A = asked range; B added (real runs)
UNIT_TIERS = {'S': (20, 59), 'M': (60, 400), 'L': (401, 1000)}   # monomer bp. M = asked range; S and L added (real runs)
REPS_SHARE = {'S': 1.0, 'M': 1.0, 'L': 0.75}      # share of --reps made per unit tier (L arrays are the slowest)
UNIT_TIER_MAX_BP = 2000                           # runs with longer copies are outside every control tier
NOISE_PAIR_LIMIT = {'A': 0.10, 'B': 0.30}         # a real run's tier from 1 - identity(lag 1) (two copies each w from a consensus differ ~2w)
REFERENCE = dict(noise='A', between_min=0.15, copies_min=40)   # POS- cells that decide method_validation (per unit tier), declared before the run
LENVAR = (0.05, 0.20)      # length variation between slots: one deletion or insertion of this share of the monomer (LG20: 192-288 bp)
INDEL_SHARE = 0.1          # share of the mutation events of a copy that are 1-bp indels
NEG_TYPES = ('NEG-mono', 'NEG-shuffled', 'NEG-gradient', 'NEG-two-domain', 'NEG-blocks')


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, fn)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


M62 = _load('satchain_62_hor_detect', '62_hor_detect.py')
_M65 = None


def m65():
    global _M65
    if _M65 is None: _M65 = _load('satchain_65_hor_mining', '65_hor_mining.py')
    return _M65


def ident(a, b):
    if edlib is None: return M62.ident(a, b)
    return 1.0 - edlib.align(a, b)['editDistance'] / max(len(a), len(b), 1)


def seed_of(name, salt=0): return (zlib.crc32(str(name).encode()) ^ SEED ^ (salt * 7919)) & 0x7fffffff


# ====================================================================================================== lag test
def choose_order(prof, p50, p99):
    """all passing lags and the order chosen by support (docstring, repair 1). Returns a dict; order None when no candidate"""
    prof = np.asarray(prof, float); L = len(prof); ex = prof - prof[0]; sd = np.maximum((np.asarray(p99) - np.asarray(p50)) / 2.326, 1e-6)
    passes = [n for n in range(2, L + 1) if ex[n - 1] >= MIN_EXCESS and prof[n - 1] > p99[n - 1]]

    def harmonics_ok(n):
        m = 2 * n                                     # lag 2n is required. 62 also required 3n: with one copy lost or split in a quarter of the
        return m <= L and bool(prof[m - 1] > p99[m - 1] and ex[m - 1] >= MIN_EXCESS * HARMONIC_EXCESS_FRACTION)   # units (LG20 tiles) the MEDIAN at 3n is out of register; 3n is a column

    def contrast(n):                                  # local comb, lags 1..3n: real arrays lose the register with distance (copy indels)
        m = min(L, 3 * n); mult = np.zeros(m, bool); mult[n - 1::n] = True
        return float(prof[:m][mult].mean() - prof[:m][~mult].mean())
    cands = [n for n in passes if harmonics_ok(n) and contrast(n) >= MIN_EXCESS / 2]
    out = dict(passes=passes, candidates=cands, order=None, comparable=[], subperiods=[], contrast=None, lag3n=str())
    if not cands: return out
    exmax = max(ex[n - 1] for n in cands)
    comp = [n for n in cands if ex[n - 1] >= COMPARABLE * exmax - 2 * sd[n - 1]]
    n = min(comp)
    out.update(order=n, comparable=comp, subperiods=[d for d in cands if d < n and n % d == 0], contrast=contrast(n),
               lag3n=('not_testable' if 3 * n > L else 'passes' if (prof[3 * n - 1] > p99[3 * n - 1] and ex[3 * n - 1] >= MIN_EXCESS * HARMONIC_EXCESS_FRACTION) else 'fails'))
    return out


def null_medians(pool_ids, npairs, perm, seed):
    """COPY of 62_hor_detect.null_draws (same generator calls, so p50, p99 and the max statistic are identical to it), which also
    returns the perm x lag matrix of null medians: the order statistic needs the joint draws"""
    g = np.random.default_rng(seed); L = len(npairs); meds = np.empty((perm, L))
    for n in range(L): meds[:, n] = np.median(g.choice(pool_ids, size=(perm, npairs[n]), replace=True), axis=1)
    p50, p99 = np.percentile(meds, 50, axis=0), np.percentile(meds, 99, axis=0)
    mx = (meds[:, 1:] - meds[:, [0]]).max(1) if L > 1 else np.zeros(perm)
    return p50, p99, mx, meds


def block_test(seqs, usable, lo, hi, max_lag, pairs, pool, perm, seed):
    """lag profile, null and order of the tiles lo..hi-1. None when fewer than 4 lags can be tested"""
    rng = random.Random(seed); prof, npairs = [], []
    for lag in range(1, min(max_lag, hi - lo - 1) + 1):
        cand = [i for i in range(lo, hi - lag) if usable[i] and usable[i + lag]]
        if len(cand) < MIN_PAIRS_PER_LAG: break
        smp = rng.sample(cand, min(pairs, len(cand)))
        prof.append(float(np.median([ident(seqs[i], seqs[i + lag]) for i in smp]))); npairs.append(len(smp))
    if len(prof) < 4: return None
    us = [i for i in range(lo, hi) if usable[i]]; m = len(us)
    if m * (m - 1) // 2 <= pool: prs = [(us[i], us[j]) for i in range(m) for j in range(i + 1, m)]
    else:
        seen = set()
        while len(seen) < pool:
            i, j = rng.randrange(m), rng.randrange(m)
            if i != j: seen.add((us[min(i, j)], us[max(i, j)]))
        prs = sorted(seen)
    pool_ids = np.array([ident(seqs[i], seqs[j]) for i, j in prs])
    p50, p99, mx, meds = null_medians(pool_ids, npairs, perm, seed)
    prof = np.array(prof); L = len(prof); obs = float(prof[1:].max() - prof[0]); p_max = (1 + int((mx >= obs).sum())) / (1 + perm)
    ch = choose_order(prof, p50, p99); p_order = ''
    if ch['order'] is not None:                       # order statistic: the smaller standardised excess of lag n and lag 2n; null: its maximum over every testable order
        o = ch['order']; ns = np.arange(2, L // 2 + 1); D = meds - meds[:, [0]]; sd = D.std(0); sd[sd <= 0] = 1.0   # per-lag null sd: lags with few pairs are noisy and must not dominate
        stat = min((prof[o - 1] - prof[0]) / sd[o - 1], (prof[2 * o - 1] - prof[0]) / sd[2 * o - 1]); Z = D / sd
        null = np.minimum(Z[:, ns - 1], Z[:, 2 * ns - 1]).max(1); p_order = (1 + int((null >= stat).sum())) / (1 + perm)
    m62 = min(V62_MAX_LAG, m // 3, L)
    first = M62.call_hor(list(prof[:m62]), list(p99[:m62]), MIN_EXCESS, m62) if m62 >= 6 else None
    call = ch['order'] is not None and p_order <= P_MAX_CALL
    return dict(lo=lo, hi=hi, prof=prof, npairs=npairs, p50=p50, p99=p99, p_max=p_max, p_order=p_order, best_excess=obs, null_max_p99=float(np.percentile(mx, 99)),
                usable=m, max_lag=len(prof), max_order_testable=len(prof) // 2, call=call, order=ch['order'] if call else None,
                order_lag_rule=ch['order'], first_v62=first if (first and p_max <= 0.05) else None, first_v62_lag_rule=first, **{k: ch[k] for k in ('passes', 'candidates', 'comparable', 'subperiods', 'contrast', 'lag3n')})


# ====================================================================================================== unit length
_CODE = np.full(256, 4, np.uint8)
for _i, _c in enumerate(b'ACGT'): _CODE[_c] = _i


def spectrum_hist(seq, k, max_int):
    """counts of the distances (1..max_int) between consecutive occurrences of each canonical k-mer; same definition as
    62_hor_detect.spectrum (which returns shares): k-mers holding a non-ACGT base are skipped"""
    n = len(seq); h = np.zeros(max_int + 1, np.int64)
    if n < k + 1 or k > 31: return h
    c = _CODE[np.frombuffer(seq.encode('ascii', 'replace'), np.uint8)]; bad = c > 3; c2 = np.where(bad, 0, c).astype(np.uint64); m = n - k + 1
    f = np.zeros(m, np.uint64); r = np.zeros(m, np.uint64)
    for j in range(k):
        f = (f << np.uint64(2)) | c2[j:j + m]
        r = r | ((np.uint64(3) - c2[j:j + m]) << np.uint64(2 * j))
    cb = np.concatenate(([0], np.cumsum(bad))); ok = (cb[k:k + m] - cb[:m]) == 0
    can = np.minimum(f, r)[ok]; pos = np.nonzero(ok)[0]
    o = np.argsort(can, kind='stable'); can = can[o]; pos = pos[o]
    same = can[1:] == can[:-1]; d = (pos[1:] - pos[:-1])[same]; d = d[d <= max_int]
    if len(d): h += np.bincount(d, minlength=max_int + 1)[:max_int + 1]
    return h


def spectrum_summary(seq, pitch):
    """per k: top interval; for SPECTRUM_DECIDE_K the long peak (>= 1.5 x pitch), its share within UNIT_BP_TOL, and the share of the
    intervals around one copy (0.5-1.5 x pitch). Signal = long share >= SPECTRUM_MIN_SHARE and >= the one-copy share"""
    out = dict(spectrum_signal='', unit_bp_spectrum='', spectrum_long_share='', spectrum_short_share='')
    lo = max(10, int(0.5 * pitch))
    for k in SPECTRUM_KS:
        h = spectrum_hist(seq, k, SPECTRUM_MAX_INT).astype(float); h[:lo] = 0; tot = h.sum()
        out[f'k{k}_top_interval'] = int(h.argmax()) if tot >= SPECTRUM_MIN_KMERS else ''
        if k != SPECTRUM_DECIDE_K or tot < SPECTRUM_MIN_KMERS: continue
        cs = np.concatenate(([0.0], np.cumsum(h))); cut = int(1.5 * pitch)
        short = (cs[min(cut, len(h))] - cs[lo]) / tot
        best = (0.0, 0)
        if cut < len(h):
            for P in np.argsort(h[cut:])[::-1][:8] + cut:
                a, b = int(P * (1 - UNIT_BP_TOL)), min(len(h), int(P * (1 + UNIT_BP_TOL)) + 1)
                sh = (cs[b] - cs[a]) / tot
                if h[P] > 0 and (sh > best[0] + 1e-12 or (abs(sh - best[0]) <= 1e-12 and P < best[1])): best = (sh, int(a + h[a:b].argmax()))
        fits = best[1] > 0 and best[1] * SPECTRUM_MIN_REPEATS <= len(seq)
        sig = fits and best[0] >= SPECTRUM_MIN_SHARE and best[0] >= short
        out.update(spectrum_signal='yes' if sig else 'no', unit_bp_spectrum=best[1] if sig else '', spectrum_long_peak=best[1] or '',
                   spectrum_long_share=round(best[0], 4), spectrum_short_share=round(float(short), 4))
    return out


def genomic_unit(starts, order, lo, hi):
    d = np.asarray(starts[lo + order:hi]) - np.asarray(starts[lo:hi - order])
    if len(d) == 0: return dict(unit_bp_genomic_median='', unit_bp_genomic_iqr='', unit_bp_genomic_n=0, unit_bp_genomic_share_within_tol='')
    med = float(np.median(d)); q1, q3 = np.percentile(d, [25, 75])
    return dict(unit_bp_genomic_median=int(round(med)), unit_bp_genomic_iqr=f'{int(q1)}-{int(q3)}', unit_bp_genomic_n=len(d),
                unit_bp_genomic_share_within_tol=round(float((np.abs(d - med) <= UNIT_BP_TOL * med).mean()), 3))


def near_multiple(a, b, tol=UNIT_BP_TOL):
    """a and b equal or one an integer multiple of the other, within tol"""
    if not a or not b: return ''
    hi, lo = max(a, b), min(a, b); m = round(hi / lo)
    if m < 1 or abs(hi - m * lo) > tol * hi: return ''
    return 'equal' if m == 1 else 'multiple'


# ====================================================================================================== 65 cross-check
def mine65(seqs, seed):
    """65's alphabet (identity graph > Louvain) and tandem pattern mining (HTRM) on <= MINE65_MAX_COPIES copies; threshold by 65's
    stability rule; pattern only when its coverage exceeds the shuffled-order null p95. A cross-check, never a call"""
    M = m65(); seqs = seqs[:MINE65_MAX_COPIES]; cnt = collections.Counter(seqs); uniq = [s for s, _ in sorted(cnt.items(), key=lambda x: (-x[1], x[0]))]; n = len(uniq)
    S = np.eye(n)
    for i in range(n):
        for j in range(i + 1, n): S[i, j] = S[j, i] = ident(uniq[i], uniq[j])
    w = np.array([cnt[s] for s in uniq], float); idx = {s: i for i, s in enumerate(uniq)}; rng = random.Random(seed); rows, keep = [], {}
    for t in MINE65_T:
        W = np.where(S >= t, S, 0.0) * np.sqrt(np.outer(w, w)); np.fill_diagonal(W, 0); comm = M.louvain(W, seed)
        strings = {'x': [int(comm[idx[s]]) for s in seqs]}
        cov, patterns, per_run, hc = M.coverage_of(strings, MINE65_MAX_UNIT, MINE65_MIN_REPEATS); nul = M.null_coverage(strings, MINE65_MAX_UNIT, MINE65_MIN_REPEATS, MINE65_NULL, rng)
        top = hc.most_common(1)
        rows.append(dict(t=t, monomers=len(set(comm)), hor_coverage=cov, null_coverage=float(np.mean(nul)), null_p95=float(np.percentile(nul, 95)),
                         top_hor_len=len(M.expand(top[0][0], patterns)) if top else 0))
    ch = M.choose_t(rows)
    if ch is None: return dict(mine65_run='yes', mine65_top_length='', mine65_coverage='', mine65_null_p95='', mine65_t='')
    r = rows[ch]
    return dict(mine65_run='yes', mine65_top_length=r['top_hor_len'], mine65_coverage=round(r['hor_coverage'], 3), mine65_null_p95=round(r['null_p95'], 3), mine65_t=r['t'])


# ====================================================================================================== one chain
def analyse_chain(name, starts, ends, usable, seqs, seq_of, do_mine=False):
    """the whole test of one run (real or control). starts / ends / usable / seqs: every tile in genomic order.
    seq_of(a, b) returns the genomic sequence a..b (for the k-mer spectrum). Returns (result dict, lag rows, window rows).
    Two chains are tested when the run has tiles that are not usable copies: 'usable_copies' (62's chain: the confident copies in
    order) and 'all_tiles' (every tile keeps its place). A weak tile that is present in only some units shifts the register of the
    all-tiles chain; a monomer that is weak in some units shifts the usable-copies chain. The chain with a call is used; when both
    call, the one whose unit length agrees with the k-mer spectrum (yes > harmonic > no long peak > no), then usable copies (the
    order then counts monomers, as in 62), then the higher identity at its order.
    Both orders are written (hor_order / order_other_chain): the unit in bp is the quantity that must agree between them."""
    n = len(seqs); nus = int(sum(usable)); base = dict(copies_in_chain=n, copies_usable=nus, tested='no', call='no')
    if nus < MIN_COPIES:
        base['not_tested_reason'] = f'usable copies {nus} < {MIN_COPIES}'; return base, [], []
    iu = [i for i in range(n) if usable[i]]; views = [('usable_copies', iu)] + ([('all_tiles', list(range(n)))] if nus < n else [])
    R = []; lags, wins = [], []
    for vn, idx in views:
        sv = [seqs[i] for i in idx]; uv = [bool(usable[i]) for i in idx]
        r, lg, wn = _analyse_view(name if vn == 'usable_copies' else name + '#all_tiles', [int(starts[i]) for i in idx], [int(ends[i]) for i in idx], uv, sv, seq_of, vn)
        r['chain_used'] = vn; r['_seqs'] = sv; r['_usable'] = uv
        for x in lg + wn: x['run_id'] = name
        R.append(r); lags += lg; wins += wn
    called = [r for r in R if r.get('call') == 'yes']
    rank = {'yes': 3, 'harmonic': 2, 'spectrum_no_long_peak': 1, 'no': 0}
    pick = max(called, key=lambda r: (rank.get(r.get('unit_bp_agree'), 0), r['chain_used'] == 'usable_copies', r.get('id_at_order') or 0)) if called else R[0]
    res = dict(base); res.update({k: v for k, v in pick.items() if not k.startswith('_')})
    if len(R) > 1:
        o = [r for r in R if r is not pick][0]
        res.update(order_other_chain=o.get('hor_order', ''), unit_bp_other_chain=o.get('unit_bp_genomic_median', ''),
                   chains_agree_bp=('yes' if near_multiple(o.get('unit_bp_genomic_median'), pick.get('unit_bp_genomic_median')) == 'equal' else 'no') if (o.get('hor_order') and pick.get('hor_order')) else '')
    if do_mine and res.get('tested') == 'yes' and (res['call'] == 'yes' or res.get('spectrum_signal') == 'yes'):
        lo, hi = pick.get('_lo', 0), pick.get('_hi', len(pick['_seqs']))
        res.update(mine65([s for s, u in zip(pick['_seqs'][lo:hi], pick['_usable'][lo:hi]) if u], seed_of(name, 65)))
    return res, lags, wins


def _analyse_view(name, starts, ends, usable, seqs, seq_of, chain):
    """the test on one chain (see analyse_chain)"""
    n = len(seqs); res = dict(tested='no', call='no'); lags, wins = [], []
    B = block_test(seqs, usable, 0, n, MAX_LAG, PAIRS, POOL, PERM, seed_of(name))
    if B is None:
        res['not_tested_reason'] = 'fewer than 4 lags with enough usable pairs'; return res, lags, wins
    res['tested'] = 'yes'; prof = B['prof']; ex = prof - prof[0]
    for i, v in enumerate(prof):
        lags.append(dict(run_id=name, chain=chain, lag=i + 1, pairs=B['npairs'][i], identity=round(float(v), 4), null_p50=round(float(B['p50'][i]), 4),
                         null_p99=round(float(B['p99'][i]), 4), excess=round(float(ex[i]), 4), passes='yes' if (i + 1) in B['passes'] else '',
                         candidate='yes' if (i + 1) in B['candidates'] else ''))
    # ---- domains
    doms = []; nposs = 0; W = []
    if n >= WINDOW_MIN_RUN:
        los = list(range(0, n - WINDOW + 1, WINDOW_STEP)); nposs = len(los)
        if len(los) > MAX_WINDOWS: los = [los[int(round(x))] for x in np.linspace(0, len(los) - 1, MAX_WINDOWS)]
        for lo in los:
            b = block_test(seqs, usable, lo, lo + WINDOW, WINDOW_MAX_LAG, WINDOW_PAIRS, WINDOW_POOL, PERM, seed_of(name, lo + 1))
            o = b['order'] if b else None; W.append((lo, lo + WINDOW, o, b))
            wins.append(dict(run_id=name, chain=chain, window_first_copy=lo, window_last_copy=lo + WINDOW - 1, start0=int(starts[lo]), end=int(ends[lo + WINDOW - 1]),
                             tested='yes' if b else 'no', order=o or '', id_lag1=round(float(b['prof'][0]), 4) if b else '',
                             id_at_order=round(float(b['prof'][o - 1]), 4) if o else '', p_order=b['p_order'] if b else ''))
        i = 0
        while i < len(W):
            j = i
            while j + 1 < len(W) and W[j + 1][2] == W[i][2] and W[j + 1][0] <= W[j][1]: j += 1
            if W[i][2] and j - i + 1 >= DOMAIN_MIN_WINDOWS: doms.append((W[i][0], W[j][1], W[i][2]))
            i = j + 1
    cov = sum(b - a for a, b, _ in doms)
    res.update(windows_possible=nposs, windows_tested=len(W), windows_called=sum(1 for w in W if w[2]),
               hor_domains=';'.join(f'order{o}:{int(starts[a])}-{int(ends[b - 1])}:{b - a}copies' for a, b, o in doms), hor_domain_fraction=round(cov / n, 3) if W else '')
    # ---- the call
    # run-level call when no domain contradicts it. A run that is part HOR, part plain array has lag MEDIANS that jump between the two
    # parts (Mac LG20, run E07115: run-level order 2, windows order 6), so a domain with another order replaces the run-level order
    order, scope, lo, hi = None, '', 0, n
    dom = max(doms, key=lambda d: (d[1] - d[0], -d[0])) if doms else None
    if B['call'] and (dom is None or any(d[2] == B['order'] for d in doms)): order, scope = B['order'], 'run'
    elif dom: order, scope, lo, hi = dom[2], 'domain', dom[0], dom[1]
    pitch_d = np.diff(np.asarray(starts[lo:hi])); med = float(np.median(pitch_d)) if len(pitch_d) else 0.0
    pitch = float(pitch_d[pitch_d <= 3 * med].mean()) if len(pitch_d) and med > 0 else float(np.mean([len(s) for s in seqs]))
    a0, b0 = int(starts[lo]), int(ends[hi - 1]); cutnote = ''
    if b0 - a0 > SPECTRUM_MAX_BP: b0 = a0 + SPECTRUM_MAX_BP; cutnote = f'first {SPECTRUM_MAX_BP} bp'
    sq = seq_of(a0, b0); sp = spectrum_summary(sq, pitch) if sq else dict(spectrum_signal='', unit_bp_spectrum='')
    res.update(sp); res['spectrum_bp_read'] = len(sq or ''); res['spectrum_note'] = cutnote
    res.update(copy_pitch_bp=round(pitch, 1), median_copy_bp=int(np.median([len(s) for s, u in zip(seqs, usable) if u])),
               id_lag1=round(float(prof[0]), 4), best_lag=int(prof.argmax()) + 1, id_best=round(float(prof.max()), 4), best_excess=round(B['best_excess'], 4),
               null_max_p99=round(B['null_max_p99'], 4), p_max=round(B['p_max'], 5), p_order_run=B['p_order'] if B['p_order'] == '' else round(B['p_order'], 5), max_lag_tested=B['max_lag'], max_order_testable=B['max_order_testable'],
               max_order_testable_spectrum=int(min(SPECTRUM_MAX_INT, len(sq or '') / SPECTRUM_MIN_REPEATS) / pitch) if pitch else '',
               passing_lags=';'.join(f'{k}:{prof[k - 1]:.3f}' for k in B['passes'][:40]), candidate_lags=';'.join(f'{k}:{prof[k - 1]:.3f}' for k in B['candidates'][:40]),
               comparable_lags=';'.join(map(str, B['comparable'][:40])), subperiod_lags=';'.join(f'{k}:{prof[k - 1]:.3f}' for k in B['subperiods']),
               order_lag_rule_run=B['order_lag_rule'] or '', order_first_pass_v62=B['first_v62'] or '', order_first_pass_v62_lag_rule=B['first_v62_lag_rule'] or '')
    res['spectrum_order_estimate'] = round(res['unit_bp_spectrum'] / pitch, 2) if res.get('unit_bp_spectrum') and pitch else ''
    if order:
        res.update(call='yes', hor_order=order, call_scope=scope, call_start0=int(starts[lo]), call_end=int(ends[hi - 1]), call_copies=hi - lo, _lo=lo, _hi=hi)
        if scope == 'run': res.update(id_at_order=round(float(prof[order - 1]), 4), excess_at_order=round(float(ex[order - 1]), 4), comb_contrast=round(B['contrast'], 4), lag_3n=B['lag3n'])
        else:
            wb = [w[3] for w in W if w[0] >= lo and w[1] <= hi and w[2] == order]
            res.update(id_at_order=round(float(np.median([b['prof'][order - 1] for b in wb])), 4), id_lag1_domain=round(float(np.median([b['prof'][0] for b in wb])), 4),
                       excess_at_order=round(float(np.median([b['prof'][order - 1] - b['prof'][0] for b in wb])), 4))
        g = genomic_unit(starts, order, lo, hi); res.update(g)
        us = res.get('unit_bp_spectrum'); gm = g['unit_bp_genomic_median']
        if res.get('spectrum_signal') != 'yes': res['unit_bp_agree'] = 'spectrum_no_long_peak'
        else:
            rel = near_multiple(us, gm); res['unit_bp_agree'] = {'equal': 'yes', 'multiple': 'harmonic'}.get(rel, 'no')
    return res, lags, wins


# ====================================================================================================== controls
def _mut(g, a, d):
    """substitutions at rate d x (1 - INDEL_SHARE) and 1-bp indels at rate d x INDEL_SHARE on a uint8 code array"""
    a = a.copy(); m = g.random(len(a)) < d * (1 - INDEL_SHARE); a[m] = (a[m] + g.integers(1, 4, int(m.sum()))) % 4
    k = g.binomial(len(a), d * INDEL_SHARE)
    for _ in range(k):
        p = int(g.integers(0, len(a)))
        a = np.delete(a, p) if g.random() < 0.5 and len(a) > 10 else np.insert(a, p, g.integers(0, 4))
    return a


def _sub(g, a, d):
    a = a.copy(); m = g.random(len(a)) < d; a[m] = (a[m] + g.integers(1, 4, int(m.sum()))) % 4; return a


def _slots(g, base, k, between, lenvar):
    out = []
    for _ in range(k):
        s = _sub(g, base, between / 2)
        if lenvar:
            w = max(1, int(len(s) * g.uniform(*LENVAR))); p = int(g.integers(0, max(1, len(s) - w)))
            s = np.delete(s, slice(p, p + w)) if g.random() < 0.5 else np.insert(s, p, g.integers(0, 4, w))
        out.append(s.astype(np.uint8))
    return out


_ACGT = np.frombuffer(b'ACGT', np.uint8)
def _str(a): return _ACGT[a].tobytes().decode()


def make_control(spec):
    """one synthetic array from its spec (dict); deterministic from spec['control_id']. Returns the list of copy sequences"""
    g = np.random.default_rng(seed_of(spec['control_id'])); t = spec['type']; n = spec['copies']; lo, hi = UNIT_TIERS[spec['unit_tier']]
    L = int(g.integers(lo, hi + 1)); w = float(g.uniform(*NOISE[spec['noise_tier']])); D = spec['between_div'] or float(g.choice(BETWEEN))
    lenvar = bool(spec.get('lenvar')); base = g.integers(0, 4, L).astype(np.uint8)
    spec.update(monomer_bp=L, within_div=round(w, 4), between_div=D)
    if t.startswith('POS-planted'):
        k = spec['order_planted']; S = _slots(g, base, k, D, lenvar); spec.update(slot_bp_min=min(map(len, S)), slot_bp_max=max(map(len, S)), unit_bp_planted=sum(map(len, S)))
        if t == 'POS-planted-domain':
            a = int(n * 0.3); b = a + int(n * 0.4); cp = [_mut(g, S[(i - a) % k] if a <= i < b else S[0], w) for i in range(n)]; spec['domain_copies'] = f'{a}-{b - 1}'
        else: cp = [_mut(g, S[i % k], w) for i in range(n)]
        if t == 'POS-planted-dropout': cp = [c for c in cp if g.random() > 0.05]
        if t == 'POS-planted-weak-tile':
            # the v4.9 tiling of Mac LG20: the unit holds k usable monomers and one short piece that the tiling writes as a weak tile
            # (not a usable copy); in ~25 % of the units the piece is merged with the monomer before it into ONE tile that is not
            # usable. Usable copies per unit: k or k - 1; tiles per unit: k + 1 or k; the unit length in bp is constant.
            piece = g.integers(0, 4, max(8, int(L * g.uniform(0.3, 0.6)))).astype(np.uint8); out, us = [], []
            for i, c in enumerate(cp):
                if i % k == k - 1:
                    pc = _mut(g, piece, w)
                    if g.random() < 0.25: out.append(np.concatenate([c, pc])); us.append(False)
                    else: out += [c, pc]; us += [True, False]
                else: out.append(c); us.append(True)
            cp = out; spec['_usable'] = us; spec['unit_bp_planted'] += len(piece)
    elif t == 'NEG-mono': cp = [_mut(g, base, w) for _ in range(n)]
    elif t == 'NEG-shuffled':
        k = int(g.choice([2, 3, 4, 6, 8, 12])); S = _slots(g, base, k, D, lenvar); cp = [_mut(g, S[int(g.integers(0, k))], w) for _ in range(n)]; spec['n_variants'] = k
    elif t == 'NEG-gradient':
        s = base; cp = []
        for _ in range(n): s = _sub(g, s, D / n); cp.append(_mut(g, s, w))
    elif t == 'NEG-two-domain':
        S = _slots(g, base, 2, D, lenvar); cut = int(n * g.uniform(0.3, 0.7)); cp = [_mut(g, S[0] if i < cut else S[1], w) for i in range(n)]; spec['n_variants'] = 2
    elif t == 'NEG-blocks':
        k = int(g.choice([2, 3, 4])); S = _slots(g, base, k, D, lenvar); cp = []; cur = 0; spec['n_variants'] = k
        while len(cp) < n:
            for _ in range(int(g.geometric(1 / 8.0))): cp.append(_mut(g, S[cur], w))
            cur = int((cur + g.integers(1, k)) % k)
        cp = cp[:n]
    else: raise ValueError(t)
    return [_str(c) for c in cp]


def control_specs(reps, quick=False):
    specs = []
    def add(**k): k['control_id'] = '|'.join(str(k.get(x, '')) for x in ('type', 'unit_tier', 'noise_tier', 'between_div', 'copies', 'order_planted', 'lenvar', 'rep')); specs.append(k)
    tiers = ('M',) if quick else tuple(UNIT_TIERS)
    for ut in tiers:
        reps_all = reps; reps = max(2, int(round(reps_all * REPS_SHARE[ut])))
        for nt in NOISE:
            for D in BETWEEN:
                for n in COPIES:
                    for o in ORDERS:
                        if 2 * o > n - MIN_PAIRS_PER_LAG: continue                       # the order cannot be tested at this copy number
                        for rep in range(reps): add(type='POS-planted', unit_tier=ut, noise_tier=nt, between_div=D, copies=n, order_planted=o, lenvar=rep % 2, rep=rep)
            for t in NEG_TYPES:
                for n in COPIES:
                    for rep in range(reps): add(type=t, unit_tier=ut, noise_tier=nt, between_div=0, copies=n, order_planted='', lenvar=rep % 2, rep=rep)
        reps = reps_all
    if not quick:
        for n in (300, 600):
            for o in (2, 3, 4, 6, 8, 12):
                for D in (0.15, 0.30):
                    for rep in range(max(2, reps // 2)): add(type='POS-planted-domain', unit_tier='M', noise_tier='A', between_div=D, copies=n, order_planted=o, lenvar=rep % 2, rep=rep)
        for n in (100, 300):
            for o in (3, 6):
                for rep in range(reps):
                    for t in ('POS-planted-dropout', 'POS-planted-weak-tile'): add(type=t, unit_tier='M', noise_tier='A', between_div=0.15, copies=n, order_planted=o, lenvar=rep % 2, rep=rep)
    return specs


def run_control(spec):
    spec = dict(spec); cp = make_control(spec); starts = np.concatenate(([0], np.cumsum([len(c) for c in cp])))[:-1]; ends = starts + np.array([len(c) for c in cp])
    whole = ''.join(cp); do_mine = spec['rep'] == 0 and spec['type'] in ('POS-planted',) + NEG_TYPES; usable = spec.pop('_usable', None) or [True] * len(cp)
    res, _, _ = analyse_chain(spec['control_id'], starts, ends, usable, cp, lambda a, b: whole[a:b], do_mine=False)
    if do_mine: res.update(mine65(cp, seed_of(spec['control_id'], 65)))          # controls: 65 on every mined array, call or not, so its behaviour without a call is measured
    o = spec.get('order_planted') or 0
    spec.update(testable='yes' if (not o or o <= res.get('max_order_testable', 0)) else 'no', called=res['call'], hor_order=res.get('hor_order', ''),
                recovered=('yes' if res.get('hor_order') == o else 'no') if o else '', spectrum_recovered=('yes' if res.get('spectrum_signal') == 'yes' and near_multiple(res.get('unit_bp_spectrum'), spec.get('unit_bp_planted')) == 'equal' else 'no') if o else '')
    for k in ('call_scope', 'order_first_pass_v62', 'max_order_testable', 'id_lag1', 'id_at_order', 'excess_at_order', 'best_lag', 'p_max', 'p_order_run', 'chain_used', 'order_other_chain', 'candidate_lags', 'subperiod_lags',
              'unit_bp_genomic_median', 'unit_bp_spectrum', 'unit_bp_agree', 'spectrum_signal', 'hor_domains', 'windows_called', 'mine65_run', 'mine65_top_length', 'mine65_coverage', 'mine65_null_p95'):
        spec[k] = res.get(k, '')
    return spec


CONTROL_COLS = ['control_id', 'type', 'unit_tier', 'noise_tier', 'between_div', 'within_div', 'copies', 'order_planted', 'lenvar', 'rep', 'monomer_bp', 'slot_bp_min', 'slot_bp_max',
                'unit_bp_planted', 'n_variants', 'domain_copies', 'testable', 'called', 'hor_order', 'recovered', 'call_scope', 'order_first_pass_v62', 'max_order_testable', 'id_lag1',
                'id_at_order', 'excess_at_order', 'best_lag', 'p_max', 'p_order_run', 'chain_used', 'order_other_chain', 'candidate_lags', 'subperiod_lags', 'unit_bp_genomic_median', 'unit_bp_spectrum', 'unit_bp_agree', 'spectrum_signal',
                'spectrum_recovered', 'hor_domains', 'windows_called', 'mine65_run', 'mine65_top_length', 'mine65_coverage', 'mine65_null_p95']


def write(p, rows, cols=None):
    cols = cols or list(rows[0])
    with open(p, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', lineterminator='\n', extrasaction='ignore', restval=''); w.writeheader(); w.writerows(rows)


def rd(p): return list(csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t'))


def power_tables(C):
    """power per cell, false-call rate per NEG- type and tier, method_validation per unit tier, the 65 cut. C: control rows (strings or values)"""
    S = lambda r, k: str(r.get(k, ''))
    cells = collections.defaultdict(list)
    for r in C:
        if S(r, 'type') == 'POS-planted': cells[(S(r, 'unit_tier'), S(r, 'noise_tier'), float(r['between_div']), int(r['copies']), int(r['order_planted']))].append(r)
    P = []
    for (ut, nt, D, n, o), rs in sorted(cells.items()):
        rec = sum(S(r, 'recovered') == 'yes' for r in rs); lv = [r for r in rs if S(r, 'lenvar') == '1']; nl = [r for r in rs if S(r, 'lenvar') == '0']
        P.append(dict(unit_tier=ut, noise_tier=nt, between_div=D, copies=n, order=o, n=len(rs), recovered=rec, power=round(rec / len(rs), 3),
                      called_any_order=sum(S(r, 'called') == 'yes' for r in rs), called_other_order=sum(S(r, 'called') == 'yes' and S(r, 'recovered') != 'yes' for r in rs),
                      power_length_variation=round(sum(S(r, 'recovered') == 'yes' for r in lv) / len(lv), 3) if lv else '',
                      power_equal_length=round(sum(S(r, 'recovered') == 'yes' for r in nl) / len(nl), 3) if nl else '',
                      spectrum_recovered=sum(S(r, 'spectrum_recovered') == 'yes' for r in rs), unit_bp_agree_yes=sum(S(r, 'unit_bp_agree') == 'yes' for r in rs),
                      first_pass_v62_equals_planted=sum(S(r, 'order_first_pass_v62') == str(o) for r in rs),
                      reference_cell='yes' if nt == REFERENCE['noise'] and D >= REFERENCE['between_min'] and n >= REFERENCE['copies_min'] else ''))
    SUM = []; val = {}
    for ut in sorted({S(r, 'unit_tier') for r in C}):
        ref = [p for p in P if p['unit_tier'] == ut and p['reference_cell']]; pn = sum(p['n'] for p in ref); pr = sum(p['recovered'] for p in ref)
        neg = [r for r in C if S(r, 'type').startswith('NEG-') and S(r, 'unit_tier') == ut]; nc = sum(S(r, 'called') == 'yes' for r in neg)
        v = ES.method_validation(pr, pn, nc, len(neg)); val[ut] = v
        SUM.append(dict(unit_tier=ut, set='POS-planted reference cells', n=pn, called_or_recovered=pr, rate=round(pr / pn, 4) if pn else '', limit=f'>= {ES.MIN_POWER}', method_validation=v))
        SUM.append(dict(unit_tier=ut, set='NEG- all types', n=len(neg), called_or_recovered=nc, rate=round(nc / len(neg), 4) if neg else '', limit=f'<= {ES.MAX_FALSE}', method_validation=v))
        for t in sorted({S(r, 'type') for r in C if S(r, 'unit_tier') == ut and S(r, 'type') != 'POS-planted'}):
            rs = [r for r in C if S(r, 'type') == t and S(r, 'unit_tier') == ut]; key = 'called' if t.startswith('NEG-') else 'recovered'
            k = sum(S(r, key) == 'yes' for r in rs)
            SUM.append(dict(unit_tier=ut, set=t, n=len(rs), called_or_recovered=k, rate=round(k / len(rs), 4), limit='', method_validation='',
                            spectrum_signal_yes=sum(S(r, 'spectrum_signal') == 'yes' for r in rs), called_by_scope=';'.join(f'{a}:{b}' for a, b in sorted(collections.Counter(S(r, 'call_scope') for r in rs if S(r, 'called') == 'yes').items()))))
    # 65: per pattern length, how often a pattern above the shuffled null appears on NEG- and POS- arrays
    mined = [r for r in C if S(r, 'mine65_run') == 'yes']; negm = [r for r in mined if S(r, 'type').startswith('NEG-')]; posm = [r for r in mined if S(r, 'type') == 'POS-planted']
    M = []; cut = None
    for Lm in range(2, 21):
        k = sum(1 for r in negm if S(r, 'mine65_top_length') and int(float(r['mine65_top_length'])) >= Lm)
        rate = k / len(negm) if negm else None
        if cut is None and rate is not None and rate <= ES.MAX_FALSE: cut = Lm
        pe = [r for r in posm if int(r['order_planted']) == Lm]
        M.append(dict(min_pattern_length=Lm, NEG_mined=len(negm), NEG_with_pattern_at_or_above=k, NEG_rate=round(rate, 4) if rate is not None else '',
                      POS_planted_order_equal_mined=len(pe), POS_pattern_length_equals_planted=sum(1 for r in pe if S(r, 'mine65_top_length') and int(float(r['mine65_top_length'])) == Lm)))
    meth = dict(method=METHOD, method_validation=val, mine65_min_informative_length=cut if cut is not None else MINE65_DEFAULT_MIN_LENGTH,
                mine65_cut_source='NEG- controls of this run' if cut is not None else 'default (no NEG- control mined, or no length reaches the limit)',
                min_power=ES.MIN_POWER, max_false=ES.MAX_FALSE, reference_cells=REFERENCE, n_controls=len(C),
                constants={k: v for k, v in globals().items() if k.isupper() and isinstance(v, (int, float, tuple, dict, str)) and not k.startswith('_') and k != 'HERE'})
    return P, SUM, M, meth


def write_controls(dest, out):
    """the four control tables and hor_method.json from analysed control rows"""
    write(os.path.join(dest, 'hor_controls.tsv'), out, CONTROL_COLS)
    P, SUM, M, meth = power_tables(out)
    write(os.path.join(dest, 'hor_power.tsv'), P)
    write(os.path.join(dest, 'hor_controls_summary.tsv'), SUM, ['unit_tier', 'set', 'n', 'called_or_recovered', 'rate', 'limit', 'method_validation', 'spectrum_signal_yes', 'called_by_scope'])
    write(os.path.join(dest, 'hor_mine65_controls.tsv'), M)
    json.dump(meth, open(os.path.join(dest, 'hor_method.json'), 'w'), indent=1, sort_keys=True)
    return SUM, meth


def native(x):
    """numpy scalars / arrays -> Python values, so a unit saved to the checkpoint (JSON) comes back with the same types and the same text"""
    if isinstance(x, dict): return {k: native(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)): return [native(v) for v in x]
    if isinstance(x, np.ndarray): return native(x.tolist())
    if isinstance(x, np.generic): return x.item()
    return x


_CODE_FILES = ('hor_detect_v50.py', '62_hor_detect.py', '65_hor_mining.py', 'evidence_status.py')   # leading _: kept out of the constants of hor_method.json


def code_fingerprint(files=_CODE_FILES): return {f: CK.md5_of(os.path.join(HERE, f)) for f in files}


def cmd_controls(a):
    import multiprocessing as mp
    os.makedirs(a.dest, exist_ok=True); specs = control_specs(a.reps, a.quick); t0 = time.time()
    ids = [s['control_id'] for s in specs]; assert len(set(ids)) == len(ids), 'control ids must be unique (they are the checkpoint keys)'
    cp = CK.Checkpoint(a.dest, 'hor_controls', dict(reps=a.reps, quick=a.quick, seed=SEED, edlib=edlib is not None, code=code_fingerprint()), fresh=a.fresh)
    order = [i for i in sorted(range(len(specs)), key=lambda i: -specs[i]['copies']) if not cp.done(ids[i])]   # large arrays first; output keeps the spec order
    print(f'controls: {len(specs)} arrays ({len(specs) - len(order)} already saved), {a.workers} workers', flush=True)
    work = [specs[i] for i in order]; pool = mp.Pool(a.workers) if (a.workers > 1 and len(work) > 4) else None
    try:
        for k, r in enumerate(pool.imap_unordered(run_control, work, chunksize=4) if pool else map(run_control, work)):   # only this (parent) process writes
            cp.save(r['control_id'], native(r))
            if k % 500 == 0: print(f'  {k} / {len(work)}  {time.time() - t0:.0f} s', flush=True)
    finally:
        if pool: pool.close(); pool.join()
    out = [cp.get(i) for i in ids]                                                       # the tables are always built from the saved units
    SUM, meth = write_controls(a.dest, out); cp.finish()
    for s in SUM: print(' ', s['unit_tier'], s['set'], s['n'], s['called_or_recovered'], s['rate'], s['method_validation'])
    print(f'controls done in {time.time() - t0:.0f} s; 65 informative from pattern length {meth["mine65_min_informative_length"]} ({meth["mine65_cut_source"]})')


# ====================================================================================================== real runs
def unit_tier(bp):
    for t, (lo, hi) in UNIT_TIERS.items():
        if lo <= bp <= (UNIT_TIER_MAX_BP if t == 'L' else hi): return t
    return ''


def copies_bin(n):
    b = [c for c in COPIES if c <= n]; return max(b) if b else None


def absence_cell(power, ut, pair_div, copies, cap):
    """the power cell of a run WITHOUT a call. Returns (cell text, cell power or None, absence scope text). Absence is stated only for
    the control orders <= cap whose own cell reaches MIN_POWER, at the smallest between-slot divergence at which every control order
    <= min(cap, PLAUSIBLE_ORDER) reaches it"""
    nt = next((t for t in ('A', 'B') if pair_div <= NOISE_PAIR_LIMIT[t]), None); cb = copies_bin(copies)
    if not ut or nt is None or cb is None:
        return f'unit_tier={ut or "outside"};noise_tier={nt or "outside"};copies_bin={cb}', None, ''
    cell = f'unit_tier={ut};noise_tier={nt};copies_bin={cb}'; need = [o for o in ORDERS if o <= min(cap, PLAUSIBLE_ORDER)]; best = None
    for D in BETWEEN:
        pw = {o: power.get((ut, nt, D, cb, o)) for o in ORDERS if o <= cap}
        if not need or any(pw.get(o) is None for o in need): continue
        mn = min(pw[o] for o in need)
        if mn >= ES.MIN_POWER:
            cov = [o for o in ORDERS if o <= cap and pw.get(o) is not None and pw[o] >= ES.MIN_POWER]; unc = [o for o in ORDERS if o not in cov]
            return (cell + f';between_div={D}', min(pw[o] for o in cov),
                    f'orders {",".join(map(str, cov))} at between-slot divergence >= {int(D * 100)} %; not covered: orders {",".join(map(str, unc)) or "-"}, other orders above {cap}, smaller divergence')
        if best is None or mn > best: best = mn
    return cell, best, ''


def _real_worker(t):
    name, starts, ends, usable, seqs, fasta, chrom = t
    fa = M62.Fasta(fasta) if fasta else None
    return name, analyse_chain(name, starts, ends, usable, seqs, (lambda a, b: fa.get(chrom, a, b)) if fa else (lambda a, b: ''), do_mine=True)


CALL_COLS = ['run_id', 'genome', 'chrom', 'start0', 'end', 'family', 'catalogue_class', 'is_gene_array', 'unit_bp_catalogue', 'n_conf', 'copies_in_chain', 'copies_usable', 'median_copy_bp',
             'copy_pitch_bp', 'observed', 'evidence_status', 'status_reason', 'method', 'method_validation', 'hor_order', 'call_scope', 'call_start0', 'call_end', 'call_copies',
             'order_first_pass_v62', 'hor_bp_estimate_v62', 'order_vs_v62', 'id_lag1', 'id_lag1_domain', 'id_at_order', 'excess_at_order', 'comb_contrast', 'lag_3n', 'best_lag', 'id_best', 'best_excess',
             'null_max_p99', 'p_max', 'q_bh', 'p_order_run', 'chain_used', 'order_other_chain', 'unit_bp_other_chain', 'chains_agree_bp', 'passing_lags', 'candidate_lags', 'comparable_lags', 'subperiod_lags', 'order_lag_rule_run', 'max_lag_tested', 'max_order_testable',
             'max_order_testable_spectrum', 'scope_tested', 'unit_bp_genomic_median', 'unit_bp_genomic_iqr', 'unit_bp_genomic_n', 'unit_bp_genomic_share_within_tol', 'unit_bp_spectrum',
             'unit_bp_agree', 'spectrum_signal', 'spectrum_order_estimate', 'spectrum_long_peak', 'spectrum_long_share', 'spectrum_short_share', 'k15_top_interval', 'k21_top_interval',
             'k31_top_interval', 'spectrum_bp_read', 'spectrum_note', 'windows_possible', 'windows_tested', 'windows_called', 'hor_domains', 'hor_domain_fraction', 'power_cell', 'cell_power',
             'absence_scope', 'mine65_run', 'mine65_top_length', 'mine65_coverage', 'mine65_null_p95', 'mine65_informative', 'mine65_agrees', 'step03_hor_label', 'step03_hor_n',
             'step03_parent_unit_bp', 'step03_reduction_label', 'step03_reduction_decision', 'o2_tested', 'o2_hit', 'o2_q', 'o2_excess_bits', 'arch_level1_call', 'multi_family_unit',
             'seen_by', 'reverse_fraction', 'strand_flag']


def load_chains(runs, copy_files):
    """tiles of each eligible run, by containment; a tile inside several runs goes to the run of its own array (else to the first)"""
    by = collections.defaultdict(list)
    for r in runs: by[r['chrom']].append((int(r['start0']), int(r['end']), r['run_id'], r.get('array_id_v46') or r['array_id'].split('~g')[0]))
    for v in by.values(): v.sort()
    st = {c: [x[0] for x in v] for c, v in by.items()}; mxlen = {c: max(x[1] - x[0] for x in v) for c, v in by.items()}
    ch = collections.defaultdict(dict)
    for p in copy_files:
        with open(p, newline='', encoding='utf-8') as fh:
            h = fh.readline().rstrip('\r\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
            iC, iS, iE, iA, iI, iQ = (ix[k] for k in ('chrom', 'genomic_start_0based', 'genomic_end', 'array_id', 'best_alignment_identity', 'sequence')); iT = ix.get('complete_or_truncated')
            for line in fh:
                f = line.rstrip('\r\n').split('\t'); c = f[iC]
                if c not in by: continue
                s, e = int(f[iS]), int(f[iE]); j = bisect.bisect_right(st[c], s) - 1; hit = None
                while j >= 0 and st[c][j] >= s - mxlen[c]:
                    rs, re_, rid, aid = by[c][j]
                    if rs <= s and e <= re_:
                        if aid == f[iA]: hit = rid; break
                        if hit is None: hit = rid
                    j -= 1
                if hit is None: continue
                try: idt = float(f[iI] or 0)
                except ValueError: idt = 0.0
                ch[hit][(s, e)] = (idt >= CONF_MIN_IDENTITY and (iT is None or f[iT] == 'complete'), f[iQ].upper())      # exact duplicate tiles: one
    return ch


def overlap_index(rows, kc, ks, ke):
    d = collections.defaultdict(list)
    for r in rows: d[r[kc]].append((int(float(r[ks])), int(float(r[ke])), r))
    return d


def cmd_run(a):
    import multiprocessing as mp
    G = a.genome; os.makedirs(a.dest, exist_ok=True); t0 = time.time()
    mp_ = os.path.join(a.controls or a.dest, 'hor_method.json'); pw_ = os.path.join(a.controls or a.dest, 'hor_power.tsv')
    if os.path.exists(mp_) and os.path.exists(pw_):
        meth = json.load(open(mp_)); power = {(r['unit_tier'], r['noise_tier'], float(r['between_div']), int(r['copies']), int(r['order'])): float(r['power']) for r in rd(pw_)}
    else:
        meth = dict(method_validation={}, mine65_min_informative_length=MINE65_DEFAULT_MIN_LENGTH); power = {}
        print('WARNING: no controls next to this run (hor_method.json / hor_power.tsv): method_validation = PROVISIONAL, no SUPPORTED row possible', flush=True)
    VAL = meth['method_validation']; cut65 = meth['mine65_min_informative_length']
    cat = rd(a.catalogue); want = set(a.runs.split(',')) if a.runs else None
    elig = [r for r in cat if int(r['n_conf']) >= MIN_COPIES and int(r['unit_bp']) >= MIN_UNIT_BP and (want is None or r['run_id'] in want)]
    print(f'{G}: catalogue runs {len(cat)}, eligible (n_conf >= {MIN_COPIES}, unit >= {MIN_UNIT_BP} bp) {len(elig)}; reading copies', flush=True)
    ch = load_chains(elig, a.copies); tasks = []
    for r in elig:
        t = sorted(ch.get(r['run_id'], {}).items())
        if not t: continue
        tasks.append((r['run_id'], [k[0] for k, _ in t], [k[1] for k, _ in t], [v[0] for _, v in t], [v[1] for _, v in t], a.fasta, r['chrom']))
    del ch
    # checkpoint: unit = one catalogue run. The chain of a run depends on the set of eligible runs (a tile inside two runs goes to one
    # of them), so the run selection is part of the fingerprint; the controls are not (they enter only the statuses, made after loading)
    fp = dict(genome=G, runs=a.runs, fasta=a.fasta, seed=SEED, edlib=edlib is not None, code=code_fingerprint(), catalogue=CK.md5_of(a.catalogue),
              copies={p: CK.stat_of(p) for p in a.copies}, fasta_stat=CK.stat_of(a.fasta) if a.fasta else '')
    ckp = CK.Checkpoint(a.dest, f'hor_run_{G}', fp, fresh=a.fresh)
    names = [t[0] for t in tasks]; tasks = sorted((t for t in tasks if not ckp.done(t[0])), key=lambda t: -len(t[1]))
    print(f'{G}: chains {len(names)} ({len(names) - len(tasks)} already saved; {time.time() - t0:.0f} s); testing', flush=True)
    pool = mp.Pool(a.workers) if (a.workers > 1 and len(tasks) > 4) else None
    try:
        for k, (name, (res, lags, wins)) in enumerate(pool.imap_unordered(_real_worker, tasks, chunksize=2) if pool else map(_real_worker, tasks)):
            ckp.save(name, native([res, lags, wins]))                                     # only this (parent) process writes
            if k % 250 == 0: print(f'  {k} / {len(tasks)}  {time.time() - t0:.0f} s', flush=True)
    finally:
        if pool: pool.close(); pool.join()
    del tasks
    RES = {}; LAG, WIN = [], []
    for name in names:                                                                   # the tables are always built from the saved units
        res, lags, wins = ckp.get(name); RES[name] = res; LAG += lags; WIN += wins
    # joins
    o2 = {r['run_id']: r for r in rd(a.o2) if r.get('unit', 'array') == 'array'} if a.o2 and os.path.exists(a.o2) else None
    red = {}
    for p in a.reduction or []:
        if os.path.exists(p):
            for r in rd(p): red[(r['array_id'], r['parent_class'])] = r
    lv1 = overlap_index([r for r in rd(a.level1) if r.get('genome') == G and r.get('kind') == 'RUN'], 'chrom', 'start0', 'end') if a.level1 and os.path.exists(a.level1) else None
    mfu = overlap_index([r for r in rd(a.multi_family) if r.get('genome') == G], 'chrom', 'run_start0', 'run_end') if a.multi_family and os.path.exists(a.multi_family) else None

    def ov(index, c, s, e):
        best = None
        for s2, e2, r in (index or {}).get(c, []):
            o = min(e, e2) - max(s, s2)
            if o > 0 and (best is None or o > best[0]): best = (o, r)
        return best[1] if best else None
    tested = [x for x in RES if RES[x]['tested'] == 'yes']; q = M62.bh([RES[x]['p_max'] for x in tested]); Q = dict(zip(tested, q))
    OUT = []
    for r in sorted(cat, key=lambda r: r['run_id']):
        if want is not None and r['run_id'] not in want: continue
        i = r['run_id']; x = dict(RES.get(i, {})); n = int(r['n_conf']); u = int(r['unit_bp']); s, e = int(r['start0']), int(r['end']); rf = float(r.get('reverse_fraction') or 0)
        row = dict(run_id=i, genome=G, chrom=r['chrom'], start0=s, end=e, family=r.get('name_v46') or r.get('family', ''), catalogue_class=r.get('element_class', ''),
                   is_gene_array='yes' if r.get('element_class', '').startswith('gene_array') else 'no', unit_bp_catalogue=u, n_conf=n, method=METHOD,
                   reverse_fraction=r.get('reverse_fraction', ''), strand_flag='mixed_strand' if 0.2 < rf < 0.8 else '')
        row.update(x); row['q_bh'] = round(float(Q[i]), 4) if i in Q else ''
        # ---- joins: what the other steps see on this run
        row.update(step03_hor_label=r.get('hor_label', ''), step03_hor_n=r.get('hor_n', ''), step03_parent_unit_bp=r.get('parent_unit_bp', ''))
        rr = red.get((r.get('array_id_v46') or r['array_id'].split('~g')[0], r.get('parent_class') or r.get('dominant_class', ''))) or red.get((r.get('array_id_v46') or r['array_id'].split('~g')[0], r.get('dominant_class', '')))
        if rr: row.update(step03_reduction_label=rr['unit_label'], step03_reduction_decision=rr['decision'])
        if o2 is not None:
            t = o2.get(i); qv, exb = (t or {}).get('q_bh_min50', ''), (t or {}).get('order2_excess_bits', '')
            row.update(o2_tested='yes' if t else 'no', o2_q=qv, o2_excess_bits=exb, o2_hit='yes' if (qv and exb and float(qv) <= 0.05 and float(exb) >= 0.05) else 'no' if t else '')
        else: row['o2_tested'] = 'table_not_given'
        l1 = ov(lv1, r['chrom'], s, e); row['arch_level1_call'] = l1['level1_call'] if l1 else ('' if lv1 is not None else 'table_not_given')
        mf = ov(mfu, r['chrom'], s, e); row['multi_family_unit'] = (f"period {mf.get('motif_period_copies') or '-'} copies; {mf.get('n_families')} families" if mf else 'no') if mfu is not None else 'table_not_given'
        # ---- status
        if not x or x.get('tested') != 'yes':
            why = (f'unit {u} bp < {MIN_UNIT_BP} bp' if u < MIN_UNIT_BP else f'confident copies {n} < {MIN_COPIES}' if n < MIN_COPIES else x.get('not_tested_reason') or 'no copy of this run in the step-03 copy tables')
            row.update(observed='no', evidence_status=ES.status(False, False, ''), status_reason='not tested: ' + why, method_validation='', scope_tested='none')
            OUT.append(row); continue
        ut = unit_tier(x['median_copy_bp']); val = VAL.get(ut, 'PROVISIONAL') if ut else 'PROVISIONAL'; cap = x['max_order_testable']
        row['method_validation'] = val
        row['scope_tested'] = (f"lag test: orders 2-{cap}; k-mer spectrum: units to {min(SPECTRUM_MAX_INT, x['spectrum_bp_read'] // SPECTRUM_MIN_REPEATS)} bp "
                               f"(about order {x['max_order_testable_spectrum']}); longer units NOT_TESTED")
        fp = x.get('order_first_pass_v62'); row['hor_bp_estimate_v62'] = fp * u if fp else ''
        called = x['call'] == 'yes'; o = x.get('hor_order')
        row['order_vs_v62'] = ('same' if fp == o else 'changed' if fp and o else 'v62_only' if fp else 'v50_only' if o else '')
        row['observed'] = 'yes' if (x['best_excess'] >= MIN_EXCESS or x.get('spectrum_signal') == 'yes') else 'no'
        if x.get('mine65_run') == 'yes':
            ml = x.get('mine65_top_length'); row['mine65_informative'] = 'yes' if ml and ml >= cut65 else 'no'
            row['mine65_agrees'] = ('yes' if o and ml and (ml % o == 0 or o % ml == 0) and ml > 1 else 'no') if ml else 'no_pattern'
        else: row['mine65_run'] = 'no'
        vnote = '' if val == 'VALIDATED' else f' Method {val} for unit tier {ut or "outside 20-2000 bp"}.'
        if called and x.get('unit_bp_agree') == 'no':
            st = 'UNRESOLVED'; why = (f"tests disagree: lag order {o} gives {x['unit_bp_genomic_median']} bp by genomic distance, the k-mer spectrum peaks at {x['unit_bp_spectrum']} bp")
        elif called:
            st = ES.status(True, True, val)
            why = (f"order {o} ({x['call_scope']}): identity {x['id_at_order']} at lag {o} vs {x.get('id_lag1_domain') or x['id_lag1']} at lag 1; unit {x['unit_bp_genomic_median']} bp "
                   f"(spectrum: {x.get('unit_bp_spectrum') or 'no long peak'}; {x['unit_bp_agree']})" + (f"; lower-identity sub-period lags {x['subperiod_lags']}" if x.get('subperiod_lags') else '') + '.' + vnote)
            row['power_cell'] = f'unit_tier={ut or "outside"};copies_bin={copies_bin(x["copies_usable"])};order={o}'
        elif x.get('spectrum_signal') == 'yes':
            st = 'UNRESOLVED'; why = (f"tests disagree: no lag call, but the k-mer spectrum has a long peak at {x['unit_bp_spectrum']} bp (about {x['spectrum_order_estimate']} copies; "
                                      f"lag cap: order {cap})")
        else:
            cell, cp, scope = absence_cell(power, ut, 1 - x['id_lag1'], x['copies_usable'], cap)
            st = ES.status(True, False, val, cp); row.update(power_cell=cell, cell_power='' if cp is None else round(cp, 3), absence_scope=scope if st == 'NOT_DETECTED_WITH_VALIDATED_POWER' else '')
            why = (f'no HOR detected for {scope}' if st == 'NOT_DETECTED_WITH_VALIDATED_POWER' else
                   f"no lag call; power of the cell ({cell}) {'unknown' if cp is None else 'below %.2f (best %.2f)' % (ES.MIN_POWER, cp)}: no statement about absence." + vnote)
        row.update(evidence_status=st, status_reason=why)
        row['seen_by'] = ';'.join(k for k, v in (('hor_v50', called), ('step03_reduction', row.get('step03_hor_label') in ('higher-order unit', 'nested higher-order unit')),
                                                 ('53b_o2', row.get('o2_hit') == 'yes'), ('multi_family_unit', 'higher-order' in row.get('arch_level1_call', '') or row.get('multi_family_unit', '').startswith('period'))) if v)
        OUT.append(row)
    write(os.path.join(a.dest, f'hor_calls_{G}.tsv'), OUT, CALL_COLS)
    if LAG: write(os.path.join(a.dest, f'hor_lags_{G}.tsv'), sorted(LAG, key=lambda r: (r['run_id'], r['chain'], r['lag'])))
    write(os.path.join(a.dest, f'hor_windows_{G}.tsv'), sorted(WIN, key=lambda r: (r['run_id'], r['chain'], r['window_first_copy'])),
          ['run_id', 'chain', 'window_first_copy', 'window_last_copy', 'start0', 'end', 'tested', 'order', 'id_lag1', 'id_at_order', 'p_order'])
    write(os.path.join(a.dest, f'hor_promoted_{G}.tsv'), [r for r in OUT if ES.promotable(r)], CALL_COLS)
    S = collections.Counter((r['evidence_status'], str(r.get('hor_order') or ''), r['is_gene_array']) for r in OUT)
    write(os.path.join(a.dest, f'hor_summary_{G}.tsv'), [dict(genome=G, evidence_status=k[0], hor_order=k[1], is_gene_array=k[2], runs=v) for k, v in sorted(S.items())])
    ckp.finish(); C = collections.Counter(r['evidence_status'] for r in OUT)
    print(f'{G}: rows {len(OUT)} | {dict(C)} | promoted {sum(ES.promotable(r) for r in OUT)} | {time.time() - t0:.0f} s', flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('controls'); c.add_argument('--dest', required=True); c.add_argument('--reps', type=int, default=10); c.add_argument('--workers', type=int, default=2)
    c.add_argument('--quick', action='store_true', help='unit tier M only, no domain / dropout sets (tests)')
    r = sub.add_parser('run'); r.add_argument('--genome', required=True); r.add_argument('--catalogue', required=True); r.add_argument('--copies', nargs='+', required=True)
    r.add_argument('--fasta', default=''); r.add_argument('--dest', required=True); r.add_argument('--controls', default='', help='folder with hor_method.json + hor_power.tsv (default: --dest)')
    r.add_argument('--o2', default=''); r.add_argument('--reduction', nargs='*'); r.add_argument('--level1', default=''); r.add_argument('--multi-family', default='')
    r.add_argument('--workers', type=int, default=2); r.add_argument('--runs', default='')
    CK.add_args(c); CK.add_args(r)
    a = ap.parse_args(); (cmd_controls if a.cmd == 'controls' else cmd_run)(a)


if __name__ == '__main__':
    main()
