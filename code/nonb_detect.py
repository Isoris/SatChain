"""nonb_detect.py (SatChain v5.0, lane F6, NEW 2026-11-30): the FAST-tier detectors of the non-B lane. numpy only, no external tool.
One documented function per track; scan() runs them all on one sequence and returns the tracks SIDE BY SIDE (never merged).

Every rule is a PROPOSAL taken from the methods survey (REPORT_nonB_methods_survey_2026-11-30.md); the values and their sources are in
nonb_common.DEFAULTS / SOURCES / tracks(). Each track is implemented from the published rule as the survey states it and is NOT yet
checked against its reference implementation (tests/compare_nonb_reference.py is ready for that).

Coordinates: 0-based, half-open, on the sequence as given (its + strand). Strand column: see tracks()[..]['strand_meaning'].
Reverse-complement property (tests/test_nonb_detect.py): a candidate [s, e) of strand d on a sequence of n nt is found at
[n - e, n - s) with the opposite strand ('.' stays '.') on the reverse complement, with the same score.

A result says "sequence motif compatible with <class> (predicted)". Nothing here predicts that a structure forms."""
import numpy as np
import nonb_common as NB

A, C, G, T, N = 0, 1, 2, 3, 4


def _runs(mask):
    """half-open [start, end) of every maximal run of True"""
    if mask.size == 0: return np.zeros(0, np.int64), np.zeros(0, np.int64)
    d = np.diff(np.concatenate(([0], mask.astype(np.int8), [0])))
    return np.flatnonzero(d == 1), np.flatnonzero(d == -1)


# ------------------------------------------------------------------ G-quadruplex: G4Hunter
def g4hunter_base_scores(x, cap=4):
    """per-base G4Hunter score (Bedrat et al. 2016): a G in a run of L G scores min(L, cap), a C in a run of L C scores -min(L, cap), A / T / N 0"""
    s = np.zeros(x.size, np.int64)
    for base, sign in ((G, 1), (C, -1)):
        st, en = _runs(x == base)
        if st.size: L = en - st; s[np.flatnonzero(x == base)] = sign * np.repeat(np.minimum(L, cap), L)
    return s


def g4hunter_windows(x, window=25, cap=4):
    """the continuous score: mean per-base score of every window of `window` nt (index = window start); empty when the sequence is shorter"""
    if x.size < window: return np.zeros(0)
    c = np.concatenate(([0], np.cumsum(g4hunter_base_scores(x, cap)))); return (c[window:] - c[:-window]) / window


def g4hunter_regions(wm, window, thr, x=None, base_scores=None):
    """regions called at |window mean| >= thr: consecutive passing windows of one sign merged (first window start to last window end),
    then TRIMMED as the published G4Hunter procedure does (round F6b; default): leading and trailing bases are removed until the region
    starts and ends with a G (G-rich region) or a C (C-rich region); score = mean per-base score of the trimmed region.
    -> [(start0, end0, strand, trimmed-region score, largest |window mean|, untrimmed start0, untrimmed end0)]; '+' = G-rich on the given
    strand. Without x (the encoded sequence) the untrimmed region is returned with the window maximum as its score (the F6 reading)."""
    out = []
    for sign, d in ((1, '+'), (-1, '-')):
        st, en = _runs(sign * wm >= thr - 1e-12)
        for a, b in zip(st.tolist(), en.tolist()):
            e = b - 1 + window; mx = float(np.max(sign * wm[a:b]))
            if x is None: out.append((a, e, d, mx, mx, a, e)); continue
            pos = np.flatnonzero(x[a:e] == (G if sign > 0 else C)); ta, te = a + int(pos[0]), a + int(pos[-1]) + 1
            out.append((ta, te, d, float(sign * base_scores[ta:te].mean()), mx, a, e))
    return sorted(out)


# ------------------------------------------------------------------ run-chain rules: non-B DB G runs, iM-Seeker C tracts
def run_chains(x, base, min_run, min_runs, smin, smax, split=False):
    """maximal chains of >= min_runs maximal runs of `base` (each >= min_run nt) whose consecutive runs are smin..smax nt apart.
    -> [(start0, end0, number of runs)].
    split = False (the F6 reading, kept as a named variant): a run longer than min_run is ONE run.
    split = True (Quadparser-style reading, round F6b default of the G-run rule): a long run can be read as several runs of min_run with
    spacers taken from the run itself, as the pattern G3+ N1-7 G3+ N1-7 G3+ N1-7 G3+ allows: a run of L nt holds up to
    (L + smin) // (min_run + smin) runs, so G15 alone and G7-A-G3-A-G3 are called. The count of runs is the largest such reading."""
    st, en = _runs(x == base); k = (en - st) >= min_run; st, en = st[k], en[k]
    if st.size == 0: return []
    units = (en - st + smin) // (min_run + smin) if split and smin >= 1 else np.ones(st.size, np.int64)
    gap = st[1:] - en[:-1]; link = (gap >= smin) & (gap <= smax); out = []; i = 0; n = st.size
    while i < n:
        j = i
        while j < n - 1 and link[j]: j += 1
        if int(units[i:j + 1].sum()) >= min_runs: out.append((int(st[i]), int(en[j]), int(units[i:j + 1].sum())))
        i = j + 1
    return out


# ------------------------------------------------------------------ Z-DNA
def zseeker_step_scores(x, p):
    """score of every step i -> i + 1 (n - 1 values) with the ZSeeker weights: GC / CG, GT / TG / AC / CA, the k-th consecutive AT / TA
    step from the array, the m-th consecutive non-alternating step -(start + delta (m - 1)). Counters run over the whole sequence."""
    a, b = x[:-1], x[1:]; pair = a * 5 + b; w = np.zeros(a.size)
    gc = (pair == G * 5 + C) | (pair == C * 5 + G); gtac = np.isin(pair, (G * 5 + T, T * 5 + G, A * 5 + C, C * 5 + A)); at = (pair == A * 5 + T) | (pair == T * 5 + A)
    w[gc] = p['z_w_gc']; w[gtac] = p['z_w_gt_ac']
    arr = np.asarray(p['z_consecutive_at'], float); st, en = _runs(at)
    if st.size: L = en - st; k = np.arange(int(L.sum())) - np.repeat(np.cumsum(L) - L, L); w[np.flatnonzero(at)] = arr[np.minimum(k, arr.size - 1)]
    mm = ~(gc | gtac | at); st, en = _runs(mm)
    if st.size: L = en - st; k = np.arange(int(L.sum())) - np.repeat(np.cumsum(L) - L, L); w[np.flatnonzero(mm)] = -(p['z_mismatch_start'] + p['z_mismatch_delta'] * k)
    return w


def zseeker_segments(x, p):
    """ZSeeker-style Z-DNA segments of ONE reading direction. A segment starts at a positive step and grows to the right; it stops when
    the running score is <= 0 or has dropped by >= z_drop below its best; it is reported from its start to its best score when that is
    >= z_threshold; the scan resumes after it. -> [(start0, end0, score)] in bases. (This lane's reading of the published parameters.)"""
    if x.size < 2: return []
    w = zseeker_step_scores(x, p); thr = p['z_threshold']; drop = p['z_drop']; out = []; m = w.size
    # a run of non-alternating steps whose summed penalty reaches the drop always ends a segment: islands between such runs are independent
    neg = w < 0; st, en = _runs(neg); cuts = [0]
    if st.size:
        c = np.concatenate(([0.0], np.cumsum(w)))
        for a, b in zip(st.tolist(), en.tolist()):
            if c[a] - c[b] >= drop: cuts += [a, b]
    cuts.append(m)
    for ia in range(0, len(cuts) - 1, 2):
        lo, hi = cuts[ia], cuts[ia + 1]
        if hi <= lo or float(np.sum(w[lo:hi][w[lo:hi] > 0])) < thr: continue
        wl = w[lo:hi].tolist(); i = 0; L = len(wl)
        while i < L:
            if wl[i] <= 0: i += 1; continue
            cur = best = 0.0; bj = i - 1; j = i
            while j < L:
                cur += wl[j]
                if cur > best: best = cur; bj = j
                if cur <= 0 or best - cur >= drop: break
                j += 1
            if best >= thr: out.append((lo + i, lo + bj + 2, round(best, 4)))
            i = bj + 1
    return out


def z_apr_tracts(x, min_len=10):
    """non-B DB Z rule: maximal tracts of alternating purine-pyrimidine with no AT / TA step, >= min_len nt. -> [(start0, end0)]"""
    if x.size < 2: return []
    a, b = x[:-1], x[1:]; pair = a * 5 + b
    ok = np.isin(pair, (G * 5 + C, C * 5 + G, G * 5 + T, T * 5 + G, A * 5 + C, C * 5 + A)); st, en = _runs(ok)
    return [(int(s), int(e) + 1) for s, e in zip(st, en) if e - s + 1 >= min_len]


# ------------------------------------------------------------------ inverted and mirror repeats: perfect arms, by exact arm seeds
def _kmers(c, k, bad_code):
    n = c.size
    if n < k: return np.zeros(0, np.int64)
    v = np.zeros(n - k + 1, np.int64); bad = np.zeros(n - k + 1, bool)
    for t in range(k): seg = c[t:n - k + 1 + t]; v = v * 4 + (seg & 3); bad |= seg > 3
    v[bad] = bad_code; return v


def symmetric_arm_runs(x, kind, min_arm, max_pairs=30_000_000):
    """every maximal perfect arm pair of an inverted repeat (kind 'IR': x[p] pairs with the complement of x[q]) or a mirror repeat
    (kind 'MR': x[p] == x[q]) with arms >= min_arm. Pairs (p, q), p < q, with p + q = S lie on one symmetry axis; a candidate is a
    maximal run of matching pairs on its axis, so it has the largest arms and the smallest spacer of that axis.
    -> arrays (a, b, S): left arm = [a, b], right arm = [S - b, S - a], arm = b - a + 1, spacer = S - 2 b - 1; None when the seeds
    exceed max_pairs (low-complexity saturation: the caller writes NOT_TESTED, never a zero)."""
    n = x.size; k = int(min_arm); E = (np.zeros(0, np.int64),) * 3
    if n < 2 * k: return E
    partner = x[::-1].copy()
    if kind == 'IR': v = partner < 4; partner[v] = 3 - partner[v]
    kx = _kmers(x, k, -1); kp = _kmers(partner, k, -2)
    order = np.argsort(kp, kind='stable'); sk = kp[order]; lo = np.searchsorted(sk, kx, 'left'); hi = np.searchsorted(sk, kx, 'right'); cnt = np.where(kx >= 0, hi - lo, 0)
    tot = int(cnt.sum())
    if tot == 0: return E
    if tot > max_pairs: return None
    p = np.repeat(np.arange(kx.size), cnt); off = np.arange(tot) - np.repeat(np.cumsum(cnt) - cnt, cnt); m = order[np.repeat(lo, cnt) + off]
    S = p + (n - 1 - m); keep = 2 * (p + k - 1) < S; p, S = p[keep], S[keep]      # the whole seed on the left of its axis (p' < q' for every pair)
    if p.size == 0: return E
    key = S * (n + 1) + p; key.sort(); brk = np.flatnonzero(np.diff(key) != 1); first = np.concatenate(([0], brk + 1)); last = np.concatenate((brk, [key.size - 1]))
    S = key[first] // (n + 1); a = key[first] % (n + 1); b = key[last] % (n + 1) + k - 1
    return a, b, S


def inverted_repeats(x, p, runs=None):
    """non-B gfa inverted-repeat rule: perfect arms >= ir_min_arm, spacer <= ir_max_spacer. -> [(start0, end0, arm, spacer)] or None (saturated)"""
    r = symmetric_arm_runs(x, 'IR', min(p['ir_min_arm'], p['dyad_min_arm']), p['max_seed_pairs']) if runs is None else runs
    if r is None: return None
    a, b, S = r; arm = b - a + 1; sp = S - 2 * b - 1; k = (arm >= p['ir_min_arm']) & (sp <= p['ir_max_spacer'])
    return sorted(zip(a[k].tolist(), (S[k] - a[k] + 1).tolist(), arm[k].tolist(), sp[k].tolist()))


def dyad_density(x, p, runs=None):
    """Kasinathan and Henikoff 2018 style dyad density with perfect arms: bases lying in an arm of an inverted repeat (arms
    dyad_min_arm..dyad_max_arm counted from the inside, spacer <= dyad_max_spacer) / non-N bases. -> float or None (saturated / no base)"""
    r = symmetric_arm_runs(x, 'IR', min(p['ir_min_arm'], p['dyad_min_arm']), p['max_seed_pairs']) if runs is None else runs
    nn = int((x < 4).sum())
    if r is None or nn == 0: return None
    a, b, S = r; arm = b - a + 1; sp = S - 2 * b - 1; k = (arm >= p['dyad_min_arm']) & (sp <= p['dyad_max_spacer']); a, b, S = a[k], b[k], S[k]
    a = np.maximum(a, b - p['dyad_max_arm'] + 1); cov = np.zeros(x.size + 1, np.int64)
    np.add.at(cov, a, 1); np.add.at(cov, b + 1, -1); np.add.at(cov, S - b, 1); np.add.at(cov, S - a + 1, -1)
    return float((np.cumsum(cov[:-1]) > 0).sum()) / nn


def mirror_repeats(x, p):
    """non-B gfa mirror-repeat rule: perfect mirror arms >= mr_min_arm, spacer <= mr_max_spacer. For each: the pyrimidine share of the
    left arm on the given strand (the right arm is its mirror image). -> [(start0, end0, arm, spacer, pyrimidine share)] or None (saturated)"""
    r = symmetric_arm_runs(x, 'MR', p['mr_min_arm'], p['max_seed_pairs'])
    if r is None: return None
    a, b, S = r; arm = b - a + 1; sp = S - 2 * b - 1; k = sp <= p['mr_max_spacer']; a, b, S, arm, sp = a[k], b[k], S[k], arm[k], sp[k]
    cy = np.concatenate(([0], np.cumsum((x == C) | (x == T)))); py = (cy[b + 1] - cy[a]) / np.maximum(arm, 1)
    return sorted(zip(a.tolist(), (S - a + 1).tolist(), arm.tolist(), sp.tolist(), py.tolist()))


# ------------------------------------------------------------------ direct repeats and short tandem repeats: perfect, by lag
def direct_and_str(x, p):
    """perfect repeats by lag d (x[i] == x[i + d] over a maximal run of R positions starting at i):
      STR  d = unit 1-9, primitive (not inside an STR of a smaller unit), R >= (copies - 1) d, tract = R + d >= str_min_bp; copies = the
           SMALLEST of setting str_copies_readings here (scan() then writes one track per reading: 2 full units, 3 copies)
      DR   tandem (R >= d): unit d in dr_min_unit..dr_max_unit, spacer 0;  spaced (R < d): unit R in the same range, spacer d - R <= dr_max_spacer
    -> (str [(start0, end0, unit, bp)], dr [(start0, end0, unit, spacer, within_shorter_period_tandem)])."""
    n = x.size; strs = []; drs = []; tand = []      # tand = tandem spans of smaller lags (STR and spacer-0 DR): a DR inside one follows from the shorter period
    valid = x < 4; maxlag = min(n - 1, p['dr_max_unit'] + p['dr_max_spacer'])
    if maxlag < 1: return strs, drs
    mc = min(int(v) for v in p['str_copies_readings']); lags = np.arange(1, maxlag + 1); is_str = (lags >= p['str_min_unit']) & (lags <= p['str_max_unit']); BIG = 1 << 40
    need = np.minimum(np.minimum(np.where(is_str, np.maximum((mc - 1) * lags, p['str_min_bp'] - lags), BIG), np.where(lags >= p['dr_min_unit'], p['dr_min_unit'], BIG)), np.maximum(lags, p['str_min_bp'] - lags))
    W = np.lib.stride_tricks.sliding_window_view(np.concatenate((x, np.full(maxlag, 9, np.uint8))), n); step = max(1, 8_000_000 // (n + 1)); found = []
    for l0 in range(1, maxlag + 1, step):      # all lags of a block at once: row = lag, a False column ends every row
        l1 = min(maxlag + 1, l0 + step); B = np.zeros((l1 - l0, n + 1), np.int8); B[:, :n] = (W[l0:l1] == x[None, :]) & valid[None, :]
        dd = np.diff(np.concatenate(([0], B.ravel()))); st = np.flatnonzero(dd == 1); R = np.flatnonzero(dd == -1) - st; lag = st // (n + 1) + l0
        k = R >= need[lag - 1]      # only runs long enough for one of the three uses below (random sequence has many 1-2 nt runs at every lag)
        if k.any(): found.append(np.stack((lag[k], st[k] % (n + 1), R[k]), 1))
    if not found: return strs, drs
    F = np.concatenate(found); F = F[np.lexsort((F[:, 1], F[:, 0]))]; cut = np.flatnonzero(np.diff(F[:, 0])) + 1
    for blk in np.split(F, cut):
        d = int(blk[0, 0]); rows = blk[:, 1:].tolist()
        if p['str_min_unit'] <= d <= p['str_max_unit']:
            for s, r in rows:
                if r >= (mc - 1) * d and r + d >= p['str_min_bp'] and not any(a <= s and s + r + d <= b for a, b in tand): strs.append((s, s + r + d, d, r + d))
        if d >= p['dr_min_unit']:
            for s, r in rows:
                if r >= d:
                    if d <= p['dr_max_unit']: drs.append((s, s + r + d, d, 0, int(any(a <= s and s + r + d <= b for a, b in tand))))
                elif p['dr_min_unit'] <= r <= p['dr_max_unit'] and d - r <= p['dr_max_spacer']: drs.append((s, s + r + d, r, d - r, int(any(a <= s and s + r + d <= b for a, b in tand))))
        new = [(s, s + r + d) for s, r in rows if r >= d and r + d >= p['str_min_bp']]
        if new: tand = NB.merge_iv(tand + new)
    return sorted(strs), sorted(drs)


# ------------------------------------------------------------------ telomeric repeat
def telomeric_tracts(x, unit='TTAGGG', min_bp=12):
    """perfect tandem tracts of the telomeric unit or its reverse complement, any rotation, >= min_bp. -> [(start0, end0)]"""
    k = len(unit)
    if x.size < max(k, min_bp): return []
    rot = set()
    for u in (unit, NB.rc(unit)):
        for i in range(k):
            c = 0
            for ch in u[i:] + u[:i]: c = c * 4 + 'ACGT'.index(ch)
            rot.add(c)
    km = _kmers(x, k, -1); st, en = _runs(np.isin(km, sorted(rot)))
    return [(int(s), int(e) + k - 1) for s, e in zip(st, en) if e - s + k - 1 >= min_bp]


def collapse_in_tracts(cand, strs, tracks):
    """THE LANE'S OWN RULE (in no published rule; a PROPOSAL, labelled in the track registry and in every table header).
    Inside and between perfect short-period tandem tracts (the STR tracts, unit 1-9, two-unit reading) the pairwise rules give one
    maximal arm pair per symmetry axis or lag: tens to hundreds of overlapping candidates that all follow from the tract period
    (saturation). Those whose BOTH arms lie inside such tracts are written as ONE row per track and pair of tracts:
      interval = first start to last end of the group (their common span); k = the number of maximal arm pairs collapsed (a real column:
      n_maximal_pairs_collapsed); ar / gr = the RANGE [min, max] of their arms and of their spacers. No single arm, spacer or score is
      given for a collapsed row (a = g = v = ''): the largest arm of one pair is never put beside the smallest spacer of another.
    Nothing is dropped from the covered bases and no two tracks are combined. A candidate with an arm outside the tracts stays one row
    (k = 1, ar = [a, a], gr = [g, g])."""
    for c in cand:
        if c['a'] != '' and c['t'] in tracks: c['k'] = 1; c['ar'] = [c['a'], c['a']]; c['gr'] = [c['g'], c['g']]
    if not strs or not cand: return cand
    tr = sorted({(s, e) for s, e, u, bp in strs})      # the tracts as they are (two adjacent tracts of different units stay two tracts)

    def tract_of(a, b):
        for i, (s, e) in enumerate(tr):
            if s <= a and b <= e: return i
            if s > a: break
        return -1
    out = []; grp = {}
    for c in cand:
        if c['t'] not in tracks or c['a'] == '': out.append(c); continue
        li = tract_of(c['s'], c['s'] + c['a']); ri = tract_of(c['e'] - c['a'], c['e'])
        if li < 0 or ri < 0: out.append(c); continue
        grp.setdefault((c['t'], li, ri, c['d']), []).append(c)
    for (t, li, ri, d), v in grp.items():
        if len(v) == 1: v[0]['w'] = 1; out.append(v[0]); continue
        out.append(dict(t=t, s=min(c['s'] for c in v), e=max(c['e'] for c in v), d=d, v='', a='', g='', u='', k=len(v), ar=[min(c['a'] for c in v), max(c['a'] for c in v)], gr=[min(c['g'] for c in v), max(c['g'] for c in v)],
                        x=f'{len(v)} maximal arm pairs with both arms inside perfect tandem tracts of unit 1-9 nt (saturation of the rule in a tract), collapsed into one row by the lane\'s own rule: interval = their common span; arms and spacers as ranges',
                        tb=0, c='', w=1))
    return out


# ------------------------------------------------------------------ all tracks of one sequence
def scan(seq, p=None):
    """every IMPLEMENTED track on one sequence. -> dict (JSON-serialisable, the cache record):
      n, n_N        sequence length, bases that are not A / C / G / T (never matched by any rule)
      cand          one dict per candidate: t track, s start0, e end0, d strand, v score, a arm bp, g spacer bp, x detail,
                    u second named score (G4Hunter: largest |window mean| of the untrimmed region; triplex: the other purity reading),
                    k number of maximal arm pairs in the row (1; > 1 = collapsed by the lane's own rule, then ar / gr = arm / spacer ranges),
                    tb bp overlapping telomeric repeat, c bp overlapping a G4 candidate of the complementary strand (i-motif tracks),
                    w 1 when a direct repeat lies inside a tandem tract of a shorter period
      cov           per track [state TESTED | NOT_TESTED, reason, track value]; a track with no candidate is TESTED with 0 candidates.
                    A candidate is never called across an unknown base (N, assembly gap): windows and motifs holding one are dropped.
      telo          telomeric repeat tracts"""
    p = p or NB.params(); seq = seq.upper(); x = NB.encode(seq); n = int(x.size); nN = int((x > 3).sum()); cand = []; cov = {}; names = NB.track_names(p)
    w = int(p['g4h_window']); t1, t2 = [float(v) for v in p['g4h_thresholds'][:2]]; imt = float(p['im_g4h_threshold'])
    tG = [f'G4H_w{w}_ge{t1:g}', f'G4H_w{w}_ge{t2:g}']; tIMH = f'IM_G4H_w{w}_Crich_ge{imt:g}'; tSTR = NB.str_tracks(p)      # [(track, minimum bp, minimum copies)]

    def add(t, s, e, d, v, a='', g='', xd='', u=''): cand.append(dict(t=t, s=int(s), e=int(e), d=d, v=v, a=a, g=g, x=xd, tb=0, c='', w='', u=u, k='', ar='', gr=''))
    if n == 0 or nN == n:
        return dict(n=n, n_N=nN, cand=[], cov={t: ['NOT_TESTED', 'no A / C / G / T base in the sequence', ''] for t in names}, telo=[])
    cN = np.concatenate(([0], np.cumsum(x > 3)))      # no candidate may contain an unknown base: a motif is never called across an assembly gap
    too_long = n > p['max_seq_bp']; too_long_pair = n > p['max_seq_bp_pairwise']
    lin = [t for t in names if not t.startswith(('IR_', 'MR_'))]; pair = [t for t in names if t.startswith(('IR_', 'MR_'))]
    for t in lin: cov[t] = ['NOT_TESTED', f"sequence of {n} nt is longer than max_seq_bp = {p['max_seq_bp']} (FAST tier: element / module scale)", ''] if too_long else ['TESTED', '', '']
    for t in pair: cov[t] = ['NOT_TESTED', f"sequence of {n} nt is longer than max_seq_bp_pairwise = {p['max_seq_bp_pairwise']} (pairwise tracks: element / module scale)", ''] if too_long_pair else ['TESTED', '', '']
    strs = []
    if not too_long:
        # --- G4Hunter (continuous score + calls at two thresholds) and the C-rich reading of the same windows
        wm = g4hunter_windows(x, w, p['g4h_run_cap']); bs = g4hunter_base_scores(x, p['g4h_run_cap'])
        if nN and wm.size: wm = np.where(cN[w:] - cN[:-w] > 0, 0.0, wm)      # a window holding an unknown base (assembly gap) is never called
        if wm.size == 0:
            for t in tG + [tIMH]: cov[t] = ['NOT_TESTED', f'sequence of {n} nt is shorter than the G4Hunter window of {w} nt', '']
        else:
            val = f'max window mean {float(wm.max()):.3f}; min window mean {float(wm.min()):.3f}'
            for t, thr in zip(tG, (t1, t2)):
                cov[t][2] = val
                for s, e, d, sc, mx, a0, e0 in g4hunter_regions(wm, w, thr, x, bs): add(t, s, e, d, round(sc, 4), xd=f'trimmed region (G4Hunter procedure); untrimmed window region {a0}-{e0}', u=round(mx, 4))
            cov[tIMH][2] = val
            for s, e, d, sc, mx, a0, e0 in g4hunter_regions(wm, w, imt, x, bs): add(tIMH, s, e, '-' if d == '+' else '+', round(sc, 4), xd=f'G4Hunter region of the complementary strand (trimmed); untrimmed window region {a0}-{e0}', u=round(mx, 4))
        # --- run-chain rules
        for base, d in ((G, '+'), (C, '-')):
            for s, e, k in run_chains(x, base, p['grun_min_run'], p['grun_min_runs'], p['grun_spacer_min'], p['grun_spacer_max'], split=True): add('G4_Grun_rule', s, e, d, k, xd=f'{k} G runs (long runs read as several runs)')
            for s, e, k in run_chains(x, base, p['grun_min_run'], p['grun_min_runs'], p['grun_spacer_min'], p['grun_spacer_max']): add('G4_Grun_rule_unsplit', s, e, d, k, xd=f'{k} maximal G runs')
        for base, d in ((C, '+'), (G, '-')):
            for s, e, k in run_chains(x, base, p['im_min_run'], p['im_min_runs'], p['im_spacer_min'], p['im_spacer_max']): add('IM_Ctract_rule', s, e, d, k, xd=f'{k} C runs')
        # --- Z-DNA: ZSeeker-style score in both reading directions; the non-B DB rule
        for s, e, sc in zseeker_segments(x, p): add('Z_ZSeeker_style', s, e, '+', sc)
        xr = (3 - x[::-1]).astype(np.uint8); xr[x[::-1] > 3] = 4
        for s, e, sc in zseeker_segments(xr, p): add('Z_ZSeeker_style', n - e, n - s, '-', sc)
        for s, e in z_apr_tracts(x, p['zapr_min_len']): add('Z_APR_rule', s, e, '.', e - s)
        # --- direct repeats and STR
        strs, drs = direct_and_str(x, p)
        for s, e, u, bp in strs:
            for t, mb, mcp in tSTR:
                if bp >= mb and bp >= mcp * u: add(t, s, e, '.', bp, a=u, g=0, xd=f'unit {u} nt, {bp / u:.1f} copies')
        for s, e, u, sp, ws in drs:
            add('DR_gfa', s, e, '.', u, a=u, g=sp); cand[-1]['w'] = ws
            if sp <= p['slipped_max_spacer']: add('DR_gfa_slipped', s, e, '.', u, a=u, g=sp); cand[-1]['w'] = ws
    if not too_long_pair:
        # --- inverted repeats, cruciform subset, dyad density
        runs = symmetric_arm_runs(x, 'IR', min(p['ir_min_arm'], p['dyad_min_arm']), p['max_seed_pairs'])
        if runs is not None and nN: a_, b_, S_ = runs; k_ = cN[S_ - a_ + 1] == cN[a_]; runs = (a_[k_], b_[k_], S_[k_])
        if runs is None:
            for t in ('IR_gfa', 'IR_gfa_cruciform', 'IR_dyad_density'): cov[t] = ['NOT_TESTED', f"more than max_seed_pairs = {p['max_seed_pairs']} arm seeds (low-complexity saturation)", '']
        else:
            for s, e, arm, sp in inverted_repeats(x, p, runs):
                add('IR_gfa', s, e, '.', arm, a=arm, g=sp)
                if sp <= p['cruciform_max_spacer']: add('IR_gfa_cruciform', s, e, '.', arm, a=arm, g=sp)
            dd = dyad_density(x, p, runs); cov['IR_dyad_density'][2] = '' if dd is None else f'{dd:.4f}'
        # --- mirror repeats and the triplex subset
        mr = mirror_repeats(x, p); cy = np.concatenate(([0], np.cumsum((x == C) | (x == T))))
        if mr is None:
            for t in ('MR_gfa', 'MR_gfa_triplex', 'MR_gfa_triplex_arm'): cov[t] = ['NOT_TESTED', f"more than max_seed_pairs = {p['max_seed_pairs']} arm seeds (low-complexity saturation)", '']
        else:
            for s, e, arm, sp, py in mr:
                add('MR_gfa', s, e, '.', arm, a=arm, g=sp, xd=f'pyrimidine share of the arm {py:.3f}')
                pur = max(py, 1 - py); pm = float(cy[e] - cy[s]) / (e - s); purm = max(pm, 1 - pm)      # arm reading; motif reading (arms + spacer, the paper's wording)
                if sp <= p['triplex_max_spacer'] and purm > float(p['triplex_min_purity']): add('MR_gfa_triplex', s, e, '+' if pm >= 0.5 else '-', round(purm, 4), a=arm, g=sp, xd=f'pyrimidine share of the whole motif on the given strand {pm:.3f}', u=round(pur, 4))
                if sp <= p['triplex_max_spacer'] and pur > float(p['triplex_min_purity']): add('MR_gfa_triplex_arm', s, e, '+' if py >= 0.5 else '-', round(pur, 4), a=arm, g=sp, xd=f'pyrimidine share of the arm on the given strand {py:.3f}', u=round(purm, 4))
    if nN:
        kept = [c for c in cand if cN[c['e']] == cN[c['s']]]; dropN = len(cand) - len(kept); cand = kept
        if dropN:
            for t in cov:
                if cov[t][0] == 'TESTED': cov[t][1] = 'candidates containing an unknown base (N) are not called'
    cand = collapse_in_tracts(cand, strs if not too_long else [], NB.COLLAPSED_TRACKS)
    # --- flags: telomeric repeat; C-rich motif against the G4 candidates of the complementary strand
    telo = [] if too_long else telomeric_tracts(x, p['telo_unit'], p['telo_min_bp'])
    g4iv = {'+': [], '-': []}
    for c in cand:
        if telo: c['tb'] = NB.union_bp([(max(c['s'], a), min(c['e'], b)) for a, b in telo])
        if c['t'] in (tG[0], 'G4_Grun_rule', 'G4_Grun_rule_unsplit'): g4iv[c['d']].append((c['s'], c['e']))
    for c in cand:
        if c['t'] in ('IM_Ctract_rule', tIMH):
            c['c'] = NB.union_bp([(max(c['s'], a), min(c['e'], b)) for a, b in g4iv['-' if c['d'] == '+' else '+']])
    cand.sort(key=lambda c: (c['t'], c['s'], c['e'], c['d']))
    return dict(n=n, n_N=nN, cand=cand, cov=cov, telo=[list(t) for t in telo])


def by_track(res):
    out = {}
    for c in res['cand']: out.setdefault(c['t'], []).append(c)
    return out
