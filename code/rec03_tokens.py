#!/usr/bin/env python
"""rec03_tokens.py (SatChain v5.0, 2026-11-26; speed and decisions RC1 / RC3 / RC4 / RC5 / RC9 added 2026-11-29): token-level indices
between loci (FCS, ASI, ROI, DSI, OSI) with repaired nulls, and POS- / NEG- controls for every index.  Replaces mp02 + mp03 in the chain;
both stay in the folder unchanged as the baseline.

Imported unchanged: mp02_token_indices (fcs, asi, align, run_local_coverage, order_stats, pair_indices, prep, revflip, CAP),
 mp03_token_nulls.shuffled (the CN / SN / PN draws of the reference path).
What was wrong in v1 and what is done here
 1 q names   mp03 made q columns with str.replace('_P', '_q'): FCS_w_PN_P became FCS_w_qN_q and mp06 never found it. Here: <stat>_<null>_q.
 2 P floor   100 draws gave P >= 0.0099. Here: sequential draws (rec_common.ROUNDS = 99, 499). A pair stops when 10 null values reach the
             observed one (P resolved). Pairs still at the floor, not rejected by BH and still able to be rejected get the next round; a P
             that 499 draws do not resolve is read from the fitted exponential tail (rec_common.tail_p; columns _P, _Pemp, _Phow, _Pfloor).
 3 screen    v1 tested only pairs chosen on the tested statistics. Here a pair is tested when the null can say something, by quantities
             the null does not change (applicability). The v1 screen is kept as column screen_v1.
 4 controls  planted pairs sharing composition only / order / a block / spacing / orientation / order with missing components, unrelated.
Added 2026-11-29
 RC1  the token stream holds ONE annotation level (default 'coarse': RUN_SAT, RUN_GENE, INT). The fine rows nested in an interruption
      (TE, RTE, INS, NCRNA, GAP) are kept as children of their parent token (TOKENS.pkl 'children'), never as neighbouring tokens.
      --level all gives the old flat stream (parent and children as consecutive tokens).
 RC9  speed.  (a) the mp02 recomputation of every observed pair is off (--check-fast turns it on; tests keep it);  (b) the SN null,
      which no evidence status reads, is drawn only with --with-sn;  (c) a composition test with no shared label has P = 1 by
      construction and gets no draw;  (d) the null draws of a pair are aligned in one numpy batch (dp_batch: the mp02 recurrence, the same
      floating-point operations, all draws of a chunk at once; advance_batch gives the states of the sequential path `advance`, which is
      kept as the reference and compared in the tests);  (e) worker processes take groups of pairs; the checkpoint unit is a group.
 RC3  --max-seconds: a wall-time budget; pairs not reached keep what they have and are flagged budget_censored (never an absence);
      --smoke: a synthetic 10-pair run with its report; RUN_REPORT_tokens: inputs, pairs, draws, seeds, workers, seconds per phase.
 RC5  CN null by exact enumeration of the orders of B when their number is <= EXACT_MAX_ORDERS (the P floor of a short structure is
      then written, column _Pfloor); control sizes 3 .. 100 components; method validation per index AND size cell.
 RC4  LOCUS_MANIFEST and COVERAGE tables (phases A, B, C; B and C stay listed until they are run); cross-genome scope with a crosswalk.
 Tokens are cut to the first mp02.CAP (600) per locus: columns nA_total, nB_total, tokens_truncated say so.
Added 2026-11-29 night (author decision 2.2: the statistical validity of the schedule comes before its speed)
 SEQ  default Monte-Carlo schedule 'sequential_ci' (settings [recurrence] mc_schedule; rec_common block "sequential decision under BH"):
      looks at fixed cumulative draws; per statistic the Clopper-Pearson interval of its exact P at error seq_error / (2 m looks);
      rejected = BH on the upper bounds, not_rejected = outside BH on the lower bounds, undecided = the rest (they draw the next look;
      at the last look, at the cost cap of the pair or at the wall-time budget they stay undecided = UNRESOLVED in rec05).
      Columns per test: _P (empirical (1 + h) / (1 + n)), _h, _n_draws, _Plo, _Phi, _decision, _Phow, _Ptail (fitted tail P: REPORTED,
      used only to order the work under a budget, never to decide and never to exclude), _q (BH on _P: descriptive under this schedule).
      Null draws in numpy blocks (_order_arrays, _FcsArr): the values of the reference path (tests/test_rec_seq.py S3).
      'tail499' (--schedule tail499 or between(rounds=...)) is the schedule of 2026-11-29 day, kept unchanged for comparison.
Added 2026-11-29 late night, round F8c (fixes after the independent review of lane F8)
 FAM  the BH family of a composition test holds EVERY tested pair, also those with P = 1 by construction (no shared label): leaving
      them out of m filtered the family on the outcome (seq_family_step, seq_finish; test_rec_seq S7).
 COL  DESCRIPTIVE columns under sequential_ci (old names kept): <test>_P = the point value (1 + h) / (1 + n) at a data-dependent stop,
      NOT a valid P value; <test>_q = BH on those point values, EMPTY for an undecided statistic (F8d). The CALL is
      <test>_decision with <test>_Plo / <test>_Phi (bounds of the exact P at the last look) and <test>_n_draws. <test>_Ptail and, in
      the non-default rounds schedules, a <test>_P with _Phow = exp_tail(...) are EXTRAPOLATIONS (mc_tail.py). mc_schedule = the
      schedule that made the row ('sequential_ci' | 'rounds(99,499)+tail' = tail499, a named non-default mode | 'rounds(...)').
 BUD  the wall-time deadline is checked inside a work group (before every pair and every numpy chunk of draws); stated margin
      SEQ_BUDGET_MARGIN_S; TIMING / RUN_REPORT carry budget_overrun_seconds.
 CTL  NEG- control cells are read as called / TESTED (n_tested, rate_tested; rec_common.validate_tested).
 RES  RESOLUTION_tokens: per BH family m, the P needed for 1 / 10 / 100 simultaneous rejections, the draws that would certify it,
      and the counts rejected / not rejected / undecided (resolution_table: arithmetic, no new statistic).
Unit of replication = locus pair.  BH family = one index x null x scope (genome).
Outputs: TOKENS.pkl (+ md5 in TOKENS_md5.txt), TOKENS_per_locus, MSSP_BETWEEN_TOKENS_v2_<scope>.tsv.gz, CONTROLS_RAW_tokens /
CONTROLS_POWER_tokens / METHOD_VALIDATION_tokens, TIMING_tokens, RUN_REPORT_tokens, LOCUS_MANIFEST, COVERAGE_recurrence_tokens."""
import heapq, copy
import os, sys, time, argparse, itertools, math
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rec_common as C
import mp02_token_indices as T
import mp03_token_nulls as N3
from rec_common import ES

STATS = {'CN': ('ROI_g', 'ROI_l', 'ASI', 'DSI', 'OSI'), 'SN': ('ROI_g', 'ROI_l', 'ASI'), 'PN': ('FCS_w', 'FCS_p')}
NULL_NAME = {'CN': 'composition-preserving (B components permuted)', 'SN': 'spatially constrained (permuted inside blocks of 5)', 'PN': 'genome-pool label resampling'}
TESTS = [(s, m) for m in ('CN', 'SN', 'PN') for s in STATS[m]]
MODES_DEFAULT = ('CN', 'PN')     # RC9 (b): SN enters no evidence status (rec05 reads CN and PN); ('CN', 'SN', 'PN') on request (--with-sn)
FAST_MIN_ROW = 64        # the numpy row costs about 20 microseconds whatever its length; below this row length (components of B) the mp02 loop is faster
BIG_CELLS, BIG_CAP = 40000, 999     # cost rule kept from 2026-11-26: a pair above BIG_CELLS DP cells gets at most BIG_CAP draws (no effect while ROUNDS ends at 499)
TOKEN_LEVEL = C.setting('token_level', 'coarse')            # RC1: annotation level of the primary token stream ('coarse' | 'fine' | 'all')
EXACT_ON = bool(C.setting('exact_enumeration', True))       # RC5
EXACT_MAX_ORDERS = int(C.setting('exact_max_orders', 120))  # PROPOSAL (RC5): enumerate the orders of B when n! <= this (n <= 5 components; 720 = n <= 6 costs up to 0.2 s per pair)
CHUNKS = (16, 32, 64, 128)       # null draws aligned per batch (the first batches are small: most pairs are resolved within about 20 draws)
DP_MEM_MB = 48                   # memory of one batch of full DP matrices (traceback for DSI / OSI)
GROUP_PAIRS, GROUP_CELLS = 256, 3_000_000    # a work group (one checkpoint unit, one task of a worker): at most this many pairs / DP cells


# ------------------------------------------------------------------------------------------------ tokens
def build_tokens(level=None, features=None, with_children=False):
    """token list per locus from the feature table: [label, strand, bp, start0, end, n collapsed].
    level (RC1): the annotation level of the stream. 'coarse' (default) = the rows of level coarse only; a fine row lying inside a
    coarse row is its CHILD (returned with with_children=True as {locus: [[parent token index, kind, label, start0, end, strand]]}),
    so one interval is never two consecutive tokens. 'fine' = the fine rows only. 'all' = every row in one stream (the stream of
    2026-11-26, kept for comparison). A table without a level column is read as one level."""
    level = level or TOKEN_LEVEL
    f = features if features is not None else C.load_features(usecols=['genome', 'locus_id', 'level', 'kind', 'start0', 'end', 'bp', 'label', 'sublabel', 'strand'])
    f = f.copy()
    f['tok'] = np.where(f.kind == 'RUN_SAT', f.sublabel.fillna(f.label), f.label)
    f['sg'] = f.strand.map({'+': 1, '-': -1}).fillna(0).astype(int)
    has = 'level' in f.columns and f.level.notna().any() and level != 'all'
    prim = f[f.level == level] if has else f
    sec = f[f.level != level] if has else f.iloc[0:0]
    prim = prim.sort_values(['locus_id', 'start0', 'end'])
    out = {}
    for lid, g in prim.groupby('locus_id'):
        t = g.tok.to_numpy(); s = g.sg.to_numpy(); st = g.start0.to_numpy(); en = g.end.to_numpy()
        toks = []
        for i in range(len(t)):
            if toks and toks[-1][0] == t[i] and toks[-1][1] == s[i]:
                toks[-1][2] += int(en[i] - st[i]); toks[-1][4] = int(en[i]); toks[-1][5] += 1
            else:
                toks.append([t[i], int(s[i]), int(en[i] - st[i]), int(st[i]), int(en[i]), 1])
        out[lid] = toks
    if not with_children: return out
    ch = {}
    for lid, g in sec.sort_values(['locus_id', 'start0', 'end']).groupby('locus_id'):
        toks = out.get(lid, []); starts = np.array([x[3] for x in toks]); ends = np.array([x[4] for x in toks]); rows = []
        for r in g.itertuples():
            k = int(np.searchsorted(starts, r.start0, side='right')) - 1 if len(toks) else -1
            par = k if (k >= 0 and r.end <= ends[k]) else -1
            rows.append([par, str(r.kind), str(r.tok), int(r.start0), int(r.end), str(r.strand)])
        ch[lid] = rows
    return out, ch


def write_tokens(out, level=None):
    """token table of this run + its md5 (the chain driver refuses a token table whose md5 is not the one of this run)"""
    level = level or TOKEN_LEVEL
    tok, ch = build_tokens(level, with_children=True); p = os.path.join(out, 'TOKENS.pkl')
    pd.to_pickle(dict(tok=tok, children=ch, level=level, source=dict(C.PATHS), version=C.VERSION), p)
    rows = [dict(locus_id=l, token_level=level, n_components=len(t), n_components_used=min(len(t), T.CAP), truncated=len(t) > T.CAP, n_children=len(ch.get(l, [])),
                 n_children_without_parent=sum(1 for x in ch.get(l, []) if x[0] < 0), n_gap_children=sum(1 for x in ch.get(l, []) if x[1] == 'GAP'),
                 labels=';'.join(x[0] for x in t[:2000])) for l, t in sorted(tok.items())]
    C.write_tsv(pd.DataFrame(rows), os.path.join(out, 'TOKENS_per_locus.tsv.gz'))
    m = C.md5(p); open(os.path.join(out, 'TOKENS_md5.txt'), 'w').write(f'{m}  TOKENS.pkl\n')
    return tok, m


# ------------------------------------------------------------------------------------------------ exact alignment, one pair (observed values)
def align_fast(PA, PB):
    """mp02.align with each DP row computed in numpy. dp[i][j] = max(dp[i-1][j], dp[i][j-1], dp[i-1][j-1] + wA + wB if labels match): the
    row is the running maximum of max(dp[i-1][j], match term), which is the same recurrence. Returns what mp02.align returns."""
    la, lb = PA['labs'], PB['labs']; n, m = len(la), len(lb)
    if m < FAST_MIN_ROW: return T.align(PA, PB)
    code = {}
    ia = np.fromiter((code.setdefault(x, len(code)) for x in la), dtype=np.int64, count=n)
    ib = np.fromiter((code.setdefault(x, len(code)) for x in lb), dtype=np.int64, count=m)
    wa, wb = PA['w'], PB['w']
    dp = np.zeros((n + 1, m + 1)); rp = np.zeros(m + 1)
    best_run = 0.0; best_end = (0, 0)
    for i in range(1, n + 1):
        match = ib == ia[i - 1]
        if not match.any():
            dp[i, 1:] = dp[i - 1, 1:]; rp = np.zeros(m + 1); continue      # running maximum of a non-decreasing row = the row
        sc = wa[i - 1] + wb
        prev = dp[i - 1]
        cand = np.where(match, np.maximum(prev[:-1] + sc, prev[1:]), prev[1:])
        dp[i, 1:] = np.maximum.accumulate(cand)
        r = np.where(match, rp[:-1] + sc, 0.0)
        j = int(r.argmax())
        if r[j] > best_run: best_run = float(r[j]); best_end = (i, j + 1)
        rp = np.concatenate(([0.0], r))
    D = dp.tolist(); i, j = n, m; pairs = []
    while i > 0 and j > 0:
        if la[i - 1] == lb[j - 1] and abs(D[i][j] - (D[i - 1][j - 1] + wa[i - 1] + wb[j - 1])) < 1e-9:
            pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif D[i - 1][j] >= D[i][j - 1]: i -= 1
        else: j -= 1
    pairs.reverse()
    return D[n][m], best_run, best_end, pairs


def align_score(PA, PB):
    """the two numbers of mp02.align that the order indices need (weighted LCS score, heaviest contiguous run), without the DP matrix
    and without the traceback: two rows are kept. The same recurrence and the same additions as align_fast, hence the same floats."""
    la, lb = PA['labs'], PB['labs']; n, m = len(la), len(lb)
    if m < FAST_MIN_ROW:
        r = T.align(PA, PB); return r[0], r[1]
    code = {}
    ia = np.fromiter((code.setdefault(x, len(code)) for x in la), dtype=np.int64, count=n)
    ib = np.fromiter((code.setdefault(x, len(code)) for x in lb), dtype=np.int64, count=m)
    wa, wb = PA['w'], PB['w']
    prev = np.zeros(m + 1); rp = np.zeros(m + 1); best_run = 0.0; zero = np.zeros(m + 1)
    for i in range(n):
        match = ib == ia[i]
        if not match.any(): rp = zero; continue
        sc = wa[i] + wb
        cur = np.empty(m + 1); cur[0] = 0.0
        np.maximum.accumulate(np.where(match, np.maximum(prev[:-1] + sc, prev[1:]), prev[1:]), out=cur[1:])
        r = np.where(match, rp[:-1] + sc, 0.0)
        mx = float(r.max())
        if mx > best_run: best_run = mx
        rp = np.concatenate(([0.0], r)); prev = cur
    return float(prev[m]), best_run


def null_indices(PA, PB, need_pairs=True):
    """the order indices of one null draw (reference path): ROI_g, ROI_l, ASI always; DSI and OSI (which need the aligned pairs, i.e.
    the traceback) only when asked. Orientation of B chosen as in mp02.pair_indices (the one with the larger ROI_g; the first on a tie).
    The values equal those of pair_indices (tests/test_rec_v50.py T09)."""
    best = None
    for flip in (False, True):
        Q = T.revflip(PB) if flip else PB
        tot, brun = align_score(PA, Q); rg = tot / (PA['w'].sum() + Q['w'].sum())
        if best is None or rg > best[0]: best = (rg, brun, Q)
    rg, brun, Q = best
    out = dict(ROI_g=rg, ROI_l=brun / (PA['w'].sum() + Q['w'].sum()), ASI=T.asi(PA, Q), DSI=None, OSI=None)
    if need_pairs:
        out['DSI'], out['OSI'] = T.order_stats(PA, Q, align_fast(PA, Q)[3])
    return out


def pair_indices(PA, PB, align=align_fast):
    """mp02.pair_indices (copied) with the alignment function as a parameter; align=T.align gives the baseline path"""
    if len(PA['labs']) == 0 or len(PB['labs']) == 0: return None
    fw, fp = T.fcs(PA, PB)
    best = None
    for flip in (False, True):
        Q = T.revflip(PB) if flip else PB
        tot, brun, bend, pairs = align(PA, Q)
        rg = tot / (PA['w'].sum() + Q['w'].sum())
        if best is None or rg > best[0]: best = (rg, tot, brun, bend, pairs, flip, Q)
    rg, tot, brun, bend, pairs, flip, Q = best
    a_g = sum(PA['w'][p[0]] for p in pairs) / PA['w'].sum(); b_g = sum(Q['w'][p[1]] for p in pairs) / Q['w'].sum()
    aw, bw = T.run_local_coverage(PA, Q, bend, brun)
    rl = brun / (PA['w'].sum() + Q['w'].sum())
    dsi, osi = T.order_stats(PA, Q, pairs)
    return dict(FCS_w=fw, FCS_p=fp, ASI=T.asi(PA, Q), ROI_g=rg, covA_g=a_g, covB_g=b_g, ROI_l=rl, covA_l=aw / PA['w'].sum(), covB_l=bw / Q['w'].sum(),
                DSI=dsi, OSI=osi, n_aligned=len(pairs), B_flipped=int(flip), nA=len(PA['labs']), nB=len(PB['labs']))


def applicability(PA, PB):
    """(order indices testable, composition index testable, reason). Uses only quantities the nulls keep fixed."""
    nA, nB = len(PA['labs']), len(PB['labs'])
    if nA < 3 or nB < 3: return False, False, 'fewer than 3 components in a locus'
    shared = len(set(PA['labs']) & set(PB['labs']))
    if shared < 2: return False, True, 'fewer than 2 shared labels: order indices not defined'
    if len(set(PB['labs'])) < 2: return False, True, 'B has one label: permutation null degenerate'
    return True, True, ''


# ------------------------------------------------------------------------------------------------ batched alignment of null draws (RC9 d)
def dp_batch(ia, wa, IB, WB, full=False):
    """weighted LCS of ONE sequence A (label codes ia, weights wa) against R sequences B (rows of IB / WB), all R at once.
    Row i of the DP is computed for every B together with the operations of align_score (match term prev[j-1] + (wA_i + wB_j), running
    maximum along j), so each row of the result holds the floats that align_score / mp02.align give for that B alone.
    Returns (score of each B, heaviest contiguous run of each B, DP matrices R x (n + 1) x (m + 1) when full else None)."""
    n = len(ia); R, m = IB.shape
    prev = np.zeros((R, m + 1)); rp = np.zeros((R, m + 1)); best = np.zeros(R)
    dp = np.zeros((R, n + 1, m + 1)) if full else None
    for i in range(n):
        match = IB == ia[i]
        if not match.any(): rp = np.zeros((R, m + 1))
        else:
            sc = wa[i] + WB
            cur = np.empty((R, m + 1)); cur[:, 0] = 0.0
            np.maximum.accumulate(np.where(match, np.maximum(prev[:, :-1] + sc, prev[:, 1:]), prev[:, 1:]), axis=1, out=cur[:, 1:])
            r = np.where(match, rp[:, :-1] + sc, 0.0)
            np.maximum(best, r.max(axis=1), out=best)
            rp = np.zeros((R, m + 1)); rp[:, 1:] = r; prev = cur
        if full: dp[:, i + 1] = prev
    return prev[:, m].copy(), best, dp


def _traceback(D, ia, ib, wa, wb):
    """the traceback of mp02.align on one DP matrix (numpy, read cell by cell): aligned (i, j) pairs"""
    i, j = len(ia), len(ib); pairs = []; at = D.item
    while i > 0 and j > 0:
        if ia[i - 1] == ib[j - 1] and abs(at(i, j) - (at(i - 1, j - 1) + wa[i - 1] + wb[j - 1])) < 1e-9:
            pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif at(i - 1, j) >= at(i, j - 1): i -= 1
        else: j -= 1
    pairs.reverse(); return pairs


def _order_stats_rows(pp, pairs_list, STc, SGc):
    """mp02.order_stats (DSI, OSI) of A against the chosen orientation of each draw, for all draws of a chunk: the element-wise steps
    on the concatenated aligned pairs, the mean of each draw from its own slice (the same sum of the same numbers).
    STc / SGc: start and strand of B's components per draw (rows) in the chosen orientation."""
    PA = pp.PA; D = len(pairs_list); out = [(float('nan'), float('nan'))] * D
    keep = [d for d in range(D) if len(pairs_list[d]) >= 3]
    if not keep: return out
    ln = np.array([len(pairs_list[d]) for d in keep]); did = np.repeat(np.array(keep), ln)
    flat = np.array([x for d in keep for x in pairs_list[d]], dtype=np.int64)
    ia = flat[:, 0]; ib = flat[:, 1]
    ga = np.abs(np.diff(PA['st'][ia]) / PA['span']) + 1e-6; gb = np.abs(np.diff(STc[did, ib]) / pp.PB['span']) + 1e-6
    ratio = np.minimum(ga, gb) / np.maximum(ga, gb)
    sa = PA['sg'][ia]; sb = SGc[did, ib]; ra = sa[:-1] * sa[1:]; rb = sb[:-1] * sb[1:]; ok = (ra != 0) & (rb != 0); eq = ra == rb
    off = 0
    for d, n in zip(keep, ln.tolist()):
        sl = slice(off, off + n - 1); o = ok[sl]; k = int(o.sum())
        out[d] = (float(ratio[sl].sum() / (n - 1)), (int((eq[sl] & o).sum()) / k) if k else float('nan'))
        off += n
    return out


class _Pair:
    """what the null draws of one pair use again and again (label codes, weights, transition counts of A, the flipped coordinates of B)"""
    def __init__(self, PA, PB):
        code = {}; la, lb = PA['labs'], PB['labs']
        self.PA, self.PB = PA, PB; self.n, self.m = len(la), len(lb)
        self.ia = np.fromiter((code.setdefault(x, len(code)) for x in la), dtype=np.int64, count=self.n)
        self.ib = np.fromiter((code.setdefault(x, len(code)) for x in lb), dtype=np.int64, count=self.m)
        self.L = max(1, len(code)); self.wa = PA['w']; self.wb = PB['w']; self.wsumA = PA['w'].sum()
        self.ia_l = self.ia.tolist(); self.wa_l = PA['w'].tolist()
        tr = (self.ia[:-1] * self.L + self.ia[1:]) if self.n > 1 else np.zeros(0, np.int64)
        self.KA, self.cA = np.unique(tr, return_counts=True)
        self.st_flip = (PB['en'].max() - PB['en'])[::-1] if self.m else PB['st']

    def asi_rows(self, IB, reverse=False):
        """mp02.asi of A against every row of IB (reverse: against the reversed rows): |multiset intersection| / |multiset union| of transitions"""
        R, m = IB.shape
        if self.n < 2 and m < 2: return [float('nan')] * R
        tot = (self.n - 1) + (m - 1)
        if m < 2 or not len(self.KA): return [0.0] * R
        tr = (IB[:, 1:] * self.L + IB[:, :-1]) if reverse else (IB[:, :-1] * self.L + IB[:, 1:])
        pos = np.searchsorted(self.KA, tr); pos[pos == len(self.KA)] = 0
        hit = self.KA[pos] == tr
        K = len(self.KA); rows = np.broadcast_to(np.arange(R)[:, None], tr.shape)
        cnt = np.bincount((rows[hit] * K + pos[hit]), minlength=R * K).reshape(R, K)
        inter = np.minimum(cnt, self.cA[None, :]).sum(axis=1).tolist()
        return [i / (tot - i) for i in inter]


def _order_arrays(pp, perms, need_pairs):
    """_order_values as arrays (RC9 item 4, 2026-11-29 night): {ROI_g, ROI_l, ASI: float arrays over the draws; DSI, OSI: arrays (NaN where
    not defined) when need_pairs, else None}. The same DP, the same divisions; no Python object per draw (tests/test_rec_seq.py S3
    compares every value with null_indices)."""
    D = len(perms); PB = pp.PB
    IBf = pp.ib[perms]; WBf = pp.wb[perms]
    IBr = np.ascontiguousarray(IBf[:, ::-1]); WBr = np.ascontiguousarray(WBf[:, ::-1])
    cells = max(1, (pp.n + 1) * (pp.m + 1)); step = max(1, int(DP_MEM_MB * 1e6 / 8 / 4 / (pp.m + 1)))
    tot = np.empty(2 * D); brun = np.empty(2 * D)
    for c0 in range(0, D, step):
        sl = slice(c0, c0 + step); k = len(IBf[sl])
        t, b, _ = dp_batch(pp.ia, pp.wa, np.concatenate([IBf[sl], IBr[sl]]), np.concatenate([WBf[sl], WBr[sl]]))
        tot[c0:c0 + k] = t[:k]; tot[D + c0:D + c0 + k] = t[k:]; brun[c0:c0 + k] = b[:k]; brun[D + c0:D + c0 + k] = b[k:]
    sf = pp.wsumA + WBf.sum(axis=1); sr = pp.wsumA + WBr.sum(axis=1)
    rgf = tot[:D] / sf; rgr = tot[D:] / sr; fl = rgr > rgf
    out = dict(ROI_g=np.where(fl, rgr, rgf), ROI_l=np.where(fl, brun[D:] / sr, brun[:D] / sf),
               ASI=np.where(fl, np.asarray(pp.asi_rows(IBf, reverse=True), float), np.asarray(pp.asi_rows(IBf), float)), DSI=None, OSI=None)
    if need_pairs:
        dsi = np.full(D, np.nan); osi = np.full(D, np.nan)
        if D:
            IBc = np.where(fl[:, None], IBr, IBf); WBc = np.where(fl[:, None], WBr, WBf); sg = PB['sg'][perms]
            SGc = np.where(fl[:, None], -sg[:, ::-1], sg); STc = np.where(fl[:, None], pp.st_flip[None, :], PB['st'][None, :])
            step = max(1, int(DP_MEM_MB * 1e6 / 8 / cells))
            for c0 in range(0, D, step):
                _, _, dp = dp_batch(pp.ia, pp.wa, IBc[c0:c0 + step], WBc[c0:c0 + step], full=True)
                pl = [_traceback(dp[k], pp.ia_l, IBc[c0 + k].tolist(), pp.wa_l, WBc[c0 + k].tolist()) for k in range(len(dp))]
                for k, (a, b) in enumerate(_order_stats_rows(pp, pl, STc[c0:c0 + step], SGc[c0:c0 + step])): dsi[c0 + k] = a; osi[c0 + k] = b
        out['DSI'] = dsi; out['OSI'] = osi
    return out


def _order_values_v1(pp, perms, need_pairs):
    """the order indices of the null draws `perms` (rows = permutations of B's components), in the order of the rows.
    Returns a list of dicts ROI_g, ROI_l, ASI, DSI, OSI (DSI / OSI None unless need_pairs): the values of null_indices() per draw."""
    D = len(perms); PA, PB = pp.PA, pp.PB
    IBf = pp.ib[perms]; WBf = pp.wb[perms]
    IBr = np.ascontiguousarray(IBf[:, ::-1]); WBr = np.ascontiguousarray(WBf[:, ::-1])
    cells = max(1, (pp.n + 1) * (pp.m + 1)); step = max(1, int(DP_MEM_MB * 1e6 / 8 / 4 / (pp.m + 1)))
    tot = np.empty(2 * D); brun = np.empty(2 * D)
    for c0 in range(0, D, step):
        sl = slice(c0, c0 + step); k = len(IBf[sl])
        t, b, _ = dp_batch(pp.ia, pp.wa, np.concatenate([IBf[sl], IBr[sl]]), np.concatenate([WBf[sl], WBr[sl]]))
        tot[c0:c0 + k] = t[:k]; tot[D + c0:D + c0 + k] = t[k:]; brun[c0:c0 + k] = b[:k]; brun[D + c0:D + c0 + k] = b[k:]
    af = pp.asi_rows(IBf); ar = pp.asi_rows(IBf, reverse=True)
    out = []; flips = np.zeros(D, bool); tl = tot.tolist(); bl = brun.tolist()
    for d in range(D):
        w = WBf[d]; sf = pp.wsumA + w.sum(); sr = pp.wsumA + w[::-1].sum()          # the sums of null_indices, written the same way
        rgf = tl[d] / sf; rgr = tl[D + d] / sr
        fl = bool(rgr > rgf); flips[d] = fl
        out.append(dict(ROI_g=rgr if fl else rgf, ROI_l=(bl[D + d] / sr) if fl else (bl[d] / sf), ASI=ar[d] if fl else af[d], DSI=None, OSI=None))
    if need_pairs and D:
        IBc = np.where(flips[:, None], IBr, IBf); WBc = np.where(flips[:, None], WBr, WBf); sg = PB['sg'][perms]
        SGc = np.where(flips[:, None], -sg[:, ::-1], sg); STc = np.where(flips[:, None], pp.st_flip[None, :], PB['st'][None, :])
        step = max(1, int(DP_MEM_MB * 1e6 / 8 / cells))
        for c0 in range(0, D, step):
            _, _, dp = dp_batch(pp.ia, pp.wa, IBc[c0:c0 + step], WBc[c0:c0 + step], full=True)
            pl = [_traceback(dp[k], pp.ia_l, IBc[c0 + k].tolist(), pp.wa_l, WBc[c0 + k].tolist()) for k in range(len(dp))]
            for k, (dsi, osi) in enumerate(_order_stats_rows(pp, pl, STc[c0:c0 + step], SGc[c0:c0 + step])): out[c0 + k]['DSI'] = dsi; out[c0 + k]['OSI'] = osi
    return out


_order_values = _order_values_v1        # the list form stays the one of the 'tail499' / 'exhaustive' schedules and of the exact enumeration


def _perms(m, rng, mode, D):
    """D draws of mp03.shuffled as index permutations (the same calls of the generator, in the same order)"""
    if mode == 'CN': return np.stack([rng.permutation(m) for _ in range(D)]) if D else np.zeros((0, m), np.int64)
    out = np.empty((D, m), np.int64)
    for d in range(D):
        perm = np.arange(m)
        for s in range(0, m, 5): perm[s:s + 5] = rng.permutation(perm[s:s + 5])
        out[d] = perm
    return out


class _Fcs:
    """mp02.fcs of A against PN draws of B (labels redrawn from the pool; weights kept): A's side is computed once. Same additions in
    the same order, same set, hence the same floats as T.fcs(PA, mp03.shuffled(PB, rng, 'PN', pool))."""
    def __init__(self, PA, PB, pool):
        ta = PA['w'].sum(); tb = PB['w'].sum(); self.wa = {}
        for l, x in zip(PA['labs'], (PA['w'] / ta).tolist()): self.wa[l] = self.wa.get(l, 0) + x
        self.sa = set(self.wa); self.xb = (PB['w'] / tb).tolist(); self.m = len(PB['labs'])
        self.labs = [str(x) for x in pool[0]]; self.cdf = np.asarray(pool[1], float).cumsum(); self.cdf /= self.cdf[-1]

    def draws(self, rng, D):
        """D draws. The label indices are those of Generator.choice(labels, size=m, p=p) called D times: one uniform number per
        component, looked up in the cumulative distribution (asserted against rng.choice in tests/test_rec_v50.py T17)"""
        return [self.value(i) for i in self.cdf.searchsorted(rng.random((D, self.m)), side='right').tolist()]

    def value(self, idx):
        labs = self.labs; wa = self.wa; wb = {}
        for i, x in zip(idx, self.xb):
            l = labs[i]; wb[l] = wb.get(l, 0) + x
        sb = set(wb); ks = self.sa | sb
        num = sum(min(wa.get(k, 0), wb.get(k, 0)) for k in ks); den = sum(max(wa.get(k, 0), wb.get(k, 0)) for k in ks)
        return (num / den if den else 0.0), (len(self.sa & sb) / len(ks) if ks else 0.0)


# ------------------------------------------------------------------------------------------------ sequential nulls of one pair
def new_state(obs, order_ok, comp_ok, modes=('CN', 'SN', 'PN')):
    """state of the null draws of one pair: per test [obs, h, n, sum, sum of squares, n equal to obs, largest null values (heap)].
    RC9 (c): a composition test with no shared label (FCS_p = 0, hence FCS_w = 0) cannot exceed its null (every null value is >= 0):
    P = 1 by construction, written in '_fixed' with no draw (the draws gave P = 11 / 11 = 1 as well)."""
    st = {'_draws': {}}
    for s, m in TESTS:
        if m not in modes: continue
        if (m == 'PN' and not comp_ok) or (m != 'PN' and not order_ok): continue
        o = obs[s]
        if o is None or (isinstance(o, float) and np.isnan(o)): continue
        if m == 'PN' and obs['FCS_p'] == 0:
            k = f'{s}_{m}'
            st.setdefault('_fixed', {}).update({k + '_P': 1.0, k + '_Pemp': 1.0, k + '_Phow': 'by_construction(no shared label)', k + '_Pfloor': 1.0, k + '_n_draws': 0, k + '_null_degenerate': False})
            continue
        st[f'{s}_{m}'] = [float(o), 0, 0, 0.0, 0.0, 0, []]
    return st


def _count(s, v):
    """one null value into the counters of one statistic. The largest values are kept only while the P is unresolved (they serve the
    tail fit, which is used for an unresolved P only)."""
    s[2] += 1; s[3] += v; s[4] += v * v
    if v >= s[0] - 1e-12: s[1] += 1
    if abs(v - s[0]) < 1e-12: s[5] += 1
    tp = s[6]
    if s[1] >= C.H_STOP:
        if tp: del tp[:]
    elif len(tp) < C.TAIL_KEEP: heapq.heappush(tp, float(v))
    elif v > tp[0]: heapq.heapreplace(tp, float(v))


def _n_orders(m): return math.factorial(m) if m <= 12 else float('inf')


def advance(PA, PB, st, key, r_index, cap, pool, need=None, modes=MODES_DEFAULT):
    """REFERENCE PATH (one draw at a time, mp03.shuffled + null_indices): one round of null draws for one pair. A null model (mode)
    draws until every statistic that needs draws (need = None: all) has H_STOP null values >= observed, or the mode has `cap` draws.
    All statistics of the mode count every draw in which they are defined. The random numbers of a round depend only on
    (pair, mode, round). advance_batch gives the same state; the stage uses advance_batch."""
    for mode in modes:
        names = [f'{s}_{mode}' for s in STATS[mode] if f'{s}_{mode}' in st]
        want = [k for k in names if need is None or k in need]
        nd = st['_draws'].get(mode, 0)
        if not want or nd >= cap or mode in st.get('_exact', {}): continue
        if _exact(PA, PB, st, mode, names): continue
        rng = C.rng_for(*key, mode, r_index)
        tb = [k for k in want if k[:3] in ('DSI', 'OSI')]          # the indices that need the traceback; it is skipped once they are resolved
        while nd < cap and any(st[k][1] < C.H_STOP for k in want):
            Q = N3.shuffled(PB, rng, mode, pool)
            if mode == 'PN':
                fw, fp = T.fcs(PA, Q); r = dict(FCS_w=fw, FCS_p=fp)
            else:
                r = null_indices(PA, Q, need_pairs=any(st[k][1] < C.H_STOP for k in tb))
            nd += 1
            for k in names:
                v = r[k[:-3]]
                if v is None or (isinstance(v, float) and np.isnan(v)): continue
                _count(st[k], v)
        st['_draws'][mode] = nd
    return st


def _exact(PA, PB, st, mode, names):
    """RC5: the CN null by enumeration. When B has so few components that all its orders can be listed (m! <= EXACT_MAX_ORDERS), every
    order is evaluated once: P = (orders with a value >= observed) / (orders), no Monte-Carlo error; its floor 1 / m! is written.
    Returns True when the mode was enumerated (state marked in '_exact': no further draw in any round)."""
    m = len(PB['labs'])
    if mode != 'CN' or not EXACT_ON or st['_draws'].get(mode, 0) or _n_orders(m) > EXACT_MAX_ORDERS: return False
    perms = np.array(list(itertools.permutations(range(m))), dtype=np.int64)
    vals = _order_values(_Pair(PA, PB), perms, need_pairs=any(k[:3] in ('DSI', 'OSI') for k in names))
    for r in vals:
        for k in names:
            v = r[k[:-3]]
            if v is None or (isinstance(v, float) and np.isnan(v)): continue
            s = st[k]; s[2] += 1; s[3] += v; s[4] += v * v
            if v >= s[0] - 1e-12: s[1] += 1
            if abs(v - s[0]) < 1e-12: s[5] += 1
    st['_draws'][mode] = len(perms); st.setdefault('_exact', {})[mode] = len(perms)
    return True


def advance_batch(PA, PB, st, key, r_index, cap, pool, need=None, modes=MODES_DEFAULT):
    """`advance` with the draws of a chunk aligned together (dp_batch). The generator is asked for the same permutations in the same
    order; the draws are counted one by one in that order and the counting stops at the draw where `advance` stops (the rest of the
    chunk is dropped), so the returned state equals the state of `advance` (tests/test_rec_v50.py T17)."""
    pp = None
    for mode in modes:
        names = [f'{s}_{mode}' for s in STATS[mode] if f'{s}_{mode}' in st]
        want = [k for k in names if need is None or k in need]
        nd = st['_draws'].get(mode, 0)
        if not want or nd >= cap or mode in st.get('_exact', {}): continue
        if _exact(PA, PB, st, mode, names): continue
        rng = C.rng_for(*key, mode, r_index)
        tb = [k for k in want if k[:3] in ('DSI', 'OSI')]
        fc = _Fcs(PA, PB, pool) if mode == 'PN' else None
        if mode != 'PN' and pp is None: pp = _Pair(PA, PB)
        ci = 0
        while nd < cap and any(st[k][1] < C.H_STOP for k in want):
            D = min(cap - nd, CHUNKS[min(ci, len(CHUNKS) - 1)]); ci += 1
            if mode == 'PN': vals = [dict(FCS_w=x, FCS_p=y) for x, y in fc.draws(rng, D)]
            else: vals = _order_values(pp, _perms(pp.m, rng, mode, D), need_pairs=any(st[k][1] < C.H_STOP for k in tb))
            for r in vals:
                if not (nd < cap and any(st[k][1] < C.H_STOP for k in want)): break
                np_ = any(st[k][1] < C.H_STOP for k in tb)
                nd += 1
                for k in names:
                    v = r[k[:-3]]
                    if k[:3] in ('DSI', 'OSI') and not np_: continue          # the reference path does not compute them any more at this draw
                    if v is None or (isinstance(v, float) and np.isnan(v)): continue
                    _count(st[k], v)
        st['_draws'][mode] = nd
    return st


KERNELS = {'batch': advance_batch, 'sequential': advance}


# ------------------------------------------------------------------------------------------------ sequential_ci schedule (2026-11-29 night)
# The draws of a pair come in BLOCKS: block j = the draws N_(j-1) + 1 .. N_j of rec_common.SEQ_LOOKS, generator seeded by
# (pair, null, 'seq', j): a block is the same whatever was drawn before and whoever asked for it. Three streams per pair:
#   CN   : ROI_g, ROI_l, ASI  (score only)        CNtb : DSI, OSI (the same permutations, with the traceback)        PN : FCS_w, FCS_p
# st['_look'][stream] = index of the last look this stream has reached. All statistics of a stream are counted at every draw of it.
SEQ_STREAM = {'ROI_g_CN': 'CN', 'ROI_l_CN': 'CN', 'ASI_CN': 'CN', 'DSI_CN': 'CNtb', 'OSI_CN': 'CNtb', 'FCS_w_PN': 'PN', 'FCS_p_PN': 'PN'}
SEQ_MAX_CELL_DRAWS = float(C.setting('seq_max_cell_draws', 4e8))   # PROPOSAL (cost rule): draws x DP cells a pair may use per null; its last look is the largest within it (never below 499 draws)
SEQ_CONTROL_MAX = int(C.setting('seq_control_max_draws', 19999))   # PROPOSAL: largest look of a planted pair
SEQ_CHUNK = 4096                 # draws per numpy batch of a block (bounded again by DP_MEM_MB)
# F8c (budget, decision RC3 "a single costly pair cannot overrun the budget"): the deadline is checked inside a work group, before every
# pair and before every numpy chunk of its draws; a chunk is at most this many draws x DP cells (never fewer than 16 draws).
# Measured 2026-11-29 on synthetic pairs: 25 to 85 ns per draw x cell with the traceback, so one chunk is about 0.5 to 2 s (16 draws of
# a 600 x 600 pair: 0.5 s). STATED MARGIN: the DRAWING of the step (null draws of the loci, then the planted pairs within and across
# genomes: F8d, one deadline) stops at most SEQ_BUDGET_MARGIN_S seconds after --max-seconds (one chunk per worker, the observed indices
# of one pair, one checkpoint write; the margin allows a machine about ten times slower than the measurement). NOT under the margin:
# what the step does before and after the draws (token table, BH / tables / reports: seconds), and the non-default rounds schedules,
# which check when a work group (loci) or a round of one planted pair returns. RUN_REPORT_tokens: step_overrun_seconds, seconds_controls.
SEQ_BUDGET_CELL_DRAWS = float(C.setting('seq_budget_chunk_cell_draws', 2e7))    # PROPOSAL
SEQ_BUDGET_MARGIN_S = float(C.setting('seq_budget_margin_seconds', 30))         # PROPOSAL: the stated margin; written in TIMING / RUN_REPORT with the measured overrun


def seq_new_state(obs, order_ok, comp_ok, modes=MODES_DEFAULT, only=None):
    """new_state for the sequential_ci schedule (no SN stream); only = keep these statistics (benchmarks)"""
    st = new_state(obs, order_ok, comp_ok, tuple(m for m in modes if m in ('CN', 'PN')))
    if only is not None: st = {k: v for k, v in st.items() if k.startswith('_') or k in only}
    st['_look'] = {}; st['_seq'] = 1
    return st


def _count_arr(s, v):
    """all null values of a chunk into the counters of one statistic (h, n, sum, sum of squares, ties, the TAIL_KEEP largest values)"""
    v = np.asarray(v, float); v = v[~np.isnan(v)]
    if not len(v): return
    s[2] += int(len(v)); s[3] += float(v.sum()); s[4] += float((v * v).sum()); s[1] += int((v >= s[0] - 1e-12).sum()); s[5] += int((np.abs(v - s[0]) < 1e-12).sum())
    if s[1] >= C.H_STOP: s[6] = []; return       # memory: the largest null values serve only the REPORTED tail P, which is not fitted once H_STOP null values reached the observed one
    k = C.TAIL_KEEP; t = v if len(v) <= k else np.partition(v, len(v) - k)[len(v) - k:]
    s[6] = np.sort(np.concatenate([np.asarray(s[6], float), t]))[::-1][:k].tolist()


class _FcsArr:
    """mp02.fcs of A against PN draws of B for all draws of a chunk. FCS_w = sum_k min(a_k, b_k) / sum_k max(a_k, b_k) over labels k
    (a, b = weight shares): the labels of A are columns, every other label of a draw adds its share to the denominator only.
    FCS_p = shared labels / labels of the union. Values equal _Fcs.value up to the order of a sum (difference < 1e-12, test S3)."""
    def __init__(self, PA, PB, pool):
        ta = PA['w'].sum(); tb = PB['w'].sum(); wa = {}
        for l, x in zip(PA['labs'], (PA['w'] / ta).tolist()): wa[l] = wa.get(l, 0) + x
        self.la = list(wa); self.wa = np.array([wa[l] for l in self.la]); col = {l: i for i, l in enumerate(self.la)}; self.LA = len(self.la)
        self.xb = PB['w'] / tb; self.m = len(PB['labs'])
        self.colof = np.array([col.get(str(x), self.LA) for x in pool[0]], np.int64); self.cdf = np.asarray(pool[1], float).cumsum(); self.cdf /= self.cdf[-1]

    def draws(self, rng, D):
        idx = self.cdf.searchsorted(rng.random((D, self.m)), side='right'); LA = self.LA; cols = self.colof[idx]
        WB = np.bincount((np.arange(D)[:, None] * (LA + 1) + cols).ravel(), weights=np.broadcast_to(self.xb, (D, self.m)).ravel(), minlength=D * (LA + 1)).reshape(D, LA + 1)
        num = np.minimum(WB[:, :LA], self.wa).sum(axis=1); den = np.maximum(WB[:, :LA], self.wa).sum(axis=1) + WB[:, LA]
        sx = np.sort(idx, axis=1); nb = 1 + (sx[:, 1:] != sx[:, :-1]).sum(axis=1) if self.m > 1 else np.ones(D)
        inter = (WB[:, :LA] > 0).sum(axis=1); union = LA + nb - inter
        return np.where(den > 0, num / np.where(den > 0, den, 1), 0.0), np.where(union > 0, inter / np.maximum(union, 1), 0.0)


class _BudgetStop(Exception):
    """raised inside seq_advance when the wall-time deadline passes between two numpy chunks; the caller drops the half-drawn block"""


def seq_advance(PA, PB, st, key, li, pool, want, deadline=None):
    """bring the streams named in `want` (dict stream -> anything) to look index li (blocks they have not had yet, in order).
    CN and CNtb use the SAME permutations of a block; when both need a block it is computed once.
    deadline (F8c, time.time() value): checked before every numpy chunk; past it _BudgetStop is raised and the state is left
    HALF-UPDATED: the caller must go back to its copy of the state (a block is counted whole or not at all, so the draws of a pair
    never depend on where a budget fell). A chunk holds at most SEQ_BUDGET_CELL_DRAWS draws x DP cells (at least 16 draws); the size
    of the chunks does not change a value (Generator.permuted and Generator.random give the same stream in any chunking; test S9)."""
    looks = C.SEQ_LOOKS; lk = st['_look']; pp = None
    cn = [s for s in ('CN', 'CNtb') if s in want and any(SEQ_STREAM[k] == s for k in st if not k.startswith('_')) and lk.get(s, -1) < li]
    if cn and 'CN' not in st.get('_exact', {}):
        names = [k for k in st if not k.startswith('_') and k.endswith('_CN')]
        if _exact(PA, PB, st, 'CN', names): cn = []
    if 'CN' in st.get('_exact', {}): cn = []
    if cn:
        pp = _Pair(PA, PB); m = pp.m; base = np.arange(m)
        for j in range(min(lk.get(s, -1) for s in cn) + 1, li + 1):
            who = [s for s in cn if lk.get(s, -1) < j]; tb = 'CNtb' in who; n0 = looks[j - 1] if j else 0; rng = C.rng_for(*key, 'CN', 'seq', j)
            step = max(16, min(SEQ_CHUNK, int(DP_MEM_MB * 1e6 / 8 / 4 / (m + 1)), int(SEQ_BUDGET_CELL_DRAWS / max(1, pp.n * (m + 1))))); left = looks[j] - n0
            while left > 0:
                if deadline is not None and time.time() > deadline: raise _BudgetStop()
                D = min(step, left); left -= D
                r = _order_arrays(pp, rng.permuted(np.broadcast_to(base, (D, m)), axis=1), need_pairs=tb)
                for k in st:
                    if k.startswith('_') or not k.endswith('_CN') or SEQ_STREAM[k] not in who: continue
                    _count_arr(st[k], r[k[:-3]])
            for s in who: lk[s] = j
        st['_draws']['CN'] = looks[max(lk.get('CN', -1), lk.get('CNtb', -1))]
    if 'PN' in want and any(SEQ_STREAM[k] == 'PN' for k in st if not k.startswith('_')) and lk.get('PN', -1) < li:
        fc = _FcsArr(PA, PB, pool)
        for j in range(lk.get('PN', -1) + 1, li + 1):
            n0 = looks[j - 1] if j else 0; rng = C.rng_for(*key, 'PN', 'seq', j); left = looks[j] - n0
            while left > 0:
                if deadline is not None and time.time() > deadline: raise _BudgetStop()
                D = min(SEQ_CHUNK, left); left -= D
                fw, fp = fc.draws(rng, D)
                if 'FCS_w_PN' in st: _count_arr(st['FCS_w_PN'], fw)
                if 'FCS_p_PN' in st: _count_arr(st['FCS_p_PN'], fp)
            lk['PN'] = j
        st['_draws']['PN'] = looks[lk['PN']]
    return st


def seq_pair_cap(cells):
    """the largest look (draws) of a pair with this many DP cells under the cost rule SEQ_MAX_CELL_DRAWS; at least the look of 499 draws"""
    ok = [N for N in C.SEQ_LOOKS if N * max(1, cells) <= SEQ_MAX_CELL_DRAWS]
    return max(ok[-1] if ok else 0, min(N for N in C.SEQ_LOOKS if N >= min(499, C.SEQ_LOOKS[-1])))


def family_threshold(d, test, alpha=C.ALPHA):
    """the P one more test needs to be rejected if it joined this family: alpha (k + 1) / (m + 1), k = rejected now, m = tests.
    With the sequential_ci schedule k counts the decisions 'rejected' (certified), else the BH rejections on the P column."""
    if test + '_decision' in d.columns and (d[test + '_decision'].fillna('') != '').any():
        dc = d[test + '_decision'].fillna(''); return alpha * (int((dc == 'rejected').sum()) + 1) / (int((dc != '').sum()) + 1)
    return C.p_threshold_new_test(d[test + '_P'])


def seq_control_cap(need, m):
    """the look at which a planted pair with no null value >= observed is certified at P <= need as one more test of a family of m"""
    for N in C.SEQ_LOOKS:
        if N > SEQ_CONTROL_MAX: break
        if C.seq_bounds([0], [N], m=m + 1)[1][0] <= need: return N
    return max(N for N in C.SEQ_LOOKS if N <= SEQ_CONTROL_MAX)


def seq_counts(st, k):
    """(h, n, exact P or NaN) of statistic k of a state, as the family step reads it"""
    s = st[k]
    if k[-2:] in st.get('_exact', {}): return s[1], s[2], (s[1] / s[2] if s[2] else np.nan)
    return s[1], s[2], np.nan


def seq_family_step(states, scope_of, caps=None):
    """every family (scope x statistic) of the run: decision of each statistic and the look its undecided statistics go to.
    Returns (decisions {(pair, k): 'rejected' | ...}, target {(pair, k): look index} for the statistics that draw next)"""
    fam = {}; dec = {}; target = {}; looks = list(C.SEQ_LOOKS); nfix = {}
    for key, st in states.items():
        for k in st:
            if not k.startswith('_'): fam.setdefault((scope_of[key], k), []).append(key)
        for kp in st.get('_fixed', {}):
            if kp.endswith('_P'): nfix[(scope_of[key], kp[:-2])] = nfix.get((scope_of[key], kp[:-2]), 0) + 1
    for (sc, k), keys in sorted(fam.items()):
        keys = [x for x in keys if states[x][k][2] > 0]         # a statistic no draw could give a value to has no P and is in no family
        if not keys: continue
        at = np.array([states[x]['_draws'].get(k[-2:], 0) if k[-2:] in states[x].get('_exact', {}) else C.SEQ_LOOKS[states[x]['_look'].get(SEQ_STREAM[k], 0)] for x in keys], float)
        cnt = [seq_counts(states[x], k) for x in keys]; h = np.array([c[0] for c in cnt], float); n = np.array([c[1] for c in cnt], float); ex = np.array([c[2] for c in cnt], float)
        # F8c (verifier V2, 2026-11-29): a statistic with P = 1 by construction ('_fixed': no shared label) IS a member of its BH family.
        # Leaving it out of m filtered the family on the outcome (under the PN null the pairs with a non-zero statistic have P below
        # their share pi, so BH on them alone rejected in half of the null families at pi = 0.1). It enters here with its exact P = 1
        # (lo = hi = 1, never rejected, never drawn), so m = every tested pair of the scope, as in the tail499 schedule (finish_table).
        # A statistic whose draws are all undefined (n = 0) has no P and stays out, as before.
        f = nfix.get((sc, k), 0); nk = len(keys); cp_ = [caps[x] for x in keys] if caps is not None else [float(looks[-1])] * nk
        d, lo, hi, nxt = C.seq_plan(np.r_[h, np.zeros(f)], np.r_[n, np.zeros(f)], np.r_[ex, np.ones(f)], m=nk + f, at=np.r_[at, np.full(f, float(looks[-1]))], cap=cp_ + [float(looks[-1])] * f)
        d = d[:nk]; lo = lo[:nk]; hi = hi[:nk]
        for x, v, nn in zip(keys, d, n):
            dec[(x, k)] = str(v)
            if v == 'undecided' and nxt is not None:
                li = looks.index(nxt)
                if caps is not None: li = min(li, looks.index(caps[x]))
                if states[x]['_look'].get(SEQ_STREAM[k], -1) < li: target[(x, k)] = li
    return dec, target


def _seq_job(job):
    """one work group of the sequential_ci schedule: [(a, b, scope, state or None, want {stream: look index})] at iteration it"""
    key, it, items = job; out = []; TM = {}; deadline = _G['opts'].get('deadline'); unf = []
    for a, b, sp, st, want, _ in items:
        # F8c: the wall-time deadline is checked INSIDE the group: before each pair and (seq_advance) before each numpy chunk of its
        # draws. A pair that is not finished keeps the state it came with (iteration 0: no row, no state) and is listed in
        # TM['_unfinished']; the parent keeps the finished pairs of such a group in memory and does NOT save the group, so a later
        # call draws the whole group again (same draws: blocks are seeded by pair, null and block).
        if deadline is not None and time.time() > deadline:
            unf.append([a, b]); out.append([a, b, None, st if it else None]); continue
        PA, PB = _G['P'][a], _G['P'][b]; row = None; tm = {}; st0 = copy.deepcopy(st) if (deadline is not None and st is not None) else None
        try: row, st = _seq_pair(PA, PB, a, b, sp, st, want, it, tm, deadline)
        except _BudgetStop:
            unf.append([a, b]); out.append([a, b, None, st0 if it else None]); continue
        for k, v in tm.items(): TM[k] = TM.get(k, 0) + v
        out.append([a, b, row, st])
    if unf: TM['_unfinished'] = unf
    return key, out, TM


def _seq_pair(PA, PB, a, b, sp, st, want, it, tm, deadline=None):
    """one pair of a work group of the sequential_ci schedule: (row or None, state)"""
    row = None
    if it == 0:
        o = _G['opts']; t = time.perf_counter(); obs = pair_indices(PA, PB); tm['observed'] = time.perf_counter() - t
        if obs is not None:
            row = dict(obs); row['fast_vs_mp02_differs'] = None
            if o.get('check_fast'):
                ref = T.pair_indices(PA, PB); row['fast_vs_mp02_differs'] = bool(any(not (ref[k] == obs[k] or (isinstance(ref[k], float) and np.isnan(ref[k]) and np.isnan(obs[k]))) for k in ref))
            o_ok, c_ok, why = applicability(PA, PB)
            row['screen_v1'] = bool(obs['nA'] >= 3 and obs['nB'] >= 3 and obs['FCS_p'] >= 0.2 and (obs['ROI_g'] >= 0.2 or obs['ASI'] >= 0.1))
            row['order_indices_tested'] = o_ok; row['composition_index_tested'] = c_ok; row['not_tested_reason'] = why
            if o_ok or c_ok: st = seq_new_state(obs, o_ok, c_ok, o.get('modes', MODES_DEFAULT)); want = {'CN': 0, 'CNtb': 0, 'PN': 0}
    if st is not None and want:
        t = time.perf_counter(); d0 = dict(st['_draws'])
        for li in sorted(set(want.values())): st = seq_advance(PA, PB, st, (a, b), li, _G['pools'][sp], {s: 1 for s, v in want.items() if v >= li}, deadline=deadline)
        tm['draw_seq'] = time.perf_counter() - t
        for mo in ('CN', 'PN'): tm['n_' + mo] = st['_draws'].get(mo, 0) - d0.get(mo, 0)
    return row, st


def run_seq(pairs, prepd, pools, workers=1, log=print, cp=None, opts=None, max_seconds=None):
    """the sequential_ci schedule for [(a, b, scope)] (see rec_common: MMCTest-type decisions). Iteration 0: observed indices and the
    first look of every testable pair. Then, until nothing is to draw: per family the decisions and the next look; the pairs holding an
    undecided statistic draw the blocks they lack (work groups, checkpoint unit = group of an iteration). Under a wall-time budget the
    groups whose statistics have the smallest P so far go first (tail P where a fit exists, else the empirical P: this ORDERS the work
    and decides nothing). Returns (rows, states, censored {pair: iteration}, timers) like run_rounds."""
    if cp is None:
        import rec01_profile as _P1
        cp = _P1._NoCheckpoint()
    t0 = time.time(); deadline = (t0 + max_seconds) if max_seconds else None
    scope_of = {(a, b): sp for a, b, sp in pairs}; cells = {(a, b): len(prepd[a]['labs']) * len(prepd[b]['labs']) for a, b, _ in pairs}
    rows = {}; states = {}; censored = {}; TM = {'groups': 0, 'checkpoint_io': 0.0, 'iterations': 0}; caps = {k: seq_pair_cap(v) for k, v in cells.items()}
    items = [(a, b, sp, None, None, 0) for a, b, sp in pairs]; it = 0; prio = {}
    while items:
        groups = _groups(it, items, cells); tr = time.time()
        if prio: groups.sort(key=lambda g: min(prio.get((x[0], x[1]), 1.0) for x in g[2]))
        log(f'token nulls (sequential_ci) iteration {it}: {len(items)} pairs in {len(groups)} work groups ...')
        part_done = set()
        def take(key, out, tm, save=True):
            """a returned group into rows / states; returns True when the group was cut by the deadline (F8c: it is then NOT saved)"""
            tm = dict(tm or {}); unf = set(tuple(x) for x in tm.pop('_unfinished', []))
            if unf:
                out = C.cp_value(out); part_done.update((a, b) for a, b, *_ in out if (a, b) not in unf)
            elif save:
                t = time.perf_counter(); out = C.cp_value(out); cp.save(key, out); TM['checkpoint_io'] += time.perf_counter() - t
            for a, b, row, st in out:
                if it == 0 and (a, b) not in unf: rows[(a, b)] = row
                if st is not None: states[(a, b)] = st
            for k, v in tm.items(): TM[k] = TM.get(k, 0) + v
            TM['groups'] += 1
            return bool(unf)
        for g in [g for g in groups if cp.done(g[0])]: take(g[0], cp.get(g[0]), None, save=False)
        rest = [g for g in groups if not cp.done(g[0])]; stopped = False; opts_d = dict(opts or {}, deadline=deadline)
        if workers <= 1 or len(rest) <= 1:
            if rest: _init(prepd, pools, opts_d)
            for g in rest:
                if deadline and time.time() > deadline: stopped = True; break
                if take(*_seq_job(g)): stopped = True; break
        else:
            from multiprocessing import Pool
            with Pool(min(workers, len(rest)), initializer=_init, initargs=(prepd, pools, opts_d)) as pool:
                for key, out, tm in pool.imap(_seq_job, rest, chunksize=1):
                    cut = take(key, out, tm)
                    if cut or (deadline and time.time() > deadline): stopped = True; pool.terminate(); break
        TM[f'seconds_iteration{it}'] = round(time.time() - tr, 2); TM['iterations'] = it + 1
        if stopped:
            done = set(part_done); [done.update((a, b) for a, b, *_ in cp.get(g[0])) for g in groups if cp.done(g[0])]
            TM['budget_overrun_seconds'] = round(max(0.0, time.time() - deadline), 2) if deadline else 0.0
            for a, b, *_ in items:
                if (a, b) not in done: censored[(a, b)] = it
            log(f'WALL-TIME BUDGET of {max_seconds:g} s reached in iteration {it}: {len(censored)} pairs not finished (budget_censored; their undecided statistics are UNRESOLVED; a later call resumes them)')
            break
        dec, target = seq_family_step(states, scope_of, caps)
        want = {}; prio = {}
        for (x, k), li in target.items():
            w = want.setdefault(x, {}); s = SEQ_STREAM[k]; w[s] = min(w.get(s, li), li)
            v = states[x][k]; tp = C.tail_p(v[0], v[6], v[2]) if v[2] else None; prio[x] = min(prio.get(x, 1.0), tp[0] if tp else (1 + v[1]) / (1 + v[2]))
        items = [(a, b, scope_of[(a, b)], states[(a, b)], w, 0) for (a, b), w in sorted(want.items())]; it += 1
        log(f'  decisions so far: ' + ', '.join(f'{k} {v}' for k, v in sorted(pd.Series(list(dec.values())).value_counts().items())) + f'; {len(items)} pairs draw further; {time.time() - t0:.0f}s')
    TM['seconds_total'] = round(time.time() - t0, 2)
    return rows, states, censored, TM


def seq_finish(O, by='scope', drop_by_construction=False):
    """the decision columns of the sequential_ci schedule, recomputed from the counts in the table (this is also what gate grec does):
    per family (scope x test) <test>_Plo, <test>_Phi (interval of the exact P at the family's error bound) and <test>_decision."""
    for s, m in TESTS:
        k = f'{s}_{m}'
        if k + '_n_draws' not in O.columns or k + '_h' not in O.columns: continue
        O[k + '_Plo'] = np.nan; O[k + '_Phi'] = np.nan; O[k + '_decision'] = ''
        for _, ix in O.groupby(by).groups.items():
            # F8c: the family = every statistic with counts AND every statistic with P = 1 by construction (exact P 1: lo = hi = 1).
            # `drop_by_construction` reproduces the family of 2026-11-29 night (those rows left out of m) for the regression test only.
            d = O.loc[ix]; bc = d[k + '_Phow'].astype(str).str.startswith('by_construction'); fam = (d[k + '_h'].notna() & ~bc) | (bc & (not drop_by_construction)); d = d[fam]; bc = bc[fam]
            if not len(d): continue
            ex = np.where(bc, 1.0, np.where(d[k + '_Phow'].astype(str).str.startswith('exact'), pd.to_numeric(d[k + '_P'], errors='coerce'), np.nan))
            lo, hi = C.seq_bounds(np.where(bc, 0.0, pd.to_numeric(d[k + '_h'], errors='coerce')), np.where(bc, 0.0, pd.to_numeric(d[k + '_n_draws'], errors='coerce')), ex, m=len(d))
            O.loc[d.index, k + '_Plo'] = lo; O.loc[d.index, k + '_Phi'] = hi; O.loc[d.index, k + '_decision'] = C.seq_classify(lo, hi)
        fx = O[k + '_Phow'].astype(str).str.startswith('by_construction')
        O.loc[fx, k + '_Plo'] = 1.0; O.loc[fx, k + '_Phi'] = 1.0; O.loc[fx, k + '_decision'] = 'not_rejected'
        # F8d: an UNDECIDED statistic gets NO q (empty): its point q could be <= 0.05 and a reader could filter on it. The point value
        # <test>_P stays (descriptive), so the q can be recomputed; rejected / not_rejected rows keep their descriptive q.
        if C.qname(k + '_P') in O.columns: O.loc[O[k + '_decision'] == 'undecided', C.qname(k + '_P')] = np.nan
    return O


def state_row(st):
    """the columns of one pair from its state: null mean / sd, excess, P (tail P where the draws did not resolve it), the empirical P,
    how the P was obtained, the smallest P this test could have returned (_Pfloor), draws, degenerate-null flag"""
    out = dict(st.get('_fixed', {}))
    for k, val in st.items():
        if k.startswith('_'): continue
        o, h, n, sm, sq, ne = val[:6]
        if n == 0: continue
        mean = sm / n; sd = max(0.0, sq / n - mean * mean) ** 0.5
        out[k + '_null_mean'] = mean; out[k + '_null_sd'] = sd; out[k + '_excess'] = o - mean
        if k[-2:] in st.get('_exact', {}):
            p = pe = h / n; how = f'exact(n_orders={st["_exact"][k[-2:]]})'; fl = 1.0 / n
            if st.get('_seq'): out[k + '_h'] = h; out[k + '_Ptail'] = np.nan
        elif st.get('_seq'):
            # sequential_ci: the P written is the empirical value (1 + h) / (1 + n); the decision comes from its interval (seq_finish),
            # the tail P is a reported column that no decision reads
            pe = (1 + h) / (1 + n); p = pe; fl = 1.0 / (1 + n); how = f'sequential_ci(draws={st["_draws"].get(k[-2:], n)})'
            tp = C.tail_p(o, val[6], n) if (len(val) > 6 and h < C.H_STOP) else None
            out[k + '_h'] = h; out[k + '_Ptail'] = tp[0] if tp is not None else np.nan
        else:
            pe = (1 + h) / (1 + n); p = pe; how = 'empirical'; fl = 1.0 / (1 + n)
            if C.TAIL_ON and h < C.H_STOP and len(val) > 6:               # not resolved by the draws: read the P from the fitted tail of the null (2026-11-29)
                tp = C.tail_p(o, val[6], n)
                if tp is not None: p, how, fl = tp[0], f'exp_tail(n_exc={tp[1]})', C.TAIL_FLOOR_FACTOR / (1 + n)
                else: how = 'empirical_unresolved'                        # fewer than H_STOP exceedances and no tail fit: the P is its floor at these draws
        out[k + '_P'] = p; out[k + '_Pemp'] = pe; out[k + '_Phow'] = how; out[k + '_Pfloor'] = fl; out[k + '_n_draws'] = n; out[k + '_null_degenerate'] = bool(ne == n)
    return out


def schedule_floor(cap, discrete=False):
    """the smallest P a test can return after `cap` Monte-Carlo draws: the tail floor when a tail fit is possible, else 1 / (1 + cap)"""
    return (C.TAIL_FLOOR_FACTOR if (C.TAIL_ON and cap >= C.TAIL_MIN_DRAWS and not discrete) else 1.0) / (1 + cap)


_G = {}


def _init(prepd, pools, opts=None):
    _G['P'] = prepd; _G['pools'] = pools; _G['opts'] = dict(opts or {})


def _first_job(a, b, sp, cap):
    """observed indices of one pair, its applicability and its first round of draws"""
    o = _G['opts']; PA, PB = _G['P'][a], _G['P'][b]; tm = {}
    t = time.perf_counter(); obs = pair_indices(PA, PB); tm['observed'] = time.perf_counter() - t
    if obs is None: return a, b, None, None, tm
    row = dict(obs); row['fast_vs_mp02_differs'] = None
    if o.get('check_fast'):
        t = time.perf_counter(); ref = T.pair_indices(PA, PB); tm['observed_mp02'] = time.perf_counter() - t
        row['fast_vs_mp02_differs'] = bool(any(not (ref[k] == obs[k] or (isinstance(ref[k], float) and np.isnan(ref[k]) and np.isnan(obs[k]))) for k in ref))
    o_ok, c_ok, why = applicability(PA, PB)
    row['screen_v1'] = bool(obs['nA'] >= 3 and obs['nB'] >= 3 and obs['FCS_p'] >= 0.2 and (obs['ROI_g'] >= 0.2 or obs['ASI'] >= 0.1))
    row['order_indices_tested'] = o_ok; row['composition_index_tested'] = c_ok; row['not_tested_reason'] = why
    st = None
    if o_ok or c_ok:
        st = new_state(obs, o_ok, c_ok, o.get('modes', MODES_DEFAULT))
        st = _draw(PA, PB, st, (a, b), 0, cap, _G['pools'][sp], None, tm)
    return a, b, row, st, tm


def _draw(PA, PB, st, key, ri, cap, pool, need, tm):
    o = _G['opts']; adv = KERNELS[o.get('kernel', 'batch')]
    for mode in o.get('modes', MODES_DEFAULT):
        t = time.perf_counter(); n0 = st['_draws'].get(mode, 0)
        st = adv(PA, PB, st, key, ri, cap, pool, need, modes=(mode,))
        tm['draw_' + mode] = tm.get('draw_' + mode, 0.0) + time.perf_counter() - t; tm['n_' + mode] = tm.get('n_' + mode, 0) + st['_draws'].get(mode, 0) - n0
    return st


def _group_job(job):
    """one work group: [(a, b, scope, state or None, need)] in round ri at the caps given. Returns (key, [[a, b, row, state]], timers)"""
    key, ri, items = job; out = []; TM = {}
    for a, b, sp, st, need, cap in items:
        if ri == 0: a, b, row, st, tm = _first_job(a, b, sp, cap)
        else:
            tm = {}; row = None; st = _draw(_G['P'][a], _G['P'][b], st, (a, b), ri, cap, _G['pools'][sp], need, tm)
        for k, v in tm.items(): TM[k] = TM.get(k, 0) + v
        out.append([a, b, row, st])
    return key, out, TM


def pair_round_key(ri, a, b, n=1):
    """checkpoint unit of the token nulls: one work group of one round, named by its first pair and its size (a group of 1 = one pair)"""
    return f'r{ri}|{a}|{b}|n{n}'


def _groups(ri, items, cells):
    """deterministic split of the work of a round: pairs sorted by cost, at most GROUP_PAIRS pairs / GROUP_CELLS DP cells per group and
    at least 64 groups when there are that many pairs (a small run keeps one pair per unit)"""
    items = sorted(items, key=lambda x: (-cells[(x[0], x[1])], x[0], x[1]))
    lim = max(1, min(GROUP_PAIRS, len(items) // 64)); out = []; cur = []; cc = 0
    for it in items:
        c = cells[(it[0], it[1])]
        if cur and (len(cur) >= lim or cc + c > GROUP_CELLS): out.append(cur); cur = []; cc = 0
        cur.append(it); cc += c
    if cur: out.append(cur)
    return [(pair_round_key(ri, g[0][0], g[0][1], len(g)), ri, g) for g in out]


def run_rounds(pairs, prepd, pools, workers=1, rounds=C.ROUNDS, log=print, cp=None, opts=None, max_seconds=None):
    """pairs: [(a, b, scope)]. Round 0: observed indices + draws to rounds[0]; later rounds: draws to rounds[r] for the pairs that BH
    per family (scope x test) sends on. Each finished work group is saved at once in the checkpoint cp (parent process); a resumed run
    takes the saved groups of every round, so it resumes INSIDE the round where it stopped. The draws of a pair in a round depend only
    on (pair, null, round) and on its state after the previous round, so neither the order of work nor the grouping changes a value.
    max_seconds (RC3): no new group is taken after this wall time; unfinished pairs are returned in `censored` with the state they have.
    Returns (rows {pair: observed row}, states {pair: state}, censored {pair: round}, timers)."""
    if cp is None:
        import rec01_profile as _P1
        cp = _P1._NoCheckpoint()
    t0 = time.time(); deadline = (t0 + max_seconds) if max_seconds else None
    scope_of = {(a, b): sp for a, b, sp in pairs}
    cells = {(a, b): len(prepd[a]['labs']) * len(prepd[b]['labs']) for a, b, _ in pairs}
    own_cap = {k: (rounds[-1] if cells[k] <= BIG_CELLS else min(rounds[-1], BIG_CAP)) for k in cells}         # stated cap per pair (cost rule)
    rows = {}; states = {}; censored = {}; TM = {'groups': 0, 'checkpoint_io': 0.0}
    todo = {k: None for k in cells}
    for ri, cap in enumerate(rounds):
        items = [(a, b, scope_of[(a, b)], states.get((a, b)), need, min(cap, own_cap[(a, b)])) for (a, b), need in todo.items()]
        groups = _groups(ri, items, cells); tr = time.time()
        log(f'token nulls round {ri + 1}: {len(items)} pairs to {cap} draws in {len(groups)} work groups ...')
        def take(key, out, tm, save=True):
            if save:
                t = time.perf_counter(); out = C.cp_value(out); cp.save(key, out); TM['checkpoint_io'] += time.perf_counter() - t
            for a, b, row, st in out:
                if ri == 0: rows[(a, b)] = row
                if st is not None: states[(a, b)] = st
            for k, v in (tm or {}).items(): TM[k] = TM.get(k, 0) + v
            TM['groups'] += 1
        saved = [g for g in groups if cp.done(g[0])]
        for g in saved: take(g[0], cp.get(g[0]), None, save=False)
        rest = [g for g in groups if not cp.done(g[0])]
        if saved: log(f'checkpoint: round {ri + 1}: {len(saved)} work groups already saved, {len(rest)} to draw')
        stopped = False
        if workers <= 1 or len(rest) <= 1:
            if rest: _init(prepd, pools, opts)
            for g in rest:
                if deadline and time.time() > deadline: stopped = True; break
                take(*_group_job(g))
        else:
            from multiprocessing import Pool
            with Pool(min(workers, len(rest)), initializer=_init, initargs=(prepd, pools, opts)) as pool:
                for key, out, tm in pool.imap_unordered(_group_job, rest, chunksize=1):
                    take(key, out, tm)
                    if deadline and time.time() > deadline: stopped = True; pool.terminate(); break
        TM[f'seconds_round{ri + 1}'] = round(time.time() - tr, 2)
        log(f'token nulls round {ri + 1} done, {time.time() - t0:.0f}s')
        if stopped:
            done = set(); [done.update((a, b) for a, b, *_ in cp.get(g[0])) for g in groups if cp.done(g[0])]
            for a, b, *_ in items:
                if (a, b) not in done: censored[(a, b)] = ri
            log(f'WALL-TIME BUDGET of {max_seconds:g} s reached in round {ri + 1}: {len(censored)} pairs not finished in this round (flagged budget_censored; a later call without the budget resumes them)')
            break
        if ri + 1 == len(rounds): break
        # who continues: per family (scope x statistic): not rejected, not resolved (or enumerated), below its cap, and able to be rejected at its cap
        more = {}; fam = {}
        for key, st in states.items():
            for k, s in st.items():
                if not k.startswith('_'): fam.setdefault((scope_of[key], k), []).append((key, s))
        for (sc, k), lst in fam.items():
            ex = [k[-2:] in states[key].get('_exact', {}) for key, _ in lst]
            P = [(s[1] / s[2] if e else (1 + s[1]) / (1 + s[2])) if s[2] else np.nan for (_, s), e in zip(lst, ex)]
            caps = np.array([own_cap[key] for key, _ in lst])
            nm = C.needs_more(P, [s[1] >= C.H_STOP or e for (_, s), e in zip(lst, ex)], [states[key]['_draws'].get(k[-2:], 0) for key, _ in lst], np.minimum(caps, rounds[ri + 1]),
                              final_floor=(C.TAIL_FLOOR_FACTOR if C.TAIL_ON else 1.0) / (1 + caps))
            for (key, _), f in zip(lst, nm):
                if f: more.setdefault(key, set()).add(k)
        todo = dict(sorted(more.items()))
        if not todo: break
    TM['seconds_total'] = round(time.time() - t0, 2)
    return rows, states, censored, TM


def finish_table(O, by='scope'):
    """BH q per family with the right names; evidence columns are added by rec05"""
    for s, m in TESTS:
        pc = f'{s}_{m}_P'
        if pc in O.columns: O[C.qname(pc)] = C.bh_by(O, pc, by)
    return O


def genome_pools(tok, loci):
    pools = {}
    for sp in sorted(set(loci.species)):
        cnt = {}
        for l in loci.index[loci.species == sp]:
            for t in tok.get(l, []): cnt[t[0]] = cnt.get(t[0], 0) + 1
        if not cnt: continue
        labs = list(cnt); p = np.array([cnt[x] for x in labs], float); pools[sp] = (labs, p / p.sum())
    return pools


def between(tok, loci, ids, workers=1, rounds=None, check_fast=False, log=print, cp=None, modes=MODES_DEFAULT, kernel='batch', max_seconds=None,
            cross=(), label_map=None, schedule=None):
    """all pairs of the given loci inside each genome (scope = genome).
    cross (RC4 phase C): [(genome X, genome Y)]: every pair of one locus of X and one of Y is a scope 'X+Y' of its own (own BH families).
    Token labels are then read through label_map {local label: joint id} (the cross-species crosswalk); a label without a joint id
    keeps a genome-specific name, so it can never match across genomes. Without label_map no cross scope is run.
    check_fast (RC9 a): recompute every observed pair with the unchanged mp02 code and count the pairs that differ (off in production,
    on in the tests). Returns (table, timing dict)."""
    t0 = time.time(); used = {l: tok[l][:T.CAP] for l in ids if l in tok and len(tok[l])}
    total = {l: len(tok[l]) for l in used}
    prepd = {l: T.prep(used[l]) for l in used}
    pools = genome_pools(tok, loci); sp_of = loci.species.to_dict(); cls = loci.arch_class.to_dict() if 'arch_class' in loci.columns else {}
    pairs = []; ident = {}
    for sp in sorted(set(sp_of[l] for l in ids)):
        sid = [l for l in ids if sp_of[l] == sp and l in prepd]
        for a, b in itertools.combinations(sid, 2): pairs.append((a, b, sp)); ident[(a, b)] = (a, b)
    for X, Y in (cross if label_map else ()):
        sc = f'{X}+{Y}'; cnt = {}
        for g in (X, Y):
            for l in [l for l in ids if sp_of[l] == g and l in used]:
                k = f'{l}@{sc}'; mt = [[label_map.get(t[0], f'{g}:{t[0]}')] + list(t[1:]) for t in used[l]]; prepd[k] = T.prep(mt)
                for t in mt: cnt[t[0]] = cnt.get(t[0], 0) + 1
        labs = list(cnt); p = np.array([cnt[x] for x in labs], float); pools[sc] = (labs, p / p.sum())
        for a in [l for l in ids if sp_of[l] == X and l in used]:
            for b in [l for l in ids if sp_of[l] == Y and l in used]: pairs.append((f'{a}@{sc}', f'{b}@{sc}', sc)); ident[(f'{a}@{sc}', f'{b}@{sc}')] = (a, b)
    # schedule (2026-11-29 night): 'sequential_ci' unless rounds are given or another schedule is named ('tail499' = rounds 99 / 499 + tail P)
    schedule = schedule or ('rounds' if rounds is not None else C.MC_SCHEDULE); seq = schedule == 'sequential_ci'
    opts = dict(check_fast=bool(check_fast), modes=tuple(modes), kernel=kernel)
    # F8c: the schedule that made the P of a row is written IN the row (column mc_schedule): 'sequential_ci', or 'rounds(...)' with
    # '+tail' when an unresolved P of that schedule is replaced by the fitted tail P (tail499 = 'rounds(99,499)+tail': a NON-DEFAULT
    # mode; rec05 never lets a family holding a tail P go above SUPPORTED_PROVISIONAL)
    sched_label = 'sequential_ci' if seq else ('rounds(' + ','.join(map(str, rounds or C.ROUNDS)) + ')' + ('+tail' if C.TAIL_ON else ''))
    if seq: rws, states, censored, TM = run_seq(pairs, prepd, pools, workers=workers, log=log, cp=cp, opts=opts, max_seconds=max_seconds)
    else: rws, states, censored, TM = run_rounds(pairs, prepd, pools, workers=workers, rounds=rounds or C.ROUNDS, log=log, cp=cp, opts=opts, max_seconds=max_seconds)
    rows = []; mism = 0; ntest = 0
    for ka, kb, sp in pairs:
        a, b = ident[(ka, kb)]; row = rws.get((ka, kb)); st = states.get((ka, kb))
        base = dict(A=a, B=b, scope=sp, class_A=cls.get(a, ''), class_B=cls.get(b, ''))
        trunc = dict(nA_total=total[a], nB_total=total[b], tokens_truncated=bool(total[a] > T.CAP or total[b] > T.CAP))
        if row is None:
            if (ka, kb) in censored: rows.append(dict(base, **trunc, order_indices_tested=False, composition_index_tested=False, not_tested_reason='wall-time budget reached before this pair (RC3)', budget_censored=True, mc_schedule=sched_label))
            continue
        row = dict(row); d = row.pop('fast_vs_mp02_differs', None); mism += bool(d)
        r = dict(base, **row, **trunc, budget_censored=bool((ka, kb) in censored), mc_schedule=sched_label)
        if st is not None: r.update(state_row(st)); ntest += 1
        if seq: r['seq_pair_max_draws'] = seq_pair_cap(len(prepd[ka]['labs']) * len(prepd[kb]['labs']))
        rows.append(r)
    O = finish_table(pd.DataFrame(rows))
    if seq and len(O): O = seq_finish(O)
    timing = dict(pairs=len(rows), pairs_tested=ntest, seconds_observed_fast=round(TM.get('observed', 0.0), 2), seconds_observed_mp02=round(TM.get('observed_mp02', 0.0), 2),
                  fast_vs_mp02_mismatch=int(mism) if check_fast else -1, fast_vs_mp02_checked=bool(check_fast),
                  seconds_nulls=round(sum(v for k, v in TM.items() if k.startswith('draw_')), 1), draws_total=int(sum(sum(st['_draws'].values()) for st in states.values())), seconds_total=round(time.time() - t0, 1),
                  kernel='arrays' if seq else kernel, schedule=schedule, seq_looks=','.join(map(str, C.SEQ_LOOKS)) if seq else '', seq_error=C.SEQ_EPS if seq else '', null_models=','.join(m for m in modes if not (seq and m == 'SN')), workers=workers, work_groups=TM.get('groups', 0), seconds_checkpoint_io=round(TM.get('checkpoint_io', 0.0), 2),
                  pairs_budget_censored=len(censored), max_seconds=max_seconds or '', mc_schedule=sched_label,
                  budget_overrun_seconds=TM.get('budget_overrun_seconds', 0.0) if max_seconds else '', budget_margin_seconds=(SEQ_BUDGET_MARGIN_S if seq else 'not stated for this schedule (deadline checked when a work group returns)') if max_seconds else '', dp_cells_observed=int(sum(len(prepd[a]['labs']) * len(prepd[b]['labs']) for a, b, _ in pairs)),
                  loci_truncated=int(sum(v > T.CAP for v in total.values())), token_cap=T.CAP,
                  **{k: (round(v, 2) if isinstance(v, float) else v) for k, v in TM.items() if k.startswith(('draw_', 'n_', 'seconds_round', 'seconds_iteration', 'iterations'))})
    log(f'token indices: {len(rows)} pairs, {ntest} with a test, {timing["draws_total"]} null draws; cpu seconds: observed {timing["seconds_observed_fast"]}, nulls {timing["seconds_nulls"]}; wall {timing["seconds_total"]} s; '
        f'loci cut to {T.CAP} components: {timing["loci_truncated"]}' + (f'; mp02 check: pairs that differ {mism}' if check_fast else '; mp02 check off'))
    return O, timing


# ------------------------------------------------------------------------------------------------ planted pairs (controls)
CTRL = {  # truth per index: FCS_w ROI_g ROI_l ASI DSI OSI      ('.' = not defined, not scored)
    'NEG-unrelated-pair':              dict(FCS_w='-', ROI_g='-', ROI_l='-', ASI='-', DSI='-', OSI='-'),
    'POS-composition-only':            dict(FCS_w='+', ROI_g='-', ROI_l='-', ASI='-', DSI='-', OSI='-'),
    'POS-order-same-spacing':          dict(FCS_w='+', ROI_g='+', ROI_l='+', ASI='+', DSI='+', OSI='+'),
    'POS-order-new-spacing-and-strand': dict(FCS_w='.', ROI_g='+', ROI_l='+', ASI='+', DSI='.', OSI='-'),
    'POS-shared-block':                dict(FCS_w='.', ROI_g='.', ROI_l='+', ASI='+', DSI='.', OSI='.'),
    # RC5 (2026-11-29): B = A with about a fifth of its components missing (at least one): the order of what is left is kept
    'POS-order-missing-components':    dict(FCS_w='.', ROI_g='+', ROI_l='.', ASI='.', DSI='.', OSI='.'),
}
# RC4 phase C: planted pairs of two GENOMES. Labels are genome-specific names; a crosswalk gives a joint id to a share of them
# ('noise' of these cells = the share of labels WITHOUT a joint id). A label without a joint id can never match across genomes.
CTRL_CROSS = {
    'POS-cross-order':        dict(FCS_w='+', ROI_g='+', ROI_l='+', ASI='+', DSI='.', OSI='.'),     # same order in both genomes, labels joined through the crosswalk
    'NEG-cross-unrelated':    dict(FCS_w='-', ROI_g='-', ROI_l='-', ASI='-', DSI='-', OSI='-'),     # unrelated loci, complete crosswalk
    'NEG-cross-no-crosswalk': dict(FCS_w='-', ROI_g='-', ROI_l='-', ASI='-', DSI='-', OSI='-'),     # same order, but no label has a joint id: nothing may be called
}
CTRL_SIZES = (3, 4, 5, 6, 8, 10, 12, 30, 100)      # RC5: components per planted locus (was 6, 12, 30); PROPOSAL for the cells above 12
CTRL_SIZES_V1 = (6, 12, 30)


def _tok_list(labels, strands, bps):
    out = []; pos = 0
    for l, s, w in zip(labels, strands, bps):
        if out and out[-1][0] == l and out[-1][1] == s: out[-1][2] += int(w); out[-1][4] = pos + int(w); out[-1][5] += 1
        else: out.append([l, int(s), int(w), pos, pos + int(w), 1])
        pos += int(w)
    return out


def _random_locus(n, pool, rng, vocab=4):
    labs = list(rng.choice(pool[0], size=min(vocab, len(pool[0])), replace=False, p=pool[1]))
    seq = [labs[int(rng.integers(0, len(labs)))]]
    while len(seq) < n:
        x = labs[int(rng.integers(0, len(labs)))]
        if x != seq[-1]: seq.append(x)
    return seq, list(rng.choice([1, -1], size=n, p=[0.7, 0.3])), list(np.exp(rng.normal(6.5, 1.0, size=n)).astype(int) + 20)


def planted_cross_pair(kind, n, unmapped, pool, rng):
    """a pair of loci of two genomes X and Y read through a crosswalk (see CTRL_CROSS); `unmapped` = share of pool labels without a joint id"""
    base = 'NEG-unrelated-pair' if kind == 'NEG-cross-unrelated' else 'POS-order-new-spacing-and-strand'
    PA, PB = planted_pair(base, n, 0.1 if base.startswith('POS') else 0.0, pool, rng)
    labs = [str(x) for x in pool[0]]; share = 1.0 if kind == 'NEG-cross-no-crosswalk' else unmapped
    drop = set(rng.choice(labs, size=int(round(share * len(labs))), replace=False).tolist()) if share > 0 else set()
    def rd(P, g): return dict(P, labs=[(f'{g}:{l}' if str(l) in drop else f'J:{l}') for l in P['labs']])
    return rd(PA, 'X'), rd(PB, 'Y')


def planted_pair(kind, n, noise, pool, rng):
    if kind in CTRL_CROSS: return planted_cross_pair(kind, n, noise, pool, rng)
    la, sa, wa = _random_locus(n, pool, rng)
    if kind == 'NEG-unrelated-pair':
        lb, sb, wb = _random_locus(n, pool, rng)
    elif kind == 'POS-composition-only':
        o = rng.permutation(n); lb = [la[i] for i in o]; sb = [sa[i] for i in o]; wb = [wa[i] for i in o]
    else:
        lb, sb, wb = list(la), list(sa), list(wa)
        for i in range(n):                                   # noise: a share of B's components replaced by pool labels
            if rng.random() < noise: lb[i] = str(rng.choice(pool[0], p=pool[1]))
        if kind == 'POS-order-new-spacing-and-strand':
            wb = list(np.exp(rng.normal(6.5, 1.0, size=n)).astype(int) + 20); sb = list(rng.choice([1, -1], size=n))
        if kind == 'POS-shared-block':
            k = max(3, int(round(0.4 * n))); s0 = int(rng.integers(0, n - k + 1))
            ub, us, uw = _random_locus(n, pool, rng); p0 = int(rng.integers(0, n - k + 1))
            ub[p0:p0 + k] = lb[s0:s0 + k]; us[p0:p0 + k] = sb[s0:s0 + k]; uw[p0:p0 + k] = wb[s0:s0 + k]; lb, sb, wb = ub, us, uw
        if kind == 'POS-order-missing-components':
            drop = set(rng.choice(n, size=max(1, int(round(0.2 * n))), replace=False).tolist())
            lb = [x for i, x in enumerate(lb) if i not in drop]; sb = [x for i, x in enumerate(sb) if i not in drop]; wb = [x for i, x in enumerate(wb) if i not in drop]
    return T.prep(_tok_list(la, sa, wa)), T.prep(_tok_list(lb, sb, wb))


def _ctl_job(job):
    kind, n, noise, rep, cap = job
    # F8d: the planted pairs run under the SAME wall-time deadline as the null draws (opts['deadline']). A planted pair that is not
    # started, or is cut between two numpy chunks, returns a row with not_finished = True and no P; the parent does not save it, so a
    # later call draws it; the index x size group that holds them is PROVISIONAL unless a finished cell already fails (rec_common.validate_tested), never passing.
    o = _G.get('opts', {}); deadline = o.get('deadline'); cut = dict(control=kind, n_components=n, noise=noise, rep=rep, not_finished=True)
    if deadline is not None and time.time() > deadline: return cut
    pool = _G['pools']['ctl']; key = ('tokctl', kind, n, noise, rep); rng = C.rng_for(*key); adv = KERNELS[_G.get('opts', {}).get('kernel', 'batch')]
    PA, PB = planted_pair(kind, n, noise, pool, rng)
    obs = pair_indices(PA, PB); o_ok, c_ok, why = applicability(PA, PB)
    if o.get('schedule') == 'sequential_ci':
        # the planted pair is read as ONE MORE test of a family of ctl_m statistics at the P that test needs (ctl_thr): rejected when
        # the upper bound of its interval is <= that P, not rejected when the lower bound is above it, else undecided at its last look
        st = seq_new_state(obs, o_ok, c_ok, ('CN', 'PN')) if (o_ok or c_ok) else {}
        thr = o.get('ctl_thr') or {}; M = int(o.get('ctl_m') or 0) + 1; ext = {}; und = None
        for li, N in enumerate(C.SEQ_LOOKS):
            if not st or N > cap: break
            try: st = seq_advance(PA, PB, st, key, li, pool, {'CN': 1, 'CNtb': 1, 'PN': 1} if und is None else {SEQ_STREAM[k]: 1 for k in und}, deadline=deadline)
            except _BudgetStop: return cut
            und = []
            for k in CTRL_TEST.values():
                if k not in st or st[k][2] == 0: continue
                h, n_, ex = seq_counts(st, k); lo, hi = C.seq_bounds([h], [n_], [ex], m=M); t = min(C.ALPHA, thr.get(k, C.ALPHA))
                ext[k + '_Plo'] = float(lo[0]); ext[k + '_Phi'] = float(hi[0]); ext[k + '_decision'] = 'rejected' if hi[0] <= t else ('not_rejected' if lo[0] > t else 'undecided')
                if ext[k + '_decision'] == 'undecided': und.append(k)
            if not und: break
        r = dict(control=kind, n_components=n, noise=noise, rep=rep, order_indices_tested=o_ok, composition_index_tested=c_ok, **{k: obs[k] for k in ('FCS_w', 'FCS_p', 'ROI_g', 'ROI_l', 'ASI', 'DSI', 'OSI', 'nA', 'nB')})
        r.update(state_row(st) if st else {}); r.update(ext); r['not_finished'] = False; return r
    st = new_state(obs, o_ok, c_ok, ('CN', 'PN')) if (o_ok or c_ok) else {}
    for ri, c in enumerate(C.ROUNDS):                         # a control has no BH family: every unresolved P is refined up to the cap
        if not st or c > cap: break
        if deadline is not None and time.time() > deadline: return cut           # rounds schedules: checked between two rounds (at most 499 draws of one pair)
        need = None if ri == 0 else {k for k, s in st.items() if not k.startswith('_') and s[1] < C.H_STOP and k in CTRL_TEST.values()}
        if ri and not need: break
        st = adv(PA, PB, st, key, ri, c, pool, need, modes=('CN', 'PN'))       # the controls score the CN and PN tests (CTRL_TEST); SN is not drawn
    r = dict(control=kind, n_components=n, noise=noise, rep=rep, order_indices_tested=o_ok, composition_index_tested=c_ok, **{k: obs[k] for k in ('FCS_w', 'FCS_p', 'ROI_g', 'ROI_l', 'ASI', 'DSI', 'OSI', 'nA', 'nB')})
    r.update(state_row(st) if st else {}); r['not_finished'] = False; return r


def ctl_key(job): return '|'.join(map(str, job))          # (kind, n, noise, rep, cap): the planted pair and its cap


def _ctl_keyed(job): return ctl_key(job), _ctl_job(job)


def controls(pool, n_cell=16, cap=999, workers=1, sizes=CTRL_SIZES, log=print, cp=None, kernel='batch', cross=False, schedule=None, p_thr=None, m_family=0, deadline=None):
    """planted pairs; with a checkpoint cp each finished pair is saved at once (parent process) and saved pairs are not drawn again.
    deadline (F8d, a time.time() value): planted pairs not finished by then come back with not_finished = True (not saved: a later call
    draws them); the overrun is bounded like the null draws (one numpy chunk per worker, SEQ_BUDGET_MARGIN_S)."""
    if cp is None:
        import rec01_profile as _P1
        cp = _P1._NoCheckpoint()
    if cross: alljobs = [(kind, n, un, rep, cap) for kind in CTRL_CROSS for n in sizes for un in ((0.0, 0.3) if kind == 'POS-cross-order' else (0.0,)) for rep in range(n_cell)]
    else: alljobs = [(kind, n, noise, rep, cap) for kind in CTRL for n in sizes for noise in ((0.0,) if kind in ('NEG-unrelated-pair', 'POS-composition-only', 'POS-order-missing-components') else (0.0, 0.3)) for rep in range(n_cell)]
    schedule = schedule or C.MC_SCHEDULE; opts = dict(kernel=kernel, schedule=schedule, ctl_thr=dict(p_thr or {}), ctl_m=int(m_family), deadline=deadline); cutrows = {}
    def keep(k, r):
        if r.get('not_finished'): cutrows[k] = r
        else: cp.save(k, C.cp_value(r))
    if schedule == 'sequential_ci': cap = seq_control_cap(min([C.ALPHA] + list((p_thr or {}).values())), int(m_family))
    alljobs = [j[:4] + (cap,) for j in alljobs]
    jobs = [j for j in alljobs if not cp.done(ctl_key(j))]
    if len(jobs) < len(alljobs): log(f'checkpoint: {len(alljobs) - len(jobs)} of {len(alljobs)} planted pairs already saved, {len(jobs)} to draw')
    t0 = time.time()
    if workers <= 1 or len(jobs) <= 1:
        if jobs: _init({}, {'ctl': pool}, opts)
        for j in jobs: keep(ctl_key(j), _ctl_job(j))
    else:
        from multiprocessing import Pool
        with Pool(workers, initializer=_init, initargs=({}, {'ctl': pool}, opts)) as p:
            for k, r in p.imap_unordered(_ctl_keyed, jobs, chunksize=4): keep(k, r)
    rows = [cutrows[ctl_key(j)] if ctl_key(j) in cutrows else cp.get(ctl_key(j)) for j in alljobs]
    log(f'token controls: {len(rows)} planted pairs, {time.time() - t0:.0f}s' + (f'; {len(cutrows)} NOT FINISHED within the wall-time budget (the index x size group that holds them is PROVISIONAL unless a finished cell already fails; a later call draws them)' if cutrows else ''))
    return pd.DataFrame(rows).sort_values(['control', 'n_components', 'noise', 'rep']).reset_index(drop=True)


CTRL_TEST = {'FCS_w': 'FCS_w_PN', 'ROI_g': 'ROI_g_CN', 'ROI_l': 'ROI_l_CN', 'ASI': 'ASI_CN', 'DSI': 'DSI_CN', 'OSI': 'OSI_CN'}


def control_power(D, p_thr):
    """power / false-positive rate per cell and index at the per-test P threshold the run applied (p_thr: {test: P}; default 0.05).
    F8c: n_tested = planted pairs whose index could be tested; rate_tested = called / n_tested is the rate of a NEG- cell (a planted
    negative that could not be tested is not a 'not called'); rate = called / n (all planted) is kept as the recovery of a POS- cell
    and as the old column. control_validation reads the NEG- cells through rec_common.validate_tested.
    Reading of the planted pairs (2026-11-29): the SAME P as the loci (<test>_P: the tail P where the draws did not resolve it, the
    exact P where the orders were enumerated) at the SAME threshold (the P one more test needs under BH in the strictest family of
    the run). Beside it: p_floor_median (the smallest P the test could return in this cell), n_floor_above_threshold (planted pairs
    that could not be called whatever their order: discrete null without a tail fit, or too few orders), how the P was obtained, and
    rate_empirical (the reading with the empirical P only, i.e. without the tail)."""
    rows = []
    for (kind, n, noise), g in D.groupby(['control', 'n_components', 'noise']):
        for ix, test in CTRL_TEST.items():
            t = (CTRL.get(kind) or CTRL_CROSS[kind])[ix]; thr = min(C.ALPHA, p_thr.get(test, C.ALPHA))
            def col(sfx, default=np.nan): return g[test + sfx] if test + sfx in g else pd.Series(default, index=g.index)
            pc = pd.to_numeric(col('_P'), errors='coerce'); ex = pd.to_numeric(col('_excess'), errors='coerce'); pe = pd.to_numeric(col('_Pemp'), errors='coerce'); fl = pd.to_numeric(col('_Pfloor'), errors='coerce'); how = col('_Phow', '').fillna('').astype(str)
            dc = col('_decision', '').fillna('').astype(str); seq = bool((dc != '').any())
            called = ((dc == 'rejected') if seq else (pc <= thr)) & (ex > 0)       # sequential_ci: the certified decision of the planted pair at this threshold
            # F8d: ONE definition of tested (rec_common.stat_tested, the one of rec05.pair_evidence): a P and a null that is not degenerate.
            # n_testable keeps the count of before (any P); planted pairs cut by the budget are counted in n_not_finished and are not tested.
            nfin = g['not_finished'].map(C._truthy) if 'not_finished' in g else pd.Series(False, index=g.index)
            tested = C.stat_tested(pc, col('_null_degenerate', False)) & ~nfin; called = called & tested; nt = int(tested.sum())
            rows.append(dict(control=kind, n_components=n, noise=noise, index=ix, test=test, truth={'+': 'POS', '-': 'NEG', '.': 'not defined'}[t], n=len(g), n_testable=int(pc.notna().sum()), n_tested=nt, n_not_finished=int(nfin.sum()),
                             n_by_construction=int((how.str.startswith('by_construction') & tested).sum()),      # F8e: tested pairs with P = 1 by construction (they can never be called: a NEG- cell made only of them passes trivially)
                             p_threshold=thr, called=int(called.sum()), rate=round(float(called.mean()), 3), rate_tested=round(float(called.sum()) / nt, 3) if nt else np.nan, rate_at_0p05=round(float(((pc <= 0.05) & (ex > 0)).mean()), 3),
                             rate_empirical=round(float(((pe <= thr) & (ex > 0)).mean()), 3), p_floor_median=float(fl.median()) if fl.notna().any() else np.nan,
                             n_floor_above_threshold=int((fl > thr).sum()), n_tail_fit=int(how.str.startswith('exp_tail').sum()), n_exact=int(how.str.startswith('exact').sum()),
                             n_empirical_unresolved=int((how == 'empirical_unresolved').sum()), n_undecided=int((dc == 'undecided').sum()),
                             reading={'+': 'sensitivity (power)', '-': 'false-positive rate', '.': 'characterisation only'}[t]))
    return pd.DataFrame(rows)


def control_validation(PW):
    """method validation per index AND size cell (RC5: no pooled value over sizes): every POS cell of that size (control x noise)
    recovered at >= MIN_POWER and every NEG control type of that size at <= MAX_FALSE (evidence_status.validate_frame)."""
    rows = []
    for ix, test in CTRL_TEST.items():
        for n in sorted(set(PW.n_components)):
            d = PW[(PW['index'] == ix) & (PW.n_components == n)]; pos = d[d.truth == 'POS']; neg = d[d.truth == 'NEG']
            V = C.validate_tested(pos, neg, 'called', ('control', 'n_components', 'noise')); mv = V['validation']      # per-cell rule (author, 2026-11-29); F8c: NEG- cells as called / tested, too few tested = PROVISIONAL
            w = pos.assign(r=pos.called / pos.n).sort_values('r').head(1)
            lim = ''
            if len(pos) and (pos.n_floor_above_threshold > 0).any(): lim = f'P floor above the threshold {pos.p_threshold.iloc[0]:.3g} in {int(pos.n_floor_above_threshold.sum())} of {int(pos.n.sum())} planted pairs (floor median {pos.p_floor_median.median():.3g})'
            rows.append(dict(index=ix, n_components=n, test=test, null=NULL_NAME[test[-2:]], pos_n=int(pos.n.sum()), pos_called=int(pos.called.sum()), neg_n=int(neg.n.sum()), neg_called=int(neg.called.sum()),
                             neg_tested=V['neg_tested'], neg_cells_too_few_tested='; '.join(V['too_few']), n_not_finished=V['not_finished'],
                             neg_by_construction=int(neg.n_by_construction.sum()) if 'n_by_construction' in neg else 0,
                             neg_cells_only_by_construction=int(((neg.n_by_construction == neg.n_tested) & (neg.n_tested > 0)).sum()) if 'n_by_construction' in neg else 0,
                             sensitivity=round(pos.called.sum() / max(1, pos.n.sum()), 3), false_positive_rate=round(neg.called.sum() / V['neg_tested'], 3) if V['neg_tested'] else np.nan,
                             weakest_pos_cell='' if not len(w) else f'{w.control.iloc[0]} n={w.n_components.iloc[0]} noise={w.noise.iloc[0]}: {w.r.iloc[0]:.2f}', method_validation=mv,
                             failing_cells='; '.join(V['failing']) if (mv == 'FAILED_VALIDATION' or V['too_few'] or V['not_finished']) else '', resolution_limit=lim,
                             stated_range=f'planted pairs of {n} components, noise 0-0.3, read at P <= {d.p_threshold.iloc[0]:.3g}' if len(d) else ''))
    return pd.DataFrame(rows)


def control_cap(need, rounds=C.ROUNDS):
    """the round of the schedule at which a planted pair can reach the P it needs (tail floor from TAIL_MIN_DRAWS draws on)"""
    return next((c for c in rounds if schedule_floor(c) <= need), rounds[-1])


def size_cell(n, sizes=None):
    """the planted size cell of an object with n components (nearest on the log scale); None outside 3 .. 2.5 x the largest cell"""
    sizes = sizes or CTRL_SIZES
    if n < min(sizes) or n > 2.5 * max(sizes): return None
    return min(sizes, key=lambda s: abs(math.log(s) - math.log(max(n, 1))))


# ------------------------------------------------------------------------------------------------ resolution of each BH family (F8c item 8)
RESOLUTION_K = (1, 10, 100)


def draws_to_certify(p_needed, m, looks=None, eps=None):
    """sequential_ci arithmetic: the number of draws after which a statistic with NO null value >= observed has an interval upper bound
    <= p_needed in a family of m statistics: upper bound = 1 - tail ** (1 / n) with tail = eps / (2 m looks), so
    n >= ln(tail) / ln(1 - p_needed). Returns (draws, the first look >= draws or None when it is beyond the last look)."""
    looks = list(looks or C.SEQ_LOOKS); eps = C.SEQ_EPS if eps is None else eps
    if not (0 < p_needed < 1): return (0, looks[0]) if p_needed >= 1 else (float('inf'), None)
    n = int(math.ceil(math.log(eps / (2.0 * max(1, m) * len(looks))) / math.log1p(-p_needed)))
    return n, next((N for N in looks if N >= n), None)


def resolution_table(O, by='scope', alpha=C.ALPHA):
    """per BH family (scope x test) what the schedule CAN certify and what it did (arithmetic on the pair table, no new statistic):
      m                       statistics of the family (every tested pair, including P = 1 by construction)
      bh_threshold_k<k>       the P a statistic needs when k statistics of the family are rejected together: alpha k / m
      draws_needed_k<k>       draws after which a statistic with no null value >= observed is certified at that P (sequential_ci:
                              interval upper bound, error seq_error / (2 m looks); a fixed schedule: 1 / (1 + draws) <= P)
      reachable_k<k>          the look that reaches it, or 'no: beyond the last look' / 'no: beyond the cap of the schedule'
      smallest_P_certifiable  upper bound of a statistic with no null value >= observed at the last look (the floor of the schedule)
      min_k_certifiable       the smallest number of simultaneous rejections for which that floor is under the BH threshold
      n_rejected / n_not_rejected / n_undecided, n_budget_censored, n_budget_censored_no_counts (pairs stopped before their first
      look: NOT in m, the family is then 'scoped'), max_draws_used
      reading                 one sentence: when fewer than min_k_certifiable statistics can be certified the family cannot reject
                              anything at these draws: few or no edges is then a RESOLUTION LIMIT of the schedule, not an absence."""
    rows = []
    if O is None or not len(O): return pd.DataFrame(rows)
    for s, mo in TESTS:
        k = f'{s}_{mo}'
        if k + '_P' not in O.columns: continue
        for sc, d in O.groupby(by):
            P = pd.to_numeric(d[k + '_P'], errors='coerce'); how = d[k + '_Phow'].fillna('').astype(str) if k + '_Phow' in d else pd.Series('', index=d.index)
            seq = k + '_decision' in d.columns and (d[k + '_decision'].fillna('') != '').any()
            cz = d.budget_censored.fillna(False).astype(str).str.lower().isin(['true', '1', '1.0']) if 'budget_censored' in d else pd.Series(False, index=d.index)
            nd = pd.to_numeric(d[k + '_n_draws'], errors='coerce') if k + '_n_draws' in d else pd.Series(np.nan, index=d.index)
            if seq:
                dc = d[k + '_decision'].fillna('').astype(str); m = int((dc != '').sum()); nr, nn, nu = int((dc == 'rejected').sum()), int((dc == 'not_rejected').sum()), int((dc == 'undecided').sum())
                looks = list(C.SEQ_LOOKS); tail = C.SEQ_EPS / (2.0 * max(1, m) * len(looks)); floor = 1.0 - tail ** (1.0 / looks[-1]) if m else np.nan; sched = 'sequential_ci'
            else:
                ex = pd.to_numeric(d[k + '_excess'], errors='coerce') if k + '_excess' in d else pd.Series(np.nan, index=d.index)
                m = int(P.notna().sum()); q = pd.to_numeric(d[C.qname(k + '_P')], errors='coerce') if C.qname(k + '_P') in d else pd.Series(np.nan, index=d.index)
                nr = int(((q <= alpha) & (ex > 0)).sum()); nu = int((cz & P.notna() & ~((q <= alpha) & (ex > 0))).sum()); nn = m - nr - nu;      # 2026-12-02: a censored pair of a fixed schedule is not 'not rejected'
                cap = int(nd.max()) if nd.notna().any() else 0; floor = 1.0 / (1 + cap) if cap else np.nan
                sched = str(d.mc_schedule.dropna().iloc[0]) if 'mc_schedule' in d and d.mc_schedule.notna().any() else 'fixed rounds'
            if not m:      # 2026-12-02 (lane L23): a family of which the budget stopped every statistic had NO row (it vanished from the report); it is NOT_TESTED
                if int(cz.sum()):
                    rows.append(dict(scope=sc, test=k, schedule=sched, m=0, alpha=alpha, n_rejected=0, n_not_rejected=0, n_undecided=0, n_budget_censored=int(cz.sum()), n_budget_censored_no_counts=int((cz & P.isna() & nd.isna()).sum()),
                                     family_scope='NOT_TESTED: no statistic of this family has counts', reading=f'RESOLUTION LIMIT: NOT_TESTED: {int(cz.sum())} pairs stopped by the wall-time budget before any count; nothing was decided, no absence follows'))
                continue
            r = dict(scope=sc, test=k, schedule=sched, m=m, m_by_construction=int(how.str.startswith('by_construction').sum()), m_exact=int(how.str.startswith('exact').sum()), alpha=alpha,
                     seq_error=C.SEQ_EPS if seq else '', looks=len(C.SEQ_LOOKS) if seq else '', last_look_or_cap=C.SEQ_LOOKS[-1] if seq else (int(nd.max()) if nd.notna().any() else 0))
            for kk in RESOLUTION_K:
                t = min(1.0, alpha * kk / m); r[f'bh_threshold_k{kk}'] = t
                if kk > m: r[f'draws_needed_k{kk}'] = ''; r[f'reachable_k{kk}'] = f'not applicable: the family has {m} statistics'; continue
                if seq:
                    n, lk = draws_to_certify(t, m); r[f'draws_needed_k{kk}'] = n; r[f'reachable_k{kk}'] = f'look {lk}' if lk is not None else f'no: beyond the last look ({C.SEQ_LOOKS[-1]})'
                else:
                    n = int(math.ceil(1.0 / t - 1)); r[f'draws_needed_k{kk}'] = n; r[f'reachable_k{kk}'] = 'yes' if n <= r['last_look_or_cap'] else f"no: beyond the cap of the schedule ({r['last_look_or_cap']})"
            mk = int(math.ceil(floor * m / alpha - 1e-12)) if floor == floor else ''
            nc0 = int((cz & P.isna() & nd.isna()).sum())
            r.update(smallest_P_certifiable=floor, min_k_certifiable=mk, n_rejected=nr, n_not_rejected=nn, n_undecided=nu, n_budget_censored=int(cz.sum()), n_budget_censored_no_counts=nc0,
                     family_scope='complete' if not nc0 else f'SCOPED: {nc0} pairs stopped by the wall-time budget before their first look are not in m (the decisions hold for the {m} statistics listed)',
                     max_draws_used=int(nd.max()) if nd.notna().any() else 0)
            if mk != '' and mk > m: txt = f'RESOLUTION LIMIT: at the last look the smallest certifiable P ({floor:.2g}) is above alpha ({alpha}): this family cannot reject anything with these draws; no rejection is not an absence'
            elif mk != '' and mk > 1 and nr < mk: txt = (f'RESOLUTION LIMIT: a rejection needs at least {mk} statistics certified together (smallest certifiable P {floor:.2g} against alpha x k / m); {nr} rejected, {nu} undecided: '
                                                        'few or no calls here reflect the draws available, not an absence')
            elif nu: txt = f'{nu} undecided statistics are UNRESOLVED (not absent); {nr} rejected, {nn} not rejected'
            else: txt = f'all decided: {nr} rejected, {nn} not rejected'
            r['reading'] = txt; rows.append(r)
    if not rows and len(O) and 'budget_censored' in O.columns:      # 2026-12-02 (lane L23): the budget ended before the first count of the whole step (no P column exists): every family NOT_TESTED, not absent from the report
        for sc, d in O.groupby(by):
            n = int(d.budget_censored.map(C._truthy).sum())
            if n: rows += [dict(scope=sc, test=k, schedule='', m=0, alpha=alpha, n_rejected=0, n_not_rejected=0, n_undecided=0, n_budget_censored=n, n_budget_censored_no_counts=n, family_scope='NOT_TESTED: no statistic of this family has counts', reading=f'RESOLUTION LIMIT: NOT_TESTED: {n} pairs stopped by the wall-time budget before any count; nothing was decided, no absence follows') for k in sorted(set(CTRL_TEST.values()))]
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ scope, manifest, coverage (RC4)
def manifest(loci, ids, tok, phase='A'):
    """the locus list of this call, frozen with its selection rule (RC4 A1)"""
    L = loci.loc[ids].reset_index()
    keep = [c for c in ('locus_id', 'species', 'chrom', 'start0', 'end', 'span_bp', 'arch_class', 'dominant_family') if c in L.columns]
    M = L[keep].copy(); M['n_components'] = [len(tok.get(l, [])) for l in M.locus_id]; M['n_components_used'] = M.n_components.clip(upper=T.CAP); M['tokens_truncated'] = M.n_components > T.CAP
    M['phase'] = phase; M['phases_of_this_table'] = f'{phase} (within genome)'      # 2026-12-01: was 'A (within genome)' also under --phase B
    M['selection_rule'] = C.setting('locus_selection_rule', 'every locus of the architecture locus table of the run ({s.arch}/loci.tsv)') if phase == 'A' else \
        f'phase {phase}: every locus of the locus table of this call ({C.PATHS["loci"] or "not from a file"}; stage rec_loci_B writes the wider table, floor = settings rec_phase_b_min_locus_bp)'
    M['loci_table_md5'] = C.md5(C.PATHS['loci']) if C.PATHS['loci'] and os.path.exists(C.PATHS['loci']) else 'not from a file'; M['run_date'] = C.RUN_DATE; M['rec_version'] = C.VERSION
    return M


PHASE_LABEL = {'A': 'A (loci of the architecture table, within genome)', 'B': 'B (every eligible locus of the phase-B locus table, within genome)'}


def coverage(O, M, census=None, cross_state='', phase='A'):
    """pairs per phase and scope: eligible, observed, tested, not tested with the reason, censored (RC4 B3 / C3). Phases B and C are
    written in every run: with their counts when they were run, else with the reason they are still open (they are never dropped).
    2026-12-01 (request 3 of receipt WIRING): `phase` = the phase of THIS call (--phase). The rows of the loci the call ran on carry
    that phase (they were always labelled A, also under --phase B); a phase-B call lists phase A as a row of another folder and its
    census rows as 'B census'. With phase = 'A' (default) the table is the one written before."""
    rows = []
    if phase == 'B':
        rows.append(dict(phase=PHASE_LABEL['A'], scope='all', state='NOT_IN_THIS_CALL', note='this call is phase B (its own locus table and folder): the phase-A pairs are in the phase-A folder of the run, not in this table'))
    for sp, n in M.groupby('species').size().items():
        d = O[O.scope == sp] if len(O) else O
        rows.append(dict(phase=PHASE_LABEL[phase], scope=sp, state='PARTIAL_BUDGET' if len(d) and d.budget_censored.fillna(False).astype(bool).any() else 'RUN', loci_eligible=int(n), loci_with_tokens=int((M[M.species == sp].n_components > 0).sum()), pairs_eligible=int(n * (n - 1) // 2),
                         pairs_observed=int(len(d) - d.budget_censored.fillna(False).astype(bool).sum()) if len(d) else 0, pairs_order_tested=int(d.order_indices_tested.fillna(False).astype(bool).sum()) if len(d) else 0,
                         pairs_composition_tested=int(d.composition_index_tested.fillna(False).astype(bool).sum()) if len(d) else 0,
                         pairs_not_tested='; '.join(f'{k}: {v}' for k, v in d.not_tested_reason.fillna('').replace('', np.nan).dropna().value_counts().items()) if len(d) else '',
                         pairs_budget_censored=int(d.budget_censored.fillna(False).astype(bool).sum()) if len(d) else 0, pairs_filtered=0, note='no pair is filtered on a tested statistic: BH family = every tested pair of the scope, including the composition tests with P = 1 by construction (F8c); pairs stopped by the budget before their first look are listed in RESOLUTION_tokens (family_scope)'))
    if census is not None and len(census):
        for sp, d in census.groupby('species'):
            n = len(d); t = int((d.state == 'tested').sum())
            rows.append(dict(phase='B (every eligible locus, within genome)' if phase == 'A' else 'B census (loci of the census table against the phase-B locus table)', scope=sp, state='RUN' if t == n else 'PARTIAL', loci_eligible=n, loci_with_tokens=t, pairs_eligible=n * (n - 1) // 2,
                             note=f'{n - t} loci of the census are not in the ' + ('architecture' if phase == 'A' else 'phase-B') + ' locus table: ' + '; '.join(f'{k}: {v}' for k, v in d[d.state != 'tested'].reason.value_counts().items())))
    elif phase == 'B':
        rows.append(dict(phase='B census (loci of the census table against the phase-B locus table)', scope='all', state='NOT_GIVEN', note='no census table was passed (--census <locus table of the run>): the loci that are in no phase-B locus table are not counted here'))
    else:
        rows.append(dict(phase='B (every eligible locus, within genome)', scope='all', state='PENDING',
                         note='REQUIRED (RC4): needs the census of all loci, including those below the selection rule of the architecture table (pass --census <locus table of the run>); not run in this call'))
    cs = [s for s in (sorted(set(O.scope)) if len(O) else []) if '+' in s]
    if cs:
        for sc in cs:
            d = O[O.scope == sc]
            rows.append(dict(phase='C (cross-genome pairs through the crosswalk)', scope=sc, state='PARTIAL_BUDGET' if d.budget_censored.fillna(False).astype(bool).any() else 'RUN', pairs_eligible=len(d), pairs_observed=int(len(d) - d.budget_censored.fillna(False).astype(bool).sum()), pairs_budget_censored=int(d.budget_censored.fillna(False).astype(bool).sum()), pairs_order_tested=int(d.order_indices_tested.fillna(False).astype(bool).sum()),
                             pairs_composition_tested=int(d.composition_index_tested.fillna(False).astype(bool).sum()), note='own BH families; method validation of this scope is PROVISIONAL until cross-genome controls exist'))
    else:
        rows.append(dict(phase='C (cross-genome pairs through the crosswalk)', scope='all', state='PENDING',
                         note='REQUIRED (RC4): ' + (cross_state or 'needs the validated cross-species family crosswalk (xsp global ids): pass --cross X,Y --crosswalk <table with local_id, global_id>; not run in this call')))
    return pd.DataFrame(rows)


def census_table(path, M):
    """every locus of a wider locus table (e.g. {run}/merge/locus_table.tsv) with tested / not tested and the reason (RC4 B1)"""
    c = pd.read_csv(path, sep='\t', low_memory=False)
    if 'species' not in c.columns: c['species'] = c['genome'] if 'genome' in c.columns else ''
    keep = [x for x in ('locus_id', 'species', 'chrom', 'start0', 'end', 'span_bp') if x in c.columns]; c = c[keep].copy()
    # a census locus is tested when a manifest locus of the same chromosome overlaps it (the two tables may name loci differently)
    iv = {}
    for r in M.itertuples(): iv.setdefault((r.species, getattr(r, 'chrom', '')), []).append((int(r.start0), int(r.end), r.locus_id))
    st = []; why = []; by = []
    for r in c.itertuples():
        hit = [l for s, e, l in iv.get((r.species, getattr(r, 'chrom', '')), []) if s < int(r.end) and int(r.start0) < e]
        st.append('tested' if hit else 'not_tested'); by.append(';'.join(hit[:5])); why.append('' if hit else 'not in the architecture locus table (below its selection rule)')
    c['state'] = st; c['manifest_locus'] = by; c['reason'] = why
    return c


# ------------------------------------------------------------------------------------------------ synthetic loci (smoke run, benchmark; no input file)
def synthetic_tokens(n_loci, seed, sizes=None, n_labels=120, genome='Syn'):
    """synthetic token loci: a dominant satellite label alternating with interruption labels, a few other families; component counts
    from `sizes` (list) or log-normal (median 14, sigma 1.3, 3 .. 1500: PROPOSAL of a realistic shape, not measured on a run).
    Returns (tok {locus: tokens}, loci frame indexed by locus_id)"""
    rng = np.random.default_rng(seed); labs = [f'{genome}F{i:03d}' for i in range(n_labels)]; p = 1.0 / np.arange(1, n_labels + 1); p /= p.sum()
    ints = [f'INT{i}' for i in range(6)]; tok = {}
    for k in range(n_loci):
        n = int(sizes[k % len(sizes)]) if sizes is not None else int(np.clip(np.exp(rng.normal(np.log(14), 1.3)), 3, 1500))
        fam = list(rng.choice(labs, size=int(rng.integers(1, 5)), replace=False, p=p)); seq = []
        while len(seq) < n:
            x = fam[0] if (len(seq) % 2 == 0 and rng.random() < 0.8) else str(rng.choice(ints + fam))
            if not seq or x != seq[-1]: seq.append(x)
        tok[f'{genome}_SYN{k:05d}'] = _tok_list(seq, rng.choice([1, -1], size=n, p=[0.7, 0.3]), np.exp(rng.normal(6.5, 1.0, size=n)).astype(int) + 20)
    loci = pd.DataFrame(dict(locus_id=list(tok), species=genome, arch_class='?', dominant_family='', span_bp=[t[-1][4] for t in tok.values()])).set_index('locus_id')
    return tok, loci


def smoke(out, workers=1, max_seconds=300, log=print):
    """RC3 quick test: 5 synthetic loci (short and long token strings; 10 pairs) + 2 planted pairs per control cell of two sizes.
    Everything it used is written in RUN_REPORT_tokens_smoke.tsv. Target 1-3 minutes, ceiling max_seconds."""
    os.makedirs(out, exist_ok=True); t0 = time.time()
    tok, loci = synthetic_tokens(5, 20261129, sizes=(4, 9, 30, 120, 600))
    O, tm = between(tok, loci, list(tok), workers=workers, check_fast=True, log=log, max_seconds=max_seconds)
    seq = tm['schedule'] == 'sequential_ci'; m_fam = len(O)
    pool = genome_pools(tok, loci)['Syn']; D = controls(pool, n_cell=2, cap=C.ROUNDS[-1], workers=workers, sizes=(6, 12), log=log, m_family=m_fam, schedule='sequential_ci' if seq else 'tail499')
    PW = control_power(D, {}); el = time.time() - t0
    # F8c: the report states the schedule that RAN (it wrote 'rounds 99,499' while sequential_ci had run). Column `rounds` now holds the
    # cumulative draws of the schedule used (the looks of sequential_ci, or the rounds); the largest number of draws a statistic got
    # and the cap of the planted pairs are measured from the tables, not copied from a constant.
    nd = [c for c in O.columns if c.endswith('_n_draws')]; ndc = [c for c in D.columns if c.endswith('_n_draws')]
    rep = dict(mode='smoke', loci=len(tok), components=';'.join(str(len(t)) for t in tok.values()), pairs=len(O), pairs_tested=tm['pairs_tested'], control_cells=int(PW.groupby(['control', 'n_components', 'noise']).ngroups),
               planted_pairs=len(D), base_seed=C.BASE_SEED, schedule=tm['schedule'], mc_schedule=tm['mc_schedule'], rounds=tm['seq_looks'] if seq else ','.join(map(str, C.ROUNDS)),
               seq_error=tm['seq_error'], max_draws_of_a_statistic=int(np.nanmax(O[nd].to_numpy(float))) if nd and len(O) else 0,
               control_schedule='sequential_ci' if seq else 'tail499', control_draw_cap=seq_control_cap(C.ALPHA, m_fam) if seq else C.ROUNDS[-1], control_max_draws_used=int(np.nanmax(D[ndc].to_numpy(float))) if ndc and len(D) else 0,
               workers=workers, null_models=tm['null_models'], draws_total=tm['draws_total'],
               mp02_mismatch=tm['fast_vs_mp02_mismatch'], pairs_budget_censored=tm['pairs_budget_censored'], seconds=round(el, 1), ceiling_seconds=max_seconds,
               status='OK' if (el <= max_seconds and not tm['pairs_budget_censored']) else 'BUDGET_EXCEEDED (unfinished pairs are flagged budget_censored: UNRESOLVED / NOT_TESTED, never an absence)')
    C.write_tsv(O, os.path.join(out, C.fname('MSSP_BETWEEN_TOKENS_v2_smoke_Syn', '.tsv.gz'))); C.write_tsv(pd.DataFrame([rep]), os.path.join(out, C.fname('RUN_REPORT_tokens_smoke')))
    C.write_tsv(resolution_table(O), os.path.join(out, C.fname('RESOLUTION_tokens_smoke')))
    log('smoke: ' + ', '.join(f'{k}={v}' for k, v in rep.items()))
    return rep


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--loci', help='TSV with a locus_id column (default: all loci)'); ap.add_argument('--out', default=C.OUT)
    ap.add_argument('--workers', type=int, default=1); ap.add_argument('--n-cell', type=int, default=8); ap.add_argument('--tag', default='')
    ap.add_argument('--controls-only', action='store_true', help='keep the token tables of this folder (their md5 is checked) and redo only the planted pairs')
    ap.add_argument('--level', default=TOKEN_LEVEL, choices=['coarse', 'fine', 'all'], help='annotation level of the token stream (RC1; all = the flat stream of 2026-11-26)')
    ap.add_argument('--with-sn', action='store_true', help='also draw the SN null (it enters no evidence status)')
    ap.add_argument('--check-fast', action='store_true', help='recompute every observed pair with the unchanged mp02 code (regression check; doubles the observed step)')
    ap.add_argument('--kernel', default='batch', choices=sorted(KERNELS), help='batch = draws aligned together (default); sequential = the reference path, one draw at a time')
    ap.add_argument('--schedule', default='', choices=['', 'sequential_ci', 'tail499', 'exhaustive'], help='Monte-Carlo schedule (default: settings [recurrence] mc_schedule = sequential_ci: decisions with a stated error bound, undecided kept; tail499 = rounds 99 / 499 + tail P; exhaustive = 99 / 999 / 9,999)')
    ap.add_argument('--rounds', default='', help='draw schedule, e.g. 99,499 (default rec_common.ROUNDS) or "exhaustive" (99,999,9999)')
    ap.add_argument('--max-seconds', type=float, default=0, help='wall-time budget of the null draws AND the planted pairs of this step (RC3; F8d: one deadline); 0 = none')
    ap.add_argument('--smoke', action='store_true', help='synthetic quick test with its report (no input table); ceiling 300 s')
    ap.add_argument('--phase', default='A', choices=['A', 'B'], help='RC4: A = the loci of the architecture table; B = the wider eligible set (pass its locus table as SATCHAIN_REC_LOCI or --loci); written in column phase')
    ap.add_argument('--census', default='', help='wider locus table of the run (e.g. merge/locus_table.tsv) for the phase-B census (RC4)')
    ap.add_argument('--cross', default='', help='X,Y: also the cross-genome pairs of genomes X and Y (RC4 phase C); needs --crosswalk')
    ap.add_argument('--crosswalk', default='', help='table with columns local_id, global_id (cross-species family crosswalk)')
    ap.add_argument('--allow-missing-crosswalk', action='store_true', help='the behaviour before 2026-12-01: with --cross and no crosswalk table, print BLOCKED, go on without the cross-genome scope and exit 0 (phase C listed PENDING)')
    import checkpoint as CK
    CK.add_args(ap)
    a = ap.parse_args()
    if a.cross and not a.smoke and not a.allow_missing_crosswalk and not (a.crosswalk and os.path.isfile(a.crosswalk) and os.path.getsize(a.crosswalk) > 0):
        # 2026-12-01 (request 3 of receipt WIRING): a cross-genome call without its crosswalk STOPS before anything is computed or written
        sys.stderr.write(f'!! rec03_tokens: --cross {a.cross} asked but the crosswalk table is absent or empty ({a.crosswalk or "no --crosswalk given"}). The cross-genome scope (RC4 phase C) cannot be computed '
                         'without it. Nothing was computed or written. (--allow-missing-crosswalk = go on without the cross-genome scope, as before 2026-12-01.)\n'); raise SystemExit(2)
    os.makedirs(a.out, exist_ok=True); t_budget = time.time()
    if a.smoke:
        rep = smoke(os.path.join(a.out, 'smoke'), workers=a.workers); raise SystemExit(0 if rep['status'] == 'OK' else 1)
    sched = a.schedule or ('rounds' if a.rounds else C.MC_SCHEDULE); seq = sched == 'sequential_ci'
    rounds = C.ROUNDS_EXHAUSTIVE if (a.rounds == 'exhaustive' or sched == 'exhaustive') else (tuple(int(x) for x in a.rounds.split(',')) if a.rounds else C.ROUNDS)
    if seq: rounds = C.SEQ_LOOKS
    modes = ('CN', 'SN', 'PN') if a.with_sn else MODES_DEFAULT
    loci = C.load_loci().set_index('locus_id')
    code = C.code_md5('rec03_tokens', 'mp02_token_indices', 'mp03_token_nulls')
    if a.controls_only:
        tok = pd.read_pickle(os.path.join(a.out, 'TOKENS.pkl'))['tok']; m = C.md5(os.path.join(a.out, 'TOKENS.pkl'))
        O = C.read_tables(a.out, f'MSSP_BETWEEN_TOKENS_v2{a.tag}', '.tsv.gz', scoped=True)
        if O is None or set(O.tokens_md5) != {m}: raise SystemExit('the token tables of this folder were not made from its TOKENS.pkl')
        timing = None
    else:
        tok, m = write_tokens(a.out, a.level); print('token table md5', m, 'level', a.level, flush=True)
        ids = list(pd.read_csv(a.loci, sep='\t').locus_id) if a.loci else list(loci.index)
        label_map = None; cross = []; cross_state = ''
        if a.cross:
            if a.crosswalk and os.path.exists(a.crosswalk):
                cw = pd.read_csv(a.crosswalk, sep='\t'); cw = cw[cw.global_id.notna() & cw.global_id.astype(str).str.strip().ne('')]; label_map = dict(zip(cw.local_id.astype(str), cw.global_id.astype(str))); cross = [tuple(a.cross.split(','))]
            else: cross_state = f'BLOCKED: --cross {a.cross} asked but the crosswalk table is absent ({a.crosswalk or "no --crosswalk"})'; print(cross_state, flush=True)
        # progressive saving: unit = work group of a round of null draws; BH and the table after loading. The token table is rebuilt
        # every time (never reused); its md5 is in the fingerprint, so a changed token table never resumes from old draws
        cpn = CK.Checkpoint(a.out, f'rec03_token_nulls{a.tag}', fresh=a.fresh or None,
                            params=dict(settings=C.settings_fingerprint(), code=code, tokens_md5=m, inputs=C.input_fingerprint(fasta=False), loci=sorted(ids), rounds=list(rounds), schedule=[sched, C.SEQ_EPS, C.SEQ_ALWAYS, SEQ_MAX_CELL_DRAWS] if seq else sched, modes=list(modes),
                                        kernel=a.kernel, check_fast=a.check_fast, exact=[EXACT_ON, EXACT_MAX_ORDERS], cross=a.cross, crosswalk_md5=C.md5(a.crosswalk) if label_map else ''))
        t_budget = time.time()
        O, timing = between(tok, loci, ids, workers=a.workers, rounds=None if seq else rounds, schedule=sched if seq else None, check_fast=a.check_fast, cp=cpn, modes=modes, kernel=a.kernel, max_seconds=a.max_seconds or None, cross=cross, label_map=label_map)
        cpn.finish()
        timing.update(units_saved=len(cpn), units_new_in_this_call=cpn.new)
        O['tokens_md5'] = m; O['token_level'] = a.level; O['rec_version'] = C.VERSION
        O['phase'] = np.where(O.scope.astype(str).str.contains('+', regex=False), 'C', 'B' if a.phase == 'B' else 'A')
        for sp, d in O.groupby('scope'): C.write_tsv(d, os.path.join(a.out, C.fname(f'MSSP_BETWEEN_TOKENS_v2{a.tag}_{sp}', '.tsv.gz')))
        M = manifest(loci, [l for l in ids if l in loci.index], tok, phase=a.phase); C.write_tsv(M, os.path.join(a.out, C.fname(f'LOCUS_MANIFEST{a.tag}')))
        cen = census_table(a.census, M) if a.census and os.path.exists(a.census) else None
        if cen is not None: C.write_tsv(cen, os.path.join(a.out, C.fname(f'LOCUS_CENSUS{a.tag}')))
        C.write_tsv(coverage(O, M, cen, cross_state, phase=a.phase), os.path.join(a.out, C.fname(f'COVERAGE_recurrence_tokens{a.tag}')))
    # the P a planted pair needs to be rejected by BH if it joined a family of this run: the strictest family (scope) of each test
    Ow = O[~O.scope.astype(str).str.contains('+', regex=False)]; Ox = O[O.scope.astype(str).str.contains('+', regex=False)]
    def thr_of(X): return {f'{s}_{mo}': min(family_threshold(d, f'{s}_{mo}') for _, d in X.groupby('scope')) for s, mo in TESTS if f'{s}_{mo}_P' in X}
    def m_of(X): return int(max([d[f'{s}_{mo}_P'].notna().sum() for _, d in X.groupby('scope') for s, mo in TESTS if f'{s}_{mo}_P' in X] + [0]))
    seq = '_decision' in ''.join(O.columns)
    p_thr = thr_of(Ow if len(Ow) else O)
    need = min([p_thr[t] for t in CTRL_TEST.values() if t in p_thr] + [C.ALPHA])
    cap = seq_control_cap(need, m_of(Ow if len(Ow) else O)) if seq else control_cap(need)
    print(f'control thresholds {p_thr}; smallest {need:.2g} -> planted pairs drawn up to {cap} (smallest P of that schedule {schedule_floor(cap):.2g} with a tail fit, {1 / (1 + cap):.2g} without)', flush=True)
    pools = genome_pools(tok, loci); big = max(pools, key=lambda k: len(pools[k][0]))
    cpc = CK.Checkpoint(a.out, 'rec03_token_controls', fresh=a.fresh or None,
                        params=dict(settings=C.settings_fingerprint(), code=code, n_cell=a.n_cell, cap=cap, thr=p_thr if seq else '', sizes=list(CTRL_SIZES), exact=[EXACT_ON, EXACT_MAX_ORDERS], pool=[list(pools[big][0]), [float(x) for x in pools[big][1]]]))
    # F8d: ONE deadline for the step: the null draws AND the planted pairs (within-genome, then cross-genome) end at t_budget + --max-seconds
    ctl_deadline = (t_budget + a.max_seconds) if a.max_seconds else None; t_ctl = time.time()
    D = controls(pools[big], n_cell=a.n_cell, cap=cap, workers=a.workers, cp=cpc, schedule='sequential_ci' if seq else 'tail499', p_thr=p_thr, m_family=m_of(Ow if len(Ow) else O), deadline=ctl_deadline); cpc.finish(); C.write_tsv(D, os.path.join(a.out, C.fname('CONTROLS_RAW_tokens')))
    PW = control_power(D, p_thr); C.write_tsv(PW, os.path.join(a.out, C.fname('CONTROLS_POWER_tokens')))
    V = control_validation(PW); C.write_tsv(V, os.path.join(a.out, C.fname('METHOD_VALIDATION_tokens')))
    if len(Ox):         # RC4 phase C: the cross-genome scopes have their own BH families, hence their own thresholds and planted pairs
        px = thr_of(Ox); capx = control_cap(min([px[t] for t in CTRL_TEST.values() if t in px] + [C.ALPHA])) if not seq else 0
        cpx = CK.Checkpoint(a.out, 'rec03_token_controls_cross', fresh=a.fresh or None, params=dict(settings=C.settings_fingerprint(), code=code, n_cell=a.n_cell, cap=capx, thr=px if seq else '', sizes=list(CTRL_SIZES), pool=[list(pools[big][0]), [float(x) for x in pools[big][1]]]))
        Dx = controls(pools[big], n_cell=a.n_cell, cap=capx, workers=a.workers, cp=cpx, cross=True, schedule='sequential_ci' if seq else 'tail499', p_thr=px, m_family=m_of(Ox), deadline=ctl_deadline); cpx.finish(); ncut_x = int(Dx.not_finished.map(C._truthy).sum()) if 'not_finished' in Dx else 0; C.write_tsv(Dx, os.path.join(a.out, C.fname('CONTROLS_RAW_tokens_cross')))
        PWx = control_power(Dx, px); C.write_tsv(PWx, os.path.join(a.out, C.fname('CONTROLS_POWER_tokens_cross'))); C.write_tsv(control_validation(PWx), os.path.join(a.out, C.fname('METHOD_VALIDATION_tokens_cross')))
    ncut = (int(D.not_finished.map(C._truthy).sum()) if 'not_finished' in D else 0) + (ncut_x if len(Ox) else 0)
    ctl = dict(seconds_controls=round(time.time() - t_ctl, 1), planted_pairs_not_finished=ncut, step_overrun_seconds=round(max(0.0, time.time() - ctl_deadline), 2) if ctl_deadline else '')
    if timing is not None:
        timing.update(ctl)
        C.write_tsv(pd.DataFrame([dict(timing, p_thresholds=str(p_thr))]), os.path.join(a.out, C.fname(f'TIMING_tokens{a.tag}')))
        rep = dict(mode='stage', loci_table=C.PATHS['loci'], feature_table=C.PATHS['features'], token_level=a.level, loci=len(ids), pairs=timing['pairs'], pairs_tested=timing['pairs_tested'],
                   control_cells=int(PW.groupby(['control', 'n_components', 'noise']).ngroups), planted_pairs=len(D), base_seed=C.BASE_SEED, schedule=timing['schedule'], mc_schedule=timing['mc_schedule'], rounds=','.join(map(str, rounds)), workers=a.workers,
                   budget_overrun_seconds=timing['budget_overrun_seconds'], budget_margin_seconds=timing['budget_margin_seconds'], resolution_table=C.fname(f'RESOLUTION_tokens{a.tag}'),
                   null_models=','.join(modes), kernel=a.kernel, draws_total=timing['draws_total'], seconds_total=timing['seconds_total'], pairs_budget_censored=timing['pairs_budget_censored'],
                   max_seconds=a.max_seconds or '', **ctl,
                   status='COMPLETE' if not (timing['pairs_budget_censored'] or ncut) else f'BUDGET_EXCEEDED: {timing["pairs_budget_censored"]} pairs flagged budget_censored, {ncut} planted pairs not finished (the index x size group that holds them is PROVISIONAL unless a finished cell already fails); run again without --max-seconds to resume')
        C.write_tsv(pd.DataFrame([rep]), os.path.join(a.out, C.fname(f'RUN_REPORT_tokens{a.tag}')))
    RS = resolution_table(O); C.write_tsv(RS, os.path.join(a.out, C.fname(f'RESOLUTION_tokens{a.tag}')))        # F8c item 8: part of the run report of the step
    if len(RS): print(RS[[c for c in ('scope', 'test', 'schedule', 'm', 'bh_threshold_k1', 'draws_needed_k1', 'reachable_k1', 'n_rejected', 'n_not_rejected', 'n_undecided', 'reading') if c in RS.columns]].to_string(index=False), flush=True)
    C.run_info(a.out, 'tokens' + a.tag, token_level=a.level, tokens_md5=m, mc_schedule=','.join(sorted(set(O.mc_schedule.dropna().astype(str)))) if 'mc_schedule' in O.columns else '')
    print(V.to_string()); print(timing)


if __name__ == '__main__':
    main()
