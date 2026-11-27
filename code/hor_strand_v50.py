#!/usr/bin/env python3
"""hor_strand_v50.py (SatChain v5.0, 2026-11-27): the ORIENTATION reading of the copy chain, a second reading beside the sequence
reading of hor_detect_v50.py. The sequence reading is not changed: hor_calls_<G>.tsv, its statuses and hor_promoted_<G>.tsv are
only READ here (joined by run_id); this script writes its own tables.

Why: step 03 stores every copy sequence already oriented to its class consensus, so the sequence reading cannot see a +/- pattern.
A unit defined by orientation alone (same variant in every slot, e.g. ++- or head-to-head pairs) gives no sequence call, and an
inversion inside a run was only the flag `mixed_strand` (catalogue reverse fraction 0.2-0.8).

1 ORIENTATION OF A COPY. Step 03 (03_monomer_copies.py L584-599): `strand` = '-' when StringDecomposer matched the reverse
  complement of the class consensus, else '+'; `orientation_margin` = |identity(copy, consensus) - identity(reverse complement,
  consensus)| x 100 (global edlib alignment, identity = 1 - edit distance / longer length); `strand_status` = palindromic when the
  class consensus is >= 80 % identical to its own reverse complement, else resolved when the margin >= 3, else ambiguous.
  RULE HERE: a tile has a CONFIDENT orientation when (a) strand_status = resolved, (b) orientation_margin >= ORIENT_CONF_MARGIN (10
  identity points, stricter than step 03's 3; `mixed_strand_margin3` shows the other choice), (c) the tile is a complete copy
  (complete_or_truncated = complete: a truncated piece aligned globally to a full consensus has a margin that says little), (d) the
  tile is not nested in a longer tile of the same run (>= half of it inside the other: step 03 sometimes writes a short sub-motif tile
  on the other strand inside a copy), and (e) its class can be put in the frame of the run. Identity is NOT required (the margin is
  the orientation evidence). Every other tile is `orientation_uncertain`: neither + nor -, it keeps its place in the chain.
  FRAME OF THE RUN: the strand is relative to the consensus of the tile's own class, and step 03 does not orient the class
  consensuses of one array to each other. The consensus of every class of the run is compared (circular, both strands, edlib) with
  that of the class holding most tiles; a class whose two identities differ by < CLASS_ORIENT_MARGIN points is uncertain, a class
  that matches on the reverse strand has its tiles' strands inverted (`classes_reversed`; `minority_share_raw_strand` = without it).
  Runs with a catalogue unit < MIN_UNIT_BP (20 bp, as the sequence reading) are NOT TESTED: the orientation of copies that short is
  outside every control (class `uncertain`, reason written).
2 CLASS OF THE RUN (`strand_pattern_class`, exactly one per run), decided in this order:
    uncertain             unit < MIN_UNIT_BP, < MIN_ORIENT_CLASS confident orientations, > MAX_UNCERTAIN_SHARE of the tiles uncertain,
                          or both strands among fewer than MIN_ORIENT_TEST confident orientations (too few for either test)
    single_strand         every confident tile on one strand
    periodic_orientation  the periodic test calls an orientation unit of `orientation_order` tiles (pattern not constant)
    two_domains           the cut test calls ONE flip point: a candidate inversion breakpoint inside the array (position, both spans,
                          tiles each side). NOT a higher-order repeat; tested by its own method (METHOD_CUT, own controls)
    scattered_flips       everything else with both strands; `flip_detail` = isolated_copies | blocks
  PERIODIC TEST (method METHOD). A(k) = share of tile pairs (i, i + k), both confident, with the same orientation. Statistic of
  order n: C(n) = min(A(n), A(2n)) - max A(k) over the lags k <= 2n that are not multiples of n. Two domains and irregular blocks
  have A falling with the lag (C <= 0); a random pattern has C near 0; a periodic non-constant pattern has C > 0 at its order and
  C = 0 at the multiples of the order. Call: the smallest n with C(n) >= ORIENT_MIN_CONTRAST, min(A(n), A(2n)) >= ORIENT_MIN_AGREE,
  C(n) >= ORIENT_COMPARABLE x the largest such C, and p <= ORIENT_P_CALL; pattern with both strands.
  CUT TEST (method METHOD_CUT). The best single cut of the confident orientations (two spans of opposite majority strand);
  statistic = share of confident tiles that agree with their span. Call: each span >= MIN_DOMAIN_COPIES confident tiles with
  span purity >= DOMAIN_SIDE_PURITY, and p_cut <= CUT_P_CALL.
  THE NULLS AND THE QUESTIONS THEY ANSWER. Both nulls shuffle the confident orientations over the confident positions (the numbers of
  + and - are kept; uncertain positions stay where they are; run lengths are NOT kept), ORIENT_PERM draws, seeded from the run id.
   - periodic p = share of draws whose LARGEST C over all testable orders >= the observed C(n): 'is the orientation arrangement
     periodic beyond chance for this + share'. It cannot answer 'is there one inversion' (a null keeping the run lengths would
     contain the periodic pattern itself).
   - cut p = share of draws whose best-cut purity >= the observed: 'are the orientations segregated into two spans beyond chance for
     this + share'. It does not say WHY (inversion, assembly join, two neighbouring arrays): the breakpoint columns say what lies there.
   - scattered_flips has no null of its own: it is what remains when neither test calls.
  `orientation_unit_bp` = median genomic distance between the starts of tile i and tile i + n (IQR written), never n x unit.
3 COMBINED READING. `seq_orientation_relation` = same | multiple | conflict | sequence_only | orientation_only (orders of the two
  readings); `combined_order` = least common multiple when both exist; `combined_agreement` = share of confident pairs at that lag
  with the same orientation. VARIANT SLOT x ORIENTATION, for every run with a sequence call and confident tiles: the chain of the
  sequence call (its chain_used and its span) is cut into slots (index mod sequence order); `slot_orientation` = +/- counts per slot,
  `slot_orientation_consistency` = share of confident tiles on their slot's majority strand, `slot_orientation_tied` = yes when both
  strands occur, every slot has a majority >= 0.9 and the majorities differ between slots (orientation is part of the unit). For a
  two_domains run the sequence reading is repeated on each span (`seq_order_left_domain`, `seq_order_right_domain`): an inversion
  reverses the slot order but keeps the period.
4 THE OLD FLAG. `mixed_strand_before` (catalogue reverse fraction 0.2-0.8, as 62 / hor_detect_v50) against `mixed_strand_confident`
  (the same band on the confident orientations in the frame of the run) and `mixed_strand_margin3` (step 03's margin 3, frame of the
  run); `mixed_strand_change` = flag_lost / flag_gained / kept.
5 CONTROLS (same functions as the real runs; orientation of each synthetic copy derived as step 03 derives margin and status), in the
  unit tiers of the sequence reading (S 20-59, M 60-400, L 401-1000 bp):
  POS-orientation-unit (orders 2, 3, 4, 6; one variant in all slots; 2 / 5 / 10 % of the copies with a wrong (half) or uncertain
  (half) orientation), POS-seqHOR-inverted-half (sequence HOR of order 3 or 6, second half inverted: the same sequence order on both
  spans, a cut at the planted point), NEG-single-inversion (must not be periodic; known answer of the cut test),
  NEG-random-orientation (+ share 0.5 / 0.7 / 0.9), NEG-orientation-blocks (irregular blocks, mean 8 copies), NEG-palindromic
  (monomer equal to its own reverse complement). Power per cell (tier x copies x order x error share), false calls per NEG- type,
  method_validation per tier for METHOD (POS-orientation-unit reference cells vs every NEG-) and for METHOD_CUT (single inversion +
  inverted half, cut within 3 copies, vs NEG-random-orientation, NEG-palindromic and POS-orientation-unit called two_domains).
  The controls are saved progressively (checkpoint.py, unit = control array). The real-run step is not (about 1.5 min per genome).

usage: hor_strand_v50.py controls --dest <dir> [--reps 10] [--fresh]
       hor_strand_v50.py run --genome <G> --catalogue <59 catalogue> --copies <03 copies> [...] --class-consensus <class_consensus.fa> [...]
                --calls <hor_calls_<G>.tsv> --dest <dir> [--controls <dir>] [--gaps <bed>] [--interruptions <59e table>]
outputs <dest>/: hor_strand_controls.tsv hor_strand_power.tsv hor_strand_cut_power.tsv hor_strand_controls_summary.tsv hor_strand_method.json
                 hor_strand_<G>.tsv (ONE row per catalogue run) hor_strand_promoted_<G>.tsv (SUPPORTED orientation units)
                 hor_strand_breakpoints_<G>.tsv (every two_domains run) hor_strand_summary_<G>.tsv
        ADDED 2026-11-27 (array level, section 6 below; the tables above are unchanged by it):
                 controls: hor_strand_array_controls.tsv hor_strand_array_power.tsv hor_strand_array_controls_summary.tsv hor_strand_array_method.json
                 run:      hor_strand_arrays_<G>.tsv (ONE row per array segment) hor_strand_array_units_<G>.tsv (one row per unit of a called array)
"""
import argparse, array, bisect, collections, csv, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import evidence_status as ES
import hor_detect_v50 as H
import checkpoint as CK
import edlib
csv.field_size_limit(1 << 30)

METHOD = 'hor_orientation_v50'           # periodic orientation unit
METHOD_CUT = 'strand_two_domain_v50'     # one flip point (candidate inversion breakpoint)
MIN_UNIT_BP = H.MIN_UNIT_BP
ORIENT_CONF_MARGIN = 10.0     # identity points; step 03 calls a copy resolved from 3
STEP03_ORIENT_MARGIN = 3.0; STEP03_PALIN_ID = 80.0     # step 03's own limits (03_monomer_copies.py), used for the synthetic copies
CLASS_ORIENT_MARGIN = 3.0     # identity points between the two strands of a class consensus against the reference class
NESTED_SHARE = 0.5            # a tile with >= this share of its length inside a longer tile of the run is nested
MIN_ORIENT_CLASS = 10         # confident orientations needed to give a run a class other than 'uncertain'
MIN_ORIENT_TEST = 20          # confident orientations needed for the tests (as MIN_COPIES of the sequence reading)
MAX_UNCERTAIN_SHARE = 0.5
ORIENT_MAX_LAG = 80; ORIENT_MIN_PAIRS = 8; ORIENT_PERM = 1000; ORIENT_P_CALL = 0.001
ORIENT_MIN_CONTRAST = 0.10; ORIENT_MIN_AGREE = 0.75; ORIENT_COMPARABLE = 0.75
ORIENT_MAX_TILES = 5000       # the periodic test reads the first ORIENT_MAX_TILES tiles of a longer run (written in the row)
DOMAIN_SIDE_PURITY = 0.90; MIN_DOMAIN_COPIES = 5; CUT_P_CALL = 0.01; CUT_TOL_COPIES = 3
SLOT_TIED_PURITY = 0.9
MIXED_BAND = (0.2, 0.8)       # the mixed_strand flag of 62 / hor_detect_v50
O_TIERS = ('S', 'M', 'L'); O_ORDERS = (2, 3, 4, 6); O_COPIES = (20, 40, 100, 300); O_ERRORS = (0.02, 0.05, 0.10)
O_REFERENCE = dict(copies_min=40)        # POS- cells that decide method_validation, declared before the run
O_NEG = ('NEG-single-inversion', 'NEG-random-orientation', 'NEG-orientation-blocks', 'NEG-palindromic')
CUT_POS = ('NEG-single-inversion', 'POS-seqHOR-inverted-half'); CUT_NEG = ('NEG-random-orientation', 'NEG-palindromic', 'POS-orientation-unit')
CLASSES = ('single_strand', 'two_domains', 'scattered_flips', 'periodic_orientation', 'uncertain')
_RC = str.maketrans('ACGTN', 'TGCAN')
def rc(s): return s.translate(_RC)[::-1]


# ====================================================================================================== orientation of a copy
def orient_copy(raw, cons, palin):
    """strand, margin, strand_status of one copy as step 03 writes them (margin and status: its formulas; the strand itself comes
    from StringDecomposer there, here from the better of the two global alignments). Used for the synthetic copies only"""
    df = edlib.align(raw, cons, mode='NW')['editDistance']; dr = edlib.align(rc(raw), cons, mode='NW')['editDistance']; Lm = max(len(raw), len(cons))
    margin = abs((1 - df / Lm) - (1 - dr / Lm)) * 100
    return (1 if df <= dr else -1), margin, ('palindromic' if palin >= STEP03_PALIN_ID else 'resolved' if margin >= STEP03_ORIENT_MARGIN else 'ambiguous')


def palin_id(cons): return 100 * (1 - edlib.align(cons, rc(cons) + rc(cons), mode='HW')['editDistance'] / len(cons))


def class_frame(cons_ref, cons):
    """+1 / -1 / 0: orientation of a class consensus against the reference class of the run (circular)"""
    if not cons_ref or not cons: return 0
    r2 = cons_ref + cons_ref; L = max(len(cons), 1)
    f = 1 - edlib.align(cons, r2, mode='HW')['editDistance'] / L; v = 1 - edlib.align(rc(cons), r2, mode='HW')['editDistance'] / L
    return 1 if (f - v) * 100 >= CLASS_ORIENT_MARGIN else -1 if (v - f) * 100 >= CLASS_ORIENT_MARGIN else 0


def confident(strand, status, margin, frame, min_margin=ORIENT_CONF_MARGIN, complete=True, nested=False):
    """orientation of a tile in the frame of the run: +1 / -1, or 0 = orientation_uncertain (rule 1 of the docstring)"""
    return strand * frame if (status == 'resolved' and margin >= min_margin and frame != 0 and complete and not nested) else 0


def nested_flags(starts, ends):
    """per tile (sorted by start): True when >= NESTED_SHARE of it lies inside a longer neighbouring tile (equal length: the later one)"""
    n = len(starts); out = [False] * n
    for j in range(n):
        L = max(1, ends[j] - starts[j])
        for k in (j - 1, j + 1, j - 2, j + 2):
            if 0 <= k < n:
                ov = min(ends[j], ends[k]) - max(starts[j], starts[k]); Lk = ends[k] - starts[k]
                if ov >= NESTED_SHARE * L and (Lk > L or (Lk == L and k < j)): out[j] = True; break
    return out


# ====================================================================================================== periodic test
def lag_agree(s, max_lag=ORIENT_MAX_LAG):
    """A(k) for k = 1.. while >= ORIENT_MIN_PAIRS pairs with two confident orientations exist. s: int8 (+1, -1, 0)"""
    s = np.asarray(s, np.int8); A, N = [], []
    for k in range(1, min(max_lag, len(s) - 1) + 1):
        p = s[:-k] * s[k:]; n = int(np.count_nonzero(p))
        if n < ORIENT_MIN_PAIRS: break
        A.append(float((p == 1).sum()) / n); N.append(n)
    return np.array(A), N


def contrast(A):
    """C(n) for n = 2 .. len(A) // 2 along the last axis of A (lags 1..L)"""
    L = A.shape[-1]; out = {}
    for n in range(2, L // 2 + 1):
        non = [k - 1 for k in range(1, 2 * n + 1) if k % n]
        out[n] = np.minimum(A[..., n - 1], A[..., 2 * n - 1]) - A[..., non].max(-1)
    return out


def periodic_test(s, seed):
    """the periodic orientation test (docstring 2). Returns a dict; order None when there is no call"""
    s = np.asarray(s, np.int8)[:ORIENT_MAX_TILES]; A, N = lag_agree(s); L = len(A)
    out = dict(order=None, p='', max_order_testable=L // 2, agree_lag1=round(float(A[0]), 4) if L else '', tiles_read=len(s))
    if L < 4: return out
    C = contrast(A); cand = [n for n in C if C[n] >= ORIENT_MIN_CONTRAST and min(A[n - 1], A[2 * n - 1]) >= ORIENT_MIN_AGREE]
    out['best_contrast'] = round(float(max(C.values())), 4)
    if not cand: return out
    cmax = max(C[n] for n in cand); n = min(x for x in cand if C[x] >= ORIENT_COMPARABLE * cmax)
    g = np.random.default_rng(seed); pos = np.nonzero(s)[0]; vals = s[pos]; S = np.zeros((ORIENT_PERM, len(s)), np.int8)
    S[:, pos] = g.permuted(np.tile(vals, (ORIENT_PERM, 1)), axis=1)
    An = np.empty((ORIENT_PERM, L))
    for k in range(1, L + 1): An[:, k - 1] = (S[:, :-k] * S[:, k:] == 1).sum(1) / N[k - 1]      # the uncertain positions are fixed, so the pair count is the same in every shuffle
    Cn = contrast(An); null = np.max(np.stack([Cn[x] for x in Cn], 1), 1); p = (1 + int((null >= C[n]).sum())) / (1 + ORIENT_PERM)
    out.update(candidate_order=n, p=round(p, 5), contrast=round(float(C[n]), 4), agree_at_order=round(float(A[n - 1]), 4), agree_at_2n=round(float(A[2 * n - 1]), 4))
    if p <= ORIENT_P_CALL:
        pat = ''
        for ph in range(n):
            v = s[ph::n]; v = v[v != 0]; pat += '?' if len(v) == 0 else '+' if v.sum() > 0 else '-' if v.sum() < 0 else '?'
        if '+' in pat and '-' in pat: out.update(order=n, pattern=pat)                      # a constant pattern is not an orientation unit
    return out


# ====================================================================================================== cut test
def _cut_purity(P):
    """best single-cut purity of each row of P (0/1 = minus/plus), cuts 1..m-1; the two sides take opposite strands"""
    m = P.shape[1]; cp = np.cumsum(P, 1, dtype=np.int32)[:, :-1]; j = np.arange(1, m)
    tot = cp[:, -1:] + P[:, -1:]; lp = cp; lm = j - lp; rp = tot - lp; rm = (m - j) - rp
    return np.maximum(lp + rm, lm + rp).max(1) / m


def best_cut(v):
    """best single cut of the confident orientations v (+1 / -1): (cut index, purity, left strand, right strand); the two sides have opposite majority"""
    v = np.asarray(v); m = len(v); cp = np.concatenate(([0], np.cumsum(v == 1))); j = np.arange(1, m)
    lp = cp[j]; lm = j - lp; rp = cp[m] - lp; rm = (m - j) - rp
    a = lp + rm; b = lm + rp                                   # left +, right -   |   left -, right +
    best = np.maximum(a, b); i = int(best.argmax())
    return int(j[i]), float(best[i]) / m, (1 if a[i] >= b[i] else -1), (-1 if a[i] >= b[i] else 1)


def cut_test(v, seed):
    """the cut test (docstring 2) on the confident orientations v. Returns a dict with the cut, both span purities and p_cut"""
    v = np.asarray(v, np.int8); m = len(v); j, pur, ls, rs = best_cut(v)
    pl = float((v[:j] == ls).mean()); pr = float((v[j:] == rs).mean())
    g = np.random.default_rng(seed); P = (v == 1).astype(np.int8); ge = 0
    for c0 in range(0, ORIENT_PERM, 200):                      # chunks: memory stays small on long runs
        k = min(200, ORIENT_PERM - c0); ge += int((_cut_purity(g.permuted(np.tile(P, (k, 1)), axis=1)) >= pur - 1e-12).sum())
    p = (1 + ge) / (1 + ORIENT_PERM)
    call = min(j, m - j) >= MIN_DOMAIN_COPIES and min(pl, pr) >= DOMAIN_SIDE_PURITY and p <= CUT_P_CALL
    return dict(cut=j, purity=pur, left=ls, right=rs, purity_left=pl, purity_right=pr, p_cut=round(p, 5), call=call)


def classify(starts, ends, o, seed):
    """the strand class of one run from its tiles in genomic order. o: +1 / -1 / 0 per tile. Returns a dict"""
    o = np.asarray(o, np.int8); n = len(o); ci = np.nonzero(o)[0]; v = o[ci]; m = len(v); npl = int((v == 1).sum()); nmi = m - npl
    R = dict(tiles=n, orient_confident=m, orient_plus=npl, orient_minus=nmi, minority_share_confident=round(min(npl, nmi) / m, 4) if m else '', n_flip_points=int((v[1:] != v[:-1]).sum()) if m else 0)
    if m < MIN_ORIENT_CLASS or (n - m) / max(n, 1) > MAX_UNCERTAIN_SHARE:
        R.update(strand_pattern_class='uncertain', class_reason=f'confident orientations {m} < {MIN_ORIENT_CLASS}' if m < MIN_ORIENT_CLASS else f'{n - m} of {n} tiles orientation_uncertain (> {MAX_UNCERTAIN_SHARE})'); return R
    if min(npl, nmi) == 0:
        R['strand_pattern_class'] = 'single_strand'; R['tested'] = m >= MIN_ORIENT_TEST; return R
    if m < MIN_ORIENT_TEST:                            # both strands, but too few confident tiles for the periodic and the cut test (controls start at 20 copies)
        R.update(strand_pattern_class='uncertain', class_reason=f'both strands among {m} confident orientations (< {MIN_ORIENT_TEST}): too few for the periodic and the cut test'); return R
    cuts =np.nonzero(v[1:] != v[:-1])[0] + 1; b0 = np.concatenate(([0], cuts)); b1 = np.concatenate((cuts, [m]))
    blocks = [(int(v[a]), int(starts[ci[a]]), int(ends[ci[b - 1]]), int(b - a)) for a, b in zip(b0, b1)]
    minority = 1 if npl < nmi else -1
    R.update(strand_blocks=';'.join(f"{'+' if s > 0 else '-'}:{a}-{b}:{c}" for s, a, b, c in blocks[:12]) + (f';... {len(blocks)} blocks' if len(blocks) > 12 else ''),
             flip_detail='isolated_copies' if max(c for s, a, b, c in blocks if s == minority) == 1 else 'blocks')
    T = periodic_test(o, seed); R['tested'] = True
    R.update(orientation_max_order_testable=T['max_order_testable'], orientation_agree_lag1=T['agree_lag1'], orientation_p=T.get('p', ''), orientation_contrast=T.get('contrast', T.get('best_contrast', '')),
             orientation_tiles_read=T['tiles_read'] if T['tiles_read'] < n else '')
    if T['order']:
        k = T['order']; d = np.asarray(starts[k:]) - np.asarray(starts[:-k]); q1, q3 = np.percentile(d, [25, 75])
        R.update(strand_pattern_class='periodic_orientation', orientation_order=k, orientation_pattern=T['pattern'], orientation_agree_at_order=T['agree_at_order'],
                 orientation_agree_at_2n=T['agree_at_2n'], orientation_unit_bp=int(round(float(np.median(d)))), orientation_unit_bp_iqr=f'{int(q1)}-{int(q3)}')
        return R
    X = cut_test(v, seed + 1); j = X['cut']
    R.update(cut_purity=round(X['purity'], 4), cut_purity_left=round(X['purity_left'], 4), cut_purity_right=round(X['purity_right'], 4), cut_p=X['p_cut'])
    if X['call']:
        a, b = int(ci[j - 1]), int(ci[j]); ls, rs = X['left'], X['right']
        R.update(strand_pattern_class='two_domains', domain_purity=round(X['purity'], 4), breakpoint_after_tile=a, breakpoint_left_end=int(ends[a]), breakpoint_right_start=int(starts[b]),
                 breakpoint_gap_bp=int(starts[b]) - int(ends[a]), breakpoint_uncertain_tiles_between=b - a - 1,
                 domain_left=f"{'+' if ls > 0 else '-'}:{int(starts[ci[0]])}-{int(ends[a])}:{j}copies", domain_right=f"{'+' if rs > 0 else '-'}:{int(starts[b])}-{int(ends[ci[-1]])}:{m - j}copies",
                 _cut=(a, b))
        return R
    R['strand_pattern_class'] = 'scattered_flips'; return R


# ====================================================================================================== controls
def _pattern(g, n):
    """a random +/- pattern of minimal period n (both strands present)"""
    while True:
        p = g.integers(0, 2, n) * 2 - 1
        if abs(p.sum()) == n: continue
        if any(n % d == 0 and np.array_equal(p, np.tile(p[:d], n // d)) for d in range(1, n)): continue
        return p


def o_specs(reps, tiers=O_TIERS):
    S = []
    def add(**k): k['control_id'] = '|'.join(str(k.get(x, '')) for x in ('type', 'unit_tier', 'copies', 'order_planted', 'error', 'plus_share', 'rep')); S.append(k)
    for ut in tiers:
        for n in O_COPIES:
            for o in O_ORDERS:
                for e in O_ERRORS:
                    for rep in range(reps): add(type='POS-orientation-unit', unit_tier=ut, copies=n, order_planted=o, error=e, rep=rep)
            for rep in range(reps):
                add(type='NEG-single-inversion', unit_tier=ut, copies=n, order_planted='', error=0.05, rep=rep); add(type='NEG-orientation-blocks', unit_tier=ut, copies=n, order_planted='', error=0.05, rep=rep)
                add(type='NEG-palindromic', unit_tier=ut, copies=n, order_planted='', error=0, rep=rep)
                for ps in (0.5, 0.7, 0.9): add(type='NEG-random-orientation', unit_tier=ut, copies=n, order_planted='', error=0, plus_share=ps, rep=rep)
        for n in (100, 300):
            for o in (3, 6):
                for rep in range(max(2, reps // 2)): add(type='POS-seqHOR-inverted-half', unit_tier=ut, copies=n, order_planted=o, error=0, rep=rep)
    return S


def run_o_control(spec):
    spec = dict(spec); g = np.random.default_rng(H.seed_of('O|' + spec['control_id'])); t = spec['type']; n = spec['copies']; lo, hi = H.UNIT_TIERS[spec.get('unit_tier') or 'M']
    L = int(g.integers(lo, hi + 1)); w = float(g.uniform(0.01, 0.05)); base = g.integers(0, 4, L).astype(np.uint8)
    if t == 'NEG-palindromic':
        h = base[:L // 2]; base = np.concatenate([h, (3 - h)[::-1]]).astype(np.uint8)                    # the monomer equals its own reverse complement
    slots = [base]; truth = np.ones(n, int)
    if t == 'POS-orientation-unit': pat = _pattern(g, spec['order_planted']); truth = np.tile(pat, n // len(pat) + 1)[:n]; spec['pattern_planted'] = ''.join('+' if x > 0 else '-' for x in pat)
    elif t in ('NEG-single-inversion', 'POS-seqHOR-inverted-half'):
        cut = n // 2 if t.startswith('POS') else int(n * g.uniform(0.3, 0.7)); truth[cut:] = -1; spec['cut_planted'] = cut
        if t.startswith('POS'): slots = H._slots(g, base, spec['order_planted'], 0.15, False)
    elif t == 'NEG-random-orientation' or t == 'NEG-palindromic': truth = np.where(g.random(n) < (spec.get('plus_share') or 0.5), 1, -1)
    elif t == 'NEG-orientation-blocks':
        truth = []; cur = 1
        while len(truth) < n: truth += [cur] * int(g.geometric(1 / 8.0)); cur = -cur
        truth = np.array(truth[:n])
    k = len(slots); cut = spec.get('cut_planted')
    def slot_of(i):                                     # an inversion reverses the order of the slots in the inverted span
        return slots[i % k] if (cut is None or i < cut) else slots[(k - 1 - (i - cut)) % k]
    consd = [H._str(x) for x in slots]; pal = [palin_id(c) for c in consd]; raws, oriented, strand, status, margin = [], [], [], [], []
    for i in range(n):
        sl = (i % k) if (cut is None or i < cut) else ((k - 1 - (i - cut)) % k)
        c = H._str(H._mut(g, slot_of(i), w)); raw = rc(c) if truth[i] < 0 else c
        s, mg, st = orient_copy(raw, consd[sl], pal[sl]); raws.append(raw); oriented.append(rc(raw) if s < 0 else raw); strand.append(s); status.append(st); margin.append(mg)
    e = spec.get('error') or 0
    for i in np.nonzero(g.random(n) < e)[0]:            # half of the errors: wrong strand written with a high margin; half: an uncertain copy
        if g.random() < 0.5: strand[i] = -strand[i]
        else: status[i] = 'ambiguous'; margin[i] = 1.0
    starts = np.concatenate(([0], np.cumsum([len(r) for r in raws])))[:-1]; ends = starts + np.array([len(r) for r in raws])
    o = [confident(s, st, mg, 1) for s, st, mg in zip(strand, status, margin)]
    R = classify(starts, ends, o, H.seed_of('O|' + spec['control_id'], 1)); cls = R['strand_pattern_class']
    spec.update(monomer_bp=L, within_div=round(w, 4), strand_pattern_class=cls, called='yes' if cls == 'periodic_orientation' else 'no', called_two_domains='yes' if cls == 'two_domains' else 'no',
                orientation_order=R.get('orientation_order', ''), orientation_pattern=R.get('orientation_pattern', ''), orient_confident=R['orient_confident'], orientation_p=R.get('orientation_p', ''),
                orientation_contrast=R.get('orientation_contrast', ''), orientation_unit_bp=R.get('orientation_unit_bp', ''), cut_purity=R.get('cut_purity', ''), cut_purity_left=R.get('cut_purity_left', ''),
                cut_purity_right=R.get('cut_purity_right', ''), cut_p=R.get('cut_p', ''), breakpoint_after_tile=R.get('breakpoint_after_tile', ''))
    cut_ok = cls == 'two_domains' and cut is not None and abs(R['breakpoint_after_tile'] + 1 - cut) <= CUT_TOL_COPIES
    if t in CUT_POS: spec['cut_recovered'] = 'yes' if cut_ok else 'no'
    if t.startswith('POS-orientation'):
        spec['recovered'] = 'yes' if R.get('orientation_order') == spec['order_planted'] else 'no'; spec['unit_bp_planted'] = int(round(float(np.mean(np.asarray(starts[spec['order_planted']:]) - np.asarray(starts[:-spec['order_planted']])))))
        spec['class_expected'] = spec['recovered']
    elif t == 'NEG-palindromic': spec['class_expected'] = 'yes' if cls == 'uncertain' else 'no'
    elif t == 'NEG-single-inversion': spec['class_expected'] = 'yes' if cut_ok else 'no'
    elif t == 'NEG-orientation-blocks': spec['class_expected'] = 'yes' if cls in ('scattered_flips', 'two_domains') else 'no'     # a short array can hold just two blocks
    elif t.startswith('NEG'): spec['class_expected'] = 'yes' if cls in ('scattered_flips', 'single_strand') else 'no'               # a + share of 0.9 on 20 copies can be one strand
    else:                                               # sequence HOR with an inverted half: the sequence reading on the whole array and on each span
        us = [True] * n; so = []
        for nm, a, b in (('whole', 0, n), ('left', 0, cut), ('right', cut, n)):
            r, _, _ = H.analyse_chain(spec['control_id'] + '#' + nm, list(starts[a:b]), list(ends[a:b]), us[a:b], oriented[a:b], lambda x, y: '')
            so.append(r.get('hor_order', ''))
        spec.update(seq_order_whole=so[0], seq_order_left_domain=so[1], seq_order_right_domain=so[2], recovered='yes' if so == [spec['order_planted']] * 3 else 'no', class_expected='yes' if cut_ok else 'no')
    return spec


O_CONTROL_COLS = ['control_id', 'type', 'unit_tier', 'copies', 'order_planted', 'error', 'plus_share', 'rep', 'monomer_bp', 'within_div', 'pattern_planted', 'cut_planted', 'unit_bp_planted', 'orient_confident',
                  'strand_pattern_class', 'class_expected', 'called', 'recovered', 'called_two_domains', 'cut_recovered', 'orientation_order', 'orientation_pattern', 'orientation_p', 'orientation_contrast',
                  'orientation_unit_bp', 'cut_purity', 'cut_purity_left', 'cut_purity_right', 'cut_p', 'breakpoint_after_tile', 'seq_order_whole', 'seq_order_left_domain', 'seq_order_right_domain']


def o_power(C):
    """power per cell, false calls, method_validation per unit tier for METHOD and METHOD_CUT. C: control rows (strings or values)"""
    S = lambda r, k: str(r.get(k, '')); T = lambda r: S(r, 'unit_tier') or 'M'; cells = collections.defaultdict(list); ccells = collections.defaultdict(list)
    for r in C:
        if S(r, 'type') == 'POS-orientation-unit': cells[(T(r), int(r['copies']), int(r['order_planted']), float(r['error']))].append(r)
        if S(r, 'type') in CUT_POS: ccells[(T(r), S(r, 'type'), int(r['copies']))].append(r)
    P = [dict(unit_tier=ut, copies=n, order=o, error=e, n=len(rs), recovered=sum(S(r, 'recovered') == 'yes' for r in rs), power=round(sum(S(r, 'recovered') == 'yes' for r in rs) / len(rs), 3),
              called_other_order=sum(S(r, 'called') == 'yes' and S(r, 'recovered') != 'yes' for r in rs), reference_cell='yes' if n >= O_REFERENCE['copies_min'] else '') for (ut, n, o, e), rs in sorted(cells.items())]
    PC = [dict(unit_tier=ut, type=t, copies=n, n=len(rs), cut_recovered=sum(S(r, 'cut_recovered') == 'yes' for r in rs), power=round(sum(S(r, 'cut_recovered') == 'yes' for r in rs) / len(rs), 3),
               reference_cell='yes' if n >= O_REFERENCE['copies_min'] else '') for (ut, t, n), rs in sorted(ccells.items())]
    SUM = []; val = {}; cval = {}
    for ut in sorted({T(r) for r in C}):
        ref = [p for p in P if p['unit_tier'] == ut and p['reference_cell']]; pn = sum(p['n'] for p in ref); pr = sum(p['recovered'] for p in ref)
        neg = [r for r in C if S(r, 'type').startswith('NEG-') and T(r) == ut]; nc = sum(S(r, 'called') == 'yes' for r in neg); val[ut] = ES.method_validation(pr, pn, nc, len(neg))
        cref = [p for p in PC if p['unit_tier'] == ut and p['reference_cell']]; cpn = sum(p['n'] for p in cref); cpr = sum(p['cut_recovered'] for p in cref)
        cneg = [r for r in C if S(r, 'type') in CUT_NEG and T(r) == ut]; cnc = sum(S(r, 'called_two_domains') == 'yes' for r in cneg); cval[ut] = ES.method_validation(cpr, cpn, cnc, len(cneg))
        SUM += [dict(unit_tier=ut, method=METHOD, set='POS-orientation-unit reference cells', n=pn, called_or_recovered=pr, rate=round(pr / pn, 4) if pn else '', limit=f'>= {ES.MIN_POWER}', method_validation=val[ut]),
                dict(unit_tier=ut, method=METHOD, set='NEG- all types (called periodic)', n=len(neg), called_or_recovered=nc, rate=round(nc / len(neg), 4) if neg else '', limit=f'<= {ES.MAX_FALSE}', method_validation=val[ut]),
                dict(unit_tier=ut, method=METHOD_CUT, set='cut known answer (single inversion, inverted half) reference cells', n=cpn, called_or_recovered=cpr, rate=round(cpr / cpn, 4) if cpn else '', limit=f'>= {ES.MIN_POWER}', method_validation=cval[ut]),
                dict(unit_tier=ut, method=METHOD_CUT, set='cut negatives (random orientation, palindromic, orientation unit) called two_domains', n=len(cneg), called_or_recovered=cnc, rate=round(cnc / len(cneg), 4) if cneg else '', limit=f'<= {ES.MAX_FALSE}', method_validation=cval[ut])]
        for t in sorted({S(r, 'type') for r in C if T(r) == ut}):
            rs = [r for r in C if S(r, 'type') == t and T(r) == ut]; key = 'called' if t.startswith('NEG-') else 'recovered'; k = sum(S(r, key) == 'yes' for r in rs)
            SUM.append(dict(unit_tier=ut, method=METHOD, set=t, n=len(rs), called_or_recovered=k, rate=round(k / len(rs), 4), limit='', method_validation='', class_as_expected=sum(S(r, 'class_expected') == 'yes' for r in rs),
                            called_two_domains=sum(S(r, 'called_two_domains') == 'yes' for r in rs), classes=';'.join(f'{a}:{b}' for a, b in sorted(collections.Counter(S(r, 'strand_pattern_class') for r in rs).items()))))
    meth = dict(method=METHOD, method_validation=val, method_cut=METHOD_CUT, method_validation_cut=cval, min_power=ES.MIN_POWER, max_false=ES.MAX_FALSE, reference_cells=O_REFERENCE, n_controls=len(C),
                constants={k: v for k, v in globals().items() if k.isupper() and isinstance(v, (int, float, tuple, dict, str)) and not k.startswith('_') and not k.startswith('A_') and k != 'HERE'})
    return P, PC, SUM, meth


SUM_COLS = ['unit_tier', 'method', 'set', 'n', 'called_or_recovered', 'rate', 'limit', 'method_validation', 'class_as_expected', 'called_two_domains', 'classes']


def write_o_controls(dest, out):
    H.write(os.path.join(dest, 'hor_strand_controls.tsv'), out, O_CONTROL_COLS); P, PC, SUM, meth = o_power(out)
    H.write(os.path.join(dest, 'hor_strand_power.tsv'), P, ['unit_tier', 'copies', 'order', 'error', 'n', 'recovered', 'power', 'called_other_order', 'reference_cell'])
    H.write(os.path.join(dest, 'hor_strand_cut_power.tsv'), PC, ['unit_tier', 'type', 'copies', 'n', 'cut_recovered', 'power', 'reference_cell'])
    H.write(os.path.join(dest, 'hor_strand_controls_summary.tsv'), SUM, SUM_COLS)
    json.dump(meth, open(os.path.join(dest, 'hor_strand_method.json'), 'w'), indent=1, sort_keys=True)
    return SUM, meth


def cmd_controls(a):
    os.makedirs(a.dest, exist_ok=True); t0 = time.time(); specs = o_specs(a.reps); ids = [s['control_id'] for s in specs]; assert len(set(ids)) == len(ids)
    cp = CK.Checkpoint(a.dest, 'hor_strand_controls', dict(reps=a.reps, code=H.code_fingerprint(('hor_strand_v50.py', 'hor_detect_v50.py', '62_hor_detect.py', 'evidence_status.py'))), fresh=a.fresh)
    todo = [s for s in specs if not cp.done(s['control_id'])]
    print(f'orientation controls: {len(specs)} arrays ({len(specs) - len(todo)} already saved)', flush=True)
    for k, s in enumerate(todo):
        cp.save(s['control_id'], H.native(run_o_control(s)))
        if k % 500 == 0: print(f'  {k} / {len(todo)}  {time.time() - t0:.0f} s', flush=True)
    out = [cp.get(i) for i in ids]; SUM, meth = write_o_controls(a.dest, out); cp.finish()
    for s in SUM: print(' ', s['unit_tier'], s['method'], s['set'], s['n'], s['called_or_recovered'], s['rate'], s['method_validation'], s.get('classes', ''))
    print(f'orientation controls done in {time.time() - t0:.0f} s; method_validation {meth["method_validation"]}; cut {meth["method_validation_cut"]}')
    a_controls(a)


# ====================================================================================================== array-level reading (added 2026-11-27)
# 6 ARRAY LEVEL (method A_METHOD). The array unit is the step-02 array (catalogue array_id_v46) cut into gap segments: catalogue
#   array_id (an array split at an assembly gap carries '~g<n>') and, in addition, a new segment wherever an assembly gap lies
#   between two runs; segments are never joined across an assembly gap. Along a segment: the ELEMENTS in genomic order = the spans of
#   each run from its per-run class (single_strand: one span with its strand; two_domains: the two spans, the untiled bp at the
#   breakpoint as an element; scattered_flips: a 'mixed' span; uncertain: a '?' span) and between two runs the interruption of the
#   59e table (class, TE label, bp) or, without one, the untiled bp. FLIP POINT = midpoint between two consecutive spans of known,
#   opposite strand ('mixed' and '?' spans are skipped, flagged in flip_through_unknown).
#   Tests, each with its own null and its own question:
#   (a) unit: are the flip points of one type (+- or -+, the more frequent) regularly spaced along the segment? statistic = CV of the
#       distances between successive flips of that type (each distance divided by its nearest whole number of median distances, so
#       a flip hidden behind a run of uncertain orientation is a missed unit, not an irregular gap); null = the spans in random order
#       (span lengths kept, the gaps between span slots kept), A_PERM draws; p = share of draws with at least as many flips of that
#       type AND a CV at most the observed one. Call at p <= A_P_CALL_UNIT (0.005; set 2026-11-27 after the first array controls:
#       at 0.01 NEG-array-random-order was called in 6 of 90 arrays, all POS- reference arrays had p <= 0.002); also needs >= A_MIN_FLIPS flips of the type.
#       array_orientation_unit_bp = median distance; composition = most frequent element string between two successive flips.
#   (b) insertion: do flip points lie near an interruption (59e) more than random positions in the tiled bp of the segment?
#       statistic = flips within max(A_NEAR_MIN, 2 x unit bp) of an interruption; null = the same number of positions drawn uniformly
#       over the tiled bp (the span intervals); p = share of draws with count >= observed. Needs >= A_MIN_FLIPS_B flips.
#   (c) block: are the minority-strand spans more alike to each other than random windows of the same copy number taken from the
#       majority-strand spans of the same segment? statistic = median pairwise identity (edlib, 1 - edit distance / longer length)
#       of the concatenated oriented copy sequences (step 03 stores them oriented); null = A_BLOCK_DRAWS draws of random windows.
#       Needs >= A_MIN_MINOR minority spans and a majority span long enough for each window.
#   Array class (array_pattern_class): uncertain (no span of known strand) | single_strand | one_flip | periodic_orientation_unit
#   (test a called) | irregular_flips. Statuses through evidence_status, one per test, with the power of its cell in the array
#   controls (A_* constants; tables hor_strand_array_*.tsv, hor_strand_array_method.json).
A_METHOD = 'strand_array_v50'
A_MIN_FLIPS = 4; A_MIN_FLIPS_B = 3; A_MIN_MINOR = 3
A_PERM = 1000; A_P_CALL = 0.01; A_P_CALL_UNIT = 0.005; A_BLOCK_DRAWS = 200; A_MAX_SPANS_C = 20; A_SPAN_MAX_BP = 5000; A_NEAR_MIN = 500
A_UNIT_TOL = 0.10; A_ERR = 0.03; A_W = 0.03; A_DUNIT = 0.01; A_INS_BP = 5000
A_K = (4, 8, 15); A_N0 = (20, 40); A_M0 = (3, 6, 12); A_REF = dict(k_min=8, m0_min=6)
A_TYPES = ('POS-array-unit', 'NEG-array-random-order', 'NEG-array-single-inversion', 'NEG-array-random-flips')
A_TESTS = ('unit', 'insertion', 'block')
A_NEG = {'unit': ('NEG-array-random-order', 'NEG-array-single-inversion', 'NEG-array-random-flips'),
         'insertion': ('NEG-array-single-inversion', 'NEG-array-random-flips'), 'block': ('NEG-array-single-inversion', 'NEG-array-random-flips')}


def run_spans(R, s0, e0, rid=''):
    """the elements of one run from its per-run class row R (classify output or a hor_strand row)"""
    cls = R.get('strand_pattern_class')
    def parse(x):
        sd, rng, c = str(x).split(':'); a, b = rng.split('-'); return dict(kind='span', strand=sd, start=int(a), end=int(b), copies=int(c.replace('copies', '')), run_id=rid)
    if cls == 'two_domains':
        L, Rr = parse(R['domain_left']), parse(R['domain_right']); out = [L]
        if Rr['start'] > L['end']: out.append(dict(kind='ins', start=L['end'], end=Rr['start'], bp=Rr['start'] - L['end'], label='untiled_at_breakpoint', te=''))
        return out + [Rr]
    if cls == 'single_strand':
        sd = '+' if int(R.get('orient_plus') or 0) > 0 else '-'
        return [dict(kind='span', strand=sd, start=s0, end=e0, copies=int(R.get('orient_confident') or 0), run_id=rid)]
    return [dict(kind='span', strand='mixed' if cls == 'scattered_flips' else '?', start=s0, end=e0, copies=int(R.get('orient_confident') or 0), run_id=rid)]


def _flip_pos(st, en, sd):
    """flip positions by type from spans in order (start, end, strand); unknown strands skipped"""
    out = {'+-': [], '-+': []}; last = None
    for s, e, d in zip(st, en, sd):
        if d not in ('+', '-'): continue
        if last is not None and last[1] != d: out[last[1] + d].append((last[0] + s) / 2)
        last = (e, d)
    return out


def _cv(p):
    """CV of the distances between successive flips, each distance first divided by its nearest whole number of median distances
    (a unit whose flip was not seen, e.g. behind a run of uncertain orientation, counts as two units, not as an irregular gap)"""
    d = np.diff(np.asarray(p, float))
    if len(d) < 2: return float('inf')
    m = float(np.median(d))
    if m <= 0: return float('inf')
    r = d / np.maximum(1, np.round(d / m)); return float(r.std() / r.mean())


def _pid(x, y):
    if not x or not y: return 0.0
    return 1 - edlib.align(x, y, mode='NW')['editDistance'] / max(len(x), len(y))


def _med_pair(seqs): return float(np.median([_pid(seqs[i], seqs[j]) for i in range(len(seqs)) for j in range(i + 1, len(seqs))]))


def array_tests(E, span_tiles, unit_bp, seed):
    """the array-level reading of one segment. E: elements in genomic order; span_tiles(span) -> list of oriented copy sequences of
    the span (None when sequences are not loaded). Returns (row dict, unit rows)"""
    S = [e for e in E if e['kind'] == 'span']; I = [e for e in E if e['kind'] == 'ins']; known = [e for e in S if e['strand'] in ('+', '-')]
    cp_ = sum(e['copies'] for e in known if e['strand'] == '+'); cm_ = sum(e['copies'] for e in known if e['strand'] == '-')
    st = [e['start'] for e in S]; en = [e['end'] for e in S]; sd = [e['strand'] for e in S]; F = _flip_pos(st, en, sd)
    nf = len(F['+-']) + len(F['-+']); R = dict(spans=len(S), spans_plus=sum(e['strand'] == '+' for e in S), spans_minus=sum(e['strand'] == '-' for e in S),
                                              spans_unknown=sum(e['strand'] not in ('+', '-') for e in S), copies_plus=cp_, copies_minus=cm_, interruptions=len(I), n_flips=nf,
                                              flips_plus_minus=len(F['+-']), flips_minus_plus=len(F['-+']))
    R['flip_through_unknown'] = sum(1 for j in range(1, len(S)) if S[j]['strand'] in ('+', '-') and S[j - 1]['strand'] not in ('+', '-'))
    R['array_pattern_class'] = 'uncertain' if not known else 'single_strand' if nf == 0 else 'one_flip' if nf == 1 else 'irregular_flips'
    g = np.random.default_rng(seed); units = []
    # ---- (a) unit
    t = '+-' if len(F['+-']) >= len(F['-+']) else '-+'; P = F[t]; R.update(unit_flip_type=t, unit_tested='no', unit_p='')
    if len(P) >= A_MIN_FLIPS:
        obs = _cv(P); L = np.array(en) - np.array(st); G = np.array(st[1:]) - np.array(en[:-1]); ok = 0
        for _ in range(A_PERM):
            o = g.permutation(len(S)); Lp = L[o]; s2 = st[0] + np.concatenate(([0], np.cumsum(Lp[:-1] + G))); e2 = s2 + Lp
            q = _flip_pos(s2, e2, [sd[i] for i in o])[t]
            if len(q) >= len(P) and _cv(q) <= obs + 1e-12: ok += 1               # as extreme = at least as many flips of the type AND at most the observed CV
        p = (1 + ok) / (1 + A_PERM); R.update(unit_tested='yes', unit_flip_cv=round(obs, 4), unit_p=round(p, 5))
        if p <= A_P_CALL_UNIT:
            d = np.diff(P); ub = int(round(float(np.median(d)))); q1, q3 = np.percentile(d, [25, 75]); sigs = []
            for i in range(len(P) - 1):
                el = [e for e in E if P[i] <= (e['start'] + e['end']) / 2 < P[i + 1]]
                sig = []
                for e in el:
                    x = e['strand'] if e['kind'] == 'span' else ('ins:' + (e['te'] or e['label']))
                    if not sig or sig[-1] != x: sig.append(x)
                pc = sum(e['copies'] for e in el if e['kind'] == 'span' and e['strand'] == '+'); mc = sum(e['copies'] for e in el if e['kind'] == 'span' and e['strand'] == '-')
                ib = sum(e['bp'] for e in el if e['kind'] == 'ins'); sigs.append('|'.join(sig))
                units.append(dict(unit_index=i + 1, unit_start=int(P[i]), unit_end=int(P[i + 1]), unit_bp=int(P[i + 1] - P[i]), composition='|'.join(sig), copies_plus=pc, copies_minus=mc,
                                  insertion_bp=ib, insertion_labels=';'.join(sorted({(e['label'] + (':' + e['te'] if e['te'] else '')) for e in el if e['kind'] == 'ins'}))))
            comp, nc = collections.Counter(sigs).most_common(1)[0]
            R.update(array_pattern_class='periodic_orientation_unit', array_orientation_unit_bp=ub, array_orientation_unit_bp_iqr=f'{int(q1)}-{int(q3)}', array_orientation_units=len(P) - 1,
                     array_unit_composition=comp, array_unit_composition_share=round(nc / len(sigs), 3),
                     array_unit_copies_plus=int(np.median([u['copies_plus'] for u in units])), array_unit_copies_minus=int(np.median([u['copies_minus'] for u in units])),
                     array_unit_insertion_bp=int(np.median([u['insertion_bp'] for u in units])))
    # ---- (b) insertion
    allf = sorted(F['+-'] + F['-+']); W = max(A_NEAR_MIN, 2 * unit_bp); R.update(insertion_tested='no', insertion_p='', insertion_window_bp=W)
    ints = [(e['start'], e['end']) for e in I if e['label'] != 'untiled_at_breakpoint' and not e['label'].startswith('untiled')]
    if len(allf) >= A_MIN_FLIPS_B and ints:
        a_ = np.array([x for x, _ in ints], float); b_ = np.array([y for _, y in ints], float)
        def near(pos):
            pos = np.asarray(pos, float)[:, None]; return int((np.maximum(0, np.maximum(a_[None, :] - pos, pos - b_[None, :])).min(1) <= W).sum())
        obs = near(allf); lens = np.array(en, float) - np.array(st, float); cum = np.concatenate(([0], np.cumsum(lens))); tot = cum[-1]; ge = 0
        lab = collections.Counter()
        for f in allf:
            dd = [(max(0, x - f, f - y), e) for (x, y), e in zip(ints, [e for e in I if not e['label'].startswith('untiled')])]
            dmin, e = min(dd, key=lambda z: z[0])
            if dmin <= W: lab[e['label'] + (':' + e['te'] if e['te'] else '')] += 1
        if tot > 0:
            for _ in range(A_PERM):
                u = g.random(len(allf)) * tot; k = np.searchsorted(cum, u, side='right') - 1; ge += near(np.array(st, float)[k] + (u - cum[k])) >= obs
            R.update(insertion_tested='yes', flips_near_interruption=obs, insertion_p=round((1 + ge) / (1 + A_PERM), 5), flip_interruption_labels=';'.join(f'{k}x{v}' for k, v in lab.most_common()))
    # ---- (c) block
    R.update(block_tested='no', block_p='')
    if known and span_tiles is not None:
        mino = '-' if cm_ < cp_ else '+'; ms = [e for e in known if e['strand'] == mino][:A_MAX_SPANS_C]; maj = [span_tiles(e) for e in known if e['strand'] != mino]
        if len(ms) >= A_MIN_MINOR:
            tiles = [span_tiles(e) for e in ms]; ks = [len(x) for x in tiles]
            if all(k_ > 0 for k_ in ks) and all(any(len(m) >= k_ for m in maj) for k_ in ks):
                cat_ = lambda x: ''.join(x)[:A_SPAN_MAX_BP]; obs = _med_pair([cat_(x) for x in tiles]); nul = []
                for _ in range(A_BLOCK_DRAWS):
                    w_ = []
                    for k_ in ks:
                        c_ = [m for m in maj if len(m) >= k_]; m = c_[int(g.integers(0, len(c_)))]; o = int(g.integers(0, len(m) - k_ + 1)); w_.append(cat_(m[o:o + k_]))
                    nul.append(_med_pair(w_))
                p = (1 + sum(x >= obs - 1e-12 for x in nul)) / (1 + A_BLOCK_DRAWS)
                R.update(block_tested='yes', minority_strand=mino, minority_spans_compared=len(ms), inverted_block_identity=round(obs, 4), random_window_identity=round(float(np.median(nul)), 4), block_p=round(p, 5),
                         minority_span_copies_median=int(np.median(ks)))
    R['minority_span_copies_median'] = R.get('minority_span_copies_median') or (int(np.median([e['copies'] for e in known if e['strand'] == ('-' if cm_ < cp_ else '+')])) if known and cp_ and cm_ else '')
    return R, units


# ---- array controls
def a_specs(reps, ks=A_K, n0s=A_N0, m0s=A_M0):
    S = []
    def add(**k): k['control_id'] = '|'.join(str(k.get(x, '')) for x in ('type', 'k', 'n0', 'm0', 'rep')); S.append(k)
    for k in ks:
        for n0 in n0s:
            for m0 in m0s:
                for rep in range(reps):
                    add(type='POS-array-unit', k=k, n0=n0, m0=m0, rep=rep); add(type='NEG-array-random-order', k=k, n0=n0, m0=m0, rep=rep); add(type='NEG-array-random-flips', k=k, n0=n0, m0=m0, rep=rep)
            for rep in range(reps): add(type='NEG-array-single-inversion', k=k, n0=n0, m0='', rep=rep)
    return S


def a_build(spec):
    """synthetic array: list of blocks ('span', strand, [oriented copy seqs]) / ('ins', bp); deterministic from control_id"""
    g = np.random.default_rng(H.seed_of('A|' + spec['control_id'])); t = spec['type']; k, n0, m0 = spec['k'], spec['n0'], spec['m0'] or 6
    L = int(g.integers(150, 251)); base = g.integers(0, 4, L).astype(np.uint8); mut = lambda x, d: H._str(H._mut(g, x, d))
    tplus = [H._mut(g, base, A_W) for _ in range(int(n0 * 1.2) + 1)]; tminus = [H._mut(g, base, A_W) for _ in range(m0 + 1)]   # one template unit: its + and - copies
    blocks = []; ins = lambda: ('ins', int(A_INS_BP * g.uniform(0.9, 1.1)))
    if t in ('POS-array-unit', 'NEG-array-random-order'):
        spans = []
        for u in range(k):
            n = max(5, int(round(n0 * g.uniform(0.8, 1.2)))); m = max(2, m0 + int(g.integers(-1, 2)))
            spans.append(('span', '+', [H._str(H._mut(g, c, A_DUNIT)) for c in tplus[-n:]])); spans.append(('span', '-', [H._str(H._mut(g, c, A_DUNIT)) for c in tminus[-m:]]))
        if t == 'NEG-array-random-order': spans = [spans[i] for i in g.permutation(len(spans))]
        for i, s in enumerate(spans):
            blocks.append(s)
            if i % 2 == 1 and i < len(spans) - 1: blocks.append(ins())                       # an insertion after every second span slot
    else:
        tot = int(k * (n0 + m0)); cps = [mut(base, A_W) for _ in range(tot)]
        if t == 'NEG-array-single-inversion': cut = int(tot * g.uniform(0.3, 0.7)); sd = ['+'] * cut + ['-'] * (tot - cut)
        else:
            sd = []; cur = '+'
            while len(sd) < tot: sd += [cur] * int(g.geometric(1.0 / (1.5 * (n0 + m0)))); cur = '-' if cur == '+' else '+'   # blocks of random length, mean 1.5 units
            sd = sd[:tot]
        pos = sorted(g.choice(np.arange(1, tot), size=k - 1, replace=False).tolist()); i0 = 0
        for p_ in pos + [tot]:
            j = i0
            while j < p_:
                j2 = j
                while j2 < p_ and sd[j2] == sd[j]: j2 += 1
                blocks.append(('span', sd[j], cps[j:j2])); j = j2
            if p_ < tot: blocks.append(ins())
            i0 = p_
    return blocks, g


def a_layout(blocks, g, seed):
    """copies laid out with coordinates, runs between insertions classified by the per-run reading (with A_ERR orientation errors).
    Returns elements E and the tile list [(start, end, seq)] for the span sequences"""
    E = []; tiles = []; pos = 0; run = []
    def close(run):
        if not run: return
        st_ = [x[0] for x in run]; en_ = [x[1] for x in run]; o = []
        for _, _, sdx, _ in run:
            v = 1 if sdx == '+' else -1; r_ = g.random()
            o.append(0 if r_ < A_ERR / 2 else (-v if r_ < A_ERR else v))
        R = classify(st_, en_, o, seed + len(E)); E.extend(run_spans(R, st_[0], en_[-1], f'r{len(E)}'))
    for b in blocks:
        if b[0] == 'ins':
            close(run); run = []; E.append(dict(kind='ins', start=pos, end=pos + b[1], bp=b[1], label='TE_insertion', te='synthetic')); pos += b[1]; continue
        for c in b[2]:
            run.append((pos, pos + len(c), b[1], c)); tiles.append((pos, pos + len(c), c)); pos += len(c)
    close(run)
    return E, tiles


def tiles_in(tiles_sorted, starts_sorted, sp):
    i = bisect.bisect_left(starts_sorted, sp['start']); out = []
    while i < len(tiles_sorted) and tiles_sorted[i][0] < sp['end']:
        if tiles_sorted[i][1] <= sp['end']: out.append(tiles_sorted[i][2])
        i += 1
    return out


def run_a_control(spec):
    spec = dict(spec); blocks, g = a_build(spec); seed = H.seed_of('A|' + spec['control_id'], 2); E, tiles = a_layout(blocks, g, seed)
    tiles.sort(); ss = [x[0] for x in tiles]; R, U = array_tests(E, lambda sp: tiles_in(tiles, ss, sp), int(np.median([x[1] - x[0] for x in tiles])), seed)
    planted = ''
    if spec['type'] == 'POS-array-unit':                 # mean unit = satellite bp per unit + mean insertion bp
        ib = [b[1] for b in blocks if b[0] == 'ins']; planted = int(round(sum(sum(len(c) for c in b[2]) for b in blocks if b[0] == 'span') / spec['k'] + (np.mean(ib) if ib else 0)))
    spec.update({k: R.get(k, '') for k in ('array_pattern_class', 'n_flips', 'flips_plus_minus', 'flips_minus_plus', 'spans_unknown', 'unit_tested', 'unit_p', 'unit_flip_cv', 'array_orientation_unit_bp',
                                           'array_unit_composition', 'insertion_tested', 'insertion_p', 'flips_near_interruption', 'block_tested', 'block_p', 'inverted_block_identity', 'random_window_identity',
                                           'minority_span_copies_median')})
    spec['unit_bp_planted'] = planted
    spec['unit_called'] = 'yes' if spec['array_pattern_class'] == 'periodic_orientation_unit' else 'no'
    spec['insertion_called'] = 'yes' if spec['insertion_p'] != '' and spec['insertion_p'] <= A_P_CALL else 'no'
    spec['block_called'] = 'yes' if spec['block_p'] != '' and spec['block_p'] <= A_P_CALL else 'no'
    if spec['type'] == 'POS-array-unit':
        spec['unit_recovered'] = 'yes' if (spec['unit_called'] == 'yes' and abs(spec['array_orientation_unit_bp'] - planted) <= A_UNIT_TOL * planted) else 'no'
        spec['insertion_recovered'] = spec['insertion_called']; spec['block_recovered'] = spec['block_called']
    return spec


A_CONTROL_COLS = ['control_id', 'type', 'k', 'n0', 'm0', 'rep', 'unit_bp_planted', 'array_pattern_class', 'n_flips', 'flips_plus_minus', 'flips_minus_plus', 'spans_unknown', 'unit_tested', 'unit_flip_cv', 'unit_p',
                  'unit_called', 'unit_recovered', 'array_orientation_unit_bp', 'array_unit_composition', 'insertion_tested', 'flips_near_interruption', 'insertion_p', 'insertion_called', 'insertion_recovered',
                  'block_tested', 'inverted_block_identity', 'random_window_identity', 'block_p', 'block_called', 'block_recovered', 'minority_span_copies_median']


def a_power(C):
    """power per cell (k x n0 x m0) and per test, false calls per NEG- type, method_validation per test"""
    S = lambda r, k: str(r.get(k, '')); cells = collections.defaultdict(list)
    for r in C:
        if S(r, 'type') == 'POS-array-unit': cells[(int(r['k']), int(r['n0']), int(r['m0']))].append(r)
    P = []
    for (k, n0, m0), rs in sorted(cells.items()):
        d = dict(k=k, n0=n0, m0=m0, n=len(rs), reference_cell='yes' if (k >= A_REF['k_min'] and m0 >= A_REF['m0_min']) else '')
        for t in A_TESTS: x = sum(S(r, f'{t}_recovered') == 'yes' for r in rs); d[f'{t}_recovered'] = x; d[f'{t}_power'] = round(x / len(rs), 3)
        P.append(d)
    SUM = []; val = {}
    for t in A_TESTS:
        ref = [p for p in P if p['reference_cell']]; pn = sum(p['n'] for p in ref); pr = sum(p[f'{t}_recovered'] for p in ref)
        neg = [r for r in C if S(r, 'type') in A_NEG[t]]; nc = sum(S(r, f'{t}_called') == 'yes' for r in neg); val[t] = ES.method_validation(pr, pn, nc, len(neg))
        SUM.append(dict(test=t, set='POS-array-unit reference cells', n=pn, called_or_recovered=pr, rate=round(pr / pn, 4) if pn else '', limit=f'>= {ES.MIN_POWER}', method_validation=val[t]))
        SUM.append(dict(test=t, set='NEG- ' + ', '.join(A_NEG[t]), n=len(neg), called_or_recovered=nc, rate=round(nc / len(neg), 4) if neg else '', limit=f'<= {ES.MAX_FALSE}', method_validation=val[t]))
        for ty in A_TYPES:
            rs = [r for r in C if S(r, 'type') == ty]
            if rs:
                key = f'{t}_recovered' if ty.startswith('POS') else f'{t}_called'; x = sum(S(r, key) == 'yes' for r in rs)
                SUM.append(dict(test=t, set=ty, n=len(rs), called_or_recovered=x, rate=round(x / len(rs), 4), limit='', method_validation='',
                                classes=';'.join(f'{a}:{b}' for a, b in sorted(collections.Counter(S(r, 'array_pattern_class') for r in rs).items()))))
    meth = dict(method=A_METHOD, method_validation=val, min_power=ES.MIN_POWER, max_false=ES.MAX_FALSE, reference_cells=A_REF, n_controls=len(C),
                constants={k: v for k, v in globals().items() if k.startswith('A_') and isinstance(v, (int, float, tuple, dict, str))})
    return P, SUM, meth


def a_controls(a):
    t0 = time.time(); specs = a_specs(max(1, a.reps // 2)); ids = [s['control_id'] for s in specs]; assert len(set(ids)) == len(ids)
    cp = CK.Checkpoint(a.dest, 'hor_strand_array_controls', dict(reps=a.reps, code=H.code_fingerprint(('hor_strand_v50.py', 'hor_detect_v50.py', 'evidence_status.py'))), fresh=a.fresh)
    todo = [s for s in specs if not cp.done(s['control_id'])]; print(f'array controls: {len(specs)} arrays ({len(specs) - len(todo)} already saved)', flush=True)
    for k, s in enumerate(todo):
        cp.save(s['control_id'], H.native(run_a_control(s)))
        if k % 100 == 0: print(f'  {k} / {len(todo)}  {time.time() - t0:.0f} s', flush=True)
    out = [cp.get(i) for i in ids]; P, SUM, meth = a_power(out)
    H.write(os.path.join(a.dest, 'hor_strand_array_controls.tsv'), out, A_CONTROL_COLS)
    H.write(os.path.join(a.dest, 'hor_strand_array_power.tsv'), P, ['k', 'n0', 'm0', 'n', 'reference_cell'] + [f'{t}_{x}' for t in A_TESTS for x in ('recovered', 'power')])
    H.write(os.path.join(a.dest, 'hor_strand_array_controls_summary.tsv'), SUM, ['test', 'set', 'n', 'called_or_recovered', 'rate', 'limit', 'method_validation', 'classes'])
    json.dump(meth, open(os.path.join(a.dest, 'hor_strand_array_method.json'), 'w'), indent=1, sort_keys=True); cp.finish()
    for s in SUM: print(' ', s['test'], s['set'], s['n'], s['called_or_recovered'], s['rate'], s['method_validation'], s.get('classes', ''))
    print(f'array controls done in {time.time() - t0:.0f} s; method_validation {meth["method_validation"]}')


def a_cell_power(power, nflips, minor_copies):
    """power of an array's cell for each test: k bin from the flips of the unit type, m0 bin from the median minority-span copies (pooled over n0)"""
    kb = max([k for k in A_K if k <= nflips] or [0]); mb = max([m for m in A_M0 if minor_copies != '' and m <= int(minor_copies)] or [0])
    if not kb or not mb: return f'k_bin={kb or "below"};m0_bin={mb or "below"}', {t: None for t in A_TESTS}
    rs = [p for p in power if int(p['k']) == kb and int(p['m0']) == mb]
    return f'k_bin={kb};m0_bin={mb}', {t: (sum(int(p[f'{t}_recovered']) for p in rs) / sum(int(p['n']) for p in rs) if rs else None) for t in A_TESTS}


ARRAY_COLS = ['array_segment', 'genome', 'chrom', 'start0', 'end', 'array_id_v46', 'array_id', 'segment_reason', 'segments_of_array', 'families', 'runs', 'run_ids', 'run_classes', 'spans', 'spans_plus', 'spans_minus',
              'spans_unknown', 'copies_plus', 'copies_minus', 'interruptions', 'interruption_labels', 'n_flips', 'flips_plus_minus', 'flips_minus_plus', 'flip_through_unknown', 'array_pattern_class',
              'method', 'method_validation', 'power_cell', 'unit_flip_type', 'unit_tested', 'unit_flip_cv', 'unit_p', 'unit_status', 'unit_cell_power',
              'array_orientation_unit_bp', 'array_orientation_unit_bp_iqr', 'array_orientation_units', 'array_unit_composition', 'array_unit_composition_share', 'array_unit_copies_plus',
              'array_unit_copies_minus', 'array_unit_insertion_bp', 'insertion_tested', 'insertion_window_bp', 'flips_near_interruption', 'insertion_p', 'insertion_status', 'flip_interruption_labels',
              'block_tested', 'minority_strand', 'minority_spans_compared', 'minority_span_copies_median', 'inverted_block_identity', 'random_window_identity', 'block_p', 'block_status', 'status_reason', 'elements']
UNIT_COLS = ['array_segment', 'genome', 'chrom', 'unit_index', 'unit_start', 'unit_end', 'unit_bp', 'composition', 'copies_plus', 'copies_minus', 'insertion_bp', 'insertion_labels']


def array_reading(a, G, cat, OUT):
    """the array-level reading of every array segment (docstring of section 6); writes hor_strand_arrays_<G>.tsv, hor_strand_array_units_<G>.tsv"""
    t0 = time.time(); cd = a.controls or a.dest; mp = os.path.join(cd, 'hor_strand_array_method.json'); pp = os.path.join(cd, 'hor_strand_array_power.tsv')
    if os.path.exists(mp) and os.path.exists(pp): AV = json.load(open(mp))['method_validation']; APW = H.rd(pp)
    else: AV, APW = {}, []; print('WARNING: no array controls next to this run: array tests PROVISIONAL', flush=True)
    row_of = {r['run_id']: r for r in OUT}; ins = {}
    if a.interruptions and os.path.exists(a.interruptions):
        for x in H.rd(a.interruptions): ins[(x['run_left'], x['run_right'])] = x
    gaps = bed_index(a.gaps)
    seg = collections.defaultdict(list)
    for r in cat: seg[(r.get('array_id_v46') or r['array_id'].split('~g')[0], r['array_id'])].append(r)
    # elements per segment (a further cut wherever an assembly gap lies between two runs)
    SEGS = []
    for (v46, aid), rs in sorted(seg.items()):
        rs.sort(key=lambda r: (int(r['start0']), int(r['end']))); cur = []; E = []; part = 1
        for j, r in enumerate(rs):
            if cur:
                p = cur[-1]; a_, b_ = int(p['end']), int(r['start0']); x = ins.get((p['run_id'], r['run_id']))
                dg, _ = nearest(gaps, r['chrom'], a_, b_) if gaps is not None else ('', '')
                if dg != '' and dg == 0 and b_ > a_:
                    SEGS.append((v46, aid, part, cur, E)); part += 1; cur = []; E = []
                elif x is not None: E.append(dict(kind='ins', start=int(x['start0']), end=int(x['end']), bp=int(x['bp']), label=x['class'], te=x.get('top_TE_label', '') if x.get('top_TE_label', 'none') != 'none' else ''))
                elif b_ > a_: E.append(dict(kind='ins', start=a_, end=b_, bp=b_ - a_, label='untiled', te=''))
            R = row_of[r['run_id']]; E.extend(run_spans(R, int(r['start0']), int(r['end']), r['run_id'])); cur.append(r)
        SEGS.append((v46, aid, part, cur, E))
    nparts = collections.Counter(s[0] for s in SEGS); cuts = collections.Counter(s[1] for s in SEGS)
    # sequences of the spans: only for segments where test (c) can run
    need = set()
    for v46, aid, part, rs, E in SEGS:
        k = [e for e in E if e['kind'] == 'span' and e['strand'] in ('+', '-')]; cp_ = sum(e['copies'] for e in k if e['strand'] == '+'); cm_ = sum(e['copies'] for e in k if e['strand'] == '-')
        mino = '-' if cm_ < cp_ else '+'
        if sum(e['strand'] == mino for e in k) >= A_MIN_MINOR: need.update(r['run_id'] for r in rs)
    T2, _ = load_tiles([r for r in cat if r['run_id'] in need], a.copies, want_seq=need) if need else ({}, {})
    TL = {}
    for v46, aid, part, rs, E in SEGS:
        if not any(r['run_id'] in need for r in rs): continue
        tl = sorted((k[0], k[1], x[4]) for r in rs for k, x in tiles_of(T2, r['run_id'])); TL[(aid, part)] = (tl, [x[0] for x in tl])
    del T2
    A_OUT, U_OUT = [], []
    for v46, aid, part, rs, E in SEGS:
        name = aid if part == 1 else f'{aid}|s{part}'
        tl = TL.get((aid, part)); st_fn = (lambda sp, tl=tl: tiles_in(tl[0], tl[1], sp)) if tl else None
        ub = int(np.median([int(float(r['unit_bp'])) for r in rs]))
        R, U = array_tests(E, st_fn, ub, H.seed_of('A|' + name))
        reason = [x for x in ('catalogue array split at an assembly gap (array_id ~g)' if '~g' in aid else '', 'cut here at an assembly gap between two runs' if part > 1 else '',
                              'cut further at an assembly gap between two runs' if cuts[aid] > 1 and part == 1 else '') if x]
        row = dict(array_segment=name, genome=G, chrom=rs[0]['chrom'], start0=int(rs[0]['start0']), end=max(int(r['end']) for r in rs), array_id_v46=v46, array_id=aid, segment_reason='; '.join(reason) or 'whole array',
                   segments_of_array=nparts[v46], families=';'.join(sorted({r.get('name_v46') or r.get('family', '') for r in rs})), runs=len(rs), run_ids=','.join(r['run_id'] for r in rs[:60]) + (',...' if len(rs) > 60 else ''),
                   run_classes=';'.join(f'{k}:{v}' for k, v in sorted(collections.Counter(row_of[r['run_id']]['strand_pattern_class'] for r in rs).items())), method=A_METHOD,
                   interruption_labels=';'.join(f'{k}x{v}' for k, v in collections.Counter(e['label'] + (':' + e['te'] if e['te'] else '') for e in E if e['kind'] == 'ins').most_common()),
                   elements=' '.join((f"{e['strand']}{e['copies']}" if e['kind'] == 'span' else f"[{e['te'] or e['label']}:{e['bp']}]") for e in E[:80]) + (' ...' if len(E) > 80 else ''))
        row.update(R)
        cell, cpw = a_cell_power(APW, max(R['flips_plus_minus'], R['flips_minus_plus']), R.get('minority_span_copies_median', '')); row['power_cell'] = cell
        row['method_validation'] = ';'.join(f'{t}:{AV.get(t, "PROVISIONAL")}' for t in A_TESTS); why = []
        for t, tk, pk in (('unit', 'unit_tested', 'unit_p'), ('insertion', 'insertion_tested', 'insertion_p'), ('block', 'block_tested', 'block_p')):
            tested = R.get(tk) == 'yes'; passed = tested and R[pk] != '' and R[pk] <= (A_P_CALL_UNIT if t == 'unit' else A_P_CALL)
            st = ES.status(tested, passed, AV.get(t, 'PROVISIONAL'), cpw[t]); row[f'{t}_status'] = st
            if t == 'unit': row['unit_cell_power'] = '' if cpw[t] is None else round(cpw[t], 3)
            why.append(f'{t}: {st}' + (f' (p {R[pk]})' if tested else ''))
        if row['unit_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL'):
            for u in U: u.update(array_segment=name, genome=G, chrom=row['chrom']); U_OUT.append(u)
        row['status_reason'] = '; '.join(why); A_OUT.append(row)
    H.write(os.path.join(a.dest, f'hor_strand_arrays_{G}.tsv'), A_OUT, ARRAY_COLS)
    H.write(os.path.join(a.dest, f'hor_strand_array_units_{G}.tsv'), U_OUT, UNIT_COLS)
    print(f'{G}: array segments {len(A_OUT)} | {dict(collections.Counter(r["array_pattern_class"] for r in A_OUT))} | unit rows {len(U_OUT)} | {time.time() - t0:.0f} s', flush=True)


# ====================================================================================================== real runs
def o_absence_cell(power, ut, m, cap):
    """power cell of a run without a periodic call: unit tier, copies bin, at the largest error share of the controls (10 %). Absence is
    stated only when every control order <= cap reaches MIN_POWER in that cell"""
    b = [c for c in O_COPIES if c <= m]
    if not b or not ut: return (f'unit_tier={ut or "outside"}' + (f';copies_bin={max(b)}' if b else '')), None, ''
    cb = max(b); e = max(O_ERRORS); pw = {o: power.get((ut, cb, o, e)) for o in O_ORDERS if o <= cap}; cell = f'unit_tier={ut};copies_bin={cb};error={e}'
    if not pw or any(v is None for v in pw.values()): return cell, None, ''
    mn = min(pw.values())
    if mn < ES.MIN_POWER: return cell, mn, ''
    return cell, mn, f'orientation units of order {",".join(map(str, sorted(pw)))} with up to {int(e * 100)} % wrong or uncertain orientations; not covered: other orders, orders above {cap}'


STRAND_COLS = ['run_id', 'genome', 'chrom', 'start0', 'end', 'family', 'catalogue_class', 'is_gene_array', 'unit_bp_catalogue', 'n_conf', 'gap_segment', 'unit_tier', 'tiles', 'tiles_nested', 'tiles_truncated',
               'orient_confident', 'orient_plus', 'orient_minus', 'uncertain_palindromic', 'uncertain_low_margin', 'uncertain_class_frame', 'n_classes', 'classes_reversed', 'reverse_fraction_catalogue',
               'mixed_strand_before', 'minority_share_confident', 'mixed_strand_confident', 'minority_share_margin3', 'mixed_strand_margin3', 'minority_share_raw_strand', 'mixed_strand_change',
               'strand_pattern_class', 'class_reason', 'flip_detail', 'n_flip_points', 'strand_blocks', 'observed', 'evidence_status', 'status_reason', 'method', 'method_validation',
               'orientation_order', 'orientation_pattern', 'orientation_agree_at_order', 'orientation_agree_at_2n', 'orientation_agree_lag1', 'orientation_contrast', 'orientation_p',
               'orientation_unit_bp', 'orientation_unit_bp_iqr', 'orientation_max_order_testable', 'orientation_tiles_read', 'power_cell', 'cell_power', 'absence_scope',
               'cut_purity', 'cut_purity_left', 'cut_purity_right', 'cut_p', 'breakpoint_status', 'breakpoint_method', 'breakpoint_method_validation',
               'domain_purity', 'breakpoint_after_tile', 'breakpoint_left_end', 'breakpoint_right_start', 'breakpoint_gap_bp', 'breakpoint_uncertain_tiles_between', 'domain_left', 'domain_right',
               'breakpoint_feature', 'breakpoint_dist_assembly_gap_bp', 'breakpoint_dist_interruption_bp', 'breakpoint_nearest_interruption_class',
               'seq_order', 'seq_status', 'seq_call_scope', 'seq_chain_used', 'seq_orientation_relation', 'combined_order', 'combined_agreement',
               'slot_orientation', 'slot_orientation_consistency', 'slot_orientation_tied', 'seq_order_left_domain', 'seq_order_right_domain']
_ST = {'resolved': 0, 'ambiguous': 1, 'palindromic': 2}


def load_tiles(runs, copy_files, want_seq=None):
    """tiles per run (the assignment rule of hor_detect_v50.load_chains: containment; the run of the tile's own array first). Compact:
    per run parallel arrays (start, end, strand, status code, margin, class, complete, usable, sequences only with want_seq); read with tiles_of()"""
    by = collections.defaultdict(list)
    for r in runs: by[r['chrom']].append((int(r['start0']), int(r['end']), r['run_id'], r.get('array_id_v46') or r['array_id'].split('~g')[0]))
    for v in by.values(): v.sort()
    st = {c: [x[0] for x in v] for c, v in by.items()}; mxlen = {c: max(x[1] - x[0] for x in v) for c, v in by.items()}; T = {}; cls_id = {}
    for p in copy_files:
        with open(p, newline='', encoding='utf-8') as fh:
            h = fh.readline().rstrip('\r\n').split('\t'); ix = {k: i for i, k in enumerate(h)}
            iC, iS, iE, iA, iT, iU, iM, iK, iQ, iI, iX = (ix[k] for k in ('chrom', 'genomic_start_0based', 'genomic_end', 'array_id', 'strand', 'strand_status', 'orientation_margin', 'monomer_class',
                                                                           'sequence', 'best_alignment_identity', 'complete_or_truncated'))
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
                if hit is None or (want_seq is not None and hit not in want_seq): continue
                try: mg = float(f[iM])
                except ValueError: mg = 0.0
                try: idt = float(f[iI] or 0)
                except ValueError: idt = 0.0
                k = cls_id.setdefault(f[iA] + '|' + f[iK], len(cls_id)); comp = f[iX] == 'complete'
                x = T.get(hit)
                if x is None: x = T[hit] = (array.array('q'), array.array('q'), array.array('b'), array.array('b'), array.array('f'), array.array('i'), [], array.array('b'), array.array('b'))
                x[0].append(s); x[1].append(e); x[2].append(1 if f[iT] == '+' else -1); x[3].append(_ST.get(f[iU], 1)); x[4].append(mg); x[5].append(k)
                x[7].append(1 if (idt >= H.CONF_MIN_IDENTITY and comp) else 0); x[8].append(1 if comp else 0)
                if want_seq is not None: x[6].append(f[iQ].upper())
    return T, {v: k for k, v in cls_id.items()}


def tiles_of(T, rid):
    """sorted tiles of a run as [((start, end), (strand, status code, margin, class, sequence, usable, complete)), ...]; exact duplicate tiles: the last one read (as a dict would keep)"""
    x = T.get(rid)
    if x is None: return []
    d = {}
    for j in range(len(x[0])): d[(x[0][j], x[1][j])] = (x[2][j], x[3][j], x[4][j], x[5][j], x[6][j] if x[6] else '', bool(x[7][j]), bool(x[8][j]))
    return sorted(d.items())


def read_fa(paths):
    d = {}
    for p in paths or []:
        if not os.path.exists(p): continue
        nm = None
        for l in open(p, encoding='utf-8'):
            if l.startswith('>'): nm = l[1:].strip().split()[0]; d[nm] = []
            elif nm: d[nm].append(l.strip().upper())
    return {k: ''.join(v) for k, v in d.items()}


def bed_index(p, cols=(0, 1, 2), skip_header=False, label=None):
    d = collections.defaultdict(list)
    if not p or not os.path.exists(p): return None
    for i, l in enumerate(open(p, encoding='utf-8')):
        f = l.rstrip('\n').split('\t')
        if (skip_header and i == 0) or len(f) <= max(cols): continue
        try: d[f[cols[0]]].append((int(f[cols[1]]), int(f[cols[2]]), f[label] if label is not None else ''))
        except ValueError: continue
    return d


def nearest(index, chrom, a, b):
    """(distance bp, label) of the nearest interval of index to [a, b] on chrom (0 = overlap); ('', '') without intervals"""
    best = None
    for s, e, lab in (index or {}).get(chrom, []):
        d = max(0, s - b, a - e)
        if best is None or d < best[0]: best = (d, lab)
    return best if best else ('', '')


def mixed(x): return 'yes' if (x != '' and MIXED_BAND[0] < float(x) < MIXED_BAND[1]) else 'no'


def slot_reading(t, o, sq):
    """variant slot x orientation (docstring 3): the chain of the sequence call cut into slots. t: tiles, o: orientation per tile, sq: the hor_calls row"""
    try: n = int(sq.get('hor_order') or 0); a0, b0 = int(sq.get('call_start0') or -1), int(sq.get('call_end') or -1)
    except ValueError: return {}
    if n < 2 or a0 < 0: return {}
    use_all = sq.get('chain_used') == 'all_tiles'
    idx = [j for j, (k, x) in enumerate(t) if a0 <= k[0] and k[1] <= b0 and (use_all or x[5])]
    cnt = [[0, 0] for _ in range(n)]
    for q, j in enumerate(idx):
        if o[j] > 0: cnt[q % n][0] += 1
        elif o[j] < 0: cnt[q % n][1] += 1
    tot = sum(a + b for a, b in cnt)
    if not tot: return dict(slot_orientation='no confident tile in the call span')
    cons = sum(max(a, b) for a, b in cnt) / tot; maj = ['+' if a > b else '-' if b > a else '?' for a, b in cnt]
    pur = [max(a, b) / (a + b) for a, b in cnt if a + b]
    both = sum(a for a, b in cnt) and sum(b for a, b in cnt)
    tied = 'yes' if (both and len(pur) == n and min(pur) >= SLOT_TIED_PURITY and '+' in maj and '-' in maj) else 'no'
    return dict(slot_orientation=';'.join(f'{i + 1}:+{a}/-{b}' for i, (a, b) in enumerate(cnt[:24])) + (f';... {n} slots' if n > 24 else ''),
                slot_orientation_consistency=round(cons, 4), slot_orientation_tied=tied)


def cmd_run(a):
    G = a.genome; os.makedirs(a.dest, exist_ok=True); t0 = time.time(); cd = a.controls or a.dest
    if os.path.exists(os.path.join(cd, 'hor_strand_method.json')) and os.path.exists(os.path.join(cd, 'hor_strand_power.tsv')):
        mj = json.load(open(os.path.join(cd, 'hor_strand_method.json'))); VAL, CVAL = mj['method_validation'], mj.get('method_validation_cut', {})
        power = {(r.get('unit_tier') or 'M', int(r['copies']), int(r['order']), float(r['error'])): float(r['power']) for r in H.rd(os.path.join(cd, 'hor_strand_power.tsv'))}
    else:
        VAL, CVAL, power = {}, {}, {}; print('WARNING: no orientation controls next to this run: method_validation = PROVISIONAL', flush=True)
    cat = H.rd(a.catalogue); calls = {r['run_id']: r for r in H.rd(a.calls)} if a.calls and os.path.exists(a.calls) else {}
    T, clsname = load_tiles(cat, a.copies); cons = read_fa(a.class_consensus)
    gaps = bed_index(a.gaps); inter = bed_index(a.interruptions, cols=(5, 6, 7), skip_header=True, label=17)
    print(f'{G}: catalogue runs {len(cat)}, runs with tiles {len(T)}, class consensuses {len(cons)} ({time.time() - t0:.0f} s)', flush=True)
    OUT = []; two = {}
    for r in sorted(cat, key=lambda r: r['run_id']):
        i = r['run_id']; s0, e0 = int(r['start0']), int(r['end']); t = tiles_of(T, i); ub = int(float(r['unit_bp']))
        row = dict(run_id=i, genome=G, chrom=r['chrom'], start0=s0, end=e0, family=r.get('name_v46') or r.get('family', ''), catalogue_class=r.get('element_class', ''),
                   is_gene_array='yes' if r.get('element_class', '').startswith('gene_array') else 'no', unit_bp_catalogue=r['unit_bp'], n_conf=r['n_conf'], gap_segment=r.get('gap_segment', ''), method=METHOD,
                   reverse_fraction_catalogue=r.get('reverse_fraction', ''), mixed_strand_before=mixed(r.get('reverse_fraction', '')))
        sq = calls.get(i, {}); row.update(seq_order=sq.get('hor_order', ''), seq_status=sq.get('evidence_status', ''), seq_call_scope=sq.get('call_scope', ''), seq_chain_used=sq.get('chain_used', '') if sq.get('hor_order') else '')
        if not t or ub < MIN_UNIT_BP:
            why = 'no tile of this run in the step-03 copy tables' if not t else f'unit {ub} bp < {MIN_UNIT_BP} bp: orientation of copies this short is outside the controls'
            row.update(tiles=len(t), orient_confident=0, strand_pattern_class='uncertain', class_reason=why, observed='no', evidence_status=ES.status(False, False, ''), status_reason='not tested: ' + why,
                       method_validation='', mixed_strand_confident='no', mixed_strand_margin3='no')
            row['mixed_strand_change'] = 'flag_lost' if row['mixed_strand_before'] == 'yes' else ''
            OUT.append(row); continue
        starts = [k[0] for k, _ in t]; ends = [k[1] for k, _ in t]; strand = [x[0] for _, x in t]; stat = [x[1] for _, x in t]; marg = [x[2] for _, x in t]; kl = [x[3] for _, x in t]
        comp = [x[6] for _, x in t]; nest = nested_flags(starts, ends)
        cnt = collections.Counter(kl); ref = cnt.most_common(1)[0][0]; frame = {k: (1 if k == ref else class_frame(cons.get(clsname[ref]), cons.get(clsname[k]))) for k in cnt}
        SN = ('resolved', 'ambiguous', 'palindromic'); J = range(len(t))
        o10 = [confident(strand[j], SN[stat[j]], marg[j], frame[kl[j]], complete=comp[j], nested=nest[j]) for j in J]
        o3 = [confident(strand[j], SN[stat[j]], marg[j], frame[kl[j]], STEP03_ORIENT_MARGIN, complete=comp[j], nested=nest[j]) for j in J]
        raw = [strand[j] for j in J if stat[j] == 0 and marg[j] >= ORIENT_CONF_MARGIN and comp[j] and not nest[j]]
        def minshare(x):
            x = [y for y in x if y]; return round(min(sum(1 for y in x if y > 0), sum(1 for y in x if y < 0)) / len(x), 4) if x else ''
        lens = [ends[j] - starts[j] for j in J if comp[j]]; ut = H.unit_tier(int(np.median(lens)) if lens else ub)
        row.update(unit_tier=ut or 'outside', tiles_nested=sum(nest), tiles_truncated=sum(1 for c in comp if not c), uncertain_palindromic=sum(1 for j in J if stat[j] == 2),
                   uncertain_low_margin=sum(1 for j in J if stat[j] == 1 or (stat[j] == 0 and marg[j] < ORIENT_CONF_MARGIN)),
                   uncertain_class_frame=sum(1 for j in J if stat[j] == 0 and marg[j] >= ORIENT_CONF_MARGIN and comp[j] and not nest[j] and frame[kl[j]] == 0), n_classes=len(cnt),
                   classes_reversed=sum(1 for k in cnt if frame[k] < 0), minority_share_margin3=minshare(o3), minority_share_raw_strand=minshare(raw))
        R = classify(starts, ends, o10, H.seed_of('O|' + i)); cut = R.pop('_cut', None); tested = R.pop('tested', False); row.update(R)
        row['mixed_strand_confident'] = mixed(row['minority_share_confident']) if row['strand_pattern_class'] != 'uncertain' else 'no'
        row['mixed_strand_margin3'] = mixed(row['minority_share_margin3'])
        row['mixed_strand_change'] = ('flag_lost' if row['mixed_strand_before'] == 'yes' and row['mixed_strand_confident'] == 'no' else 'flag_gained' if row['mixed_strand_before'] == 'no' and row['mixed_strand_confident'] == 'yes' else 'kept' if row['mixed_strand_before'] == 'yes' else '')
        cls = row['strand_pattern_class']; m = row['orient_confident']; row['observed'] = 'yes' if (row['orient_plus'] and row['orient_minus']) else 'no'
        val = VAL.get(ut, 'PROVISIONAL') if ut else 'PROVISIONAL'; vnote = '' if val == 'VALIDATED' else f' Method {val} for unit tier {ut or "outside 20-2000 bp"}.'
        if cls == 'uncertain' or not tested:
            row.update(evidence_status=ES.status(False, False, ''), method_validation='', status_reason='not tested: ' + (row.get('class_reason') or f'confident orientations {m} < {MIN_ORIENT_TEST}'))
        elif cls == 'periodic_orientation':
            st = ES.status(True, True, val)
            row.update(evidence_status=st, method_validation=val, power_cell=f'unit_tier={ut};copies_bin={max([c for c in O_COPIES if c <= m] or [0])};order={row["orientation_order"]}',
                       status_reason=f"orientation unit of {row['orientation_order']} copies, pattern {row['orientation_pattern']}: {row['orientation_agree_at_order']} of the confident pairs at lag {row['orientation_order']} have the same orientation "
                                     f"vs {row['orientation_agree_lag1']} at lag 1; unit {row['orientation_unit_bp']} bp; p {row['orientation_p']}." + vnote)
        else:
            cap = max(O_ORDERS) if cls == 'single_strand' else (row.get('orientation_max_order_testable') or m // 2)
            cell, cp, scope = o_absence_cell(power, ut, m, cap)
            st = ES.status(True, False, val, cp); row.update(evidence_status=st, method_validation=val, power_cell=cell, cell_power='' if cp is None else round(cp, 3), absence_scope=scope if st == 'NOT_DETECTED_WITH_VALIDATED_POWER' else '')
            what = {'single_strand': 'every confident copy on one strand', 'two_domains': f"two strand domains, one flip point between {row.get('breakpoint_left_end')} and {row.get('breakpoint_right_start')} (span purities {row.get('cut_purity_left')} / {row.get('cut_purity_right')}, p_cut {row.get('cut_p')}): a candidate inversion breakpoint, not an orientation unit",
                    'scattered_flips': f"{row['n_flip_points']} flip points ({row.get('flip_detail')}), no periodic pattern, no single cut (best cut purities {row.get('cut_purity_left')} / {row.get('cut_purity_right')}, p_cut {row.get('cut_p')})"}[cls]
            row['status_reason'] = what + ('; no orientation unit detected for ' + scope if st == 'NOT_DETECTED_WITH_VALIDATED_POWER' else f"; power of the cell ({cell}) {'unknown' if cp is None else 'below %.2f' % ES.MIN_POWER}: no statement about absence") + vnote
        if cls == 'two_domains':
            cv = CVAL.get(ut, 'PROVISIONAL') if ut else 'PROVISIONAL'
            row.update(breakpoint_status=ES.status(True, True, cv), breakpoint_method=METHOD_CUT, breakpoint_method_validation=cv)
            two[i] = cut; a_, b_ = row['breakpoint_left_end'], row['breakpoint_right_start']; pad = ub; f = []
            dg, _ = nearest(gaps, r['chrom'], a_, b_); di, lab = nearest(inter, r['chrom'], a_, b_)
            row.update(breakpoint_dist_assembly_gap_bp=dg if gaps is not None else 'table_not_given', breakpoint_dist_interruption_bp=di if inter is not None else 'table_not_given', breakpoint_nearest_interruption_class=lab)
            if dg != '' and dg <= pad: f.append('assembly_gap')
            if di != '' and di <= pad: f.append('interruption:' + lab)
            if row['breakpoint_gap_bp'] > pad: f.append(f"untiled_{row['breakpoint_gap_bp']}bp")
            row['breakpoint_feature'] = ';'.join(f) or ('adjacent_copies' if (gaps is not None or inter is not None) else 'adjacent_copies (gap and interruption tables not given)')
        # ---- combined reading
        so = int(row['seq_order']) if row['seq_order'] else 0; oo = row.get('orientation_order') or 0
        if so and oo:
            row['seq_orientation_relation'] = 'same' if so == oo else 'multiple' if (so % oo == 0 or oo % so == 0) else 'conflict'
            k = so * oo // math.gcd(so, oo); row['combined_order'] = k; s_ = np.asarray(o10, np.int8)
            if k < len(s_):
                p = s_[:-k] * s_[k:]; nz = int(np.count_nonzero(p)); row['combined_agreement'] = round(float((p == 1).sum()) / nz, 4) if nz else ''
        elif so: row['seq_orientation_relation'] = 'sequence_only'
        elif oo: row['seq_orientation_relation'] = 'orientation_only'
        if so: row.update(slot_reading(t, o10, sq))
        OUT.append(row)
    del T
    if two:                                            # the sequence reading on each span of a two-domain run (second pass: sequences of these runs only)
        T2, _ = load_tiles([r for r in cat if r['run_id'] in two], a.copies, want_seq=set(two))
        for row in OUT:
            if row['run_id'] not in two: continue
            t = tiles_of(T2, row['run_id']); a_, b_ = two[row['run_id']]
            for nm, lo, hi in (('left', 0, a_ + 1), ('right', b_, len(t))):
                tt = t[lo:hi]; r_, _, _ = H.analyse_chain(row['run_id'] + '#' + nm, [k[0] for k, _ in tt], [k[1] for k, _ in tt], [x[5] for _, x in tt], [x[4] for _, x in tt], lambda x, y: '')
                row[f'seq_order_{nm}_domain'] = r_.get('hor_order') or ('none' if r_.get('tested') == 'yes' else 'not_tested')
    H.write(os.path.join(a.dest, f'hor_strand_{G}.tsv'), OUT, STRAND_COLS)
    H.write(os.path.join(a.dest, f'hor_strand_promoted_{G}.tsv'), [r for r in OUT if ES.promotable(r)], STRAND_COLS)
    H.write(os.path.join(a.dest, f'hor_strand_breakpoints_{G}.tsv'), [r for r in OUT if r['strand_pattern_class'] == 'two_domains'], STRAND_COLS)
    S = collections.Counter((r['strand_pattern_class'], r['evidence_status'], r.get('breakpoint_status', ''), r['mixed_strand_before']) for r in OUT)
    H.write(os.path.join(a.dest, f'hor_strand_summary_{G}.tsv'), [dict(genome=G, strand_pattern_class=k[0], evidence_status=k[1], breakpoint_status=k[2], mixed_strand_before=k[3], runs=v) for k, v in sorted(S.items())])
    print(f'{G}: rows {len(OUT)} | {dict(collections.Counter(r["strand_pattern_class"] for r in OUT))} | mixed_strand before {sum(r["mixed_strand_before"] == "yes" for r in OUT)}, '
          f'confident {sum(r["mixed_strand_confident"] == "yes" for r in OUT)} | {time.time() - t0:.0f} s', flush=True)
    array_reading(a, G, cat, OUT)                      # added reading: reads the per-run rows, writes its own two tables


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('controls'); c.add_argument('--dest', required=True); c.add_argument('--reps', type=int, default=10); CK.add_args(c)
    r = sub.add_parser('run'); r.add_argument('--genome', required=True); r.add_argument('--catalogue', required=True); r.add_argument('--copies', nargs='+', required=True)
    r.add_argument('--class-consensus', nargs='*'); r.add_argument('--calls', default=''); r.add_argument('--dest', required=True); r.add_argument('--controls', default='')
    r.add_argument('--gaps', default=''); r.add_argument('--interruptions', default='')
    a = ap.parse_args(); (cmd_controls if a.cmd == 'controls' else cmd_run)(a)


if __name__ == '__main__':
    main()
