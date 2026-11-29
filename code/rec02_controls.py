#!/usr/bin/env python
"""rec02_controls.py (SatChain v5.0, 2026-11-26): independent POS- / NEG- controls of the recurrence profile (rec01) and the same controls
read with the v1 rule (mp01 + mp05), so that sensitivity and specificity of v1 and v2 are compared on identical sequences.

Controls are synthetic: nothing in them comes from the architecture classes, so a class cannot validate itself.
Backgrounds (composition factor): 'iid' = independent bases, GC 0.33-0.50; 'shuffledlocus' = a real locus with bases shuffled inside 100-bp
 windows (real composition gradients, no order); 'markov2locus' = order-2 Markov copy of a real locus (the v1 background; kept as a
 CHAR- case for the local test, because such copies can be periodic at lag 2-3 and their truth for question (i) is not defined).
Planted structures (truth per level: local / global / dispersed; '.' = not defined for that level, not scored)
 NEG-unplanted                      - - -      CHAR-markov2locus-unplanted        . . -
 POS-local-array                    + - -      period 30 / 150 bp, array 1.5 / 6 kb, divergence 5-30 %, span 20 / 100 (/ 400) kb
 NEG-dispersed-tandem-long-unit     . - -      unit 400 / 1500 bp in tandem (>= 4 copies): tandem only, must not be called dispersed
 NEG-dispersed-two-arrays-same-unit + - -      two arrays of one monomer, >= 5 kb apart: explained by the shared tandem unit
 POS-global-array                   + + -      one array over the whole sequence
 POS-global-interrupted             + + -      one array with three unrelated inserts (15 % of the span)
 NEG-global-two-periods             + - -      two arrays of different period, half the sequence each
 POS-dispersed-separated-copies     - - +      a non-tandem segment (400 / 600 / 1500 bp) at 4 irregular places >= 3 kb apart, direct or inverted
 POS-dispersed-composite            + - +      (tandem 1 kb + spacer 0.8 kb) at 4 irregular places
 POS-dispersed-mixture              + - +      one 6-kb array AND separated copies of an unrelated 600-bp segment
 POS-dispersed-regular-spacing      - - +      a 600-bp segment every 5 kb exactly (4 copies), unrelated sequence between: copies >= 1 kb
                                               apart with no shared tandem unit; the regular spacing is described, it does not cancel the call
Divergence d (mp05.mutate, unchanged: substitutions + indels): every monomer of an array is diverged by d from the monomer; of the four
dispersed copies the source is intact and three are diverged by d from it (v1 convention: source-copy pairs d, copy-copy pairs about 2 d).
Outputs: CONTROLS_RAW_rec_v2_<date>.tsv (one row per control: v2 statistics and P, v1 statistics and P), CONTROLS_POWER_rec_v2_<date>.tsv
 (one row per cell and level: n, called v1, called v2, truth, reading), METHOD_VALIDATION_rec_profile_<date>.tsv.
Call on a control = the rule of the loci at the per-test level: P <= 0.05 and the effect floor (a control has no BH family; with the
 Monte-Carlo cap of 99 draws a called control has P = 0.01, below every BH threshold the pilot produced, written in the power table)."""
import os, sys, time, argparse, itertools
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rec_common as C
import rec01_profile as P1
import mp05_profile_calls_controls as C5      # baseline planting functions and the v1 pool P (unchanged)
from rec_common import R1, ES

DIV = (0.05, 0.10, 0.20, 0.30)
THR_V1 = {"Gar": 0.0969861085780507, "Mac": 0.09764281207166638}     # the stored v1 calibration (CALIBRATION_window_excess_threshold_2026-11-23.json)


# ------------------------------------------------------------------------------------------------ generators
def bg_iid(n, rng):
    gc = rng.uniform(0.33, 0.50)
    return rng.choice(4, size=n, p=[(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]).astype(np.int8)


def monomer(period, rng): return bg_iid(period, rng)


def array_of(mono, total_bp, d, rng):
    return np.concatenate([C5.mutate(mono, d, rng) for _ in range(max(2, int(round(total_bp / len(mono)))))])[:total_bp + len(mono)]


def put(bg, seg, p):
    out = bg.copy(); seg = seg[:max(0, len(bg) - p)]; out[p:p + len(seg)] = seg; return out


def free_positions(n, sizes, rng, min_gap=3000, tries=2000):
    """non-overlapping random start positions for segments of the given sizes, >= min_gap between segments"""
    used = []; out = []
    for sz in sizes:
        for _ in range(tries):
            p = int(rng.integers(0, max(1, n - sz - 1)))
            if all(p + sz + min_gap <= a or b + min_gap <= p for a, b in used):
                used.append((p, p + sz)); out.append(p); break
        else:
            # random placement failed (tight sequence): one segment per equal slot, with the jitter the slot allows
            slot = n // len(sizes)
            return [i * slot + int(rng.integers(0, max(1, slot - s - min(min_gap, max(0, slot - s - 1))))) for i, s in enumerate(sizes)]
    return out


def make(kind, bg, rng, period=60, array_bp=6000, d=0.1, seg_bp=600):
    n = len(bg)
    if kind in ('NEG-unplanted', 'CHAR-markov2locus-unplanted'): return bg
    if kind == 'NEG-gt3-dinucleotide-array':                # RC1: an array of a 2- or 3-bp motif (not one base repeated): periodic, but only at the dinucleotide level
        m = monomer(period, rng)
        while len(set(m.tolist())) < 2: m = monomer(period, rng)
        arr = array_of(m, array_bp, d, rng); return put(bg, arr, int(rng.integers(0, max(1, n - len(arr)))))
    if kind == 'POS-local-array' or kind == 'NEG-dispersed-tandem-long-unit':
        arr = array_of(monomer(period, rng), array_bp, d, rng); return put(bg, arr, int(rng.integers(0, max(1, n - len(arr)))))
    if kind == 'NEG-dispersed-two-arrays-same-unit':
        m = monomer(period, rng); pos = free_positions(n, [array_bp // 2 + period] * 2, rng, min_gap=5000); out = bg
        for p in pos: out = put(out, array_of(m, array_bp // 2, d, rng), p)
        return out
    if kind == 'POS-global-array':
        return array_of(monomer(period, rng), n, d, rng)[:n]
    if kind == 'POS-global-interrupted':
        out = array_of(monomer(period, rng), n, d, rng)[:n]
        for p in free_positions(n, [int(0.05 * n)] * 3, rng, min_gap=1000): out = put(out, bg[p:p + int(0.05 * n)], p)
        return out
    if kind == 'NEG-global-two-periods':
        a = array_of(monomer(period, rng), n // 2, d, rng)[:n // 2]; b = array_of(monomer(int(period * 1.57) + 1, rng), n - n // 2, d, rng)[:n - n // 2]
        return np.concatenate([a, b])
    # dispersed copies follow the v1 convention (mp05.plant_dispersed): the source copy is intact, the other three are diverged by d
    # from it (so source-copy pairs differ by d and copy-copy pairs by about 2 d)
    if kind == 'POS-dispersed-separated-copies':
        seg = bg_iid(seg_bp, rng); inv = bool(rng.integers(0, 2)); out = bg
        for i, p in enumerate(free_positions(n, [seg_bp + 20] * 4, rng)):
            cp = seg if i == 0 else C5.mutate(seg, d, rng)
            out = put(out, (3 - cp[::-1]).astype(np.int8) if (inv and i) else cp, p)
        return out
    if kind == 'POS-dispersed-regular-spacing':
        seg = bg_iid(seg_bp, rng); out = bg; p0 = int(rng.integers(0, n - 3 * 5000 - seg_bp - 30))
        for i in range(4): out = put(out, seg if i == 0 else C5.mutate(seg, d, rng), p0 + i * 5000)
        return out
    if kind == 'POS-dispersed-composite':
        m = monomer(60, rng); spacer = bg_iid(800, rng); out = bg
        for i, p in enumerate(free_positions(n, [1900] * 4, rng)):
            out = put(out, np.concatenate([array_of(m, 1000, d, rng)[:1000], spacer if i == 0 else C5.mutate(spacer, d, rng)]), p)
        return out
    if kind == 'POS-dispersed-mixture':
        pos = free_positions(n, [6100] + [seg_bp + 20] * 4, rng); seg = bg_iid(seg_bp, rng)
        out = put(bg, array_of(monomer(60, rng), 6000, 0.10, rng)[:6000], pos[0])
        for i, p in enumerate(pos[1:]): out = put(out, seg if i == 0 else C5.mutate(seg, d, rng), p)
        return out
    # strand-aware controls (2026-11-27). period = the arm unit u; units alternate in orientation (U, reverse complement of U, U, ...),
    # every unit diverged by d from U. The direct period of such an array is 2 u; with u = 2-10 the direct unit is a short palindromic motif.
    if kind in ('POS-inverted-tandem', 'POS-palindromic-unit', 'CHAR-palindromic-short-motif', 'POS-global-inverted-array'):
        U = monomer(period, rng); tot = n if kind == 'POS-global-inverted-array' else array_bp; parts = []; ln = 0; k = 0
        while ln < tot:
            cp = C5.mutate(U, d, rng); parts.append(cp if k % 2 == 0 else (3 - cp[::-1]).astype(np.int8)); ln += len(cp); k += 1
        arr = np.concatenate(parts)[:tot]
        return arr if kind == 'POS-global-inverted-array' else put(bg, arr, int(rng.integers(0, max(1, n - len(arr)))))
    if kind == 'CHAR-single-inverted-repeat':               # ONE inverted repeat: arms of seg_bp, 100-bp spacer (one symmetry centre, no array)
        arm = bg_iid(seg_bp, rng); p = int(rng.integers(0, n - 2 * seg_bp - 150))
        return put(bg, np.concatenate([arm, bg[p:p + 100], (3 - C5.mutate(arm, d, rng)[::-1]).astype(np.int8)]), p)
    raise ValueError(kind)


# truth per level: local / global / dispersed / local inverted / global inverted. The strand-aware kinds are NOT scored for the first three
# levels ('.'), so the validation of the v2 levels is computed on exactly the controls it was computed on before.
TRUTH = {'NEG-unplanted': '-----', 'CHAR-markov2locus-unplanted': '..-..', 'POS-local-array': '+----', 'NEG-dispersed-tandem-long-unit': '.----',
         'NEG-dispersed-two-arrays-same-unit': '+----', 'POS-global-array': '++---', 'POS-global-interrupted': '++---', 'NEG-global-two-periods': '+----',
         'POS-dispersed-separated-copies': '--+--', 'POS-dispersed-composite': '+-+--', 'POS-dispersed-mixture': '+-+--', 'POS-dispersed-regular-spacing': '--+--',
         'POS-inverted-tandem': '...+-', 'POS-palindromic-unit': '...+-', 'POS-global-inverted-array': '...++', 'CHAR-single-inverted-repeat': '.....',
         # arm unit 2-3 bp (direct motif of 4-6 bp that is its own reverse complement): a random 4-6-bp motif is self-complementary by chance
         # too often for any test; the expected reading is 'direct, not distinguishable', scored as a characterisation
         'CHAR-palindromic-short-motif': '.....'}
# sixth level (RC1, 2026-11-29): local_period_gt3 = the LOCAL call without the windows of fundamental period 2-3 bp. Truth = the local truth
# of the direct kinds (their planted periods are >= 30 bp); the strand-aware kinds are not scored; the dinucleotide array is its NEG- case
# (not scored for the five older levels, so their validation is computed on exactly the controls it was computed on before).
_STRAND_KINDS = ('POS-inverted-tandem', 'POS-palindromic-unit', 'POS-global-inverted-array', 'CHAR-single-inverted-repeat', 'CHAR-palindromic-short-motif')
TRUTH = {k: v + ('.' if k in _STRAND_KINDS else v[0]) for k, v in TRUTH.items()}
TRUTH['NEG-gt3-dinucleotide-array'] = '.....-'


def design(n_cell=10, quick=False):
    """list of control cells: dict(kind, span, period, array_bp, d, seg_bp, n)"""
    cells = []
    def add(kind, n=n_cell, **kw): cells.append(dict(dict(kind=kind, span=20000, period=0, array_bp=0, d=0.0, seg_bp=0, n=n), **kw))
    if quick:
        add('NEG-unplanted', n=4); add('POS-local-array', n=4, period=60, array_bp=6000, d=0.10)
        add('POS-dispersed-separated-copies', n=4, seg_bp=600, d=0.05); add('POS-global-array', n=3, period=60, d=0.10)
        add('NEG-dispersed-tandem-long-unit', n=3, period=1500, array_bp=9000, d=0.05)
        return cells
    # 20 kb: every cell.  100 kb: the cells that set the power statement (the cost of a control grows with its span)
    add('NEG-unplanted', n=3 * n_cell, span=20000); add('CHAR-markov2locus-unplanted', n=2 * n_cell, span=20000)
    for period, array_bp, d in itertools.product((30, 150), (1500, 6000), DIV):
        add('POS-local-array', span=20000, period=period, array_bp=array_bp, d=d)
    for seg, d in itertools.product((400, 600, 1500), DIV):
        add('POS-dispersed-separated-copies', span=20000, seg_bp=seg, d=d)
    add('NEG-unplanted', n=2 * n_cell, span=100000); add('CHAR-markov2locus-unplanted', n=n_cell, span=100000)
    for period, array_bp, d in itertools.product((30, 150), (1500, 6000), (0.10, 0.30)):
        add('POS-local-array', span=100000, period=period, array_bp=array_bp, d=d)
    for seg, d in itertools.product((600, 1500), (0.05, 0.10)):
        add('POS-dispersed-separated-copies', span=100000, seg_bp=seg, d=d)
    for period, d in itertools.product((400, 1500, 4000), (0.05, 0.10, 0.20)):
        add('NEG-dispersed-tandem-long-unit', span=40000, period=period, array_bp=6 * period if period > 1000 else 6000, d=d)
    for period, d in itertools.product((30, 150), (0.05, 0.10, 0.20)):
        add('NEG-dispersed-two-arrays-same-unit', span=40000, period=period, array_bp=6000, d=d)
    for period, d in itertools.product((30, 150), DIV):
        add('POS-global-array', span=20000, period=period, d=d)
    for d in DIV:
        add('POS-global-interrupted', span=20000, period=60, d=d); add('NEG-global-two-periods', span=20000, period=60, d=d)
    for d in (0.05, 0.10, 0.20):
        add('POS-dispersed-composite', span=40000, d=d); add('POS-dispersed-mixture', span=40000, seg_bp=600, d=d)
        add('POS-dispersed-regular-spacing', span=40000, seg_bp=600, d=d)
    # long spans (few controls: the cost of a control grows with its span)
    nl = max(3, n_cell // 2)
    add('POS-local-array', n=nl, span=400000, period=60, array_bp=1500, d=0.30); add('POS-local-array', n=nl, span=400000, period=60, array_bp=6000, d=0.30)
    add('POS-dispersed-separated-copies', n=nl, span=400000, seg_bp=600, d=0.10); add('NEG-unplanted', n=nl, span=400000)
    # strand-aware cells (added 2026-11-27; the cells above and their seeds are unchanged)
    for u, array_bp, d in itertools.product((20, 60, 150, 300), (1500, 6000), DIV):
        add('POS-inverted-tandem', span=20000, period=u, array_bp=array_bp, d=d)
    for u, array_bp, d in itertools.product((60, 300), (1500, 6000), (0.10, 0.30)):
        add('POS-inverted-tandem', span=100000, period=u, array_bp=array_bp, d=d)
    add('POS-inverted-tandem', n=nl, span=400000, period=150, array_bp=1500, d=0.30); add('POS-inverted-tandem', n=nl, span=400000, period=150, array_bp=6000, d=0.30)
    for u, d in itertools.product((2, 3, 10), (0.05, 0.20)):
        add('POS-palindromic-unit' if u >= 10 else 'CHAR-palindromic-short-motif', span=20000, period=u, array_bp=6000, d=d)
    for u, d in itertools.product((60, 250), DIV):
        add('POS-global-inverted-array', span=20000, period=u, d=d)
    for d in (0.05, 0.10): add('CHAR-single-inverted-repeat', n=nl, span=20000, seg_bp=400, d=d)
    # added 2026-11-29 (the cells above and their seeds are unchanged)
    for u, d in itertools.product((2, 3), (0.05, 0.10)):                 # RC1: NEG- of the > 3 bp reading
        add('NEG-gt3-dinucleotide-array', span=20000, period=u, array_bp=6000, d=d)
    for u, d in itertools.product((60, 250), (0.10, 0.30)):              # RC7: the GLOBAL-inverted strata get a second span
        add('POS-global-inverted-array', n=nl, span=100000, period=u, d=d)
    return cells


# ------------------------------------------------------------------------------------------------ evaluation
_G = {}


def _init(loci_records, negpool):
    _G['fas'] = {s: C.Fasta(p) for s, p in C.FA.items()} if loci_records else {}
    _G['loci'] = loci_records; _G['neg'] = negpool


def background(kindbg, span, rng):
    if kindbg == 'iid' or not _G.get('loci'): return bg_iid(span, rng), 'iid', 'Mac' if rng.random() < 0.5 else 'Gar'
    ok = [r for r in _G['loci'] if r['span_bp'] >= span]
    r = ok[int(rng.integers(0, len(ok)))]
    s0 = int(r['start0']) + int(rng.integers(0, r['span_bp'] - span + 1))
    c = _G['fas'][r['species']].codes(r['chrom'], s0, s0 + span)
    c = np.where(c < 4, c, rng.integers(0, 4, size=len(c))).astype(np.int8)
    return (C.window_shuffle(c, rng) if kindbg == 'shuffledlocus' else C.markov_null(c, rng)), kindbg, r['species']


def _one(job):
    cell, rep = job
    key = ('ctl', cell['kind'], cell['span'], cell['period'], cell['array_bp'], cell['d'], cell['seg_bp'], rep)
    rng = C.rng_for(*key)
    kindbg = 'markov2locus' if cell['kind'].startswith('CHAR') else ('iid' if rep % 2 == 0 else 'shuffledlocus')
    seq = None
    for _ in range(5):
        bg, kb, sp = background(kindbg, cell['span'], rng)
        try: seq = make(cell['kind'], bg, rng, period=cell['period'], array_bp=cell['array_bp'], d=cell['d'], seg_bp=cell['seg_bp'])
        except TypeError: seq = None
        if seq is not None: break
    t0 = time.time()
    rec, iv, blocks = P1.analyse(seq, '|'.join(map(str, key)), markov=False)
    rec['seconds_v2'] = round(time.time() - t0, 2)
    # v1 reading of the same sequence: mp01.profile at the stored v1 threshold, P against the stored v1 Markov pool (mp05.pool_p)
    t1 = time.time(); p1, *_ = R1.profile(seq, THR_V1.get(sp, 0.097)); neg = _G.get('neg')
    rec.update(local_cov_v1=p1['local_cov'], block_cov_v1=p1['block_cov'], n_block_pairs_v1=p1['n_block_pairs'])
    if neg is not None:
        rec['P_local_v1'] = C5.pool_p(p1['local_cov'], len(seq), sp, neg, 'local_cov'); rec['P_block_v1'] = C5.pool_p(p1['block_cov'], len(seq), sp, neg, 'block_cov')
    rec['seconds_v1'] = round(time.time() - t1, 2)
    rec.update(control=cell['kind'], background=kb, bg_species=sp, rep=rep, truth=TRUTH[cell['kind']],
               **{k: cell[k] for k in ('span', 'period', 'array_bp', 'seg_bp')}, divergence=cell['d'])
    return rec


def call_controls(D):
    D = D.copy()
    D['local_call_v2'] = (D.local_longest_P <= C.ALPHA) & (D.longest_periodic_bp >= P1.LOCAL_MIN_BP)
    D['local_call_v2_covrule'] = (D.local_cov_P <= C.ALPHA) & (D.local_cov_v2 >= 0.05)       # the v1 effect floor on the own-null statistic
    D['global_call_v2'] = (D.global_P <= C.ALPHA) & (D.global_same_period_share >= P1.GLOBAL_MIN)
    D['dispersed_call_v2'] = (D.dispersed_P <= C.ALPHA) & (D.dispersed_n_blocks_v2 >= 1)
    if 'P_local_v1' in D.columns:
        D['local_call_v1'] = (D.P_local_v1 <= 0.05) & (D.local_cov_v1 >= 0.05)
        D['dispersed_call_v1'] = (D.P_block_v1 <= 0.05) & (D.n_block_pairs_v1 >= 1)
    if 'local_longest_gt3_P' in D.columns: D['local_call_period_gt3'] = (D.local_longest_gt3_P <= C.ALPHA) & (D.longest_periodic_bp_gt3 >= P1.LOCAL_MIN_BP)
    if 'local_inverted_P' in D.columns:
        D['local_inverted_call'] = (D.local_inverted_P <= C.ALPHA) & (D.longest_inverted_bp >= P1.LOCAL_MIN_BP)
        D['global_inverted_call'] = (D.global_inverted_P <= C.ALPHA) & (D.global_inverted_share >= P1.GLOBAL_MIN)
        D['selfrc_not_distinguishable'] = D.local_call_v2 & (D.inverted_untestable_share_of_direct >= 0.5)
        D['local_orientation'] = np.where(D.local_call_v2 & D.local_inverted_call, 'both', np.where(D.local_call_v2, 'direct', np.where(D.local_inverted_call, 'inverted', 'none')))
    return D


LEVELS = (('local', 0, 'local_call_v2', 'local_call_v1'), ('global', 1, 'global_call_v2', None), ('dispersed', 2, 'dispersed_call_v2', 'dispersed_call_v1'),
          ('local_inverted', 3, 'local_inverted_call', None), ('global_inverted', 4, 'global_inverted_call', None), ('local_period_gt3', 5, 'local_call_period_gt3', None))


def power_table(D):
    rows = []
    keys = ['control', 'span', 'period', 'array_bp', 'seg_bp', 'divergence']
    for k, g in D.groupby(keys):
        for lev, pos, c2, c1 in LEVELS:
            t = g.truth.iloc[0][pos]
            if c2 not in g: continue
            r = dict(zip(keys, k)); r.update(level=lev, truth={'+': 'POS', '-': 'NEG', '.': 'not defined'}[t], n=len(g), called_v2=int(g[c2].sum()), rate_v2=round(float(g[c2].mean()), 3),
                                              called_v1=int(g[c1].sum()) if c1 and c1 in g else '', rate_v1=round(float(g[c1].mean()), 3) if c1 and c1 in g else '',
                                              reading={'+': 'sensitivity (power)', '-': 'false-positive rate', '.': 'characterisation only'}[t])
            if lev == 'local': r['rate_v2_covrule'] = round(float(g.local_call_v2_covrule.mean()), 3)
            rows.append(r)
    return pd.DataFrame(rows)


def validation_table(PW):
    """method_validation per level (evidence_status.validate_frame, per-cell rule 2026-11-29): EVERY POS cell inside the stated range and
    EVERY NEG control type on its own (the pooled counts are still written, for reading); the
    weakest POS cell is written too (a method is VALIDATED for a stated range only)"""
    rows = []
    rng_txt = dict(local='POS = planted array >= 1.5 kb, period 30-150 bp, divergence <= 30 %', glob='POS = one array over >= 85 % of the sequence, divergence <= 30 %',
                   dispersed='POS = >= 4 separated copies of a >= 600-bp non-tandem segment (or composite / mixture) at divergence <= 10 %')
    rng_txt.update(local_inverted='POS = head-to-head array >= 1.5 kb, arm unit 20-300 bp (and a palindromic unit of arm 10 bp), divergence <= 30 %',
                   global_inverted='POS = one head-to-head array over the whole sequence, arm unit 60-250 bp, divergence <= 30 %',
                   local_period_gt3='POS = planted array >= 1.5 kb of period 30-150 bp (as local); NEG = unplanted and arrays of a 2-3 bp motif')
    for lev, meth in (('local', P1.METHOD['local']), ('global', P1.METHOD['glob']), ('dispersed', P1.METHOD['dispersed']),
                      ('local_inverted', P1.METHOD['local_inverted']), ('global_inverted', P1.METHOD['global_inverted']), ('local_period_gt3', P1.METHOD['local_period_gt3'])):
        d = PW[PW.level == lev]; pos = d[d.truth == 'POS']; neg = d[d.truth == 'NEG']
        if not len(d): continue
        if lev == 'dispersed': pos = pos[(pos.divergence <= 0.10) & ((pos.seg_bp >= 600) | (pos.seg_bp == 0))]
        for ver, cc in (('v2', 'called_v2'), ('v1', 'called_v1')):
            if lev == 'global' and ver == 'v1':
                rows.append(dict(level=lev, version=ver, method='mp05: class P by definition', pos_n=0, pos_called=0, neg_n=0, neg_called=0, sensitivity='', false_positive_rate='',
                                 weakest_pos_cell='', method_validation='PROVISIONAL', stated_range='no test existed: the class cannot validate itself')); continue
            pc = pd.to_numeric(pos[cc], errors='coerce'); nc = pd.to_numeric(neg[cc], errors='coerce')
            if pc.isna().all() and len(pos): continue
            V = ES.validate_frame(pos, neg, cc, ('control', 'span', 'period', 'array_bp', 'seg_bp', 'divergence')); mv = V['validation']                    # per-cell rule (author, 2026-11-29)
            w = (pc / pos.n); wi = w.idxmin() if len(w) else None
            rows.append(dict(level=lev, version=ver, method=meth if ver == 'v2' else 'mp01 + mp05 (v1)', pos_n=int(pos.n.sum()), pos_called=int(pc.sum()), neg_n=int(neg.n.sum()), neg_called=int(nc.sum()),
                             sensitivity=round(pc.sum() / max(1, pos.n.sum()), 3), false_positive_rate=round(nc.sum() / max(1, neg.n.sum()), 3),
                             weakest_pos_cell='' if wi is None else f"{pos.control[wi]} span {pos.span[wi]} period {pos.period[wi]} array {pos.array_bp[wi]} seg {pos.seg_bp[wi]} div {pos.divergence[wi]}: {w[wi]:.2f}",
                             method_validation=mv, stated_range=rng_txt['glob' if lev == 'global' else lev], failing_cells='; '.join(V['failing']) if mv == 'FAILED_VALIDATION' else ''))
    return pd.DataFrame(rows)


def strata_table(PW, level='global_inverted'):
    """RC7: validation of one level per STRATUM, never pooled: one row per planted POS cell (span x arm unit x divergence) with its own
    recovery, and one row per divergence range '<= d' (every POS cell of the range alone >= MIN_POWER, every NEG type alone <= MAX_FALSE).
    The '<= 20 %' range is thereby TESTED, not assumed; the table informs the author's decision on the hold (settings: global_inverted_hold)."""
    d = PW[PW.level == level]; pos = d[d.truth == 'POS']; neg = d[d.truth == 'NEG']; rows = []
    keys = ('control', 'span', 'period', 'array_bp', 'seg_bp', 'divergence')
    for r in pos.itertuples():
        one = pos.loc[[r.Index]]; V = ES.validate_frame(one, neg, 'called_v2', keys)
        rows.append(dict(level=level, stratum_type='cell', stratum=f'span {r.span} unit {r.period} divergence {r.divergence}', span=r.span, unit_bp=r.period, divergence=r.divergence, pos_cells=1, pos_n=int(r.n), pos_called=int(r.called_v2),
                         recovery=round(r.called_v2 / r.n, 3), neg_n=int(neg.n.sum()), neg_called=int(pd.to_numeric(neg.called_v2).sum()), stratum_validation=V['validation'], failing='; '.join(V['failing'])))
    for dmax in sorted(set(pos.divergence)):
        sel = pos[pos.divergence <= dmax]; V = ES.validate_frame(sel, neg, 'called_v2', keys)
        rows.append(dict(level=level, stratum_type='divergence range', stratum=f'divergence <= {dmax}', span='all', unit_bp='all', divergence=dmax, pos_cells=len(sel), pos_n=int(sel.n.sum()), pos_called=int(sel.called_v2.sum()),
                         recovery=round(sel.called_v2.sum() / max(1, sel.n.sum()), 3), neg_n=int(neg.n.sum()), neg_called=int(pd.to_numeric(neg.called_v2).sum()), stratum_validation=V['validation'], failing='; '.join(V['failing'])))
    return pd.DataFrame(rows)


def case_key(job):
    """checkpoint unit of rec02: one planted case (cell and replicate); the same string seeds the case (rng_for(*key))"""
    cell, rep = job
    return '|'.join(map(str, ('ctl', cell['kind'], cell['span'], cell['period'], cell['array_bp'], cell['d'], cell['seg_bp'], rep)))


def _one_keyed(job): return case_key(job), _one(job)


def neg_pool():
    p = os.path.join(C.PATHS['baseline'], 'RECURRENCE_NEG_2026-11-23.tsv') if C.PATHS['baseline'] else ''
    if p and os.path.exists(p):
        neg = pd.read_csv(p, sep='\t'); return neg[neg.null == 'markov2'][['species', 'span_bp', 'local_cov', 'block_cov']], p
    return None, ''


def run(cells, workers=1, use_loci=True, log=print, cp=None):
    """every planted case of the design; with a checkpoint cp, each finished case is saved at once (parent process) and saved cases are
    not run again. The table is built from the saved values, sorted, and the calls are made after loading."""
    import rec01_profile as _P1
    cp = cp if cp is not None else _P1._NoCheckpoint()
    loci = None; neg = None
    if use_loci:
        L = C.load_loci(); loci = L[['locus_id', 'species', 'chrom', 'start0', 'end', 'span_bp']].to_dict('records')
        neg, _ = neg_pool()
    alljobs = [(c, r) for c in cells for r in range(c['n'])]
    jobs = [j for j in alljobs if not cp.done(case_key(j))]
    jobs.sort(key=lambda j: -j[0]['span'])
    if len(jobs) < len(alljobs): log(f'checkpoint: {len(alljobs) - len(jobs)} of {len(alljobs)} planted cases already saved, {len(jobs)} to run')
    t0 = time.time()
    if workers <= 1 or len(jobs) <= 1:
        if jobs: _init(loci, neg)
        for k, j in enumerate(jobs):
            cp.save(case_key(j), C.cp_value(_one(j)))
            if k % 50 == 0: log(f'control {k}/{len(jobs)} {time.time() - t0:.0f}s rss {C.rss_mb():.0f} MB')
    else:
        from multiprocessing import Pool
        with Pool(workers, initializer=_init, initargs=(loci, neg), maxtasksperchild=200) as pool:
            for k, (key, rec) in enumerate(pool.imap_unordered(_one_keyed, jobs, chunksize=1)):
                cp.save(key, C.cp_value(rec))
                if k % 50 == 0: log(f'control {k}/{len(jobs)} {time.time() - t0:.0f}s')
    D = pd.DataFrame([cp.get(case_key(j)) for j in alljobs]).sort_values(['control', 'span', 'period', 'array_bp', 'seg_bp', 'divergence', 'rep']).reset_index(drop=True)
    return call_controls(D)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', default=C.OUT); ap.add_argument('--workers', type=int, default=1); ap.add_argument('--n-cell', type=int, default=10)
    ap.add_argument('--quick', action='store_true', help='the small design of the tests (resume checks)')
    import checkpoint as CK
    CK.add_args(ap)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); t0 = time.time()
    cells = design(a.n_cell, quick=a.quick)
    # progressive saving (2026-11-27): unit = planted case; calls, power and validation after loading. The real loci are composition
    # donors of the backgrounds, so their table and FASTA are inputs of the fingerprint
    _, negp = neg_pool()
    cp = CK.Checkpoint(a.out, 'rec02_controls' + ('_quick' if a.quick else ''), fresh=a.fresh or None,
                       params=dict(settings=C.settings_fingerprint(), code=C.code_md5('rec02_controls', 'rec01_profile', 'mp01_recurrence', 'mp_common', 'mp05_profile_calls_controls'),
                                   inputs=C.input_fingerprint(extra=[negp]), cells=cells))
    D = run(cells, workers=a.workers, cp=cp); cp.finish()
    TCOL = [c for c in ('seconds_v2', 'seconds_v1', 'seconds_local', 'seconds_dispersed') if c in D.columns]   # differ from run to run: kept out of the result table (byte-identical after a resume)
    C.write_tsv(D[['control', 'span', 'period', 'array_bp', 'seg_bp', 'divergence', 'rep'] + TCOL], os.path.join(a.out, C.fname('TIMING_controls_rec_v2')))
    D = D.drop(columns=TCOL)
    C.write_tsv(D, os.path.join(a.out, C.fname('CONTROLS_RAW_rec_v2')))
    PW = power_table(D); C.write_tsv(PW, os.path.join(a.out, C.fname('CONTROLS_POWER_rec_v2')))
    V = validation_table(PW); C.write_tsv(V, os.path.join(a.out, C.fname('METHOD_VALIDATION_rec_profile')))
    C.write_tsv(strata_table(PW), os.path.join(a.out, C.fname('METHOD_VALIDATION_rec_profile_strata'))); C.run_info(a.out, 'controls')
    print(V.to_string()); print(f'rec02 done: {len(D)} controls, {time.time() - t0:.0f}s')


if __name__ == '__main__':
    main()
