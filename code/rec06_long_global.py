#!/usr/bin/env python
"""rec06_long_global.py (SatChain v5.0, 2026-11-29): LONG-UNIT GLOBAL recurrence of a locus (decision RC2), scale 'multi_kb_composite_unit'.

Question: does a multi-kb composite unit (pilot examples 12-23 kb; unit length and internal features may vary between copies) recur IN
TANDEM across the locus, and how much of the locus do the recurring units explain?  This is a NEW typed measure beside the short-period
GLOBAL of rec01 (one nucleotide period <= 300 bp over the locus, columns global_*_v2): nothing of rec01 is renamed, redefined or
overwritten, and a negative short-period GLOBAL says nothing about this scale (RC1 / RC2).  The architecture class is not read, neither
as input nor as truth (class P is a description, not a positive set).  De novo from the sequence: no table of an older run is used.

Candidate units (sequence only)
  16-mer anchor pairs of the locus (rec01.anchors_v2: 1/4 sampled, <= 20 occurrences, >= 1 kb apart) AFTER the pairs that a short local
  tandem unit explains are dropped, exactly as rec01.dispersed_stats does: pairs of a local-unit k-mer (it recurs at < 1 kb somewhere)
  and pairs with both ends in local-unit domains.  rec01.tandem_long_spans on the remaining direct pairs gives (start, end, unit_bp):
  stretches of pairs of ONE offset whose first positions follow each other at <= 2 kb over >= 0.75 x offset.  Kept: unit_bp >=
  LONG_UNIT_MIN_BP.  Spans that overlap and whose units differ by <= UNIT_LEN_TOL are one UNIT ARRAY (the copies of a unit whose length
  varies give one span per pair of neighbouring copies, each with its own offset).  The DOMINANT unit array is the one of smallest unit
  among the arrays whose extent is >= DOMINANT_EXTENT_SHARE of the longest (the pairs copy k / copy k + 2 give an array of twice the
  unit over the same extent; it is written as 'multiple_of_dominant_unit', never counted as further copies).
Statistic
  global_long_cov = callable (non-N) bp of the locus inside the union of ALL candidate spans / callable bp of the locus: the fraction of
  the locus explained by tandem arrangement of a long unit.  Also: global_long_unit_bp (median offset of the dominant array),
  global_long_n_copies (unit copies of the dominant array: complete units from its start, plus the last incomplete one when it holds
  >= LAST_COPY_MIN_SHARE of a unit; the raw ratio extent / unit is in global_long_span_over_unit), global_long_n_spans.  The extent of
  an array runs from its first to its last anchor: the short tandem part of the first unit lies before it and is not counted.
Independent evidence (reported in their own columns, not part of the call)
  adjacent_block_homology_median / _min : for neighbouring unit copies k, k + 1 of the dominant array, the share of copy k (of the last
     copy when that one is incomplete) covered by k-mer chain blocks to its neighbour (rec04.prep_seq + pair_blocks_prepared: >= 6
     sampled 16-mers on one diagonal, >= 300 bp); adjacent_block_orientation_direct_share = share of the block bp in direct orientation.
  copy_length_cv : CV of the lengths of the complete copies, the boundaries being the walk start + offset of the span that starts at each
     copy.  Resolution about 100 bp (pairs whose offsets differ by less are one span with one mean offset: CV 0 by construction).
Null (P of global_long_cov)
  the locus with its composition, its short tandem arrays and its repeated elements kept and their long-range arrangement destroyed: the
  sequence is cut into consecutive segments of NULL_SEGMENT_BP and the segments are permuted (seed rng_for(key, 'longnull')).
  Sequential draws (rec_common.SeqP): stop at H_STOP null values >= observed, cap ROUNDS[0]; a second round to ROUNDS[-1] only for the
  loci rec_common.needs_more sends on (BH family = species).  No candidate span: P = 1 without a draw.
Call
  global_long_call = q <= ALPHA (BH per species) AND global_long_cov >= GLOBAL_LONG_MIN_COV AND copies >= GLOBAL_LONG_MIN_COPIES.
  A locus whose callable bp cannot hold GLOBAL_LONG_MIN_COPIES units of LONG_UNIT_MIN_BP is NOT TESTED (reason written, P empty).
Range the method can see (stated, see also the controls)
  unit >= LONG_UNIT_MIN_BP; no upper cut in the code: a span needs two copies (unit <= about half the locus), a call needs
  GLOBAL_LONG_MIN_COPIES (unit <= callable bp / GLOBAL_LONG_MIN_COPIES, column global_long_unit_max_callable_bp).  The part of a unit that
  carries anchors (everything that is not a short tandem array or a > 20-copy repeat) must be >= 0.75 of the unit, or the short tandem
  part <= 2 kb (rec01.REG_SPAN / TAN_GAP): a unit that is mostly satellite array with a short insertion is NOT seen (control
  CHAR-long-composite-units-array-heavy).  Inverted (head-to-head) unit copies are not seen (direct pairs only).  Token / feature-order
  grammar (AR4-AR6) and satellite-interruption junction homology are not part of this script.
Planted controls (synthetic only; rec02 generators; truth is the planting, never a class)
  POS-long-composite-units       unit = [150-bp-monomer array, rebuilt in every copy | unique spacer | 'TE-like' segment], shares
                                 CTRL_ARRAY_SHARE / CTRL_SPACER_SHARE / rest; unit 5 / 12 / 23 kb x 3 / 6 copies x per-copy length jitter
                                 0 / 0.1 of the unit (array part shortened or lengthened) x divergence between copies 0.05 / 0.10 / 0.20
                                 (every spacer / TE copy is diverged by d / 2 from its source: two copies differ by about d; the monomers
                                 of the array are diverged by d from the monomer, as rec02.array_of does)
  NEG-same-family-insertions     ONE long 150-bp array with copies of ONE TE-like segment at irregular places (independent insertions)
  NEG-order-shuffled             the POS sequence with its feature blocks (array / spacer / TE pieces) in a random order that repeats
                                 no run of blocks immediately (squarefree_order: a plain shuffle rebuilds tandems of one block or of a
                                 shorter unit by chance, and those are tandems of a multi-kb unit in truth)
  NEG-unplanted                  independent bases
  NEG-short-tandem-only          one 150-bp array over the whole sequence (the short-period GLOBAL case of rec01)
  CHAR-long-composite-units-array-heavy   the POS unit with 40 % array: outside the stated range, characterisation only
  Call on a control = the rule of the loci at the per-test level (P <= ALPHA and the two floors; a control has no BH family).
  Validation: evidence_status.validate_frame, every POS cell alone >= 0.80, every NEG control type alone <= 0.05.  Fixture numbers are
  never production results.
Outputs (--out; names through rec_common.fname): RECURRENCE_LONG_GLOBAL<tag>, LONG_GLOBAL_UNITS<tag>, CONTROLS_RAW_long_global,
  CONTROLS_POWER_long_global, METHOD_VALIDATION_long_global, TIMING_long_global<tag> (seconds and memory ONLY there: the result tables of
  a resumed run are byte-identical).  Checkpoint units: one locus at its draw cap; one planted case."""
import os, sys, time, argparse, itertools
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rec_common as C
import rec01_profile as P1
import rec02_controls as C2
import rec04_sequence as S4
from rec_common import R1, ES
C5 = C2.C5                                   # mp05 planting functions (mutate), unchanged

# ------------------------------------------------------------------------------------------------ settings block
# EVERY value below is a PROPOSAL (decision RC2 fixes none of them): to be approved or changed by the author; config/settings.toml
# [recurrence] <key> (or SATCHAIN_REC_<KEY>) overrides the default. They are written in RUN_INFO and in the checkpoint fingerprint.
LONG_UNIT_MIN_BP = int(C.setting('long_unit_min_bp', 3000))                  # PROPOSAL: shortest unit read as 'long' (multi-kb)
NULL_SEGMENT_BP = int(C.setting('long_null_segment_bp', 500))                # PROPOSAL: segment length of the permutation null
GLOBAL_LONG_MIN_COV = float(C.setting('global_long_min_cov', 0.5))           # PROPOSAL: fraction of the locus explained needed for the call
GLOBAL_LONG_MIN_COPIES = int(C.setting('global_long_min_copies', 3))         # PROPOSAL: unit copies of the dominant array needed for the call
UNIT_LEN_TOL = float(C.setting('long_unit_len_tol', 0.15))                   # PROPOSAL: overlapping spans whose units differ by <= this share are one unit array
DOMINANT_EXTENT_SHARE = float(C.setting('long_dominant_extent_share', 0.8))  # PROPOSAL: arrays at least this share of the longest compete for 'dominant' (smallest unit wins)
BOUNDARY_SLACK = float(C.setting('long_boundary_slack', 0.1))                # PROPOSAL: a span that starts within this share of a unit after a copy start gives that copy its length
LAST_COPY_MIN_SHARE = float(C.setting('long_last_copy_min_share', 0.5))      # PROPOSAL: the incomplete last copy counts as a copy from this share of a unit (the count is extent / unit, rounded)
# control design (PROPOSAL; they define the planted sequences, not the test)
CTRL_MONOMER_BP = 150
CTRL_ARRAY_SHARE = 0.15            # share of the unit that is the short tandem array (jitter moves it by +- jitter x unit)
CTRL_SPACER_SHARE = 0.35           # share of the unit that is the unique spacer; the rest is the 'TE-like' segment
CTRL_ARRAY_SHARE_HEAVY = 0.40      # CHAR- cell: array share outside the stated range
CTRL_INSERT_MIN_GAP = 1000         # NEG-same-family-insertions: smallest distance between two inserted copies
CTRL_PLAIN_SPAN = 60000            # span of NEG-unplanted and NEG-short-tandem-only
CTRL_UNITS = (5000, 12000, 23000); CTRL_COPIES = (3, 6); CTRL_JITTER = (0.0, 0.1); CTRL_DIV = (0.05, 0.10, 0.20)
# ------------------------------------------------------------------------------------------------ end of the settings block

METHOD = 'rec06.global_long_v1 (tandem arrangement of a multi-kb unit, segment-permutation null)'
LEVEL = 'global_long_structural'
SCALE = 'multi_kb_composite_unit'
UNIT_DEFINITION = (f'tandem span of 16-mer anchor pairs at one offset >= {LONG_UNIT_MIN_BP} bp (rec01.tandem_long_spans) after removal of the pairs '
                   f'a short local tandem unit explains; overlapping spans whose units differ by <= {UNIT_LEN_TOL:g} are one unit array')
NULL_LONG = f'own sequence cut into consecutive {NULL_SEGMENT_BP}-bp segments, segments permuted'
CV_OK = 'estimated: complete copies of the dominant unit array, boundaries from the offsets of neighbouring copies (resolution about 100 bp)'
CV_NO = 'not estimated: fewer than 2 complete copies'
KEYS = ['control', 'unit_bp', 'n_copies', 'jitter', 'divergence']
TRUTH = {'POS-long-composite-units': 'POS', 'NEG-same-family-insertions': 'NEG', 'NEG-order-shuffled': 'NEG', 'NEG-unplanted': 'NEG',
         'NEG-short-tandem-only': 'NEG', 'CHAR-long-composite-units-array-heavy': 'not defined'}
STATED_RANGE = (f'POS = tandem composite units of {CTRL_UNITS[0]}-{CTRL_UNITS[-1]} bp, {CTRL_COPIES[0]}-{CTRL_COPIES[-1]} copies, per-copy length jitter 0-{CTRL_JITTER[-1]:g} of the unit, '
                f'divergence between copies {CTRL_DIV[0]:g}-{CTRL_DIV[-1]:g}, short tandem array {CTRL_ARRAY_SHARE:g} of the unit (+- jitter); sequences without flanks')
REC_COLS = ['span_bp', 'callable_bp', 'global_long_tested', 'global_long_not_tested_reason', 'global_long_cov', 'global_long_unit_bp', 'global_long_n_copies',
            'global_long_n_spans', 'adjacent_block_homology_median', 'adjacent_block_homology_min', 'global_long_P', 'global_long_q', 'global_long_call',
            'global_long_n_draws', 'global_long_P_resolved']
TYPED = ['scale', 'unit_definition', 'null_long', 'rec_version']
EXTRA = ['global_long_cov_bp', 'global_long_span_over_unit', 'global_long_n_unit_arrays', 'global_long_dominant_rel_start0', 'global_long_dominant_rel_end',
         'global_long_unit_max_callable_bp', 'n_adjacent_pairs', 'adjacent_block_orientation_direct_share', 'copy_length_cv', 'copy_length_cv_status',
         'n_tandem_spans_any_unit', 'global_long_null_median', 'global_long_null_max']


def proposals():
    return dict(LONG_UNIT_MIN_BP=LONG_UNIT_MIN_BP, NULL_SEGMENT_BP=NULL_SEGMENT_BP, GLOBAL_LONG_MIN_COV=GLOBAL_LONG_MIN_COV, GLOBAL_LONG_MIN_COPIES=GLOBAL_LONG_MIN_COPIES,
                UNIT_LEN_TOL=UNIT_LEN_TOL, DOMINANT_EXTENT_SHARE=DOMINANT_EXTENT_SHARE, BOUNDARY_SLACK=BOUNDARY_SLACK, LAST_COPY_MIN_SHARE=LAST_COPY_MIN_SHARE, CTRL_MONOMER_BP=CTRL_MONOMER_BP,
                CTRL_ARRAY_SHARE=CTRL_ARRAY_SHARE, CTRL_SPACER_SHARE=CTRL_SPACER_SHARE, CTRL_ARRAY_SHARE_HEAVY=CTRL_ARRAY_SHARE_HEAVY,
                CTRL_INSERT_MIN_GAP=CTRL_INSERT_MIN_GAP, CTRL_PLAIN_SPAN=CTRL_PLAIN_SPAN)


# ------------------------------------------------------------------------------------------------ statistic
def candidate_spans(codes):
    """long-unit tandem spans of one sequence: ([(start, end, unit_bp)] with unit_bp >= LONG_UNIT_MIN_BP, sorted; number of spans of any unit)"""
    n = len(codes)
    I, J, O, Lc, locpos = P1.anchors_v2(codes)
    if len(I) == 0: return [], 0
    dom = P1.local_unit_domains(locpos, n)
    k1 = ~(Lc | (dom[I] & dom[J]))                       # the two filters of rec01.dispersed_stats, in the same order
    spans = P1.tandem_long_spans(I[k1], J[k1], O[k1]) if k1.any() else []
    return sorted((int(max(0, s)), int(min(n, e)), int(d)) for s, e, d in spans if d >= LONG_UNIT_MIN_BP), len(spans)


def cov_bp(codes, spans):
    """callable bp inside the union of the spans"""
    if not spans: return 0
    m = np.zeros(len(codes) + 1, np.int32)
    for s, e, _ in spans: m[s] += 1; m[e] -= 1
    return int(((np.cumsum(m)[:-1] > 0) & (codes < 4)).sum())


def long_cov(codes, callable_bp=None):
    """the statistic alone (null draws): global_long_cov of a sequence"""
    cb = int((codes < 4).sum()) if callable_bp is None else callable_bp
    spans, _ = candidate_spans(codes)
    return cov_bp(codes, spans) / max(1, cb)


def segment_permutation(codes, rng, seg=None):
    """null copy: consecutive segments of seg bp (the last one shorter), in random order. Composition, every <= seg-bp structure (short
    tandem arrays, pieces of repeated elements) and the number of copies of every repeat are kept; the arrangement beyond seg is not."""
    seg = NULL_SEGMENT_BP if seg is None else seg
    n = len(codes); nseg = -(-n // seg)
    if nseg <= 1: return codes.copy()
    idx = (rng.permutation(nseg)[:, None] * seg + np.arange(seg)[None, :]).ravel()
    return codes[idx[idx < n]]


def unit_arrays(spans):
    """spans (sorted) -> unit arrays: dict(start, end, unit_bp = median offset of the members, members). A span joins the first array it
    overlaps whose unit is within UNIT_LEN_TOL of its own; else it opens a new one."""
    G = []
    for s, e, d in spans:
        for g in G:
            if s < g['end'] and e > g['start'] and abs(d - g['unit_bp']) <= UNIT_LEN_TOL * g['unit_bp']:
                g['members'].append((s, e, d)); g['start'] = min(g['start'], s); g['end'] = max(g['end'], e)
                g['unit_bp'] = float(np.median([m[2] for m in g['members']])); break
        else: G.append(dict(start=s, end=e, unit_bp=float(d), members=[(s, e, d)]))
    return G


def dominant_array(G):
    """index of the dominant unit array: smallest unit among the arrays whose extent is >= DOMINANT_EXTENT_SHARE of the longest"""
    if not G: return None
    ext = [g['end'] - g['start'] for g in G]; top = max(ext)
    return min((i for i in range(len(G)) if ext[i] >= DOMINANT_EXTENT_SHARE * top), key=lambda i: (G[i]['unit_bp'], G[i]['start']))


def unit_copies(g):
    """copies of one unit array: [(start, end, 'complete' | 'incomplete')]. Walk from the array start; the length of a copy is the
    offset of the member span that starts latest at or before (copy start + BOUNDARY_SLACK x unit) and still holds the copy start; the
    walk stops when a whole unit no longer fits; what is left is one incomplete copy."""
    pos = g['start']; out = []; slack = BOUNDARY_SLACK * g['unit_bp']
    while len(out) < 100000:
        cand = [m for m in g['members'] if m[0] <= pos + slack and m[1] > pos]
        if not cand: break
        d = max(cand, key=lambda m: (m[0], -m[2]))[2]
        if pos + d > g['end']: break
        out.append((int(pos), int(pos + d), 'complete')); pos += d
    if g['end'] > pos: out.append((int(pos), int(g['end']), 'incomplete'))
    return out


def count_copies(copies, unit_bp):
    """complete copies, plus the incomplete last one when it holds >= LAST_COPY_MIN_SHARE of a unit"""
    n = sum(1 for c in copies if c[2] == 'complete')
    return n + int(any(c[2] == 'incomplete' and (c[1] - c[0]) >= LAST_COPY_MIN_SHARE * unit_bp for c in copies))


def adjacent_homology(codes, copies):
    """per pair of neighbouring copies: (share of copy k covered by chain blocks to copy k + 1, share of block bp in direct orientation).
    When copy k + 1 is the incomplete last copy the share is taken on that copy (a complete copy cannot be covered by a shorter one)."""
    if len(copies) < 2: return []
    prep = [S4.prep_seq(codes[a:b]) for a, b, _ in copies]; out = []
    for k in range(len(copies) - 1):
        A, B = prep[k], prep[k + 1]; blocks = S4.pair_blocks_prepared(A, B)
        on_b = copies[k + 1][2] == 'incomplete'
        iv = [(b[2], b[3]) for b in blocks] if on_b else [(b[0], b[1]) for b in blocks]
        tot = sum(b[1] - b[0] for b in blocks)
        out.append((R1.union_len(iv) / max(1, (B if on_b else A)['callable']), (sum(b[1] - b[0] for b in blocks if b[4]) / tot) if tot else np.nan))
    return out


def _empty(n, callable_bp):
    r = dict(span_bp=int(n), callable_bp=int(callable_bp), global_long_tested=True, global_long_not_tested_reason='', global_long_cov=0.0, global_long_unit_bp=np.nan,
             global_long_n_copies=0, global_long_n_spans=0, adjacent_block_homology_median=np.nan, adjacent_block_homology_min=np.nan, global_long_P=np.nan,
             global_long_n_draws=0, global_long_P_resolved=True, global_long_cov_bp=0, global_long_span_over_unit=np.nan, global_long_n_unit_arrays=0,
             global_long_dominant_rel_start0=np.nan, global_long_dominant_rel_end=np.nan, global_long_unit_max_callable_bp=int(callable_bp // GLOBAL_LONG_MIN_COPIES),
             n_adjacent_pairs=0, adjacent_block_orientation_direct_share=np.nan, copy_length_cv=np.nan, copy_length_cv_status=CV_NO, n_tandem_spans_any_unit=0,
             global_long_null_median=np.nan, global_long_null_max=np.nan)
    return r


def analyse(codes, key, n_max=C.ROUNDS[0]):
    """long-unit GLOBAL test of one sequence (locus or control). key = the name that seeds the null draws (rng_for(key, 'longnull'): the
    first draws of a higher cap are the draws of the lower cap). Returns (record, unit rows); coordinates of the unit rows are relative to
    the sequence, 0-based half-open. Deterministic: no seconds, no memory in the record."""
    n = len(codes); callable_bp = int((codes < 4).sum()); rec = _empty(n, callable_bp)
    need = GLOBAL_LONG_MIN_COPIES * LONG_UNIT_MIN_BP
    if callable_bp < need:
        rec.update(global_long_tested=False, global_long_cov=np.nan, global_long_n_copies=np.nan, global_long_n_spans=np.nan,
                   global_long_not_tested_reason=f'callable bp {callable_bp} < {need} = {GLOBAL_LONG_MIN_COPIES} copies x {LONG_UNIT_MIN_BP} bp (the locus cannot hold the minimum number of copies of the shortest long unit)')
        return rec, []
    spans, nany = candidate_spans(codes); rec['n_tandem_spans_any_unit'] = nany
    if not spans:
        rec.update(global_long_P=1.0)                                   # nothing observed: P = 1 without a draw
        return rec, []
    cbp = cov_bp(codes, spans); cov = cbp / max(1, callable_bp)
    G = unit_arrays(spans); di = dominant_array(G); g = G[di]; copies = unit_copies(g); unit = g['unit_bp']
    hom = adjacent_homology(codes, copies)
    full = [c[1] - c[0] for c in copies if c[2] == 'complete']
    rec.update(global_long_cov=cov, global_long_cov_bp=cbp, global_long_unit_bp=unit, global_long_n_copies=count_copies(copies, unit), global_long_n_spans=len(spans),
               global_long_span_over_unit=(g['end'] - g['start']) / unit, global_long_n_unit_arrays=len(G), global_long_dominant_rel_start0=g['start'], global_long_dominant_rel_end=g['end'],
               n_adjacent_pairs=len(hom))
    if hom:
        h = [x[0] for x in hom]; o = [x[1] for x in hom if not np.isnan(x[1])]
        rec.update(adjacent_block_homology_median=float(np.median(h)), adjacent_block_homology_min=float(np.min(h)), adjacent_block_orientation_direct_share=float(np.mean(o)) if o else np.nan)
    if len(full) >= 2: rec.update(copy_length_cv=float(np.std(full) / np.mean(full)), copy_length_cv_status=CV_OK)
    sp = C.SeqP(cov); rng = C.rng_for(key, 'longnull')
    for _ in range(int(n_max)):
        sp.add(long_cov(segment_permutation(codes, rng), callable_bp))
        if sp.resolved: break
    rec.update(global_long_P=sp.p, global_long_n_draws=sp.n, global_long_P_resolved=bool(sp.resolved), global_long_null_median=float(np.median(sp.nulls)), global_long_null_max=float(max(sp.nulls)))
    rows = []
    for i, a in enumerate(G):
        k = int(round(a['unit_bp'] / unit)) if i != di else 1
        rel = 'dominant' if i == di else ('multiple_of_dominant_unit' if k >= 2 and abs(a['unit_bp'] - k * unit) <= UNIT_LEN_TOL * a['unit_bp'] and a['start'] < g['end'] and a['end'] > g['start'] else 'other')
        for s, e, d in a['members']:
            rows.append(dict(row_type='candidate_span', unit_array=i + 1, unit_array_relation=rel, copy_index=0, copy_status='', rel_start0=int(s), rel_end=int(e), length_bp=int(e - s), unit_bp=float(d)))
    for j, (s, e, stt) in enumerate(copies):
        rows.append(dict(row_type='unit_copy', unit_array=di + 1, unit_array_relation='dominant', copy_index=j + 1, copy_status=stt, rel_start0=int(s), rel_end=int(e), length_bp=int(e - s), unit_bp=float(unit)))
    return rec, rows


def _call_rule(p_or_q, cov, copies):
    return (p_or_q <= C.ALPHA) & (cov >= GLOBAL_LONG_MIN_COV) & (copies >= GLOBAL_LONG_MIN_COPIES)


def add_calls(df, by='species'):
    """BH q of global_long_P inside each family (species) and the call; a locus that was not tested has no P, no q and is not called"""
    df = df.copy()
    df['global_long_q'] = C.bh_by(df, 'global_long_P', by)
    df['global_long_call'] = _call_rule(df.global_long_q, df.global_long_cov, df.global_long_n_copies).fillna(False).astype(bool) & df.global_long_tested.astype(bool)
    return df


def add_evidence(df, validation='PROVISIONAL', why=''):
    """the five evidence columns of evidence_status.py. No power cell is attached to a locus here, so a tested locus that is not called is
    UNRESOLVED (never 'not detected'); a call under a method that is not VALIDATED in this run is SUPPORTED_PROVISIONAL."""
    df = df.copy(); obs = []; st = []; rs = []
    for r in df.to_dict('records'):
        tested = bool(r['global_long_tested']); called = bool(r['global_long_call'])
        obs.append('yes' if tested and (r['global_long_n_spans'] or 0) > 0 else 'no'); st.append(ES.status(tested, called, validation))
        if not tested: rs.append(r['global_long_not_tested_reason'])
        elif called: rs.append(f'q <= {C.ALPHA}, fraction of locus explained >= {GLOBAL_LONG_MIN_COV}, copies >= {GLOBAL_LONG_MIN_COPIES}' + (f'; method {validation}: {why}' if validation != 'VALIDATED' else ''))
        elif not r['global_long_n_spans']: rs.append('no candidate long-unit span; no power cell attached to this locus')
        else:
            f = ([f'q {r["global_long_q"]:.3g} > {C.ALPHA}'] if not r['global_long_q'] <= C.ALPHA else []) + ([f'fraction explained {r["global_long_cov"]:.2f} < {GLOBAL_LONG_MIN_COV}'] if r['global_long_cov'] < GLOBAL_LONG_MIN_COV else []) \
                + ([f'copies {int(r["global_long_n_copies"])} < {GLOBAL_LONG_MIN_COPIES}'] if r['global_long_n_copies'] < GLOBAL_LONG_MIN_COPIES else [])
            rs.append('candidate spans observed, not called: ' + ', '.join(f))
    df['observed'] = obs; df['evidence_status'] = st; df['status_reason'] = rs; df['method'] = METHOD; df['method_validation'] = validation
    return df


# ------------------------------------------------------------------------------------------------ run on loci
_G = {}


def _fasta(species):
    f = _G.setdefault('fas', {})
    if species not in f: f[species] = C.Fasta(C.FA[species])          # opened on first use: only the genomes of the asked loci
    return f[species]


def _locus(job):
    r, n_max = job; t0 = time.time()
    c = _fasta(r['species']).codes(r['chrom'], int(r['start0']), int(r['end']))
    rec, rows = analyse(c, r['locus_id'], n_max=n_max)
    ident = dict(locus_id=r['locus_id'], species=r['species'], chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']))
    rec = dict(ident, **rec)
    units = [dict(locus_id=r['locus_id'], species=r['species'], chrom=r['chrom'], **u, start0=int(r['start0']) + u['rel_start0'], end=int(r['start0']) + u['rel_end']) for u in rows]
    return dict(rec=rec, units=units, timing=dict(locus_id=r['locus_id'], span_bp=rec['span_bp'], draw_cap=int(n_max), n_draws=rec['global_long_n_draws'], seconds=round(time.time() - t0, 2), rss_mb=round(C.rss_mb())))


def unit_key(locus, cap=C.ROUNDS[0]):
    """checkpoint unit: one locus at one draw cap"""
    return f'{locus}|{int(cap)}'


def run_loci(loci, workers=1, n_max=C.ROUNDS[0], log=print, cp=None, caps=None):
    """every locus of the table at its cap (caps: {locus: cap}, default n_max). Each finished locus is saved at once in cp (parent
    process); saved loci are not run again. Returns {locus: saved value} of the asked loci."""
    cp = cp if cp is not None else P1._NoCheckpoint(); caps = caps or {}
    recs = loci.to_dict('records'); keys = {r['locus_id']: unit_key(r['locus_id'], caps.get(r['locus_id'], n_max)) for r in recs}
    jobs = [(r, caps.get(r['locus_id'], n_max)) for r in recs if not cp.done(keys[r['locus_id']])]
    jobs.sort(key=lambda j: -(j[0]['end'] - j[0]['start0']))
    if len(jobs) < len(recs): log(f'checkpoint: {len(recs) - len(jobs)} of {len(recs)} loci already saved at these caps, {len(jobs)} to run')
    t0 = time.time()
    if workers <= 1 or len(jobs) <= 1:
        for k, j in enumerate(jobs):
            v = _locus(j); cp.save(keys[j[0]['locus_id']], C.cp_value(v))
            log(f'locus {k + 1}/{len(jobs)} {j[0]["locus_id"]} {v["rec"]["span_bp"]} bp {time.time() - t0:.0f}s')
    else:
        from multiprocessing import Pool
        with Pool(min(workers, len(jobs)), maxtasksperchild=20) as pool:
            for k, v in enumerate(pool.imap_unordered(_locus, jobs)):
                cp.save(keys[v['rec']['locus_id']], C.cp_value(v)); log(f'locus {k + 1}/{len(jobs)} {v["rec"]["locus_id"]} {v["rec"]["span_bp"]} bp {time.time() - t0:.0f}s')
    return {l: cp.get(keys[l]) for l in sorted(keys)}


def _frame(vals):
    return pd.DataFrame([vals[l]['rec'] for l in sorted(vals)]).reset_index(drop=True)


def escalate(vals, loci, log=print, cp=None, workers=1):
    """adaptive round(s), as rec01.escalate: the loci whose P is not resolved and not rejected by BH in their species go to the next cap
    (same seeds: the first draws are the same draws); each rerun is a checkpoint unit of its own. Returns {locus: value at its last cap}."""
    vals = dict(vals)
    for cap in C.ROUNDS[1:]:
        P = add_calls(_frame(vals)); m = np.zeros(len(P), bool)
        for _, ix in P.groupby('species').groups.items():
            d = P.loc[ix]
            m[P.index.get_indexer(ix)] |= C.needs_more(d.global_long_P.values, d.global_long_P_resolved.astype(bool).values, d.global_long_n_draws.values, cap)
        ids = set(P.locus_id[m])
        if not ids: break
        log(f'adaptive round: {len(ids)} loci to {cap} draws')
        vals.update(run_loci(loci[loci.locus_id.isin(ids)], workers=workers, log=log, cp=cp, caps={l: cap for l in ids}))
    return vals


# ------------------------------------------------------------------------------------------------ planted controls
def composite_pieces(unit_bp, n_copies, jitter, d, rng, array_share=None):
    """feature blocks of a tandem of composite units: [(kind, codes)] = n_copies x (array, spacer, TE). The array of every copy is rebuilt
    (rec02.array_of, monomers diverged by d); spacer and TE copies are diverged by d / 2 from their sources (two copies differ by about d)."""
    a0 = (CTRL_ARRAY_SHARE if array_share is None else array_share) * unit_bp; sp_len = int(round(CTRL_SPACER_SHARE * unit_bp)); te_len = int(unit_bp - round(a0) - sp_len)
    mono = C2.monomer(CTRL_MONOMER_BP, rng); S = C2.bg_iid(sp_len, rng); T = C2.bg_iid(te_len, rng); out = []
    for _ in range(n_copies):
        a_len = max(2 * CTRL_MONOMER_BP, int(round(a0 + (jitter * unit_bp * rng.uniform(-1, 1) if jitter else 0.0))))
        out += [('array', C2.array_of(mono, a_len, d, rng)[:a_len]), ('spacer', C5.mutate(S, d / 2, rng)), ('TE', C5.mutate(T, d / 2, rng))]
    return out


def squarefree_order(kinds, rng):
    """a random order of the blocks in which NO run of block kinds is immediately repeated (a square-free word of the kinds; random
    backtracking). Why not a plain shuffle: a plain shuffle of n x (array, spacer, TE) often puts blocks of one kind side by side
    (TE TE TE TE) or rebuilds a shorter unit in tandem (TE array TE array TE array); such a sequence IS a tandem of a multi-kb unit and
    its truth is not negative. Returns the indices of the blocks in their new order."""
    names = sorted(set(kinds)); left = {k: kinds.count(k) for k in names}; n = len(kinds); word = []

    def square_at_end():
        m = len(word)
        return any(word[m - 2 * p:m - p] == word[m - p:] for p in range(1, m // 2 + 1))

    def grow():
        if len(word) == n: return True
        for k in [names[i] for i in rng.permutation(len(names))]:
            if not left[k]: continue
            word.append(k); left[k] -= 1
            if not square_at_end() and grow(): return True
            word.pop(); left[k] += 1
        return False

    if not grow(): raise ValueError('no square-free order of these blocks')
    pool = {k: [int(i) for i in rng.permutation([i for i, x in enumerate(kinds) if x == k])] for k in names}
    return [pool[k].pop() for k in word]


def make(kind, unit_bp, n_copies, jitter, d, rng):
    """one planted sequence (int8 codes)"""
    if kind == 'NEG-unplanted': return C2.bg_iid(CTRL_PLAIN_SPAN, rng)
    if kind == 'NEG-short-tandem-only': return C2.array_of(C2.monomer(CTRL_MONOMER_BP, rng), CTRL_PLAIN_SPAN, d, rng)[:CTRL_PLAIN_SPAN]
    if kind in ('POS-long-composite-units', 'CHAR-long-composite-units-array-heavy'):
        return np.concatenate([p[1] for p in composite_pieces(unit_bp, n_copies, jitter, d, rng, CTRL_ARRAY_SHARE_HEAVY if kind.startswith('CHAR') else None)])
    if kind == 'NEG-order-shuffled':
        pc = composite_pieces(unit_bp, n_copies, jitter, d, rng)
        return np.concatenate([pc[i][1] for i in squarefree_order([p[0] for p in pc], rng)])
    if kind == 'NEG-same-family-insertions':
        n = unit_bp * n_copies; te_len = int(unit_bp - round(CTRL_ARRAY_SHARE * unit_bp) - int(round(CTRL_SPACER_SHARE * unit_bp)))
        out = C2.array_of(C2.monomer(CTRL_MONOMER_BP, rng), n, d, rng)[:n]; T = C2.bg_iid(te_len, rng)
        for p in C2.free_positions(n, [te_len + 10] * n_copies, rng, min_gap=CTRL_INSERT_MIN_GAP): out = C2.put(out, C5.mutate(T, d / 2, rng), int(p))
        return out
    raise ValueError(kind)


def design(n_cell=6, quick=False):
    """control cells: dict(kind, unit_bp, n_copies, jitter, d, n). quick = the small design of the tests"""
    cells = []
    def add(kind, unit_bp=0, n_copies=0, jitter=0.0, d=0.0, n=n_cell): cells.append(dict(kind=kind, unit_bp=unit_bp, n_copies=n_copies, jitter=jitter, d=d, n=n))
    if quick:
        add('POS-long-composite-units', 5000, 3, 0.0, 0.05); add('POS-long-composite-units', 12000, 4, 0.0, 0.10); add('POS-long-composite-units', 12000, 4, 0.1, 0.10)
        add('POS-long-composite-units', 23000, 3, 0.0, 0.20); add('NEG-same-family-insertions', 12000, 4, 0.0, 0.10); add('NEG-order-shuffled', 12000, 4, 0.0, 0.10)
        add('NEG-unplanted'); add('NEG-short-tandem-only', d=0.10); add('CHAR-long-composite-units-array-heavy', 12000, 4, 0.0, 0.10)
        return cells
    for u, c, j, d in itertools.product(CTRL_UNITS, CTRL_COPIES, CTRL_JITTER, CTRL_DIV): add('POS-long-composite-units', u, c, j, d)
    for u, c, d in itertools.product(CTRL_UNITS, CTRL_COPIES, CTRL_DIV):
        add('NEG-same-family-insertions', u, c, 0.0, d); add('NEG-order-shuffled', u, c, 0.0, d)
    add('NEG-unplanted', n=3 * n_cell)
    for d in CTRL_DIV:
        add('NEG-short-tandem-only', d=d); add('CHAR-long-composite-units-array-heavy', 12000, 4, 0.0, d)
    return cells


def case_key(job):
    """checkpoint unit: one planted case (cell and replicate); the same names seed the case"""
    cell, rep = job
    return '|'.join(map(str, ('lgctl', cell['kind'], cell['unit_bp'], cell['n_copies'], cell['jitter'], cell['d'], rep)))


def _one(job):
    cell, rep = job; key = case_key(job); t0 = time.time()
    seq = make(cell['kind'], cell['unit_bp'], cell['n_copies'], cell['jitter'], cell['d'], C.rng_for(*key.split('|')))
    rec, _ = analyse(seq, key)
    rec.update(control=cell['kind'], unit_bp=cell['unit_bp'], n_copies=cell['n_copies'], jitter=cell['jitter'], divergence=cell['d'], rep=rep, truth=TRUTH[cell['kind']],
               seconds_long_global=round(time.time() - t0, 2))
    return key, rec


def call_controls(D):
    D = D.copy()
    D['global_long_call'] = _call_rule(D.global_long_P, D.global_long_cov, D.global_long_n_copies).fillna(False).astype(bool) & D.global_long_tested.astype(bool)
    return D


def run_controls(cells, cp=None, workers=1, log=print):
    """every planted case of the design; with a checkpoint cp each finished case is saved at once and saved cases are not run again.
    The table is built from the saved values, sorted; the call is made after loading. Column seconds_long_global is timing (main moves
    it to the timing table)."""
    cp = cp if cp is not None else P1._NoCheckpoint()
    alljobs = [(c, r) for c in cells for r in range(c['n'])]
    jobs = [j for j in alljobs if not cp.done(case_key(j))]
    if len(jobs) < len(alljobs): log(f'checkpoint: {len(alljobs) - len(jobs)} of {len(alljobs)} planted cases already saved, {len(jobs)} to run')
    t0 = time.time()
    if workers <= 1 or len(jobs) <= 1:
        for k, j in enumerate(jobs):
            key, rec = _one(j); cp.save(key, C.cp_value(rec))
            if k % 20 == 0: log(f'control {k}/{len(jobs)} {time.time() - t0:.0f}s')
    else:
        from multiprocessing import Pool
        with Pool(min(workers, len(jobs)), maxtasksperchild=100) as pool:
            for k, (key, rec) in enumerate(pool.imap_unordered(_one, jobs, chunksize=1)):
                cp.save(key, C.cp_value(rec))
                if k % 20 == 0: log(f'control {k}/{len(jobs)} {time.time() - t0:.0f}s')
    D = pd.DataFrame([cp.get(case_key(j)) for j in alljobs]).sort_values(KEYS + ['rep']).reset_index(drop=True)
    return call_controls(D)


def power_table(D):
    """one row per control cell: n, called, rate, truth (POS / NEG / not defined)"""
    rows = []
    for k, g in D.groupby(KEYS):
        t = g.truth.iloc[0]; r = dict(zip(KEYS, k))
        r.update(level=LEVEL, truth=t, n=len(g), called_v2=int(g.global_long_call.sum()), rate_v2=round(float(g.global_long_call.mean()), 3),
                 reading={'POS': 'sensitivity (power)', 'NEG': 'false-positive rate'}.get(t, 'characterisation only'))
        rows.append(r)
    return pd.DataFrame(rows)


def validation_table(PW):
    """method_validation of the level (evidence_status.validate_frame, per-cell rule): EVERY POS cell alone >= 0.80 and EVERY NEG control
    type alone <= 0.05; pooled counts are written for reading only. Cells of truth 'not defined' are not scored."""
    pos = PW[PW.truth == 'POS']; neg = PW[PW.truth == 'NEG']
    V = ES.validate_frame(pos, neg, 'called_v2', tuple(KEYS)); mv = V['validation']
    w = pos.called_v2 / pos.n; wi = w.idxmin() if len(w) else None
    return pd.DataFrame([dict(level=LEVEL, version='v2', method=METHOD, pos_n=int(pos.n.sum()), pos_called=int(pos.called_v2.sum()), neg_n=int(neg.n.sum()), neg_called=int(neg.called_v2.sum()),
                              sensitivity=round(pos.called_v2.sum() / max(1, pos.n.sum()), 3), false_positive_rate=round(neg.called_v2.sum() / max(1, neg.n.sum()), 3),
                              weakest_pos_cell='' if wi is None else f'{pos.control[wi]} unit {pos.unit_bp[wi]} copies {pos.n_copies[wi]} jitter {pos.jitter[wi]} div {pos.divergence[wi]}: {w[wi]:.2f}',
                              method_validation=mv, stated_range=STATED_RANGE, failing_cells='; '.join(V['failing']) if mv != 'VALIDATED' else '')])


# ------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', default=C.OUT); ap.add_argument('--loci', help='TSV with a locus_id column (default: every locus of the loci table)')
    ap.add_argument('--workers', type=int, default=1); ap.add_argument('--tag', default=''); ap.add_argument('--n-cell', type=int, default=6)
    ap.add_argument('--quick', action='store_true', help='the small control design of the tests')
    ap.add_argument('--controls-only', action='store_true', help='planted controls, power and validation only (no locus is read)')
    import checkpoint as CK
    CK.add_args(ap)
    a = ap.parse_args()
    if not a.out: raise SystemExit('rec06_long_global: no output folder (--out, SATCHAIN_REC_OUT or a configured run root)')
    os.makedirs(a.out, exist_ok=True); t0 = time.time()
    code = C.code_md5('rec06_long_global', 'rec01_profile', 'rec02_controls', 'rec04_sequence', 'mp04_sequence_indices', 'mp01_recurrence', 'mp_common', 'mp05_profile_calls_controls')
    sett = dict(C.settings_fingerprint(), **proposals())
    # ---- planted controls (synthetic; no genome is read): unit = planted case
    cells = design(a.n_cell, quick=a.quick)
    cpc = CK.Checkpoint(a.out, 'rec06_long_global_controls' + ('_quick' if a.quick else ''), fresh=a.fresh or None, params=dict(settings=sett, code=code, cells=cells))
    D = run_controls(cells, cp=cpc, workers=a.workers); cpc.finish()
    timing = [dict(kind='control', id='|'.join(map(str, [r[k] for k in KEYS] + [r['rep']])), span_bp=r['span_bp'], draw_cap=C.ROUNDS[0], n_draws=r['global_long_n_draws'], seconds=r['seconds_long_global'], rss_mb='')
              for r in D.to_dict('records')]
    D = D.drop(columns=['seconds_long_global'])
    C.write_tsv(D[KEYS + ['rep', 'truth'] + [c for c in D.columns if c not in KEYS + ['rep', 'truth']]], os.path.join(a.out, C.fname('CONTROLS_RAW_long_global')))
    PW = power_table(D); C.write_tsv(PW, os.path.join(a.out, C.fname('CONTROLS_POWER_long_global')))
    V = validation_table(PW); C.write_tsv(V, os.path.join(a.out, C.fname('METHOD_VALIDATION_long_global')))
    mv = V.method_validation.iloc[0]; why = V.failing_cells.iloc[0] or ('control set missing' if mv == 'PROVISIONAL' else '')
    if a.quick: mv, why = 'PROVISIONAL', 'quick control design: not the validation of the stated range'        # the loci of a --quick call are never read under a validated method
    print(PW.to_string()); print(V.drop(columns=['stated_range']).to_string())
    nl = 0; ncall = 0
    if not a.controls_only:
        # ---- loci: unit = locus at its draw cap; BH, calls and the adaptive round after loading
        L = C.load_loci()
        if a.loci: L = L[L.locus_id.isin(set(pd.read_csv(a.loci, sep='\t').locus_id))]
        cp = CK.Checkpoint(a.out, f'rec06_long_global{a.tag}', fresh=a.fresh or None, params=dict(settings=sett, code=code, inputs=C.input_fingerprint(), loci=sorted(L.locus_id)))
        vals = run_loci(L, workers=a.workers, cp=cp); vals = escalate(vals, L, cp=cp, workers=a.workers); cp.finish()
        P = add_calls(_frame(vals)) if vals else pd.DataFrame(columns=['locus_id', 'species', 'chrom', 'start0', 'end'] + REC_COLS)
        for c, v in zip(TYPED, (SCALE, UNIT_DEFINITION, NULL_LONG, C.VERSION)): P[c] = v
        P = add_evidence(P, mv, why) if len(P) else P
        P['unit_of_replication'] = 'locus'
        head = ['locus_id', 'species', 'chrom', 'start0', 'end'] + REC_COLS + TYPED
        C.write_tsv(P[head + [c for c in P.columns if c not in head]], os.path.join(a.out, C.fname(f'RECURRENCE_LONG_GLOBAL{a.tag}')))
        ucols = ['locus_id', 'species', 'chrom', 'row_type', 'unit_array', 'unit_array_relation', 'copy_index', 'copy_status', 'rel_start0', 'rel_end', 'start0', 'end', 'length_bp', 'unit_bp']
        U = pd.DataFrame([u for l in sorted(vals) for u in vals[l]['units']], columns=ucols)
        U['scale'] = SCALE; U['coordinates'] = '0-based half-open; rel_* = relative to the locus start0'; U['rec_version'] = C.VERSION
        C.write_tsv(U, os.path.join(a.out, C.fname(f'LONG_GLOBAL_UNITS{a.tag}')))
        timing += [dict(kind='locus', id=v['timing']['locus_id'], **{k: v['timing'][k] for k in ('span_bp', 'draw_cap', 'n_draws', 'seconds', 'rss_mb')}) for _, v in sorted(vals.items())]
        nl = len(P); ncall = int(P.global_long_call.sum()) if len(P) else 0
    timing.append(dict(kind='TOTAL', id=f'workers {a.workers}', span_bp=sum(t['span_bp'] for t in timing), draw_cap='', n_draws=sum(t['n_draws'] for t in timing), seconds=round(time.time() - t0, 1), rss_mb=round(C.rss_mb())))
    C.write_tsv(pd.DataFrame(timing), os.path.join(a.out, C.fname(f'TIMING_long_global{a.tag}')))
    C.run_info(a.out, 'long_global' + a.tag, method=METHOD, scale=SCALE, method_validation=mv, proposals=' '.join(f'{k}={v}' for k, v in proposals().items()),
               controls=len(D), loci_tested=nl, controls_only=a.controls_only)
    print(f'rec06 done: {len(D)} planted cases, validation {mv}; {nl} loci, long-unit GLOBAL called {ncall}; {time.time() - t0:.0f}s')


if __name__ == '__main__':
    main()
