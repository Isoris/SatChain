#!/usr/bin/env python
"""rec05_assemble.py (SatChain v5.0, 2026-11-26; RC1 / RC2 / RC5 / RC6 / RC7 / RC9 added 2026-11-29): evidence status of every recurrence
result, the graph of supported relations and the summary tables.  Reads the tables of rec01-rec07 in one folder; writes long tables with
the columns of evidence_status.py (observed, evidence_status, status_reason, method, method_validation).

 EVIDENCE_recurrence_per_locus   one row per locus x level. Levels: local, global, dispersed, local_inverted, global_inverted (rec01),
                                 local_period_gt3 (RC1: the LOCAL call without the windows of period 2-3 bp), global_long_structural
                                 (RC2: rec06, when its table is in the folder). Every row is SCALE-TYPED (columns scale, object_type,
                                 structural_claim): the rec01 levels are nucleotide-sequence periodicity and support no claim about
                                 monomer / module / HOR / composite-unit organisation on their own; local_dinuc_only is in the reason.
 EVIDENCE_between_pairs          one row per locus pair x index (FCS_w, ROI_g, ROI_l, ASI, DSI, OSI, BSI, BSI_tc)
                                 F8c (2026-11-29): the CALL of a row is its decision_state, never the point q.
                                   decision_state  rejected | not_rejected | undecided | not_computed(budget) | not_tested
                                   2026-12-02 (lane L23): a statistic the budget stopped is undecided / not_computed(budget), never not_rejected or
                                   not_tested; a decided non-rejection in a BH family from which pairs are missing by budget states no absence
                                   decision_basis  sequential_ci (BH on the bounds of the interval of the exact P) | bh_q_fixed_rounds
                                                   (BH q on the P of a fixed schedule) | bh_q_tail_mode (a NON-DEFAULT mode: the BH
                                                   family holds P values read from the fitted tail; never above SUPPORTED_PROVISIONAL)
                                   P_lo, P_hi      bounds of the exact P at the last look of the statistic; n_draws = draws used
                                   P_kind          what the column P is: exact | by_construction | empirical | point_value_at_stop
                                                   (sequential_ci: (1 + h) / (1 + n) at a data-dependent stop: NOT a valid P value) |
                                                   exp_tail (extrapolation: NOT a valid P value)
                                   P, q            DESCRIPTIVE columns (kept under their old names): under sequential_ci they are
                                                   point values; no status reads them there. F8d: q is EMPTY on a row whose
                                                   decision_state is undecided (q_note says so), here and in <index>_q of the edges.
 GRAPH_edges_v2 / GRAPH_nodes_v2 / GRAPH_components_v2   edge rule of mp06, unchanged: >= 2 of {FCS_w (PN), ROI_g (CN), ASI (CN), BSI}
                                 with decision rejected and positive excess.  An edge is SUPPORTED only when >= 2 of its passing
                                 indices are SUPPORTED; column token_evidence: 'complete' only when every token index of the pair
                                 is DECIDED; 'undecided: ...' when an index is not settled; 'partial: ...' after a budget stop.
 GRAPH_undecided_pairs_v2        F8c: the pairs that are NOT in the edge table only because an index is undecided or was not computed
                                 (passed + open indices >= 2): edge_state 'undecided (not absent)'.
 GRAPH_summary_v2                F8c: per scope: edges, edges holding an open index, pairs undecided (not absent), pairs decided
                                 without an edge (every index that could make the edge is decided), pairs without an edge of which an index was
                                 not tested (unresolved, not absent), and the BH families under a resolution limit.
 PROMOTED_recurrence             the rows with evidence_status = SUPPORTED, nothing else (promotion rule of evidence_status.py)
 SUMMARY_*                       calls by class (v1 beside v2 when a baseline is given), status counts, method validation of every measure
Status rule (evidence_status.status): tested and passed -> SUPPORTED when the method is VALIDATED, else SUPPORTED_PROVISIONAL; not passed
 -> NOT_DETECTED_WITH_VALIDATED_POWER only when the method is VALIDATED and the planted POS- cases of the object's own cell are recovered
 at >= MIN_POWER; otherwise UNRESOLVED; not testable -> NOT_TESTED.
RC7 hold (settings [recurrence] global_inverted_hold, default true): the GLOBAL-inverted level keeps every observation and raw value, but
 its method validation is written PROVISIONAL whatever its controls give, so no row is SUPPORTED and no absence is stated.
RC5: the token indices are validated per SIZE cell (components); a pair outside the planted sizes has a PROVISIONAL method.
The architecture class of a locus is used nowhere in a test or a status: it appears only in the summaries, as a description.
PHASES (2026-12-01, RC4): --phase A (default) = the folder of record, as above. --phase B / --phase C = the folder of that recurrence
 phase ({run}/recurrence_phaseB, {run}/recurrence_phaseC/<X>_<Y>): pair evidence, graph, undecided pairs, resolution and promoted
 tables of that phase ONLY, written in that folder. Every row carries phase and scope. The BH families are the ones rec03 made in
 that folder (scope x test): the phases are never pooled into one family, and no table joins two phases (decision RC4 names own BH
 families for phase C; for phase B the decision is silent, so the families are kept per phase). In a phase-C folder the within-genome
 rows are a copy of phase A and are left out. BSI (rec04) is not computed in phases B / C: column edge_rule_indices_computed of
 GRAPH_summary_v2 says which indices of the edge rule exist. An absent input stops the step (exit 2), nothing is written."""
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rec_common as C
import rec01_profile as P1
import rec03_tokens as T3
from rec_common import ES

SPANS = (20000, 100000, 400000)
MAX_SPAN_FACTOR = 2.5       # a locus longer than this x the largest control span has no power cell
GI_HOLD = bool(C.setting('global_inverted_hold', True))       # RC7
SCALE = dict(local=('nucleotide_sequence', 'sequence_periodicity_2_300bp'), local_period_gt3=('nucleotide_sequence', 'sequence_periodicity_4_300bp'), glob=('nucleotide_sequence', 'one_sequence_period_over_the_locus'),
             dispersed=('nucleotide_sequence', 'dispersed_sequence_blocks'), local_inverted=('nucleotide_sequence', 'inverted_sequence_periodicity'), global_inverted=('nucleotide_sequence', 'one_inverted_arm_unit_over_the_locus'),
             global_long_structural=('multi_kb_composite_unit', 'tandem_arrangement_of_a_multi_kb_unit'))
NO_CLAIM = 'none: sequence-level evidence; a claim on monomer, module, HOR or composite-unit organisation needs its own object-level evidence (RC1)'


def rd(out, pat):
    """tables of one stem; pat is the old glob form '<stem>_*<ext>' (names with and without a date are read)"""
    ext = '.tsv.gz' if pat.endswith('.tsv.gz') else '.tsv'; stem = pat[:-len('_*' + ext)]
    return C.read_tables(out, stem, ext, scoped=stem.startswith('MSSP_BETWEEN_'))


def mv_of(V, **sel):
    if V is None: return 'PROVISIONAL'
    d = V
    for k, v in sel.items(): d = d[d[k] == v]
    return d.method_validation.iloc[0] if len(d) else 'PROVISIONAL'


# ------------------------------------------------------------------------------------------------ power cells of the profile
def profile_cells(PW):
    """power per level and span cell, with the planted case the statement is about. {level: {span: (power, text)}}"""
    cells = {'local': {}, 'global': {}, 'dispersed': {}, 'local_period_gt3': {}}
    if PW is None: return cells
    for span in SPANS:
        for lev in ('local', 'local_period_gt3'):
            d = PW[(PW.level == lev) & (PW.control == 'POS-local-array') & (PW.span == span)]
            for arr in (1500, 6000):
                x = d[d.array_bp == arr]
                if len(x):
                    pw = float((x.called_v2 / x.n).min())
                    if pw >= ES.MIN_POWER or arr == 6000:
                        cells[lev][span] = (pw, f'planted array >= {arr / 1000:g} kb, period {int(x.period.min())}-{int(x.period.max())} bp, divergence <= {x.divergence.max():.0%}, span {span // 1000} kb: weakest cell recovered {pw:.2f}'); break
        d = PW[(PW.level == 'dispersed') & (PW.control == 'POS-dispersed-separated-copies') & (PW.span == span) & (PW.divergence <= 0.10)]
        for seg in (600, 1500):
            x = d[d.seg_bp >= seg]
            if len(x):
                pw = float((x.called_v2 / x.n).min())
                if pw >= ES.MIN_POWER or seg == 1500:
                    cells['dispersed'][span] = (pw, f'4 separated copies of a non-tandem segment >= {seg} bp, <= {x.divergence.max():.0%} from the source, span {span // 1000} kb: weakest cell recovered {pw:.2f}'); break
    g = PW[(PW.level == 'global') & (PW.truth == 'POS')]
    if len(g):
        pw = float((g.called_v2 / g.n).min())
        for span in SPANS: cells['global'][span] = (pw, f'one array over >= 85 % of the sequence, divergence <= {g.divergence.max():.0%} (controls of 20 kb; the statistic is a share of windows): weakest cell recovered {pw:.2f}')
    # strand-aware levels (2026-11-27): the statement is the strongest planted head-to-head case whose weakest cell is recovered
    cells['local_inverted'] = {}; cells['global_inverted'] = {}
    for span in SPANS:
        d = PW[(PW.level == 'local_inverted') & (PW.control == 'POS-inverted-tandem') & (PW.span == span)]
        best = None
        for arr, umin, dmax in ((1500, 20, 0.30), (1500, 60, 0.30), (6000, 60, 0.30), (6000, 60, 0.10), (6000, 150, 0.10)):
            x = d[(d.array_bp >= arr) & (d.period >= umin) & (d.divergence <= dmax)]
            if len(x):
                pw = float((x.called_v2 / x.n).min()); best = (pw, f'head-to-head array >= {arr / 1000:g} kb, arm unit {int(x.period.min())}-{int(x.period.max())} bp, divergence <= {x.divergence.max():.0%}, span {span // 1000} kb: weakest cell recovered {pw:.2f}')
                if pw >= ES.MIN_POWER: break
        if best: cells['local_inverted'][span] = best
    g = PW[(PW.level == 'global_inverted') & (PW.truth == 'POS')]
    if len(g):
        pw = float((g.called_v2 / g.n).min())
        for span in SPANS: cells['global_inverted'][span] = (pw, f'one head-to-head array over the whole sequence, arm unit {int(g.period.min())}-{int(g.period.max())} bp, divergence <= {g.divergence.max():.0%}: weakest cell recovered {pw:.2f}')
    return cells


def cell_for(span, cells):
    if not cells or span > MAX_SPAN_FACTOR * max(cells): return None, f'span {span} bp is outside the spans of the planted controls (<= {max(SPANS) // 1000} kb x {MAX_SPAN_FACTOR:g})'
    k = min(cells, key=lambda s: abs(np.log(s) - np.log(max(span, 1))))
    return cells[k]


def locus_evidence(P, PW, V, hold=None):
    hold = GI_HOLD if hold is None else hold
    cells = profile_cells(PW); rows = []
    spec = (('local', 'local_call_v2', 'longest_periodic_bp', 'local_longest_P', 'local_longest_q', P1.METHOD['local'], lambda r: r.longest_periodic_bp >= P1.LOCAL_MIN_BP, 'local'),
            ('global', 'global_call_v2', 'global_same_period_share', 'global_P', 'global_q', P1.METHOD['glob'], lambda r: r.global_same_period_share >= P1.GLOBAL_MIN, 'glob'),
            ('dispersed', 'dispersed_call_v2', 'dispersed_cov_v2', 'dispersed_P', 'dispersed_q', P1.METHOD['dispersed'], lambda r: r.dispersed_n_blocks_v2 >= 1, 'dispersed'))
    if 'local_inverted_P' in P.columns:                        # strand-aware levels, their own method ids; the three rows above are not touched
        spec += (('local_inverted', 'local_inverted_call', 'longest_inverted_bp', 'local_inverted_P', 'local_inverted_q', P1.METHOD['local_inverted'], lambda r: r.longest_inverted_bp >= P1.LOCAL_MIN_BP, 'local_inverted'),
                 ('global_inverted', 'global_inverted_call', 'global_inverted_share', 'global_inverted_P', 'global_inverted_q', P1.METHOD['global_inverted'], lambda r: r.global_inverted_share >= P1.GLOBAL_MIN, 'global_inverted'))
    if 'local_longest_gt3_P' in P.columns:                     # RC1: the > 3 bp reading as a typed row of its own
        spec += (('local_period_gt3', 'local_call_period_gt3', 'longest_periodic_bp_gt3', 'local_longest_gt3_P', 'local_longest_gt3_q', P1.METHOD['local_period_gt3'], lambda r: r.longest_periodic_bp_gt3 >= P1.LOCAL_MIN_BP, 'local_period_gt3'),)
    # the planted cases are read at P = 1 / (1 + 99). A family (level x species) whose BH threshold for one more test is below that P
    # cannot borrow their power: its non-detections are UNRESOLVED, never NOT_DETECTED_WITH_VALIDATED_POWER (gate item 2)
    read_p = 1.0 / (1 + C.ROUNDS[0]); strict = {}
    for lev, call, val, pc, qc, meth, seen, sk in spec:
        if pc in P.columns:
            for sp, d in P.groupby('species'): strict[(lev, sp)] = C.p_threshold_new_test(d[pc])
    for r in P.itertuples():
        for lev, call, val, pc, qc, meth, seen, sk in spec:
            mv0 = mv_of(V, level=lev, version='v2'); held = bool(hold and lev == 'global_inverted')
            mv = 'PROVISIONAL' if held else mv0
            tested = bool(getattr(r, 'local_tested', True)) and pd.notna(getattr(r, pc, np.nan))
            passed = bool(getattr(r, call, False)) if tested else False
            pw, txt = cell_for(int(r.span_bp), cells.get(lev, {})) if tested else (None, '')
            thr = strict.get((lev, r.species), 1.0)
            if tested and not passed and thr < read_p - 1e-12:
                pw, txt = None, (f'controls read at P = {read_p:.2g}, but this family (no or few calls) needs P <= {thr:.2g} for one more call: '
                                 f'their power does not apply ({txt})')
            if held: pw = None
            st = ES.status(tested, passed, mv, pw)
            if not tested: why = getattr(r, 'local_not_tested_reason', None) or 'statistic not available'
            elif passed: why = f'q = {getattr(r, qc):.3g} against the stated null; {val} = {getattr(r, val):.4g}' + ('' if mv == 'VALIDATED' else f'; method {mv}: not promoted')
            elif st == 'NOT_DETECTED_WITH_VALIDATED_POWER': why = 'absence at stated power: ' + txt
            else: why = ('method ' + mv + '; ' if mv != 'VALIDATED' else '') + ('power cell: ' + txt if txt else 'no power cell')
            if held: why += f'; RC7 hold: no validated call and no validated absence for GLOBAL inverted until an operating range is approved (its controls in this run: {mv0})'
            if lev == 'local' and bool(getattr(r, 'local_dinuc_only', False)): why += '; dinucleotide level only: called through windows of fundamental period 2-3 bp, not called without them (see level local_period_gt3)'
            rows.append(dict(locus_id=r.locus_id, species=r.species, arch_class=r.arch_class, span_bp=int(r.span_bp), level=lev, scale=SCALE[sk][0], object_type=SCALE[sk][1], structural_claim=NO_CLAIM,
                             value=getattr(r, val, np.nan), P=getattr(r, pc, np.nan), q=getattr(r, qc, np.nan),
                             cell_power=pw, observed='yes' if (tested and seen(r)) else 'no', evidence_status=st, status_reason=why, method=meth, method_validation=mv, hold='RC7' if held else ''))
    return pd.DataFrame(rows)


def long_evidence(LG, Vl):
    """RC2: rows of the long-unit GLOBAL measure (rec06), a level of its own with its own method id and validation"""
    rows = []; mv = mv_of(Vl, level='global_long_structural', version='v2')
    for r in LG.itertuples():
        tested = _b(getattr(r, 'global_long_tested', False)) and pd.notna(getattr(r, 'global_long_P', np.nan)); passed = _b(getattr(r, 'global_long_call', False)) if tested else False
        st = ES.status(tested, passed, mv, None)
        if not tested: why = str(getattr(r, 'global_long_not_tested_reason', '') or 'statistic not available')
        elif passed: why = f'q = {r.global_long_q:.3g} against the segment-permutation null; fraction of the locus explained {r.global_long_cov:.3g}, unit {r.global_long_unit_bp:.0f} bp x {r.global_long_n_copies:.3g}' + ('' if mv == 'VALIDATED' else f'; method {mv}: not promoted')
        else: why = ('method ' + mv + '; ' if mv != 'VALIDATED' else '') + 'no per-locus power cell: a non-detection is not an absence (a 2-300 bp GLOBAL negative is not one either)'
        ns = getattr(r, 'global_long_n_spans', 0)
        rows.append(dict(locus_id=r.locus_id, species=r.species, arch_class=getattr(r, 'arch_class', ''), span_bp=int(r.span_bp), level='global_long_structural', scale=SCALE['global_long_structural'][0], object_type=SCALE['global_long_structural'][1],
                         structural_claim='tandem arrangement of a multi-kb unit (sequence anchors); order of typed features and junction homology are separate evidence layers (AR2, AR4-AR6), not part of this row',
                         value=getattr(r, 'global_long_cov', np.nan), P=getattr(r, 'global_long_P', np.nan), q=getattr(r, 'global_long_q', np.nan), cell_power=None,
                         observed='yes' if (tested and pd.notna(ns) and ns > 0) else 'no', evidence_status=st, status_reason=why, method='rec06.global_long_v1 (tandem arrangement of a multi-kb unit, segment-permutation null)', method_validation=mv, hold=''))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ pairs
OBSERVED = {'FCS_w': lambda r: r.FCS_p > 0, 'ROI_g': lambda r: r.n_aligned >= 2, 'ROI_l': lambda r: r.ROI_l > 0, 'ASI': lambda r: r.ASI > 0, 'DSI': lambda r: pd.notna(r.DSI), 'OSI': lambda r: pd.notna(r.OSI)}


def token_cells(PWt):
    cells = {}
    if PWt is None: return cells
    for ix in T3.CTRL_TEST:
        for n in sorted(set(PWt.n_components)):
            d = PWt[(PWt['index'] == ix) & (PWt.truth == 'POS') & (PWt.n_components == n)]
            if len(d): cells[(ix, n)] = (float((d.called / d.n).min()), f'planted pairs with {n} components (noise 0-0.3): weakest POS cell recovered {float((d.called / d.n).min()):.2f} at P <= {d.p_threshold.iloc[0]:.3g}')
    return cells


def _b(v): return str(v).strip().lower() in ('true', '1', '1.0')


def pair_evidence(TK, SQ, PWt, Vt, PWs, Vs, PWx=None, Vx=None):
    """PWx / Vx: power and validation of the cross-genome planted pairs (RC4 phase C); a cross-genome scope without them is PROVISIONAL"""
    rows = []; tc = token_cells(PWt); tcx = token_cells(PWx)
    sizes = tuple(sorted(set(PWt.n_components))) if PWt is not None and len(PWt) else T3.CTRL_SIZES
    sizes_x = tuple(sorted(set(PWx.n_components))) if PWx is not None and len(PWx) else ()
    if TK is not None:
        for ix, test in T3.CTRL_TEST.items():
            pc, qc, ec, dg, fc = test + '_P', test + '_q', test + '_excess', test + '_null_degenerate', test + '_Pfloor'
            fam_thr = {sc: T3.family_threshold(d, test) for sc, d in TK.groupby('scope')} if pc in TK.columns else {}
            # F8c: BH families (scope) of this test in which a P was read from the fitted exponential tail (schedule tail499 or any
            # rounds schedule with the tail on: NON-DEFAULT modes). The tail P is an extrapolation (mc_tail.py), and one tail P moves the
            # BH cut of the whole family, so EVERY row of such a family is capped: a call is at most SUPPORTED_PROVISIONAL, no absence.
            cz_ = TK.budget_censored.map(_b) if 'budget_censored' in TK.columns else pd.Series(False, index=TK.index)
            # 2026-12-02 (lane L23, four-hour limit): scope -> pairs of this BH family that the budget stopped before a count: the family is SCOPED, a non-rejection states no absence
            scoped = {sc: int((cz_[d.index] & pd.to_numeric(d[pc], errors='coerce').isna() & ~d[dg].map(_b)).sum()) if dg in d.columns else int((cz_[d.index] & pd.to_numeric(d[pc], errors='coerce').isna()).sum()) for sc, d in TK.groupby('scope')} if pc in TK.columns else {}
            anyP = [t + '_P' for t in T3.CTRL_TEST.values() if t + '_P' in TK.columns]
            tail_fam = set(TK.loc[TK[test + '_Phow'].fillna('').astype(str).str.startswith('exp_tail'), 'scope']) if test + '_Phow' in TK.columns else set()
            for r in TK.itertuples():
                p = getattr(r, pc, np.nan); deg = _b(getattr(r, dg, False)); cens = _b(getattr(r, 'budget_censored', False)); cross = '+' in str(r.scope)
                tested = C.stat_tested(p, deg)             # F8d: the ONE definition of tested (rec_common.stat_tested), shared with the control tables
                ntr = getattr(r, 'not_tested_reason', ''); ntr = '' if (ntr is None or (isinstance(ntr, float) and np.isnan(ntr))) else str(ntr)
                # sequential_ci schedule (2026-11-29 night): the call is the certified decision of the statistic ('rejected' = BH on the upper
                # bounds of the intervals); 'undecided' is UNRESOLVED whatever its P; the q column is then descriptive
                dec = getattr(r, test + '_decision', ''); dec = dec if isinstance(dec, str) else ''; und = dec == 'undecided'
                passed = bool(tested and ((dec == 'rejected') if dec else (getattr(r, qc) <= C.ALPHA)) and getattr(r, ec) > 0)
                how = getattr(r, test + '_Phow', ''); how = how if isinstance(how, str) else ''; sched = getattr(r, 'mc_schedule', ''); sched = sched if isinstance(sched, str) else ''
                tailmode = bool(not dec and r.scope in tail_fam)
                basis = 'sequential_ci' if dec else ('bh_q_tail_mode' if tailmode else 'bh_q_fixed_rounds')
                dstate = (dec if dec else ('rejected' if getattr(r, qc) <= C.ALPHA else 'undecided' if cens else 'not_rejected')) if tested else ('not_computed(budget)' if (cens and not deg and (pd.isna(getattr(r, 'nA', np.nan)) or (_b(getattr(r, 'composition_index_tested' if ix == 'FCS_w' else 'order_indices_tested', False)) and all(pd.isna(getattr(r, c, np.nan)) for c in anyP)))) else 'not_tested')      # not_computed: the budget ended before the pair was looked at at all
                pkind = '' if pd.isna(p) else ('exact' if how.startswith('exact') else 'by_construction' if how.startswith('by_construction') else 'exp_tail (extrapolation: not a valid P value)' if how.startswith('exp_tail')
                                               else 'point_value_at_stop (descriptive: not a valid P value)' if dec else 'empirical')
                plo, phi, ndr = getattr(r, test + '_Plo', np.nan), getattr(r, test + '_Phi', np.nan), getattr(r, test + '_n_draws', np.nan)
                nmin = min(r.nA, r.nB) if pd.notna(getattr(r, 'nA', np.nan)) else 0
                sz = sizes_x if cross else sizes
                n = T3.size_cell(nmin, sz) if sz else None
                if n is None: mv, pw, txt = 'PROVISIONAL', None, 'number of components outside the planted sizes' + (' (no cross-genome planted pairs in this folder)' if cross and not sizes_x else '')
                else:
                    mv = mv_of(Vx if cross else Vt, index=ix, n_components=n); pw, txt = (tcx if cross else tc).get((ix, n), (None, '')) if tested else (None, '')
                fl = getattr(r, fc, np.nan); thr = fam_thr.get(r.scope, C.ALPHA)
                if dec: fl = np.nan                                                                       # no P floor rule under sequential_ci: the interval says what is resolved
                if not tested and cens and not ntr and dstate == 'not_computed(budget)': ntr = 'wall-time budget reached before the draws of this pair (RC3)'
                und = und or dstate == 'undecided'; scp = scoped.get(r.scope, 0)
                if tested and not passed and (scp or cens or und or tailmode or (pd.notna(fl) and fl > thr)): pw = None      # an unfinished or unresolvable test states no absence; nor does a family read with tail P values
                st = ES.status(tested, passed, 'PROVISIONAL' if (tailmode and mv == 'VALIDATED') else mv, pw)       # F8c: a tail-mode family is never above SUPPORTED_PROVISIONAL
                # F8c: the text of every row states the DECISION STATE and its basis; the point q is named only where BH q on the P column
                # IS the rule of the schedule (fixed rounds), never under sequential_ci
                if dec: dtxt = f'decision {dstate} (sequential_ci: exact P in [{plo:.3g}, {phi:.3g}] after {ndr:.0f} draws; BH on the interval bounds of the family)'
                elif tailmode: dtxt = (f'decision {dstate} by BH q = {getattr(r, qc):.3g} in a family holding P values read from a fitted exponential tail (NON-DEFAULT mode {sched or "rounds + tail"}; this row: {how or "empirical"}): '
                                       'the tail P is an extrapolation, not a valid P value, so the row is at most SUPPORTED_PROVISIONAL and states no absence')
                else: dtxt = f'decision {dstate} (BH q = {getattr(r, qc):.3g} on the P of the fixed schedule {sched or "rounds"})' if tested else ''
                if not tested: why = 'null degenerate: every draw equals the observed value (uninformative)' if deg else (ntr or 'index not defined for this pair (fewer than 3 aligned components, or no shared label)')
                elif passed: why = f'{dtxt}, excess {getattr(r, ec):.3g} over the {T3.NULL_NAME[test[-2:]]} null' + ('' if mv == 'VALIDATED' else f'; method {mv} for {n if n else "this size"} components: not promoted')
                elif st == 'NOT_DETECTED_WITH_VALIDATED_POWER': why = f'{dtxt}; absence at stated power: ' + txt
                else:
                    why = dtxt + '; ' + ('method ' + mv + '; ' if mv != 'VALIDATED' else '') + ('power cell: ' + txt if txt else 'no power cell')
                    if und and not dec: why += '; wall-time budget reached before the rounds of this pair were finished (RC3): unresolved, not an absence'
                    elif und: why += (f'; undecided: the interval of its exact P [{getattr(r, test + "_Plo", np.nan):.3g}, {getattr(r, test + "_Phi", np.nan):.3g}] after {getattr(r, test + "_n_draws", np.nan):.0f} draws does not settle the BH decision of its family'
                                    + (' (wall-time budget reached)' if cens else ' (last look of this pair, or no later look could certify one more rejection)') + ': unresolved, not an absence')
                    elif cens: why += '; wall-time budget reached before the draws of this pair were finished (RC3): unresolved, not an absence'
                    elif pd.notna(fl) and fl > thr: why += f'; smallest P this test can return ({fl:.3g}: {getattr(r, test + "_Phow", "")}) is above the P one more call needs in this family ({thr:.3g}): not resolvable for this pair alone (short structures: see EVIDENCE_order_groups)'
                if tested and scp: why += f'; BH family SCOPED: {scp} pairs of it were stopped by the wall-time budget before a count and are not in it' + ('' if passed else ': unresolved, not an absence')
                if _b(getattr(r, 'tokens_truncated', False)): why += f'; a locus of this pair was cut to its first {T3.T.CAP} components'
                # F8d: the point q of an UNDECIDED row is withheld (empty), so nobody can filter on it; q_note says why
                rows.append(dict(A=r.A, B=r.B, scope=r.scope, index=ix, null=T3.NULL_NAME[test[-2:]], value=getattr(r, ix, np.nan), P=p, q=np.nan if dstate == 'undecided' else getattr(r, qc, np.nan),
                                 q_note='withheld: decision undecided (a point q is not a decision)' if dstate == 'undecided' else '', excess=getattr(r, ec, np.nan), cell_power=pw,
                                 observed='yes' if (pd.notna(getattr(r, 'nA', np.nan)) and OBSERVED[ix](r)) else 'no', evidence_status=st, status_reason=why, method='rec03.' + test, method_validation=mv,
                                 size_cell=n if n else '', p_floor=fl, phase=getattr(r, 'phase', 'C' if cross else 'A'), mc_decision=dec, P_lo=plo, P_hi=phi,
                                 n_draws=ndr, P_tail_reported=getattr(r, test + '_Ptail', np.nan), decision_state=dstate, decision_basis=basis, P_kind=pkind, mc_schedule=sched))
    if SQ is not None:
        def vrow(prefix, default):
            if Vs is None or not len(Vs): return 'PROVISIONAL'
            d = Vs[Vs['index'].astype(str).str.startswith(prefix)]
            return d.method_validation.iloc[-1] if len(d) else default
        mv = vrow('BSI (shared block', vrow('BSI (', 'PROVISIONAL')); mvt = vrow('BSI_tc', 'PROVISIONAL')
        pw_all = None
        if PWs is not None:
            d = PWs[(PWs.truth == 'POS') & (PWs.divergence <= 0.10) & (PWs.seg_bp != 600) & ((PWs['index'] == 'BSI') if 'index' in PWs.columns else True)]
            if len(d): pw_all = float((d.called / d.n).min())
        for r in SQ.itertuples():
            tested = bool(r.candidate) and pd.notna(r.BSI_P)
            passed = bool(tested and r.BSI_q <= C.ALPHA and r.n_blocks > 0 and (pd.isna(r.BSI_excess) or r.BSI_excess > 0))
            st = ES.status(tested, passed, mv, pw_all if tested else None)
            if not tested: why = f'not a candidate pair (fewer than {8} shared 1/16-sampled 16-mers): BSI not computed'
            elif passed: why = f'decision rejected (BH q = {r.BSI_q:.3g} on the P of the fixed schedule); {int(r.n_blocks)} blocks' + ('' if mv == 'VALIDATED' else f'; method {mv}: not promoted')
            elif st == 'NOT_DETECTED_WITH_VALIDATED_POWER': why = f'absence at stated power: shared block >= 1.5 kb or shared tandem family at <= 10 % divergence, weakest cell recovered {pw_all:.2f} (controls of 20 kb)'
            else: why = ('method ' + mv + '; ' if mv != 'VALIDATED' else '') + 'no power cell reaches the minimum'
            rows.append(dict(A=r.A, B=r.B, scope=r.species, index='BSI', null='shorter locus as order-2 Markov copy', value=r.BSI if pd.notna(r.BSI) else (0.0 if tested else np.nan), P=r.BSI_P, q=r.BSI_q, excess=r.BSI_excess,
                             cell_power=pw_all if tested else None, observed='yes' if (pd.notna(r.n_blocks) and r.n_blocks > 0) else 'no', evidence_status=st, status_reason=why, method='rec04.BSI', method_validation=mv, size_cell='', p_floor=np.nan, phase='A',
                             decision_state=('rejected' if r.BSI_q <= C.ALPHA else 'not_rejected') if tested else 'not_tested', decision_basis='bh_q_fixed_rounds', P_kind='empirical' if tested else ''))
            if hasattr(r, 'BSI_tc_P'):        # RC6: sharing beyond a shared tandem family, a separate index (never replaces BSI; not in the edge rule)
                tt = bool(tested and pd.notna(r.BSI_tc_P)); nk = getattr(r, 'BSI_tc_n_blocks', 0)
                pt = bool(tt and r.BSI_tc_q <= C.ALPHA and pd.notna(nk) and nk > 0 and (pd.isna(r.BSI_tc_excess) or r.BSI_tc_excess > 0))
                s2 = ES.status(tt, pt, mvt, None)
                if not tt: w2 = 'BSI not computed for this pair' if not tested else 'no block between the two loci'
                elif pt: w2 = f'decision rejected (BH q = {r.BSI_tc_q:.3g} on the P of the fixed schedule); {int(nk)} blocks outside tandem domains shared by both loci (stratum {r.tc_stratum})' + ('' if mvt == 'VALIDATED' else f'; method {mvt}: not promoted')
                else: w2 = ('method ' + mvt + '; ' if mvt != 'VALIDATED' else '') + f'stratum {r.tc_stratum}: no sharing shown beyond the shared tandem sequence; no power cell: not an absence'
                rows.append(dict(A=r.A, B=r.B, scope=r.species, index='BSI_tc', null='tandem-preserving null of the shorter locus' if (tt and r.tc_stratum == 'shared_tandem_block') else 'as BSI (no shared tandem block)', value=r.BSI_tc if pd.notna(r.BSI_tc) else 0.0,
                                 P=r.BSI_tc_P, q=r.BSI_tc_q, excess=r.BSI_tc_excess, cell_power=None, observed='yes' if (pd.notna(nk) and nk > 0) else 'no', evidence_status=s2, status_reason=w2, method='rec04.BSI_tc', method_validation=mvt, size_cell='', p_floor=np.nan, phase='A',
                                     decision_state=('rejected' if r.BSI_tc_q <= C.ALPHA else 'not_rejected') if tt else 'not_tested', decision_basis='bh_q_fixed_rounds', P_kind='empirical' if tt else ''))
    return pd.DataFrame(rows)


EDGE_INDICES = ('FCS_w', 'ROI_g', 'ASI', 'BSI')
OPEN_STATES = ('undecided', 'not_computed(budget)')


def _pair_states(E):
    """per pair: the indices of the edge rule that passed, and those that are OPEN (decision undecided, or not computed because of the
    wall-time budget). Returns (frame per pair, the core rows)."""
    core = E[E['index'].isin(EDGE_INDICES)].copy()
    core['passed'] = core.evidence_status.isin(['SUPPORTED', 'SUPPORTED_PROVISIONAL']); core['supported'] = core.evidence_status.eq('SUPPORTED')
    core['open'] = core.decision_state.fillna('').astype(str).isin(OPEN_STATES) if 'decision_state' in core.columns else False
    g = core.groupby(['A', 'B', 'scope']).agg(n_sig_indices=('passed', 'sum'), n_supported_indices=('supported', 'sum'),
                                              indices_passed=('index', lambda s: ';'.join(s[core.loc[s.index, 'passed']])),
                                              n_open_indices=('open', 'sum'), indices_open=('index', lambda s: ';'.join(s[core.loc[s.index, 'open']]))).reset_index()
    return g, core


def graph_resolution(E, TK=None, EG=None):
    """F8c items 4 and 8 (decision RC9: a network that lacks evidence stays qualified). Returns
      U  pairs that are NO edge only because indices are open: passed + open >= 2 with passed < 2: edge_state 'undecided (not absent)'
      S  summary per scope and for all scopes: pairs, edges, edges with an open index, pairs undecided, pairs decided without an edge
      F  the BH families (token tests: rec03.resolution_table; order groups) with what their schedule can certify."""
    g, _ = _pair_states(E); g['edge'] = g.n_sig_indices >= 2; g['could'] = ~g.edge & (g.n_sig_indices + g.n_open_indices >= 2)
    U = g[g.could][['A', 'B', 'scope', 'n_sig_indices', 'indices_passed', 'n_open_indices', 'indices_open']].copy()
    # 2026-12-02 (lane L23): what an untested index hides. missing = indices of the edge rule computed in this folder that have no decision for the pair
    have = [i for i in EDGE_INDICES if i in set(E['index'])]; ds_ = E.decision_state.fillna('').astype(str) if 'decision_state' in E.columns else pd.Series('', index=E.index)
    dec_ = E[E['index'].isin(EDGE_INDICES) & ds_.isin(['rejected', 'not_rejected'])].groupby(['A', 'B', 'scope']).size(); ix_ = pd.MultiIndex.from_frame(g[['A', 'B', 'scope']])
    g['n_decided'] = dec_.reindex(ix_).fillna(0).astype(int).to_numpy(); bud_ = set(map(tuple, E[ds_.eq('not_computed(budget)')][['A', 'B', 'scope']].itertuples(index=False, name=None)))
    g['n_untested'] = (len(have) - g.n_decided - g.n_open_indices).clip(lower=0); g['unresolved'] = ~g.edge & ~g.could & (g.n_sig_indices + g.n_open_indices + g.n_untested >= 2); g['budget'] = [k in bud_ for k in g[['A', 'B', 'scope']].itertuples(index=False, name=None)]
    U['edge_state'] = 'undecided (not absent)'
    U['reason'] = [f'{a} of the 2 indices an edge needs passed; {b} open ({io}): the statistic is undecided or was not computed, so this pair is neither an edge nor a non-edge' for a, b, io in zip(U.n_sig_indices, U.n_open_indices, U.indices_open)]
    F = T3.resolution_table(TK) if TK is not None and len(TK) else pd.DataFrame()
    if EG is not None and len(EG) and 'P' in EG.columns:
        rows = []
        for (stm, sc), d in EG.groupby(['stratum', 'scope']):
            P = pd.to_numeric(d.P, errors='coerce'); m = int(P.notna().sum())
            if not m: continue
            q = pd.to_numeric(d.q, errors='coerce'); ex = pd.to_numeric(d.excess, errors='coerce'); fl = pd.to_numeric(d.p_floor, errors='coerce'); floor = float(fl.min()) if fl.notna().any() else np.nan
            nr = int(((q <= C.ALPHA) & (ex > 0)).sum()); cap = int(pd.to_numeric(d.n_draws, errors='coerce').max())
            r = dict(scope=sc, test=f'order_group({stm})', schedule='fixed rounds / exact enumeration (rec07)', m=m, alpha=C.ALPHA, last_look_or_cap=cap, smallest_P_certifiable=floor, n_rejected=nr, n_not_rejected=m - nr, n_undecided=0, max_draws_used=cap, family_scope='complete')
            for kk in T3.RESOLUTION_K:
                t = min(1.0, C.ALPHA * kk / m); r[f'bh_threshold_k{kk}'] = t
                if kk > m: r[f'draws_needed_k{kk}'] = ''; r[f'reachable_k{kk}'] = f'not applicable: the family has {m} groups'
                else: r[f'draws_needed_k{kk}'] = int(np.ceil(1.0 / t - 1)); r[f'reachable_k{kk}'] = 'yes (smallest P floor of a group in the family)' if floor <= t else f'no: smallest P floor of the family {floor:.2g}'
            mk = int(np.ceil(floor * m / C.ALPHA - 1e-12)) if floor == floor else ''; r['min_k_certifiable'] = mk
            r['reading'] = (f'RESOLUTION LIMIT: a rejection needs at least {mk} groups rejected together (smallest P floor {floor:.2g}); {nr} rejected: few or no calls reflect the draws / orders available, not an absence' if mk != '' and mk > 1 and nr < mk
                            else f'{nr} rejected, {m - nr} not rejected')
            rows.append(r)
        if rows: F = pd.concat([F, pd.DataFrame(rows)], ignore_index=True)
    lim = F[F.reading.astype(str).str.startswith('RESOLUTION LIMIT')] if len(F) else F
    S = []
    for sc, d in list(g.groupby('scope')) + [('all', g)]:
        fl = lim[lim.scope == sc] if (len(lim) and sc != 'all') else lim
        ne, nu, no = int(d.edge.sum()), int(d.could.sum()), int((d.edge & (d.n_open_indices > 0)).sum())
        S.append(dict(scope=sc, pairs=len(d), edges=ne, edges_supported=int((d.edge & (d.n_supported_indices >= 2)).sum()), edges_with_an_open_index=no, pairs_undecided_not_absent=nu,
                      pairs_decided_without_edge=int((~d.edge & ~d.could & ~d.unresolved).sum()), pairs_unresolved_untested_index=int(d.unresolved.sum()), pairs_every_index_decided=int((d.n_decided >= len(have)).sum()), pairs_no_index_decided=int((d.n_decided == 0).sum()), pairs_with_a_budget_stop=int(d.budget.sum()), pairs_with_an_open_index=int((d.n_open_indices > 0).sum()), bh_families_under_resolution_limit=len(fl),
                      families_under_resolution_limit='; '.join(f'{r.scope} {r.test} (m {r.m})' for r in fl.itertuples())[:2000],
                      reading=(f'{ne} edges; {nu} further pairs are UNDECIDED (not absent): they could be edges once their open indices are settled' if nu else f'{ne} edges; no pair is held back by an open index')
                              + (f'; {int(d.unresolved.sum())} pairs without an edge have an untested index: unresolved, not absent' if int(d.unresolved.sum()) else '')
                              + (f'; {len(fl)} BH families cannot certify a rejection at the draws available (resolution limit): a small or empty network here is NOT evidence of absence' if len(fl) else '')))
    return U, pd.DataFrame(S), F


def graph(E, loci, TK=None):
    """mp06 edge rule on the v2 tables; the status of an edge follows the statuses of the indices that make it.
    RC9: token_evidence = 'complete' when the token indices of the pair were computed without a budget stop AND (F8c) every one of
    them is DECIDED; 'undecided: <indices>' when an index of the edge rule is undecided (its statistic is not settled: the edge stands
    on the indices that passed, the others are open, not failed); 'partial: ...' after a budget stop. Pairs that are no edge only
    because of open indices are listed by graph_resolution (undecided, not absent)."""
    g, core = _pair_states(E)
    havetok = set(); cens = set()
    if TK is not None:
        cz = TK.budget_censored.map(_b) if 'budget_censored' in TK.columns else pd.Series(False, index=TK.index)
        havetok = set(zip(TK.A, TK.B)); cens = set(zip(TK.A[cz], TK.B[cz]))
    ed = g[g.n_sig_indices >= 2].copy()
    ed['token_evidence'] = ['partial: token indices not computed or stopped by the budget' if ((a, b) not in havetok or (a, b) in cens) else (f'undecided: {io} not settled (the edge stands on the indices that passed; an open index is not a failed one)' if no else 'complete')
                            for a, b, no, io in zip(ed.A, ed.B, ed.n_open_indices, ed.indices_open)]
    ed['observed'] = 'yes'; ed['evidence_status'] = np.where(ed.n_supported_indices >= 2, 'SUPPORTED', 'SUPPORTED_PROVISIONAL')
    ed['status_reason'] = [f'{a} indices pass (decision rejected, positive excess): {i}; {b} of them from a VALIDATED method' + (f'; open (undecided or not computed): {io}' if no else '')
                           for a, b, i, no, io in zip(ed.n_sig_indices, ed.n_supported_indices, ed.indices_passed, ed.n_open_indices, ed.indices_open)]
    ed['method'] = 'rec05.edge_rule (mp06 rule: >= 2 of FCS_w, ROI_g, ASI, BSI)'; ed['method_validation'] = np.where(ed.n_supported_indices >= 2, 'VALIDATED', 'PROVISIONAL')
    piv = core.pivot_table(index=['A', 'B'], columns='index', values=['value', 'q'], aggfunc='first'); piv.columns = [f'{i}_{v}' for v, i in piv.columns]      # <index>_q: descriptive (see the header)
    if 'decision_state' in core.columns:
        pd_ = core.pivot_table(index=['A', 'B'], columns='index', values='decision_state', aggfunc='first'); pd_.columns = [f'{i}_decision_state' for i in pd_.columns]; piv = piv.join(pd_)
    ed = ed.merge(piv.reset_index(), on=['A', 'B'], how='left')
    import networkx as nx
    comps = []
    for kind, sub in (('SUPPORTED edges only', ed[ed.evidence_status == 'SUPPORTED']), ('all edges (SUPPORTED + SUPPORTED_PROVISIONAL)', ed)):
        G = nx.Graph(); G.add_edges_from(zip(sub.A, sub.B))
        for i, c in enumerate(sorted(nx.connected_components(G), key=len, reverse=True)):
            cl = pd.Series([loci.arch_class.get(n, '?') for n in c]).value_counts()
            comps.append(dict(edge_set=kind, component=i + 1, n_loci=len(c), classes=';'.join(f'{k}:{v}' for k, v in cl.items()), loci=';'.join(sorted(c)[:60])))
    nodes = loci.loc[sorted(set(E.A) | set(E.B))][['species', 'arch_class', 'dominant_family', 'span_bp']].reset_index()
    for kind, sub in (('degree_supported', ed[ed.evidence_status == 'SUPPORTED']), ('degree_all', ed)):
        nodes[kind] = nodes.locus_id.map(pd.concat([sub.A, sub.B]).value_counts()).fillna(0).astype(int)
    # 2026-12-02 (lane L23): a degree of 0 is a count of edges, never a statement that a locus has no relation; pairs of the node that are not settled stand beside it
    gg = g.copy(); have = [i for i in EDGE_INDICES if i in set(E['index'])]; gg['open_or_untested'] = ((gg.n_open_indices > 0) | (core.assign(d=core.decision_state.fillna('').astype(str).isin(['rejected', 'not_rejected']) if 'decision_state' in core.columns else True).groupby(['A', 'B', 'scope']).d.sum().reindex(pd.MultiIndex.from_frame(gg[['A', 'B', 'scope']])).fillna(0).to_numpy() < len(have))) & (gg.n_sig_indices < 2)
    tot = pd.concat([gg.A, gg.B]).value_counts(); opn = pd.concat([gg.A[gg.open_or_untested], gg.B[gg.open_or_untested]]).value_counts()
    nodes['pairs_of_locus'] = nodes.locus_id.map(tot).fillna(0).astype(int); nodes['pairs_without_edge_not_settled'] = nodes.locus_id.map(opn).fillna(0).astype(int)
    nodes['degree_reading'] = [f'lower bound: {k} of {n} pairs of this locus have an undecided, untested or not computed index' if k else 'every pair of this locus is an edge or decided' for k, n in zip(nodes.pairs_without_edge_not_settled, nodes.pairs_of_locus)]
    return ed, nodes, pd.DataFrame(comps, columns=['edge_set', 'component', 'n_loci', 'classes', 'loci'])


def stop(msg):
    sys.stderr.write('!! rec05_assemble: ' + msg + ' Nothing was written.\n'); raise SystemExit(2)


def phase_rows(TK, phase, out=''):
    """2026-12-01 (request 4 of receipt WIRING): the token pair rows that are the RESULT of a phase folder -> (rows, n rows left out).
      B  every row must be a within-genome pair written by rec03_tokens.py --phase B (column phase = B); anything else stops.
      C  only the cross-genome scopes (X+Y, column phase = C). rec03 also recomputes the within-genome pairs of phase A in a phase-C
         folder: they are a copy of the phase-A computation, never a second result, so they are left out and counted.
    The BH families are those of the folder (scope x test, made by rec03 of that call): a phase is never pooled with another one."""
    if TK is None or not len(TK): stop(f'--phase {phase}: no token pair table (MSSP_BETWEEN_TOKENS_v2*.tsv.gz) in {out} (stage rec_tokens_{phase} writes it).')
    if 'phase' not in TK.columns: stop(f'--phase {phase}: the token pair table of {out} has no column phase (made by code older than 2026-11-29).')
    cross = TK.scope.astype(str).str.contains('+', regex=False); ph = TK.phase.astype(str)
    if phase == 'B':
        bad = sorted(set(ph[ph != 'B'])) + (['cross-genome scope'] if cross.any() else [])
        if bad: stop(f'--phase B: the token pair table of {out} holds rows of {bad}: phase B needs the folder written by rec03_tokens.py --phase B.')
        return TK, 0
    keep = TK[cross]
    if not len(keep): stop(f'--phase C: the token pair table of {out} holds no cross-genome scope (X+Y): phase C needs rec03_tokens.py --cross X,Y --crosswalk <table>.')
    if (keep.phase.astype(str) != 'C').any(): stop(f'--phase C: cross-genome rows of {out} do not carry phase C.')
    return keep.reset_index(drop=True), int((~cross).sum())


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--out', default=C.OUT); ap.add_argument('--tag', default='')
    ap.add_argument('--phase', default='A', choices=['A', 'B', 'C'], help='2026-12-01: A = the folder of record (every table of rec01-rec07; default, unchanged). B / C = the folder of a recurrence phase '
                    '(stages rec_tokens_B / rec_tokens_C): the pair evidence, graph and promoted tables of THAT phase only, in that folder, every row with its phase and scope; no locus-level and no sequence table is read')
    a = ap.parse_args(); out = a.out; tag = a.tag; phase = a.phase
    if not os.path.isdir(out): stop(f'the folder {out} does not exist.')
    loci = C.load_loci().set_index('locus_id')
    P = rd(out, f'RECURRENCE_PROFILE_v2{tag}_*.tsv'); PW = rd(out, 'CONTROLS_POWER_rec_v2_*.tsv'); V = rd(out, 'METHOD_VALIDATION_rec_profile_*.tsv')
    TK = rd(out, f'MSSP_BETWEEN_TOKENS_v2{tag}_*.tsv.gz'); PWt = rd(out, 'CONTROLS_POWER_tokens_*.tsv'); Vt = rd(out, 'METHOD_VALIDATION_tokens_*.tsv')
    PWx = rd(out, 'CONTROLS_POWER_tokens_cross_*.tsv'); Vx = rd(out, 'METHOD_VALIDATION_tokens_cross_*.tsv')
    SQ = rd(out, f'MSSP_BETWEEN_SEQ_v2{tag}_*.tsv.gz'); PWs = rd(out, 'CONTROLS_POWER_seq_*.tsv'); Vs = rd(out, 'METHOD_VALIDATION_seq_*.tsv')
    LG = rd(out, f'RECURRENCE_LONG_GLOBAL{tag}_*.tsv'); Vl = rd(out, 'METHOD_VALIDATION_long_global_*.tsv'); Vg = rd(out, 'METHOD_VALIDATION_order_groups_*.tsv'); EG = rd(out, f'EVIDENCE_order_groups{tag}_*.tsv')
    left_out = 0
    if phase != 'A':       # a phase folder holds token pairs only: the locus levels (rec01, rec06), the sequence indices (rec04) and the order groups (rec07) are phase-A objects
        TK, left_out = phase_rows(TK, phase, out)
        P = PW = V = SQ = PWs = Vs = LG = Vl = Vg = EG = None
        if phase == 'B': PWx = Vx = None
        else: PWt = Vt = None                                  # the cross-genome rows are validated by the cross-genome planted pairs only
        miss = [n for n, t in ((('CONTROLS_POWER_tokens', PWt), ('METHOD_VALIDATION_tokens', Vt)) if phase == 'B' else (('CONTROLS_POWER_tokens_cross', PWx), ('METHOD_VALIDATION_tokens_cross', Vx))) if t is None]
        if miss: stop(f'--phase {phase}: the control tables {miss} are absent in {out} (rec03_tokens.py writes them with the pair table).')
        print(f'phase {phase}: {len(TK)} pair rows in {TK.scope.nunique()} scope(s) {sorted(set(TK.scope))}' + (f'; {left_out} within-genome rows of this folder left out (a copy of the phase-A computation, not a second result)' if left_out else '')
              + '; BH families = scope x test of this folder (no pooling with another phase); BSI (rec04) is not computed in this phase', flush=True)
    prom = []
    if P is not None:
        EL = locus_evidence(P, PW, V)
        if LG is not None and len(LG): EL = pd.concat([EL, long_evidence(LG, Vl)], ignore_index=True)
        C.write_tsv(EL, os.path.join(out, C.fname(f'EVIDENCE_recurrence_per_locus{tag}')))
        s = EL.groupby(['level', 'arch_class', 'evidence_status']).size().unstack(fill_value=0).reset_index(); C.write_tsv(s, os.path.join(out, C.fname(f'SUMMARY_status_by_class{tag}')))
        for c in ('local_recurrence_v1', 'dispersed_recurrence_v1', 'global_periodicity_class_v1', 'local_markov2_P_descriptive'):      # absent when no v1 run is given
            if c not in P.columns: P[c] = np.nan
        cl = P.groupby('arch_class').agg(n=('locus_id', 'size'), local_v2=('local_call_v2', 'sum'), global_v2=('global_call_v2', 'sum'), dispersed_v2=('dispersed_call_v2', 'sum'),
                                         local_v1=('local_recurrence_v1', 'sum'), dispersed_v1=('dispersed_recurrence_v1', 'sum'), global_v1_class_P=('global_periodicity_class_v1', 'sum'),
                                         median_local_cov_v2=('local_cov_v2', 'median'), median_global_share=('global_same_period_share', 'median'), median_general_recurrence_cov=('general_recurrence_cov', 'median'),
                                         median_tandem_long_unit_cov=('tandem_long_unit_cov', 'median'), median_dispersed_cov_v2=('dispersed_cov_v2', 'median'),
                                         local_beyond_markov2_P_le_0p05=('local_markov2_P_descriptive', lambda x: int((x <= 0.05).sum())), period_modal_le_3=('period_modal', lambda x: int((x <= 3).sum()))).reset_index()
        C.write_tsv(cl, os.path.join(out, C.fname(f'SUMMARY_calls_by_class{tag}'))); print(cl.round(3).to_string()); print(s.to_string())
        if 'local_orientation' in P.columns:
            o = P.groupby(['arch_class', 'local_orientation']).size().unstack(fill_value=0)
            for c in ('direct', 'inverted', 'both', 'none'):
                if c not in o.columns: o[c] = 0
            fl = P.groupby('arch_class').agg(both_one_structure=('inverted_coincides_with_direct', 'sum'), selfrc_not_distinguishable=('selfrc_not_distinguishable', 'sum'), global_inverted=('global_inverted_call', 'sum'),
                                             local_dinuc_only=('local_dinuc_only', 'sum'), local_call_period_gt3=('local_call_period_gt3', 'sum'), median_local_dinuc_cov=('local_dinuc_cov', 'median'))
            o = o[['direct', 'inverted', 'both', 'none']].join(fl).reset_index()
            C.write_tsv(o, os.path.join(out, C.fname(f'SUMMARY_orientation_by_class{tag}'))); print(o.round(3).to_string())
        x = EL[EL.evidence_status == 'SUPPORTED'].copy(); x.insert(0, 'object', 'locus:' + x.locus_id + '|' + x.level); x['phase'] = 'A'; x['scope'] = x.species; prom.append(x)
    if TK is not None or SQ is not None:
        EP = pair_evidence(TK, SQ, PWt, Vt, PWs, Vs, PWx, Vx)
        if phase != 'A' and not (EP.phase.astype(str) == phase).all(): stop(f'--phase {phase}: evidence rows of another phase would be written ({sorted(set(EP.phase.astype(str)))}).')
        C.write_tsv(EP, os.path.join(out, C.fname(f'EVIDENCE_between_pairs{tag}', '.tsv.gz')))
        s = EP.groupby(['index', 'scope', 'evidence_status']).size().unstack(fill_value=0).reset_index(); s.insert(2, 'phase', s.scope.map(EP.groupby('scope').phase.first()))
        ds = EP.assign(ds=EP.decision_state.fillna('').astype(str)).groupby(['index', 'scope']).ds      # 2026-12-02: the denominators beside the counts: decided / unresolved / stopped by the budget / not tested
        for nm, fn in (('n_pairs', len), ('n_decided', lambda v: int(v.isin(['rejected', 'not_rejected']).sum())), ('n_undecided', lambda v: int(v.eq('undecided').sum())), ('n_not_computed_budget', lambda v: int(v.eq('not_computed(budget)').sum())), ('n_not_tested', lambda v: int(v.eq('not_tested').sum()))):
            s[nm] = [int(fn(ds.get_group(k))) for k in zip(s['index'], s.scope)]
        C.write_tsv(s, os.path.join(out, C.fname(f'SUMMARY_pair_status_by_index{tag}'))); print(s.to_string())
        ed, nodes, comps = graph(EP, loci, TK)
        U, GS, FR = graph_resolution(EP, TK, EG)          # F8c: undecided pairs counted; resolution of every BH family beside the network
        # 2026-12-01: phase of every row of the pair-level tables (a scope belongs to ONE phase: A / B = a genome, C = X+Y), added as the last column
        sp_ph = EP.groupby('scope').phase.agg(lambda v: ';'.join(sorted(set(map(str, v))))); allph = ';'.join(sorted(set(map(str, EP.phase))))
        have_ix = [i for i in EDGE_INDICES if i in set(EP['index'])]
        for X in (ed, U, GS, FR):
            if 'scope' in X.columns: X['phase'] = X.scope.map(sp_ph).fillna(allph).astype(str) if len(X) else pd.Series(dtype=str)
        comps['phase'] = allph; nodes['phase'] = allph
        GS['edge_rule_indices_computed'] = ';'.join(have_ix) + ('' if len(have_ix) == len(EDGE_INDICES) else f' ({", ".join(i for i in EDGE_INDICES if i not in have_ix)} not computed in this folder: an edge needs 2 of the {len(have_ix)} indices present; a pair without an edge is not shown to lack one of the missing indices)')
        C.write_tsv(ed, os.path.join(out, C.fname(f'GRAPH_edges_v2{tag}'))); C.write_tsv(nodes, os.path.join(out, C.fname(f'GRAPH_nodes_v2{tag}'))); C.write_tsv(comps, os.path.join(out, C.fname(f'GRAPH_components_v2{tag}')))
        C.write_tsv(U, os.path.join(out, C.fname(f'GRAPH_undecided_pairs_v2{tag}'))); C.write_tsv(GS, os.path.join(out, C.fname(f'GRAPH_summary_v2{tag}'))); C.write_tsv(FR, os.path.join(out, C.fname(f'SUMMARY_resolution_families{tag}')))
        print(GS.drop(columns=['families_under_resolution_limit']).to_string(index=False))
        if len(FR): print(FR[[c for c in ('scope', 'test', 'schedule', 'm', 'bh_threshold_k1', 'draws_needed_k1', 'bh_threshold_k10', 'draws_needed_k10', 'bh_threshold_k100', 'draws_needed_k100', 'n_rejected', 'n_not_rejected', 'n_undecided', 'reading') if c in FR.columns]].to_string(index=False))
        print('edges', len(ed), ed.evidence_status.value_counts().to_dict()); print(comps.drop(columns=['loci']).head(12).to_string())
        x = EP[EP.evidence_status == 'SUPPORTED'].copy(); x.insert(0, 'object', 'pair:' + x.A + '|' + x.B + '|' + x['index']); prom.append(x)
        x = ed[ed.evidence_status == 'SUPPORTED'].copy(); x.insert(0, 'object', 'edge:' + x.A + '|' + x.B); prom.append(x)
    if EG is not None and len(EG):      # RC5: group-level rows are promoted as GROUP objects only; a member locus is never upgraded by them
        x = EG[EG.evidence_status == 'SUPPORTED'].copy(); x.insert(0, 'object', 'order_group:' + x.group_id.astype(str)); x['phase'] = 'A'; prom.append(x)
    cols = ['object'] + ES.COLUMNS + ['phase', 'scope']      # 2026-12-01: phase and scope of every promoted row, added at the end
    for x in prom:
        for c in ('phase', 'scope'):
            if c not in x.columns: x[c] = ''
    PR = pd.concat([x[cols] for x in prom], ignore_index=True) if prom else pd.DataFrame(columns=cols)
    C.write_tsv(PR, os.path.join(out, C.fname(f'PROMOTED_recurrence{tag}'))); print('promoted rows', len(PR))
    mv = []
    if V is not None: mv += [dict(measure=f'{r.level} recurrence ({r.version})', method=r.method, pos=f'{r.pos_called}/{r.pos_n}', neg=f'{r.neg_called}/{r.neg_n}', method_validation=r.method_validation, stated_range=r.stated_range) for r in V.itertuples()]
    if Vl is not None: mv += [dict(measure='global_long_structural', method=r.method, pos=f'{r.pos_called}/{r.pos_n}', neg=f'{r.neg_called}/{r.neg_n}', method_validation=r.method_validation, stated_range=r.stated_range) for r in Vl.itertuples()]
    if Vt is not None: mv += [dict(measure=f'{r.index} between loci, {r.n_components} components', method='rec03.' + r.test, pos=f'{r.pos_called}/{r.pos_n}', neg=f'{r.neg_called}/{r.neg_n}', method_validation=r.method_validation, stated_range=r.stated_range) for r in Vt.itertuples()]
    if Vx is not None: mv += [dict(measure=f'{r.index} between genomes, {r.n_components} components', method='rec03.' + r.test, pos=f'{r.pos_called}/{r.pos_n}', neg=f'{r.neg_called}/{r.neg_n}', method_validation=r.method_validation, stated_range=r.stated_range) for r in Vx.itertuples()]
    if Vs is not None: mv += [dict(measure=r.index, method='rec04.BSI_tc' if str(r.index).startswith('BSI_tc') else 'rec04.BSI', pos=f'{r.pos_called}/{r.pos_n}', neg=f'{r.neg_called}/{r.neg_n}', method_validation=r.method_validation, stated_range='') for r in Vs.itertuples()]
    if Vg is not None: mv += [dict(measure=f'order group {getattr(r, "n_components", "")} components x {getattr(r, "n_structures", "")} structures', method='rec07.group_order_v1', pos=f'{r.pos_called}/{r.pos_n}', neg=f'{r.neg_called}/{r.neg_n}', method_validation=r.method_validation, stated_range=getattr(r, 'stated_range', '')) for r in Vg.itertuples()]
    C.write_tsv(pd.DataFrame(mv), os.path.join(out, C.fname(f'SUMMARY_method_validation{tag}'))); print(pd.DataFrame(mv).to_string())
    C.run_info(out, 'assemble' + tag, global_inverted_hold=GI_HOLD, phase=phase)


if __name__ == '__main__':
    main()
