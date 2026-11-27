#!/usr/bin/env python
"""rec05_assemble.py (SatChain v5.0, 2026-11-26): evidence status of every recurrence result, the graph of supported relations and the
summary tables.  Reads the tables of rec01-rec04 in one folder; writes long tables with the columns of evidence_status.py
(observed, evidence_status, status_reason, method, method_validation).

 EVIDENCE_recurrence_per_locus   one row per locus x level (local, global, dispersed)
 EVIDENCE_between_pairs          one row per locus pair x index (FCS_w, ROI_g, ROI_l, ASI, DSI, OSI, BSI)
 GRAPH_edges_v2 / GRAPH_nodes_v2 / GRAPH_components_v2   edge rule of mp06, unchanged: >= 2 of {FCS_w (PN), ROI_g (CN), ASI (CN), BSI}
                                 with q <= 0.05 and positive excess.  An edge is SUPPORTED only when >= 2 of its passing indices are
                                 SUPPORTED (their methods VALIDATED in this run); otherwise it is SUPPORTED_PROVISIONAL and not promoted.
 PROMOTED_recurrence             the rows with evidence_status = SUPPORTED, nothing else (promotion rule of evidence_status.py)
 SUMMARY_*                       calls by class (v1 beside v2), status counts, method validation of every measure
Status rule (evidence_status.status): tested and passed -> SUPPORTED when the method is VALIDATED, else SUPPORTED_PROVISIONAL; not passed
 -> NOT_DETECTED_WITH_VALIDATED_POWER only when the method is VALIDATED and the planted POS- cases of the object's own cell (span or number
 of components) are recovered at >= MIN_POWER, the cell being written in status_reason; otherwise UNRESOLVED; not testable -> NOT_TESTED.
The architecture class of a locus is used nowhere in a test or a status: it appears only in the summaries, as a description."""
import os, sys, glob, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rec_common as C
import rec01_profile as P1
import rec03_tokens as T3
from rec_common import ES

SPANS = (20000, 100000, 400000)
MAX_SPAN_FACTOR = 2.5       # a locus longer than this x the largest control span has no power cell


def rd(out, pat):
    f = sorted(glob.glob(os.path.join(out, pat)))
    return pd.concat([pd.read_csv(x, sep='\t') for x in f], ignore_index=True) if f else None


def mv_of(V, **sel):
    if V is None: return 'PROVISIONAL'
    d = V
    for k, v in sel.items(): d = d[d[k] == v]
    return d.method_validation.iloc[0] if len(d) else 'PROVISIONAL'


# ------------------------------------------------------------------------------------------------ power cells of the profile
def profile_cells(PW):
    """power per level and span cell, with the planted case the statement is about. {level: {span: (power, text)}}"""
    cells = {'local': {}, 'global': {}, 'dispersed': {}}
    if PW is None: return cells
    for span in SPANS:
        d = PW[(PW.level == 'local') & (PW.control == 'POS-local-array') & (PW.span == span)]
        for arr in (1500, 6000):
            x = d[d.array_bp == arr]
            if len(x) and (x.called_v2.sum() / x.n.sum() >= 0) :
                pw = float((x.called_v2 / x.n).min())
                if pw >= ES.MIN_POWER or arr == 6000:
                    cells['local'][span] = (pw, f'planted array >= {arr / 1000:g} kb, period {int(x.period.min())}-{int(x.period.max())} bp, divergence <= {x.divergence.max():.0%}, span {span // 1000} kb: weakest cell recovered {pw:.2f}'); break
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
        for span in SPANS: cells['global_inverted'][span] = (pw, f'one head-to-head array over the whole sequence, arm unit {int(g.period.min())}-{int(g.period.max())} bp, divergence <= {g.divergence.max():.0%} (controls of 20 kb): weakest cell recovered {pw:.2f}')
    return cells


def cell_for(span, cells):
    if not cells or span > MAX_SPAN_FACTOR * max(cells): return None, f'span {span} bp is outside the spans of the planted controls (<= {max(SPANS) // 1000} kb x {MAX_SPAN_FACTOR:g})'
    k = min(cells, key=lambda s: abs(np.log(s) - np.log(max(span, 1))))
    return cells[k]


def locus_evidence(P, PW, V):
    cells = profile_cells(PW); rows = []
    spec = (('local', 'local_call_v2', 'longest_periodic_bp', 'local_longest_P', 'local_longest_q', P1.METHOD['local'], lambda r: r.longest_periodic_bp >= P1.LOCAL_MIN_BP),
            ('global', 'global_call_v2', 'global_same_period_share', 'global_P', 'global_q', P1.METHOD['glob'], lambda r: r.global_same_period_share >= P1.GLOBAL_MIN),
            ('dispersed', 'dispersed_call_v2', 'dispersed_cov_v2', 'dispersed_P', 'dispersed_q', P1.METHOD['dispersed'], lambda r: r.dispersed_n_blocks_v2 >= 1))
    if 'local_inverted_P' in P.columns:                        # strand-aware levels, their own method ids; the three rows above are not touched
        spec += (('local_inverted', 'local_inverted_call', 'longest_inverted_bp', 'local_inverted_P', 'local_inverted_q', P1.METHOD['local_inverted'], lambda r: r.longest_inverted_bp >= P1.LOCAL_MIN_BP),
                 ('global_inverted', 'global_inverted_call', 'global_inverted_share', 'global_inverted_P', 'global_inverted_q', P1.METHOD['global_inverted'], lambda r: r.global_inverted_share >= P1.GLOBAL_MIN))
    # (2026-11-27) the planted cases are read at P = 1 / (1 + 99) (a called control has at most that P with 99 draws). A family
    # (level x species) whose BH threshold for one more test is below that P cannot borrow their power: an absence there would be stated
    # at a power measured at a looser threshold, so its rows are UNRESOLVED, never NOT_DETECTED_WITH_VALIDATED_POWER (gate item 2)
    read_p = 1.0 / (1 + C.ROUNDS[0]); strict = {}
    for lev, call, val, pc, qc, meth, seen in spec:
        if pc in P.columns:
            for sp, d in P.groupby('species'): strict[(lev, sp)] = C.p_threshold_new_test(d[pc])
    for r in P.itertuples():
        for lev, call, val, pc, qc, meth, seen in spec:
            mv = mv_of(V, level=lev, version='v2')
            tested = bool(getattr(r, 'local_tested', True)) and pd.notna(getattr(r, pc, np.nan))
            passed = bool(getattr(r, call, False)) if tested else False
            pw, txt = cell_for(int(r.span_bp), cells.get(lev, {})) if tested else (None, '')
            thr = strict.get((lev, r.species), 1.0)
            if tested and not passed and thr < read_p - 1e-12:
                pw, txt = None, (f'controls read at P = {read_p:.2g}, but this family (no or few calls) needs P <= {thr:.2g} for one more call: '
                                 f'their power does not apply ({txt})')
            st = ES.status(tested, passed, mv, pw)
            if not tested: why = getattr(r, 'local_not_tested_reason', None) or 'statistic not available'
            elif passed: why = f'q = {getattr(r, qc):.3g} against the stated null; {val} = {getattr(r, val):.4g}' + ('' if mv == 'VALIDATED' else f'; method {mv}: not promoted')
            elif st == 'NOT_DETECTED_WITH_VALIDATED_POWER': why = 'absence at stated power: ' + txt
            else: why = ('method ' + mv + '; ' if mv != 'VALIDATED' else '') + ('power cell: ' + txt if txt else 'no power cell')
            rows.append(dict(locus_id=r.locus_id, species=r.species, arch_class=r.arch_class, span_bp=int(r.span_bp), level=lev, value=getattr(r, val, np.nan), P=getattr(r, pc, np.nan), q=getattr(r, qc, np.nan),
                             cell_power=pw, observed='yes' if (tested and seen(r)) else 'no', evidence_status=st, status_reason=why, method=meth, method_validation=mv))
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ pairs
OBSERVED = {'FCS_w': lambda r: r.FCS_p > 0, 'ROI_g': lambda r: r.n_aligned >= 2, 'ROI_l': lambda r: r.ROI_l > 0, 'ASI': lambda r: r.ASI > 0, 'DSI': lambda r: pd.notna(r.DSI), 'OSI': lambda r: pd.notna(r.OSI)}
SIZES = (6, 12, 30)


def token_cells(PWt):
    cells = {}
    if PWt is None: return cells
    for ix in T3.CTRL_TEST:
        for n in SIZES:
            d = PWt[(PWt['index'] == ix) & (PWt.truth == 'POS') & (PWt.n_components == n)]
            if len(d): cells[(ix, n)] = (float((d.called / d.n).min()), f'planted pairs with {n} components (noise 0-0.3): weakest POS cell recovered {float((d.called / d.n).min()):.2f} at P <= {d.p_threshold.iloc[0]:.3g}')
    return cells


def pair_evidence(TK, SQ, PWt, Vt, PWs, Vs):
    rows = []; tc = token_cells(PWt)
    if TK is not None:
        for ix, test in T3.CTRL_TEST.items():
            pc, qc, ec, dg = test + '_P', test + '_q', test + '_excess', test + '_null_degenerate'
            mv = mv_of(Vt, index=ix)
            for r in TK.itertuples():
                p = getattr(r, pc, np.nan); deg = str(getattr(r, dg, False)).strip().lower() in ('true', '1', '1.0')
                tested = pd.notna(p) and not deg
                ntr = getattr(r, 'not_tested_reason', ''); ntr = '' if (ntr is None or (isinstance(ntr, float) and np.isnan(ntr))) else str(ntr)
                passed = tested and getattr(r, qc) <= C.ALPHA and getattr(r, ec) > 0
                n = min(SIZES, key=lambda s: abs(s - min(r.nA, r.nB)))
                pw, txt = tc.get((ix, n), (None, '')) if tested else (None, '')
                if min(r.nA, r.nB) > 2 * max(SIZES) or min(r.nA, r.nB) < 3: pw, txt = None, 'number of components outside the planted range'
                st = ES.status(tested, passed, mv, pw)
                if not tested: why = 'null degenerate: every draw equals the observed value (uninformative)' if deg else (ntr or 'index not defined for this pair (fewer than 3 aligned components, or no shared label)')
                elif passed: why = f'q = {getattr(r, qc):.3g}, excess {getattr(r, ec):.3g} over the {T3.NULL_NAME[test[-2:]]} null' + ('' if mv == 'VALIDATED' else f'; method {mv}: not promoted')
                elif st == 'NOT_DETECTED_WITH_VALIDATED_POWER': why = 'absence at stated power: ' + txt
                else: why = ('method ' + mv + '; ' if mv != 'VALIDATED' else '') + ('power cell: ' + txt if txt else 'no power cell')
                rows.append(dict(A=r.A, B=r.B, scope=r.scope, index=ix, null=T3.NULL_NAME[test[-2:]], value=getattr(r, ix), P=p, q=getattr(r, qc, np.nan), excess=getattr(r, ec, np.nan), cell_power=pw,
                                 observed='yes' if OBSERVED[ix](r) else 'no', evidence_status=st, status_reason=why, method='rec03.' + test, method_validation=mv))
    if SQ is not None:
        mv = Vs.method_validation.iloc[-1] if Vs is not None and len(Vs) else 'PROVISIONAL'
        pw_all = None
        if PWs is not None:
            d = PWs[(PWs.truth == 'POS') & (PWs.divergence <= 0.10) & (PWs.seg_bp != 600)]
            if len(d): pw_all = float((d.called / d.n).min())
        for r in SQ.itertuples():
            tested = bool(r.candidate) and pd.notna(r.BSI_P)
            passed = tested and r.BSI_q <= C.ALPHA and r.n_blocks > 0 and (pd.isna(r.BSI_excess) or r.BSI_excess > 0)
            st = ES.status(tested, passed, mv, pw_all if tested else None)
            if not tested: why = f'not a candidate pair (fewer than {8} shared 1/16-sampled 16-mers): BSI not computed'
            elif passed: why = f'q = {r.BSI_q:.3g}; {int(r.n_blocks)} blocks' + ('' if mv == 'VALIDATED' else f'; method {mv}: not promoted')
            elif st == 'NOT_DETECTED_WITH_VALIDATED_POWER': why = f'absence at stated power: shared block >= 1.5 kb or shared tandem family at <= 10 % divergence, weakest cell recovered {pw_all:.2f} (controls of 20 kb)'
            else: why = ('method ' + mv + '; ' if mv != 'VALIDATED' else '') + 'no power cell reaches the minimum'
            rows.append(dict(A=r.A, B=r.B, scope=r.species, index='BSI', null='shorter locus as order-2 Markov copy', value=r.BSI if pd.notna(r.BSI) else 0.0, P=r.BSI_P, q=r.BSI_q, excess=r.BSI_excess,
                             cell_power=pw_all if tested else None, observed='yes' if (pd.notna(r.n_blocks) and r.n_blocks > 0) else 'no', evidence_status=st, status_reason=why, method='rec04.BSI', method_validation=mv))
    return pd.DataFrame(rows)


def graph(E, loci):
    """mp06 edge rule on the v2 tables; the status of an edge follows the statuses of the indices that make it"""
    core = E[E['index'].isin(['FCS_w', 'ROI_g', 'ASI', 'BSI'])].copy()
    core['passed'] = core.evidence_status.isin(['SUPPORTED', 'SUPPORTED_PROVISIONAL']); core['supported'] = core.evidence_status.eq('SUPPORTED')
    g = core.groupby(['A', 'B', 'scope']).agg(n_sig_indices=('passed', 'sum'), n_supported_indices=('supported', 'sum'),
                                              indices_passed=('index', lambda s: ';'.join(s[core.loc[s.index, 'passed']]))).reset_index()
    ed = g[g.n_sig_indices >= 2].copy()
    ed['observed'] = 'yes'; ed['evidence_status'] = np.where(ed.n_supported_indices >= 2, 'SUPPORTED', 'SUPPORTED_PROVISIONAL')
    ed['status_reason'] = [f'{a} indices pass (q <= 0.05, positive excess): {i}; {b} of them from a VALIDATED method' for a, b, i in zip(ed.n_sig_indices, ed.n_supported_indices, ed.indices_passed)]
    ed['method'] = 'rec05.edge_rule (mp06 rule: >= 2 of FCS_w, ROI_g, ASI, BSI)'; ed['method_validation'] = np.where(ed.n_supported_indices >= 2, 'VALIDATED', 'PROVISIONAL')
    piv = core.pivot_table(index=['A', 'B'], columns='index', values=['value', 'q'], aggfunc='first'); piv.columns = [f'{i}_{v}' for v, i in piv.columns]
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
    return ed, nodes, pd.DataFrame(comps)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--out', default=C.OUT); ap.add_argument('--tag', default='')
    a = ap.parse_args(); out = a.out; D = C.DATE; tag = a.tag
    loci = C.load_loci().set_index('locus_id')
    P = rd(out, f'RECURRENCE_PROFILE_v2{tag}_*.tsv'); PW = rd(out, 'CONTROLS_POWER_rec_v2_*.tsv'); V = rd(out, 'METHOD_VALIDATION_rec_profile_*.tsv')
    TK = rd(out, f'MSSP_BETWEEN_TOKENS_v2{tag}_*.tsv.gz'); PWt = rd(out, 'CONTROLS_POWER_tokens_*.tsv'); Vt = rd(out, 'METHOD_VALIDATION_tokens_*.tsv')
    SQ = rd(out, f'MSSP_BETWEEN_SEQ_v2{tag}_*.tsv.gz'); PWs = rd(out, 'CONTROLS_POWER_seq_*.tsv'); Vs = rd(out, 'METHOD_VALIDATION_seq_*.tsv')
    prom = []
    if P is not None:
        EL = locus_evidence(P, PW, V); C.write_tsv(EL, os.path.join(out, f'EVIDENCE_recurrence_per_locus{tag}_{D}.tsv'))
        s = EL.groupby(['level', 'arch_class', 'evidence_status']).size().unstack(fill_value=0).reset_index(); C.write_tsv(s, os.path.join(out, f'SUMMARY_status_by_class{tag}_{D}.tsv'))
        for c in ('local_recurrence_v1', 'dispersed_recurrence_v1', 'global_periodicity_class_v1', 'local_markov2_P_descriptive'):      # absent when no v1 run is given
            if c not in P.columns: P[c] = np.nan
        cl = P.groupby('arch_class').agg(n=('locus_id', 'size'), local_v2=('local_call_v2', 'sum'), global_v2=('global_call_v2', 'sum'), dispersed_v2=('dispersed_call_v2', 'sum'),
                                         local_v1=('local_recurrence_v1', 'sum'), dispersed_v1=('dispersed_recurrence_v1', 'sum'), global_v1_class_P=('global_periodicity_class_v1', 'sum'),
                                         median_local_cov_v2=('local_cov_v2', 'median'), median_global_share=('global_same_period_share', 'median'), median_general_recurrence_cov=('general_recurrence_cov', 'median'),
                                         median_tandem_long_unit_cov=('tandem_long_unit_cov', 'median'), median_dispersed_cov_v2=('dispersed_cov_v2', 'median'),
                                         local_beyond_markov2_P_le_0p05=('local_markov2_P_descriptive', lambda x: int((x <= 0.05).sum())), period_modal_le_3=('period_modal', lambda x: int((x <= 3).sum()))).reset_index()
        C.write_tsv(cl, os.path.join(out, f'SUMMARY_calls_by_class{tag}_{D}.tsv')); print(cl.round(3).to_string()); print(s.to_string())
        if 'local_orientation' in P.columns:
            o = P.groupby(['arch_class', 'local_orientation']).size().unstack(fill_value=0)
            for c in ('direct', 'inverted', 'both', 'none'):
                if c not in o.columns: o[c] = 0
            fl = P.groupby('arch_class').agg(both_one_structure=('inverted_coincides_with_direct', 'sum'), selfrc_not_distinguishable=('selfrc_not_distinguishable', 'sum'), global_inverted=('global_inverted_call', 'sum'),
                                             local_dinuc_only=('local_dinuc_only', 'sum'), local_call_period_gt3=('local_call_period_gt3', 'sum'), median_local_dinuc_cov=('local_dinuc_cov', 'median'))
            o = o[['direct', 'inverted', 'both', 'none']].join(fl).reset_index()
            C.write_tsv(o, os.path.join(out, f'SUMMARY_orientation_by_class{tag}_{D}.tsv')); print(o.round(3).to_string())
        x = EL[EL.evidence_status == 'SUPPORTED'].copy(); x.insert(0, 'object', 'locus:' + x.locus_id + '|' + x.level); prom.append(x)
    if TK is not None or SQ is not None:
        EP = pair_evidence(TK, SQ, PWt, Vt, PWs, Vs); C.write_tsv(EP, os.path.join(out, f'EVIDENCE_between_pairs{tag}_{D}.tsv.gz'))
        s = EP.groupby(['index', 'scope', 'evidence_status']).size().unstack(fill_value=0).reset_index(); C.write_tsv(s, os.path.join(out, f'SUMMARY_pair_status_by_index{tag}_{D}.tsv')); print(s.to_string())
        ed, nodes, comps = graph(EP, loci)
        C.write_tsv(ed, os.path.join(out, f'GRAPH_edges_v2{tag}_{D}.tsv')); C.write_tsv(nodes, os.path.join(out, f'GRAPH_nodes_v2{tag}_{D}.tsv')); C.write_tsv(comps, os.path.join(out, f'GRAPH_components_v2{tag}_{D}.tsv'))
        print('edges', len(ed), ed.evidence_status.value_counts().to_dict()); print(comps.drop(columns=['loci']).head(12).to_string())
        x = EP[EP.evidence_status == 'SUPPORTED'].copy(); x.insert(0, 'object', 'pair:' + x.A + '|' + x.B + '|' + x['index']); prom.append(x)
        x = ed[ed.evidence_status == 'SUPPORTED'].copy(); x.insert(0, 'object', 'edge:' + x.A + '|' + x.B); prom.append(x)
    cols = ['object'] + ES.COLUMNS
    PR = pd.concat([x[cols] for x in prom], ignore_index=True) if prom else pd.DataFrame(columns=cols)
    C.write_tsv(PR, os.path.join(out, f'PROMOTED_recurrence{tag}_{D}.tsv')); print('promoted rows', len(PR))
    mv = []
    if V is not None: mv += [dict(measure=f'{r.level} recurrence ({r.version})', method=r.method, pos=f'{r.pos_called}/{r.pos_n}', neg=f'{r.neg_called}/{r.neg_n}', method_validation=r.method_validation, stated_range=r.stated_range) for r in V.itertuples()]
    if Vt is not None: mv += [dict(measure=f'{r.index} between loci', method='rec03.' + r.test, pos=f'{r.pos_called}/{r.pos_n}', neg=f'{r.neg_called}/{r.neg_n}', method_validation=r.method_validation, stated_range=r.weakest_pos_cell) for r in Vt.itertuples()]
    if Vs is not None: mv += [dict(measure=r.index, method='rec04.BSI', pos=f'{r.pos_called}/{r.pos_n}', neg=f'{r.neg_called}/{r.neg_n}', method_validation=r.method_validation, stated_range='') for r in Vs.itertuples()]
    C.write_tsv(pd.DataFrame(mv), os.path.join(out, f'SUMMARY_method_validation{tag}_{D}.tsv')); print(pd.DataFrame(mv).to_string())


if __name__ == '__main__':
    main()
