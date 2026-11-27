#!/usr/bin/env python3
"""gates_rec.py (SatChain v5.0, 2026-11-26; NEW): the gate of the recurrence analysis (rec01-rec05).  Same convention as gates_v50.py (its
Gate class is imported, the file is not edited): each item prints PASS|FAIL|INFO <item> <text>, the gate writes logs/gate_grec.txt and
.json and exits 1 when an item FAILs; SATCHAIN_GATE_ACCEPT works as there.

grec
  (1) tables     the evidence tables, the control tables and the promoted table exist; every table with a P column has its q column under
                 the name <stat>_q, and no column carries the mp03 defect (_qN_q).
  (2) controls   per measure, the method validation is RECOMPUTED here from the raw control counts (evidence_status.method_validation:
                 POS recovered >= MIN_POWER and NEG called <= MAX_FALSE) and must equal the value written in the evidence rows.
                 A measure that is not VALIDATED is reported INFO: it is allowed to exist, it is not allowed to be promoted (item 5).
                 The planted cases must have been read at a threshold at least as strict as the one the run applied to its loci.
  (3) one status every locus of the profile has exactly one row per level (local, global, dispersed) and every pair x index one row; every
                 evidence_status is in the vocabulary and every row has its reason, method and method validation.
  (4) absence    no NOT_DETECTED_WITH_VALIDATED_POWER without power: such a row needs a VALIDATED method and a cell power >= MIN_POWER.
                 A row with a degenerate null is NOT_TESTED (never an absence).
  (5) promotion  the promoted table holds exactly the SUPPORTED rows; no SUPPORTED row comes from a method that is not VALIDATED; an edge
                 is SUPPORTED only with >= 2 SUPPORTED indices.
  (6) no circular validation: the architecture class is not a column of any control table, and no method name of a tested level refers
                 to a class (GLOBAL was 'class P by definition' in v1).
  (7) tokens     md5 of TOKENS.pkl = TOKENS_md5.txt = the md5 written in every row of the token tables (a rerun cannot reuse an old table).
  (8) agreement  the numpy alignment gave the mp02 values on every pair (timing table), and the cached sequence path gave the mp04 values
                 on the benchmark pairs (agreement table), when those tables exist.
  (9) strand     (when the profile has the strand-aware columns) five levels per locus instead of three: local_inverted and
                 global_inverted have their own method ids, controls and validation; local_orientation follows the two local calls;
                 the strand-aware controls are not scored for the three v2 levels.
 (10) checkpoints (2026-11-27) every checkpoint in <out>/_checkpoint is closed (its .complete file exists): no step stopped half-way.
usage: gates_rec.py grec --out <folder of the rec tables> [--tree <run root for logs>] [--tag <tag of the locus tables>]"""
import argparse, glob, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd, numpy as np
import evidence_status as ES
from gates_v50 import Gate

LEVELS3 = ('local', 'global', 'dispersed')
STRAND = ('local_inverted', 'global_inverted')       # added 2026-11-27: present when the profile carries the strand-aware columns


def rd(out, pat):
    f = sorted(glob.glob(os.path.join(out, pat)))
    return pd.concat([pd.read_csv(x, sep='\t') for x in f], ignore_index=True) if f else None


def grec(out, tree, tag=''):
    g = Gate(tree or out, 'grec')
    T = dict(EL=rd(out, f'EVIDENCE_recurrence_per_locus{tag}_*.tsv'), EP=rd(out, f'EVIDENCE_between_pairs{tag}_*.tsv.gz'), PR=rd(out, f'PROMOTED_recurrence{tag}_*.tsv'),
             P=rd(out, f'RECURRENCE_PROFILE_v2{tag}_*.tsv'), ED=rd(out, f'GRAPH_edges_v2{tag}_*.tsv'), PW=rd(out, 'CONTROLS_POWER_rec_v2_*.tsv'), CR=rd(out, 'CONTROLS_RAW_rec_v2_*.tsv'),
             PWt=rd(out, 'CONTROLS_POWER_tokens_*.tsv'), PWs=rd(out, 'CONTROLS_POWER_seq_*.tsv'), TK=rd(out, f'MSSP_BETWEEN_TOKENS_v2{tag}_*.tsv.gz'), SQ=rd(out, f'MSSP_BETWEEN_SEQ_v2{tag}_*.tsv.gz'),
             V=rd(out, 'METHOD_VALIDATION_rec_profile_*.tsv'), Vt=rd(out, 'METHOD_VALIDATION_tokens_*.tsv'), Vs=rd(out, 'METHOD_VALIDATION_seq_*.tsv'))
    # (1)
    need = ('EL', 'EP', 'PR', 'P', 'PW', 'PWt', 'PWs', 'TK', 'SQ')
    miss = [k for k in need if T[k] is None]
    g.check(not miss, 'grec_tables_present', f'{len(need) - len(miss)} of {len(need)} tables present' + (f'; missing {miss}' if miss else ''))
    if miss: g.done()
    bad = []; nop = []
    for k in ('P', 'TK', 'SQ', 'CR'):
        if T[k] is None: continue
        cols = list(T[k].columns); bad += [f'{k}:{c}' for c in cols if '_qN_q' in c or c.endswith('_qN')]
        if k != 'CR': nop += [f'{k}:{c}' for c in cols if c.endswith('_P') and c[:-2] + '_q' not in cols]
    g.check(not bad and not nop, 'grec_q_columns', f'q columns named <stat>_q for every P column; defect names {bad or "none"}; P without q {nop or "none"}')
    EL, EP, PR = T['EL'], T['EP'], T['PR']
    strand = 'local_inverted_P' in T['P'].columns
    LEVELS = LEVELS3 + (STRAND if strand else ())
    # (2) recompute the method validation from the control counts
    def recompute(PW, sel_pos, sel_neg, col='called'):
        pos, neg = PW[sel_pos], PW[sel_neg]
        return ES.method_validation(pd.to_numeric(pos[col]).sum(), int(pos.n.sum()), pd.to_numeric(neg[col]).sum(), int(neg.n.sum())), int(pd.to_numeric(pos[col]).sum()), int(pos.n.sum()), int(pd.to_numeric(neg[col]).sum()), int(neg.n.sum())
    PW = T['PW']; written = {}; ok2 = True
    for lev in LEVELS:
        d = PW[PW.level == lev]; pos = d.truth == 'POS'
        if lev == 'dispersed': pos = pos & (d.divergence <= 0.10) & ((d.seg_bp >= 600) | (d.seg_bp == 0))
        mv, pc, pn, nc, nn = recompute(d, pos, d.truth == 'NEG', 'called_v2')
        w = set(EL[EL.level == lev].method_validation); written[lev] = mv
        same = w == {mv}; ok2 &= same
        g.say('PASS' if same else 'FAIL', f'grec_controls_{lev}', f'{lev}: POS recovered {pc}/{pn}, NEG called {nc}/{nn} -> {mv}; written in the evidence rows: {sorted(w)}')
        if mv != 'VALIDATED': g.say('INFO', f'grec_controls_{lev}_not_validated', f'{lev} is {mv}: its rows stay out of the promoted table')
    # the planted cases of the profile are read at P <= 0.05 with 99 draws (a called control has P = 0.01): that reading is valid only
    # when a new test with P = 0.01 would also be rejected by BH inside every family of the run (species x level)
    import rec_common as C
    # (2026-11-27) a family that needs a smaller P may exist (a level with no call, e.g. the inverted reading): it FAILS only when it
    # states an absence (NOT_DETECTED_WITH_VALIDATED_POWER), because that absence would rest on a power read at a looser threshold
    low = []; bad_abs = []
    sp_of = T['P'].set_index('locus_id').species
    for lev, pc in (('local', 'local_longest_P'), ('global', 'global_P'), ('dispersed', 'dispersed_P')) + ((('local_inverted', 'local_inverted_P'), ('global_inverted', 'global_inverted_P')) if strand else ()):
        for sp, d in T['P'].groupby('species'):
            thr = C.p_threshold_new_test(d[pc])
            if thr < 1.0 / (1 + C.ROUNDS[0]) - 1e-12:
                low.append(f'{lev} {sp} {thr:.4f}')
                e = EL[(EL.level == lev) & (EL.locus_id.map(sp_of) == sp)]
                n = int((e.evidence_status == 'NOT_DETECTED_WITH_VALIDATED_POWER').sum())
                if n: bad_abs.append(f'{lev} {sp}: {n}')
    g.check(not bad_abs, 'grec_control_threshold_profile', f'planted cases read at P = {1.0 / (1 + C.ROUNDS[0]):.2f}; families needing a smaller P for one more call: {low or "none"}; '
            f'absences stated in those families: {bad_abs or "none"} (their rows must be UNRESOLVED)')
    PWt = T['PWt']
    for ix in sorted(set(PWt['index'])):
        d = PWt[PWt['index'] == ix]; mv, pc, pn, nc, nn = recompute(d, d.truth == 'POS', d.truth == 'NEG')
        w = set(EP[EP['index'] == ix].method_validation); written[ix] = mv
        same = (w == {mv}) or not len(w)
        g.say('PASS' if same else 'FAIL', f'grec_controls_{ix}', f'{ix}: POS recovered {pc}/{pn}, NEG called {nc}/{nn} -> {mv}; written: {sorted(w)}')
        if mv != 'VALIDATED': g.say('INFO', f'grec_controls_{ix}_not_validated', f'{ix} is {mv}: its rows stay out of the promoted table')
    PWs = T['PWs']; d = PWs
    mv, pc, pn, nc, nn = recompute(d, (d.truth == 'POS') & (d.divergence <= 0.10) & (d.seg_bp != 600), d.truth == 'NEG')
    w = set(EP[EP['index'] == 'BSI'].method_validation); written['BSI'] = mv
    g.say('PASS' if (w == {mv} or not len(w)) else 'FAIL', 'grec_controls_BSI', f'BSI (stated range: shared block >= 1.5 kb or tandem family, <= 10 %): POS recovered {pc}/{pn}, NEG called {nc}/{nn} -> {mv}; written: {sorted(w)}')
    # (3)
    cnt = EL.groupby('locus_id')['level'].agg(lambda s: tuple(sorted(s)))
    g.check((cnt == tuple(sorted(LEVELS))).all() and set(cnt.index) == set(T['P'].locus_id), 'grec_one_status_per_locus_level',
            f'{len(cnt)} loci, {len(EL)} rows; loci without exactly one row per level: {int((cnt != tuple(sorted(LEVELS))).sum())}; loci of the profile missing: {len(set(T["P"].locus_id) - set(cnt.index))}')
    dup = int(EP.duplicated(['A', 'B', 'index']).sum())
    g.check(dup == 0, 'grec_one_status_per_pair_index', f'{len(EP)} pair x index rows, duplicates {dup}')
    for nm, E in (('locus', EL), ('pair', EP)):
        badst = int((~E.evidence_status.isin(ES.STATUS)).sum()); badmv = int((~E.method_validation.isin(ES.METHOD_VALIDATION)).sum())
        empty = int((E.status_reason.isna() | (E.status_reason.astype(str).str.len() == 0)).sum() + E.method.isna().sum() + (~E.observed.isin(['yes', 'no'])).sum())
        g.check(badst + badmv + empty == 0, f'grec_vocabulary_{nm}', f'{nm} rows: status outside the vocabulary {badst}, method validation outside {badmv}, empty reason / method / observed {empty}')
    # (4)
    for nm, E in (('locus', EL), ('pair', EP)):
        nd = E[E.evidence_status == 'NOT_DETECTED_WITH_VALIDATED_POWER']
        bad = int(((nd.method_validation != 'VALIDATED') | ~(pd.to_numeric(nd.cell_power, errors='coerce') >= ES.MIN_POWER)).sum())
        g.check(bad == 0, f'grec_no_absence_without_power_{nm}', f'{len(nd)} {nm} rows state an absence; without a VALIDATED method or a cell power >= {ES.MIN_POWER}: {bad}')
    if T['TK'] is not None:
        used = {str(m).replace('rec03.', ''): ix for ix, m in zip(EP['index'], EP.method) if str(m).startswith('rec03.')}      # test of each index in the evidence rows
        n = 0
        for test, ix in used.items():
            c = test + '_null_degenerate'
            if c not in T['TK'].columns: continue
            m = T['TK'][T['TK'][c].astype(str).str.lower().isin(['true', '1', '1.0'])]
            if len(m):
                e = EP[EP['index'] == ix].set_index(['A', 'B']).evidence_status
                n += int((e.reindex(list(zip(m.A, m.B))) != 'NOT_TESTED').sum())
        g.check(n == 0, 'grec_degenerate_null_not_tested', f'pairs whose null is degenerate but whose status is not NOT_TESTED: {n}')
    # (5)
    sup = [('locus:' + EL.locus_id + '|' + EL.level)[EL.evidence_status == 'SUPPORTED'], ('pair:' + EP.A + '|' + EP.B + '|' + EP['index'])[EP.evidence_status == 'SUPPORTED']]
    if T['ED'] is not None and len(T['ED']): sup.append(('edge:' + T['ED'].A + '|' + T['ED'].B)[T['ED'].evidence_status == 'SUPPORTED'])
    want = set(pd.concat(sup)); have = set(PR.object) if len(PR) else set()
    g.check(want == have and (not len(PR) or (PR.evidence_status == 'SUPPORTED').all()), 'grec_promotion_rule', f'{len(have)} promoted rows = the {len(want)} SUPPORTED rows; not SUPPORTED in the promoted table: {int((PR.evidence_status != "SUPPORTED").sum()) if len(PR) else 0}')
    badsup = int(((EL.evidence_status == 'SUPPORTED') & (EL.level.map(written) != 'VALIDATED')).sum() + ((EP.evidence_status == 'SUPPORTED') & (EP['index'].map(written) != 'VALIDATED')).sum())
    g.check(badsup == 0, 'grec_supported_needs_validated_method', f'SUPPORTED rows whose method is not VALIDATED by the recomputed controls: {badsup}')
    if T['ED'] is not None and len(T['ED']):
        bad = int(((T['ED'].evidence_status == 'SUPPORTED') & (T['ED'].n_supported_indices < 2)).sum())
        g.check(bad == 0, 'grec_edge_needs_two_supported', f'{len(T["ED"])} edges, {int((T["ED"].evidence_status == "SUPPORTED").sum())} SUPPORTED; SUPPORTED with fewer than 2 SUPPORTED indices: {bad}')
    # (6)
    circ = [k for k in ('CR', 'PW', 'PWt', 'PWs') if T[k] is not None and any(c in T[k].columns for c in ('arch_class', 'class_A', 'class_B'))]
    meth = [m for m in set(EL.method) if 'class' in str(m).lower()]
    g.check(not circ and not meth, 'grec_no_circular_validation', f'control tables with an architecture-class column: {circ or "none"}; level methods that name a class: {meth or "none"}')
    # (9) strand-aware reading: the orientation label follows the two calls; a window that cannot tell direct from inverted is never a call;
    #     the strand-aware controls are not scored for the three v2 levels (their validation stays the one of the v2 controls)
    if strand:
        Pp = T['P']; d = Pp.local_call_v2.astype(bool); i = Pp.local_inverted_call.astype(bool)
        want = np.where(d & i, 'both', np.where(d, 'direct', np.where(i, 'inverted', 'none')))
        g.check((Pp.local_orientation.values == want).all() and not (Pp.inverted_coincides_with_direct.astype(bool) & ~(d & i)).any(), 'grec_orientation_label',
                f'local_orientation = direct / inverted / both / none from the two calls in {int((Pp.local_orientation.values == want).sum())} of {len(Pp)} loci: ' + ', '.join(f'{k} {v}' for k, v in Pp.local_orientation.value_counts().items()))
        st = EL.set_index(['locus_id', 'level']).evidence_status
        mism = sum(int((st.get((l, 'local_inverted'), '') in ('SUPPORTED', 'SUPPORTED_PROVISIONAL')) != bool(c)) for l, c in zip(Pp.locus_id, i))
        g.check(mism == 0, 'grec_orientation_status', f'loci whose local_inverted status and call disagree: {mism}')
        sk = PW[PW.control.isin(['POS-inverted-tandem', 'POS-palindromic-unit', 'POS-global-inverted-array', 'CHAR-single-inverted-repeat', 'CHAR-palindromic-short-motif']) & PW.level.isin(LEVELS3)]
        g.check((sk.truth == 'not defined').all(), 'grec_strand_controls_not_in_v2_validation', f'{len(sk)} rows of the strand-aware controls at the v2 levels, scored: {int((sk.truth != "not defined").sum())}')
    # (7)
    p = os.path.join(out, 'TOKENS.pkl'); m5 = os.path.join(out, 'TOKENS_md5.txt')
    if os.path.exists(p) and os.path.exists(m5):
        import hashlib
        h = hashlib.md5(open(p, 'rb').read()).hexdigest(); w = open(m5).read().split()[0]; col = set(T['TK'].tokens_md5) if 'tokens_md5' in T['TK'] else set()
        g.check(h == w and col == {h}, 'grec_tokens_md5', f'TOKENS.pkl {h}; recorded {w}; in the token tables {sorted(col)}')
    else:
        g.check(False, 'grec_tokens_md5', 'TOKENS.pkl or TOKENS_md5.txt missing')
    # (8)
    tt = rd(out, f'TIMING_tokens{tag}_*.tsv')
    if tt is not None: g.check(int(tt.fast_vs_mp02_mismatch.iloc[0]) == 0, 'grec_agreement_tokens', f'{int(tt.pairs.iloc[0])} pairs: numpy alignment differs from mp02 on {int(tt.fast_vs_mp02_mismatch.iloc[0])}')
    ag = rd(out, 'AGREEMENT_mp04_v1_v2_*.tsv')
    if ag is not None:
        a = ag[~ag.measure.str.startswith('BSI_P')]; g.check((a.identical == a.pairs).all(), 'grec_agreement_sequence', f'{int(a.pairs.max())} benchmark pairs, {len(a)} measures: all identical = {(a.identical == a.pairs).all()}')
    else: g.say('INFO', 'grec_agreement_sequence', 'no benchmark table in this folder')
    # (10) progressive saving (2026-11-27): every checkpoint of the folder is closed (finish() written), i.e. no step stopped half-way and
    #      left tables that a later step read; the units per checkpoint are reported
    cps = sorted(glob.glob(os.path.join(out, '_checkpoint', '*.jsonl')))
    if cps:
        openc = [os.path.basename(p)[:-6] for p in cps if not os.path.exists(p[:-6] + '.complete')]
        units = ', '.join(f'{os.path.basename(p)[:-6]} {sum(1 for _ in open(p, encoding="utf-8"))}' for p in cps)
        g.check(not openc, 'grec_checkpoints_closed', f'{len(cps)} checkpoints ({units}); not closed: {openc or "none"}')
    else: g.say('INFO', 'grec_checkpoints_closed', 'no checkpoint in this folder')
    for k, v in sorted(pd.concat([EL.evidence_status, EP.evidence_status]).value_counts().items()): g.say('INFO', 'grec_status_count', f'{k}: {v}')
    g.data.update(method_validation=written, promoted=len(have))
    g.done()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('gate', choices=['grec'])
    ap.add_argument('--out', required=True); ap.add_argument('--tree', default=None); ap.add_argument('--tag', default='')
    a = ap.parse_args(); grec(a.out, a.tree, a.tag)


if __name__ == '__main__':
    main()
