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
 (11) F8c (2026-11-29) grec_tail_never_decides: no SUPPORTED row and no stated absence in a BH family that holds a fitted tail P (only the
                 named non-default modes produce one); grec_decision_state: every pair x index row carries its decision state, equal to
                 the decision of its statistic in the pair table, and a passing row is 'rejected'; grec_graph_undecided_qualified: no edge
                 is 'complete' with an open index, and the pairs held back by open indices are counted in GRAPH_summary_v2.
                 The token and order-group control cells are recomputed with called / TESTED (rec_common.validate_tested).
 (12) phases (2026-12-01, RC4) grec_phase_scope_rows: every pair x index row carries phase and scope; a scope (the BH family of each
                 test) holds ONE phase, so no family pools two phases. --phase B / C runs the gate on the folder of that phase
                 ({run}/recurrence_phaseB, {run}/recurrence_phaseC/<X>_<Y>; tables of rec05_assemble.py --phase): the pair-level items
                 above (controls per size cell recomputed, decisions recomputed, decision states, absence, promotion, token md5,
                 coverage, checkpoints) + every row is of that phase, no within-genome row in a phase-C table, no sequence index.
                 The items on locus levels, sequence indices and order groups are phase-A items and are skipped there (stated INFO).
usage: gates_rec.py grec --out <folder of the rec tables> [--tree <run root for logs>] [--tag <tag of the locus tables>] [--phase A|B|C] [--gate-name <name>]"""
import argparse, glob, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pandas as pd, numpy as np
import evidence_status as ES
from gates_v50 import Gate

LEVELS3 = ('local', 'global', 'dispersed')
STRAND = ('local_inverted', 'global_inverted')       # added 2026-11-27: present when the profile carries the strand-aware columns


def rd(out, pat):
    """tables of one stem; pat is the old glob form '<stem>_*<ext>' (names with and without a date are read: rec_common.read_tables)"""
    import rec_common as C
    ext = '.tsv.gz' if pat.endswith('.tsv.gz') else '.tsv'; stem = pat[:-len('_*' + ext)]
    return C.read_tables(out, stem, ext, scoped=stem.startswith('MSSP_BETWEEN_'))


def _sz(v):
    try: return int(float(v))
    except (TypeError, ValueError): return ''


def undecided_q_counts(EP=None, TK=None, ED=None):
    """F8e: rows that carry a q although their decision is UNDECIDED, in (evidence rows, pair table, edge table). All three must be 0:
    the point q of an undecided statistic is withheld everywhere (rec03.seq_finish, rec05.pair_evidence, <index>_q of the edges)."""
    def num(s): return pd.to_numeric(s, errors='coerce').notna()
    ne = int((EP.decision_state.fillna('').astype(str).eq('undecided') & num(EP.q)).sum()) if EP is not None and len(EP) and 'decision_state' in EP.columns else 0
    nt = 0
    if TK is not None and len(TK):
        for c in [c for c in TK.columns if c.endswith('_decision')]:
            if c[:-9] + '_q' in TK.columns: nt += int((TK[c].fillna('').astype(str).eq('undecided') & num(TK[c[:-9] + '_q'])).sum())
    nd = 0
    if ED is not None and len(ED):
        for c in [c for c in ED.columns if c.endswith('_decision_state')]:
            if c[:-15] + '_q' in ED.columns: nd += int((ED[c].fillna('').astype(str).eq('undecided') & num(ED[c[:-15] + '_q'])).sum())
    return ne, nt, nd


def grec(out, tree, tag='', phase='A', name=None):
    # 2026-12-01 (request 4 of receipt WIRING): phase B / C = the gate on the folder of that recurrence phase. Such a folder holds token
    # pair tables only, so the items on locus levels, sequence indices and order groups do not apply (full = False skips them; nothing of
    # phase A changes). Its own log: logs/gate_grec_<phase>.json (or --gate-name). Items (12) hold for every phase.
    full = phase == 'A'
    if not os.path.isdir(out): sys.stderr.write(f'!! gates_rec: the folder {out} does not exist: nothing was checked\n'); raise SystemExit(2)
    g = Gate(tree or out, name or ('grec' if full else f'grec_{phase}'))
    T = dict(EL=rd(out, f'EVIDENCE_recurrence_per_locus{tag}_*.tsv'), EP=rd(out, f'EVIDENCE_between_pairs{tag}_*.tsv.gz'), PR=rd(out, f'PROMOTED_recurrence{tag}_*.tsv'),
             P=rd(out, f'RECURRENCE_PROFILE_v2{tag}_*.tsv'), ED=rd(out, f'GRAPH_edges_v2{tag}_*.tsv'), PW=rd(out, 'CONTROLS_POWER_rec_v2_*.tsv'), CR=rd(out, 'CONTROLS_RAW_rec_v2_*.tsv'),
             PWt=rd(out, 'CONTROLS_POWER_tokens_*.tsv'), PWs=rd(out, 'CONTROLS_POWER_seq_*.tsv'), TK=rd(out, f'MSSP_BETWEEN_TOKENS_v2{tag}_*.tsv.gz'), SQ=rd(out, f'MSSP_BETWEEN_SEQ_v2{tag}_*.tsv.gz'),
             V=rd(out, 'METHOD_VALIDATION_rec_profile_*.tsv'), Vt=rd(out, 'METHOD_VALIDATION_tokens_*.tsv'), Vs=rd(out, 'METHOD_VALIDATION_seq_*.tsv'),
             PWl=rd(out, 'CONTROLS_POWER_long_global_*.tsv'), PWx=rd(out, 'CONTROLS_POWER_tokens_cross_*.tsv'), EG=rd(out, f'EVIDENCE_order_groups{tag}_*.tsv'), GM=rd(out, f'ORDER_GROUP_MEMBERS{tag}_*.tsv'))
    # (1)
    need = ('EL', 'EP', 'PR', 'P', 'PW', 'PWt', 'PWs', 'TK', 'SQ') if full else ('EP', 'PR', 'TK', 'ED', 'PWt') + (('PWx',) if phase == 'C' else ())
    miss = [k for k in need if T[k] is None]
    g.check(not miss, 'grec_tables_present', f'{len(need) - len(miss)} of {len(need)} tables present' + (f'; missing {miss}' if miss else ''))
    if miss: g.done()
    TK_all = T['TK']
    if phase == 'C':      # the result of a phase-C folder = its cross-genome rows; the within-genome rows there are a copy of phase A and are in no table of this phase
        T['TK'] = TK_all[TK_all.scope.astype(str).str.contains('+', regex=False)].reset_index(drop=True)
        g.say('INFO', 'grec_phase_C_rows', f'{len(T["TK"])} cross-genome pair rows checked; {len(TK_all) - len(T["TK"])} within-genome rows of this folder (a copy of the phase-A computation) are not part of phase C')
    bad = []; nop = []
    for k in ('P', 'TK', 'SQ', 'CR'):
        if T[k] is None: continue
        cols = list(T[k].columns); bad += [f'{k}:{c}' for c in cols if '_qN_q' in c or c.endswith('_qN')]
        if k != 'CR': nop += [f'{k}:{c}' for c in cols if c.endswith('_P') and c[:-2] + '_q' not in cols]
    g.check(not bad and not nop, 'grec_q_columns', f'q columns named <stat>_q for every P column; defect names {bad or "none"}; P without q {nop or "none"}')
    EL, EP, PR = T['EL'], T['EP'], T['PR']
    strand = full and 'local_inverted_P' in T['P'].columns
    import rec_common as C
    hold = bool(C.setting('global_inverted_hold', True))                    # RC7
    gt3 = full and 'local_longest_gt3_P' in T['P'].columns; longl = full and 'global_long_structural' in set(EL.level)
    LEVELS = (LEVELS3 + (STRAND if strand else ()) + (('local_period_gt3',) if gt3 else ())) if full else ()
    ALL_LEVELS = LEVELS + (('global_long_structural',) if longl else ())
    # (2) recompute the method validation from the control counts
    def recompute(PW, sel_pos, sel_neg, col='called', keys=('control',), tested=False):
        # per-cell rule (author, 2026-11-29): every POS cell and every NEG control type on its own; the pooled counts are returned for the message only
        # tested=True (F8c: token and order-group controls): NEG- cells read as called / TESTED, too few tested = PROVISIONAL (rec_common.validate_tested)
        pos, neg = PW[sel_pos], PW[sel_neg]
        V = C.validate_tested(pos, neg, col, keys) if tested else ES.validate_frame(pos, neg, col, keys)
        return V['validation'], int(pd.to_numeric(pos[col]).sum()), int(pos.n.sum()), int(pd.to_numeric(neg[col]).sum()), int(V['neg_tested'] if tested else neg.n.sum())
    PW = T['PW']; written = {}; ok2 = True
    for lev in LEVELS:
        d = PW[PW.level == lev]; pos = d.truth == 'POS'
        if lev == 'dispersed': pos = pos & (d.divergence <= 0.10) & ((d.seg_bp >= 600) | (d.seg_bp == 0))
        mv, pc, pn, nc, nn = recompute(d, pos, d.truth == 'NEG', 'called_v2', ('control', 'span', 'period', 'array_bp', 'seg_bp', 'divergence'))
        w = set(EL[EL.level == lev].method_validation); held = hold and lev == 'global_inverted'
        written[lev] = 'PROVISIONAL' if held else mv
        same = w == {written[lev]}; ok2 &= same
        g.say('PASS' if same else 'FAIL', f'grec_controls_{lev}', f'{lev}: POS recovered {pc}/{pn}, NEG called {nc}/{nn} -> {mv}' + ('; RC7 hold: written PROVISIONAL whatever the controls give' if held else '') + f'; written in the evidence rows: {sorted(w)}')
        if held:
            e = EL[EL.level == lev]; nb = int(e.evidence_status.isin(['SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER']).sum())
            g.check(nb == 0, 'grec_global_inverted_hold', f'RC7 hold on: {len(e)} GLOBAL-inverted rows, {int((e.observed == "yes").sum())} observed, kept with their values; rows with a validated call or a validated absence: {nb}')
        if mv != 'VALIDATED': g.say('INFO', f'grec_controls_{lev}_not_validated', f'{lev} is {mv}: its rows stay out of the promoted table')
    # the planted cases of the profile are read at P <= 0.05 with 99 draws (a called control has P = 0.01): that reading is valid only
    # when a new test with P = 0.01 would also be rejected by BH inside every family of the run (species x level)
    if longl and T['PWl'] is not None:
        d = T['PWl']; mv, pc, pn, nc, nn = recompute(d, d.truth == 'POS', d.truth == 'NEG', 'called_v2', tuple(c for c in ('control', 'unit_bp', 'n_copies', 'jitter', 'divergence') if c in d.columns))
        w = set(EL[EL.level == 'global_long_structural'].method_validation); written['global_long_structural'] = mv
        g.say('PASS' if w == {mv} else 'FAIL', 'grec_controls_global_long_structural', f'long-unit GLOBAL (rec06): POS recovered {pc}/{pn}, NEG called {nc}/{nn} -> {mv}; written: {sorted(w)}')
    elif longl: written['global_long_structural'] = 'PROVISIONAL'
    # (2026-11-27) a family that needs a smaller P may exist (a level with no call, e.g. the inverted reading): it FAILS only when it
    # states an absence (NOT_DETECTED_WITH_VALIDATED_POWER), because that absence would rest on a power read at a looser threshold
    low = []; bad_abs = []
    sp_of = T['P'].set_index('locus_id').species if full else None
    for lev, pc in ((('local', 'local_longest_P'), ('global', 'global_P'), ('dispersed', 'dispersed_P')) + ((('local_inverted', 'local_inverted_P'), ('global_inverted', 'global_inverted_P')) if strand else ()) + ((('local_period_gt3', 'local_longest_gt3_P'),) if gt3 else ())) if full else ():
        for sp, d in T['P'].groupby('species'):
            thr = C.p_threshold_new_test(d[pc])
            if thr < 1.0 / (1 + C.ROUNDS[0]) - 1e-12:
                low.append(f'{lev} {sp} {thr:.4f}')
                e = EL[(EL.level == lev) & (EL.locus_id.map(sp_of) == sp)]
                n = int((e.evidence_status == 'NOT_DETECTED_WITH_VALIDATED_POWER').sum())
                if n: bad_abs.append(f'{lev} {sp}: {n}')
    if full: g.check(not bad_abs, 'grec_control_threshold_profile', f'planted cases read at P = {1.0 / (1 + C.ROUNDS[0]):.2f}; families needing a smaller P for one more call: {low or "none"}; '
            f'absences stated in those families: {bad_abs or "none"} (their rows must be UNRESOLVED)')
    else: g.say('INFO', 'grec_phase_folder', f'phase {phase} folder: token pair tables only; the items on the locus levels (rec01, rec06), the sequence indices (rec04) and the order groups (rec07) belong to the phase-A gate grec and are not checked here')
    # token indices: validation per index AND size cell (RC5); the planted pairs must have been read at the threshold of the run
    PWt = T['PWt']; EPw = EP[~EP.scope.astype(str).str.contains('+', regex=False)]; szc = EP.size_cell.map(_sz) if 'size_cell' in EP.columns else pd.Series('', index=EP.index)
    for ix in sorted(set(PWt['index'])):
        res = {}; okx = True
        for n in sorted(set(PWt.n_components)):
            d = PWt[(PWt['index'] == ix) & (PWt.n_components == n)]; mv, pc, pn, nc, nn = recompute(d, d.truth == 'POS', d.truth == 'NEG', keys=('control', 'n_components', 'noise'), tested=True)
            w = set(EPw[(EPw['index'] == ix) & (szc[EPw.index] == int(n))].method_validation); written[(ix, int(n))] = mv; res[int(n)] = mv; okx &= (w == {mv}) or not len(w)
        w0 = set(EPw[(EPw['index'] == ix) & (szc[EPw.index] == '')].method_validation); okx &= w0 <= {'PROVISIONAL'}; written[(ix, '')] = 'PROVISIONAL'
        val = [n for n, v in res.items() if v == 'VALIDATED']
        g.say('PASS' if okx else 'FAIL', f'grec_controls_{ix}', f'{ix}: validated size cells (components) {val or "none"} of {sorted(res)}; evidence rows carry the validation of their own size cell; rows outside the planted sizes PROVISIONAL: {okx}')
        if not val: g.say('INFO', f'grec_controls_{ix}_not_validated', f'{ix}: no size cell VALIDATED: its rows stay out of the promoted table')
    if T['TK'] is not None and 'p_threshold' in PWt.columns:
        loose = []
        for test in sorted(set(PWt.test)):
            if test + '_P' not in T['TK'].columns: continue
            tk = T['TK'][~T['TK'].scope.astype(str).str.contains('+', regex=False)]
            import rec03_tokens as _T3
            need = min([_T3.family_threshold(d, test) for _, d in tk.groupby('scope')] + [C.ALPHA]); used = float(PWt[PWt.test == test].p_threshold.max())
            if used > need * (1 + 1e-9): loose.append(f'{test}: read at {used:.3g}, the run needs {need:.3g}')
        g.check(not loose, 'grec_control_threshold_tokens', f'planted token pairs read with the P of the loci (tail P where fitted, exact P where enumerated) at the P one more test needs in the strictest family of the run: {loose or "consistent"}')
        if 'n_floor_above_threshold' in PWt.columns:
            fl = PWt[(PWt.truth == 'POS') & (PWt.n_floor_above_threshold > 0)]
            if len(fl): g.say('INFO', 'grec_control_floor_tokens', f'{len(fl)} POS cells hold planted pairs whose smallest attainable P is above the threshold (discrete null without a tail fit, or too few orders): ' + ', '.join(sorted(set(f"{r.index} n={r.n_components}" for r in fl.itertuples()))[:12]))
    # sequential_ci schedule (2026-11-29 night): the decisions are recomputed here from the stored counts (exceedances h, draws n, exact P
    # where enumerated) of every family (scope x test): intervals at the stated error bound, BH on the upper / lower bounds
    TKt = T['TK']; dcols = [c for c in TKt.columns if c.endswith('_decision')] if TKt is not None else []
    if dcols:
        import rec03_tokens as _T3
        R2 = _T3.seq_finish(TKt.copy()); nd = 0; nb = 0; cnt = {}
        for c in dcols:
            a = TKt[c].fillna('').astype(str); b = R2[c].fillna('').astype(str); nd += int((a != b).sum())
            for sfx in ('_Plo', '_Phi'):
                x = pd.to_numeric(TKt[c[:-9] + sfx], errors='coerce'); y = pd.to_numeric(R2[c[:-9] + sfx], errors='coerce'); nb += int((~((x - y).abs() <= 1e-9 * (1 + y.abs())) & ~(x.isna() & y.isna())).sum())
            for k, v in a[a != ''].value_counts().items(): cnt[k] = cnt.get(k, 0) + int(v)
        g.check(nd == 0 and nb == 0, 'grec_sequential_decisions', f'sequential_ci: {len(dcols)} tests, decisions recomputed from the stored counts (error bound {C.SEQ_EPS:g} per family, looks {len(C.SEQ_LOOKS)}): decisions that differ {nd}, interval bounds that differ {nb}; ' + ', '.join(f'{k} {v}' for k, v in sorted(cnt.items())))
        e = EP[EP.method.astype(str).str.startswith('rec03.')]
        if 'mc_decision' in e.columns:
            md = e.mc_decision.fillna('').astype(str)
            bad_u = int(((md == 'undecided') & ~e.evidence_status.isin(['UNRESOLVED', 'NOT_TESTED'])).sum()); bad_s = int((e.evidence_status.isin(['SUPPORTED', 'SUPPORTED_PROVISIONAL']) & (md != 'rejected') & (md != '')).sum())
            g.check(bad_u + bad_s == 0, 'grec_sequential_undecided_unresolved', f'{int((md == "undecided").sum())} undecided pair x index rows: with a status other than UNRESOLVED / NOT_TESTED {bad_u}; SUPPORTED rows whose decision is not rejected {bad_s}')
    else: g.say('INFO', 'grec_sequential_decisions', 'the token tables of this folder were not made with the sequential_ci schedule (no decision columns): calls read BH q on the P column')
    # F8c: (a) a fitted tail P never decides a SUPPORTED row. Recomputed from the pair table (families = scope x test holding a P read
    # from the tail: only the NON-DEFAULT modes produce one) and from the order-group table; (b) every pair row states its decision state
    if TKt is not None:
        tfam = set()
        for c in [c for c in TKt.columns if c.endswith('_Phow')]:
            for sc in set(TKt.loc[TKt[c].fillna('').astype(str).str.startswith('exp_tail'), 'scope']): tfam.add((str(sc), 'rec03.' + c[:-5]))
        e = EP[EP.method.astype(str).str.startswith('rec03.')]; inf = pd.Series([(str(a), str(b)) in tfam for a, b in zip(e.scope, e.method)], index=e.index)
        bad_t = int((inf & (e.evidence_status.isin(['SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER']))).sum())
        EGt = T['EG']; bad_g = 0; ngt = 0
        if EGt is not None and len(EGt) and 'P_how' in EGt.columns:
            tg = set(zip(EGt.stratum[EGt.P_how.fillna('').astype(str).str.startswith('exp_tail')], EGt.scope[EGt.P_how.fillna('').astype(str).str.startswith('exp_tail')]))
            ing = pd.Series([(a, b) in tg for a, b in zip(EGt.stratum, EGt.scope)], index=EGt.index); ngt = int(ing.sum()); bad_g = int((ing & EGt.evidence_status.isin(['SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER'])).sum())
        g.check(bad_t + bad_g == 0, 'grec_tail_never_decides', f'fitted tail P (an extrapolation, mc_tail.py): {len(tfam)} token families and {ngt} order-group rows of this folder hold one (0 under the default schedules; tail499 / order_groups_tail_decides are named non-default modes); '
                f'their rows with SUPPORTED or a stated absence: pairs {bad_t}, groups {bad_g} (must be 0: at most SUPPORTED_PROVISIONAL)')
        if 'decision_state' in EP.columns:
            ds = EP.decision_state.fillna('').astype(str); pas = EP.evidence_status.isin(['SUPPORTED', 'SUPPORTED_PROVISIONAL'])
            bad_d = int((pas & (ds != 'rejected')).sum()) + int((ds.isin(['undecided', 'not_computed(budget)']) & ~EP.evidence_status.isin(['UNRESOLVED', 'NOT_TESTED'])).sum()) + int((ds == '').sum())
            uq = undecided_q_counts(EP, TKt, T['ED']); bad_d += sum(uq)      # F8d / F8e: an undecided statistic carries no q in the evidence rows, the pair table or the edge table
            mis = 0                                   # the state of a token row = the decision of its statistic in the pair table (sequential_ci)
            for c in dcols:
                e2 = EP[EP.method.astype(str) == 'rec03.' + c[:-9]]
                if not len(e2): continue
                want = TKt.drop_duplicates(['A', 'B']).set_index(['A', 'B'])[c].fillna('').astype(str).reindex(pd.MultiIndex.from_arrays([e2.A, e2.B])).fillna('').to_numpy(); have = ds[e2.index].to_numpy()
                mis += int(((want != '') & (want != have) & (have != 'not_tested')).sum())
            g.check(bad_d + mis == 0, 'grec_decision_state', f'every pair x index row carries its decision state (' + ', '.join(f'{k} {v}' for k, v in sorted(ds.value_counts().items())) + f'); passing rows whose state is not rejected, open rows with a status other than UNRESOLVED / NOT_TESTED, rows without a state, or undecided rows that carry a q (evidence rows {uq[0]}, pair table {uq[1]}, edge table {uq[2]}): {bad_d}; token rows whose state differs from the decision in the pair table: {mis}')
            # (c) graph completeness (RC9): an edge is 'complete' only when no index of the edge rule is open; the pairs held back by open indices are counted
            if T['ED'] is not None:
                import rec05_assemble as _A5
                gp, _ = _A5._pair_states(EP); op = set(zip(gp.A[gp.n_open_indices > 0], gp.B[gp.n_open_indices > 0])); ED_ = T['ED']
                bad_c = int(sum(1 for a, b, t in zip(ED_.A, ED_.B, ED_.token_evidence.astype(str)) if t == 'complete' and (a, b) in op)) if len(ED_) else 0
                GS_ = rd(out, f'GRAPH_summary_v2{tag}_*.tsv'); nu = int((~(gp.n_sig_indices >= 2) & (gp.n_sig_indices + gp.n_open_indices >= 2)).sum())
                okc = GS_ is not None and int(GS_[GS_.scope == 'all'].pairs_undecided_not_absent.iloc[0]) == nu
                g.check(bad_c == 0 and okc, 'grec_graph_undecided_qualified', f'RC9: edges written complete although an index of the edge rule is open: {bad_c}; pairs that are no edge only because of open indices (undecided, not absent): {nu} recomputed, '
                        + (f'{int(GS_[GS_.scope == "all"].pairs_undecided_not_absent.iloc[0])} in GRAPH_summary_v2' if GS_ is not None else 'GRAPH_summary_v2 MISSING'))
    for ix in sorted(set(EP[EP.scope.astype(str).str.contains('+', regex=False)]['index'])) if len(EP) else []:      # RC4 phase C: cross-genome scopes
        e = EP[EP.scope.astype(str).str.contains('+', regex=False) & (EP['index'] == ix)]; PWx = T['PWx']
        for n in sorted(set(szc[e.index])):
            if n == '' or PWx is None: mv = 'PROVISIONAL'
            else:
                d = PWx[(PWx['index'] == ix) & (PWx.n_components == n)]; mv = recompute(d, d.truth == 'POS', d.truth == 'NEG', keys=('control', 'n_components', 'noise'), tested=True)[0]
            written[(ix, n, 'cross')] = mv; w = set(e[szc[e.index] == n].method_validation)
            g.say('PASS' if w == {mv} else 'FAIL', f'grec_controls_cross_{ix}_{n}', f'cross-genome {ix}, size cell {n}: {mv} from the cross-genome planted pairs; written {sorted(w)}')
    PWs = T['PWs']
    if full:
        d = PWs[PWs['index'] == 'BSI'] if 'index' in PWs.columns else PWs
        mv, pc, pn, nc, nn = recompute(d, (d.truth == 'POS') & (d.divergence <= 0.10) & (d.seg_bp != 600), d.truth == 'NEG', keys=('control', 'seg_bp', 'divergence'))
        w = set(EP[EP['index'] == 'BSI'].method_validation); written[('BSI', '')] = mv
        g.say('PASS' if (w == {mv} or not len(w)) else 'FAIL', 'grec_controls_BSI', f'BSI (stated range: shared block >= 1.5 kb or tandem family, <= 10 %): POS recovered {pc}/{pn}, NEG called {nc}/{nn} -> {mv}; written: {sorted(w)}')
    else:
        nb_ = int(EP['index'].astype(str).str.startswith('BSI').sum())
        g.check(nb_ == 0, 'grec_phase_no_sequence_index', f'phase {phase}: rows of a sequence index (BSI, BSI_tc: computed in phase A only) in the evidence table of this folder: {nb_}')
    if full and 'BSI_tc' in set(EP['index']):                                        # RC6: its own controls and truth
        d = PWs[PWs['index'] == 'BSI_tc']
        mv, pc, pn, nc, nn = recompute(d, (d.truth == 'POS') & (d.divergence <= 0.10) & (d.seg_bp != 600), d.truth == 'NEG', keys=('control', 'seg_bp', 'divergence')) if len(d) else ('PROVISIONAL', 0, 0, 0, 0)
        w = set(EP[EP['index'] == 'BSI_tc'].method_validation); written[('BSI_tc', '')] = mv
        g.say('PASS' if w == {mv} else 'FAIL', 'grec_controls_BSI_tc', f'BSI_tc (sharing beyond a shared tandem family; the shared family alone is its NEG- case): POS recovered {pc}/{pn}, NEG called {nc}/{nn} -> {mv}; written: {sorted(w)}')
    # (3)
    if full:
        cnt = EL.groupby('locus_id')['level'].agg(lambda s: tuple(sorted(s)))
        okl = cnt.map(lambda t: t in (tuple(sorted(LEVELS)), tuple(sorted(ALL_LEVELS))))
        g.check(okl.all() and set(cnt.index) == set(T['P'].locus_id), 'grec_one_status_per_locus_level',
                f'{len(cnt)} loci, {len(EL)} rows, levels {sorted(ALL_LEVELS)}; loci without exactly one row per level: {int((~okl).sum())}; loci of the profile missing: {len(set(T["P"].locus_id) - set(cnt.index))}')
    dup = int(EP.duplicated(['A', 'B', 'index']).sum())
    g.check(dup == 0, 'grec_one_status_per_pair_index', f'{len(EP)} pair x index rows, duplicates {dup}')
    if full:
        ty = int((EL.scale.isna() | EL.object_type.isna() | EL.structural_claim.isna()).sum()) if {'scale', 'object_type', 'structural_claim'} <= set(EL.columns) else len(EL)
        g.check(ty == 0, 'grec_scale_typed_rows', f'RC1: every locus x level row carries scale, object_type and structural_claim: rows without {ty}; scales ' + ', '.join(f'{k} {v}' for k, v in EL.scale.value_counts().items()) if 'scale' in EL.columns else 'no scale column')
    if gt3 and 'local_dinuc_only' in T['P'].columns:
        dn = set(T['P'].locus_id[T['P'].local_dinuc_only.astype(str).str.lower().isin(['true', '1'])]); e = EL[(EL.level == 'local') & EL.locus_id.isin(dn)]
        g.check(e.status_reason.astype(str).str.contains('dinucleotide level only').all(), 'grec_dinucleotide_only_flagged', f'RC1: {len(dn)} loci are called LOCAL only through windows of period 2-3 bp; their LOCAL row says so in {int(e.status_reason.astype(str).str.contains("dinucleotide level only").sum())}')
    # (12) 2026-12-01: phase and scope in every pair x index row; a scope (= the BH family of each test, made by rec03 in THIS folder) holds one
    #      phase only, so no family pools two phases; in a phase folder every row is of that phase and no table reaches outside its scopes
    if {'phase', 'scope'} <= set(EP.columns):
        ph = EP.phase.fillna('').astype(str); sc = EP.scope.fillna('').astype(str); cr = sc.str.contains('+', regex=False)
        empty = int(((ph == '') | (sc == '')).sum()); mixed = sorted(s_ for s_, d_ in EP.groupby(sc) if d_.phase.astype(str).nunique() > 1)
        wrong = 0 if full else int((ph != phase).sum()); crossbad = int((cr != (ph == 'C')).sum()) if full else int((cr != (phase == 'C')).sum())
        tkp = TK_all.phase.astype(str) if 'phase' in TK_all.columns else None; tkc = TK_all.scope.astype(str).str.contains('+', regex=False)
        tkbad = 0 if (full or tkp is None) else int((tkp[tkc if phase == 'C' else ~tkc] != phase).sum()) + (int(tkc.sum()) if phase == 'B' else 0)
        outside = []
        for nm_, X in (('GRAPH_edges_v2', T['ED']), ('GRAPH_undecided_pairs_v2', rd(out, f'GRAPH_undecided_pairs_v2{tag}_*.tsv')), ('SUMMARY_resolution_families', rd(out, f'SUMMARY_resolution_families{tag}_*.tsv'))):
            if X is None or not len(X) or full: continue
            if 'phase' not in X.columns or (X.phase.astype(str) != phase).any() or not set(X.scope.astype(str)) <= set(sc): outside.append(nm_)
        g.check(empty + wrong + crossbad + tkbad == 0 and not mixed and not outside, 'grec_phase_scope_rows',
                f'RC4: {len(EP)} pair x index rows, phase(s) ' + ', '.join(f'{k} {v}' for k, v in sorted(ph.value_counts().items())) + f' in scope(s) {sorted(set(sc))}; rows without phase or scope {empty}; scopes that hold two phases (a pooled BH family) {mixed or "none"}; '
                f'cross-genome scope and phase C disagree in {crossbad} rows' + ('' if full else f'; rows of another phase than {phase}: {wrong}; rows of the pair table of this folder that would enter with another phase {tkbad}; tables with rows outside the phase or its scopes: {outside or "none"}')
                + '; BH families = scope x test of this folder, never pooled across phases')
    else: g.check(False, 'grec_phase_scope_rows', 'the pair evidence table has no phase / scope column')
    EV = ((('locus', EL),) if full else ()) + (('pair', EP),)
    for nm, E in EV:
        badst = int((~E.evidence_status.isin(ES.STATUS)).sum()); badmv = int((~E.method_validation.isin(ES.METHOD_VALIDATION)).sum())
        empty = int((E.status_reason.isna() | (E.status_reason.astype(str).str.len() == 0)).sum() + E.method.isna().sum() + (~E.observed.isin(['yes', 'no'])).sum())
        g.check(badst + badmv + empty == 0, f'grec_vocabulary_{nm}', f'{nm} rows: status outside the vocabulary {badst}, method validation outside {badmv}, empty reason / method / observed {empty}')
    # (4)
    for nm, E in EV:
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
    sup = ([('locus:' + EL.locus_id + '|' + EL.level)[EL.evidence_status == 'SUPPORTED']] if full else []) + [('pair:' + EP.A + '|' + EP.B + '|' + EP['index'])[EP.evidence_status == 'SUPPORTED']]
    if T['ED'] is not None and len(T['ED']): sup.append(('edge:' + T['ED'].A + '|' + T['ED'].B)[T['ED'].evidence_status == 'SUPPORTED'])
    if T['EG'] is not None and len(T['EG']): sup.append(('order_group:' + T['EG'].group_id.astype(str))[T['EG'].evidence_status == 'SUPPORTED'])
    want = set(pd.concat(sup)); have = set(PR.object) if len(PR) else set()
    g.check(want == have and (not len(PR) or (PR.evidence_status == 'SUPPORTED').all()), 'grec_promotion_rule', f'{len(have)} promoted rows = the {len(want)} SUPPORTED rows; not SUPPORTED in the promoted table: {int((PR.evidence_status != "SUPPORTED").sum()) if len(PR) else 0}')
    kp = [((i, n, 'cross') if '+' in str(sc) else (i, n)) for i, n, sc in zip(EP['index'], szc, EP.scope)]
    badsup = int((((EL.evidence_status == 'SUPPORTED') & (EL.level.map(written) != 'VALIDATED')).sum() if full else 0) + ((EP.evidence_status == 'SUPPORTED') & (pd.Series([written.get(k) for k in kp], index=EP.index) != 'VALIDATED')).sum())
    g.check(badsup == 0, 'grec_supported_needs_validated_method', f'SUPPORTED rows whose method is not VALIDATED by the recomputed controls: {badsup}')
    if T['ED'] is not None and len(T['ED']):
        bad = int(((T['ED'].evidence_status == 'SUPPORTED') & (T['ED'].n_supported_indices < 2)).sum())
        g.check(bad == 0, 'grec_edge_needs_two_supported', f'{len(T["ED"])} edges, {int((T["ED"].evidence_status == "SUPPORTED").sum())} SUPPORTED; SUPPORTED with fewer than 2 SUPPORTED indices: {bad}')
    # (6)
    circ = [k for k in ('CR', 'PW', 'PWt', 'PWs') if T[k] is not None and any(c in T[k].columns for c in ('arch_class', 'class_A', 'class_B'))]
    meth = [m for m in set(EL.method) if 'class' in str(m).lower()] if full else []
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
    if tt is not None:
        mm = int(tt.fast_vs_mp02_mismatch.iloc[0])
        if mm < 0: g.say('INFO', 'grec_agreement_tokens', 'the mp02 recomputation of the observed pairs was off in this run (RC9: it is a regression test, tests/test_rec_v50.py T09 / T17; --check-fast turns it on)')
        else: g.check(mm == 0, 'grec_agreement_tokens', f'{int(tt.pairs.iloc[0])} pairs: numpy alignment differs from mp02 on {mm}')
        # 2026-12-02 (lane L23, author: the four-hour limit must not convert unfinished comparisons into negative results): checked on the outputs
        TKc, EPc, GSc = T['TK'], T['EP'], rd(out, f'GRAPH_summary_v2{tag}_*.tsv')
        if TKc is not None and EPc is not None and 'budget_censored' in TKc.columns and 'decision_state' in EPc.columns:
            TKc = TKc[TKc.scope.isin(set(EPc.scope))]; cz = set(zip(TKc.A[TKc.budget_censored.map(C._truthy)], TKc.B[TKc.budget_censored.map(C._truthy)])); tk = EPc[EPc.method.astype(str).str.startswith('rec03.')]; inc = pd.Series([(a_, b_) in cz for a_, b_ in zip(tk.A, tk.B)], index=tk.index)
            neg = int((inc & tk.evidence_status.eq('NOT_DETECTED_WITH_VALIDATED_POWER')).sum()); cov = set(zip(tk.A, tk.B)); lost = len(cz - cov)
            sc_ = {(s_, 'rec03.' + c_[:-2]) for c_ in TKc.columns if c_.endswith('_P') and ('rec03.' + c_[:-2]) in set(tk.method) for s_, d_ in TKc.groupby('scope') if (d_.budget_censored.map(C._truthy) & pd.to_numeric(d_[c_], errors='coerce').isna() & ~(d_[c_[:-2] + '_null_degenerate'].map(C._truthy) if c_[:-2] + '_null_degenerate' in d_.columns else False)).any()}
            fam = int(((tk.evidence_status == 'NOT_DETECTED_WITH_VALIDATED_POWER') & pd.Series([(s_, m_) in sc_ for s_, m_ in zip(tk.scope, tk.method)], index=tk.index)).sum())
            part = True
            if GSc is not None and 'pairs_unresolved_untested_index' in GSc.columns: part = bool((GSc.edges + GSc.pairs_undecided_not_absent + GSc.pairs_unresolved_untested_index + GSc.pairs_decided_without_edge == GSc.pairs).all())
            g.check(neg == 0 and lost == 0 and fam == 0 and part, 'grec_budget_never_negative', f'{len(cz)} pairs stopped by the wall-time budget: rows that state an absence {neg}, pairs without a row {lost}; absences stated in a BH family from which pairs are missing by budget {fam} ({len(sc_)} such families); graph summary adds up (edges + undecided + unresolved + decided without edge = pairs): {part}')
        if 'pairs_budget_censored' in tt.columns and int(tt.pairs_budget_censored.iloc[0]): g.say('INFO', 'grec_budget_censored', f'{int(tt.pairs_budget_censored.iloc[0])} pairs stopped by the wall-time budget: UNRESOLVED / NOT_TESTED rows, token evidence of their edges partial')
    # order-group layer (rec07): validated SEPARATELY from the pair tests (author decision 2.2 / 2.3): its own planted groups, its own
    # NEG- control types each on its own, its own method id; a group row never is, changes or supports a pair row
    PWg = rd(out, 'CONTROLS_POWER_order_groups_*.tsv'); Vg = rd(out, 'METHOD_VALIDATION_order_groups_*.tsv'); EG = T['EG']
    if PWg is not None and Vg is not None:
        bad = []; nval = 0
        for (n, ns), d in PWg.groupby(['n_components', 'n_structures']):
            mv = C.validate_tested(d[d.truth == 'POS'], d[d.truth == 'NEG'], 'called', ('control', 'n_components', 'n_structures', 'noise'))['validation']; nval += mv == 'VALIDATED'
            w = set(Vg[(Vg.n_components == n) & (Vg.n_structures == ns)].method_validation)
            if w != {mv}: bad.append(f'{ns} x {n}: recomputed {mv}, written {sorted(w)}')
        neg = PWg[PWg.truth == 'NEG'].groupby('control').agg(called=('called', 'sum'), n=('n_tested' if 'n_tested' in PWg.columns else 'n', 'sum'), planted=('n', 'sum')); pos = PWg[PWg.truth == 'POS'].groupby('control').agg(called=('called', 'sum'), n=('n', 'sum'))
        g.check(not bad and len(neg) >= 3, 'grec_order_groups_validation', f'order-group test (rec07): {PWg.groupby(["n_components", "n_structures"]).ngroups} planted cells recomputed from its own control table, VALIDATED {nval}; cells that differ from the written validation: {bad or "none"}; '
                + 'NEG- control types (called / TESTED groups, each type alone; planted in brackets): ' + ', '.join(f'{k} {int(r.called)}/{int(r.n)} ({int(r.planted)})' for k, r in neg.iterrows()) + '; POS-: ' + ', '.join(f'{k} {int(r.called)}/{int(r.n)}' for k, r in pos.iterrows()))
    elif EG is not None and len(EG): g.check(False, 'grec_order_groups_validation', 'order-group evidence rows without the control tables of the order-group test (CONTROLS_POWER_order_groups, METHOD_VALIDATION_order_groups)')
    if EG is not None and len(EG):
        nm = int((~EG.method.astype(str).str.startswith('rec07.')).sum()); inpair = int(EP.method.astype(str).str.startswith('rec07').sum()) + int(EP.status_reason.astype(str).str.contains('supported by its order group|upgraded by the group', regex=True).sum())
        sv = EG[EG.evidence_status == 'SUPPORTED']; nb = int((sv.method_validation != 'VALIDATED').sum())
        if Vg is not None and len(sv):
            ok_cells = set(f'{int(r.n_structures)} structures x {int(r.n_components)} components' for r in Vg[Vg.method_validation == 'VALIDATED'].itertuples()); nb += int((~sv.control_cell.astype(str).isin(ok_cells)).sum())
        g.check(nm == 0 and inpair == 0 and nb == 0, 'grec_order_groups_separate_layer', f'{len(EG)} order-group rows: method other than rec07.* {nm}; pair rows carrying the group method or a group-based reason {inpair}; SUPPORTED groups whose own planted cell is not VALIDATED {nb}')
    if T['GM'] is not None and len(T['GM']):        # RC5: a group result never upgrades a member locus
        col = [c for c in T['GM'].columns if 'status' in c]
        nb = int(sum(T['GM'][c].astype(str).isin(['SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER']).sum() for c in col))
        g.check(nb == 0, 'grec_group_members_not_upgraded', f'{len(T["GM"])} member rows of order groups; members carrying a status of their group: {nb}')
    cov = rd(out, f'COVERAGE_recurrence_tokens{tag}_*.tsv')
    if cov is not None:                             # RC4: phases B and C are listed in every run until they are run
        ph = ''.join(sorted(set(str(x)[0] for x in cov.phase)))
        g.check(ph == 'ABC', 'grec_scope_phases_tracked', 'RC4: coverage table lists ' + '; '.join(f'{str(r.phase)[0]} {r.scope}: {r.state}' for r in cov.itertuples()))
    else: g.say('INFO', 'grec_scope_phases_tracked', 'no coverage table in this folder')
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
    for k, v in sorted(pd.concat(([EL.evidence_status] if full else []) + [EP.evidence_status]).value_counts().items()): g.say('INFO', 'grec_status_count', f'{k}: {v}')
    g.data.update(method_validation={(k if isinstance(k, str) else '|'.join(map(str, k))): v for k, v in written.items()}, promoted=len(have), global_inverted_hold=hold, phase=phase, folder=str(out).replace('\\', '/'))
    g.done()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('gate', choices=['grec'])
    ap.add_argument('--out', required=True); ap.add_argument('--tree', default=None); ap.add_argument('--tag', default='')
    ap.add_argument('--phase', default='A', choices=['A', 'B', 'C'], help='2026-12-01: A = the folder of record (default); B / C = the folder of that recurrence phase (pair tables only; log gate_grec_<phase>)')
    ap.add_argument('--gate-name', default=None, help='name of the gate log (logs/gate_<name>.txt / .json); default grec, grec_B, grec_C')
    a = ap.parse_args(); grec(a.out, a.tree, a.tag, a.phase, a.gate_name)


if __name__ == '__main__':
    main()
