#!/usr/bin/env python3
"""tests/test_rec_seq.py (SatChain v5.0, 2026-11-29 night): the sequential_ci Monte-Carlo schedule of the token nulls (rec_common.seq_*,
rec03 seq_advance / run_seq / seq_finish) and the vectorized null kernel. Synthetic input only; small exact cases (the long comparisons
against 9,999 draws are in tests/bench_rec_tail_schedule.py, which is not a test).
  S1 intervals: Clopper-Pearson bounds = the binomial tail equations; h = 0 and h = n; the Besag-Clifford P (h / n at h, (h + 1) / (n + 1) at the cap)
  S2 decisions on a family with KNOWN exact P (3,000 statistics, 3 % planted): POS- every decided statistic = BH on the exact P (no false
     positive, no false negative), the undecided are listed, every interval covers; NEG- family without planted statistics: nothing
     rejected; NEG- the 499 + tail schedule on the same family loses rejections (the reason for the change); a look that cannot certify
     anything is not drawn (and the statistics stay undecided)
  S3 kernel: _order_arrays = null_indices (reference, one draw at a time) for the same permutations, all five indices, bit for bit;
     _FcsArr = mp02.fcs within 1e-12
  S4 determinism: a block is the same whatever was drawn before (CNtb caught up later = drawn together); same key = same state
  S5 run on planted loci: planted pairs rejected, unrelated not; with three looks (to 499 draws) the planted pairs are UNDECIDED although their tail P
     is tiny (the tail never decides); rec05 writes UNRESOLVED for them, never an absence; wall-time budget -> undecided + budget_censored
  S6 seq_finish recomputes the stored decisions from the counts (what gate grec does); a changed count changes the decision
  F8c (2026-11-29, after the verifier's review)
  S7 NEG- BH family keeps the P = 1 'by construction' statistics (global null with an atom at 0: family-wise rate of any rejection <= alpha)
  S8 the tail P never decides by default: POS- default schedule SUPPORTED with a validated cell; NEG- the same loci under the named
     non-default mode tail499 are labelled and at most SUPPORTED_PROVISIONAL; the text of a row states its decision state, not the point q;
     undecided pairs are counted as 'undecided (not absent)', an edge with an open index is not 'complete'; resolution table per family
  S9 wall-time budget checked inside a work group: a pair cut between two numpy chunks keeps the state it came with; chunk size changes
     no count; a run stopped by the budget and resumed = the uninterrupted table; overrun <= the stated margin
  S10 the smoke report states the schedule that ran
  F8d
  S11 planted pairs under the deadline of the step: POS- finished controls validate as before; NEG- a deadline already passed cuts every
      planted pair (not_finished, no P, not saved), the cells read PROVISIONAL 'not finished', never VALIDATED; a later call without a
      deadline on the same checkpoint = the uninterrupted table; a pair cut between two chunks is cut as a whole
  S12 ONE definition of tested (rec_common.stat_tested): a P and a non-degenerate null; a degenerate planted pair is not tested, a
      P = 1 by construction is
usage: python -B -P -X utf8 tests/test_rec_seq.py"""
import os, sys, time, copy
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code')); sys.path.insert(0, HERE)
T0 = time.time()
import numpy as np, pandas as pd
from scipy import stats
import rec_common as C, rec03_tokens as T3, rec05_assemble as A5, mp02_token_indices as T, mp03_token_nulls as N3
import bench_rec_tail_schedule as B
RES = []


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + f' | [{time.time() - T0:.0f}s] ' + text, flush=True)


# ---- S1
lo, hi = C.cp_bounds([0, 3, 50, 10], [99, 99, 50, 9999], 1e-6)
eq = [abs(stats.binom.sf(2, 99, lo[1]) - 1e-6) < 1e-9, abs(stats.binom.cdf(3, 99, hi[1]) - 1e-6) < 1e-9, abs(hi[0] - (1 - 1e-6 ** (1 / 99))) < 1e-12, lo[0] == 0, hi[2] == 1, abs(lo[2] - 1e-6 ** (1 / 50)) < 1e-12]
check('S1 Clopper-Pearson bounds; Besag-Clifford P', all(eq) and C.bc_p(10, 250) == 10 / 250 and C.bc_p(3, 9999) == 4 / 10000 and (1 + 10) / (1 + 250) >= C.bc_p(10, 250),
      f'h = 0 of 99 at 1e-6: upper bound {hi[0]:.4f}; 10 of 9,999: [{lo[3]:.2e}, {hi[3]:.2e}]; Besag-Clifford P 10/250 = {C.bc_p(10, 250):.3f} (the column _Pemp of the older schedules gives {(1 + 10) / (1 + 250):.4f}: never smaller)')

# ---- S2
p, planted = B.make_family(3000, 0.03, 5); truth = C.bh_reject(p); rng = np.random.default_rng(6)
dec, h, n, lo, hi, trace = B.run_sequential(p, rng)
rej = dec == 'rejected'; und = dec == 'undecided'; cover = int(((p < lo) | (p > hi)).sum())
p0 = np.random.default_rng(7).random(3000); dec0, *_ = B.run_sequential(p0, np.random.default_rng(8))
Pt, nt, how = B.run_tail499(p, np.random.default_rng(9)); rt = C.bh_reject(Pt)
# a look that cannot certify one more rejection is not drawn: 3 statistics with no exceedance in a family of 3,000 after 9,999 draws
hh = np.r_[np.zeros(3), np.full(2997, 20.0)]; nn = np.r_[np.full(3, 9999.0), np.full(2997, 24.0)]
d3, _, _, nxt = C.seq_plan(hh, nn); d4, _, _, nxt4 = C.seq_plan(np.r_[np.zeros(300), np.full(2700, 20.0)], np.r_[np.full(300, 499.0), np.full(2700, 24.0)])
check('S2 decisions = BH on the exact P where decided; undecided kept; 499 + tail loses rejections',
      int((rej & ~truth).sum()) == 0 and int((~rej & ~und & truth).sum()) == 0 and cover == 0 and int(rej.sum()) >= 0.6 * int(truth.sum()) and int((dec0 == 'rejected').sum()) == 0
      and int((truth & ~rt).sum()) > int((truth & ~rej & ~und).sum()) and (d3[:3] == 'undecided').all() and nxt is None and nxt4 == 1999,
      f'3,000 statistics, {int(planted.sum())} planted, BH on the exact P rejects {int(truth.sum())}: sequential_ci rejects {int(rej.sum())}, false positives {int((rej & ~truth).sum())}, false negatives {int((~rej & ~und & truth).sum())}, '
      f'undecided {int(und.sum())} ({int((und & truth).sum())} of them rejected by the exact P), intervals not covering {cover}, draws per statistic {n.mean():.0f}; no planted statistic: rejected {int((dec0 == "rejected").sum())}; '
      f'499 + tail on the same family: rejects {int(rt.sum())}, false negatives {int((truth & ~rt).sum())}, false positives {int((rt & ~truth).sum())}; 3 strong statistics of 3,000 at 9,999 draws: next look {nxt} (none can certify them); 300 at 499 draws: next look {nxt4}')

# ---- S3
labs = [f'F{i:02d}' for i in range(30)]; pool = (labs, np.ones(30) / 30); bad = 0; nv = 0; dmax = 0.0
for trial, (kind, npair) in enumerate((('POS-order-same-spacing', 6), ('POS-shared-block', 14), ('NEG-unrelated-pair', 40), ('POS-order-missing-components', 90), ('POS-order-new-spacing-and-strand', 14))):
    PA, PB = T3.planted_pair(kind, npair, 0.2, pool, C.rng_for('s3', trial)); pp = T3._Pair(PA, PB); rg = np.random.default_rng(trial)
    perms = rg.permuted(np.broadcast_to(np.arange(pp.m), (40, pp.m)), axis=1); a = T3._order_arrays(pp, perms, True)
    for d in range(40):
        Q = dict(PB, labs=[PB['labs'][i] for i in perms[d]], w=PB['w'][perms[d]], sg=PB['sg'][perms[d]])        # mp03.shuffled 'CN': labels, weights and strands permuted, coordinates kept
        r = T3.null_indices(PA, Q, need_pairs=True)
        for k in ('ROI_g', 'ROI_l', 'ASI', 'DSI', 'OSI'):
            x = r[k]; y = a[k][d]; nv += 1; bad += not (x == y or (x is None or (isinstance(x, float) and np.isnan(x))) and np.isnan(y))
    fa = T3._FcsArr(PA, PB, pool); r1 = np.random.default_rng(3); r2 = np.random.default_rng(3); fw, fp = fa.draws(r1, 60)
    for d in range(60):
        x = T.fcs(PA, N3.shuffled(PB, r2, 'PN', pool)); dmax = max(dmax, abs(x[0] - fw[d]), abs(x[1] - fp[d]))
check('S3 vectorized null kernel = the reference (one draw at a time)', bad == 0 and dmax < 1e-12, f'{nv} index values of 200 permutations on 5 planted pairs (6-90 components): different from null_indices {bad}; 300 PN draws: largest difference to mp02.fcs {dmax:.1e}')

# ---- S4
PA, PB = T3.planted_pair('POS-order-same-spacing', 14, 0.3, pool, C.rng_for('s4')); obs = T3.pair_indices(PA, PB); sv = T3.EXACT_ON
s1 = T3.seq_advance(PA, PB, T3.seq_new_state(obs, True, True), ('a', 'b'), 2, pool, {'CN': 1, 'CNtb': 1, 'PN': 1})
s2 = T3.seq_advance(PA, PB, T3.seq_new_state(obs, True, True), ('a', 'b'), 0, pool, {'CN': 1, 'PN': 1})
s2 = T3.seq_advance(PA, PB, s2, ('a', 'b'), 2, pool, {'CN': 1}); s2 = T3.seq_advance(PA, PB, s2, ('a', 'b'), 1, pool, {'CNtb': 1, 'PN': 1}); s2 = T3.seq_advance(PA, PB, s2, ('a', 'b'), 2, pool, {'CNtb': 1, 'PN': 1})
s3 = T3.seq_advance(PA, PB, T3.seq_new_state(obs, True, True), ('a', 'c'), 2, pool, {'CN': 1, 'CNtb': 1, 'PN': 1})
same = all(s1[k][:3] == s2[k][:3] and abs(s1[k][3] - s2[k][3]) < 1e-9 for k in s1 if not k.startswith('_'))
check('S4 draws deterministic per (pair, null, block): the order of the requests changes no count', same and s1['_look'] == s2['_look'] == {'CN': 2, 'CNtb': 2, 'PN': 2} and s1['ROI_g_CN'][2] == 499 and any(s1[k][1] != s3[k][1] or s1[k][3] != s3[k][3] for k in s1 if not k.startswith('_')),
      f'streams drawn together to 499 draws = CN first, traceback indices and PN caught up later: {same}; counts (h, n) ROI_g {s1["ROI_g_CN"][1:3]}, DSI {s1["DSI_CN"][1:3]}, FCS_w {s1["FCS_w_PN"][1:3]}; another pair name gives other draws')

# ---- S5
tok, loci = T3.synthetic_tokens(24, 7); ids = list(tok); rg = np.random.default_rng(3); base = [f'P{i}' for i in rg.integers(0, 9, 30)]
for j in range(5): tok[ids[j]] = T3._tok_list(base, [1] * 30, rg.integers(100, 2000, 30))
O, tm = T3.between(tok, loci, ids, log=lambda *x: None); pl = O.A.isin(ids[:5]) & O.B.isin(ids[:5])
dc = O.ROI_g_CN_decision
sl = C.SEQ_LOOKS; C.SEQ_LOOKS = (24, 99, 499)
try: O2, tm2 = T3.between(tok, loci, ids, log=lambda *x: None)
finally: C.SEQ_LOOKS = sl
E2 = A5.pair_evidence(O2, None, None, None, None, None); e2 = E2[(E2['index'] == 'ROI_g') & E2.A.isin(ids[:5]) & E2.B.isin(ids[:5])]
O3, tm3 = T3.between(tok, loci, ids, log=lambda *x: None, max_seconds=1e-9); E3 = A5.pair_evidence(O3, None, None, None, None, None)
d3_ = O3.ROI_g_CN_decision.fillna('') if 'ROI_g_CN_decision' in O3 else pd.Series('', index=O3.index)
need = {'ROI_g_CN_P', 'ROI_g_CN_Plo', 'ROI_g_CN_Phi', 'ROI_g_CN_h', 'ROI_g_CN_n_draws', 'ROI_g_CN_Phow', 'ROI_g_CN_decision', 'ROI_g_CN_Ptail', 'seq_pair_max_draws'}
check('S5 planted loci: rejected with enough looks; with looks to 499 draws UNDECIDED whatever the tail P; budget stop keeps the undecided',
      need <= set(O.columns) and (dc[pl] == 'rejected').all() and int((dc[~pl] == 'rejected').sum()) <= 1 and tm['schedule'] == 'sequential_ci'
      and (O2.ROI_g_CN_decision[pl] == 'undecided').all() and (O2.ROI_g_CN_Ptail[pl] < 1e-3).any() and set(e2.evidence_status) == {'UNRESOLVED'} and e2.status_reason.str.contains('undecided').all()
      and not E2.evidence_status.eq('NOT_DETECTED_WITH_VALIDATED_POWER').any() and tm3['pairs_budget_censored'] >= 1 and not (d3_ == 'rejected').any() and not E3.evidence_status.isin(['SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER']).any(),
      f'{int(pl.sum())} planted pairs among {len(O)}: ROI_g rejected {int((dc[pl] == "rejected").sum())}, other pairs rejected {int((dc[~pl] == "rejected").sum())}, undecided {int((dc == "undecided").sum())}, draws {tm["draws_total"]}; '
      f'looks 24 / 99 / 499 only: planted pairs {sorted(set(O2.ROI_g_CN_decision[pl]))} with tail P down to {O2.ROI_g_CN_Ptail[pl].min():.1e} and interval upper bound {O2.ROI_g_CN_Phi[pl].min():.3f}; their status {sorted(set(e2.evidence_status))}; '
      f'budget 0 s: {tm3["pairs_budget_censored"]} pairs censored, rejected {int((d3_ == "rejected").sum())}')

# ---- S6
R = T3.seq_finish(O.drop(columns=[c for c in O.columns if c.endswith(('_Plo', '_Phi', '_decision'))]).copy())
same6 = all((R[c].fillna('') == O[c].fillna('')).all() for c in O.columns if c.endswith('_decision'))
X = O.copy(); i = X.index[pl][0]; X.loc[i, 'ROI_g_CN_h'] = 400; R2 = T3.seq_finish(X)
check('S6 decisions recomputed from the stored counts; a changed count is seen', same6 and R2.loc[i, 'ROI_g_CN_decision'] != O.loc[i, 'ROI_g_CN_decision'],
      f'recomputed = stored for every test: {same6}; pair with 400 exceedances written instead of {int(O.loc[i, "ROI_g_CN_h"])}: {O.loc[i, "ROI_g_CN_decision"]} -> {R2.loc[i, "ROI_g_CN_decision"]}')

# ---- S7 (F8c, verifier V2 in small): NEG- global null of a composition test with an atom at 0. A share pi = 0.1 of the pairs has a
# non-zero statistic (P uniform on (0, pi)); the others have P = 1 by construction. The family must hold ALL of them: the family-wise rate
# of any rejection stays <= alpha (within Monte Carlo error); the family of 2026-11-29 night (P = 1 rows left out of m) rejects far more.
def _null_table(m, pi, rg, draws=None):
    pos = rg.random(m) < pi; p = np.where(pos, pi * rg.random(m), 1.0)
    X = pd.DataFrame(dict(scope='S', FCS_w_PN_P=p, FCS_w_PN_Phow=np.where(pos, 'exact(simulated)', 'by_construction(no shared label)'), FCS_w_PN_h=np.where(pos, 0.0, np.nan), FCS_w_PN_n_draws=np.where(pos, 1.0, 0.0)))
    if draws:
        X['FCS_w_PN_Phow'] = np.where(pos, f'sequential_ci(draws={draws})', 'by_construction(no shared label)'); X['FCS_w_PN_h'] = np.where(pos, rg.binomial(draws, np.where(pos, p, 0.5)), np.nan); X['FCS_w_PN_n_draws'] = np.where(pos, float(draws), 0.0)
    return X, pos
rg7 = np.random.default_rng(12); REP7 = 200; new7 = old7 = 0
for _ in range(REP7):
    X, _p = _null_table(2000, 0.1, rg7)
    new7 += bool((T3.seq_finish(X.copy()).FCS_w_PN_decision == 'rejected').any()); old7 += bool((T3.seq_finish(X.copy(), drop_by_construction=True).FCS_w_PN_decision == 'rejected').any())
# the same family through the family step of the run (states with counts at the last look, 199,999 draws) and through seq_finish on counts
REP7b = 60; new7b = old7b = fin7b = 0; LAST = C.SEQ_LOOKS[-1]; li = len(C.SEQ_LOOKS) - 1
for _ in range(REP7b):
    X, pos = _null_table(1000, 0.1, rg7, draws=LAST); st = {}
    for i, r in enumerate(X.itertuples()):
        st[(f'a{i}', 'b')] = ({'_draws': {'PN': LAST}, '_look': {'PN': li}, 'FCS_w_PN': [1.0, int(r.FCS_w_PN_h), LAST, 0.0, 0.0, 0, []]} if pos[i] else {'_draws': {}, '_look': {}, '_fixed': {'FCS_w_PN_P': 1.0}})
    sc = {k: 'S' for k in st}
    new7b += any(v == 'rejected' for v in T3.seq_family_step(st, sc)[0].values()); old7b += any(v == 'rejected' for v in T3.seq_family_step({k: v for k, v in st.items() if '_fixed' not in v}, sc)[0].values())
    fin7b += bool((T3.seq_finish(X.copy()).FCS_w_PN_decision == 'rejected').any())
se7 = (0.05 * 0.95 / REP7) ** 0.5; se7b = (0.05 * 0.95 / REP7b) ** 0.5
check('S7 NEG- BH family keeps the P = 1 by-construction statistics: global null, 10 % of pairs with a non-zero statistic -> P(any rejection) <= alpha; the family without them is anti-conservative',
      new7 / REP7 <= 0.05 + 2 * se7 and old7 / REP7 >= 0.30 and new7b / REP7b <= 0.05 + 2 * se7b and fin7b == new7b and old7b / REP7b >= 3 * max(new7b, 1) / REP7b,
      f'exact P, m 2,000, {REP7} null families: any rejection in {new7 / REP7:.3f} (limit {0.05 + 2 * se7:.3f} = alpha + 2 se), with the P = 1 rows left out of m {old7 / REP7:.3f} (verifier V2: 0.515); '
      f'counts at {LAST:,} draws, m 1,000, {REP7b} families, family step of the run: {new7b / REP7b:.3f} (seq_finish gives the same families: {fin7b == new7b}), without the P = 1 rows {old7b / REP7b:.3f}')

# ---- S8 (F8c items 2, 3, 4, 8) on the loci of S5: O = default schedule (all looks), O2 = looks to 499 draws (planted pairs undecided)
Vok = pd.DataFrame([dict(index=ix, n_components=n, method_validation='VALIDATED') for ix in T3.CTRL_TEST for n in T3.CTRL_SIZES])       # a validated size cell for every index (stands for passing controls)
E1 = A5.pair_evidence(O, None, None, Vok, None, None); e1 = E1[(E1['index'] == 'ROI_g') & E1.A.isin(ids[:5]) & E1.B.isin(ids[:5])]
Ot, tmt = T3.between(tok, loci, ids, log=lambda *x: None, schedule='tail499'); Et = A5.pair_evidence(Ot, None, None, Vok, None, None)
et = Et[(Et['index'] == 'ROI_g') & Et.A.isin(ids[:5]) & Et.B.isin(ids[:5])]; ntail = int(Ot.ROI_g_CN_Phow.astype(str).str.startswith('exp_tail').sum())
ett = Et[Et.decision_basis == 'bh_q_tail_mode']
sl = C.SEQ_LOOKS; C.SEQ_LOOKS = (24, 99, 499)
try: RS2 = T3.resolution_table(O2); U2, GS2, FR2 = A5.graph_resolution(E2, O2)       # read with the looks of that run (the tables hold the counts; the looks are settings)
finally: C.SEQ_LOOKS = sl
RS = T3.resolution_table(O); rs = RS[RS.test == 'ROI_g_CN'].iloc[0]; rs2 = RS2[RS2.test == 'ROI_g_CN'].iloc[0]
gs2 = GS2[GS2.scope == 'all'].iloc[0]; ed2, _, _ = A5.graph(E2, loci, O2)
Eo = E1.copy(); pp8 = e1.iloc[0]; io_ = Eo.index[(Eo.A == pp8.A) & (Eo.B == pp8.B) & (Eo['index'] == 'ASI')][0]; Eo.loc[io_, 'decision_state'] = 'undecided'; Eo.loc[io_, 'evidence_status'] = 'UNRESOLVED'
edo, _, _ = A5.graph(Eo, loci, O); eo = edo[(edo.A == pp8.A) & (edo.B == pp8.B)]; ed1, _, _ = A5.graph(E1, loci, O); e1e = ed1[(ed1.A == pp8.A) & (ed1.B == pp8.B)]
qtxt = E1[E1.method.astype(str).str.startswith('rec03.')].status_reason.astype(str)
k1 = T3.draws_to_certify(0.05 / 45126, 45126); k100 = T3.draws_to_certify(0.05 * 100 / 45126, 45126)
und2 = E2[E2.decision_state == 'undecided']
# F8d: the point q of an undecided statistic is withheld in the pair table and in the evidence rows (it was <= 0.05 on 45 such rows)
bh2 = C.bh_by(O2, 'ROI_g_CN_P', 'scope'); u2 = O2.ROI_g_CN_decision == 'undecided'; nq2 = int((bh2[u2] <= 0.05).sum()); uq2 = int(O2.ROI_g_CN_q[u2].notna().sum())
c8 = [bool(set(e1.evidence_status) == {'SUPPORTED'} and set(e1.decision_state) == {'rejected'} and set(e1.decision_basis) == {'sequential_ci'} and e1.P_kind.str.startswith('point_value_at_stop').all()),
      bool(not qtxt.str.contains('q = |q <= ').any() and qtxt[E1.evidence_status.isin(['SUPPORTED', 'UNRESOLVED'])[qtxt.index]].str.startswith('decision ').all()),
      bool(set(Ot.mc_schedule) == {'rounds(99,499)+tail'} and set(O.mc_schedule) == {'sequential_ci'} and ntail >= 1 and len(ett) >= 1 and not ett.evidence_status.isin(['SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER']).any()),
      bool(set(et.evidence_status) <= {'SUPPORTED_PROVISIONAL', 'UNRESOLVED'} and (et.evidence_status == 'SUPPORTED_PROVISIONAL').any() and et.status_reason.str.contains('NON-DEFAULT mode').all()),
      bool(len(und2) >= 10 and und2.q.isna().all() and und2.q_note.str.startswith('withheld').all() and nq2 >= 10 and uq2 == 0 and not E2[E2.decision_state != 'undecided'].q_note.astype(bool).any()
           and set(und2.evidence_status) == {'UNRESOLVED'} and not und2.status_reason.str.contains('q = ').any()),
      bool(int(gs2.pairs_undecided_not_absent) >= 10 and set(U2.edge_state) == {'undecided (not absent)'} and len(U2) == int(gs2.pairs_undecided_not_absent) and 'UNDECIDED (not absent)' in gs2.reading and 'resolution limit' in gs2.reading),
      bool(len(e1e) == 1 and e1e.token_evidence.iloc[0] == 'complete' and len(eo) == 1 and eo.token_evidence.iloc[0].startswith('undecided: ASI') and int(eo.n_open_indices.iloc[0]) == 1),
      bool(str(rs2.reading).startswith('RESOLUTION LIMIT') and int(rs2.n_undecided) >= 10 and int(rs2.min_k_certifiable) > int(rs2.n_rejected) and int(rs.n_rejected) == 10 and int(rs.m) == int(rs2.m)),
      bool(int(RS[RS.test == 'FCS_w_PN'].m.iloc[0]) == int(O.FCS_w_PN_P.notna().sum()) and k1[1] is None and k1[0] > 1.6e7 and k100[1] == 199999)]
check('S8 tail P never decides by default; tail499 rows labelled and at most SUPPORTED_PROVISIONAL; status text = decision state; undecided pairs counted, not absent; resolution per family',
      all(c8), f'condition groups that fail: {[i for i, x in enumerate(c8) if not x] or "none"}; ' +
      f'default schedule: planted pairs {sorted(set(e1.evidence_status))} ({sorted(set(e1.decision_basis))}); tail499 (mc_schedule {sorted(set(Ot.mc_schedule))}): {ntail} ROI_g P read from the tail, rows of tail families {len(ett)} with statuses {sorted(set(ett.evidence_status))}, planted {sorted(set(et.evidence_status))}; '
      f'looks to 499: {len(und2)} undecided rows, q written on {int(und2.q.notna().sum())} of them (the point q would be <= 0.05 on {nq2} undecided ROI_g statistics; withheld), all {sorted(set(und2.evidence_status))}; graph: {int(gs2.edges)} edges, {int(gs2.pairs_undecided_not_absent)} pairs undecided (not absent); edge with one open index: token_evidence "{eo.token_evidence.iloc[0][:40]}..."; '
      f'resolution ROI_g_CN m {int(rs2.m)}: last look 499 -> smallest certifiable P {rs2.smallest_P_certifiable:.3g}, needs {int(rs2.min_k_certifiable)} rejected together ({rs2.reading[:16]}); all looks: {int(rs.n_rejected)} rejected; '
      f'arithmetic for m 45,126: k = 1 needs {k1[0]:,} draws (beyond the last look), k = 100 {k100[0]:,} (look {k100[1]:,})')

# ---- S9 (F8c item 5): the deadline inside a work group
class _Clock:
    """a clock that jumps past the deadline after `ok` calls of time(): the deadline then falls between two numpy chunks of a block"""
    def __init__(self, ok): self.k = 0; self.ok = ok
    def time(self): self.k += 1; return 0.0 if self.k <= self.ok else 100.0
    def perf_counter(self): return 0.0
PA9, PB9 = T3.planted_pair('NEG-unrelated-pair', 40, 0.0, pool, C.rng_for('s9')); ob9 = T3.pair_indices(PA9, PB9)
st9 = T3.seq_advance(PA9, PB9, T3.seq_new_state(ob9, True, True), ('p', 'q'), 1, pool, {'CN': 1, 'CNtb': 1, 'PN': 1}); ref9 = copy.deepcopy(st9)
sv = (T3.SEQ_BUDGET_CELL_DRAWS, T3.time); raised = False
try:
    T3.SEQ_BUDGET_CELL_DRAWS = 1.0                                      # chunks of 16 draws
    sm = T3.seq_advance(PA9, PB9, T3.seq_new_state(ob9, True, True), ('p', 'q'), 3, pool, {'CN': 1, 'CNtb': 1, 'PN': 1})
    T3.time = _Clock(3)
    try: T3.seq_advance(PA9, PB9, copy.deepcopy(st9), ('p', 'q'), 3, pool, {'CN': 1, 'CNtb': 1, 'PN': 1}, deadline=50.0)
    except T3._BudgetStop: raised = True
    T3.time = _Clock(4); T3._init({'p': PA9, 'q': PB9}, {'Syn': pool}, dict(deadline=50.0))
    key9, out9, tm9 = T3._seq_job(('k', 1, [('p', 'q', 'Syn', copy.deepcopy(st9), {'CN': 3, 'CNtb': 3, 'PN': 3}, 0), ('p', 'q', 'Syn', copy.deepcopy(st9), {'CN': 3}, 0)]))
finally: T3.SEQ_BUDGET_CELL_DRAWS, T3.time = sv
big = T3.seq_advance(PA9, PB9, T3.seq_new_state(ob9, True, True), ('p', 'q'), 3, pool, {'CN': 1, 'CNtb': 1, 'PN': 1})
same9 = all(big[k][:3] == sm[k][:3] and abs(big[k][3] - sm[k][3]) < 1e-9 for k in big if not k.startswith('_'))
import checkpoint as CK
d9 = os.path.join(os.environ.get('TMP', '.'), f'satchain_test_seq_s9_{os.getpid()}'); t9 = time.time()
O9a, tm9a = T3.between(tok, loci, ids, log=lambda *x: None, max_seconds=2.0, cp=CK.Checkpoint(d9, 's9', dict(t=1), quiet=True)); el9 = time.time() - t9
O9b, tm9b = T3.between(tok, loci, ids, log=lambda *x: None, cp=CK.Checkpoint(d9, 's9', dict(t=1), quiet=True))
import shutil; shutil.rmtree(d9, ignore_errors=True)
dcols = [c for c in O.columns if c != 'budget_censored']
check('S9 budget inside a work group: a cut pair keeps the state it came with; chunking changes no count; stopped by the budget + resumed = uninterrupted; overrun within the stated margin',
      raised and same9 and tm9.get('_unfinished') == [['p', 'q'], ['p', 'q']] and out9[0][3] == ref9 and out9[1][3] == ref9 and out9[0][2] is None
      and tm9a['pairs_budget_censored'] >= 1 and 0 <= tm9a['budget_overrun_seconds'] <= T3.SEQ_BUDGET_MARGIN_S and tm9a['budget_margin_seconds'] == T3.SEQ_BUDGET_MARGIN_S and tm9b['pairs_budget_censored'] == 0
      and O9b[dcols].to_csv(sep='\t', index=False) == O[dcols].to_csv(sep='\t', index=False) and not O9b.budget_censored.any(),
      f'deadline between two chunks: _BudgetStop {raised}; group of 2 pairs cut: unfinished {len(tm9.get("_unfinished", []))}, states unchanged {out9[0][3] == ref9}; chunks of 16 draws = default chunks to 1,999 draws: {same9}; '
      f'run of {len(O)} pairs with --max-seconds 2: stopped after {el9:.1f} s (overrun {tm9a["budget_overrun_seconds"]} s, stated margin {T3.SEQ_BUDGET_MARGIN_S:g} s), {tm9a["pairs_budget_censored"]} pairs censored; resumed without a budget = the uninterrupted table of S5: {O9b[dcols].to_csv(sep=chr(9), index=False) == O[dcols].to_csv(sep=chr(9), index=False)}')

# ---- S10 (F8c item 7): the smoke report names the schedule that ran
d10 = os.path.join(os.environ.get('TMP', '.'), f'satchain_test_seq_s10_{os.getpid()}'); rep10 = T3.smoke(d10, log=lambda *x: None)
R10 = pd.read_csv(os.path.join(d10, C.fname('RESOLUTION_tokens_smoke')), sep='\t'); shutil.rmtree(d10, ignore_errors=True)
check('S10 smoke report: schedule actually used, its looks, the largest number of draws; resolution table written',
      rep10['schedule'] == 'sequential_ci' and rep10['rounds'] == ','.join(map(str, C.SEQ_LOOKS)) and rep10['rounds'] != ','.join(map(str, C.ROUNDS)) and rep10['control_schedule'] == 'sequential_ci'
      and rep10['max_draws_of_a_statistic'] in C.SEQ_LOOKS + (120, 24, 6) and rep10['control_draw_cap'] in C.SEQ_LOOKS and rep10['status'] == 'OK' and len(R10) >= 1 and {'m', 'bh_threshold_k1', 'draws_needed_k10', 'n_undecided', 'reading'} <= set(R10.columns),
      f'schedule {rep10["schedule"]}, looks {rep10["rounds"]}, largest draws of a statistic {rep10["max_draws_of_a_statistic"]}, planted pairs up to {rep10["control_draw_cap"]} (used {rep10["control_max_draws_used"]}); {rep10["seconds"]} s; resolution rows {len(R10)}')

# ---- S11 (F8d k): the planted pairs under the wall-time deadline
d11 = os.path.join(os.environ.get('TMP', '.'), f'satchain_test_seq_s11_{os.getpid()}')
D11 = T3.controls(pool, n_cell=2, sizes=(6, 12), log=lambda *x: None); PW11 = T3.control_power(D11, {}); V11 = T3.control_validation(PW11)
D11c = T3.controls(pool, n_cell=2, sizes=(6, 12), log=lambda *x: None, deadline=time.time() - 1, cp=CK.Checkpoint(d11, 's11', dict(t=1), quiet=True)); PW11c = T3.control_power(D11c, {}); V11c = T3.control_validation(PW11c)
c11 = CK.Checkpoint(d11, 's11', dict(t=1), quiet=True); n11 = len(c11); D11r = T3.controls(pool, n_cell=2, sizes=(6, 12), log=lambda *x: None, cp=c11); shutil.rmtree(d11, ignore_errors=True)
sv = T3.time; T3._init({}, {'ctl': pool}, dict(schedule='sequential_ci', deadline=50.0, ctl_m=100))
try: T3.time = _Clock(2); r11 = T3._ctl_job(('POS-order-same-spacing', 30, 0.0, 0, 9999))
finally: T3.time = sv
check('S11 planted pairs under the same deadline: cut pairs are not_finished and not saved, their cells PROVISIONAL (never passing); a later call finishes them = the uninterrupted table',
      not D11.not_finished.any() and int(PW11.n_not_finished.sum()) == 0 and D11c.not_finished.all() and n11 == 0 and 'ROI_g_CN_P' not in D11c.columns and int(PW11c.n_tested.sum()) == 0 and int(PW11c.called.sum()) == 0
      and set(V11c.method_validation) == {'PROVISIONAL'} and V11c.failing_cells.str.contains('not finished within the wall-time budget').all() and (V11c.n_not_finished > 0).all()
      and D11r.to_csv(sep='\t', index=False) == D11.to_csv(sep='\t', index=False) and r11.get('not_finished') is True and 'ROI_g_CN_P' not in r11,
      f'{len(D11)} planted pairs finished: validation {dict(V11.method_validation.value_counts())}; deadline passed: {int(D11c.not_finished.sum())} of {len(D11c)} not finished, {n11} saved, validation {dict(V11c.method_validation.value_counts())}; '
      f'resumed without a deadline = uninterrupted: {D11r.to_csv(sep=chr(9), index=False) == D11.to_csv(sep=chr(9), index=False)}; a pair cut between two chunks returns not_finished {r11.get("not_finished")}')

# ---- S12 (F8d l): one definition of tested
D12 = pd.DataFrame([dict(control='NEG-unrelated-pair', n_components=6, noise=0.0, rep=i, FCS_w_PN_P=p, FCS_w_PN_excess=e, FCS_w_PN_null_degenerate=dg, FCS_w_PN_Phow=hw, ROI_g_CN_P=rp, ROI_g_CN_excess=0.1, ROI_g_CN_null_degenerate=rd_)
                    for i, (p, e, dg, hw, rp, rd_) in enumerate([(1.0, np.nan, False, 'by_construction(no shared label)', np.nan, np.nan), (1.0, 0.0, True, 'empirical', 1.0, True), (0.4, 0.01, False, 'empirical', 0.3, False), (0.01, 0.2, False, 'empirical', np.nan, np.nan)])])
P12 = T3.control_power(D12, {}).set_index('index'); TK12 = D12.assign(A=[f'a{i}' for i in range(4)], B='b', scope='S', nA=6, nB=6, FCS_w=0.1, FCS_p=0.1, ROI_g=0.1, ROI_l=0.1, ASI=0.1, DSI=np.nan, OSI=np.nan, n_aligned=3, budget_censored=False, FCS_w_PN_q=D12.FCS_w_PN_P, ROI_g_CN_q=D12.ROI_g_CN_P)
E12 = A5.pair_evidence(TK12, None, None, None, None, None); e12 = E12[E12['index'].isin(['FCS_w', 'ROI_g'])]; t12 = (e12.evidence_status != 'NOT_TESTED').groupby(e12['index']).sum()
check('S12 one definition of tested (a P and a non-degenerate null) in the control tables and in the evidence rows',
      C.stat_tested(0.5, False) and not C.stat_tested(0.5, True) and not C.stat_tested(np.nan, False) and C.stat_tested(1.0, 'False') and list(C.stat_tested([0.1, np.nan, 0.2], [False, False, True])) == [True, False, False]
      and int(P12.loc['FCS_w', 'n_tested']) == 3 and int(P12.loc['FCS_w', 'n_testable']) == 4 and int(P12.loc['ROI_g', 'n_tested']) == 1 and int(P12.loc['FCS_w', 'called']) == 1
      and int(t12['FCS_w']) == int(P12.loc['FCS_w', 'n_tested']) and int(t12['ROI_g']) == int(P12.loc['ROI_g', 'n_tested']) and int(P12.loc['FCS_w', 'n_by_construction']) == 1 and int(P12.loc['ROI_g', 'n_by_construction']) == 0,
      f'4 planted pairs (P = 1 by construction; degenerate null; ordinary; called): FCS_w tested {int(P12.loc["FCS_w", "n_tested"])} (with a P: {int(P12.loc["FCS_w", "n_testable"])}), ROI_g tested {int(P12.loc["ROI_g", "n_tested"])}; evidence rows not NOT_TESTED: FCS_w {int(t12["FCS_w"])}, ROI_g {int(t12["ROI_g"])}')

# ---- S13 (F8e, the round-3 reproduction): a failure observed on finished cases is not erased by an unfinished case
k13 = ('control', 'n_components', 'noise')
def _p13(cb, nfb): return pd.DataFrame([dict(control='POS-a', n_components=6, noise=0.0, called=19, n=20, n_tested=20, n_not_finished=0), dict(control='POS-b', n_components=6, noise=0.1, called=cb, n=20, n_tested=20 - nfb, n_not_finished=nfb)])
def _n13(c, nfn=0): return pd.DataFrame([dict(control='NEG-shuffled', n_components=6, noise=0.0, called=c, n=20, n_tested=20 - nfn, n_not_finished=nfn)])
v_a = C.validate_tested(_p13(18, 1), _n13(6), 'called', k13); v_b = C.validate_tested(_p13(18, 1), _n13(0), 'called', k13); v_c = C.validate_tested(_p13(14, 1), _n13(0), 'called', k13)
v_d = C.validate_tested(_p13(15, 1), _n13(0), 'called', k13); v_e = C.validate_tested(_p13(18, 0), _n13(0), 'called', k13); v_f = C.validate_tested(_p13(18, 0), _n13(1, 5), 'called', k13); v_g = C.validate_tested(_p13(18, 0), _n13(2, 5), 'called', k13)
check('S13 NEG- unfinished planted cases never erase a failure of finished ones: FAILED_VALIDATION stands with its failing cells and the unfinished cells listed; PROVISIONAL only without such a failure',
      v_a['validation'] == 'FAILED_VALIDATION' and any('NEG-shuffled' in x and '/20 = 0.30' in x for x in v_a['failing']) and any('not finished' in x and 'POS-b' in x for x in v_a['failing'])
      and v_b['validation'] == 'PROVISIONAL' and len(v_b['unfinished']) == 1 and v_c['validation'] == 'FAILED_VALIDATION' and any('POS' in x and '15/20' in x for x in v_c['failing']) and v_d['validation'] == 'PROVISIONAL'
      and v_e['validation'] == 'VALIDATED' and v_e['not_finished'] == 0 and v_f['validation'] == 'PROVISIONAL' and v_g['validation'] == 'FAILED_VALIDATION',
      f'NEG- 6/20 false calls + 1 cut POS- pair in another cell: {v_a["validation"]} ({len(v_a["failing"])} lines: failing cell and unfinished cell); same without the false calls: {v_b["validation"]}; POS- cell 14 of 20 with 1 cut (15/20 at best): {v_c["validation"]}; '
      f'15 of 20 with 1 cut (16/20 at best): {v_d["validation"]}; nothing cut: {v_e["validation"]}; NEG- 1 call of 15 finished + 5 cut (1/20 at best): {v_f["validation"]}; 2 calls (2/20 at best): {v_g["validation"]}')

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} tests passed, {nf} failed, {time.time() - T0:.0f}s')
sys.exit(1 if nf else 0)
