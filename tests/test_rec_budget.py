#!/usr/bin/env python3
"""tests/test_rec_budget.py (SatChain v5.0; NEW 2026-12-02, lane L23; author, 2 Dec 2026: "The four-hour runtime limit must not silently
convert unfinished comparisons into negative results."). The path from the budget stop of rec03 to the evidence rows, the graph tables, the
summaries, the coverage table and the gate. SYNTHETIC token loci only (no result on real loci); draws, schedules, BH families unchanged.
  B01 POS- a step stopped before any pair: every pair keeps a row, NOT_TESTED / not_computed(budget); every family has a NOT_TESTED row in the
           resolution table; coverage says PARTIAL_BUDGET
  B02 POS- some pairs stopped: no row of the folder states an absence for a censored pair, nor for a finished pair of a BH family from which
           pairs are missing (the same rows state an absence when nothing is missing: the control of the test)
  B03 POS- fixed schedule: a censored pair that is not significant is undecided (q withheld), never not_rejected; resolution table counts it
  B04 POS- graph summary: edges + undecided + unresolved + decided = pairs; an untested index is not a decided non-edge; degree is a lower bound;
           denominators in SUMMARY_pair_status_by_index
  B05 POS- BSI of a pair that was not a candidate has no value (it was written 0.0)
  B06 POS- rec05 --phase B + gate grec on a folder with censored pairs: PASS, grec_budget_never_negative checked; NEG- an absence planted on a
           censored pair, a lost pair, an absence in a scoped family: FAIL
usage: python -B -P -X utf8 tests/test_rec_budget.py"""
import contextlib, io, json, os, shutil, sys, tempfile, time, warnings
warnings.filterwarnings('ignore', category=FutureWarning)
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_rec_budget_').replace('\\', '/')
os.environ['SATCHAIN_REC_OUT'] = TMP; os.environ['SATCHAIN_GATE_LOGDIR'] = TMP + '/logs'
for k in ('SATCHAIN_REC_LOCI', 'SATCHAIN_REC_FEATURES', 'SATCHAIN_REC_DATE'): os.environ.pop(k, None)
import numpy as np, pandas as pd
import rec_common as C, rec03_tokens as T3, rec05_assemble as A5, gates_rec as GR, evidence_status as ES
RES = []; quiet = lambda *x, **k: None


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + f' | [{time.time() - T0:.0f}s] ' + str(text)[:500], flush=True)


tok, loci = T3.synthetic_tokens(6, 20261201, sizes=(5, 9, 12, 12, 14, 30), genome='Syn'); tok['Syn_SYN00003'] = [tuple(x) for x in tok['Syn_SYN00002']]; ids = list(tok); NP = len(ids) * (len(ids) - 1) // 2
O, tm = T3.between(tok, loci, ids, log=quiet, schedule='sequential_ci')
P_ALL = [c for c in O.columns if c.endswith('_P')]


def stopped(O, n, seq=True):
    """the table rec03 writes when the budget ends before the last n pairs: their rows hold the pair, the reason and budget_censored"""
    X = O.copy(); ix = X.index[-n:]; keep = {'A', 'B', 'scope', 'class_A', 'class_B', 'nA_total', 'nB_total', 'tokens_truncated', 'mc_schedule'}
    for c in X.columns:
        if c in keep: continue
        if X[c].dtype == bool: X[c] = X[c].astype(object)
        X.loc[ix, c] = '' if c.endswith(('_decision', '_Phow')) else np.nan
    X.loc[ix, 'order_indices_tested'] = False; X.loc[ix, 'composition_index_tested'] = False; X.loc[ix, 'not_tested_reason'] = 'wall-time budget reached before this pair (RC3)'; X.loc[ix, 'budget_censored'] = True
    return T3.seq_finish(X) if seq else X


# ---------------------------------------------------------------- B01 nothing started
Z, tz = T3.between(tok, loci, ids, log=quiet, schedule='sequential_ci', max_seconds=1e-9); RZ = T3.resolution_table(Z); M = T3.manifest(loci.assign(chrom='s', start0=0, end=loci.span_bp), ids, tok); CV = T3.coverage(Z, M)
EZ = A5.pair_evidence(Z, None, None, None, None, None); tz_ok = len(Z) == NP and Z.budget_censored.map(C._truthy).all()
check('POS- B01 stopped before any pair: a row per pair, NOT_TESTED and not_computed(budget), nothing not_rejected', tz_ok and len(EZ) == 6 * NP and set(EZ.evidence_status) == {'NOT_TESTED'} and set(EZ.decision_state) == {'not_computed(budget)'} and EZ.status_reason.str.contains('wall-time budget').all(), EZ.decision_state.value_counts().to_dict())
check('POS- B01 coverage PARTIAL_BUDGET with the counts', CV.state.iloc[0] == 'PARTIAL_BUDGET' and int(CV.pairs_budget_censored.iloc[0]) == NP and int(CV.pairs_observed.iloc[0]) == 0, CV.iloc[0][['state', 'pairs_eligible', 'pairs_observed', 'pairs_budget_censored']].to_dict())
Z1 = stopped(O, NP); RZ = T3.resolution_table(Z1)
RY = T3.resolution_table(Z); UZ, SZ, _ = A5.graph_resolution(EZ, Z); gz = A5.graph(EZ, loci, Z)
check('POS- B01 the same when no column of any statistic exists; graph tables of that folder say undecided, 0 decided', len(RY) == len(set(T3.CTRL_TEST.values())) and RY.reading.str.contains('NOT_TESTED').all() and int(SZ[SZ.scope == 'all'].pairs_decided_without_edge.iloc[0]) == 0 and int(SZ[SZ.scope == 'all'].pairs_undecided_not_absent.iloc[0]) == NP and len(gz[0]) == 0 and gz[1].degree_reading.str.startswith('lower bound').all(), len(RY))
check('POS- B01 a family with no count has a row: NOT_TESTED, nothing decided', len(RZ) > 0 and (RZ.m == 0).all() and RZ.reading.str.contains('NOT_TESTED').all() and (RZ.n_not_rejected == 0).all() and (RZ.n_budget_censored == NP).all(), RZ[['test', 'm', 'reading']].head(2).to_dict('records') if len(RZ) else 'no row')

# ---------------------------------------------------------------- B02 part of the pairs stopped
sizes = sorted({T3.size_cell(min(r.nA, r.nB), T3.CTRL_SIZES) for r in O.itertuples()} - {None})
PWt = pd.DataFrame([{'index': ix, 'truth': t, 'n_components': n, 'called': 10 if t == 'POS' else 0, 'n': 10, 'p_threshold': 0.05} for ix in T3.CTRL_TEST for n in T3.CTRL_SIZES for t in ('POS', 'NEG')])
Vt = pd.DataFrame([{'index': ix, 'n_components': n, 'method_validation': 'VALIDATED'} for ix in T3.CTRL_TEST for n in T3.CTRL_SIZES])
E0 = A5.pair_evidence(O, None, PWt, Vt, None, None); X = stopped(O, 4); E1 = A5.pair_evidence(X, None, PWt, Vt, None, None); n0 = int((E0.evidence_status == 'NOT_DETECTED_WITH_VALIDATED_POWER').sum())
cz = set(zip(X.A[X.budget_censored.map(C._truthy)], X.B[X.budget_censored.map(C._truthy)])); in1 = pd.Series([(a, b) in cz for a, b in zip(E1.A, E1.B)], index=E1.index)
check('POS- B02 control: with a complete family and a (planted) VALIDATED method some rows state an absence at stated power', n0 > 0, f'{n0} rows; sizes {sizes}')
check('POS- B02 censored pairs: NOT_TESTED / not_computed(budget); no absence anywhere in a family from which pairs are missing; reason says SCOPED', set(E1[in1].evidence_status) == {'NOT_TESTED'} and set(E1[in1].decision_state) == {'not_computed(budget)'} and int((E1.evidence_status == 'NOT_DETECTED_WITH_VALIDATED_POWER').sum()) == 0
      and E1[~in1 & E1.decision_state.eq('not_rejected')].status_reason.str.contains('SCOPED').all() and len(E1) == len(E0), E1.evidence_status.value_counts().to_dict())
sup = lambda E: set(map(tuple, E[E.evidence_status == 'SUPPORTED'][['A', 'B', 'index']].values))
check('NEG- B02 an uncensored table is read as before: no SCOPED text, no new status', not E0.status_reason.str.contains('SCOPED').any() and not E0.decision_state.isin(['not_computed(budget)']).any(), len(sup(E0)))

# ---------------------------------------------------------------- B03 fixed schedule
F, _ = T3.between(tok, loci, ids, log=quiet, rounds=(99,), schedule='rounds'); F['budget_censored'] = False; pc = [t + '_P' for t in T3.CTRL_TEST.values()]
i = next(i for i in F.index if all(pd.notna(F.at[i, p]) for p in pc if p in F) and (pd.to_numeric(F.loc[i, [C.qname(p) for p in pc if C.qname(p) in F]]) > C.ALPHA).any()); F['budget_censored'] = F['budget_censored'].astype(object); F.at[i, 'budget_censored'] = True
EF = A5.pair_evidence(F, None, PWt, Vt, None, None); w = EF[(EF.A == F.at[i, 'A']) & (EF.B == F.at[i, 'B'])]; rest = EF.drop(w.index); RF = T3.resolution_table(F)
check('POS- B03 fixed schedule: a censored pair is undecided with its q withheld, never not_rejected; others keep their state', set(w.decision_state) <= {'undecided', 'rejected', 'not_tested'} and (w.decision_state == 'undecided').any() and w[w.decision_state == 'undecided'].q.isna().all() and set(w[w.decision_state == 'undecided'].evidence_status) == {'UNRESOLVED'}
      and 'undecided' not in set(rest.decision_state) and int(RF.n_undecided.sum()) >= 1 and (RF.n_rejected + RF.n_not_rejected + RF.n_undecided == RF.m).all(), w.decision_state.value_counts().to_dict())

# ---------------------------------------------------------------- B04 graph
U, S, FR = A5.graph_resolution(E1, X); ed, nodes, comps = A5.graph(E1, loci, X); s = S[S.scope == 'all'].iloc[0]; U0, S0, _ = A5.graph_resolution(E0, O); s0 = S0[S0.scope == 'all'].iloc[0]
tot = lambda r: int(r.edges + r.pairs_undecided_not_absent + r.pairs_unresolved_untested_index + r.pairs_decided_without_edge)
check('POS- B04 graph summary adds up; censored pairs are never decided without an edge', tot(s) == int(s.pairs) == NP and tot(s0) == NP and int(s.pairs_with_a_budget_stop) == 4 and int(s.pairs_undecided_not_absent) >= 4 and int(s.pairs_decided_without_edge) <= int(s0.pairs_decided_without_edge) and int(s0.pairs_with_a_budget_stop) == 0, s[['pairs', 'edges', 'pairs_undecided_not_absent', 'pairs_unresolved_untested_index', 'pairs_decided_without_edge']].to_dict())
EX = E0.copy(); k = (E0.A.iloc[0], E0.B.iloc[0]); m = (EX.A == k[0]) & (EX.B == k[1]) & EX['index'].isin(['ROI_g', 'ASI']); EX.loc[m, 'decision_state'] = 'not_tested'; EX.loc[m, 'evidence_status'] = 'NOT_TESTED'; m2 = (EX.A == k[0]) & (EX.B == k[1]) & EX['index'].eq('FCS_w'); EX.loc[m2, 'decision_state'] = 'not_rejected'; EX.loc[m2, 'evidence_status'] = 'UNRESOLVED'
_, SX, _ = A5.graph_resolution(EX, O); sx = SX[SX.scope == 'all'].iloc[0]
check('POS- B04 a pair with two untested indices is unresolved, not decided without an edge', tot(sx) == NP and int(sx.pairs_unresolved_untested_index) == int(s0.pairs_unresolved_untested_index) + (0 if (E0[(E0.A == k[0]) & (E0.B == k[1]) & E0['index'].isin(['FCS_w', 'ROI_g', 'ASI'])].decision_state == 'not_tested').sum() >= 2 else 1) and 'unresolved, not absent' in sx.reading, sx[['pairs_unresolved_untested_index', 'pairs_decided_without_edge']].to_dict())
cl = {x for p in cz for x in p}; check('POS- B04 nodes: a locus with stopped pairs has degree_reading lower bound', nodes.set_index('locus_id').loc[sorted(cl)].degree_reading.str.startswith('lower bound').all() and (nodes.pairs_of_locus == len(ids) - 1).all(), nodes[['locus_id', 'degree_all', 'pairs_without_edge_not_settled', 'degree_reading']].head(2).to_dict('records'))

# ---------------------------------------------------------------- B05 BSI not computed
SQ = pd.DataFrame([dict(A='a', B='b', species='Syn', candidate=False, BSI=np.nan, BSI_P=np.nan, BSI_q=np.nan, BSI_excess=np.nan, n_blocks=np.nan), dict(A='a', B='c', species='Syn', candidate=True, BSI=0.0, BSI_P=0.5, BSI_q=0.9, BSI_excess=0.0, n_blocks=0)])
EB = A5.pair_evidence(None, SQ, None, None, None, None).set_index(['A', 'B']); check('POS- B05 BSI of a pair that was not a candidate: no value, NOT_TESTED; a tested 0 stays 0', np.isnan(EB.loc[('a', 'b')].value) and EB.loc[('a', 'b')].evidence_status == 'NOT_TESTED' and EB.loc[('a', 'c')].value == 0.0)

# ---------------------------------------------------------------- B06 folder + gate
B = f'{TMP}/recurrence_phaseB'; os.makedirs(B); p = B + '/TOKENS.pkl'; pd.to_pickle(dict(tok=tok, children={}, level='coarse', source='synthetic', version=C.VERSION), p); md = C.md5(p); open(B + '/TOKENS_md5.txt', 'w').write(md + '  TOKENS.pkl\n')
Y = X.copy(); Y['tokens_md5'] = md; Y['token_level'] = 'coarse'; Y['rec_version'] = C.VERSION; Y['phase'] = 'B'; C.write_tsv(Y, B + '/' + C.fname('MSSP_BETWEEN_TOKENS_v2_Syn', '.tsv.gz')); C.write_tsv(loci.reset_index(), B + '/loci_fixture.tsv')
thr = {f'{a}_{b}': min(T3.family_threshold(d, f'{a}_{b}') for _, d in Y.groupby('scope')) for a, b in T3.TESTS if f'{a}_{b}_P' in Y}; mf = int(max(d[f'{a}_{b}_P'].notna().sum() for _, d in Y.groupby('scope') for a, b in T3.TESTS if f'{a}_{b}_P' in Y))
pools = T3.genome_pools(tok, loci); D = T3.controls(pools['Syn'], n_cell=1, cap=T3.seq_control_cap(min([thr[x] for x in T3.CTRL_TEST.values() if x in thr] + [C.ALPHA]), mf), sizes=(12,), log=quiet, schedule='sequential_ci', p_thr=thr, m_family=mf)
PW = T3.control_power(D, thr); C.write_tsv(PW, B + '/' + C.fname('CONTROLS_POWER_tokens')); C.write_tsv(T3.control_validation(PW), B + '/' + C.fname('METHOD_VALIDATION_tokens')); C.write_tsv(T3.resolution_table(Y), B + '/' + C.fname('RESOLUTION_tokens'))
C.write_tsv(pd.DataFrame([dict(tm, pairs_budget_censored=4)]), B + '/' + C.fname('TIMING_tokens'))


def run(mod, argv, folder):
    keep = (sys.argv, C.PATHS['loci'], os.environ['SATCHAIN_GATE_LOGDIR']); so = io.StringIO(); rc = 0; sys.argv = [mod.__file__] + argv; C.PATHS['loci'] = folder + '/loci_fixture.tsv'; os.environ['SATCHAIN_GATE_LOGDIR'] = folder + '/logs'
    try:
        with contextlib.redirect_stdout(so), contextlib.redirect_stderr(so): mod.main()
    except SystemExit as e: rc = e.code if isinstance(e.code, int) else (0 if e.code is None else 1); so.write(str(e.code))
    finally: sys.argv, C.PATHS['loci'] = keep[0], keep[1]; os.environ['SATCHAIN_GATE_LOGDIR'] = keep[2]
    return rc, so.getvalue()


ra, oa = run(A5, ['--out', B, '--phase', 'B'], B); rg, og = run(GR, ['grec', '--out', B, '--tree', B, '--phase', 'B'], B); it = [l for l in og.splitlines() if 'grec_budget_never_negative' in l]
SI = pd.read_csv(B + '/' + C.fname('SUMMARY_pair_status_by_index'), sep='\t') if ra == 0 else pd.DataFrame()
check('POS- B06 rec05 + gate on a folder with censored pairs: PASS and the budget item is a check', ra == 0 and rg == 0 and len(it) == 1 and it[0].startswith('PASS') and '4 pairs stopped' in it[0], (ra, rg, it, [l for l in og.splitlines() if l.startswith('FAIL')][:3], oa[-200:] if ra else ''))
check('POS- B06 denominators in SUMMARY_pair_status_by_index', len(SI) and (SI.n_decided + SI.n_undecided + SI.n_not_computed_budget + SI.n_not_tested == SI.n_pairs).all() and (SI.n_not_computed_budget >= 4).all(), SI[['index', 'n_pairs', 'n_decided', 'n_undecided', 'n_not_computed_budget', 'n_not_tested']].head(2).to_dict('records') if len(SI) else '')


def damaged(nm, fn):
    d = f'{TMP}/dmg_{nm}/recurrence_phaseB'; shutil.copytree(B, d); q = d + '/' + C.fname('EVIDENCE_between_pairs', '.tsv.gz'); e = pd.read_csv(q, sep='\t'); C.write_tsv(fn(e), q); r, o = run(GR, ['grec', '--out', d, '--tree', d, '--phase', 'B'], d); j = json.load(open(d + '/logs/gate_grec_B.json'))['fails']; return r == 1 and 'grec_budget_never_negative' in j, (nm, j)
def plant(e, cens):
    k = [(a, b) in cz for a, b in zip(e.A, e.B)]; i = next(i for i, v in enumerate(k) if v == cens and e.method.iloc[i].startswith('rec03.') and (cens or e.decision_state.iloc[i] == 'not_rejected')); e.loc[e.index[i], 'evidence_status'] = 'NOT_DETECTED_WITH_VALIDATED_POWER'; return e
T6 = [damaged('absence', lambda e: plant(e, True)), damaged('lost', lambda e: e[[(a, b) != sorted(cz)[0] for a, b in zip(e.A, e.B)]])]
if (E1.decision_state == 'not_rejected').any(): T6.append(damaged('scoped', lambda e: plant(e, False)))
check('NEG- B06 an absence planted on a censored pair, a lost pair, an absence in a scoped family: gate FAIL on that item', all(x for x, _ in T6), [y for _, y in T6])

bad = [n for n, v in RES if not v]; print(f'\n{len(RES) - len(bad)}/{len(RES)} PASS' + ('' if not bad else ' | FAIL: ' + '; '.join(bad)) + f' ({time.time() - T0:.0f} s)')
shutil.rmtree(TMP, ignore_errors=True); sys.exit(1 if bad else 0)
