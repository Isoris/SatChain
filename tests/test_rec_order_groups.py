#!/usr/bin/env python
"""test_rec_order_groups.py (2026-11-29, decision RC5 author revision): the group-aware pooled order test of code/rec07_order_groups.py.
Run from F:\\data\\SatChain:   python -B -P -X utf8 tests\\test_rec_order_groups.py        (synthetic input only, one process, under 3 minutes)
  G01 the batched ROI_g of rec07 = rec03.pair_indices ROI_g
  G02 POS- group of 6 structures x 5 components sharing an order is called; the same structures pair by pair are not all called
  G03 NEG- composition-only and NEG- unrelated groups are not called (false-call rate over 48 planted groups each, P <= 0.05)
  G04 NEG- one-label-pair groups: NOT_TESTED or not called
  G05 the P of a group does not depend on the order of its structures nor on the work done before (seeds by name)
  G06 exact enumeration = Monte-Carlo P within sampling error on a small group; the floor is written
  G07 the adjacency null: orders drawn for a long structure are uniform in its class (list against sampler); 'free' is still available
  G08 a within_locus group built from a units table has n_independent_loci = 1
  G09 evidence: vocabulary of evidence_status; a supported group never makes a member SUPPORTED; outside the planted range = PROVISIONAL
  G10 controls stopped after one saved unit and resumed = uninterrupted (byte-identical table)
  G11 main() on a synthetic folder: tables written, a second call (everything resumed) gives byte-identical result tables
  G12 speed: a planted group of 12 structures x 12 components at 499 draws
  G13 (F8c) false-call rate of a NEG- cell = called / TESTED; a cell with too few tested cases is PROVISIONAL, a diluted false call FAILS
  G14 (F8c) order_groups_tail_decides = true (named non-default mode): the family is labelled and at most SUPPORTED_PROVISIONAL
Every number printed here comes from synthetic fixtures; none is a result of the project."""
import os, sys, shutil, tempfile, time, itertools, collections
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_ordgrp_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_REC_OUT'] = TMP
import numpy as np, pandas as pd
import rec_common as C, rec03_tokens as T3, rec07_order_groups as G7, mp02_token_indices as T, evidence_status as ES, checkpoint as CK
RES = []; POOL = G7.default_pool(); quiet = lambda *x: None


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def planted(kind, n, ns, noise, rep): return G7.planted_group(kind, n, ns, noise, POOL, C.rng_for('rec07ctl', kind, n, ns, noise, rep))
def called(r, thr=0.05): return bool(r['tested'] and r['P'] <= thr and r['excess'] > 0)


# ---- G01
S = planted('NEG-group-same-vocabulary', 9, 6, 0.0, 0) + [dict(structure_id='x1', locus_id='x1', tokens=planted('POS-group-shared-order-missing-component', 6, 3, 0.0, 0)[0]['tokens'])]
O = G7.group_statistic(S); by = {s['structure_id']: s for s in S}
d = max(abs(v - T3.pair_indices(T.prep(by[a]['tokens']), T.prep(by[b]['tokens']))['ROI_g']) for (a, b), v in zip(O['pairs'], O['values']))
O2 = G7.group_statistic(S, pair_filter=lambda a, b: 'x1' not in (a['structure_id'], b['structure_id']))
check('G01 batched ROI_g = rec03.pair_indices ROI_g', d < 1e-12 and O['n_pairs'] == 21 and O2['n_pairs'] == 15, f'{O["n_pairs"]} pairs (structures of 9 and 5 components), largest difference {d:.1e}; pair_filter keeps {O2["n_pairs"]}')

# ---- G02
N2 = 20; g_call = 0; pair_p = []; bonf = 0
for rep in range(N2):
    S = planted('POS-group-shared-order', 5, 6, 0.0, rep); r = G7.group_test(S, f'g02|{rep}'); g_call += called(r)
    pw = G7.pairwise_tests(S, f'g02|{rep}'); P = [x['P'] for x in pw]; pair_p += P; bonf += bool(P and min(P) * len(P) <= 0.05)
pair_rate = float(np.mean(np.array(pair_p) <= 0.05))
check('G02 POS- group 6 structures x 5 components: called as a group, not pair by pair', g_call / N2 >= 0.8 and pair_rate < 1.0 and bonf / N2 < g_call / N2,
      f'grouped: {g_call}/{N2} groups called at P <= 0.05; ungrouped: {int(np.sum(np.array(pair_p) <= 0.05))}/{len(pair_p)} pairs at P <= 0.05 (smallest pair P {min(pair_p):.3g}), '
      f'{bonf}/{N2} groups with a pair called after Bonferroni inside the group')

# ---- G03 (cells and replicates fixed before the run: 4 cells x 12 replicates = 48 planted groups per control)
CELLS3 = [(4, 6), (5, 6), (6, 6), (8, 3)]; fc = {}
for kind in ('NEG-group-composition-only', 'NEG-group-unrelated'):
    res = [G7.group_test(planted(kind, n, ns, 0.0, rep), f'g03|{kind}|{n}|{ns}|{rep}') for n, ns in CELLS3 for rep in range(12)]
    fc[kind] = (sum(called(r) for r in res), len(res), sum(r['tested'] for r in res))
# F8c: the rate is called / TESTED (an untestable planted negative is not a 'not called'); the number tested is shown; a control type
# with fewer than half of its planted groups tested cannot pass as a validated NEG- cell (rec_common.validate_tested: PROVISIONAL)
pos3 = pd.DataFrame([dict(control='POS-x', n_components=5, n_structures=6, noise=0.0, called=12, n=12, n_tested=12)]); val3 = {}
for kind, (k, n, t) in fc.items():
    val3[kind] = C.validate_tested(pos3, pd.DataFrame([dict(control=kind, n_components=5, n_structures=6, noise=0.0, called=k, n=n, n_tested=t)]), 'called', ('control', 'n_components', 'n_structures', 'noise'))['validation']
check('G03 NEG- composition-only and NEG- unrelated groups: false-call rate = called / TESTED <= 0.05 at P <= 0.05; too few tested = PROVISIONAL, not passing',
      all(t > 0 and k / t <= 0.05 for k, n, t in fc.values()) and all(n >= 40 for _, n, _ in fc.values()) and all((v == 'VALIDATED') == (fc[kind][2] >= 0.5 * fc[kind][1]) and v != 'FAILED_VALIDATION' for kind, v in val3.items()),
      '; '.join(f'{kind}: {k}/{t} called of the tested ({t} of {n} planted groups testable) -> a NEG- cell of these counts reads {val3[kind]}' for kind, (k, n, t) in fc.items()))

# ---- G04
res = [G7.group_test(planted('NEG-group-one-label-pair', n, 6, 0.0, rep), f'g04|{n}|{rep}') for n in (4, 5, 8, 12) for rep in range(3)]
resf = [G7.group_test(planted('NEG-group-one-label-pair', n, 6, 0.0, rep), f'g04|{n}|{rep}', null_mode='free') for n in (4, 5, 8, 12) for rep in range(3)]
check('G04 NEG- one-label-pair groups: NOT_TESTED or not called', not any(called(r) for r in res) and not any(called(r) for r in resf),
      f'adjacency null: {sum(not r["tested"] for r in res)}/{len(res)} not tested (degenerate null), 0 called; free null: {sum(not r["tested"] for r in resf)}/{len(resf)} not tested (fewer than 3 labels), 0 called')

# ---- G05
S = planted('NEG-group-same-vocabulary', 8, 6, 0.0, 3); keys = ('statistic', 'P', 'P_emp', 'n_draws', 'null_mean', 'null_sd', 'P_how')
a = G7.group_test(S, 'g05'); G7.group_test(planted('POS-group-shared-order', 10, 6, 0.2, 1), 'other work'); b = G7.group_test(S[::-1], 'g05')
perm = [S[i] for i in (3, 0, 5, 1, 4, 2)]; c = G7.group_test(perm, 'g05'); e = G7.group_test(S, 'g05-other-name')
check('G05 group P independent of the order of structures and of other work', all(a[k] == b[k] == c[k] for k in keys) and a['members'] == c['members'],
      f'P {a["P"]:.4f} = {b["P"]:.4f} = {c["P"]:.4f} ({a["n_draws"]} draws each); another group name gives other draws: P {e["P"]:.4f}')

# ---- G06
tk = lambda labs, w: G7._tokens(list(labs), [1] * len(labs), w)
S6 = [dict(structure_id='a', locus_id='a', tokens=tk('pqr', [300, 500, 200])), dict(structure_id='b', locus_id='b', tokens=tk('pqr', [250, 100, 400])),
      dict(structure_id='c', locus_id='c', tokens=tk('qpr', [300, 300, 300]))]
ex = G7.group_test(S6, 'g06'); mc = G7.group_test(S6, 'g06', exact=False, h_stop=10 ** 9, rounds=(4000,))
se = (ex['P'] * (1 - ex['P']) / 4000) ** 0.5
S6b = [dict(s, tokens=tk('pqr', [100 * (i + 1), 300, 200])) for i, s in enumerate(S6)]; exb = G7.group_test(S6b, 'g06b')
check('G06 exact enumeration = Monte-Carlo P within sampling error; floors written', ex['P_how'] == 'exact(n_joint_orders=216)' and abs(ex['P_emp'] - mc['P_emp']) <= 4 * se + 1 / 4000 and abs(ex['p_floor'] - 1 / 216) < 1e-15
      and mc['P_how'].startswith('empirical') and mc['n_draws'] == 4000 and exb['P'] == exb['p_attainable_min'] > exb['p_floor'],
      f'exact P {ex["P"]:.4f} (216 joint orders, floor {ex["p_floor"]:.4f}); Monte-Carlo P {mc["P_emp"]:.4f} on 4000 draws (4 se = {4 * se:.4f}); 3 identical orders: P {exb["P"]:.4f} = smallest P the ties allow, above 1/216')

# ---- G07
codes = np.array([0, 1, 0, 2, 0, 1, 3, 1, 0]); sg = np.ones(9, int); tab = np.array(list(itertools.permutations(range(9)))); lst = tab[G7._adj_class(codes, sg, tab) == 0]
c0 = G7._Class0(codes); Pm = c0.draw(np.random.default_rng(1), 120000); cnt = collections.Counter(map(tuple, Pm.tolist())); exp = len(Pm) / len(lst)
chi = (sum((v - exp) ** 2 / exp for v in cnt.values()) + (len(lst) - len(cnt)) * exp) / (len(lst) - 1)
small = np.array([0, 1, 0, 2, 0, 1, 0]); t7 = np.array(list(itertools.permutations(range(7)))); l7 = t7[G7._adj_class(small, np.ones(7, int), t7) == 0]; tb = G7._Class0(small).table()
Sv = planted('NEG-group-alternating-dominant', 6, 12, 0.0, 0); ra = G7.group_test(Sv, 'g07'); rf = G7.group_test(Sv, 'g07', null_mode='free')
check('G07 adjacency null: sampler uniform over the listed orders of the class; free null still available', c0.count == len(lst) and bool((G7._adj_class(codes, sg, Pm) == 0).all()) and set(cnt) <= set(map(tuple, lst.tolist()))
      and 0.9 < chi < 1.1 and set(map(tuple, tb.tolist())) == set(map(tuple, l7.tolist())) and len(tb) == len(l7) and ra['null_mode'] == 'adjacency' and rf['null_mode'] == 'free',
      f'{c0.count} orders of class 0 counted = {len(lst)} listed; 120000 draws all inside the class, chi2 / df {chi:.3f}; '
      f'one planted NEG- alternating-dominant group (12 x 6): P {ra["P"]:.3g} under adjacency, {rf["P"]:.3g} under free')

# ---- G08
unit = [('sa', 300), ('ib', 120), ('sc', 500), ('id', 80)]; toks = []; pos = 1000; U = []
for k in range(4):
    u0 = pos
    for lab, w in unit: toks.append([lab, 1, w + 7 * k, pos, pos + w + 7 * k, 1]); pos += w + 7 * k
    U.append(dict(locus_id='LW', unit_id=f'u{k + 1}', start0=u0, end=pos))
U.append(dict(locus_id='LW', unit_id='u_short', start0=pos, end=pos + 10)); U = pd.DataFrame(U)
gw = G7.within_locus_groups({'LW': toks}, U); rw = G7.group_test(gw['LW'], 'within_locus|LW', cluster_ids=None)
ra_ = G7.group_test(gw['LW'], 'across|LW', cluster_ids=[s['locus_id'] for s in gw['LW']])
check('G08 within_locus group from a units table: n_independent_loci = 1', list(gw) == ['LW'] and len(gw['LW']) == 4 and rw['n_independent_loci'] == 1 and rw['n_structures'] == 4 and rw['n_pairs'] == 6
      and rw['statistic'] == 1.0 and ra_['n_pairs'] == 0 and not ra_['tested'],
      f'{rw["n_structures"]} copies of one locus, {rw["n_pairs"]} pairs, n_independent_loci {rw["n_independent_loci"]}, P {rw["P"]:.3g} ({rw["P_how"]}); read as an across_locus group the same copies give no pair (same locus)')

# ---- G09
tok = {}; fam = {}
for i, s in enumerate(planted('POS-group-shared-order', 5, 6, 0.0, 100)): tok[f'A{i}'] = s['tokens']; fam[f'A{i}'] = 'famA'
for i, s in enumerate(planted('NEG-group-unrelated', 5, 6, 0.0, 100)): tok[f'B{i}'] = s['tokens']; fam[f'B{i}'] = 'famB'
for i, s in enumerate(planted('NEG-group-one-label-pair', 6, 4, 0.0, 100)): tok[f'D{i}'] = s['tokens']; fam[f'D{i}'] = 'famD'
for i, s in enumerate(planted('POS-group-shared-order', 5, 2, 0.0, 101)): tok[f'C{i}'] = s['tokens']; fam[f'C{i}'] = 'famC'          # 2 loci: below GROUP_MIN_LOCI
tok['E0'] = planted('NEG-group-unrelated', 20, 1, 0.0, 0)[0]['tokens'] if False else G7._tokens([f'x{i % 5}' for i in range(20)], [1] * 20, [100] * 20); fam['E0'] = 'famA'   # 20 components: not a short structure
tok['LW'] = toks; fam['LW'] = ''
loci = pd.DataFrame(dict(locus_id=list(tok), genome='Syn', chrom='c1', start0=0, end=[t[-1][4] for t in tok.values()], arch_class='?', dominant_family=[fam[l] for l in tok]))
ga = G7.across_locus_groups(tok, loci.set_index('locus_id').assign(species='Syn'))
R = G7.run_groups([('across_locus', g, s) for g, s in ga.items()] + [('within_locus', g, s) for g, s in G7.within_locus_groups(tok, U, loci).items()], log=quiet)
Dc = G7.controls(POOL, n_cell=4, components=(5,), group_sizes=(6,), log=quiet); PW = G7.control_power(Dc, G7.group_p_threshold(R)); V = G7.control_validation(PW)
E, M = G7.evidence(R, PW, V); Ei = E.set_index('group_id')
txt = M.astype(str).apply(lambda col: col.str.contains('SUPPORTED')).values.any()
check('G09 evidence: one vocabulary; members never SUPPORTED; outside the planted range = PROVISIONAL', sorted(ga) == ['Syn|famA', 'Syn|famB', 'Syn|famD'] and set(E.evidence_status) <= set(ES.STATUS)
      and Ei.loc['Syn|famA', 'evidence_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL') and Ei.loc['Syn|famD', 'evidence_status'] == 'NOT_TESTED' and Ei.loc['Syn|famB', 'evidence_status'] not in ('SUPPORTED', 'SUPPORTED_PROVISIONAL')
      and not txt and set(M.member_status) == {G7.MEMBER_STATUS} and Ei.loc['LW', 'method_validation'] == 'PROVISIONAL' and np.isnan(Ei.loc['LW', 'cell_power']) and Ei.loc['LW', 'n_independent_loci'] == 1
      and Ei.loc['Syn|famA', 'n_independent_loci'] == 6 and len(M) == 6 + 6 + 4 + 4 and (E.method == G7.METHOD).all(),
      '; '.join(f'{g} ({r.stratum}, {r.n_structures} structures): {r.evidence_status}' for g, r in Ei.iterrows()) + f'; {len(M)} member rows, none carries SUPPORTED; planted cell 6 x 5: {V.method_validation.iloc[0]}')

# ---- G10 (pattern of T14 in test_rec_v50.py)
class _Stop(Exception): pass
class _DyingCheckpoint(CK.Checkpoint):
    def __init__(self, *a, die_after=None, **k): super().__init__(*a, quiet=True, **k); self.die_after = die_after
    def save(self, key, value):
        super().save(key, value)
        if self.die_after is not None and self.new >= self.die_after: self._fh.close(); self._fh = None; raise _Stop()
def _bytes(df): return df.to_csv(sep='\t', index=False).encode()
fn = lambda cp: G7.controls(POOL, n_cell=1, components=(4, 9), group_sizes=(3,), log=quiet, cp=cp)
ref = _bytes(fn(CK.Checkpoint(TMP + '/cp_ref', 'c', dict(t=1), quiet=True))); died = False
try: fn(_DyingCheckpoint(TMP + '/cp', 'c', dict(t=1), die_after=1))
except _Stop: died = True
c2 = CK.Checkpoint(TMP + '/cp', 'c', dict(t=1), quiet=True); n0 = len(c2); out = _bytes(fn(c2)); nomem = _bytes(fn(None))
check('G10 controls stopped after one saved unit and resumed = uninterrupted (byte-identical)', died and n0 == 1 and out == ref and nomem == ref and c2.new == len(G7.control_jobs(1, (4, 9), (3,))) - 1,
      f'{n0} unit saved at the stop, {c2.new} drawn after the resume, table of {len(ref)} bytes identical (also without a checkpoint)')

# ---- G11
out = TMP + '/run'; os.makedirs(out); pd.to_pickle(dict(tok=tok, children={}, level='coarse'), out + '/TOKENS.pkl')
loci.to_csv(TMP + '/loci.tsv', sep='\t', index=False); U.to_csv(TMP + '/units.tsv', sep='\t', index=False); C.PATHS['loci'] = TMP + '/loci.tsv'
import io, contextlib
names = ['EVIDENCE_order_groups_t', 'ORDER_GROUP_MEMBERS_t', 'CONTROLS_RAW_order_groups', 'CONTROLS_POWER_order_groups', 'METHOD_VALIDATION_order_groups']
def run_main():
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf): G7.main(['--out', out, '--units', TMP + '/units.tsv', '--tag', '_t', '--quick', '--n-cell', '2'])
    return {n: C.md5(os.path.join(out, C.fname(n))) for n in names}, buf.getvalue()
t = time.time(); m1, log1 = run_main(); s1 = time.time() - t; m2, log2 = run_main()
E11 = pd.read_csv(os.path.join(out, C.fname(names[0])), sep='\t'); V11 = pd.read_csv(os.path.join(out, C.fname(names[4])), sep='\t'); PW11 = pd.read_csv(os.path.join(out, C.fname(names[3])), sep='\t')
TM = pd.read_csv(os.path.join(out, C.fname('TIMING_order_groups_t')), sep='\t'); RI = pd.read_csv(os.path.join(out, C.fname('RUN_INFO_recurrence')), sep='\t')
need = ['group_id', 'stratum', 'scope', 'group_definition', 'n_structures', 'n_independent_loci', 'n_pairs', 'components_min', 'components_median', 'components_max', 'statistic', 'null_mean', 'null_sd',
        'excess', 'P', 'P_how', 'p_floor', 'q', 'n_draws', 'observed', 'evidence_status', 'status_reason', 'method', 'method_validation', 'cell_power', 'null_definition']
secs = [c for n in names for c in pd.read_csv(os.path.join(out, C.fname(n)), sep='\t').columns if 'second' in c]
check('G11 main() on a synthetic folder; a second call (all units resumed) gives byte-identical result tables', m1 == m2 and set(need) <= set(E11.columns) and set(E11.stratum) == {'across_locus', 'within_locus'}
      and set(E11.evidence_status) <= set(ES.STATUS) and not secs and 'already saved' in log2 and 'order_groups_t' in set(RI.step) and int(TM.groups.iloc[0]) == len(E11)
      and abs(float(PW11.p_threshold.iloc[0]) - 0.05 * 2 / 3) < 1e-12 and set(V11.method_validation) <= set(ES.METHOD_VALIDATION),
      f'{len(E11)} groups ({", ".join(f"{k}: {v}" for k, v in E11.evidence_status.value_counts().items())}); quick control grid {len(PW11)} cells x 2 planted groups read at P <= {PW11.p_threshold.iloc[0]:.4f} '
      f'(BH: one more test in the strictest family); cells {dict(V11.method_validation.value_counts())}; first call {s1:.1f} s')

# ---- G12
S = planted('POS-group-shared-order', 12, 12, 0.0, 0); G7.group_test(S, 'warm'); ts = []
for k in range(3): t = time.process_time(); r = G7.group_test(S, f'g12|{k}'); ts.append(time.process_time() - t)      # CPU seconds of this process since 2026-11-29 night (the wall clock of a shared machine failed the limit at 1.1-1.3 s under load)
check('G12 speed: 12 structures x 12 components at 499 draws under 1 s', min(ts) < 1.0 and r['n_draws'] == 499, f'{min(ts):.2f} CPU s (best of 3; {max(ts):.2f} the slowest), {r["n_pairs"]} pairs x 499 replicates x 2 orientations, P {r["P"]:.2g} ({r["P_how"]})')

# ---- G13 (F8c item 6) called / tested in the validation of a planted cell
def _v(called, n, tested, pos_called=12): return C.validate_tested(pd.DataFrame([dict(control='POS-x', n_components=5, n_structures=6, noise=0.0, called=pos_called, n=12, n_tested=12)]),
                                                                    pd.DataFrame([dict(control='NEG-y', n_components=5, n_structures=6, noise=0.0, called=called, n=n, n_tested=tested)]), 'called', ('control', 'n_components', 'n_structures', 'noise'))
va, vb, vc, vd, ve = _v(0, 24, 24), _v(0, 24, 5), _v(1, 24, 14), _v(0, 24, 0), _v(0, 24, 24, pos_called=6)
old_c = ES.validate_frame(pd.DataFrame([dict(control='POS-x', called=12, n=12)]), pd.DataFrame([dict(control='NEG-y', called=1, n=24)]), 'called', ('control',))['validation']
PW13 = G7.control_power(Dc, 0.05); V13 = G7.control_validation(PW13); n13 = PW13[PW13.truth == 'NEG']
check('G13 NEG- cell read as called / TESTED: all tested and none called VALIDATED; too few tested PROVISIONAL; 1 call of 14 tested FAILS (1 of 24 planted passed before)',
      va['validation'] == 'VALIDATED' and vb['validation'] == 'PROVISIONAL' and len(vb['too_few']) == 1 and vc['validation'] == 'FAILED_VALIDATION' and old_c == 'VALIDATED' and vd['validation'] == 'PROVISIONAL' and ve['validation'] == 'FAILED_VALIDATION'
      and {'n_tested', 'rate_tested'} <= set(PW13.columns) and {'neg_tested', 'neg_cells_too_few_tested'} <= set(V13.columns) and int(V13.neg_tested.iloc[0]) == int(n13.n_tested.sum())
      and (V13.method_validation.iloc[0] != 'VALIDATED' or not (n13.n_tested < 0.5 * n13.n).any()),
      f'0/24 tested 24: {va["validation"]}; tested 5 of 24: {vb["validation"]}; 1 called, 14 of 24 tested (rate {1 / 14:.3f}; diluted {1 / 24:.3f} -> {old_c} before): {vc["validation"]}; none tested: {vd["validation"]}; '
      f'planted cell 6 x 5 of G09: NEG- tested {int(n13.n_tested.sum())} of {int(n13.n.sum())} planted, cells with too few tested {int((n13.n_tested < 0.5 * n13.n).sum())} -> {V13.method_validation.iloc[0]}')

# ---- G14 (F8c item 2) the tail P decides only in the named non-default mode, and then never above SUPPORTED_PROVISIONAL
S14 = [dict(s, scope='Syn') for s in planted('POS-group-shared-order', 10, 6, 0.0, 1)]; V14 = pd.DataFrame([dict(n_components=10, n_structures=6, method_validation='VALIDATED', weakest_pos_rate=1.0)])
R14 = G7.run_groups([('across_locus', 'g14', S14)], log=quiet); E14, _ = G7.evidence(R14, None, V14); sv14 = G7.TAIL_DECIDES
try: G7.TAIL_DECIDES = True; R14t = G7.run_groups([('across_locus', 'g14', S14)], log=quiet); E14t, _ = G7.evidence(R14t, None, V14)
finally: G7.TAIL_DECIDES = sv14
check('G14 tail P of a group: reported only by default (SUPPORTED on the empirical P); order_groups_tail_decides = true is labelled bh_q_tail_mode and at most SUPPORTED_PROVISIONAL',
      not G7.TAIL_DECIDES and E14.P_how.iloc[0].startswith('empirical') and E14.evidence_status.iloc[0] == 'SUPPORTED' and E14.decision_basis.iloc[0] == 'bh_q_fixed_rounds' and abs(E14.P.iloc[0] - 1 / 500) < 1e-12
      and E14t.P_how.iloc[0].startswith('exp_tail') and E14t.P.iloc[0] < 1 / 500 and E14t.evidence_status.iloc[0] == 'SUPPORTED_PROVISIONAL' and E14t.decision_basis.iloc[0] == 'bh_q_tail_mode' and 'NON-DEFAULT mode' in E14t.status_reason.iloc[0],
      f'default: P {E14.P.iloc[0]:.3g} ({E14.P_how.iloc[0][:44]}) -> {E14.evidence_status.iloc[0]}; tail mode: P {E14t.P.iloc[0]:.3g} ({E14t.P_how.iloc[0]}) -> {E14t.evidence_status.iloc[0]} ({E14t.decision_basis.iloc[0]})')

if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
bad = [n for n, ok in RES if not ok]
print(f'\n{len(RES) - len(bad)}/{len(RES)} passed in {time.time() - T0:.0f} s' + (' | FAILED: ' + '; '.join(bad) if bad else ''))
sys.exit(1 if bad else 0)
