#!/usr/bin/env python3
"""tests/test_rec_tokens.py (SatChain v5.0; split from tests/test_rec_v50.py on 2026-11-29 night: one file per stage, each under 5 minutes).
Stage rec_tokens (rec03): T03 q names, T04 Monte-Carlo floor and continuation rule (tail499 schedule), T05 seeds, T09 alignment = mp02, T10 planted pairs,
T14 progressive saving (both schedules), T15 token level (RC1), T17 batch kernel = sequential reference (RC9), T18 token cap, budget, phases, cross-genome (RC3, RC4), T19 exact enumeration (RC5).
The sequential_ci schedule has its own file: tests/test_rec_seq.py.
Synthetic input only; tables go to a temporary folder (removed at the end; --keep leaves it).
usage: python -B -P -X utf8 tests/test_rec_tokens.py [--keep]"""
import os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_rec_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_REC_OUT'] = TMP; os.environ['SATCHAIN_GATE_LOGDIR'] = TMP + '/logs'
import numpy as np, pandas as pd
import rec_common as C, rec01_profile as P1, rec02_controls as C2, rec03_tokens as T3, rec04_sequence as S4, rec05_assemble as A5
import mp01_recurrence as R1, mp02_token_indices as T, mp04_sequence_indices as M4, mp05_profile_calls_controls as C5, evidence_status as ES
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []


def check(name, ok, text=''):
    text = f'[{time.time() - T0:.0f}s] ' + text
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


rng = np.random.default_rng(11)
bg = C2.bg_iid(20000, rng)
arr = C2.put(bg, C2.array_of(C2.monomer(60, rng), 6000, 0.10, rng), 5000)

# ---- T03
df = pd.DataFrame(dict(scope=['Gar'] * 4, FCS_w_PN_P=[0.01, 0.5, 0.02, 0.9], ROI_g_CN_P=[0.01, 0.01, 0.6, np.nan]))
df = T3.finish_table(df)
check('T03 q column names', C.qname('FCS_w_PN_P') == 'FCS_w_PN_q' and 'FCS_w_PN_P'.replace('_P', '_q') == 'FCS_w_qN_q' and {'FCS_w_PN_q', 'ROI_g_CN_q'} <= set(df.columns) and pd.isna(df.ROI_g_CN_q[3]),
      f'columns {sorted(c for c in df.columns if c.endswith("_q"))}')

# ---- T04
s = C.SeqP(0.5)
for _ in range(99): s.add(0.1)
P = np.r_[np.full(5, 0.01), np.full(995, 0.6)]; res = np.r_[np.zeros(5, bool), np.ones(995, bool)]; nd = np.full(1000, 99)
nm = C.needs_more(P, res, nd, 999)
P2 = np.r_[np.full(600, 0.01), np.full(400, 0.6)]; nm2 = C.needs_more(P2, np.r_[np.zeros(600, bool), np.ones(400, bool)], nd, 999)
fut = C.needs_more(P, res, nd, 999, final_floor=0.004)          # 5 of 1000 could reach 0.004 at their cap: q = 0.004 x 1000 / 5 = 0.8 -> more draws are futile
check('T04 Monte-Carlo floor and adaptive rule', abs(s.p - 0.01) < 1e-12 and not s.resolved and nm[:5].all() and not nm[5:].any() and not nm2.any() and not C.needs_more(P, res, np.full(1000, 999), 999).any()
      and not fut.any() and abs(C.p_threshold_new_test(P) - 0.05 / 1001) < 1e-12 and abs(C.p_threshold_new_test(P2) - 0.05 * 601 / 1001) < 1e-12,
      f'P floor of 99 draws {s.p}; 5 of 1000 at the floor (BH q = {C.bh(P)[0]:.2f}) -> more draws for {int(nm.sum())}; 600 of 1000 at the floor (rejected) -> {int(nm2.sum())}')

# ---- T05
pool = (['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h'], np.full(8, 1 / 8))
PA, PB = T3.planted_pair('POS-order-same-spacing', 12, 0.3, pool, C.rng_for('t05'))
o_ok, c_ok, _ = T3.applicability(PA, PB); obs = T3.pair_indices(PA, PB)
s1 = T3.advance(PA, PB, T3.new_state(obs, o_ok, c_ok), ('x', 'y'), 0, 60, pool)
_ = T3.advance(PB, PA, T3.new_state(T3.pair_indices(PB, PA), True, True), ('q', 'r'), 0, 30, pool)
s2 = T3.advance(PA, PB, T3.new_state(obs, o_ok, c_ok), ('x', 'y'), 0, 60, pool)
check('T05 deterministic seeds', C.seed_for('a', 1) == C.seed_for('a', 1) and C.seed_for('a', 1) != C.seed_for('a', 2) and s1 == s2 and C.rng_for('k').random() == C.rng_for('k').random(),
      f'seed_for("a", 1) = {C.seed_for("a", 1)}; the same pair gives the same null counts after other work')

# ---- T09
bad = 0; n = 0; r9 = np.random.default_rng(5); big = 0
for trial in range(60):
    na, nb = (int(r9.integers(3, 15)), int(r9.integers(3, 15))) if trial < 30 else (int(r9.integers(20, 160)), int(r9.integers(80, 160)))
    A = T.prep(T3._tok_list([f'L{int(v)}' for v in r9.integers(0, 6, na)], r9.choice([1, -1], na), r9.integers(20, 3000, na)))
    B = T.prep(T3._tok_list([f'L{int(v)}' for v in r9.integers(0, 6, nb)], r9.choice([1, -1], nb), r9.integers(20, 3000, nb)))
    big += len(B['labs']) >= T3.FAST_MIN_ROW
    for Q in (B, T.revflip(B)):
        r1 = T.align(A, Q); r2 = T3.align_fast(A, Q); n += 1
        bad += not (r1[0] == r2[0] and r1[1] == r2[1] and tuple(r1[2]) == tuple(r2[2]) and r1[3] == r2[3])
    p1_, p2_ = T.pair_indices(A, B), T3.pair_indices(A, B)
    bad += any(not (p1_[k] == p2_[k] or (isinstance(p1_[k], float) and np.isnan(p1_[k]) and np.isnan(p2_[k]))) for k in p1_)
    p3_ = T3.null_indices(A, B)                       # the score-only path of the null draws
    bad += any(not (p1_[k] == p3_[k] or (isinstance(p1_[k], float) and np.isnan(p1_[k]) and np.isnan(p3_[k]))) for k in ('ROI_g', 'ROI_l', 'ASI', 'DSI', 'OSI'))
check('T09 align_fast, align_score (null draws) = mp02.align', bad == 0 and big >= 25, f'{n} alignments ({big} locus pairs on the numpy path) + {n // 2} null-path comparisons, differences {bad}')

# ---- T10
T3._init({}, {'ctl': pool})
r_ord = T3._ctl_job(('POS-order-same-spacing', 12, 0.0, 1, 99)); r_cmp = T3._ctl_job(('POS-composition-only', 12, 0.0, 1, 99))
check('T10 token nulls on planted pairs', r_ord.get('ROI_g_CN_P', 1) <= 0.05 and r_ord.get('FCS_w_PN_P', 1) <= 0.05 and r_cmp.get('FCS_w_PN_P', 1) <= 0.05 and r_cmp.get('ROI_g_CN_P', 0) > 0.05 and 'ROI_g_CN_n_draws' in r_ord,
      f'POS- order: ROI_g P {r_ord.get("ROI_g_CN_P"):.3f}, FCS_w P {r_ord.get("FCS_w_PN_P"):.3f}; POS- composition only: FCS_w P {r_cmp.get("FCS_w_PN_P"):.3f}, ROI_g P {r_cmp.get("ROI_g_CN_P"):.3f} ({int(r_cmp.get("ROI_g_CN_n_draws"))} draws: stopped early)')

# ---- T14 progressive saving (added 2026-11-27): a run stopped after k saved units and resumed gives byte-identical tables
import checkpoint as CK
class _Stop(Exception): pass
class _DyingCheckpoint(CK.Checkpoint):
    """a checkpoint whose process 'dies' right after its k-th save of this call (the line is written, then the run stops)"""
    def __init__(self, *a, die_after=None, **k): super().__init__(*a, quiet=True, **k); self.die_after = die_after
    def save(self, key, value):
        super().save(key, value)
        if self.die_after is not None and self.new >= self.die_after: self._fh.close(); self._fh = None; raise _Stop()
def _bytes(df): return df.to_csv(sep='\t', index=False).encode()
def resumed(name, fn, die_after):
    """fn(cp) -> table. Uninterrupted run, then a run that dies after die_after units and a resume; returns (identical, units at death, units resumed)"""
    d = os.path.join(TMP, 'cp_' + name); ref = _bytes(fn(CK.Checkpoint(d + '_ref', name, dict(t=1), quiet=True)))
    try: fn(_DyingCheckpoint(d, name, dict(t=1), die_after=die_after)); return False, -1, -1
    except _Stop: pass
    c2 = CK.Checkpoint(d, name, dict(t=1), quiet=True); n0 = len(c2); out = _bytes(fn(c2))
    return out == ref, n0, c2.new
# tokens: 6 pairs = 6 work groups in round 1 (rounds 99 / 999); the run dies after 4 saved groups, i.e. INSIDE a round
tok14 = {f'L{i}': T3._tok_list(list(s), [1] * len(s), [300] * len(s)) for i, s in enumerate(('abcabcabcabc', 'abcabcabcabd', 'efgefgh', 'hgfe'))}
loc14 = pd.DataFrame(dict(locus_id=list(tok14), species='Syn', arch_class='?')).set_index('locus_id')
ok_t, n_t, r_t = resumed('tokens', lambda cp: T3.between(tok14, loc14, list(tok14), rounds=(99, 999), log=lambda *x: None, cp=cp)[0], 4)
ok_q, n_q, r_q = resumed('tokens_seq', lambda cp: T3.between(tok14, loc14, list(tok14), log=lambda *x: None, cp=cp)[0], 4)      # the sequential_ci schedule (default)
check('T14 progressive saving, tokens: stopped and resumed = uninterrupted (byte-identical tables), both schedules', ok_t and n_t == 4 and ok_q and n_q == 4,
      f'rounds 99 / 999: stopped after {n_t} of 6 work groups, {r_t} drawn after the resume: {ok_t}; sequential_ci: stopped after {n_q}, {r_q} after: {ok_q}')
O, timing = T3.between(tok14, loc14, list(tok14), check_fast=True, log=lambda *x: None)

# ---- T15 (RC1) coarse / fine: one interval is never two consecutive tokens
F15 = pd.DataFrame([dict(genome='Syn', locus_id='L1', level='coarse', kind='RUN_SAT', start0=0, end=1000, bp=1000, label='SAT', sublabel='famA', strand='+'),
                    dict(genome='Syn', locus_id='L1', level='coarse', kind='INT', start0=1000, end=2000, bp=1000, label='INT_te', sublabel=None, strand='+'),
                    dict(genome='Syn', locus_id='L1', level='fine', kind='TE', start0=1100, end=1900, bp=800, label='Gypsy', sublabel=None, strand='-'),
                    dict(genome='Syn', locus_id='L1', level='fine', kind='GAP', start0=1950, end=1960, bp=10, label='GAP', sublabel=None, strand='.'),
                    dict(genome='Syn', locus_id='L1', level='coarse', kind='RUN_SAT', start0=2000, end=3000, bp=1000, label='SAT', sublabel='famA', strand='+')])
tc15, ch15 = T3.build_tokens('coarse', features=F15, with_children=True); ta15 = T3.build_tokens('all', features=F15); tf15 = T3.build_tokens('fine', features=F15)
check('T15 RC1 token level: POS- coarse stream has no nested child as a neighbour; NEG- the flat stream of 2026-11-26 has',
      [t[0] for t in tc15['L1']] == ['famA', 'INT_te', 'famA'] and [c[0] for c in ch15['L1']] == [1, 1] and [c[1] for c in ch15['L1']] == ['TE', 'GAP']
      and [t[0] for t in ta15['L1']] == ['famA', 'INT_te', 'Gypsy', 'GAP', 'famA'] and [t[0] for t in tf15['L1']] == ['Gypsy', 'GAP'],
      f'coarse {[t[0] for t in tc15["L1"]]} with children (parent token, kind) {[(c[0], c[1]) for c in ch15["L1"]]}; level all {[t[0] for t in ta15["L1"]]}')

# ---- T17 (RC9) batched null draws = the sequential reference; PN label draws = Generator.choice; mp02 check on / off; SN only on request
import copy, mp03_token_nulls as N3
sv_exact = T3.EXACT_ON; T3.EXACT_ON = False; bad17 = 0; n17 = 0; r17 = np.random.default_rng(17); labs17 = [f'F{i:02d}' for i in range(30)]; p17 = 1 / np.arange(1, 31); pool17 = (labs17, p17 / p17.sum())
for trial in range(12):
    kind = ['NEG-unrelated-pair', 'POS-order-same-spacing', 'POS-composition-only', 'POS-order-new-spacing-and-strand', 'POS-shared-block', 'POS-order-missing-components'][trial % 6]
    PA, PB = T3.planted_pair(kind, [6, 14, 40, 90][trial % 4], 0.2, pool17, C.rng_for('t17', trial))
    if trial % 5 == 0: PB = T.prep(T3._tok_list([labs17[int(v)] for v in r17.integers(0, 6, 70)], r17.choice([1, -1, 0], 70), r17.integers(20, 3000, 70)))
    ob = T3.pair_indices(PA, PB); o_ok, c_ok, _ = T3.applicability(PA, PB)
    if not (o_ok or c_ok): continue
    s1 = T3.new_state(ob, o_ok, c_ok); s2 = copy.deepcopy(s1)
    for ri, cap in enumerate((99, 499)):
        need = None if ri == 0 else {k for k, v in s1.items() if not k.startswith('_') and v[1] < C.H_STOP}
        if ri and (not need or trial % 4 == 3): break
        s1 = T3.advance(PA, PB, s1, ('t17', trial), ri, cap, pool17, need, modes=('CN', 'SN', 'PN')); s2 = T3.advance_batch(PA, PB, s2, ('t17', trial), ri, cap, pool17, need, modes=('CN', 'SN', 'PN'))
    n17 += 1; bad17 += s1 != s2
T3.EXACT_ON = sv_exact
ra, rb = C.rng_for('t17pn'), C.rng_for('t17pn'); fc = T3._Fcs(PA, PB, pool17); vb = fc.draws(rb, 50); badpn = sum(T.fcs(PA, N3.shuffled(PB, ra, 'PN', pool17)) != vb[k] for k in range(50))
sncols = [c for c in O.columns if '_SN_' in c]
check('T17 RC9 batch kernel = sequential reference (states identical); mp02 check as a switch; SN null only on request',
      bad17 == 0 and n17 >= 9 and badpn == 0 and timing['fast_vs_mp02_mismatch'] == 0 and timing['fast_vs_mp02_checked'] and not sncols and timing['null_models'] == 'CN,PN',
      f'{n17} planted pairs (6-90 components, CN + SN + PN, up to 499 draws): states that differ {bad17}; 50 PN draws that differ from Generator.choice {badpn}; folder run: mp02 mismatch {timing["fast_vs_mp02_mismatch"]} with the check on, SN columns {len(sncols)}')

# ---- T18 (RC3, RC4, token cap) truncation flag, wall-time budget, coverage phases, cross-genome scope and its planted pairs
tk18, lc18 = T3.synthetic_tokens(4, 18, sizes=(5, 9, 640, 12)); big18 = [l for l, t in tk18.items() if len(t) > T.CAP]
O18, tm18 = T3.between(tk18, lc18, list(tk18), log=lambda *x: None)
O18c, tm18c = T3.between(tk18, lc18, list(tk18), log=lambda *x: None, max_seconds=1e-9)
E18c = A5.pair_evidence(O18c.assign(scope='Syn'), None, None, None, None, None)
M18 = T3.manifest(lc18.assign(chrom='syn', start0=0, end=lc18.span_bp), list(tk18), tk18); CV18 = T3.coverage(O18, M18)
# two genomes: Y1 carries the order of X1 under other local names; the crosswalk joins them; Y2 is unrelated
ordr = list('abcdefghabcd'); tx = {'X1': T3._tok_list(['x' + c for c in ordr], [1] * 12, [300 + 10 * i for i in range(12)]), 'X2': T3._tok_list(['x' + c for c in 'hgfedcbahgfe'], [1] * 12, [200] * 12),
                              'Y1': T3._tok_list(['y' + c for c in ordr], [1] * 12, [310 + 9 * i for i in range(12)]), 'Y2': T3._tok_list(['y' + c for c in 'pqrspqrspqrs'], [1] * 12, [250] * 12)}
lx = pd.DataFrame(dict(locus_id=list(tx), species=['X', 'X', 'Y', 'Y'], arch_class='?')).set_index('locus_id'); cw = {**{'x' + c: 'J' + c for c in 'abcdefgh'}, **{'y' + c: 'J' + c for c in 'abcdefgh'}}
Ox, _ = T3.between(tx, lx, list(tx), log=lambda *x: None, cross=[('X', 'Y')], label_map=cw); On, _ = T3.between(tx, lx, list(tx), log=lambda *x: None, cross=[('X', 'Y')], label_map=None)
xr = Ox[Ox.scope == 'X+Y'].set_index(['A', 'B'])
Dx = T3.controls(pool17, n_cell=4, cap=C.ROUNDS[-1], sizes=(12,), cross=True, log=lambda *x: None); PWx = T3.control_power(Dx, {}).set_index(['control', 'noise', 'index'])
Ex = A5.pair_evidence(Ox, None, None, None, None, None, T3.control_power(Dx, {}), T3.control_validation(T3.control_power(Dx, {})))
check('T18 token cap flagged; wall-time budget -> censored, never an absence; RC4 phases A / B / C tracked; cross-genome scope with crosswalk and its own planted pairs',
      len(big18) == 1 and tm18['loci_truncated'] == 1 and set(O18[O18.tokens_truncated].A) | set(O18[O18.tokens_truncated].B) >= set(big18) and int(O18.tokens_truncated.sum()) == 3 and O18.nA_total.max() >= 600 >= O18.nA.max()
      and int(O18c.budget_censored.sum()) >= 5 and tm18c['pairs_budget_censored'] == int(O18c.budget_censored.sum()) and set(E18c[E18c.status_reason.str.contains('budget')].evidence_status) == {'NOT_TESTED'}
      and len(E18c[E18c.status_reason.str.contains('budget')]) == 6 * int(O18c.budget_censored.sum()) and not E18c.evidence_status.eq('NOT_DETECTED_WITH_VALIDATED_POWER').any()
      and ''.join(sorted(set(x[0] for x in CV18.phase))) == 'ABC' and set(CV18[CV18.phase.str[0].isin(['B', 'C'])].state) == {'PENDING'} and (M18.phase == 'A').all()
      and len(xr) == 4 and 'X+Y' not in set(On.scope) and xr.loc[('X1', 'Y1'), 'ROI_g'] > 0.9 and xr.loc[('X1', 'Y1'), 'ROI_g_CN_P'] <= 0.01 and not bool(xr.loc[('X1', 'Y2'), 'order_indices_tested'])
      and PWx.loc[('POS-cross-order', 0.0, 'ROI_g'), 'called'] >= 3 and PWx.loc[('NEG-cross-no-crosswalk', 0.0, 'ROI_g'), 'called'] == 0 and PWx.loc[('NEG-cross-unrelated', 0.0, 'ROI_g'), 'called'] <= 1
      and set(Ex[Ex.scope == 'X+Y'].phase) == {'C'} and set(Ex[Ex.scope == 'X'].method_validation) == {'PROVISIONAL'},
      f'{len(big18)} locus of {len(tk18[big18[0]])} components cut to {T.CAP}: {int(O18.tokens_truncated.sum())} pairs flagged; budget 0 s: {int(O18c.budget_censored.sum())} of 6 pairs censored, their statuses {sorted(set(E18c[E18c.status_reason.str.contains("budget")].evidence_status))} (a pair already running when the budget ends is finished); '
      f'coverage phases {[(x[0], s_) for x, s_ in zip(CV18.phase, CV18.state)]}; cross scope X+Y: {len(xr)} pairs, planted X1-Y1 ROI_g {xr.loc[("X1", "Y1"), "ROI_g"]:.2f} P {xr.loc[("X1", "Y1"), "ROI_g_CN_P"]:.3g}; '
      f'cross planted pairs (12 components, P <= 0.05) ROI_g called: POS- {PWx.loc[("POS-cross-order", 0.0, "ROI_g"), "called"]}/4, POS- 30 % labels unmapped {PWx.loc[("POS-cross-order", 0.3, "ROI_g"), "called"]}/4, '
      f'NEG- unrelated {PWx.loc[("NEG-cross-unrelated", 0.0, "ROI_g"), "called"]}/4, NEG- no crosswalk {PWx.loc[("NEG-cross-no-crosswalk", 0.0, "ROI_g"), "called"]}/4')

# ---- T19 (RC5) exact enumeration for short structures: P = share of orders, floor written; validation per size cell
PA5, PB5 = T3.planted_pair('POS-order-same-spacing', 5, 0.0, pool17, C.rng_for('t19')); ob5 = T3.pair_indices(PA5, PB5)
r5 = T3.state_row(T3.advance_batch(PA5, PB5, T3.new_state(ob5, True, True, ('CN',)), ('t19',), 0, 99, pool17, modes=('CN',)))
T3.EXACT_ON = False; m5c = T3.state_row(T3.advance_batch(PA5, PB5, T3.new_state(ob5, True, True, ('CN',)), ('t19',), 0, 99, pool17, modes=('CN',))); T3.EXACT_ON = sv_exact
D19 = T3.controls(pool17, n_cell=3, cap=C.ROUNDS[-1], sizes=(4, 12), log=lambda *x: None); PW19 = T3.control_power(D19, {}); V19 = T3.control_validation(PW19)
neg19 = PW19[(PW19.truth == 'NEG') & (PW19.n_tested > 0)]; un19 = PW19[(PW19.truth == 'NEG') & (PW19.n_tested < PW19.n)]
check('T19 RC5 short structures: exact enumeration (P floor 1 / n!), Monte-Carlo kept as a switch, one validation per index and size cell',
      r5['ROI_g_CN_Phow'] == 'exact(n_orders=120)' and abs(r5['ROI_g_CN_Pfloor'] - 1 / 120) < 1e-12 and r5['ROI_g_CN_n_draws'] == 120 and r5['ROI_g_CN_P'] >= 1 / 120 - 1e-12 and m5c['ROI_g_CN_Phow'].startswith('empirical')
      and set(V19.n_components) == {4, 12} and len(V19) == 12 and T3.size_cell(5) == 5 and T3.size_cell(2) is None and T3.size_cell(1000) is None
      and {'n_tested', 'rate_tested'} <= set(PW19.columns) and {'neg_tested', 'neg_cells_too_few_tested'} <= set(V19.columns) and np.allclose(neg19.rate_tested, (neg19.called / neg19.n_tested).round(3))
      and (PW19.n_tested <= PW19.n).all() and int(V19.neg_tested.sum()) <= int(V19.neg_n.sum()),
      f'5 components: exact P {r5["ROI_g_CN_P"]:.4f} over 120 orders (floor {r5["ROI_g_CN_Pfloor"]:.4f}); Monte-Carlo P {m5c["ROI_g_CN_P"]:.4f} ({m5c["ROI_g_CN_n_draws"]} draws); validation rows {len(V19)} = 6 indices x 2 sizes: '
      + ', '.join(f'{r.index} n={r.n_components} {r.method_validation}' for r in V19[V19['index'] == 'ROI_g'].itertuples())
      + f'; F8c NEG- cells read as called / tested: {len(un19)} of {int((PW19.truth == "NEG").sum())} NEG- cells hold untested planted pairs (tested {int(V19.neg_tested.sum())} of {int(V19.neg_n.sum())} planted)')

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} tests passed, {nf} failed, {time.time() - T0:.0f}s; temporary folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nf else 0)
