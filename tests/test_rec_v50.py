#!/usr/bin/env python3
"""tests/test_rec_v50.py (SatChain v5.0, 2026-11-26): synthetic tests of the repaired recurrence analysis (rec_*.py, gates_rec.py).
No genome and no run tree: sequences and token loci are generated; tables are written to a temporary folder (removed at the end; --keep
leaves it).  Under two minutes.

  T01 window statistic: rec_common.window_identity = mp01.window_scores (excess to 1e-9, best lag) on a sequence with an array and N
  T02 k-mers: kmer_codes_fast = mp01.kmer_codes; anchors_v2 = mp01.anchors (same pairs, same order)
  T03 q column names: FCS_w_PN_P -> FCS_w_PN_q (the mp03 replace gives FCS_w_qN_q); finish_table writes them
  T04 Monte-Carlo: P floor of 99 draws; needs_more = at the floor, not rejected, not resolved, below the cap
  T05 seeds: stable values; a pair's null draws do not depend on the order of the calls
  T06 LOCAL: POS- planted array called, NEG- unplanted not; the v1 pool rule cannot call it (a pool with periodic Markov copies)
  T07 GLOBAL is a test: whole-sequence array above GLOBAL_MIN, local array and two-period sequence below
  T08 DISPERSED: NEG- tandem only (short and >= 1 kb unit) gives no dispersed block while general recurrence is > 0; POS- separated copies
      and POS- composite give blocks
  T09 token alignment: align_fast = mp02.align (score, best run, end, aligned pairs) on random loci, small and large
  T10 token nulls: POS- shared order passes ROI_g, POS- composition only passes FCS and not ROI_g; rows carry <stat>_<null>_P
  T11 sequence indices: prepared path = mp04.pair_blocks; BSI = 0 gives P = 1 without a draw; POS- shared block passes
  T12 evidence statuses and gate grec on a small synthetic folder: PASS; then FAIL on three damaged copies (absence without power,
      a promoted row that is not SUPPORTED, a token table that changed after the run)
  T13 strand-aware reading (2026-11-27): inverted statistic = brute force; head-to-head array inverted, direct array and (AT)n not
  T14 progressive saving (2026-11-27): token nulls stopped INSIDE round 2, sequence pairs and planted profile cases stopped after one
      saved unit, then resumed: byte-identical tables to an uninterrupted run
usage: python -B -P -X utf8 tests/test_rec_v50.py [--keep]"""
import os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_rec_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_REC_OUT'] = TMP; os.environ['SATCHAIN_GATE_LOGDIR'] = TMP + '/logs'
import numpy as np, pandas as pd
import rec_common as C, rec01_profile as P1, rec02_controls as C2, rec03_tokens as T3, rec04_sequence as S4, rec05_assemble as A5
import mp01_recurrence as R1, mp02_token_indices as T, mp04_sequence_indices as M4, mp05_profile_calls_controls as C5, evidence_status as ES
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


rng = np.random.default_rng(11)
bg = C2.bg_iid(20000, rng)
arr = C2.put(bg, C2.array_of(C2.monomer(60, rng), 6000, 0.10, rng), 5000)

# ---- T01
x = arr.copy(); x[300:330] = 4; x[12000:12700] = 4
st, ws = R1.window_scores(x); wi = C.window_identity(x)
d = np.nanmax(np.abs(ws[:, 3] - wi['excess'])); nanok = np.array_equal(np.isnan(ws[:, 3]), np.isnan(wi['excess']))
lagdiff = int((ws[:, 1][~np.isnan(ws[:, 1])] != wi['lag'][~np.isnan(ws[:, 1])]).sum())
check('T01 window_identity = mp01.window_scores', d < 1e-9 and nanok and lagdiff <= 1, f'max excess difference {d:.1e}; windows with another best lag (ties) {lagdiff}; same missing windows {nanok}')

# ---- T02
a = R1.kmer_codes(x); b = C.kmer_codes_fast(x)
an1 = R1.anchors(arr); an2 = P1.anchors_v2(arr)
check('T02 k-mers and anchors = mp01', all(np.array_equal(u, v) for u, v in zip(a, b)) and all(np.array_equal(u, v) for u, v in zip(an1, an2[:3])), f'{len(a[0])} k-mers, {len(an1[0])} anchor pairs')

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

# ---- T06
r_pos, iv, _ = P1.analyse(arr, 't06pos', n_max=39, markov=False, dispersed=False)
r_neg, _, _ = P1.analyse(bg, 't06neg', n_max=39, markov=False, dispersed=False)
p1, *_ = R1.profile(arr, 0.097)
vpool = pd.DataFrame(dict(species='Mac', span_bp=20000, local_cov=np.r_[np.full(40, 0.99), np.full(60, 0.05)]))     # a v1-like pool: 4 in 10 Markov copies periodic
pv1 = C5.pool_p(p1['local_cov'], len(arr), 'Mac', vpool, 'local_cov')
check('T06 LOCAL: planted array called, unplanted not; v1 pool rule misses it',
      r_pos['local_longest_P'] <= 0.05 and r_pos['longest_periodic_bp'] >= 5000 and not (r_neg['local_longest_P'] <= 0.05 and r_neg['longest_periodic_bp'] >= P1.LOCAL_MIN_BP) and pv1 > 0.05 and r_pos['period_modal'] in (60, 120),
      f'POS- longest periodic subregion {r_pos["longest_periodic_bp"]} bp, P {r_pos["local_longest_P"]:.3f}, period {r_pos["period_modal"]}; NEG- {r_neg["longest_periodic_bp"]} bp, P {r_neg["local_longest_P"]:.3f}; v1 pool P of the POS- {pv1:.2f}')

# ---- T07
g_all, _, _ = P1.analyse(C2.make('POS-global-array', bg, C.rng_for('t07a'), period=60, d=0.10), 't07a', n_max=39, markov=False, dispersed=False)
g_two, _, _ = P1.analyse(C2.make('NEG-global-two-periods', bg, C.rng_for('t07b'), period=60, d=0.10), 't07b', n_max=39, markov=False, dispersed=False)
check('T07 GLOBAL is a test on the sequence', g_all['global_same_period_share'] >= P1.GLOBAL_MIN and g_all['global_P'] <= 0.05 and r_pos['global_same_period_share'] < P1.GLOBAL_MIN and g_two['global_same_period_share'] < P1.GLOBAL_MIN,
      f'same-period share: whole-sequence array {g_all["global_same_period_share"]:.2f}, local array {r_pos["global_same_period_share"]:.2f}, two periods {g_two["global_same_period_share"]:.2f}; threshold {P1.GLOBAL_MIN}')

# ---- T08
bg40 = C2.bg_iid(40000, rng)
d_tan, _, _ = P1.dispersed_stats(C2.make('POS-local-array', bg40, C.rng_for('t08a'), period=150, array_bp=6000, d=0.05))
d_long, _, _ = P1.dispersed_stats(C2.make('NEG-dispersed-tandem-long-unit', bg40, C.rng_for('t08b'), period=1500, array_bp=9000, d=0.05))
d_sep, _, bl = P1.dispersed_stats(C2.make('POS-dispersed-separated-copies', bg40, C.rng_for('t08c'), seg_bp=1500, d=0.05))
d_cmp, _, _ = P1.dispersed_stats(C2.make('POS-dispersed-composite', bg40, C.rng_for('t08d'), d=0.05))
t_sep, _ = P1.dispersed_test(C2.make('POS-dispersed-separated-copies', bg40, C.rng_for('t08c'), seg_bp=1500, d=0.05), 't08c', n_max=19)
check('T08 DISPERSED is not general recurrence',
      d_tan['general_recurrence_cov'] > 0 and d_tan['dispersed_n_blocks_v2'] == 0 and d_long['general_recurrence_cov'] > 0 and d_long['dispersed_n_blocks_v2'] == 0 and d_long['tandem_long_unit_cov'] > 0
      and d_sep['dispersed_n_blocks_v2'] >= 1 and d_cmp['dispersed_n_blocks_v2'] >= 1 and t_sep['dispersed_P'] <= 0.05,
      f'NEG- tandem 150 bp: general {d_tan["general_recurrence_cov"]:.3f}, dispersed blocks {d_tan["dispersed_n_blocks_v2"]}; NEG- tandem 1.5 kb: general {d_long["general_recurrence_cov"]:.3f}, tandem long unit {d_long["tandem_long_unit_cov"]:.3f}, '
      f'dispersed blocks {d_long["dispersed_n_blocks_v2"]}; POS- separated copies: {d_sep["dispersed_n_blocks_v2"]} blocks, P {t_sep["dispersed_P"]:.2f}; POS- composite: {d_cmp["dispersed_n_blocks_v2"]} blocks')

# ---- T13 strand-aware reading (added 2026-11-27)
def brute_inv(X):
    best = -1.0
    for s_ in range(C.INV_LO, C.INV_HI + 1):
        ii = np.arange(max(0, s_ - 599), min(599, s_) + 1); jj = s_ - ii; ok = (ii != jj) & (X[ii] < 4) & (X[jj] < 4)
        best = max(best, float(((X[ii] + X[jj] == 3) & ok).sum()) / max(1, int(ok.sum())))
    pp = np.array([(X == b_).sum() for b_ in range(4)]) / max(1, (X < 4).sum())
    return best - 2 * (pp[0] * pp[3] + pp[1] * pp[2])
h2h = C2.make('POS-inverted-tandem', bg, C.rng_for('t13a'), period=250, array_bp=6000, d=0.10); xn = h2h.copy(); xn[900:930] = 4
wn_ = C.window_identity(xn); wsel = [2, int(np.nanargmax(wn_['inv_excess']))]
dmax = max(abs(brute_inv(xn[wn_['starts'][w_]:wn_['starts'][w_] + 600]) - wn_['inv_excess'][w_]) for w_ in wsel)
s_h2h, _, _ = P1.analyse(h2h, 't13a', n_max=99, markov=False, dispersed=False)        # 99 draws: P = 0.01, so that BH over the five test sequences can reject
s_dir, _, _ = P1.analyse(C2.make('POS-local-array', bg, C.rng_for('t13b'), period=30, array_bp=6000, d=0.10), 't13b', n_max=99, markov=False, dispersed=False)
s_at, _, _ = P1.analyse(C2.put(bg, np.tile(np.array([0, 3], np.int8), 3000), 5000), 't13c', n_max=99, markov=False, dispersed=False)      # (AT)n: its own reverse complement
s_h60, _, _ = P1.analyse(C2.make('POS-inverted-tandem', bg, C.rng_for('t13d'), period=60, array_bp=6000, d=0.05), 't13d', n_max=99, markov=False, dispersed=False)
T13 = P1.add_calls(pd.DataFrame([dict(s_h2h, species='x', locus_id='h2h250'), dict(s_dir, species='x', locus_id='dir30'), dict(s_at, species='x', locus_id='AT'), dict(s_h60, species='x', locus_id='h2h60'), dict(r_neg, species='x', locus_id='none')]).assign(
    dispersed_P=1.0, dispersed_n_blocks_v2=0)).set_index('locus_id')
check('T13 strand-aware: inverted statistic = brute force; head-to-head array is inverted; direct array and (AT)n are not',
      dmax < 1e-9 and T13.local_orientation.to_dict() == dict(h2h250='inverted', dir30='direct', AT='direct', h2h60='both', none='none') and bool(T13.loc['AT', 'selfrc_not_distinguishable'])
      and bool(T13.loc['h2h60', 'inverted_coincides_with_direct']) and not bool(T13.loc['dir30', 'selfrc_not_distinguishable']) and bool(T13.loc['AT', 'local_dinuc_only']) and not bool(T13.loc['dir30', 'local_dinuc_only'])
      and r_pos['local_longest_P'] == P1.analyse(arr, 't06pos', n_max=39, markov=False, dispersed=False, n_max_inv=99)[0]['local_longest_P'],
      f'max difference to brute force {dmax:.1e}; orientation {T13.local_orientation.to_dict()}; (AT)n not distinguishable {bool(T13.loc["AT", "selfrc_not_distinguishable"])}, dinucleotide only {bool(T13.loc["AT", "local_dinuc_only"])}; '
      f'arm unit 60 -> direct period {T13.loc["h2h60", "period_modal"]:.0f}, one structure {bool(T13.loc["h2h60", "inverted_coincides_with_direct"])}; v2 P unchanged by more strand draws')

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

# ---- T11
A_, B_ = S4.planted_seq_pair('POS-shared-block', 20000, 1500, 0.05, C.rng_for('t11'))
kA, kB = M4.sampled_kmers(A_, 4), M4.sampled_kmers(B_, 4)
b1 = M4.pair_blocks(*kA, *kB, 0, 0) or []; b2 = S4.pair_blocks_prepared(S4.prep_seq(A_), S4.prep_seq(B_))
U1, U2 = S4.planted_seq_pair('NEG-unrelated-sequences', 20000, 0, 0.0, C.rng_for('t11n'))
tm = {}; R = S4.run_pairs([('A', 'B'), ('U1', 'U2')], {'A': A_, 'B': B_, 'U1': U1, 'U2': U2}.get, rounds=(39,), timing=tm).set_index('A')
check('T11 sequence indices: prepared path = mp04, P = 1 without draws when BSI = 0', b1 == b2 and len(b1) >= 1 and R.loc['A', 'BSI_P'] <= 0.05 and R.loc['U1', 'BSI_P'] == 1.0 and R.loc['U1', 'n_draws'] == 0 and tm['n_null_copies'] == 39,
      f'{len(b1)} blocks identical; POS- shared block BSI {R.loc["A", "BSI"]:.3f} P {R.loc["A", "BSI_P"]:.3f}; NEG- unrelated BSI {R.loc["U1", "BSI"]} P {R.loc["U1", "BSI_P"]} with {int(R.loc["U1", "n_draws"])} draws; null copies made {tm["n_null_copies"]}')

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
# tokens: 6 pairs, rounds 99 / 999; the run dies in round 2 (6 round-1 units + 1 round-2 unit saved), i.e. INSIDE a round
tok14 = {f'L{i}': T3._tok_list(list(s), [1] * len(s), [300] * len(s)) for i, s in enumerate(('abcabcabcabc', 'abcabcabcabd', 'efgefgh', 'hgfe'))}
loc14 = pd.DataFrame(dict(locus_id=list(tok14), species='Syn', arch_class='?')).set_index('locus_id')
ok_t, n_t, r_t = resumed('tokens', lambda cp: T3.between(tok14, loc14, list(tok14), rounds=(99, 999), log=lambda *x: None, cp=cp)[0], 7)
# sequence: two candidate pairs, the run dies after the first saved pair
A14, B14 = S4.planted_seq_pair('POS-shared-block', 20000, 1500, 0.05, C.rng_for('t14s')); A15, B15 = S4.planted_seq_pair('POS-shared-tandem-family', 20000, 0, 0.05, C.rng_for('t14u'))
sq14 = {'A': A14, 'B': B14, 'C': A15, 'D': B15}
ok_s, n_s, r_s = resumed('sequence', lambda cp: S4.run_pairs([('A', 'B'), ('C', 'D')], sq14.get, rounds=(39,), log=lambda *x: None, cp=cp), 1)
# profile controls: three planted cases (no genome: iid backgrounds), the run dies after the first saved case
cells14 = [dict(kind='NEG-unplanted', span=20000, period=0, array_bp=0, d=0.0, seg_bp=0, n=1), dict(kind='POS-inverted-tandem', span=20000, period=60, array_bp=1500, d=0.10, seg_bp=0, n=2)]
ok_c, n_c, r_c = resumed('controls', lambda cp: C2.run(cells14, use_loci=False, log=lambda *x: None, cp=cp).drop(columns=['seconds_v2', 'seconds_v1', 'seconds_local', 'seconds_dispersed']), 1)   # timing columns: kept out of the table by rec02.main
check('T14 progressive saving: stopped and resumed = uninterrupted (byte-identical tables)', ok_t and ok_s and ok_c and n_t == 7 and n_s == 1 and n_c == 1,
      f'tokens (stopped inside round 2 after {n_t} units, {r_t} drawn after the resume) {ok_t}; sequence ({n_s} saved, {r_s} after) {ok_s}; profile controls ({n_c} saved, {r_c} after) {ok_c}')

# ---- T12: a small synthetic folder through rec05 + the gate
D = C.DATE
def W(df, name): C.write_tsv(df, os.path.join(TMP, name))
cells = [dict(kind='NEG-unplanted', span=20000, period=0, array_bp=0, d=0.0, seg_bp=0, n=2), dict(kind='POS-local-array', span=20000, period=60, array_bp=6000, d=0.10, seg_bp=0, n=2),
         dict(kind='POS-global-array', span=20000, period=60, array_bp=0, d=0.10, seg_bp=0, n=2), dict(kind='POS-dispersed-separated-copies', span=20000, period=0, array_bp=0, d=0.05, seg_bp=1500, n=2)]
C2._init(None, None); saved = C.ROUNDS
ctl = C2.call_controls(pd.DataFrame([C2._one((c, r)) for c in cells for r in range(c['n'])])); W(ctl, f'CONTROLS_RAW_rec_v2_{D}.tsv')
PW = C2.power_table(ctl); W(PW, f'CONTROLS_POWER_rec_v2_{D}.tsv'); V = C2.validation_table(PW); W(V, f'METHOD_VALIDATION_rec_profile_{D}.tsv')
# 'loci': four synthetic sequences analysed like loci
seqs = dict(L_array=arr, L_none=bg, L_global=C2.make('POS-global-array', bg, C.rng_for('t12g'), period=60, d=0.10), L_copies=C2.make('POS-dispersed-separated-copies', bg, C.rng_for('t12c'), seg_bp=1500, d=0.05))
rows = []
for nm, s in seqs.items():
    r, _, _ = P1.analyse(s, nm, n_max=99, markov=False); r.update(locus_id=nm, species='Syn', arch_class='?', dominant_family='', local_recurrence_v1=False, dispersed_recurrence_v1=False, global_periodicity_class_v1=False,
                                                                  local_markov2_P_descriptive=np.nan); rows.append(r)
Pf = P1.add_calls(pd.DataFrame(rows)); W(Pf, f'RECURRENCE_PROFILE_v2_{D}.tsv')
# token loci and pairs
tok = {'L_array': T3._tok_list(list('abcabcabcabc'), [1] * 12, [300] * 12), 'L_none': T3._tok_list(list('abcabcabcabd'), [1] * 12, [300] * 12), 'L_global': T3._tok_list(list('efgefgh'), [1] * 7, [500] * 7),
       'L_copies': T3._tok_list(list('hgfe'), [1] * 4, [100] * 4)}
pd.to_pickle(dict(tok=tok), os.path.join(TMP, 'TOKENS.pkl')); m5 = C.md5(os.path.join(TMP, 'TOKENS.pkl')); open(os.path.join(TMP, 'TOKENS_md5.txt'), 'w').write(m5 + '  TOKENS.pkl\n')
loci = pd.DataFrame(dict(locus_id=list(seqs), species='Syn', arch_class='?', dominant_family='', span_bp=20000)).set_index('locus_id')
O, timing = T3.between(tok, loci, list(seqs), rounds=(99, 999)); O['tokens_md5'] = m5; W(O, f'MSSP_BETWEEN_TOKENS_v2_Syn_{D}.tsv.gz'); W(pd.DataFrame([timing]), f'TIMING_tokens_{D}.tsv')
Dt = T3.controls(pool, n_cell=4, cap=99, sizes=(12,)); PWt = T3.control_power(Dt, {}); W(PWt, f'CONTROLS_POWER_tokens_{D}.tsv'); W(T3.control_validation(PWt), f'METHOD_VALIDATION_tokens_{D}.tsv')
# sequence pairs: every pair of the four 'loci' (stage 1 by hand: mp04.stage1 needs a FASTA)
import itertools
S1 = []
for a_, b_ in itertools.combinations(seqs, 2):
    sa = np.unique(M4.sampled_kmers(seqs[a_], 16)[0]); sb = np.unique(M4.sampled_kmers(seqs[b_], 16)[0]); sh = len(np.intersect1d(sa, sb))
    S1.append(dict(A=a_, B=b_, species='Syn', shared_sampled_kmers=sh, SSI_jaccard=sh / (len(sa) + len(sb) - sh), candidate=sh >= S4.CAND))
S1 = pd.DataFrame(S1); R2 = S4.run_pairs([(r.A, r.B) for r in S1[S1.candidate].itertuples()], seqs.get, rounds=(99,))
SQ = S1.merge(R2, on=['A', 'B'], how='left')
for pc in ('BSI_P', 'SSI_blk_P'): SQ[C.qname(pc)] = C.bh_by(SQ, pc, 'species')
W(SQ, f'MSSP_BETWEEN_SEQ_v2_Syn_{D}.tsv.gz')
Cs = S4.controls(n_cell=2, quick=True); PWs = S4.control_power(Cs); W(PWs, f'CONTROLS_POWER_seq_{D}.tsv'); W(S4.control_validation(PWs), f'METHOD_VALIDATION_seq_{D}.tsv')
os.environ['SATCHAIN_REC_LOCI'] = TMP + '/loci.tsv'; os.environ['SATCHAIN_REC_LOCI_FIX'] = ''
W(loci.reset_index().assign(chrom='syn', start0=0, end=20000), 'loci.tsv')
env = dict(os.environ)
def run(args): p = subprocess.run(PY + args, capture_output=True, text=True, encoding='utf-8', env=env); return p.returncode, p.stdout + p.stderr
rc5, o5 = run([os.path.join(CODE, 'rec05_assemble.py'), '--out', TMP])
EL = pd.read_csv(os.path.join(TMP, f'EVIDENCE_recurrence_per_locus_{D}.tsv'), sep='\t') if rc5 == 0 else pd.DataFrame()
ok_st = rc5 == 0 and len(EL) == 20 and set(EL.evidence_status) <= set(ES.STATUS) and (EL.groupby('locus_id')['level'].nunique() == 5).all()     # five levels since the strand-aware reading
st = EL.set_index(['locus_id', 'level']).evidence_status.to_dict() if len(EL) else {}
check('T12a statuses: one per locus and level, vocabulary of evidence_status.py', ok_st and st.get(('L_array', 'local'), '').startswith('SUPPORTED') and not st.get(('L_none', 'local'), 'SUPPORTED').startswith('SUPPORTED')
      and st.get(('L_global', 'global'), '').startswith('SUPPORTED') and not st.get(('L_array', 'global'), 'SUPPORTED').startswith('SUPPORTED') and st.get(('L_copies', 'dispersed'), '').startswith('SUPPORTED'),
      (o5[-300:] if rc5 else f'local: array {st.get(("L_array", "local"))}, none {st.get(("L_none", "local"))}; global: whole array {st.get(("L_global", "global"))}, local array {st.get(("L_array", "global"))}; dispersed copies {st.get(("L_copies", "dispersed"))}'))
rcg, og = run([os.path.join(CODE, 'gates_rec.py'), 'grec', '--out', TMP, '--tree', TMP])
check('T12b gate grec PASSES on the consistent folder', rcg == 0 and 'FAIL ' not in og, og.strip().splitlines()[-1][:200] if og.strip() else 'no output')
def damaged(name, fn):
    d = TMP + '/' + name; shutil.copytree(TMP, d, ignore=shutil.ignore_patterns('dmg_*', 'logs')); fn(d)
    env['SATCHAIN_GATE_LOGDIR'] = d + '/logs'; rc, o = run([os.path.join(CODE, 'gates_rec.py'), 'grec', '--out', d, '--tree', d]); return rc, [l for l in o.splitlines() if l.startswith('FAIL')]
def dmg1(d):
    p = os.path.join(d, f'EVIDENCE_recurrence_per_locus_{D}.tsv'); e = pd.read_csv(p, sep='\t'); i = e.index[(e.locus_id == 'L_none') & (e.level == 'local')][0]
    e.loc[i, 'evidence_status'] = 'NOT_DETECTED_WITH_VALIDATED_POWER'; e.loc[i, 'cell_power'] = 0.3; e.to_csv(p, sep='\t', index=False)
def dmg2(d):
    p = os.path.join(d, f'PROMOTED_recurrence_{D}.tsv'); e = pd.read_csv(p, sep='\t')
    e = pd.concat([e, pd.DataFrame([dict(object='locus:L_none|local', observed='no', evidence_status='UNRESOLVED', status_reason='x', method='m', method_validation='PROVISIONAL')])]); e.to_csv(p, sep='\t', index=False)
def dmg3(d): pd.to_pickle(dict(tok={'changed': []}), os.path.join(d, 'TOKENS.pkl'))
f1 = damaged('dmg_1', dmg1); f2 = damaged('dmg_2', dmg2); f3 = damaged('dmg_3', dmg3)
check('T12c gate grec FAILS on damaged copies', f1[0] == 1 and any('no_absence_without_power' in l for l in f1[1]) and f2[0] == 1 and any('promotion_rule' in l for l in f2[1]) and f3[0] == 1 and any('tokens_md5' in l for l in f3[1]),
      f'absence without power -> {[l.split()[1] for l in f1[1]]}; non-SUPPORTED row promoted -> {[l.split()[1] for l in f2[1]]}; token table changed -> {[l.split()[1] for l in f3[1]]}')

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} tests passed, {nf} failed, {time.time() - T0:.0f}s; temporary folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nf else 0)
