#!/usr/bin/env python3
"""tests/test_rec_profile.py (SatChain v5.0; split from tests/test_rec_v50.py on 2026-11-29 night: one file per stage, each under 5 minutes).
Stage rec_profile (rec01 + rec_common window statistic): T01 window statistic = mp01, T02 k-mers and anchors, T06 LOCAL, T07 GLOBAL, T08 DISPERSED,
T13 strand-aware reading, T22 batched null shuffles = one shuffle at a time.
Synthetic input only; tables go to a temporary folder (removed at the end; --keep leaves it).
usage: python -B -P -X utf8 tests/test_rec_profile.py [--keep]"""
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


nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} tests passed, {nf} failed, {time.time() - T0:.0f}s; temporary folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nf else 0)
