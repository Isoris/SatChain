"""eh_e71_posthoc2.py (2026-11-23) - POST-HOC 2 specification of the E71 array test (ADDENDUM 2 in
RESULTS/PREDECLARATION_E71_array_test_2026-11-23.txt): same statistic / nulls as eh_e71_test.py, but each unit's variant columns are
masked where they overlap the previous or next unit of the evaluated array. Exploratory; never the official call.
usage: python -I -B code/eh_e71_posthoc2.py   (seed 20261124; controls seed 8). Outputs RESULTS/E71_ARRAY_POSTHOC2_2026-11-23.tsv,
E71_ARRAY_POSTHOC2_CONTROLS_2026-11-23.tsv, _e71_posthoc2_figdata.npz"""
import os, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import eh_e71_test as T
from eh_e71_core import *

REP = 10


def score_masked(A, starts, isJ, lo=None, hi=None, ends=None, anchor=None, **kw):
    o = np.argsort(starts); s = starts[o]; J = isJ[o]
    e = (s + ELEN) if ends is None else ends[o]
    l = (s + COL_LO) if lo is None else lo[o].copy(); h = (s + COL_HI) if hi is None else hi[o].copy()
    prev_end = np.concatenate([[-10 ** 9], s[:-1] + ELEN]); next_start = np.concatenate([s[1:], [10 ** 9]])
    l = np.maximum(l, prev_end); h = np.minimum(h, next_start)
    X = states(A, s if anchor is None else anchor[o], l, h)   # columns read at the core-anchored start
    return pair_scores(X, J, tracts(s, e), **kw), o


T.score_from_positions = score_masked


def main():
    A = load_region(); mods, juncs = real_layout(); jseq = rc(JUNCTION_SEQ_G)
    rng = np.random.default_rng(20261124)
    r = T.analyze(A, mods, juncs, jseq, T.NULL_N, rng, do_shift=True, secondary=True)
    T.log('POSTHOC2 T_obs', r['T'], 'P_shuffle', r['P_shuffle'], 'P_phase', r['P_phase'], 'P_insert', r['P_insert'],
          'robust', r['shift_robust_share'], r['shift_robust_share_posthoc'])
    starts, isJ, mod = r['starts'], r['isJ'], r['mod']
    S = r['S']; Tv, m, pairs = sw_traceback(S); s_sorted = starts[r['order']]
    call = lambda P, rob: 'supported (post-hoc 2)' if P <= 0.05 and rob >= 0.95 else ('call, not shift-stable (post-hoc 2)' if P <= 0.05 else 'unsupported (post-hoc 2)')
    rows = [dict(rule='POSTHOC2 with predeclared NEG-phase (re-read)', T=round(r['T'], 2), T_NEG_shuffle_median=round(float(np.median(r['Tsh'])), 2),
                 T_NEG_phase_median=round(float(np.median(r['Tph'])), 2), P_NEG_shuffle=round(r['P_shuffle'], 4), P_NEG_phase=round(r['P_phase'], 4),
                 shift_robust_share=round(r['shift_robust_share'], 3), status=call(r['P_array'], r['shift_robust_share'])),
            dict(rule='POSTHOC2 with NEG-phase-insert', T=round(r['T'], 2), T_NEG_shuffle_median=round(float(np.median(r['Tsh'])), 2),
                 T_NEG_phase_median=round(float(np.median(r['Tin'])), 2), P_NEG_shuffle=round(r['P_shuffle'], 4), P_NEG_phase=round(r['P_insert'], 4),
                 shift_robust_share=round(r['shift_robust_share_posthoc'], 3), status=call(r['P_posthoc'], r['shift_robust_share_posthoc']))]
    rows.append(dict(rule='POSTHOC2 best block', T=round(Tv, 2), status=f'{len(pairs)} aligned pairs; copy A genome {a2g_start(int(s_sorted[pairs[0][0]]), ELEN)}-'
                     f'{a2g_start(int(s_sorted[pairs[-1][0]]), ELEN) + ELEN}, copy B {a2g_start(int(s_sorted[pairs[0][1]]), ELEN)}-{a2g_start(int(s_sorted[pairs[-1][1]]), ELEN) + ELEN}'
                     if pairs else 'none'))
    for nm in ('variant_only', 'tract_only', 'no_J'):
        T2, p2, med = r[nm]; rows.append(dict(rule=f'POSTHOC2 secondary T {nm}', T=round(T2, 2), T_NEG_shuffle_median=round(med, 2), P_NEG_shuffle=round(p2, 4), status='descriptive'))
    rows.append(dict(rule='POSTHOC2 secondary NEG-shuffle-global', T=round(r['T'], 2), T_NEG_shuffle_median=round(float(np.median(r['Tglob'])), 2), P_NEG_shuffle=round(r['P_shuffle_global'], 4), status='descriptive'))
    hdr = ['rule', 'T', 'T_NEG_shuffle_median', 'T_NEG_phase_median', 'P_NEG_shuffle', 'P_NEG_phase', 'shift_robust_share', 'status']
    write_tsv(f'{RES}/E71_ARRAY_POSTHOC2_2026-11-23.tsv', rows, hdr, comments=[
        f'E71_ARRAY_POSTHOC2_2026-11-23 ({STAMP}). POST-HOC 2 (ADDENDUM 2): variant columns masked at the neighbouring units. Exploratory, third specification; '
        'the official array_architecture_test result is in E71_ARRAY_TEST_2026-11-23.tsv. Local architecture only; no genome-wide E71 HMM validation.'])
    for x in rows: T.log(x)
    rc_ = np.random.default_rng(8); ctrl = []
    for cname, k in (('NEG-DNA-shuffle-background', 0), ('POS-planted-k6', 6), ('POS-planted-k9', 9), ('POS-planted-k12', 12)):
        done = 0
        while done < REP:
            sy = T.synth(A, mods, juncs, starts, isJ, mod, rc_, plant_k=k)
            if sy is None: continue
            B, nm_, nj_, info = sy
            rr = T.analyze(B, nm_, nj_, jseq, T.CTRL_NULL, rc_, do_shift=True)
            ctrl.append(dict(control=cname, replicate=done, T=round(rr['T'], 2), T_NEG_shuffle_median=round(float(np.median(rr['Tsh'])), 2),
                             T_NEG_phase_median=round(float(np.median(rr['Tph'])), 2), T_NEG_insert_median=round(float(np.median(rr['Tin'])), 2),
                             P_NEG_shuffle=round(rr['P_shuffle'], 4), P_NEG_phase=round(rr['P_phase'], 4), P_NEG_insert=round(rr['P_insert'], 4),
                             called_with_phase=int(rr['P_array'] <= 0.05 and rr['shift_robust_share'] >= 0.95),
                             called_with_insert=int(rr['P_posthoc'] <= 0.05 and rr['shift_robust_share_posthoc'] >= 0.95),
                             called_shuffle_only=int(rr['P_shuffle'] <= 0.05), plant=info))
            done += 1
        v = [c for c in ctrl if c['control'] == cname]
        T.log(cname, 'phase', sum(c['called_with_phase'] for c in v), 'insert', sum(c['called_with_insert'] for c in v), 'shuffle-only', sum(c['called_shuffle_only'] for c in v), '/', REP)
    write_tsv(f'{RES}/E71_ARRAY_POSTHOC2_CONTROLS_2026-11-23.tsv', ctrl, comments=[
        f'E71_ARRAY_POSTHOC2_CONTROLS_2026-11-23 ({STAMP}). Synthetic arrays as in E71_ARRAY_CONTROLS, post-hoc 2 masking, 200-draw nulls, shift-stable >= 0.95 of 200.'])
    np.savez_compressed(f'{RES}/_e71_posthoc2_figdata.npz', Tsh=r['Tsh'], Tph=r['Tph'], Tin=r['Tin'], Tglob=r['Tglob'], Tshift=r['Tshift'], T=r['T'],
                        pairs=np.array(pairs), starts=s_sorted)
    T.log('done posthoc2')


if __name__ == '__main__':
    main()
