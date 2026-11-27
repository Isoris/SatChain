"""eh_e71_posthoc3.py (2026-11-23) - POST-HOC 3 (ADDENDUM 3 in RESULTS/PREDECLARATION_E71_array_test_2026-11-23.txt): scale-free
order excess Z = (T - mean T of 100 within-module shuffles) / SD, compared between the real array and phase-aware position-redrawn arrays.
Exploratory, never the official call. Scoring as predeclared (eh_e71_test.score_from_positions, no masking).
usage: python -I -B code/eh_e71_posthoc3.py   (seed 20261125). Outputs RESULTS/E71_ARRAY_POSTHOC3_2026-11-23.tsv,
E71_ARRAY_POSTHOC3_CONTROLS_2026-11-23.tsv, _e71_posthoc3_figdata.npz"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import eh_e71_test as T
from eh_e71_core import *

NSH, NPOS, NSHIFT, REP = 100, 200, 100, 10


def zscore(A, starts, isJ, mod, rng, lo=None, hi=None, ends=None, anchor=None):
    S, o = T.score_from_positions(A, starts, isJ, lo=lo, hi=hi, ends=ends, anchor=anchor)
    t = float(sw_split_batch(S[None])[0])
    P = T.perms_within(mod[o], isJ[o], rng, NSH)
    N = sw_split_batch(S[P[:, :, None], P[:, None, :]])
    return (t - N.mean()) / max(N.std(), 1e-9), t


def main():
    A = load_region(); mods, juncs = real_layout(); jseq = rc(JUNCTION_SEQ_G)
    rng = np.random.default_rng(20261125)
    starts, isJ, mod = T.build_tokens(A, mods, juncs, jseq)
    Zobs, Tobs = zscore(A, starts, isJ, mod, rng); T.log('Z_obs', Zobs, 'T', Tobs)
    Zph = np.array([zscore(A, T.phase_draw(A, starts, isJ, mod, mods, juncs, rng), isJ, mod, rng)[0] for _ in range(NPOS)]); T.log('phase done', np.median(Zph))
    Zin = []
    for _ in range(NPOS):
        B, ns = T.insert_draw(A, starts, isJ, mod, mods, rng); Zin.append(zscore(B, ns, isJ, mod, rng)[0])
    Zin = np.array(Zin); T.log('insert done', np.median(Zin))
    pv = lambda nul, z: (1 + int((nul >= z).sum())) / (len(nul) + 1)
    Zs = []
    for _ in range(NSHIFT):
        ds = rng.integers(-2, 3, size=len(starts)) + rng.choice([-2, 0, 2], size=len(starts))
        de = rng.integers(-2, 3, size=len(starts)) + rng.choice([-2, 0, 2], size=len(starts))
        s2 = starts + ds; e2 = starts + ELEN + de
        Zs.append(zscore(A, s2, isJ, mod, rng, lo=s2 - 6, hi=e2 + 20, ends=e2, anchor=starts)[0])
    Zs = np.array(Zs)
    keep = np.array([pv(Zph, z) <= 0.05 and pv(Zin, z) <= 0.05 for z in Zs])
    P_ph, P_in = pv(Zph, Zobs), pv(Zin, Zobs); P = max(P_ph, P_in); rob = float(keep.mean())
    status = ('supported (post-hoc 3)' if P <= 0.05 and rob >= 0.95 else 'call, not shift-stable (post-hoc 3)' if P <= 0.05 else 'unsupported (post-hoc 3)')
    row = dict(rule='POSTHOC3 order-excess Z vs phase-aware position nulls', T=round(Tobs, 2), Z_obs=round(Zobs, 2),
               Z_NEG_phase_median=round(float(np.median(Zph)), 2), Z_NEG_phase_p95=round(float(np.percentile(Zph, 95)), 2), P_NEG_phase=round(P_ph, 4),
               Z_NEG_insert_median=round(float(np.median(Zin)), 2), Z_NEG_insert_p95=round(float(np.percentile(Zin, 95)), 2), P_NEG_insert=round(P_in, 4),
               Z_shift_median=round(float(np.median(Zs)), 2), shift_robust_share=round(rob, 3), status=status)
    write_tsv(f'{RES}/E71_ARRAY_POSTHOC3_2026-11-23.tsv', [row], comments=[
        f'E71_ARRAY_POSTHOC3_2026-11-23 ({STAMP}). POST-HOC 3 (ADDENDUM 3): Z = (T - mean of {NSH} within-module shuffles) / SD; {NPOS} NEG-phase re-read and '
        f'{NPOS} NEG-phase-insert arrays; {NSHIFT} shift draws. Exploratory, fourth specification; official result in E71_ARRAY_TEST_2026-11-23.tsv.'])
    T.log(row)
    th = (float(np.percentile(Zph, 95)), float(np.percentile(Zin, 95)))
    rc_ = np.random.default_rng(9); ctrl = []
    for cname, k in (('NEG-DNA-shuffle-background', 0), ('POS-planted-k6', 6), ('POS-planted-k9', 9), ('POS-planted-k12', 12)):
        done = 0
        while done < REP:
            sy = T.synth(A, mods, juncs, starts, isJ, mod, rc_, plant_k=k)
            if sy is None: continue
            B, nm_, nj_, info = sy
            s2, J2, m2 = T.build_tokens(B, nm_, nj_, jseq)
            z, t = zscore(B, s2, J2, m2, rc_)
            ctrl.append(dict(control=cname, replicate=done, units=int((~J2).sum()), T=round(t, 2), Z=round(z, 2), called=int(z >= th[0] and z >= th[1]), plant=info))
            done += 1
        v = [c for c in ctrl if c['control'] == cname]; T.log(cname, 'called', sum(c['called'] for c in v), '/', REP, 'Z median', np.median([c['Z'] for c in v]))
    write_tsv(f'{RES}/E71_ARRAY_POSTHOC3_CONTROLS_2026-11-23.tsv', ctrl, comments=[
        f'E71_ARRAY_POSTHOC3_CONTROLS_2026-11-23 ({STAMP}). Z of synthetic arrays; called = Z >= p95 of both Z nulls of the observed array '
        f'(NEG-phase {th[0]:.2f}, NEG-phase-insert {th[1]:.2f}); approximation (no per-control position nulls).'])
    np.savez_compressed(f'{RES}/_e71_posthoc3_figdata.npz', Zobs=Zobs, Zph=Zph, Zin=Zin, Zs=Zs,
                        ctrlZ=np.array([c['Z'] for c in ctrl]), ctrlname=np.array([c['control'] for c in ctrl]))
    T.log('done posthoc3')


if __name__ == '__main__':
    main()
