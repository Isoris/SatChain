#!/usr/bin/env python3
"""tests/bench_rec_tokens.py (SatChain v5.0, 2026-11-29; decisions RC3, RC4, RC9): seconds per locus pair of the token recurrence step,
BEFORE (the path of this morning: one null draw at a time, SN null drawn, every observed pair recomputed with mp02) and AFTER (batched
draws, CN + PN only, no recomputation), on SYNTHETIC loci, and the projected time of the step for three scopes:
  A  the loci of the architecture table, within genome (199 + 226 loci: the counts of the older run, used as a size only)
  B  every eligible locus, within genome (the number is not known before the run: projected for --b-loci per genome, default 600 and 1500)
  C  cross-genome pairs (Gar x Mac) for the same locus counts
No project data is read. The synthetic component counts are log-normal (median 14, sigma 1.3, 3 .. 1500, cut at the cap of 600): a
PROPOSAL of a plausible shape, not a measurement; the table is per size stratum so that it can be re-weighted with the counts of a run.
Method: pairs are sampled per stratum of DP cells (components of A x components of B); each sampled pair runs its observed indices and
its null draws to 99, then to 499 for every statistic still unresolved (an upper bound: in a run BH sends on only a part of them).
The projection multiplies the mean seconds of a stratum by its number of pairs; wall time = CPU seconds / (workers x 0.8).
usage: python -B -P -X utf8 tests/bench_rec_tokens.py [--out <folder>] [--per-stratum 30] [--before-per-stratum 6] [--workers 6] [--b-loci 600,1500]"""
import os, sys, time, argparse, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'code'))
import numpy as np, pandas as pd
import rec_common as C, rec03_tokens as T3, mp02_token_indices as T

BINS = (0, 100, 1000, 10000, 100000, 10 ** 9); NAMES = ('< 100', '100 - 1e3', '1e3 - 1e4', '1e4 - 1e5', '>= 1e5')


def one_pair(PA, PB, key, pool, path):
    """seconds and draws of one pair on one path ('after' | 'before')"""
    t0 = time.perf_counter()
    obs = T3.pair_indices(PA, PB)
    if path == 'before': T.pair_indices(PA, PB)
    o_ok, c_ok, _ = T3.applicability(PA, PB)
    if not (o_ok or c_ok): return time.perf_counter() - t0, 0
    modes = ('CN', 'SN', 'PN') if path == 'before' else T3.MODES_DEFAULT; adv = T3.advance if path == 'before' else T3.advance_batch
    st = T3.new_state(obs, o_ok, c_ok, modes)
    for ri, cap in enumerate(C.ROUNDS):
        need = None if ri == 0 else {k for k, s in st.items() if not k.startswith('_') and s[1] < C.H_STOP}
        if ri and not need: break
        st = adv(PA, PB, st, key, ri, cap, pool, need, modes=modes)
    T3.state_row(st)
    return time.perf_counter() - t0, sum(st['_draws'].values())


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', default=''); ap.add_argument('--per-stratum', type=int, default=30); ap.add_argument('--before-per-stratum', type=int, default=6)
    ap.add_argument('--workers', type=int, default=6); ap.add_argument('--b-loci', default='600,1500'); ap.add_argument('--seed', type=int, default=20261129)
    a = ap.parse_args(); rng = np.random.default_rng(a.seed)
    tok, loci = T3.synthetic_tokens(425, a.seed); ids = list(tok); P = {l: T.prep(tok[l][:T.CAP]) for l in ids}; n = np.array([len(P[l]['labs']) for l in ids])
    pool = T3.genome_pools(tok, loci)['Syn']
    ia, ib = np.triu_indices(len(ids), 1); cells = n[ia] * n[ib]; strat = np.digitize(cells, BINS) - 1
    rows = []
    for s in range(len(NAMES)):
        ix = np.nonzero(strat == s)[0]
        if not len(ix): continue
        pick = rng.choice(ix, size=min(a.per_stratum if s < 4 else max(4, a.per_stratum // 3), len(ix)), replace=False)
        ta = []; tb = []; da = []
        for j, k in enumerate(pick):
            A_, B_ = ids[ia[k]], ids[ib[k]]
            sec, dr = one_pair(P[A_], P[B_], (A_, B_), pool, 'after'); ta.append(sec); da.append(dr)
            if j < (a.before_per_stratum if s < 4 else 2): tb.append(one_pair(P[A_], P[B_], (A_, B_), pool, 'before')[0])
        rows.append(dict(stratum_dp_cells=NAMES[s], pairs_sampled=len(pick), pairs_sampled_before=len(tb), seconds_per_pair_after=float(np.mean(ta)), seconds_per_pair_after_max=float(np.max(ta)),
                         seconds_per_pair_before=float(np.mean(tb)), ratio_before_after_same_pairs=float(np.sum(tb) / max(1e-9, np.sum(ta[:len(tb)]))), mean_draws_after=float(np.mean(da))))
        print(f'stratum {NAMES[s]:>10} DP cells: {len(pick)} pairs, after {np.mean(ta) * 1000:.1f} ms / pair (max {np.max(ta):.2f} s), before {np.mean(tb) * 1000:.1f} ms / pair on {len(tb)} of them', flush=True)
    S = pd.DataFrame(rows).set_index('stratum_dp_cells')
    # ---- projections: share of pairs per stratum from large synthetic samples of the same size distribution
    def shares(nx, ny, same):
        x = np.minimum(np.clip(np.exp(rng.normal(np.log(14), 1.3, size=nx)), 3, 1500).astype(int), T.CAP); y = x if same else np.minimum(np.clip(np.exp(rng.normal(np.log(14), 1.3, size=ny)), 3, 1500).astype(int), T.CAP)
        if same: i, j = np.triu_indices(nx, 1); c = x[i] * x[j]
        else: c = (x[:, None] * y[None, :]).ravel()
        return np.bincount(np.digitize(c, BINS) - 1, minlength=len(NAMES))
    proj = []
    def add(scope, counts):
        cpu_a = sum(counts[k] * S.seconds_per_pair_after.get(NAMES[k], 0.0) for k in range(len(NAMES))); cpu_b = sum(counts[k] * S.seconds_per_pair_before.get(NAMES[k], 0.0) for k in range(len(NAMES)))
        proj.append(dict(scope=scope, pairs=int(sum(counts)), pairs_per_stratum=';'.join(map(str, counts)), cpu_seconds_after=round(cpu_a), cpu_seconds_before=round(cpu_b),
                         wall_minutes_after=round(cpu_a / (a.workers * 0.8) / 60, 1), wall_minutes_before_2_workers=round(cpu_b / (2 * 0.8) / 60, 1), workers=a.workers))
    add('A within genome: 199 + 226 loci', shares(199, 0, True) + shares(226, 0, True))
    add('C cross genome: 199 x 226 loci', shares(199, 226, False))
    for nb in [int(x) for x in a.b_loci.split(',') if x]:
        add(f'B within genome: {nb} + {nb} loci (assumed count)', 2 * shares(nb, 0, True)); add(f'C cross genome: {nb} x {nb} loci (assumed count)', shares(nb, nb, False))
    Pj = pd.DataFrame(proj)
    print(S.round(4).to_string()); print(Pj.to_string())
    if a.out:
        os.makedirs(a.out, exist_ok=True); C.write_tsv(S.reset_index(), os.path.join(a.out, C.fname('BENCH_tokens_seconds_per_pair'))); C.write_tsv(Pj, os.path.join(a.out, C.fname('BENCH_tokens_projection')))


if __name__ == '__main__':
    main()
