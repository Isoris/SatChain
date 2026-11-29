#!/usr/bin/env python3
"""tests/bench_rec_seq_scope.py (SatChain v5.0, 2026-11-29 night): OPT-IN benchmark (not a test) of the token step with the sequential_ci
schedule at the size of a scope, on SYNTHETIC loci (rec03.synthetic_tokens: component counts log-normal, median 14: a PROPOSAL of a
shape, not measured on a run) with planted groups of loci that share an order.
  phase A: --loci 199,226  (two genomes, pairs inside each: 45,126)      phase C: --cross (the 44,974 pairs between the two genomes)
  phase B: --loci 600,600 or 1500,1500 (use --max-seconds: the run stops at the budget and reports what is undecided)
Written: decisions per test, draws, CPU and wall seconds, draws per statistic, seconds per pair; --schedule tail499 gives the same loci
under the schedule of 2026-11-29 day for comparison (its calls are BH q <= 0.05 on the tail P).
usage: python -B -P -X utf8 tests/bench_rec_seq_scope.py --loci 199,226 [--cross] [--workers 6] [--max-seconds 1200] [--schedule sequential_ci] --out DIR"""
import os, sys, time, argparse, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
import numpy as np, pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--loci', default='199,226'); ap.add_argument('--cross', action='store_true'); ap.add_argument('--workers', type=int, default=6); ap.add_argument('--max-seconds', type=float, default=0)
    ap.add_argument('--schedule', default='sequential_ci'); ap.add_argument('--planted-groups', type=int, default=4); ap.add_argument('--group-size', type=int, default=6); ap.add_argument('--out', required=True); ap.add_argument('--seed', type=int, default=20261129)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True); os.environ.setdefault('SATCHAIN_REC_OUT', a.out)
    import rec_common as C, rec03_tokens as T3
    nA, nB = [int(x) for x in a.loci.split(',')]; tok = {}; frames = []; planted = set(); rng = np.random.default_rng(a.seed)
    for g, n in (('SynA', nA), ('SynB', nB)):
        t, l = T3.synthetic_tokens(n, a.seed + len(tok), genome=g); ids = list(t)
        for k in range(a.planted_groups):                      # planted: group_size loci of the genome carry one order (new spacing, 10 % of labels replaced)
            rb = np.random.default_rng(a.seed + 77 + k); m = int(rb.choice([8, 12, 20, 40])); base = [f'{g}P{k}_{i}' for i in rb.integers(0, max(4, m // 2), m)]     # the same order in both genomes (cross-genome planted pairs)
            for j in range(a.group_size):
                lab = [x if rng.random() > 0.1 else f'{g}F{int(rng.integers(0, 50)):03d}' for x in base]; lid = ids[k * a.group_size + j]
                t[lid] = T3._tok_list(lab, rng.choice([1, -1], m), np.exp(rng.normal(6.5, 1.0, m)).astype(int) + 20); planted.add((g, k, lid))
        tok.update(t); frames.append(l)
    loci = pd.concat(frames); grp = {lid: (g, k) for g, k, lid in planted}
    lm = None
    if a.cross:      # crosswalk: family i of SynA and of SynB share a joint id; planted group k of both genomes shares its labels (so cross-genome planted pairs exist)
        lm = {}
        for l, t in tok.items():
            for x in t: lm[x[0]] = 'J' + x[0][4:] if x[0].startswith('Syn') else x[0]
    t0 = time.time(); c0 = time.process_time()
    O, tm = T3.between(tok, loci, list(tok), workers=a.workers, log=lambda *x: print(*x, flush=True), max_seconds=a.max_seconds or None, cross=[('SynA', 'SynB')] if a.cross else (), label_map=lm,
                       schedule=None if a.schedule == 'sequential_ci' else None, rounds=None if a.schedule == 'sequential_ci' else C.ROUNDS)
    wall = time.time() - t0
    same = np.array([(a_ in grp and b_ in grp and grp[a_][1] == grp[b_][1] and (grp[a_][0] == grp[b_][0] or sc.count('+'))) for a_, b_, sc in zip(O.A, O.B, O.scope)])
    rows = []
    for sc, d in O.groupby('scope'):
        pl = same[O.index.get_indexer(d.index)]
        for test in ('ROI_g_CN', 'ROI_l_CN', 'ASI_CN', 'DSI_CN', 'OSI_CN', 'FCS_w_PN', 'FCS_p_PN'):
            if test + '_P' not in d: continue
            t = d[test + '_P'].notna()
            if test + '_decision' in d: dc = d[test + '_decision'].fillna(''); rej = dc == 'rejected'; und = dc == 'undecided'
            else: rej = (d[test + '_q'] <= C.ALPHA) & (d[test + '_excess'] > 0); und = pd.Series(False, index=d.index)
            rows.append(dict(scope=sc, phase='C' if '+' in sc else 'A / B', test=test, pairs=len(d), statistics=int(t.sum()), planted_pairs=int(pl.sum()), planted_rejected=int((rej & pl).sum()), planted_undecided=int((und & pl).sum()),
                             other_rejected=int((rej & ~pl).sum()), other_undecided=int((und & ~pl).sum()), undecided_share=round(float(und.sum() / max(1, t.sum())), 5),
                             draws=int(d[test + '_n_draws'].fillna(0).sum()), draws_per_statistic=round(float(d[test + '_n_draws'].fillna(0).sum() / max(1, t.sum())), 1), draws_max=int(d[test + '_n_draws'].max())))
    R = pd.DataFrame(rows); C.write_tsv(R, os.path.join(a.out, f'BENCH_scope_{a.schedule}_{nA}_{nB}{"_cross" if a.cross else ""}.tsv'))
    S = dict(schedule=a.schedule, loci=a.loci, cross=bool(a.cross), pairs=len(O), workers=a.workers, wall_seconds=round(wall, 1), cpu_seconds_workers=round(tm['seconds_nulls'] + tm['seconds_observed_fast'], 1), draws_total=tm['draws_total'],
             pairs_budget_censored=tm['pairs_budget_censored'], seconds_per_pair_cpu=round((tm['seconds_nulls'] + tm['seconds_observed_fast']) / max(1, len(O)), 5), ms_per_draw_cpu=round(1000 * tm['seconds_nulls'] / max(1, tm['draws_total']), 4),
             cells_mean=round(tm['dp_cells_observed'] / max(1, len(O)), 1), iterations=tm.get('iterations', ''), max_seconds=a.max_seconds)
    print(R.to_string(index=False)); print(json.dumps(S)); open(os.path.join(a.out, f'BENCH_scope_{a.schedule}_{nA}_{nB}{"_cross" if a.cross else ""}.json'), 'w').write(json.dumps(S))


if __name__ == '__main__': main()
