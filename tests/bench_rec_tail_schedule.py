#!/usr/bin/env python3
"""tests/bench_rec_tail_schedule.py (SatChain v5.0, 2026-11-29 night): OPT-IN benchmark of the Monte-Carlo schedules of the token nulls.
NOT a test (minutes to tens of minutes); the short exact cases are in tests/test_rec_seq.py. Synthetic input only.

 part 1 (--family)  a BH family of known exact P (default 22,500 statistics, a planted fraction), statistic = a normal score, so the
                    truth (BH on the exact P) is known. Three schedules on the same family:
                      reference   : Besag-Clifford, stop at 10 exceedances or 9,999 draws, P = (1 + h) / (1 + n), BH
                      tail499     : rounds 99 / 499 with the BH-aware continuation rule + exponential tail P (schedule of 2026-11-29 day)
                      sequential  : rec_common.seq_bounds / seq_classify at the looks rec_common.SEQ_LOOKS (decided / undecided)
                    Written per schedule: rejected, false positives and false negatives against the truth and against the reference,
                    undecided, draws. --max-draws limits the last look (budget).
 part 2 (--kernel)  planted token pairs through the real null draws (rec03): the planted POS- pairs of the old test_rec_tail T3-T5
                    joined to a family of 22,500 (phase A, within genome) and the cross-genome planted pairs (phase C); seconds per
                    schedule. The 9,999-draw comparisons of the old tests live here.
usage: python -B -P -X utf8 tests/bench_rec_tail_schedule.py [--family] [--kernel] [--m 22500] [--frac 0.01] [--seed 1] [--out DIR]"""
import os, sys, time, argparse
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
import numpy as np, pandas as pd
from scipy import stats
import rec_common as C


def make_family(m, frac, seed, strong=0.6):
    """exact P of m statistics: a share `frac` planted (of them `strong` with P log-uniform 1e-9 .. 1e-5, the rest 1e-5 .. 1e-2:
    PROPOSAL of a shape, not measured on a run), the others uniform on (0, 1)"""
    rng = np.random.default_rng(seed); k = int(round(frac * m)); p = rng.random(m); planted = np.zeros(m, bool); planted[:k] = True
    ks = int(round(strong * k)); p[:ks] = 10 ** rng.uniform(-9, -5, ks); p[ks:k] = 10 ** rng.uniform(-5, -2, k - ks)
    return p, planted


def run_reference(p, rng, h_stop=10, cap=9999):
    """Besag-Clifford per statistic: (h, n); the n of a statistic stopped by h_stop is the sum of h_stop geometric waiting times"""
    m = len(p); n = np.full(m, cap, np.int64); h = np.zeros(m, np.int64)
    w = rng.geometric(np.clip(p, 1e-300, 1)[:, None], size=(m, h_stop)).astype(np.float64).sum(axis=1)
    st = w <= cap; n[st] = w[st].astype(np.int64); h[st] = h_stop
    for i in np.nonzero(~st)[0]:
        x = h_stop
        while x >= h_stop: x = rng.binomial(cap, p[i])
        h[i] = x
    return h, n


def run_tail499(p, rng):
    """the schedule of rec03 'tail499' on normal scores: rounds 99 / 499, in-round stop at H_STOP, needs_more between, tail P at the end"""
    m = len(p); obs = stats.norm.isf(p); h = np.zeros(m, np.int64); n = np.zeros(m, np.int64); top = [None] * m; P = np.ones(m); how = np.array(['empirical'] * m, dtype=object)
    todo = np.arange(m); prev = 0
    for ri, cap in enumerate(C.ROUNDS):
        for c0 in range(0, len(todo), 4000):
            ix = todo[c0:c0 + 4000]; v = rng.standard_normal((len(ix), cap - prev)); e = v >= obs[ix, None]
            ce = h[ix, None] + e.cumsum(axis=1); hit = ce >= C.H_STOP; first = np.where(hit.any(axis=1), hit.argmax(axis=1) + 1, cap - prev)
            h[ix] = ce[np.arange(len(ix)), first - 1]; n[ix] += first
            for j, i in enumerate(ix):
                t = v[j, :first[j]]; t = np.sort(t)[::-1][:C.TAIL_KEEP]; top[i] = t if top[i] is None else np.sort(np.concatenate([top[i], t]))[::-1][:C.TAIL_KEEP]
        P = (1 + h) / (1 + n)
        if ri + 1 == len(C.ROUNDS): break
        more = C.needs_more(P, h >= C.H_STOP, n, C.ROUNDS[ri + 1], final_floor=C.TAIL_FLOOR_FACTOR / (1 + C.ROUNDS[-1])); todo = np.nonzero(more)[0]; prev = cap
        if not len(todo): break
    for i in np.nonzero(h < C.H_STOP)[0]:
        r = C.tail_p(obs[i], top[i], n[i])
        if r is not None: P[i] = r[0]; how[i] = 'exp_tail'
    return P, n, how


def run_sequential(p, rng, looks=None, eps=None, max_draws=None):
    """the 'sequential_ci' schedule: counts by binomial increments (exact for independent draws). Returns decision, h, n, lo, hi, looks used"""
    looks = [x for x in (looks or C.SEQ_LOOKS) if not max_draws or x <= max_draws]; m = len(p); h = np.zeros(m, np.int64); n = np.zeros(m, np.int64); und = np.ones(m, bool); trace = []
    for N in looks:
        k = N - n[und]; h[und] += rng.binomial(k, p[und]); n[und] = N
        lo, hi = C.seq_bounds(h, n, m=m, looks=looks, eps=eps); dec = C.seq_classify(lo, hi); und = dec == 'undecided'
        trace.append((N, int(und.sum()), int((dec == 'rejected').sum()), int(n.sum())))
        if not und.any(): break
    return dec, h, n, lo, hi, trace


def run_avbc(p, rng, h=10, alpha=0.05, cap=199999):
    """anytime-valid Besag-Clifford P with BH (Fischer, Barry and Ramdas 2024, arXiv 2404.15586, Theorem 4.2): a statistic stops at h
    exceedances (P = h / draws) or once h / (t + h - exceedances) <= alpha x (rejected now) / m. NOT the default of the lane: simulated
    here for the open decision (cost against the interval procedure). Checked on a grid of draw counts (factor 1.25) up to `cap`.
    Returns (rejected, still active at the cap, draws)."""
    m = len(p); T = np.cumsum(rng.geometric(np.clip(p, 1e-300, 1)[:, None], size=(m, h)).astype(np.float64), axis=1)
    active = np.ones(m, bool); stop = np.zeros(m); P = np.ones(m); t = 8.0
    while True:
        t = min(cap, np.ceil(t * 1.25)); fut = active & (T[:, -1] <= t)
        P[fut] = h / T[fut, -1]; stop[fut] = T[fut, -1]; active[fut] = False
        L = (T[active] <= t).sum(axis=1); P[active] = h / (t + h - L)
        rej = C.bh_reject(P, alpha); done = active & rej; stop[done] = t; active[done] = False
        if not active.any() or t >= cap: break
    stop[active] = cap
    return C.bh_reject(P, alpha), active, stop


def family_bench(m=22500, frac=0.01, seed=1, max_draws=None, log=print):
    p, planted = make_family(m, frac, seed); rng = np.random.default_rng(seed + 1000)
    truth = C.bh_reject(p); rows = []
    hr, nr = run_reference(p, rng); Pr = (1 + hr) / (1 + nr); ref = C.bh_reject(Pr)
    def row(name, rej, und, draws, sec, extra=''):
        dec = ~und
        return dict(schedule=name, m=m, planted=int(planted.sum()), truth_rejected=int(truth.sum()), rejected=int(rej.sum()), undecided=int(und.sum()), undecided_share=round(float(und.mean()), 4),
                    false_pos_vs_truth=int((rej & ~truth).sum()), false_neg_vs_truth=int((dec & ~rej & truth).sum()), undecided_that_truth_rejects=int((und & truth).sum()),
                    false_pos_vs_reference=int((rej & ~ref).sum()), false_neg_vs_reference=int((dec & ~rej & ref).sum()), undecided_that_reference_rejects=int((und & ref).sum()),
                    draws=int(draws), draws_per_statistic=round(draws / m, 1), seconds_simulation=round(sec, 1), note=extra)
    rows.append(row('reference (Besag-Clifford 10 / 9,999)', ref, np.zeros(m, bool), nr.sum(), 0.0, f'BH cut {C.p_threshold_bh(Pr):.2e}; floor 1e-4'))
    t = time.time(); Pt, nt, how = run_tail499(p, rng); rt = C.bh_reject(Pt)
    rows.append(row('tail499 (99 / 499 + exponential tail)', rt, np.zeros(m, bool), nt.sum(), time.time() - t, f'tail P used for {int((how == "exp_tail").sum())}; no undecided state exists in this schedule'))
    for md in ([max_draws] if max_draws else [9999, 49999, None]):
        t = time.time(); dec, h, n, lo, hi, trace = run_sequential(p, rng, max_draws=md)
        rows.append(row(f'sequential_ci (last look {md or C.SEQ_LOOKS[-1]:,})', dec == 'rejected', dec == 'undecided', n.sum(), time.time() - t, 'looks (draws, undecided, rejected): ' + '; '.join(f'{a}: {b}, {c}' for a, b, c, _ in trace)))
        cover = int(((p < lo) | (p > hi)).sum()); rows[-1]['intervals_not_covering_exact_P'] = cover
    t = time.time(); ra, act, sa = run_avbc(p, rng)
    rows.append(row('anytime-valid Besag-Clifford + BH (not the default; open decision)', ra, act & ~ra, sa.sum(), time.time() - t, 'FDR theorem needs independent draws and PRDS limiting P; no theorem for a wall-time stop with BH'))
    R = pd.DataFrame(rows); log(R.drop(columns=['note']).to_string(index=False)); [log(f'  {r.schedule}: {r.note}') for r in R.itertuples()]
    return R


def kernel_bench(out=None, m_family=22500, log=print, quick=False, max_draws=19999):
    """planted token pairs through the real draws (rec03): POS- pairs (12 / 30 / 100 components) and NEG- pairs joined to a family of
    m_family statistics whose other members are clear nulls (exact P = 1: they change only the family size, as in the old T5).
    Schedules: 9,999-draw reference, tail499, sequential_ci. phase A = within genome; phase C = cross-genome planted pairs."""
    import rec03_tokens as T3
    labs = [f'F{i:02d}' for i in range(30)]; pool = (labs, np.ones(30) / 30); T3._init(None, {'ctl': pool}); res = []
    cells = {'A': [('POS-order-same-spacing', n, z) for n, z in ((12, 0.0), (12, 0.3), (30, 0.0), (30, 0.3), (100, 0.3))] + [('NEG-unrelated-pair', 12, 0.0), ('POS-composition-only', 30, 0.0)],
             'C': [('POS-cross-order', 12, 0.0), ('POS-cross-order', 30, 0.3), ('NEG-cross-unrelated', 12, 0.0), ('NEG-cross-no-crosswalk', 12, 0.0)]}
    for phase, cl in cells.items():
        pairs = []
        for kind, npair, noise in cl:
            for rep in range((3 if quick else 10) if npair < 100 else (1 if quick else 4)):
                key = ('seqbench', kind, npair, noise, rep); PA, PB = T3.planted_pair(kind, npair, noise, pool, C.rng_for(*key))
                obs = T3.pair_indices(PA, PB); o_ok, c_ok, _ = T3.applicability(PA, PB)
                if o_ok: pairs.append((kind, key, PA, PB, obs))
        truth_pos = np.array([k[0].startswith('POS') and 'composition' not in k[0] for k in pairs]); tm = {}
        # reference and tail499: the per-pair rounds of the planted controls (every unresolved P refined to the cap)
        P = {}
        for tag, rounds in (('reference', C.ROUNDS_EXHAUSTIVE), ('tail499', C.ROUNDS)):
            t = time.perf_counter(); ps = []; nd = 0
            for kind, key, PA, PB, obs in pairs:
                st = {k: v for k, v in T3.new_state(obs, True, True, ('CN',)).items() if k in ('_draws', 'ROI_g_CN')}
                for ri, cap in enumerate(rounds):
                    if ri and st['ROI_g_CN'][1] >= C.H_STOP: break
                    st = T3.advance_batch(PA, PB, st, key, ri, cap, pool, None, modes=('CN',))
                sv = C.TAIL_ON; C.TAIL_ON = tag == 'tail499'
                try: ps.append(T3.state_row(st)['ROI_g_CN_P'])
                finally: C.TAIL_ON = sv
                nd += st['_draws']['CN']
            P[tag] = np.array(ps); tm[tag] = (time.perf_counter() - t, nd)
        # sequential_ci: the family = these pairs + clear nulls up to m_family
        t = time.perf_counter(); sts = [T3.seq_new_state(obs, True, True, ('CN',), only=('ROI_g_CN',)) for *_, obs in pairs]; nfill = m_family - len(pairs)
        for li in range(len(C.SEQ_LOOKS)):
            if C.SEQ_LOOKS[li] > max_draws: break          # the bench stops the sequential schedule at max_draws per statistic (what is undecided then is reported)
            hh = np.array([s['ROI_g_CN'][1] for s in sts] + [0] * 0); nn = np.array([s['ROI_g_CN'][2] for s in sts])
            if li:
                und = dec[:len(pairs)] == 'undecided'
                if not und.any(): break
            else: und = np.ones(len(pairs), bool)
            for j in np.nonzero(und)[0]:
                kind, key, PA, PB, obs = pairs[j]; sts[j] = T3.seq_advance(PA, PB, sts[j], key, li, pool, {'CN': True})
            hh = np.array([s['ROI_g_CN'][1] for s in sts]); nn = np.array([s['ROI_g_CN'][2] for s in sts]); ex = np.r_[np.full(len(pairs), np.nan), np.ones(nfill)]
            lo, hi = C.seq_bounds(np.r_[hh, np.zeros(nfill)], np.r_[nn, np.zeros(nfill)], exact_p=ex, m=m_family); dec = C.seq_classify(lo, hi)
        tm['sequential_ci'] = (time.perf_counter() - t, int(nn.sum())); dseq = dec[:len(pairs)]
        for tag in ('reference', 'tail499', 'sequential_ci'):
            for k in ((50, 200, 1000) if tag != 'sequential_ci' else (None,)):
                if tag == 'sequential_ci': rej = dseq == 'rejected'; und = dseq == 'undecided'; thr = float('nan')
                else:
                    thr = 0.05 * (k + 1) / (m_family + 1); rej = P[tag] <= thr; und = np.zeros(len(pairs), bool)
                res.append(dict(phase=phase, schedule=tag, family=m_family, others_rejected_assumed=k if k else 'none (the planted pairs alone)', p_threshold=thr, planted_pos=int(truth_pos.sum()), planted_neg=int((~truth_pos).sum()),
                                pos_rejected=int((rej & truth_pos).sum()), pos_undecided=int((und & truth_pos).sum()), neg_rejected=int((rej & ~truth_pos).sum()), neg_undecided=int((und & ~truth_pos).sum()),
                                draws=tm[tag][1], seconds=round(tm[tag][0], 1), ms_per_draw=round(1000 * tm[tag][0] / max(1, tm[tag][1]), 4)))
    R = pd.DataFrame(res); log(R.to_string(index=False))
    if out: os.makedirs(out, exist_ok=True); C.write_tsv(R, os.path.join(out, 'BENCH_schedule_kernel.tsv'))
    return R


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--family', action='store_true'); ap.add_argument('--kernel', action='store_true'); ap.add_argument('--quick', action='store_true')
    ap.add_argument('--m', type=int, default=22500); ap.add_argument('--frac', default='0.002,0.01,0.05'); ap.add_argument('--seed', type=int, default=1); ap.add_argument('--max-draws', type=int, default=0); ap.add_argument('--out', default='')
    a = ap.parse_args(); t0 = time.time()
    if a.family or not a.kernel:
        R = pd.concat([family_bench(a.m, float(f), a.seed, a.max_draws or None).assign(planted_fraction=float(f)) for f in a.frac.split(',')], ignore_index=True)
        if a.out: os.makedirs(a.out, exist_ok=True); C.write_tsv(R, os.path.join(a.out, 'BENCH_schedule_family.tsv'))
    if a.kernel: kernel_bench(a.out or None, a.m, quick=a.quick, max_draws=a.max_draws or 19999)
    print(f'bench_rec_tail_schedule: {time.time() - t0:.0f}s')


if __name__ == '__main__': main()
