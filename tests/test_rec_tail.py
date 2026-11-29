"""tests of the tail approximation of a permutation P (rec_common.tail_p) and of its use in the token nulls (rec03_tokens), on
synthetic values and planted token pairs only (no pipeline data):   python -B -P -X utf8 tests/test_rec_tail.py
 T1  known null distributions (normal, gamma, beta): the P read from 499 draws + the fitted tail against the exact P, at exact P
     1e-3 and 1e-4: POS- accuracy within a stated factor (median over replicates)
 T2  NEG-: an observed value inside the null gives no tail P (the empirical P is used); a discrete or degenerate null gives no fit
 T3  (F8c, verifier V3) NEG- skewed bounded nulls (lognormal-shaped in [0, 1], Beta(2, 20)): the tail P lies BELOW the exact P;
     the test documents this anti-conservative case (the tail P is an extrapolation and decides nothing by default)
 The former T3-T5 (9,999-draw comparisons) are in tests/bench_rec_tail_schedule.py --kernel (opt-in, not a test)"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
import numpy as np
from scipy import stats
import rec_common as C

LOW, HIGH = 0.8, 30.0   # accepted median ratio tail P / exact P: the tail must not be anti-conservative (>= 0.8) and may lose at most 1.5 orders


def top_of(v, keep=C.TAIL_KEEP): return np.sort(v)[::-1][:keep]


def main():
    rng = np.random.default_rng(20261129); n = C.ROUNDS[-1]; assert n == 499 and C.TAIL_ON
    # ---- T1
    for name, dist in (('normal', stats.norm()), ('gamma(3)', stats.gamma(3)), ('beta(2,5)', stats.beta(2, 5))):
        for ptrue in (1e-3, 1e-4):
            obs = float(dist.isf(ptrue)); est = []; nofit = 0
            for rep in range(40):
                v = dist.rvs(n, random_state=rng); r = C.tail_p(obs, top_of(v), n)
                if r is None: nofit += 1
                else: est.append(r[0])
            med = float(np.median(est)); ratio = med / ptrue
            print(f'T1 POS-{name} exact P {ptrue:g}: median tail P {med:.2g} (ratio {ratio:.2f}), 10-90 % {np.quantile(est, 0.1):.1g}-{np.quantile(est, 0.9):.1g}, no fit {nofit}/40; empirical floor {1 / (1 + n):.3g}')
            assert nofit <= 8 and LOW <= ratio <= HIGH, (name, ptrue, med)
    # ---- T2
    v = stats.norm().rvs(n, random_state=rng)
    assert C.tail_p(float(np.median(v)), top_of(v), n) is None                                   # NEG- observed inside the null: below every threshold
    assert C.tail_p(5.0, top_of(rng.integers(0, 4, n).astype(float)), n) is None                 # NEG- discrete null (4 values)
    assert C.tail_p(5.0, np.zeros(C.TAIL_KEEP), n) is None                                       # NEG- degenerate null
    assert C.tail_p(5.0, top_of(v)[:20], n) is None and C.tail_p(5.0, top_of(v), 100) is None    # too few values / too few draws
    r = C.tail_p(50.0, top_of(v), n); assert r is not None and abs(r[0] - C.TAIL_FLOOR_FACTOR / (1 + n)) < 1e-18   # the floor holds
    assert C.tail_p(float(stats.t(2).isf(1e-4)), top_of(stats.t(2).rvs(n, random_state=np.random.default_rng(3))), n) is None     # NEG- heavy-tailed null (t, 2 d.f.): refused
    print('T2 NEG- cases: no tail P where no fit is possible')
    # ---- T3 (F8c, verifier V3): NEG- skewed BOUNDED nulls. The tail P is anti-conservative there: this test DOCUMENTS the failure (it
    # passes when the tail P is below the exact P, as the verifier measured), so nobody reads "bounded index" as "conservative tail".
    r3 = np.random.default_rng(13); out3 = {}
    for name, draw, sf in (('0.03 x lognormal(0, 0.8) clipped to [0, 1]', lambda k: np.minimum(0.03 * r3.lognormal(0, 0.8, k), 1.0), lambda x: float(stats.norm.sf(np.log(x / 0.03) / 0.8))),
                           ('beta(2, 20)', lambda k: r3.beta(2, 20, k), lambda x: float(stats.beta(2, 20).sf(x)))):
        obs = float(0.03 * np.exp(0.8 * stats.norm.isf(1e-4))) if name.startswith('0.03') else float(stats.beta(2, 20).isf(1e-4)); pex = sf(obs); ratios = []
        assert 0 < obs < 1 and abs(pex - 1e-4) < 1e-9
        for rep in range(200):
            v = draw(n); r = C.tail_p(obs, top_of(v), n)
            if r is not None and (v >= obs).sum() < C.H_STOP: ratios.append(r[0] / pex)
        ratios = np.array(ratios); out3[name] = (len(ratios), float(np.median(ratios)), float((ratios < 1).mean()), float(ratios.min()))
        print(f'T3 NEG-{name}, exact P 1e-4 (observed value {obs:.3f}, inside [0, 1]): {len(ratios)} fits of 200, tail P / exact P median {np.median(ratios):.2f}, smallest {ratios.min():.2f}, share of fits BELOW the exact P {(ratios < 1).mean():.2f}')
    ln, be = out3['0.03 x lognormal(0, 0.8) clipped to [0, 1]'], out3['beta(2, 20)']
    assert ln[0] >= 150 and ln[1] < 0.5 and ln[2] > 0.9, ln                                       # lognormal-shaped bounded null: tail P about 0.2 x exact, below it in (nearly) every fit
    assert be[0] >= 150 and 0.03 <= be[2] <= 0.40 and be[3] < 1.0, be                             # Beta(2, 20): below the exact P in a minority of the fits (verifier: 14 %)
    print('T3 documented: the exponential tail P is ANTI-CONSERVATIVE on right-skewed bounded nulls; it is an extrapolation, never the P of a default decision (mc_tail.py block comment)')
    # T3 / T4 / T5 (planted token pairs against the 9,999-draw schedule, 3 to 5 minutes) moved on 2026-11-29 night to the opt-in
    # benchmark tests/bench_rec_tail_schedule.py --kernel (a 9,999-draw comparison is not a test). The tail P decides nothing since then:
    # it is the reported column <test>_Ptail of the sequential_ci schedule (tests/test_rec_seq.py S5).
    print('test_rec_tail: all assertions passed')


if __name__ == '__main__': main()
