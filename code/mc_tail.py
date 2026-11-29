"""mc_tail.py (SatChain v5.0, 2026-11-29): the tail approximation of a Monte-Carlo (permutation) P, in a module WITHOUT side effects
(rec_common.py loads tables and the genome when imported; a stage outside the recurrence lane must be able to use the tail alone).
The code below is the block of rec_common.py, verbatim; rec_common.py should import these names from here so one copy exists.
Test: tests/test_rec_tail.py (through rec_common; T3 = the anti-conservative case on skewed bounded nulls) and the self-check at the
end of this file. The tail P is an extrapolation, never a valid P value: read the block comment before using it for a decision."""
import numpy as np

# ---- tail approximation of a permutation P: exponential tail fitted to the largest null values (a generalized Pareto tail with its shape
# fixed at 0; Knijnenburg et al. 2009, Bioinformatics 25:i161, use the free-shape fit, which a synthetic check on 499 draws showed to be
# unreliable: it often returned a P far too small).
# WHAT THE TAIL P IS (corrected 2026-11-29, round F8c, after the verifier's check V3): an EXTRAPOLATION, not a valid P value and not a
# bound. It is conservative only when the null tail ABOVE the fitted threshold (the top 10 % of the draws) decays at least as fast as
# an exponential with the mean excess seen there, i.e. when the mean excess does not grow further out. That held on the normal,
# gamma(3) and beta(2, 5) nulls of tests/test_rec_tail.py T1 (tail P 1.3 to 15 times the exact P at exact P 1e-3 and 1e-4).
# A BOUNDED statistic does NOT guarantee it: boundedness limits the far end of the null, not its shape between the 90th percentile and
# the observed value. On right-skewed nulls inside [0, 1] the tail P is ANTI-CONSERVATIVE (verifier V3, 499 draws, exact P 1e-4):
# 0.03 x lognormal(0, 0.8): median tail P = 0.2 x the exact P, below the exact P in every fit; Beta(2, 20): below the exact P in 14 %
# of the fits. The CV guard (TAIL_MAX_CV) refuses a clearly heavy tail (t with 2 d.f.) but lets these through (test T3 documents it).
# The earlier sentence "conservative for the bounded indices of this lane" was wrong and is withdrawn.
# CONSEQUENCE, binding for callers: the tail P is a REPORTED / descriptive number and may order work. It may decide a call only in a
# named non-default mode (rec03 --schedule tail499; rec07 order_groups_tail_decides = true), whose rows are labelled and never above
# SUPPORTED_PROVISIONAL (rec05.pair_evidence, rec07.evidence; gate check grec_tail_never_decides).
TAIL_ON = True
TAIL_KEEP = 64                   # largest null values kept per statistic (the only values the fit needs)
TAIL_EXC = 50                    # exceedances the fit uses (the top 10 % of 499 draws)
TAIL_MIN_DRAWS = 250             # no tail fit on fewer draws
TAIL_MIN_DISTINCT = 20           # distinct values among the exceedances a fit needs (a discrete or degenerate null gets no fit)
TAIL_MAX_CV = 1.5                # exceedances with sd / mean above this look heavier than an exponential: no fit
TAIL_FLOOR_FACTOR = 0.01         # proposal: a tail P is never written below 0.01 x the empirical floor 1 / (1 + draws) (2e-5 at 499 draws)


def tail_p(obs, top, n):
    """P(null >= obs) from the `top` largest of `n` null values, for an observed value above (nearly) all of them:
    P = (n_exc / n) x exp(-(obs - t) / mean exceedance over t), t = midpoint between the n_exc-th and the next largest null value.
    Returns (P, n_exc, mean exceedance) or None when no fit is possible (too few draws, too few or too discrete values, a tail heavier
    than an exponential, obs below the threshold): the caller then keeps the empirical P and its floor. Deterministic; the P is floored at
    TAIL_FLOOR_FACTOR / (1 + n) and never above the largest P the draws allow at the threshold (n_exc / n).
    NOT a valid P value: an extrapolation that can lie well BELOW the exact P for a skewed null, bounded or not (see the block comment)."""
    x = np.sort(np.asarray(top, float))[::-1]; ne = TAIL_EXC
    if n < TAIL_MIN_DRAWS or len(x) <= ne: return None
    t = 0.5 * (x[ne - 1] + x[ne]); exc = x[:ne] - t
    if not obs > t or exc.min() <= 0 or len(np.unique(np.round(exc, 12))) < TAIL_MIN_DISTINCT: return None
    mu = float(exc.mean())
    if mu <= 0 or float(exc.std()) / mu > TAIL_MAX_CV: return None
    return max(ne / n * float(np.exp(-(obs - t) / mu)), TAIL_FLOOR_FACTOR / (1 + n)), ne, mu


if __name__ == '__main__':
    rng = np.random.default_rng(1); v = np.sort(rng.normal(size=499))[::-1][:TAIL_KEEP]
    r = tail_p(3.09, v, 499); assert r is not None and 2e-4 < r[0] < 2e-2, r
    assert tail_p(0.0, v, 499) is None and tail_p(5.0, np.zeros(TAIL_KEEP), 499) is None and tail_p(5.0, v, 100) is None
    print('mc_tail: self-check passed', r)
