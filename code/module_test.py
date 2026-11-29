"""module_test.py (SatChain v5.0, 2026-11-26): the (motif)n-E module test as a side-effect-free module.

S_mat, draw_uniform, draw_phase and test_unit are copied UNCHANGED from epm_modules.py (2026-11-23); bh is the same procedure with a
stable sort (ties keep the input order, so the q values do not depend on the platform sort). epm_modules.py cannot be
imported by a stage that runs before the E path exists: it does `from epm_common import *`, which asks sc5.run_root() and
sc5.genomes() at import time and appends the user site-packages. This file imports numpy only.

Statistic S (module regularity): d = consecutive start-to-start distances, M = median(d) (module length), tol = max(4 bp, 5 % of M);
a distance is a module hit when |d - k*M| <= tol for k = round(d / M) in 1..3; S = share of distances that are hits.
NEG-uniform: the same number of starts re-drawn uniformly in [lo, hi) (NULL_N draws). NEG-phase: as NEG-uniform, each start keeps the
residue (start mod p) of a real start, p = motif period (<= 12 bp; otherwise P_phase = P_uniform).
P = (1 + #draws with S >= S_obs) / (NULL_N + 1) per null; P_module = max of both. Shift robustness: ROB_N draws, each start shifted by
U{-2..+2} + one of {-2, 0, +2}; robust_share = share of draws with P <= ALPHA against both stored nulls. Call (by the caller): BH
q <= ALPHA and robust_share >= ROB_MIN."""
import numpy as np

NULL_N, ROB_N, ALPHA, ROB_MIN = 1000, 200, 0.05, 0.95
# Author rule 2026-11-29 (no schedule above 499 draws without a stated reason). NULL_N = 1000 is kept, for this reason: the 1000 draws of a
# unit are ONE numpy matrix (rng.integers of shape (1000, copies), one S_mat call): milliseconds per unit, so the three stages that call
# test_unit (fork_evidence, e_library, e_measures) spend seconds in it; and the shift-robustness share is read against these stored nulls
# at ALPHA = 0.05, which 499 draws would resolve to the same decision but with other values in every table of record. Not a python loop.
MIN_OCCURRENCES = 3   # epm_modules: a unit is tested with >= 3 copies


def S_mat(X):
    """X = (N, n) sorted starts -> S per row, M per row"""
    d = np.diff(X, axis=1).astype(float); M = np.median(d, axis=1)
    Mx = np.where(M > 0, M, np.nan)[:, None]; tol = np.maximum(4.0, 0.05 * Mx)
    k = np.rint(d / Mx); hit = (k >= 1) & (k <= 3) & (np.abs(d - k * Mx) <= tol)
    S = np.where(M > 0, hit.mean(axis=1), 0.0)
    return S, M


def draw_uniform(rng, n, lo, hi, N):
    hi = max(hi, lo + n)
    return np.sort(rng.integers(lo, hi, size=(N, n)), axis=1)


def draw_phase(rng, n, lo, hi, N, residues, p):
    U = rng.integers(lo, max(hi, lo + n), size=(N, n))
    R = np.array([rng.permutation(residues) for _ in range(N)])
    return np.sort(U - (U % p) + R, axis=1)


def test_unit(x, lo, hi, p, rng, nulls=None, min_gap=None):
    """min_gap (2026-11-29, author follow-up on check FE1): when given, a THIRD null is drawn AFTER every draw of the test of record (so all
    earlier values are unchanged): NEG-mingap = the same number of starts over the same span (first to last start), every start-to-start
    distance >= min(min_gap, smallest observed distance), the rest of the span split at random among the gaps (Dirichlet). The uniform and
    phase nulls let two starts fall anywhere; two E copies cannot be closer than one E part plus the shortest tract, and where the tracts
    are near that minimum the forced spacing looked regular against them (planted E copies at random places: 25 of 50 called at tracts of
    4-5 units, 0 of 28 at >= 10 units). Added keys: P_mingap, S_NEG_mingap_mean, P_module_mingap = max of the three P, robust_share_mingap
    (shifted starts against all three nulls), min_gap_used."""
    x = np.sort(np.asarray(x)); n = len(x)
    Sobs, Mobs = S_mat(x[None, :]); Sobs = float(Sobs[0])
    if nulls is None:
        Nu, _ = S_mat(draw_uniform(rng, n, lo, hi, NULL_N))
        if p and p <= 12:
            res = np.asarray(x) % p; Np, _ = S_mat(draw_phase(rng, n, lo, hi, NULL_N, res, p))
        else: Np = None
        nulls = (Nu, Np)
    Nu, Np = nulls
    Pu = (1 + int((Nu >= Sobs).sum())) / (NULL_N + 1)
    Pp = (1 + int((Np >= Sobs).sum())) / (NULL_N + 1) if Np is not None else Pu
    # shift robustness
    sh = rng.integers(-2, 3, size=(ROB_N, n)) + rng.choice([-2, 0, 2], size=(ROB_N, n))
    Sr, _ = S_mat(np.sort(x[None, :] + sh, axis=1))
    Pru = (1 + (Nu[None, :] >= Sr[:, None]).sum(axis=1)) / (NULL_N + 1)
    Prp = (1 + (Np[None, :] >= Sr[:, None]).sum(axis=1)) / (NULL_N + 1) if Np is not None else Pru
    rob = float(((Pru <= ALPHA) & (Prp <= ALPHA)).mean())
    out = dict(S=Sobs, M=float(Mobs[0]), P_uniform=Pu, P_phase=Pp, P_module=max(Pu, Pp), robust_share=rob,
               S_NEG_uniform_mean=float(Nu.mean()), S_NEG_phase_mean=float(Np.mean()) if Np is not None else float('nan'), nulls=nulls)
    if min_gap is not None and n >= 3:
        g = float(min(min_gap, np.diff(x).min())); free = max(0.0, float(x[-1] - x[0]) - g * (n - 1))
        G = g + rng.dirichlet(np.ones(n - 1), size=NULL_N) * free
        Nm, _ = S_mat(np.concatenate([np.zeros((NULL_N, 1)), np.cumsum(G, axis=1)], axis=1))
        Pm = (1 + int((Nm >= Sobs).sum())) / (NULL_N + 1); Prm = (1 + (Nm[None, :] >= Sr[:, None]).sum(axis=1)) / (NULL_N + 1)
        out.update(P_mingap=Pm, S_NEG_mingap_mean=float(Nm.mean()), P_module_mingap=max(Pu, Pp, Pm), robust_share_mingap=float(((Pru <= ALPHA) & (Prp <= ALPHA) & (Prm <= ALPHA)).mean()), min_gap_used=g)
    return out


def bh(ps):
    ps = np.asarray(ps, float); n = len(ps); o = np.argsort(ps, kind='stable'); q = np.empty(n)   # kind='stable': ties keep input order (the copy in epm_modules uses the default sort; q values are the same)
    run = 1.0
    for i in range(n - 1, -1, -1):
        run = min(run, ps[o[i]] * n / (i + 1)); q[o[i]] = run
    return q
