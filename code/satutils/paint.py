"""satutils.paint: which reference version each stretch of a copy matches. Not an origin by itself: a version that is missing from
the reference list is described as two listed versions joined (2026-11-17), so read the result as 'matches', and check whether all
copies with the same painting switch at the same point (one fixed version) before speaking of exchange."""
import math
import numpy as np
def informative_positions(sources):
    """positions where the source consensuses (sources x positions, base codes) all have a base and are not all the same"""
    return np.array([j for j in range(sources.shape[1]) if (sources[:, j] < 4).all() and len(set(sources[:, j].tolist())) > 1], int)
def paint_copy(row, sources, info=None, err=0.03, switch=0.02, min_support=2):
    """row = one copy on the reference positions; sources = consensus of every reference version. A hidden Markov model along the
    informative positions (a matching base costs log(1 - err), a mismatch log(err / 3), changing source log(switch)), then stretches
    resting on fewer than min_support positions that tell their source from the neighbouring one are merged into the neighbour.
    Returns the source index at every informative position."""
    if info is None: info = informative_positions(sources)
    S = len(sources); P = len(info)
    if P == 0: return np.zeros(0, np.int16)
    Ci = sources[:, info]; r = row[info]; lm, lx, ls, lst = math.log(1 - err), math.log(err / 3), math.log(switch), math.log(1 - switch)
    em = np.where(r[None, :] >= 4, 0.0, np.where(Ci == r[None, :], lm, lx)); sc = em[:, 0].copy(); bp = np.zeros((S, P), np.int16)
    for t in range(1, P):
        b = int(sc.argmax()); stay = sc + lst; jump = sc[b] + ls; bp[:, t] = np.where(stay >= jump, np.arange(S), b); sc = np.maximum(stay, jump) + em[:, t]
    st = np.zeros(P, np.int16); st[-1] = int(sc.argmax())
    for t in range(P - 1, 0, -1): st[t - 1] = bp[st[t], t]
    while True:
        cuts = [0] + [t for t in range(1, P) if st[t] != st[t - 1]] + [P]
        if len(cuts) <= 2: break
        weak = None
        for a, b in zip(cuts, cuts[1:]):
            s = st[a]; nbrs = {st[a - 1] if a > 0 else s, st[b] if b < P else s} - {s}
            sup = min(int(((Ci[s, a:b] != Ci[o, a:b]) & (r[a:b] == Ci[s, a:b])).sum()) for o in nbrs) if nbrs else min_support
            if sup < min_support and (weak is None or sup < weak[0]): weak = (sup, a, b)
        if weak is None: break
        _, a, b = weak; st[a:b] = st[a - 1] if a > 0 else st[b]
    return st
def fragments(states, info, names):
    """painting -> [(source name, first position 1-based, last position 1-based), ...]"""
    out = []; s0 = 0; P = len(states)
    for t in range(1, P + 1):
        if t == P or states[t] != states[s0]: out.append((names[states[s0]], int(info[s0]) + 1, int(info[t - 1]) + 1)); s0 = t
    return out
def split_local(M, expected):
    """bases that differ from what the painting expects (expected = same shape as M): returns (shared, single) boolean matrices:
    'shared' = the same base at that position in >= 2 copies of this set (copied locally), 'single' = one copy only (a tip change)."""
    diff = (M != expected) & (M < 4) & (expected < 4); shared = np.zeros_like(diff)
    for j in np.where(diff.any(0))[0]:
        col = M[:, j]
        for b in range(4):
            w = diff[:, j] & (col == b)
            if w.sum() >= 2: shared[w, j] = True
    return shared, diff & ~shared
