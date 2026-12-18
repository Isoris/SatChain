"""block_order.py (2026-12-18, lane WL139): engine of N04. The self-alignment of module_order.sw for many replicates at once, and the block
permutation. No path and no project data here.
  blocks_of(tokens, gaps, cut)     disjoint blocks: a new block starts where gap > cut
  arrangements(blocks)             number of distinct orders of the block multiset (float, may be inf-like large)
  permute(blocks, B, rng)          (B, copies) token matrix, each row = the same blocks in a uniform random order
  collapse(X)                      equal neighbours of a row -> one token; (codes, copies per token, tokens per row); padding codes never match
  coverage(X, lo, hi, filters)     coverage of the best local self-alignment whose copy distance (in tokens) lies in [lo, hi]; with lo = 1 and
                                   hi = large it is module_order.sw (same score, same tie order, same pairs; tests/test_n04_n06.py)"""
import collections, math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import module_order as MO
MA, MI, GP = MO.TH['MA'], MO.TH['MI'], MO.TH['GP']; MIN_PAIRS, MIN_LABELS = MO.TH['MIN_PAIRS'], MO.TH['MIN_LABELS']


def blocks_of(tokens, gaps, cut):
    out = [[tokens[0]]]
    for t, g in zip(tokens[1:], gaps):
        if g > cut: out.append([t])
        else: out[-1].append(t)
    return [tuple(b) for b in out]


def arrangements(blocks):
    return math.exp(min(700.0, math.lgamma(len(blocks) + 1) - sum(math.lgamma(v + 1) for v in collections.Counter(blocks).values())))


def permute(blocks, B, rng):
    idx = []; k = 0
    for b in blocks: idx.append(np.arange(k, k + len(b))); k += len(b)
    flat = np.fromiter((t for b in blocks for t in b), dtype=np.int64, count=k); out = np.empty((B, k), np.int64)
    for r in range(B): out[r] = flat[np.concatenate([idx[i] for i in rng.permutation(len(blocks))])]
    return out


def collapse(X):
    B, n = X.shape; new = np.ones((B, n), bool); new[:, 1:] = X[:, 1:] != X[:, :-1]; pos = np.cumsum(new, 1) - 1; m = pos[:, -1] + 1; N = int(m.max())
    C = np.tile(-1 - np.arange(N), (B, 1)); row = np.broadcast_to(np.arange(B)[:, None], (B, n)); C[row, pos] = X
    W = np.bincount((row * N + pos).ravel(), minlength=B * N).reshape(B, N)
    return C, W, m


def align(C, lo=1, hi=10 ** 6):
    """(score, mask of tokens in same-label aligned pairs, same-label pairs) per row"""
    B, n = C.shape; hi = min(hi, n - 1); score = np.zeros(B, np.int64); mark = np.zeros((B, n), bool); npair = np.zeros(B, np.int64)
    if hi < lo: return score, mark, npair
    P = np.zeros((B, n + 1, n + 1), np.int8); z = lambda: np.zeros((B, n + 2), np.int32)
    h1, h2 = z(), z()                                                    # H of the two previous anti-diagonals, indexed by i
    best = np.zeros(B, np.int64); key = np.full(B, 1 << 60, np.int64); rows = np.arange(B)
    for s in range(3, 2 * n + 1):                                        # s = i + j, i < j
        i0 = max(1, s - n, (s - hi + 1) // 2); i1 = min((s - 1) // 2, (s - lo) // 2); h0 = z()
        if i1 >= i0:
            i = np.arange(i0, i1 + 1); j = s - i
            d = h2[:, i - 1] + np.where(C[:, i - 1] == C[:, j - 1], MA, MI); u = h1[:, i - 1] + GP; l = h1[:, i] + GP
            v = np.maximum(np.maximum(d, u), np.maximum(l, 0)); h0[:, i] = v
            P[:, i, j] = np.where(v == 0, 0, np.where(v == d, 1, np.where(v == u, 2, 3)))
            m = v.max(1); w = (v == m[:, None]).argmax(1); k = i[w] * (n + 2) + j[w]; up = (m > best) | ((m == best) & (m > 0) & (k < key))     # first maximum in row order, as np.argmax
            best = np.where(up, m, best); key = np.where(up, k, key)
        h2, h1 = h1, h0
    act = best > 0; i = np.where(act, key // (n + 2), 0); j = np.where(act, key % (n + 2), 0)
    while act.any():
        r = rows[act]; a, b = i[r], j[r]; p = P[r, a, b]; go = p > 0; act[r[~go]] = False; r, a, b, p = r[go], a[go], b[go], p[go]
        dg = p == 1; q, x, y = r[dg], a[dg] - 1, b[dg] - 1; same = C[q, x] == C[q, y]; mark[q[same], x[same]] = True; mark[q[same], y[same]] = True; npair[q[same]] += 1
        i[r] = a - (p != 3); j[r] = b - (p != 2)
    return best, mark, npair


def coverage(X, lo=1, hi=10 ** 6, filters=False, cells=40_000_000):
    """copies in same-label aligned pairs / copies of the unit, per row of the (replicates, copies) token matrix X"""
    n = X.shape[1]; step = max(1, cells // ((n + 1) ** 2)); out = []
    for a in range(0, len(X), step):
        C, W, _ = collapse(X[a:a + step]); _, mk, npr = align(C, lo, hi); cov = (W * mk).sum(1) / n
        if filters:
            lab = sum(((C == k) & mk).any(1).astype(int) for k in np.unique(X[a:a + step])); cov = np.where((npr >= MIN_PAIRS) & (lab >= MIN_LABELS), cov, 0.0)
        out.append(cov)
    return np.concatenate(out)
