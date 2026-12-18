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
    """(score, mask of tokens in same-label aligned pairs, same-label pairs) per row of the padded code matrix C. Anti-diagonal sweep: row s of
    H and P holds the cells i + j = s, indexed by i; D is C reversed, so that both operands of a comparison are contiguous slices"""
    B, n = C.shape; hi = min(hi, n - 1); mark = np.zeros((B, n), bool); npair = np.zeros(B, np.int64); best = np.zeros(B, np.int32)
    if hi < lo: return best, mark, npair
    C = C.astype(np.int32, copy=False); D = C[:, ::-1]; half = n + 1; P = np.zeros((2 * n + 1, B, half), np.int8)
    h1 = np.zeros((B, half + 1), np.int32); h2 = np.zeros((B, half + 1), np.int32); key = np.full(B, 1 << 60, np.int64); rows = np.arange(B)
    for s in range(3, 2 * n + 1):
        i0 = max(1, s - n, (s - hi + 1) // 2); i1 = min((s - 1) // 2, (s - lo) // 2); h0 = np.zeros((B, half + 1), np.int32)
        if i1 >= i0:
            # token of column j = s - i is C[:, s - i - 1] = D[:, n - s + i]
            d = h2[:, i0 - 1:i1] + np.where(C[:, i0 - 1:i1] == D[:, n - s + i0:n - s + i1 + 1], MA, MI).astype(np.int32); u = h1[:, i0 - 1:i1] + GP; l = h1[:, i0:i1 + 1] + GP
            v = np.maximum(np.maximum(d, u), np.maximum(l, 0)); h0[:, i0:i1 + 1] = v
            t = np.where(v == u, 2, 3).astype(np.int8); t[v == d] = 1; t[v == 0] = 0; P[s, :, i0:i1 + 1] = t
            m = v.max(1); up = (m >= best) & (m > 0)
            if up.any():
                i = v.argmax(1) + i0; k = i * (n + 2) + (s - i); up &= (m > best) | (k < key); best = np.where(up, m, best); key = np.where(up, k, key)      # first maximum in row order, as np.argmax
        h2, h1 = h1, h0
    r = np.flatnonzero(best > 0); a = key[r] // (n + 2); b = key[r] % (n + 2)
    while len(r):
        p = P[a + b, r, a]; go = p > 0
        if not go.all(): r, a, b, p = r[go], a[go], b[go], p[go]
        dg = p == 1; q, x, y = r[dg], a[dg] - 1, b[dg] - 1; same = C[q, x] == C[q, y]; q, x, y = q[same], x[same], y[same]; mark[q, x] = True; mark[q, y] = True; npair[q] += 1
        a = a - (p != 3); b = b - (p != 2)
    return best, mark, npair


def coverage_many(XS, bands=((1, 10 ** 6, False),), cells=12_000_000):
    """XS = list of (replicates, copies) token matrices, units of different size allowed; bands = (lo, hi, filters). -> per unit an array
    (replicates, bands) of copies in same-label aligned pairs / copies of the unit. Units of similar token number share one alignment call"""
    parts = []
    for u, X in enumerate(XS):
        C, W, _ = collapse(X); parts.append((C.shape[1], u, C, W))
    out = [np.zeros((len(X), len(bands))) for X in XS]; parts.sort(key=lambda t: t[:2]); k = 0
    while k < len(parts):
        N = parts[k][0]; grp = []; rows = 0; e = k
        while e < len(parts) and (not grp or ((rows + len(parts[e][2])) * 2 * (parts[e][0] + 1) ** 2 <= cells and parts[e][0] <= 1.25 * N + 2)): grp.append(parts[e]); rows += len(parts[e][2]); e += 1
        M = grp[-1][0]; C = np.tile(-1 - np.arange(M), (rows, 1)); W = np.zeros((rows, M), np.int64); at = 0; where = []
        for n, u, c, w in grp: C[at:at + len(c), :n] = c; W[at:at + len(c), :n] = w; where.append((u, at, at + len(c))); at += len(c)
        # a padding code of one unit must not equal another padding code of the same row: -1 - column is unique in a row
        step = max(1, cells // (2 * (M + 1) ** 2)); L = max(int(C.max()) + 1, 1)
        for bi, (lo, hi, filt) in enumerate(bands):
            cov = np.zeros(rows)
            for q in range(0, rows, step):
                c = C[q:q + step]; _, mk, npr = align(c, lo, hi); cc = (W[q:q + step] * mk).sum(1).astype(float)
                if filt:
                    rr, jj = np.nonzero(mk); seen = np.zeros((len(c), L), bool); seen[rr, c[rr, jj]] = True; cc[(npr < MIN_PAIRS) | (seen.sum(1) < MIN_LABELS)] = 0
                cov[q:q + step] = cc
            for u, a, b in where: out[u][:, bi] = cov[a:b] / XS[u].shape[1]
        k = e
    return out


def coverage(X, lo=1, hi=10 ** 6, filters=False):
    """coverage per row of one token matrix"""
    return coverage_many([X], ((lo, hi, filters),))[0][:, 0]
