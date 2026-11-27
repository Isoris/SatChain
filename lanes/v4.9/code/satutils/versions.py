"""satutils.versions: the level above the monomer. Inside one array the copies fall into a small alphabet of VERSIONS of the monomer;
the array is then a string of versions, and a repeating order of versions is a higher-order unit."""
import collections
import numpy as np
from .positions import variable_positions
ABC = 'ABCDEFGHIJKLMNOPQRSTUVW'
def call_versions(M, min_second=0.05, min_share=0.02, max_diff=0.15, linked=False, absorb=False):
    """versions from the array's own copies. M = copies x positions (base codes, genome order). The array's variable positions are
    found (second base in >= min_second of the copies); a copy's haplotype = its bases there; haplotypes carried by >= min_share of
    the copies are versions (0 = most frequent); every other copy joins the version it differs least from when that is <= max_diff
    of the compared positions, else -1 (unplaced). Returns (label per copy, versions as an array (versions x variable positions),
    variable positions).
    linked=True (2026-11-17): only positions that change together with at least one other position define versions (a position
    that varies on its own is noise or a new change, and would split every version in two); falls back to all variable positions
    when fewer than 2 are linked.
    absorb=True: haplotypes within a small radius (1 position, or 6 % of the positions when there are many) of a more frequent one
    are counted with it, and versions must differ from each other by more than that radius."""
    n = len(M); pos = np.array(variable_positions(M, min_second), int)
    if linked and len(pos) >= 3:
        from .positions import linked_positions
        lk = linked_positions(M, min_second, min_partners=1)[1]
        if len(lk) >= 2: pos = np.array(lk, int)
    if len(pos) == 0: return np.zeros(n, int), np.zeros((1, 0), np.int8), pos
    H = M[:, pos]; hc = collections.Counter(tuple(int(v) for v in x) for x in H if (x < 4).all())
    if absorb and len(hc) > 1:
        # founders: taken in order of frequency; a haplotype founds a version when it differs from every earlier founder at >= 2
        # positions and, together with the not yet claimed haplotypes one position away from it, holds >= min_share of the copies
        order = [k for k, _ in hc.most_common()]; arr = np.array(order, np.int8); cnt = np.array([hc[k] for k in order]); free = np.ones(len(order), bool); pooled = {}
        founders = []; rad = max(1, int(round(0.06 * len(pos))))      # with many positions, copies of one version scatter over several haplotypes: pool within ~6 % of the positions
        for i in range(len(order)):
            if not free[i]: continue
            if founders and ((arr[founders] != arr[i]).sum(1) <= rad).any(): continue
            near = free & ((arr != arr[i]).sum(1) <= rad); tot = int(cnt[near].sum())
            if tot >= min_share * n: founders.append(i); free[near] = False; pooled[order[i]] = tot
        if founders: hc = collections.Counter(pooled)
    vers = [np.array(k, np.int8) for k, v in hc.most_common() if v >= min_share * n][:len(ABC)]
    if not vers: vers = [np.array(hc.most_common(1)[0][0], np.int8)] if hc else [H[0].copy()]
    V = np.array(vers); lab = np.full(n, -1)
    for i in range(n):
        ok = H[i] < 4
        if ok.sum() < 0.5 * len(pos): continue
        d = ((V != H[i]) & ok).sum(1) / ok.sum(); b = int(d.argmin())
        if d[b] <= max_diff and (len(d) == 1 or np.partition(d, 1)[1] > d[b]): lab[i] = b      # a copy equally near two versions stays unplaced
    return lab, V, pos
def to_string(labels):
    """labels (0, 1, ... ; -1 = unplaced) -> 'ABAAx...'"""
    return ''.join(ABC[x] if 0 <= x < len(ABC) else 'x' for x in labels)
def lag_profile(s, max_lag=60, n_shuffle=100, seed=2):
    """does the order repeat? Returns (dict lag -> share of copies whose version is the same `lag` copies further on, chance = sum of
    squared version shares, the best lag >= 2, the 95th percentile of the best share over shuffled strings)."""
    x = np.frombuffer(s.encode(), dtype='S1'); n = len(x); top = min(max_lag + 1, max(2, n // 4))
    prof = {k: float((x[:-k] == x[k:]).mean()) for k in range(1, top)}
    chance = sum((v / n) ** 2 for v in collections.Counter(s).values()); rng = np.random.default_rng(seed); sh = []
    for _ in range(n_shuffle):
        y = rng.permutation(x); sh.append(max((float((y[:-k] == y[k:]).mean()) for k in range(2, top)), default=0.0))
    best = max((k for k in prof if k >= 2), key=lambda k: prof[k], default=0)
    return prof, chance, best, float(np.percentile(sh, 95)) if sh else 0.0
def tandem_motifs(s, max_len=14, min_repeats=3, skip='x'):
    """words of 2..max_len versions (not one repeated letter, not a repeat of a shorter word, no unplaced copy) repeated head to tail
    >= min_repeats times. Greedy, largest stretch first, stretches do not overlap. Returns (list of (start index, word length,
    repeats, word), share of the string covered)."""
    n = len(s); hits = []
    for m in range(2, max_len + 1):
        i = 0
        while i + min_repeats * m <= n:
            w = s[i:i + m]
            if any(c in skip for c in w) or len(set(w)) == 1 or any(w == w[:d] * (m // d) for d in range(1, m) if m % d == 0): i += 1; continue
            r = 1
            while s[i + r * m:i + (r + 1) * m] == w: r += 1
            if r >= min_repeats: hits.append((i, m, r, w)); i += r * m
            else: i += 1
    hits.sort(key=lambda h: -h[1] * h[2]); cov = np.zeros(n, bool); keep = []
    for i, m, r, w in hits:
        if not cov[i:i + m * r].any(): cov[i:i + m * r] = True; keep.append((i, m, r, w))
    return keep, float(cov.mean()) if n else 0.0
def canonical_rotation(w):
    """a motif read from any of its copies is the same motif: smallest rotation as the name"""
    return min(w[j:] + w[:j] for j in range(len(w)))
def block_repeats(M, max_k=12):
    """exact repeats of a block of k consecutive copies (copies i..i+k-1 identical, at every compared position, to the k copies after
    them): {k: number of such places}. Segments of several monomers copied together."""
    n = len(M); out = {}
    def same(i, j):
        ok = (M[i] < 4) & (M[j] < 4); return ((M[i] != M[j]) & ok).sum(1) == 0
    for k in range(2, max_k + 1):
        if 2 * k > n: break
        i = np.arange(n - 2 * k + 1); eq = np.ones(len(i), bool)
        for t in range(k): eq &= same(i + t, i + t + k)
        if eq.any(): out[k] = int(eq.sum())
    return out
def global_versions(cons, same=0.985):
    """versions of different arrays that are the same version. cons = {(array, version letter): full-length consensus (base codes)}.
    Two versions are joined when >= `same` of the positions where both have a base are identical (single linkage). Returns
    {(array, version letter): global id}, ids numbered by the number of arrays they occur in, then by name."""
    keys = sorted(cons); par = {k: k for k in keys}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i, a in enumerate(keys):
        for b in keys[i + 1:]:
            ok = (cons[a] < 4) & (cons[b] < 4)
            if ok.sum() > 0.8 * len(cons[a]) and (cons[a][ok] == cons[b][ok]).mean() >= same: par[f(a)] = f(b)
    groups = collections.defaultdict(list)
    for k in keys: groups[f(k)].append(k)
    order = sorted(groups.values(), key=lambda g: (-len({a for a, _ in g}), g))
    return {k: i for i, g in enumerate(order) for k in g}
