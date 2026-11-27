"""satutils.positions: what each position of the monomer holds. M = matrix of base codes, rows = copies, columns = positions of the
reference monomer (0-3 = A, C, G, T; 4 = no base), as returned by seq.project for every copy."""
import numpy as np
def consensus(M):
    """most common base per position (4 where no copy has a base)"""
    return np.array([np.bincount(c[c < 4], minlength=4).argmax() if (c < 4).any() else 4 for c in M.T], np.int8)
def base_frequencies(M):
    """share of copies with A, C, G, T, no base at every position: array (positions, 5)"""
    return np.array([[(M[:, j] == b).mean() for b in range(5)] for j in range(M.shape[1])])
def variable_positions(M, min_second=0.10, max_gap=0.20):
    """positions where the second most common base is in >= min_second of the copies that have a base, and <= max_gap have none"""
    out = []
    for j in range(M.shape[1]):
        col = M[:, j]; ok = col < 4
        if ok.mean() < 1 - max_gap: continue
        cnt = np.sort(np.bincount(col[ok], minlength=4))
        if cnt[-2] >= min_second * ok.sum(): out.append(j)
    return out
def linked_positions(M, min_second=0.10, max_gap=0.20, min_r2=0.30, min_partners=2):
    """variable positions whose minor base goes together (r2 >= min_r2) with that of >= min_partners other variable positions:
    changes inherited together. Returns (variable positions, linked positions)."""
    cand = []; ind = []
    for j in range(M.shape[1]):
        col = M[:, j]; ok = col < 4
        if ok.mean() < 1 - max_gap: continue
        cnt = np.bincount(col[ok], minlength=4); o = np.argsort(-cnt)
        if cnt[o[1]] / ok.sum() >= min_second: cand.append(j); ind.append(np.where(ok, (col == o[1]).astype(np.float32), np.nan))
    if len(cand) < 3: return cand, []
    X = np.array(ind); ok = ~np.isnan(X); X0 = np.where(ok, X, 0); r2 = np.zeros((len(cand), len(cand)))
    for a in range(len(cand)):
        both = ok[a] & ok; nb = both.sum(1).astype(float); nb[nb < 30] = np.nan
        sa = (X0[a] * both).sum(1); sb = (X0 * both).sum(1); sab = (X0[a] * X0 * both).sum(1)
        cov = sab / nb - sa / nb * sb / nb; va = sa / nb * (1 - sa / nb); vb = sb / nb * (1 - sb / nb)
        with np.errstate(invalid='ignore', divide='ignore'): r2[a] = np.where((va > 0) & (vb > 0), cov ** 2 / (va * vb), 0)
        r2[a, a] = 0
    r2 = np.nan_to_num(r2)
    return cand, [cand[a] for a in range(len(cand)) if (r2[a] >= min_r2).sum() >= min_partners]
def permuted_null(M, fn, seed=0):
    """fn(M) on a copy of M with every column permuted independently across copies (keeps each position's composition, removes the
    link between positions)"""
    rg = np.random.default_rng(seed); Mp = M.copy()
    for c in range(M.shape[1]): Mp[:, c] = rg.permutation(Mp[:, c])
    return fn(Mp)
def single_copy_changes(M, min_copies=30):
    """per position: bases carried by EXACTLY ONE copy (the measure of new changes; flat along the unit in the families tested on
    2026-11-17). Returns (count per position, copies read per position, boolean matrix marking them). Depends on the number of
    copies: compare only at equal numbers of copies."""
    n, L = M.shape; cnt = np.zeros(L, int); read = np.zeros(L, int); mark = np.zeros((n, L), bool)
    for j in range(L):
        col = M[:, j]; ok = col < 4; read[j] = ok.sum()
        if ok.sum() < min_copies: continue
        c = np.bincount(col[ok], minlength=4)
        for b in range(4):
            if c[b] == 1: cnt[j] += 1; mark[:, j] |= (col == b)
    return cnt, read, mark
def rare_changes(M, max_share=0.05, min_copies=30):
    """per position: copies carrying a base held by < max_share of the copies. CAUTION (2026-11-17): this mixes small inherited
    variants with new changes; use single_copy_changes for the mutation process."""
    n, L = M.shape; cnt = np.zeros(L, int); read = np.zeros(L, int)
    for j in range(L):
        col = M[:, j]; ok = col < 4; read[j] = ok.sum()
        if ok.sum() < min_copies: continue
        c = np.bincount(col[ok], minlength=4); cnt[j] = sum(x for x in c if 0 < x < max_share * ok.sum())
    return cnt, read
def differences_from(M, cons):
    """number of positions where each copy differs from a consensus (positions without a base on either side ignored)"""
    return ((M != cons[None, :]) & (M < 4) & (cons[None, :] < 4)).sum(1)
