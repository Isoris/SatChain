"""eh_e71_core.py (2026-11-23) - Part A building blocks for the E71 array_architecture_test (rules fixed in
RESULTS/PREDECLARATION_E71_array_test_2026-11-23.txt). Mac_SAT01513, C_mac_LG22, compounds_v4 block 9607.
All work is done in the AC reading (reverse complement of the genome + strand); helpers map back to genome coordinates."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from eh_common import *

LG = 'C_mac_LG22'
R0, R1 = 368900, 373650                      # genome + strand region [R0, R1)
JUNCTIONS_G = (369160, 369998, 370522, 371335, 372354)   # compounds_v4 Mac_module_boundaries block 9607 (47 bp each)
JLEN = 47
MODULES_G = ((368996, 369160), (369207, 369998), (370045, 370522), (370569, 371335), (371382, 372354), (372401, 373543))
JUNCTION_SEQ_G = 'GGTGTGTGTGAGACGTGTGTACTGTATGTGCGTAACGTGTGTGTAAC'
E71 = 'GTTACACACATACAGTACACACGT'; CORE = E71[10:]; CORE_OFF = 10; ELEN = 24
COL_LO, COL_HI = -6, 44                      # columns -6..+43 from unit start
NCOL = COL_HI - COL_LO
GAP = 1.0
BASES = 'ACGT'


def g2a(g):  # genome coordinate (0-based) of a base -> AC-reading index
    return R1 - 1 - g


def ivl_g2a(s, e):  # genome half-open [s, e) -> AC-reading half-open
    return R1 - e, R1 - s


def a2g_start(a, length):  # AC-reading [a, a+length) -> genome start0
    return R1 - a - length


def load_region():
    chrom = Fai('Mac').chrom(LG).decode()
    return rc(chrom[R0:R1])


def real_layout():
    juncs = sorted(ivl_g2a(b, b + JLEN) for b in JUNCTIONS_G)
    mods = sorted(ivl_g2a(s, e) for s, e in MODULES_G)
    return mods, juncs


def scan_units(A, maxmm=2):
    """core matches (<= maxmm mismatches), greedy non-overlapping by mismatch count; returns sorted unit starts (anchor - 10)"""
    c = np.frombuffer(CORE.encode(), dtype=np.uint8); a = np.frombuffer(A.encode(), dtype=np.uint8)
    L = len(c); W = np.lib.stride_tricks.sliding_window_view(a, L)
    mm = (W != c[None, :]).sum(axis=1)
    hits = sorted((int(m), int(i)) for i, m in enumerate(mm) if m <= maxmm)
    taken = []
    for m, i in hits:
        if all(abs(i - j) >= L for j in taken): taken.append(i)
    return sorted(i - CORE_OFF for i in taken)


def tokens(A, starts, juncs, jseq_a):
    """unit list -> dict arrays: start, is_J (unit inside a junction with identity >= 0.85 to the junction consensus)"""
    isJ = []
    for s in starts:
        j = next(((a, b) for a, b in juncs if a - 6 <= s + CORE_OFF < b), None)
        if j is None: isJ.append(False); continue
        seg = A[j[0]:j[1]]; ident = sum(1 for x, y in zip(seg, jseq_a) if x == y) / max(len(jseq_a), 1)
        isJ.append(ident >= 0.85)
    return np.array(starts), np.array(isJ)


def states(A, starts, lo_mask=None, hi_mask=None):
    """(n, NCOL) base codes, -1 missing. Columns = unit start + COL_LO .. + COL_HI-1. Optional per-unit masks (absolute AC coords)."""
    n = len(starts); X = np.full((n, NCOL), -1, dtype=np.int8)
    code = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
    for k, s in enumerate(starts):
        for c in range(NCOL):
            p = s + COL_LO + c
            if 0 <= p < len(A) and A[p] in code:
                if lo_mask is not None and (p < lo_mask[k] or p >= hi_mask[k]): continue
                X[k, c] = code[A[p]]
    return X


def pair_scores(X, isJ, tract, use_var=True, use_tract=True):
    """centred pair-score matrix (n, n) per the predeclared rule"""
    n = len(X); E = ~isJ
    O = np.zeros((n, NCOL, 4), dtype=np.float32)
    ok = X >= 0
    O[np.nonzero(ok)[0], np.nonzero(ok)[1], X[ok]] = 1
    XE = O[E]
    cnt = XE.sum(axis=0)                                  # (NCOL, 4)
    cons = cnt.argmax(axis=1)
    nE = int(E.sum())
    inf = (cnt >= 2) & (cnt <= nE - 2)
    inf[np.arange(NCOL), cons] = False
    F = O * inf[None, :, :]
    Ff = F.reshape(n, -1); f = F.sum(axis=2); o = ok.astype(np.float32)
    shared = Ff @ Ff.T
    differ = f @ o.T + o @ f.T - f @ f.T - shared
    S = np.zeros((n, n), dtype=np.float64)
    if use_var: S += shared - 0.5 * differ
    if use_tract:
        t = np.asarray(tract, float)
        tm = np.abs(t[:, None] - t[None, :]) <= 2
        tm &= ~np.isnan(t)[:, None] & ~np.isnan(t)[None, :]
        S += 0.5 * tm
    JJ = isJ[:, None] & isJ[None, :]; JE = isJ[:, None] ^ isJ[None, :]
    S[JJ] = 3.0; S[JE] = -1.0
    iu = np.triu_indices(n, 1)
    S = S - S[iu].mean()
    return S


def tracts(starts, ends):
    t = np.full(len(starts), np.nan)
    o = np.argsort(starts)
    for a, b in zip(o[:-1], o[1:]): t[a] = starts[b] - ends[a]
    return t


def sw_split_batch(S):
    """S (N, n, n) -> best non-overlapping local alignment score per draw: max over m of SW(rows 0..m-1, cols m..n-1)"""
    N, n, _ = S.shape; best = np.zeros(N)
    for m in range(1, n):
        w = n - m; jj = np.arange(w) * GAP
        H = np.zeros((N, w))
        for i in range(m):
            s = S[:, i, m:]
            diag = np.concatenate([np.zeros((N, 1)), H[:, :-1]], axis=1) + s
            D = np.maximum(0, np.maximum(diag, H - GAP))
            H = np.maximum.accumulate(D + jj, axis=1) - jj
            best = np.maximum(best, H.max(axis=1))
    return best


def sw_traceback(S):
    """single matrix: best split, aligned pairs (i, j) of the best non-overlapping local alignment"""
    n = len(S); bestv, bestm, bestH = -1, None, None
    for m in range(1, n):
        a = np.arange(m); b = np.arange(m, n)
        H = np.zeros((m + 1, n - m + 1))
        for i in range(1, m + 1):
            for j in range(1, n - m + 1):
                H[i, j] = max(0, H[i - 1, j - 1] + S[a[i - 1], b[j - 1]], H[i - 1, j] - GAP, H[i, j - 1] - GAP)
        if H.max() > bestv: bestv, bestm, bestH = H.max(), m, H.copy()
    m = bestm; H = bestH; i, j = np.unravel_index(H.argmax(), H.shape); pairs = []
    while i > 0 and j > 0 and H[i, j] > 0:
        if abs(H[i, j] - (H[i - 1, j - 1] + S[i - 1, m + j - 1])) < 1e-9: pairs.append((i - 1, m + j - 1)); i -= 1; j -= 1
        elif abs(H[i, j] - (H[i - 1, j] - GAP)) < 1e-9: i -= 1
        else: j -= 1
    return float(bestv), m, pairs[::-1]


def module_of(pos, mods):
    for k, (a, b) in enumerate(mods):
        if a <= pos < b: return k
    return -1
