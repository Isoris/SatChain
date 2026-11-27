"""famtest.py (2026-11-15): test for the de novo family / letter step. Which measure finds the right partner of a monomer class
consensus: composition (circular canonical k-mer profile, Hellinger distance), circular identity (edlib, as v4.5 step 04), or
composition as a shortlist followed by identity?
Objects: all class consensuses of one genome (out/ + new03_<G>/ of the fresh run), N > 10 % dropped.
Identity of a pair = 100 * (1 - edit / len(longer)), the longer one aligned as an infix of the doubled shorter one, both strands;
pairs with length ratio < 0.7 are not compared (they cannot reach 75 %; higher-order units are a later step).
Part A (real pairs): every pair with identity >= 75 is stored. For each such pair: rank of the partner among the composition
  neighbours (same length band). For each class: is its nearest composition neighbour related by identity?
Part B (synthetic truth): parents sampled over unit-length strata, mutated at known divergence (80 % substitutions, 10 % insertions,
  10 % deletions), random rotation and strand. Acceptable answer = the parent or a real class >= 90 % identical to the parent.
Outputs in <out>/: pairs75.npy, A_shortlist_recall.tsv, A_nearest_neighbour.tsv, B_synthetic.tsv, B_queries.tsv, famtest_summary.txt
usage: famtest.py <G> <out_dir> [workers=4] [n_parents=1000] [seed=1]"""
import sys, os, random, itertools, time, bisect
import numpy as np, edlib
from multiprocessing import Pool
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
COMP = str.maketrans('ACGTN', 'TGCAN')
def rc(s): return s.translate(COMP)[::-1]
BAND = 0.7; KS = (3, 4, 5); TOPK = (1, 5, 20, 50, 100); DIVS = (2, 5, 10, 15, 20, 25, 30)
STRATA = ((8, 30), (30, 45), (45, 80), (80, 200), (200, 600), (600, 5000))
def stratum(n):
    for a, b in STRATA:
        if a <= n < b: return f'{a}-{b - 1}'
    return 'other'
def read_fa(p):
    out = []
    for l in open(p):
        l = l.rstrip('\r\n')
        if l.startswith('>'): out.append([l[1:].split()[0], []])
        elif l: out[-1][1].append(l.upper())
    return [(h, ''.join(s)) for h, s in out]
KIDX = {}
for k in (1, 2, 3, 4, 5):
    c = sorted({min(''.join(x), rc(''.join(x))) for x in itertools.product('ACGT', repeat=k)}); KIDX[k] = {m: i for i, m in enumerate(c)}
def profile(s, k):
    """circular canonical k-mer frequencies (rotation- and strand-invariant), square-rooted for Hellinger"""
    v = np.zeros(len(KIDX[k]), np.float32); t = s + s[:k - 1]; ix = KIDX[k]
    for i in range(len(s)):
        m = t[i:i + k]; j = ix.get(m)
        if j is None: j = ix.get(rc(m))
        if j is not None: v[j] += 1
    tot = v.sum()
    return np.sqrt(v / tot) if tot else v
def profiles(seqs, ks):
    return np.hstack([np.vstack([profile(s, k) for s in seqs]) / np.sqrt(len(ks)) for k in ks])
def hell(A, B):
    return np.sqrt(np.clip(1 - A @ B.T, 0, None))
# ---------- identity workers
S = []; L = []
def init(seqs):
    global S, L
    S = seqs; L = [len(s) for s in S]
def pair_id(a, b, floor):
    """identity (%) of two sequences, or -1 when below floor"""
    q, t = (a, b) if len(a) >= len(b) else (b, a); n = len(q)
    if len(t) < BAND * n: return -1.0
    k = int(n * (1 - floor / 100)); best = -1
    for tt in (t + t, rc(t) + rc(t)):
        r = edlib.align(q, tt, mode='HW', k=k)['editDistance']
        if r >= 0 and (best < 0 or r < best): best = r; k = r
    return 100 * (1 - best / n) if best >= 0 else -1.0
def row_pairs(i):
    """real pairs (i, j > i) with identity >= 75; S sorted by length ascending"""
    out = []; hi = bisect.bisect_right(L, L[i] / BAND)
    for j in range(i + 1, hi):
        v = pair_id(S[i], S[j], 75)
        if v >= 0: out.append((i, j, v))
    return out
def syn_query(item):
    """parent identity, then the best other real class that is at least as good"""
    qi, q, par = item; n = len(q)
    pid = pair_id(q, S[par], 40); best = (pid if pid >= 0 else 40.0, -1)
    lo = bisect.bisect_left(L, BAND * n); hi = bisect.bisect_right(L, n / BAND)
    for j in range(lo, hi):
        if j == par: continue
        v = pair_id(q, S[j], best[0])
        if v >= best[0]: best = (v, j)
    return qi, pid, best[1], best[0] if best[1] >= 0 else -1.0
def mutate(s, d, rng):
    out = []
    for ch in s:
        if rng.random() < d:
            x = rng.random()
            if x < 0.8: out.append(rng.choice([c for c in 'ACGT' if c != ch]))
            elif x < 0.9: out.append(ch); out.append(rng.choice('ACGT'))
        else: out.append(ch)
    t = ''.join(out) or s; r = rng.randrange(len(t)); t = t[r:] + t[:r]
    return rc(t) if rng.random() < 0.5 else t
if __name__ == '__main__':
    G, OUT = sys.argv[1:3]; W = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    NP_ = int(sys.argv[4]) if len(sys.argv) > 4 else 1000; rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
    os.makedirs(OUT, exist_ok=True); t0 = time.time(); log = open(os.path.join(OUT, 'famtest_summary.txt'), 'w')
    def say(*a):
        m = ' '.join(str(x) for x in a); print(m, flush=True); log.write(m + '\n'); log.flush()
    recs = read_fa(f'{R}/out/fClaHyb_{G}_satellites/class_consensus.fa') + read_fa(f'{R}/new03_{G}/class_consensus.fa')
    recs = [(h, s) for h, s in recs if len(s) >= 8 and s.count('N') <= 0.10 * len(s)]
    recs.sort(key=lambda x: len(x[1])); names = [h for h, _ in recs]; seqs = [s for _, s in recs]; n = len(seqs)
    lens = np.array([len(s) for s in seqs]); say(f'{G}: {n} class consensuses, median length {int(np.median(lens))} bp')
    with open(os.path.join(OUT, 'classes.tsv'), 'w', newline='\n') as fh:
        fh.write('idx\tclass\tlength\n'); [fh.write(f'{i}\t{names[i]}\t{lens[i]}\n') for i in range(n)]
    P = {f'k{k}': profiles(seqs, (k,)) for k in KS}; P['k3+4+5'] = profiles(seqs, (3, 4, 5)); MEAS = list(P)
    # ---------- Part A: real pairs
    pf = os.path.join(OUT, 'pairs75.npy')
    if os.path.exists(pf): pairs = np.load(pf)
    else:
        acc = []
        with Pool(W, initializer=init, initargs=(seqs,)) as p:
            for k, r in enumerate(p.imap_unordered(row_pairs, range(n), chunksize=20), 1):
                acc.extend(r)
                if k % 2000 == 0: say(f'  pairs: {k}/{n} rows, {len(acc)} pairs >= 75, {(time.time() - t0) / 60:.1f} min')
        pairs = np.array(acc, np.float32).reshape(-1, 3); np.save(pf, pairs)
    pi = pairs[:, 0].astype(int); pj = pairs[:, 1].astype(int); pv = pairs[:, 2]
    say(f'real pairs >= 75: {len(pv)}; >= 90: {int((pv >= 90).sum())}; classes with a partner >= 75: {len(set(pi) | set(pj))}, >= 90: {len(set(pi[pv >= 90]) | set(pj[pv >= 90]))}')
    part = [dict() for _ in range(n)]
    for a, b, v in zip(pi, pj, pv): part[a][b] = v; part[b][a] = v
    lo_ = np.searchsorted(lens, BAND * lens, 'left'); hi_ = np.searchsorted(lens, lens / BAND, 'right')
    rk = {m: [] for m in MEAS}; nn = {m: np.full(n, -1) for m in MEAS}       # rank of each partner; nearest composition neighbour
    for m in MEAS:
        A = P[m]
        for c0 in range(0, n, 500):
            D = hell(A[c0:c0 + 500], A)
            for x in range(D.shape[0]):
                i = c0 + x; d = D[x, lo_[i]:hi_[i]].copy(); d[i - lo_[i]] = np.inf
                if len(d) > 1: nn[m][i] = lo_[i] + int(np.argmin(d))
                for j, v in part[i].items():
                    if lo_[i] <= j < hi_[i]: rk[m].append((i, v, int((d < d[j - lo_[i]]).sum()) + 1))
    with open(os.path.join(OUT, 'A_shortlist_recall.tsv'), 'w', newline='\n') as fh:
        fh.write('measure\tlevel\tlength_stratum\tn_pairs_directed\t' + '\t'.join(f'in_top{k}' for k in TOPK) + '\n')
        for m in MEAS:
            a = np.array(rk[m], np.float64)
            for lev, sel in (('letter>=90', a[:, 1] >= 90), ('family75-90', a[:, 1] < 90)):
                for st in ['all'] + [f'{x}-{y - 1}' for x, y in STRATA]:
                    s2 = sel if st == 'all' else sel & np.array([stratum(lens[int(i)]) == st for i in a[:, 0]])
                    if s2.sum(): fh.write(f'{m}\t{lev}\t{st}\t{int(s2.sum())}\t' + '\t'.join(f'{(a[s2, 2] <= k).mean():.4f}' for k in TOPK) + '\n')
    with open(os.path.join(OUT, 'A_nearest_neighbour.tsv'), 'w', newline='\n') as fh:
        fh.write('measure\tlength_stratum\tn_classes\tnn_identity>=90\tnn_identity75-90\tnn_identity<75\tclasses_with_partner>=75\tof_those_nn_is_partner\n')
        for m in MEAS:
            for st in ['all'] + [f'{x}-{y - 1}' for x, y in STRATA]:
                ids = [i for i in range(n) if nn[m][i] >= 0 and (st == 'all' or stratum(lens[i]) == st)]
                if not ids: continue
                v = np.array([part[i].get(nn[m][i], 0) for i in ids]); hp = np.array([len(part[i]) > 0 for i in ids])
                fh.write(f'{m}\t{st}\t{len(ids)}\t{(v >= 90).mean():.4f}\t{((v >= 75) & (v < 90)).mean():.4f}\t{(v < 75).mean():.4f}\t{int(hp.sum())}\t{(v[hp] >= 75).mean() if hp.sum() else 0:.4f}\n')
    say(f'part A done, {(time.time() - t0) / 60:.1f} min')
    # ---------- Part B: synthetic truth
    by = {}
    for i in range(n): by.setdefault(stratum(lens[i]), []).append(i)
    per = NP_ // len(STRATA); parents = []
    for st in by:
        if st != 'other': parents += rng.sample(by[st], min(per, len(by[st])))
    Q = [(qi, mutate(seqs[p], d / 100, rng), p, d) for qi, (p, d) in enumerate((p, d) for p in parents for d in DIVS)]
    say(f'synthetic: {len(parents)} parents x {len(DIVS)} divergences = {len(Q)} queries')
    res = {}
    with Pool(W, initializer=init, initargs=(seqs,)) as p:
        for k, (qi, pid, bj, bv) in enumerate(p.imap_unordered(syn_query, [(q[0], q[1], q[2]) for q in Q], chunksize=10), 1):
            res[qi] = (pid, bj, bv)
            if k % 1000 == 0: say(f'  synthetic: {k}/{len(Q)}, {(time.time() - t0) / 60:.1f} min')
    qseq = [q[1] for q in Q]; ql = np.array([len(s) for s in qseq])
    crank = {}
    for m in MEAS:
        ks = tuple(int(x) for x in m[1:].split('+')); QP = profiles(qseq, ks); out = []
        for c0 in range(0, len(Q), 500):
            D = hell(QP[c0:c0 + 500], P[m])
            for x in range(D.shape[0]):
                qi = c0 + x; par = Q[qi][2]; lo = np.searchsorted(lens, BAND * ql[qi], 'left'); hi = np.searchsorted(lens, ql[qi] / BAND, 'right')
                ok = [j for j in [par] + [j for j, v in part[par].items() if v >= 90] if lo <= j < hi]
                d = D[x, lo:hi]
                out.append(int((d < min(D[x, j] for j in ok)).sum()) + 1 if ok else 10 ** 9)
        crank[m] = np.array(out)
    with open(os.path.join(OUT, 'B_queries.tsv'), 'w', newline='\n') as fh:
        fh.write('query\tparent\tparent_length\tdivergence\tparent_identity\tbest_other\tbest_other_identity\tidentity_ok\t' + '\t'.join(f'comp_rank_{m}' for m in MEAS) + '\n')
        rows = []
        for qi, s, par, d in Q:
            pid, bj, bv = res[qi]; ok = bj < 0 or part[par].get(bj, 0) >= 90
            rows.append((par, d, pid, ok) + tuple(crank[m][qi] for m in MEAS))
            fh.write(f'{qi}\t{names[par]}\t{lens[par]}\t{d}\t{pid:.1f}\t{names[bj] if bj >= 0 else "none"}\t{bv:.1f}\t{int(ok)}\t' + '\t'.join(str(crank[m][qi]) for m in MEAS) + '\n')
    rows = np.array(rows, np.float64); st_of = np.array([stratum(lens[int(p)]) for p in rows[:, 0]])
    with open(os.path.join(OUT, 'B_synthetic.tsv'), 'w', newline='\n') as fh:
        fh.write('length_stratum\tdivergence\tn\tmedian_parent_identity\tparent_identity>=90\tparent_identity>=75\tidentity_top1_ok\t'
                 + '\t'.join(f'comp_{m}_top1\tcomp_{m}_top20\tcomp_{m}_top100' for m in MEAS) + '\tcombined_k4_top20\tcombined_k4_top100\n')
        for st in ['all'] + [f'{x}-{y - 1}' for x, y in STRATA]:
            for d in DIVS:
                s2 = (rows[:, 1] == d) & ((st_of == st) if st != 'all' else True)
                if not s2.sum(): continue
                r = rows[s2]; c4 = r[:, 4 + MEAS.index('k4')]
                fh.write(f'{st}\t{d}\t{len(r)}\t{np.median(r[:, 2]):.1f}\t{(r[:, 2] >= 90).mean():.3f}\t{(r[:, 2] >= 75).mean():.3f}\t{r[:, 3].mean():.3f}\t'
                         + '\t'.join(f'{(r[:, 4 + x] <= 1).mean():.3f}\t{(r[:, 4 + x] <= 20).mean():.3f}\t{(r[:, 4 + x] <= 100).mean():.3f}' for x in range(len(MEAS)))
                         + f'\t{((r[:, 3] > 0) & (c4 <= 20)).mean():.3f}\t{((r[:, 3] > 0) & (c4 <= 100)).mean():.3f}\n')
    say(f'done, {(time.time() - t0) / 60:.1f} min')
