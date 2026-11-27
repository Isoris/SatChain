"""cutoff_test.py (2026-11-15): are 90 % (letter) and 75 % (family) good cut-offs, and does the linkage rule matter?
Per unit-length stratum where it applies.
1. Chance: decoys of real class consensuses (a) shuffled bases, (b) first-order Markov chain of the same sequence (keeps the
   dinucleotide content, so simple-repeat-like units stay simple). For each decoy, the best identity to ANY real class of the genome
   (same rule as denovo_families.py). false_link(c) = share of decoys whose best real hit is >= c.
2. Sensitivity: synthetic descendants of famtest.py (B_queries.tsv): share with identity to the parent >= c, per divergence.
3. Clustering sweep (founder classes; tree cut at c = 75..97) for average (the build), single and complete linkage: clusters, clusters
   on > 1 array, bp in them, largest cluster, and same-array cohesion = share of class pairs of ONE array (length ratio >= 0.7) that
   fall in one cluster; adjusted Rand index of single / complete against average at the same cut.
   Cut-offs < 75 are not swept (only pairs >= 75 are stored).
Outputs: cutoff_chance.tsv, cutoff_sensitivity.tsv, cutoff_clusters.tsv, decoys.tsv
usage: cutoff_test.py <G> <famtest dir of G> <out dir> [workers=4] [decoys per stratum=250]"""
import sys, os, csv, random, bisect, collections, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft, denovo_families as dn
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); CUTS = list(range(60, 100, 5)) + [97]
def best_hit(item):
    qi, q = item; n = len(q); best = 55.0
    lo = bisect.bisect_left(ft.L, ft.BAND * n); hi = bisect.bisect_right(ft.L, n / ft.BAND)
    for j in range(lo, hi):
        v = ft.pair_id(q, ft.S[j], best)
        if v > best: best = v
    return qi, best
def init_both(seqs):
    ft.init(seqs); dn.init(seqs)
def markov(s, rng):
    t = s + s[0]; nx = collections.defaultdict(list)
    for a, b in zip(t, t[1:]): nx[a].append(b)
    out = [rng.choice(s)]
    while len(out) < len(s): out.append(rng.choice(nx[out[-1]]))
    return ''.join(out)
def ari(a, b):
    """adjusted Rand index of two labelings (same order)"""
    n = len(a); c = collections.Counter(zip(a, b)); ca = collections.Counter(a); cb = collections.Counter(b); c2 = lambda x: x * (x - 1) / 2
    s = sum(c2(v) for v in c.values()); sa = sum(c2(v) for v in ca.values()); sb = sum(c2(v) for v in cb.values()); e = sa * sb / c2(n)
    return (s - e) / ((sa + sb) / 2 - e) if (sa + sb) / 2 != e else 1.0
if __name__ == '__main__':
    G, FT, OUT = sys.argv[1:4]; W = int(sys.argv[4]) if len(sys.argv) > 4 else 4; ND = int(sys.argv[5]) if len(sys.argv) > 5 else 250
    os.makedirs(OUT, exist_ok=True); rng = random.Random(7); t0 = time.time()
    names = [l.rstrip('\n').split('\t')[1] for l in open(f'{FT}/classes.tsv')][1:]; n = len(names); ix = {x: i for i, x in enumerate(names)}
    seqs = [None] * n; cop = [0] * n
    for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
        for r in csv.DictReader(open(d + '/03_array_consensus.tsv'), delimiter='\t'):
            k = r['array_id'] + '|' + r['monomer_class']
            if k in ix: seqs[ix[k]] = r['consensus_sequence'].upper(); cop[ix[k]] = int(r['n_copies_in_class'])
    lens = np.array([len(s) for s in seqs]); strata = [f'{a}-{b - 1}' for a, b in ft.STRATA]
    # ---------- 1. chance
    by = collections.defaultdict(list)
    for i in range(n):
        if 'N' not in seqs[i]: by[ft.stratum(lens[i])].append(i)
    Q = []
    for st in strata:
        for i in rng.sample(by[st], min(ND, len(by[st]))):
            l = list(seqs[i]); rng.shuffle(l); Q.append((st, 'shuffled', i, ''.join(l))); Q.append((st, 'markov1', i, markov(seqs[i], rng)))
    with Pool(W, initializer=init_both, initargs=(seqs,)) as pool:
        res = dict(pool.imap_unordered(best_hit, [(qi, q[3]) for qi, q in enumerate(Q)], chunksize=10))
        print(f'decoys done {(time.time() - t0) / 60:.1f} min', flush=True)
        with open(f'{OUT}/decoys.tsv', 'w', newline='\n') as fh:
            fh.write('length_stratum\tdecoy\tsource_class\tlength_bp\tbest_real_identity\n')
            for qi, (st, ty, i, q) in enumerate(Q): fh.write(f'{st}\t{ty}\t{names[i]}\t{len(q)}\t{round(res[qi], 1) if res[qi] > 55 else "<=55"}\n')
        with open(f'{OUT}/cutoff_chance.tsv', 'w', newline='\n') as fh:
            fh.write('length_stratum\tdecoy\tn\tmedian_best_identity\t' + '\t'.join(f'false_link>={c}' for c in CUTS) + '\n')
            for st in strata:
                for ty in ('shuffled', 'markov1'):
                    v = np.array([res[qi] for qi, q in enumerate(Q) if q[0] == st and q[1] == ty])
                    if len(v): fh.write(f'{st}\t{ty}\t{len(v)}\t{np.median(v):.1f}\t' + '\t'.join(f'{(v >= c).mean():.3f}' for c in CUTS) + '\n')
        # ---------- 2. sensitivity
        B = list(csv.DictReader(open(f'{FT}/B_queries.tsv'), delimiter='\t'))
        with open(f'{OUT}/cutoff_sensitivity.tsv', 'w', newline='\n') as fh:
            fh.write('length_stratum\tdivergence\tn\t' + '\t'.join(f'true_link>={c}' for c in CUTS) + '\n')
            for st in strata:
                for d in sorted({int(r['divergence']) for r in B}):
                    v = np.array([float(r['parent_identity']) for r in B if int(r['divergence']) == d and ft.stratum(int(r['parent_length'])) == st])
                    if len(v): fh.write(f'{st}\t{d}\t{len(v)}\t' + '\t'.join(f'{(v >= c).mean():.3f}' for c in CUTS) + '\n')
        # ---------- 3. clustering sweep on the founders, three linkage rules
        from scipy.cluster.hierarchy import linkage, fcluster
        dn.init(seqs); P = np.load(f'{FT}/pairs75.npy'); pi = P[:, 0].astype(int); pj = P[:, 1].astype(int)
        founders = [i for i in range(n) if names[i].split('|')[1][0] != 'P']; CC = [75, 78, 80, 82, 85, 88, 90, 92, 95, 97]; LK = ('average', 'single', 'complete')
        lab = {(k, c): {} for k in LK for c in CC}; nxt = {(k, c): 0 for k in LK for c in CC}
        for comp in dn.components(founders, pi, pj):
            m = len(comp)
            if m == 1:
                for kc in lab: lab[kc][comp[0]] = nxt[kc]; nxt[kc] += 1
                continue
            comp = sorted(comp); D = np.zeros((m, m), np.float32)
            it = pool.imap_unordered(dn.full_row, [(i, comp) for i in range(m - 1)], chunksize=8) if m > 300 else map(dn.full_row, [(i, comp) for i in range(m - 1)])
            for i, row in it: D[i, i + 1:] = row; D[i + 1:, i] = row
            cd = (100 - D)[np.triu_indices(m, 1)].astype(np.float64); del D
            for k in LK:
                Z = linkage(cd, method=k)
                for c in CC:
                    f = fcluster(Z, 100 - c, 'distance')
                    for x, a in zip(comp, f): lab[(k, c)][x] = nxt[(k, c)] + int(a)
                    nxt[(k, c)] += int(f.max()) + 1
    arr = collections.defaultdict(list)
    for i in founders: arr[names[i].split('|')[0]].append(i)
    same = [(a, b) for v in arr.values() for x, a in enumerate(v) for b in v[x + 1:] if min(lens[a], lens[b]) >= 0.7 * max(lens[a], lens[b])]
    bp = np.array([cop[i] * lens[i] for i in range(n)], np.int64); tot = bp[founders].sum(); sst = np.array([ft.stratum(max(lens[a], lens[b])) for a, b in same])
    with open(f'{OUT}/cutoff_clusters.tsv', 'w', newline='\n') as fh:
        fh.write('linkage\tcutoff\tclusters\tclusters_on_>1_array\tbp_share_in_those\tlargest_cluster_classes\tARI_vs_average\tsame_array_pairs\tsame_array_cohesion\t' + '\t'.join('cohesion_' + s for s in strata) + '\n')
        for k in LK:
            for c in CC:
                L_ = lab[(k, c)]; mem = collections.defaultdict(list)
                for i in founders: mem[L_[i]].append(i)
                multi = [m for m in mem.values() if len({names[i].split('|')[0] for i in m}) > 1]
                coh = np.array([L_[a] == L_[b] for a, b in same])
                fh.write(f'{k}\t{c}\t{len(mem)}\t{len(multi)}\t{sum(bp[m].sum() for m in multi) / tot:.3f}\t{max(len(m) for m in mem.values())}\t'
                         f'{ari([L_[i] for i in founders], [lab[("average", c)][i] for i in founders]):.3f}\t{len(same)}\t{coh.mean():.3f}\t'
                         + '\t'.join(f'{coh[sst == s].mean():.2f}' if (sst == s).any() else 'NA' for s in strata) + '\n')
    print(f'done {(time.time() - t0) / 60:.1f} min')
