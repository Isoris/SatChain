#!/usr/bin/env python3
"""
40_rare_kmer_anchors.py  (v4.5.1 side analysis; SUNK-style rare k-mer anchors
and dotplots, after the macaque T2T practice of anchoring satellite arrays by
singly-unique / very rare long k-mers)

Inside a satellite array almost every short k-mer is repeated, but a long
k-mer (default k = 71) that occurs once is an exact positional landmark.
For two intervals A and B (two arrays, two centromeres, A vs B of the other
subgenome, or A vs itself):

  rare in A        canonical k-mers with count <= --max-local in A (and, with
                   --genome-unique, whose whole-genome count equals their count
                   in A: they occur nowhere else in genome A = SUNK-like)
  rare in B        same for B in its genome
  anchors          rare-in-A k-mers that are also rare-in-B; each anchor gives
                   (pos_A, pos_B, relative orientation)
  self mode        (A == B) k-mers with local count 2..--max-local: points off
                   the diagonal are duplicated segments / higher-order structure

Collinearity: the longest chain of anchors increasing in both coordinates
(same orientation) or increasing/decreasing (opposite), by longest increasing
subsequence; Spearman correlation of anchor positions.

Hashing reuses 20b_genome_kmer_counts.py (64-bit canonical rolling hash,
exact for any k, N-containing windows excluded).

Usage
  40_rare_kmer_anchors.py --genome-a A.fa --region-a chr:s-e [--genome-b B.fa --region-b chr:s-e]
      [--k 71 --k 31 ...] [--max-local 1] [--genome-unique] --out DIR --label NAME
  40_rare_kmer_anchors.py --pairs pairs.tsv --out DIR        (columns: label genome_a region_a genome_b region_b)
Outputs per pair and k: <label>_k<k>_anchors.tsv.gz, <label>_k<k>_dotplot.png;
DIR/40_anchor_summary.tsv (one row per pair x k).
"""
import argparse, csv, gzip, importlib.util, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
spec = importlib.util.spec_from_file_location('kc', os.path.join(HERE, '20b_genome_kmer_counts.py'))
KC = importlib.util.module_from_spec(spec); spec.loader.exec_module(KC)
from faidx_lite import Fai


def parse_region(r):
    c, _, se = r.rpartition(':'); s, e = se.replace(',', '').split('-')
    return c, int(s), int(e)


def hashes_with_strand(seq, k):
    """canonical hash, valid mask and orientation (+1 forward is the canonical, -1 reverse)"""
    codes = KC.COMP[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = len(codes); m = n - k + 1
    if m <= 0: return np.empty(0, np.uint64), np.empty(0, bool), np.empty(0, np.int8)
    c = codes.astype(np.uint64); bad = codes == 255; c[bad] = 0
    with np.errstate(over='ignore'):
        Bp = KC.pow_table(n + 1, KC.B); Bi = KC.pow_table(n + 1, KC.BINV)
        P = np.concatenate(([np.uint64(0)], np.cumsum(c * Bi[:n], dtype=np.uint64)))
        hf = (P[k:k + m] - P[0:m]) * Bp[k - 1:k - 1 + m]
        Q = np.concatenate(([np.uint64(0)], np.cumsum((np.uint64(3) - c) * Bp[:n], dtype=np.uint64)))
        hr = (Q[k:k + m] - Q[0:m]) * Bi[0:m]
    badc = np.concatenate(([0], np.cumsum(bad.astype(np.int64))))
    valid = (badc[k:k + m] - badc[0:m]) == 0
    return np.minimum(hf, hr), valid, np.where(hf <= hr, 1, -1).astype(np.int8)


def genome_counts(genome, query, k, chunk=8_000_000):
    """exact whole-genome occurrence counts of the canonical hashes in `query` (sorted unique)"""
    counts = np.zeros(len(query), dtype=np.int64)
    if len(query) == 0: return counts
    f = indexed(genome)
    # prefilter: a 2^24-bit presence table on the top hash bits; only windows
    # whose bucket is occupied go to the exact binary search
    bits = np.zeros(1 << 24, dtype=bool); bits[(query >> np.uint64(40)).astype(np.int64)] = True
    for chrom in f.idx:
        L = f.length(chrom)
        for c0 in range(0, L, chunk):
            seq = f.fetch(chrom, c0, min(L, c0 + chunk + k - 1))
            if len(seq) < k: break
            codes = KC.COMP[np.frombuffer(seq.encode(), dtype=np.uint8)]
            h, v = KC.window_hashes(codes, k); h = h[v]
            h = h[bits[(h >> np.uint64(40)).astype(np.int64)]]
            if not len(h): continue
            idx = np.searchsorted(query, h); idx[idx >= len(query)] = 0
            hit = query[idx] == h
            if hit.any(): np.add.at(counts, idx[hit], 1)
    return counts


def rare_set(seq, k, max_local, lo_local=1, genome=None):
    """-> dict hash -> (positions array, orientations array) for k-mers with lo<=count<=max"""
    h, v, o = hashes_with_strand(seq, k)
    pos = np.flatnonzero(v); h = h[v]; o = o[v]
    if len(h) == 0: return {}, 0
    uniq, inv, cnt = np.unique(h, return_inverse=True, return_counts=True)
    keep = (cnt >= lo_local) & (cnt <= max_local)
    if genome is not None and keep.any():
        g = genome_counts(genome, uniq[keep], k)
        keep_idx = np.flatnonzero(keep)
        keep[keep_idx[g != cnt[keep]]] = False          # occurs elsewhere in the genome
    sel = keep[inv]
    out = {}
    for hh, p, oo in zip(h[sel].tolist(), pos[sel].tolist(), o[sel].tolist()):
        out.setdefault(hh, []).append((p, oo))
    return out, int(len(uniq))


def lis_length(x):
    """length of the longest strictly increasing subsequence"""
    import bisect
    tails = []
    for v in x:
        i = bisect.bisect_left(tails, v)
        if i == len(tails): tails.append(v)
        else: tails[i] = v
    return len(tails)


def spearman(a, b):
    if len(a) < 3: return float('nan')
    ra = np.argsort(np.argsort(a)); rb = np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1])


def plot(anchors, la, lb, title, path, self_mode):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.4, 6.4), dpi=150)
    if anchors:
        A = np.array(anchors)
        same = A[:, 2] > 0
        ax.scatter(A[same, 0] / 1e3, A[same, 1] / 1e3, s=1.5, c='#1f5fa8', linewidths=0, label='same orientation')
        ax.scatter(A[~same, 0] / 1e3, A[~same, 1] / 1e3, s=1.5, c='#c0392b', linewidths=0, label='opposite orientation')
        ax.legend(loc='upper left', fontsize=7, markerscale=6, frameon=False)
    ax.set_xlim(0, la / 1e3); ax.set_ylim(0, lb / 1e3)
    ax.set_xlabel('A position (kb)'); ax.set_ylabel(('A' if self_mode else 'B') + ' position (kb)')
    ax.set_title(title, fontsize=8)
    ax.set_aspect('auto'); fig.tight_layout(); fig.savefig(path); plt.close(fig)


_SEQ_CACHE = {}
_FA = {}
def indexed(genome):
    """one .fai-indexed handle per genome: region reads seek directly (no whole-file scan)"""
    if genome not in _FA:
        from v4_array_utils import IndexedFASTA
        _FA[genome] = IndexedFASTA(genome)
    return _FA[genome]


def region_seq(genome, region):
    key = (genome, region)
    if key not in _SEQ_CACHE:
        c, s, e = parse_region(region)
        f = indexed(genome); _SEQ_CACHE[key] = f.fetch(c, max(0, s), min(e, f.length(c)))
    return _SEQ_CACHE[key]


def genome_unique_filter(pairs, k, max_local):
    """batch SUNK check: collect locally-rare hashes of every interval per genome,
    scan each genome ONCE, return {(genome, region): set(hashes that occur
    nowhere else in that genome)}"""
    per_genome = {}
    local = {}
    for label, ga, ra, gb, rb in pairs:
        if ga == gb and ra == rb: continue
        for g, r in ((ga, ra), (gb, rb)):
            if (g, r) in local: continue
            R, _ = rare_set(region_seq(g, r), k, max_local)
            local[(g, r)] = {h: len(v) for h, v in R.items()}
            per_genome.setdefault(g, set()).update(R)
    keep = {}
    for g, hs in per_genome.items():
        q = np.array(sorted(hs), dtype=np.uint64)
        cnt = genome_counts(g, q, k)
        gc = dict(zip(q.tolist(), cnt.tolist()))
        for (gg, r), loc in local.items():
            if gg != g: continue
            keep[(gg, r)] = {h for h, n in loc.items() if gc.get(h, 0) == n}
        print(f'    genome-unique check k={k}: {len(q):,} candidate k-mers scanned once in {os.path.basename(g)}', flush=True)
    return keep


def run_pair(label, ga, ra, gb, rb, ks, a, w, gu=None):
    ca, sa, ea = parse_region(ra); cb, sb, eb = parse_region(rb)
    seqA = region_seq(ga, ra); seqB = region_seq(gb, rb)
    self_mode = (ga == gb and ra == rb)
    for k in ks:
        if self_mode:
            RA, nA = rare_set(seqA, k, max(2, a.max_local), lo_local=2, genome=None)
            anchors = []
            for hh, occ in RA.items():
                for i in range(len(occ)):
                    for j in range(len(occ)):
                        if i != j: anchors.append((occ[i][0], occ[j][0], occ[i][1] * occ[j][1]))
            RB, nB = RA, nA
        else:
            RA, nA = rare_set(seqA, k, a.max_local)
            RB, nB = rare_set(seqB, k, a.max_local)
            if a.genome_unique and gu is not None:
                ka, kb = gu[k].get((ga, ra), set()), gu[k].get((gb, rb), set())
                RA = {h: v for h, v in RA.items() if h in ka}; RB = {h: v for h, v in RB.items() if h in kb}
            anchors = []
            for hh in set(RA) & set(RB):
                for pa, oa in RA[hh]:
                    for pb, ob in RB[hh]: anchors.append((pa, pb, oa * ob))
        anchors.sort()
        same = [x for x in anchors if x[2] > 0]; opp = [x for x in anchors if x[2] < 0]
        chain_same = lis_length([x[1] for x in same]) if same else 0
        chain_opp = lis_length([-x[1] for x in opp]) if opp else 0
        rho = spearman(np.array([x[0] for x in anchors]), np.array([x[1] for x in anchors])) if anchors else float('nan')
        base = os.path.join(a.out, f'{label}_k{k}')
        with gzip.open(base + '_anchors.tsv.gz', 'wt') as fh:
            fh.write('pos_a\tpos_b\trelative_orientation\n')
            for x in anchors: fh.write(f'{sa + x[0]}\t{sb + x[1]}\t{"+" if x[2] > 0 else "-"}\n')
        title = (f'{label}  k={k}  ' + ('self: rare repeated k-mers (count 2-%d)' % max(2, a.max_local) if self_mode else
                 f'rare (count<={a.max_local}{", genome-unique" if a.genome_unique else ""}) shared k-mers') +
                 f'\nA {ca}:{sa}-{ea}' + ('' if self_mode else f'   B {cb}:{sb}-{eb}') + f'   anchors={len(anchors)}')
        plot(anchors, ea - sa, eb - sb, title, base + '_dotplot.png', self_mode)
        w.writerow([label, k, ga, ra, gb, rb, int(self_mode), len(RA), len(RB), len(anchors), len(same), len(opp),
                    chain_same, chain_opp, round(max(chain_same, chain_opp) / max(1, len(anchors)), 4) if anchors else 'NA',
                    round(rho, 4) if rho == rho else 'NA', round(len(anchors) / max(1, ea - sa) * 1e3, 4)])
        print(f'    {label} k={k}: rare A={len(RA):,} B={len(RB):,} anchors={len(anchors):,} '
              f'chain same/opp={chain_same}/{chain_opp} rho={rho:.3f}' if rho == rho else
              f'    {label} k={k}: rare A={len(RA):,} B={len(RB):,} anchors={len(anchors):,}', flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genome-a'); ap.add_argument('--region-a'); ap.add_argument('--genome-b'); ap.add_argument('--region-b')
    ap.add_argument('--label', default='pair'); ap.add_argument('--pairs', help='TSV: label genome_a region_a genome_b region_b')
    ap.add_argument('--k', type=int, action='append'); ap.add_argument('--max-local', type=int, default=1)
    ap.add_argument('--genome-unique', action='store_true', help='require whole-genome count == local count (SUNK-like)')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    ks = a.k or [71]
    os.makedirs(a.out, exist_ok=True)
    pairs = []
    if a.pairs:
        for r in csv.DictReader(open(a.pairs), delimiter='\t'): pairs.append((r['label'], r['genome_a'], r['region_a'], r['genome_b'], r['region_b']))
    else:
        pairs.append((a.label, a.genome_a, a.region_a, a.genome_b or a.genome_a, a.region_b or a.region_a))
    summ = os.path.join(a.out, '40_anchor_summary.tsv'); new = not os.path.exists(summ)
    with open(summ, 'a', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        if new:
            w.writerow(['label', 'k', 'genome_a', 'region_a', 'genome_b', 'region_b', 'self_mode', 'n_rare_kmers_a', 'n_rare_kmers_b',
                        'n_anchors', 'n_same_orientation', 'n_opposite_orientation', 'longest_collinear_chain_same', 'longest_collinear_chain_opposite',
                        'collinear_fraction', 'spearman_rho', 'anchors_per_kb_a'])
        gu = {k: genome_unique_filter(pairs, k, a.max_local) for k in ks} if a.genome_unique else None
        for p in pairs: run_pair(*p, ks, a, w, gu)


if __name__ == '__main__':
    main()
