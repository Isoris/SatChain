#!/usr/bin/env python3
"""03c_architecture.py (SatChain v4.9 pilot, 2026-11-20; author decision): provisional ARCHITECTURE of each step-02 array and of its
primitive-motif blocks, written next to the step-03 tables (03_architecture.tsv). Step 03 resolves units; this companion describes the
architecture with features measured on the genome sequence, so that compound repeats are a classification layer of their own (it does not
change families, tiles or runs; step 56 validates continuity; the catalogue assigns the final label downstream).
Features (per array and per block):
  H2_100bp, H2_500bp   median dinucleotide entropy of 100- and 500-bp windows (4 bits = all 16 dinucleotides equal; a descriptor: it
                       flags simple sequence, it cannot detect a complex tandem unit)
  primitive_motif      canonical 1-6 bp motif whose tracts (s[i] == s[i+p] over >= max(12, 4p) bp) cover most of the array
  primitive_fraction   share of the array (block) in tracts of that motif
  blocks               tracts of the motif joined across gaps <= 40 bp, kept when >= 300 bp
  interruptions        5-40 bp gaps between tracts of a block; recurring = clusters of >= 2 interruptions of the block at >= 80 % global
                       identity (length ratio >= 0.8); element_families = consensus (most frequent member) of clusters with >= 3 copies
  architecture_candidate (block): simple (< 1 interruption per kb), compound (a recurring cluster of >= 3 copies), interrupted (other)
                       (array): the block label covering most bp when primitive_fraction >= 0.5; complex_monomer when the array's library
                       classes are not primitive (copy-weighted primitive share < 0.85) and primitive_fraction < 0.2; else unresolved
  element_order_supported  pending (tested downstream: compound scan order test)
  unit_reduction       outcome of the hidden-multiple step for the array (applied / not_reduced_primitive / not_reduced_weak / ... / none)
usage: 03c_architecture.py --genome <fa> --out <step-03 folder>   (reads 02_satellite_arrays.tsv, 03_array_consensus.tsv, 03_unit_reduction.tsv)"""
import sys, os, csv, math, argparse, collections
import numpy as np
import edlib
csv.field_size_limit(1 << 30)
LONG, MINBLOCK, MATCH = 40, 300, 80.0
COLS = ['scope', 'array_id', 'chrom', 'start_0based', 'end', 'length_bp', 'H2_100bp', 'H2_500bp', 'primitive_motif', 'primitive_fraction',
        'blocks', 'interruptions_per_kb', 'recurring_clusters', 'largest_cluster', 'element_families', 'architecture_candidate',
        'element_order_supported', 'unit_reduction']


class Fai:
    def __init__(self, fa):
        self.fh = open(fa, 'rb'); self.idx = {}
        for l in open(fa + '.fai'):
            f = l.split('\t'); self.idx[f[0]] = (int(f[1]), int(f[2]), int(f[3]), int(f[4]))
    def get(self, c, s, e):
        L, off, lb, lw = self.idx[c]; s = max(0, s); e = min(L, e)
        if e <= s: return ''
        a = off + (s // lb) * lw + s % lb; b = off + ((e - 1) // lb) * lw + (e - 1) % lb + 1
        self.fh.seek(a); return self.fh.read(b - a).decode().replace('\n', '').replace('\r', '').upper()


def rc(s): return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


def canon(m):
    r = rc(m); return min([m[i:] + m[:i] for i in range(len(m))] + [r[i:] + r[:i] for i in range(len(r))])


def H2(q):
    c = collections.Counter(q[i:i + 2] for i in range(len(q) - 1)); n = sum(c.values())
    return -sum(v / n * math.log2(v / n) for v in c.values()) if n else float('nan')


def med_H(s, w):
    if len(s) < w: return round(H2(s), 2) if len(s) > 1 else float('nan')
    return round(float(np.median([H2(s[i:i + w]) for i in range(0, len(s) - w + 1, w // 2)])), 2)


def tracts(s):
    """all tracts of every 1-6 bp period -> {canonical motif: [(start, end)]}"""
    out = collections.defaultdict(list); L = len(s)
    for p in range(1, 7):
        mn = max(12, 4 * p); i = 0
        while i < L - p:
            if s[i] != s[i + p]: i += 1; continue
            j = i
            while j < L - p and s[j] == s[j + p]: j += 1
            e = j + p
            if e - i >= mn:
                m = s[i:i + p]
                if len(set(m)) > 1 or p == 1:
                    from_p = min(q for q in range(1, p + 1) if p % q == 0 and m[:q] * (p // q) == m)   # primitive of the motif
                    out[canon(m[:from_p])].append((i, e))
            i = max(e - p, i + 1)
    return out


def merge(iv):
    iv = sorted(iv); o = []
    for s, e in iv:
        if o and s <= o[-1][1]: o[-1][1] = max(o[-1][1], e)
        else: o.append([s, e])
    return o


def gid(a, b):
    if not a or not b or min(len(a), len(b)) / max(len(a), len(b)) < 0.8: return 0.0
    return 100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b)))


def clusters(seqs):
    par = list(range(len(seqs)))
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i in range(len(seqs)):
        for j in range(i + 1, len(seqs)):
            if f(i) != f(j) and gid(seqs[i], seqs[j]) >= MATCH: par[f(i)] = f(j)
    g = collections.defaultdict(list)
    for i in range(len(seqs)): g[f(i)].append(i)
    return [v for v in g.values() if len(v) >= 2]


def block_rows(aid, chrom, X0, s, iv):
    rows = []; bl = []
    for t in merge(iv):
        if bl and t[0] - bl[-1][-1][1] <= LONG: bl[-1].append(t)
        else: bl.append([t])
    for b in bl:
        a, e = b[0][0], b[-1][1]
        if e - a < MINBLOCK: continue
        ints = [s[x[1]:y[0]] for x, y in zip(b, b[1:]) if 5 <= y[0] - x[1] <= LONG]
        cl = clusters(ints); big = max((len(c) for c in cl), default=0)
        fams = [collections.Counter(ints[i] for i in c).most_common(1)[0][0] for c in sorted(cl, key=len, reverse=True) if len(c) >= 3][:3]
        cov = sum(t[1] - t[0] for t in b) / (e - a); dens = 1000 * len(ints) / (e - a)
        arch = 'compound' if big >= 3 else 'simple' if dens < 1 else 'interrupted'
        rows.append(['block', aid, chrom, X0 + a, X0 + e, e - a, med_H(s[a:e], 100), med_H(s[a:e], 500), '', round(cov, 3), 1, round(dens, 2), len(cl), big,
                     ','.join(fams) or 'none', arch, 'pending' if arch == 'compound' else 'NA', ''])
    return rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--genome', required=True); ap.add_argument('--out', required=True); a = ap.parse_args()
    fa = Fai(a.genome); arr = list(csv.DictReader(open(os.path.join(a.out, '02_satellite_arrays.tsv')), delimiter='\t'))
    cons = collections.defaultdict(list)
    p = os.path.join(a.out, '03_array_consensus.tsv')
    for r in (csv.DictReader(open(p), delimiter='\t') if os.path.exists(p) else []): cons[r['array_id']].append(r)
    red = collections.defaultdict(list); p = os.path.join(a.out, '03_unit_reduction.tsv')
    for r in (csv.DictReader(open(p), delimiter='\t') if os.path.exists(p) else []): red[r['array_id']].append(r['decision'])
    w = csv.writer(open(os.path.join(a.out, '03_architecture.tsv'), 'w', newline=''), delimiter='\t', lineterminator='\n'); w.writerow(COLS)
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    for r in arr:
        aid, ch, X0, X1 = r['array_id'], r['chrom'], int(r['start_0based']), int(r['end']); s = fa.get(ch, X0, X1)
        if not s: continue
        tr = tracts(s); cov = {m: sum(e - b for b, e in merge(v)) for m, v in tr.items()}
        mot = max(cov, key=cov.get) if cov else ''; pf = cov.get(mot, 0) / len(s)
        brows = block_rows(aid, ch, X0, s, tr.get(mot, [])) if mot else []
        for b in brows: b[8] = mot
        wsum = sum(float(c['n_copies_in_class'] or 0) for c in cons[aid]) or 1.0
        lib_prim = sum(float(c['n_copies_in_class'] or 0) * _prim(c['consensus_sequence'].upper()) for c in cons[aid]) / wsum if cons[aid] else float('nan')
        if pf >= 0.5 and brows:
            by = collections.Counter()
            for b in brows: by[b[15]] += b[5]
            arch = by.most_common(1)[0][0]
        elif pf < 0.2 and lib_prim == lib_prim and lib_prim < 0.85: arch = 'complex_monomer'
        else: arch = 'unresolved'
        nint = sum(b[11] * b[5] / 1000 for b in brows); blen = sum(b[5] for b in brows)
        fams = [f for b in brows for f in b[14].split(',') if f != 'none'][:5]
        ur = ','.join(sorted(set(red[aid]))) if red[aid] else 'none'
        w.writerow(['array', aid, ch, X0, X1, X1 - X0, med_H(s, 100), med_H(s, 500), mot, round(pf, 3), len(brows), round(1000 * nint / blen, 2) if blen else 0,
                    sum(b[12] for b in brows), max((b[13] for b in brows), default=0), ','.join(fams) or 'none', arch,
                    'pending' if arch == 'compound' or any(b[15] == 'compound' for b in brows) else 'NA', ur])
        for b in brows: b[17] = ur; w.writerow(b)
    print('written', os.path.join(a.out, '03_architecture.tsv'), flush=True)


def _prim(q):
    best = 0.0
    for p in range(1, 7):
        if len(q) > p: best = max(best, sum(1 for i in range(len(q) - p) if q[i] == q[i + p]) / (len(q) - p))
    return best


if __name__ == '__main__': main()
