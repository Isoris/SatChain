"""p3_05_dispersed.py (2026-11-17, pattern 3): copies of the spacer parts along the chromosomes of both genomes (streamed, no BLAST).
Input: parts.fa / parts.tsv of p3_03. Parts used: >= 200 bp, found in >= 3 loci, low-complexity share <= 0.3, satellite monomer identity < 0.70.
Search: each chromosome is read in 1-Mb chunks through the .fai (20-kb overlap); 13-mers of the chunk are coded with numpy (2 bits per
base) and looked up among the 13-mers of the parts (both strands; 13-mers with < 6 distinct 3-mers and 13-mers shared by two parts are
left out); 500-bp bins with >= 5 hits of one part and strand are candidates; neighbouring candidate bins are joined; the part is then
aligned inside the candidate region +- its own length (edlib infix) and kept as a COPY if identity >= max(0.68, identity of the
shuffled part in the same region + 0.08). Identity is over the whole part, so truncated copies fail and are counted as 'partial'.
Each copy is labelled: in which composite locus of the analysis it lies (target), in another architecture locus, or dispersed.
Outputs: part_copies_<G>.tsv, part_copy_summary.tsv (per part and genome: copies in target loci / elsewhere, identity quantiles).
Environment P3_CHROMS=LG01,LG10,... restricts the scan to these chromosomes (used on 2026-11-17: the full scan was too slow on the
loaded machine; the summary then describes a sample of chromosomes).
usage: p3_05_dispersed.py [Mac|Gar ...]"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
K = 13; CH = 1_000_000; OV = 20_000; BIN = 500; CAP = 12; MINHIT = 8
parts = read_fa(f'{OUT}/parts.fa'); PI = {r['part']: r for r in rd(f'{OUT}/parts.tsv')}
use = [p for p in parts if len(parts[p]) >= 200 and (int(PI[p]['loci_Mac']) + int(PI[p]['loci_Gar'])) >= 3 and float(PI[p]['low_complexity_share']) <= 0.3 and float(PI[p]['satellite_monomer_identity']) < 0.70]
print('parts used', len(use), 'of', len(parts), 'bp', sum(len(parts[p]) for p in use), flush=True)
code = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
def kcode(w):
    c = 0
    for ch in w: c = (c << 2) | code[ch]
    return c
km = {}; bad = set()
for pi, p in enumerate(use):
    for s, t in ((0, parts[p]), (1, rc(parts[p]))):
        for i in range(len(t) - K + 1):
            w = t[i:i + K]
            if 'N' in w or len({w[j:j + 3] for j in range(K - 2)}) < 6: continue
            c = kcode(w)
            if c in km and km[c] != pi * 2 + s: bad.add(c)
            km[c] = pi * 2 + s
for c in bad: km.pop(c, None)
keys = np.array(sorted(km), dtype=np.int64); vals = np.array([km[c] for c in keys], dtype=np.int32)
print('13-mers', len(keys), 'dropped shared', len(bad), flush=True)
lut = np.full(256, 4, np.uint8)
for ch, v in code.items(): lut[ord(ch)] = v; lut[ord(ch.lower())] = v
targets = collections.defaultdict(list); others = collections.defaultdict(list); tl = {r['locus_id'] for r in target_loci()}
for r in rd(f'{ARCH}/loci.tsv'): (targets if r['locus_id'] in tl else others)[r['chrom']].append((int(r['start0']), int(r['end']), r['locus_id'], r['dominant_family']))
def where(chrom, a, b):
    for s, e, l, f in targets.get(chrom, []):
        if a < e + 3000 and b > s - 3000: return 'target', l
    for s, e, l, f in others.get(chrom, []):
        if a < e and b > s: return 'other_satellite_locus', l + ':' + f
    return 'dispersed', ''
SUM = []
CHR = {x for x in os.environ.get('P3_CHROMS', '').split(',') if x}            # e.g. P3_CHROMS=LG01,LG10,LG20 : scan only these chromosomes
import time
for G in (sys.argv[1:] or GEN):
    fx = Fasta(FA(G)); C = []; npart = 0; NC = collections.Counter(); NV = collections.Counter(); rs = random.Random(3)
    for chrom, (ln, off, lb, lby) in fx.idx.items():
        if CHR and chrom[-4:] not in CHR: continue
        cand = collections.defaultdict(set); t0 = time.time()
        for a in range(0, ln, CH):
            s = fx.get(chrom, a, min(ln, a + CH + OV)); v = lut[np.frombuffer(s.encode(), dtype=np.uint8)]; n = len(v) - K + 1
            if n <= 0: continue
            c = np.zeros(n, np.int64); isn = np.zeros(n, bool)
            for j in range(K): x = v[j:j + n]; c = (c << 2) | (x & 3); isn |= x == 4
            idx = np.searchsorted(keys, c); idx[idx >= len(keys)] = 0; hit = (keys[idx] == c) & ~isn; pos = np.nonzero(hit)[0]
            if len(pos) == 0: continue
            pv = vals[idx[pos]].astype(np.int64); key = pv * 10_000_000 + (pos + a) // BIN; u, cnt = np.unique(key, return_counts=True)
            for k_, n_ in zip(u[cnt >= MINHIT], cnt[cnt >= MINHIT]): cand[int(k_ // 10_000_000)].add(int(k_ % 10_000_000))
            del s, v, c, isn, idx, hit, pos
        t1 = time.time()
        for pv, bins in cand.items():
            p = use[pv // 2]; P = parts[p] if pv % 2 == 0 else rc(parts[p]); bs = sorted(bins); regs = []
            for b in bs:
                if regs and b - regs[-1][1] <= 1 + len(P) // BIN: regs[-1][1] = b
                else: regs.append([b, b])
            sh = shuffle_seq(P, 11); NC[(p, chrom)] += len(regs)
            if len(regs) > CAP: regs = rs.sample(regs, CAP)
            for b0, b1 in regs:
                ra = max(0, b0 * BIN - len(P)); rb = min(ln, (b1 + 1) * BIN + len(P)); t = fx.get(chrom, ra, rb)
                if 'N' * 50 in t: continue
                idn, x, y = hw(P, t); null = hw(sh, t)[0]; NV[(p, chrom)] += 1
                if idn < max(0.68, null + 0.08): npart += 1; continue
                wh, wl = where(chrom, ra + x, ra + y)
                C.append(dict(genome=G, part=p, chrom=chrom, start0=ra + x, end=ra + y, strand='+' if pv % 2 == 0 else '-', identity=round(idn, 4), part_bp=len(P), null_identity=round(null, 3), where=wh, locus=wl))
        print(G, chrom, 'copies so far', len(C), f'scan {t1 - t0:.0f} s, alignments {time.time() - t1:.0f} s', flush=True)
    # remove duplicate calls (same part, overlapping > 50 %)
    C.sort(key=lambda r: (r['part'], r['chrom'], r['start0'], -r['identity'])); D = []
    for r in C:
        if D and D[-1]['part'] == r['part'] and D[-1]['chrom'] == r['chrom'] and min(D[-1]['end'], r['end']) - r['start0'] > 0.5 * (r['end'] - r['start0']):
            if r['identity'] > D[-1]['identity']: D[-1] = r
            continue
        D.append(r)
    wr(f'{OUT}/part_copies_{G}.tsv', D, ['genome', 'part', 'chrom', 'start0', 'end', 'strand', 'identity', 'part_bp', 'null_identity', 'where', 'locus'])
    for p in use:
        for wh in ('target', 'other_satellite_locus', 'dispersed'):
            x = [r['identity'] for r in D if r['part'] == p and r['where'] == wh]
            SUM.append(dict(genome=G, part=p, part_bp=len(parts[p]), source_genome=PI[p]['source_locus'][:3], where=wh, copies=len(x), candidate_regions_all=sum(v for (pp, c), v in NC.items() if pp == p), regions_aligned=sum(v for (pp, c), v in NV.items() if pp == p), chromosomes=len({r['chrom'] for r in D if r['part'] == p and r['where'] == wh}),
                            identity_median=round(float(np.median(x)), 4) if x else '', identity_q10=round(float(np.quantile(x, 0.1)), 4) if x else '', identity_q90=round(float(np.quantile(x, 0.9)), 4) if x else ''))
    print(G, 'copies', len(D), 'candidate regions without a full copy', npart, flush=True)
old = [r for r in rd(f'{OUT}/part_copy_summary.tsv') if r['genome'] not in (sys.argv[1:] or GEN)] if os.path.exists(f'{OUT}/part_copy_summary.tsv') else []
wr(f'{OUT}/part_copy_summary.tsv', old + SUM, ['genome', 'part', 'part_bp', 'source_genome', 'where', 'copies', 'candidate_regions_all', 'regions_aligned', 'chromosomes', 'identity_median', 'identity_q10', 'identity_q90'])
