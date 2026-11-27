"""e_survey_scan.py  (2026-11-20, E-element survey)
Genome-wide approximate scan of every element in elements_scanned.tsv (real + NEG- shuffles), both strands, both
haplotype assemblies, independent of any tandem annotation.
Method: chromosomes streamed in 8-Mb chunks (+100-bp overlap). Per chunk a sorted 6-mer index (numpy). Pigeonhole
seeds: an element of length L with <= k edits (k = floor(L/12)) is split into k+1 contiguous pieces, one of which must
match exactly; the rarest 6-mer inside each piece is the seed. Every seeded window is verified with a vectorised banded
semi-global edit-distance DP (substitutions, insertions, deletions; pattern fully aligned, free text ends).
Overlapping hits of one pattern on one strand are merged (lowest edit distance kept). Real-element hits are re-aligned
with edlib (HW) to get start, CIGAR and the matched sequence.
Usage: python -E -P e_survey_scan.py [sat|lib|all] [Gar|Mac] [chrom ...]   (default all, both genomes, all chromosomes)
  libMacRest + chromosome list = resume an interrupted libMac run (own output file).
  sat = Mac_SAT01513 elements only, lib = library elements only (runs can be split; context merges both files)
Output: extras/e_survey_2026-11-20/tmp/hits_{G}_{subset}.tsv (all patterns, raw)"""
import sys, time
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
import edlib
B = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'; OUT = B + 'extras/e_survey_2026-11-20/'
FA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'
CH, OV, Q = 8_000_000, 100, 6
LUT = np.full(256, 4, np.uint8)
for i, c in enumerate('ACGT'): LUT[ord(c)] = i
def enc(s): return LUT[np.frombuffer(s.encode(), np.uint8)]
def qcode(e):
    return sum(int(e[j]) << (2 * (Q - 1 - j)) for j in range(Q))
class Pat:
    def __init__(self, name, strand, s, k):
        self.name, self.strand, self.s, self.k, self.L = name, strand, s, k, len(s)
        self.e = enc(s); n = k + 1; L = self.L
        cuts = [round(i * L / n) for i in range(n + 1)]
        self.pieces = [[(qcode(self.e[o:o + Q]), o) for o in range(cuts[i], cuts[i + 1] - Q + 1)] for i in range(n)]
def scan_chunk(E, codes_order, starts, cnt, pats, base, core_end, out):
    n = len(E)
    for p in pats:
        L, k = p.L, p.k; W = L + 2 * k; ts = []
        for piece in p.pieces:
            c, o = min(piece, key=lambda x: cnt[x[0]])
            ts.append(codes_order[starts[c]:starts[c + 1]] - o)
        t0 = np.unique(np.concatenate(ts))
        t0 = t0[(t0 >= k) & (t0 + L + k <= n) & (t0 < core_end)]
        if not len(t0): continue
        for b0 in range(0, len(t0), 100000):
            tt = t0[b0:b0 + 100000]
            d, ej, keep = dp(E, tt, p.e, L, k)
            for t, dd, e in zip(tt[keep], d, ej):
                out.append((p.name, p.strand, base + int(t) - k + int(e), int(dd)))
def dp(E, tt, pe, L, k):
    """banded semi-global edit distance of pattern pe against windows E[t-k : t+L+k] for all t in tt (vectorised over
    candidates; columns = text positions). Candidates whose row minimum exceeds k are dropped every 3 rows (exact:
    the row minimum never decreases). Returns (distance, end column, indices into tt) for candidates with distance <= k."""
    W = L + 2 * k; big = np.int16(60); idx = np.arange(len(tt))
    Tc = [E[tt - k + j] for j in range(W)]
    prev = [np.zeros(len(tt), np.int16) if j <= 2 * k else np.full(len(tt), big, np.int16) for j in range(W + 1)]
    for i in range(1, L + 1):
        jlo, jhi = max(0, i - k), min(W, i + 3 * k); pc = pe[i - 1]; cur = [None] * (W + 1)
        for j in range(jlo, jhi + 1):
            v = prev[j] + 1 if prev[j] is not None else None
            if j > 0 and prev[j - 1] is not None:
                w = prev[j - 1] + (Tc[j - 1] != pc)
                v = w if v is None else np.minimum(v, w)
            if j > jlo: v = np.minimum(v, cur[j - 1] + 1)
            cur[j] = v
        prev = cur
        if i % 3 == 0 or i == L:
            m = np.min(np.vstack([prev[j] for j in range(jlo, jhi + 1)]), axis=0); ok = m <= k
            if not ok.all():
                if not ok.any(): return np.zeros(0, int), np.zeros(0, int), idx[:0]
                idx = idx[ok]; Tc = [x[ok] for x in Tc]; prev = [x[ok] if x is not None else None for x in prev]
    jlo, jhi = max(0, L - k), W
    M = np.vstack([prev[j] if prev[j] is not None else np.full(len(idx), big, np.int16) for j in range(W + 1)])
    d = M.min(axis=0); ej = M.argmin(axis=0); ok = d <= k
    return d[ok], ej[ok], idx[ok]
def merge(hits, L):
    """hits of one pattern+strand on one chrom: (end, dist) -> keep lowest dist among hits whose ends lie < L/2 apart"""
    hits.sort(); res = []; grp = []
    for h in hits:
        if grp and h[0] - grp[-1][0] >= max(1, L // 2):
            res.append(min(grp, key=lambda x: (x[1], x[0]))); grp = []
        grp.append(h)
    if grp: res.append(min(grp, key=lambda x: (x[1], x[0])))
    return res
def run(G, chroms=None, subset='all'):
    els = io.rows(OUT + 'elements_scanned.tsv'); info = {r['element']: r for r in els}
    if subset == 'sat': els = [r for r in els if r['source'] == 'Mac_SAT01513']
    elif subset == 'satlibGar': els = [r for r in els if r['source'] == 'Mac_SAT01513' or r['genome_of_library'] == 'Gar']
    elif subset == 'libMacRest': els = [r for r in els if r['source'] != 'Mac_SAT01513' and r['genome_of_library'] == 'Mac']
    elif subset.startswith('lib'): els = [r for r in els if r['source'] != 'Mac_SAT01513' and (subset == 'lib' or r['genome_of_library'] == subset[3:])]
    pats = []
    for r in els:
        k = int(r['k']); pats.append(Pat(r['element'], '+', r['sequence'], k)); pats.append(Pat(r['element'], '-', sq.rc(r['sequence']), k))
    fa = io.Fasta(FA.format(G=G)); t = time.time()
    fo = open(OUT + f'tmp/hits_{G}_{subset}.tsv' if (not chroms or subset.endswith('Rest')) else OUT + f'tmp/hits_{G}_test.tsv', 'w', newline='\n')
    fo.write('genome\telement\tkind\tchrom\tstart0\tend\tstrand\tedits\tk\tcigar\tclass\tmatched_sequence_element_orientation\n')
    for ch in (chroms or list(fa.idx)):
        ln = fa.idx[ch][0]; raw = []
        for a in range(0, ln, CH):
            s = fa.get(ch, a, min(ln, a + CH + OV)); E = enc(s); n = len(E)
            if n < Q + 1: continue
            codes = np.zeros(n - Q + 1, np.int32); bad = np.zeros(n - Q + 1, bool)
            for j in range(Q):
                seg = E[j:n - Q + 1 + j]; codes = codes * 4 + np.minimum(seg, 3); bad |= seg > 3
            codes[bad] = 4 ** Q
            order = np.argsort(codes, kind='stable').astype(np.int32)
            cnt = np.bincount(codes, minlength=4 ** Q + 1); starts = np.concatenate([[0], np.cumsum(cnt)])
            scan_chunk(E, order, starts, cnt, pats, a, CH, raw)
        by = {}
        for name, st, end, d in raw: by.setdefault((name, st), []).append((end, d))
        nrow = 0
        for (name, st), hs in by.items():
            r = info[name]; L = int(r['length']); k = int(r['k'])
            for end, d in merge(hs, L):
                if r['kind'] == 'real':
                    w = fa.get(ch, max(0, end - L - k), end); ps = r['sequence'] if st == '+' else sq.rc(r['sequence'])
                    al = edlib.align(ps, w, mode='HW', task='path')
                    s0 = max(0, end - L - k) + al['locations'][-1][0]; e0 = max(0, end - L - k) + al['locations'][-1][1] + 1
                    cig = al['cigar']; m = fa.get(ch, s0, e0); m = m if st == '+' else sq.rc(m)
                    import re
                    ops = re.findall(r'\d+([=XID])', cig)
                    cls = 'exact' if al['editDistance'] == 0 else ('complete_with_edits' if ops[0] == '=' and ops[-1] == '=' else 'terminal_edit')
                    fo.write(f"{G}\t{name}\t{r['kind']}\t{ch}\t{s0}\t{e0}\t{st}\t{al['editDistance']}\t{k}\t{cig}\t{cls}\t{m}\n")
                else:
                    fo.write(f"{G}\t{name}\t{r['kind']}\t{ch}\t{end - L}\t{end}\t{st}\t{d}\t{k}\t\t\t\n")
                nrow += 1
        fo.flush(); print(G, ch, ln, nrow, 'hits', round(time.time() - t), 's', flush=True)
    fo.close()
if __name__ == '__main__':
    a = sys.argv[1:]; sub = a.pop(0) if a and a[0] in ('sat', 'lib', 'libGar', 'libMac', 'libMacRest', 'satlibGar', 'all') else 'all'
    if a: run(a[0], a[1:] or None, sub)
    else:
        for G in ('Gar', 'Mac'): run(G, None, sub)
