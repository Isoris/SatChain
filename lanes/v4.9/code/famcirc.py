"""famcirc.py (2026-11-15, diagnostic for the famnew rule): best CIRCULAR identity of each class consensus to the family library, as
v4.5 step 04 defined families (edlib infix of the query in the doubled subject, both strands, identity = 1 - edit / len(query);
families = average linkage at 75 %). Candidates: family consensuses with length ratio 0.8-1.25 to the class consensus (v4.5 compared
consensuses of similar unit length; higher-order units are left to the BLAST rule).
Output TSV: array_id monomer_class qlen best_family hit_subgenome circ_identity strand slen
usage: famcirc.py <G> <class_consensus.fa> <satlib.fa> <out.tsv> [workers]"""
import sys, bisect, edlib
from multiprocessing import Pool
COMP = str.maketrans('ACGTN', 'TGCAN')
def rc(s): return s.translate(COMP)[::-1]
def read_fa(p):
    out = []; h = None
    for l in open(p):
        l = l.rstrip('\r\n')
        if l.startswith('>'): h = l[1:].split()[0]; out.append([h, []])
        elif l: out[-1][1].append(l.upper())
    return [(h, ''.join(s)) for h, s in out]
LIB = []; LENS = []
def init(lib):
    global LIB, LENS
    LIB = sorted(lib, key=lambda x: len(x[1])); LENS = [len(s) for _, s in LIB]
def best(item):
    q, s = item; n = len(s); b = (-1.0, '', '', 0)
    if n < 2: return q, n, b
    lo = bisect.bisect_left(LENS, 0.8 * n); hi = bisect.bisect_right(LENS, 1.25 * n)
    for name, f in LIB[lo:hi]:
        for strand, t in (('+', f + f), ('-', rc(f) + rc(f))):
            k = int(n * (1 - max(b[0], 60) / 100)) + 1          # only alignments better than the current best (and >= 60 %)
            r = edlib.align(s, t, mode='HW', k=k)
            if r['editDistance'] >= 0:
                idn = 100 * (1 - r['editDistance'] / n)
                if idn > b[0]: b = (idn, name, strand, len(f))
    return q, n, b
if __name__ == '__main__':
    G, qf, lf, out = sys.argv[1:5]; W = int(sys.argv[5]) if len(sys.argv) > 5 else 8
    qs = read_fa(qf); lib = read_fa(lf)
    with Pool(W, initializer=init, initargs=(lib,)) as p, open(out, 'w', newline='\n') as fh:
        fh.write('array_id\tmonomer_class\tqlen\tbest_family\thit_subgenome\tcirc_identity\tstrand\tslen\n')
        for q, n, (idn, name, strand, sl) in p.imap_unordered(best, qs, chunksize=50):
            a, c = q.split('|'); g, fam = (name.split('|') + [''])[:2] if name else ('NA', 'NA')
            fh.write(f'{a}\t{c}\t{n}\t{fam or "NA"}\t{g}\t{round(idn, 2) if idn >= 0 else "NA"}\t{strand or "NA"}\t{sl}\n')
