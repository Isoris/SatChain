#!/usr/bin/env python3
"""tei_lg_segment.py (2026-11-22): characterise the non-(motif)n segment shared by the LG08 / LG25 shared-word loci (found by
tei_lg08_lg25.py, +/- 500 bp windows). Locates it in both windows (distance to the locus span / E copies), lists overlapping EDTA
TEanno rows, aligns it to the TE_00002102_LTR consensus, and counts genome copies: loci (both strands, merged within 200 bp) where
>= 3 of the segment's non-overlapping 20-mers occur exactly within 150 bp, in both genomes (Gar for orthology context).
Output: work/tei_lg_segment_2026-11-22.tsv (+ printed summary). usage: python -E -P tei_lg_segment.py
"""
import sys, os, gzip, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tei_common import *
import parasail, edlib

SEG = 'ACAATCTGATCATTTTGATTCATACACATTGCATACAGACTTACTTCTTTTTATTGTGTAAAGCTGCTTTGCGACAATGTCAATTGTTAAAAGCGCTATATAAATA'
LOCI = {'LG08': ('C_mac_LG08', 30996942, 30997606), 'LG25': ('C_mac_LG25', 39558323, 39558676)}


def find(s, q):
    """best local hit of q in s (both strands); coordinates from edlib HW on the SW-best strand"""
    best = None
    for strand, x in (('+', q), ('-', rc(q))):
        r = parasail.sw_striped_16(x, s, 5, 2, parasail.nuc44)
        if best is None or r.score > best[0]: best = (r.score, strand, x)
    e = edlib.align(best[2], s, mode='HW', task='locations')
    rb, re_ = e['locations'][0]
    return (best[0], best[1], e['editDistance'], rb, re_ + 1)


def main():
    out = []
    fa = Fa(f'{FUNC}/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa')
    for k, (c, a, b) in LOCI.items():
        w = fa.get(c, a - 500, b + 500); sc, strand, _, rb, re_ = find(w, SEG)
        ga, gb = a - 500 + rb, a - 500 + re_
        side = 'upstream (left)' if gb <= a else ('downstream (right)' if ga >= b else 'inside')
        dist = a - gb if gb <= a else (ga - b if ga >= b else 0)
        te = []
        for l in gzip.open(f'{FUNC}/fClaHyb_Mac/fClaHyb_Mac_repeats_EDTA/fClaHyb_Mac.TEanno.sorted.gff3.gz', 'rt'):
            if not l.startswith(c + '\t'): continue
            f = l.split('\t'); x, y = int(f[3]) - 1, int(f[4])
            if x > gb + 50: break
            if y > ga - 50 and f[2] not in ('repeat_region', 'target_site_duplication'):
                te.append(f"{f[8].split('Name=')[1].split(';')[0]}|{f[8].split('classification=')[1].split(';')[0]}|{f[2]}:{x + 1}-{y}({f[6]})")
        out.append(('Mac', k, f'{c}:{ga + 1}-{gb}', strand, sc, side, dist, ';'.join(te) or 'none'))
        print(k, c, ga + 1, gb, strand, 'score', sc, side, dist, 'bp from locus span; TE rows:', te)
    # vs TE_00002102_LTR consensus
    lib = read_fa(f'{FUNC}/fClaHyb_Mac/fClaHyb_Mac_repeats_EDTA/fClaHyb_Mac.TElib.fa')
    cons = [v for k_, v in lib.items() if k_.startswith('TE_00002102_LTR')][0]
    r = find(cons, SEG); print('vs TE_00002102_LTR consensus: score', r[0], 'strand', r[1], 'cons', r[3] + 1, r[4])
    out.append(('Mac', 'vs_TE_00002102_LTR_consensus', f'cons {r[3] + 1}-{r[4]}', r[1], r[0], '', '', ''))
    # genome copies by 20-mer seeds
    kms = [SEG[i:i + 20] for i in range(0, len(SEG) - 19, 20)]
    for G in ('Mac', 'Gar'):
        fg = Fa(f'{FUNC}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'); loci = []
        for c in fg.idx:
            s = fg.chrom(c); hits = []
            for km in kms:
                for q in (km, rc(km)):
                    i = s.find(q)
                    while i >= 0: hits.append(i); i = s.find(q, i + 1)
            hits.sort(); j = 0
            while j < len(hits):
                grp = [hits[j]]; j += 1
                while j < len(hits) and hits[j] - grp[0] <= 150: grp.append(hits[j]); j += 1
                if len(grp) >= 3: loci.append((c, grp[0]))
        idn = []
        for c, p in loci:
            w = fg.get(c, p - 150, p + 260); e = min(edlib.align(x, w, mode='HW')['editDistance'] for x in (SEG, rc(SEG)))
            idn.append(1 - e / len(SEG))
        idn.sort()
        if idn:
            q = lambda f: round(idn[int(f * (len(idn) - 1))], 3)
            print(G, 'copy identity to segment (1 - edit/106): q10', q(0.1), 'median', q(0.5), 'q90', q(0.9), '>= 0.95:', sum(v >= 0.95 for v in idn), '>= 0.99:', sum(v >= 0.99 for v in idn))
            out.append((G, 'copy_identity_q10_med_q90_n95_n99', f'{q(0.1)};{q(0.5)};{q(0.9)};{sum(v >= 0.95 for v in idn)};{sum(v >= 0.99 for v in idn)}', '', '', '', '', ''))
        print(G, 'genome loci with >= 3 of', len(kms), 'segment 20-mers within 150 bp:', len(loci), loci[:12])
        out.append((G, 'genome_copies_20mer_seeds', str(len(loci)), '', '', '', '', ';'.join(f'{c}:{p + 1}' for c, p in loci[:50])))
    with open(f'{OUT}/work/tei_lg_segment_2026-11-22.tsv', 'w') as fh:
        fh.write('genome\titem\tcoordinates_or_value\tstrand\tsw_score_nuc44\tside_of_locus\tdistance_bp\tEDTA_rows_or_loci\n')
        for r in out: fh.write('\t'.join(map(str, r)) + '\n')


if __name__ == '__main__':
    main()
