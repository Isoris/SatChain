#!/usr/bin/env python3
"""tei_seg_context.py (2026-11-22): genome context of the 106-bp segment shared by the LG08 / LG25 shared-word loci (tei_lg_segment.py).
For every Mac copy (>= 3 of 5 segment 20-mers within 150 bp; oriented by the matching strand) measure the (motif)n mask share
(tei_common.win_mask) in 300-bp windows on the 3' side (the side where the AC:E9 E3 E31 word lies at LG08 and LG25, in segment
orientation: 97-122 bp away) and on the 5' side. NEG- = same windows 5-50 kb away (random offset, seed 11). Also places Mac_AG_E11 /
Mac_AG_E10 (compounds_v2 E sequences) on the Gar TE_00000306 and Mac TE_00000235 consensuses (edlib HW, both strands).
Output: work/tei_seg_context_2026-11-22.tsv (+ printed summary). usage: python -E -P tei_seg_context.py
"""
import sys, os, random, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tei_common import *
from tei_lg_segment import SEG

E = {'Mac_AG_E11': 'CAGACAGAGAGAGACAGACAGACAGAC', 'Mac_AG_E10': 'CAGAGGGAGAGACAGTGAGAGAGAGAGTGAGAGACAGT'}


def main():
    rng = random.Random(11); rows = []
    kms = [SEG[i:i + 20] for i in range(0, len(SEG) - 19, 20)]
    fa = Fa(f'{FUNC}/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa')
    for c in fa.idx:
        s = fa.chrom(c); hits = []
        for km in kms:
            for strand, q in (('+', km), ('-', rc(km))):
                i = s.find(q)
                while i >= 0: hits.append((i, strand)); i = s.find(q, i + 1)
        hits.sort(); j = 0
        while j < len(hits):
            grp = [hits[j]]; j += 1
            while j < len(hits) and hits[j][0] - grp[0][0] <= 150: grp.append(hits[j]); j += 1
            if len(grp) < 3: continue
            st_ = max('+-', key=lambda x: sum(1 for g in grp if g[1] == x)); a = grp[0][0]; b = grp[-1][0] + 20
            def ms(x, y):
                w = s[max(0, x):max(0, y)]; return sum(win_mask(w)) / len(w) if len(w) >= 20 else 0.0
            if st_ == '+': d3, d5 = (b, b + 300), (a - 300, a)
            else: d3, d5 = (a - 300, a), (b, b + 300)
            o = rng.randint(5000, 50000) * rng.choice((-1, 1))
            rows.append((c, a, b, st_, round(ms(*d3), 3), round(ms(*d5), 3), round(ms(d3[0] + o, d3[1] + o), 3)))
    n = len(rows)
    f = lambda k, t: sum(1 for r in rows if r[k] >= t) / n
    print('copies', n)
    for t in (0.2, 0.5):
        print(f'mask share >= {t}: 3-prime side {f(4, t):.3f}  5-prime side {f(5, t):.3f}  NEG- 5-50 kb {f(6, t):.3f}')
    with open(f'{OUT}/work/tei_seg_context_2026-11-22.tsv', 'w') as fh:
        fh.write('chrom\tstart0\tend\tstrand\tmask_share_3p_300bp\tmask_share_5p_300bp\tmask_share_NEG_offset\n')
        for r in rows: fh.write('\t'.join(map(str, r)) + '\n')
    lib = {'Gar': read_fa(f'{FUNC}/fClaHyb_Gar/fClaHyb_Gar_repeats_EDTA/fClaHyb_Gar.TElib.fa'),
           'Mac': read_fa(f'{FUNC}/fClaHyb_Mac/fClaHyb_Mac_repeats_EDTA/fClaHyb_Mac.TElib.fa')}
    for G, fam in (('Gar', 'TE_00000306#Unknown'), ('Mac', 'TE_00000235#Unknown')):
        cs = lib[G][fam]
        for en, es in E.items():
            best = min(((edlib.align(q, cs, mode='HW', task='locations'), sd) for sd, q in (('+', es), ('-', rc(es)))), key=lambda x: x[0]['editDistance'])
            print(G, fam, en, 'edits', best[0]['editDistance'], 'of', len(es), 'strand', best[1], 'at', best[0]['locations'][:3])


if __name__ == '__main__':
    main()
