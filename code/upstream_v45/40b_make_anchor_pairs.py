#!/usr/bin/env python3
"""
40b_make_anchor_pairs.py  -- choose interval pairs for 40_rare_kmer_anchors.py
from the characterised runs (36_characterized_intervals.bed) of both subgenomes.

Pairs (label prefix):
  X_lineage_<gar>_<mac>   largest run of each RBH family pair (39_reciprocal_best.tsv),
                          restricted to families overlapping centromeres in either genome
  W_<tag>_<family>        the two largest runs of a MAJOR family on different chromosomes
  C_LGnn                  the largest run overlapping the putative centromere of LGnn in
                          Gar vs the same in Mac (LG numbering assumed homologous: tentative)
  S_<tag>_<family>        self mode on the largest run of the most-copied family
Writes TSV columns label genome_a region_a genome_b region_b.
"""
import argparse, collections, csv, os


def runs(out):
    r = collections.defaultdict(list)
    for line in open(os.path.join(out, '36_characterized_intervals.bed')):
        c, s, e, name = line.split('\t')[:4]
        f = name.split('|')[2]; r[f].append((int(e) - int(s), c, int(s), int(e)))
    for f in r: r[f].sort(reverse=True)
    return r


def cen(out):
    d = {}
    p = os.path.join(out, '31_centromere_summary.tsv')
    if os.path.exists(p):
        for x in csv.DictReader(open(p), delimiter='\t'): d[x['chrom']] = (int(x['cen_start_0based']), int(x['cen_end']))
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--gar-out', required=True); ap.add_argument('--mac-out', required=True)
    ap.add_argument('--gar-genome', required=True); ap.add_argument('--mac-genome', required=True)
    ap.add_argument('--rbh', required=True); ap.add_argument('--out', required=True)
    ap.add_argument('--max-bp', type=int, default=600000, help='cap interval length (dotplot readability / memory)')
    a = ap.parse_args()
    RG, RM = runs(a.gar_out), runs(a.mac_out)
    reg = lambda c, s, e: f'{c}:{s}-{min(e, s + a.max_bp)}'
    rows = []
    for r in csv.DictReader(open(a.rbh), delimiter='\t'):
        if int(r['gar_centromeres']) + int(r['mac_centromeres']) == 0: continue
        g, m = r['gar_family'], r['mac_family']
        if RG.get(g) and RM.get(m):
            _, cg, sg, eg = RG[g][0]; _, cm, sm, em = RM[m][0]
            rows.append((f'X_lineage_{g}_{m}', a.gar_genome, reg(cg, sg, eg), a.mac_genome, reg(cm, sm, em)))
    for tag, R, G, out in (('Gar', RG, a.gar_genome, a.gar_out), ('Mac', RM, a.mac_genome, a.mac_out)):
        regp = os.path.join(out, '37_family_registry.tsv')
        major = [x['family_id'] for x in csv.DictReader(open(regp), delimiter='\t') if x['tier'] == 'MAJOR'][:4]
        for f in major:
            rr = R.get(f, [])
            if not rr: continue
            first = rr[0]; second = next((x for x in rr[1:] if x[1] != first[1]), None)
            if second: rows.append((f'W_{tag}_{f}', G, reg(*first[1:]), G, reg(*second[1:])))
        if major and R.get(major[0]):
            rows.append((f'S_{tag}_{major[0]}', G, reg(*R[major[0]][0][1:]), G, reg(*R[major[0]][0][1:])))
    cg, cm = cen(a.gar_out), cen(a.mac_out)
    def cen_run(R, c, iv):
        best = None
        for f, rr in R.items():
            for L, ch, s, e in rr:
                if ch == c and e > iv[0] and s < iv[1] and (best is None or L > best[0]): best = (L, ch, s, e)
        return best
    for lg in range(1, 29):
        g = f'C_gar_LG{lg:02d}'; m = f'C_mac_LG{lg:02d}'
        if g in cg and m in cm:
            bg, bm = cen_run(RG, g, cg[g]), cen_run(RM, m, cm[m])
            if bg and bm: rows.append((f'C_LG{lg:02d}', a.gar_genome, reg(*bg[1:]), a.mac_genome, reg(*bm[1:])))
    with open(a.out, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['label', 'genome_a', 'region_a', 'genome_b', 'region_b'])
        w.writerows(rows)
    print(f'    {len(rows)} pairs -> {a.out}')


if __name__ == '__main__':
    main()
