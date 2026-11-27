#!/usr/bin/env python3
"""underdetected_annotate.py (2026-11-20, diagnostic) what the missed satellite-class stretches (primitive unit >= 100 bp) contain:
exon overlap with the LiftOn genes (gene names), ncRNA_all features (type), EDTA TE share (merged) and the top TE class.
Input: <out dir>/missed_stretches.tsv (underdetected_analyse.py). Output: <out dir>/missed_satellite_annotated.tsv (same rows, unit >= 100
bp, plus exon_frac, genes, ncRNA, te_frac, te_top).
usage: python -E -P underdetected_annotate.py <out dir>
"""
import sys, os, csv, collections, re
csv.field_size_limit(1 << 30)
FA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}'


def main():
    od = sys.argv[1]
    rows = [r for r in csv.DictReader(open(os.path.join(od, 'missed_stretches.tsv')), delimiter='\t') if r['unit_class'] == 'satellite_100plus']
    by = collections.defaultdict(list)
    for i, r in enumerate(rows): by[(r['haplotype'], r['chrom'])].append(i)
    ex = [[] for _ in rows]; genes = [set() for _ in rows]; nc = [collections.Counter() for _ in rows]; te = [[] for _ in rows]; tec = [collections.Counter() for _ in rows]
    def hits(G, c, s, e):
        for i in by.get((G, c), []):
            a, b = int(rows[i]['start']), int(rows[i]['end'])
            if s < b and e > a: yield i, max(s, a), min(e, b)
    for G in ('Gar', 'Mac'):
        F = FA.format(G=G)
        for path, kind in ((f'{F}/fClaHyb_{G}_genes_lifton/fClaHyb_{G}.lifton.gff3', 'gene'), (f'{F}/fClaHyb_{G}_ncRNA_all/fClaHyb_{G}.ncRNA_all.gff3', 'nc'),
                           (f'{F}/fClaHyb_{G}_repeats_EDTA/fClaHyb_{G}.TEanno.gff3', 'te')):
            for l in open(path):
                if l[0] == '#': continue
                f = l.split('\t')
                if len(f) < 9 or (G, f[0]) not in by: continue
                s, e = int(f[3]) - 1, int(f[4])
                for i, a, b in hits(G, f[0], s, e):
                    if kind == 'gene':
                        if f[2] == 'exon': ex[i].append((a, b))
                        elif f[2] == 'gene':
                            m = re.search(r'(?:gene_name|Name)=([^;\n]+)', f[8]); genes[i].add(m.group(1) if m else 'unnamed')
                    elif kind == 'nc':
                        if f[2] not in ('exon',): nc[i][f[2]] += 1
                    else:
                        te[i].append((a, b)); tec[i][f[2]] += b - a
            print(G, os.path.basename(path), flush=True)
    def mfrac(v, L):
        m = []
        for s, e in sorted(v):
            if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        return round(sum(e - s for s, e in m) / L, 3)
    cols = list(rows[0].keys()) + ['exon_frac', 'genes', 'ncRNA', 'te_frac', 'te_top'] if rows else []
    with open(os.path.join(od, 'missed_satellite_annotated.tsv'), 'w', newline='\n') as fh:
        fh.write('\t'.join(cols) + '\n')
        for i, r in enumerate(rows):
            L = int(r['length'])
            r.update(exon_frac=mfrac(ex[i], L), genes=','.join(sorted(genes[i]))[:200] or 'none', ncRNA=','.join(f'{k}:{v}' for k, v in nc[i].most_common(3)) or 'none',
                     te_frac=mfrac(te[i], L), te_top=(tec[i].most_common(1)[0][0] if tec[i] else 'none'))
            fh.write('\t'.join(str(r[c]) for c in cols) + '\n')


if __name__ == '__main__':
    main()
