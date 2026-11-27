#!/usr/bin/env python3
"""Family-id crosswalk v4.7 -> v4.8 by run coordinates (2026-11-10). 59d numbers NewSat<G><nnnnn> families in order, so the one retired
array and the Gar HMM refit shift the NewSat numbers; GarSat/MacSat ids are fixed. For every family of either version: the family of the
other version holding most of its run bp (bp overlap of runs on the same chromosome), its share, and the label of record in each version.
Purpose: QC / id continuity (no result depends on it). usage: family_crosswalk_v47_v48.py <v47 cat59> <v48 cat59> <out tsv>
v4.9 copy (2026-11-18): SATCHAIN_COMPARE_LABELS=<old>,<new> (default v47,v48) names the two versions in the direction column and the
printed lines (e.g. v48,v49); with the default the output is unchanged."""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, collections
L0, L1 = (os.environ.get('SATCHAIN_COMPARE_LABELS', 'v47,v48').split(',') + ['v47', 'v48'])[:2]
A, B, OUT = sys.argv[1:4]
rows = []
for G in sc5.genomes():
    R = {v: list(csv.DictReader(open(f'{p}/59_catalogue_{G}.tsv'), delimiter='\t')) for v, p in (('v47', A), ('v48', B))}
    def ov(x, y):
        by = collections.defaultdict(list)
        for r in R[y]: by[r['chrom']].append((int(r['start0']), int(r['end']), r['family_v46']))
        for c in by: by[c].sort()
        res = collections.defaultdict(collections.Counter); tot = collections.Counter(); cls = {}
        for r in R[x]:
            s, e, f = int(r['start0']), int(r['end']), r['family_v46']; tot[f] += e - s; cls[f] = r['element_class']
            for s2, e2, f2 in by[r['chrom']]:
                if s2 >= e: break
                if e2 > s: res[f][f2] += min(e, e2) - max(s, s2)
        return res, tot, cls
    o47, t47, c47 = ov('v47', 'v48'); o48, t48, c48 = ov('v48', 'v47')
    for f in t47:
        b = o47[f].most_common(1); f2, bp = (b[0] if b else ('none', 0))
        rows.append(dict(haplotype=G, direction=f'{L0}->{L1}', family=f, class_from=c47[f], family_bp=t47[f], best_match=f2, class_to=c48.get(f2, 'none'), overlap_share=round(bp / t47[f], 4), same_id=int(f == f2)))
    for f in t48:
        b = o48[f].most_common(1); f2, bp = (b[0] if b else ('none', 0))
        rows.append(dict(haplotype=G, direction=f'{L1}->{L0}', family=f, class_from=c48[f], family_bp=t48[f], best_match=f2, class_to=c47.get(f2, 'none'), overlap_share=round(bp / t48[f], 4), same_id=int(f == f2)))
with open(OUT, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
for G in sc5.genomes():
    for d in (f'{L0}->{L1}', f'{L1}->{L0}'):
        x = [r for r in rows if r['haplotype'] == G and r['direction'] == d]
        print(G, d, 'families', len(x), 'same id', sum(r['same_id'] for r in x), 'renamed (>= 0.5 overlap, other id)', sum(1 for r in x if not r['same_id'] and r['overlap_share'] >= 0.5),
              'no run overlap', sum(1 for r in x if r['best_match'] == 'none'), 'label changed', sum(1 for r in x if r['best_match'] != 'none' and r['class_from'] != r['class_to']))
