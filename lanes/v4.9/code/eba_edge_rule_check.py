"""eba_edge_rule_check.py (2026-11-22) - READ-ONLY check of the step-1 tract-edge rule on every compounds_v4 E copy (Gar, Mac).
For each copy (genome + strand): (a) the base after the left tract does NOT continue the tract period (s[e] != s[e-p] or the p-window
is not a motif rotation) and (b) the base before the right tract likewise; (c) the flanking p bases on each side are a motif rotation
(the copy really sits between two (motif)n tracts). A failure of (a)/(b) = a period-continuing base absorbed into E = implementation
error. Output RESULTS/edge_rule_check.tsv. usage: python -E -P eba_edge_rule_check.py"""
import sys, csv, collections
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/E_boundary_audit_2026-11-22/RESULTS'
rows = []
for G in ('Gar', 'Mac'):
    fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'); c = collections.Counter(); n = 0
    for r in csv.DictReader(open(f'{V9}/extras/compounds_v4/{G}_element_copies.tsv'), delimiter='\t'):
        m = r['motif']; p = len(m); rots = {m[i:] + m[:i] for i in range(p)}; rr = sq.rc(m); rots |= {rr[i:] + rr[:i] for i in range(p)}
        a, b = int(r['start0']), int(r['end']); s = fa.get(r['chrom'], a - 2 * p, b + 2 * p); A = 2 * p; B = A + (b - a); n += 1
        if s[A] == s[A - p] and s[A - p + 1:A + 1] in rots: c['left base continues the tract period'] += 1
        if s[B - 1] == s[B - 1 + p] and s[B - 1:B - 1 + p] in rots: c['right base continues the tract period'] += 1
        if s[A - p:A] not in rots: c['left flank p bases not a motif rotation'] += 1
        if s[B:B + p] not in rots: c['right flank p bases not a motif rotation'] += 1
    for k in ('left base continues the tract period', 'right base continues the tract period', 'left flank p bases not a motif rotation', 'right flank p bases not a motif rotation'):
        rows.append(dict(genome=G, check=k, copies=n, failures=c[k]))
io.write_table(f'{OUT}/edge_rule_check.tsv', rows)
for r in rows: print(r)
