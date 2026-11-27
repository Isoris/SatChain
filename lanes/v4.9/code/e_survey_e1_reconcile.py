"""e_survey_e1_reconcile.py  (2026-11-20, E-element survey)
Reconcile the 67 clustering-called E1 copies of Mac_SAT01513 with the 69 regex hits
(GA[CG][AG]?[CG]?GTGTGTACTGTATGTG[CT]GTAAC or its reverse complement) in C_mac_LG22 365-380 kb.
Output: extras/e_survey_2026-11-20/E1_67_vs_69.tsv (one row per copy, both call sets side by side)."""
import sys, re, csv
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
import edlib
B = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'; OUT = B + 'extras/e_survey_2026-11-20/'
fa = io.Fasta('F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa')
CH, A, Z = 'C_mac_LG22', 365000, 380000
s = fa.get(CH, A, Z)
pf = re.compile('GA[CG][AG]?[CG]?GTGTGTACTGTATGTG[CT]GTAAC'); pr = re.compile('GTTAC[AG]CACATACAGTACACAC[AG]?[CG]?[CG]TC')
rx = [(A + m.start(), A + m.end(), '+', m.group()) for m in pf.finditer(s)] + [(A + m.start(), A + m.end(), '-', m.group()) for m in pr.finditer(s)]
rx.sort()
cl = [r for r in io.rows(B + 'extras/ACn_split_check/Mac_SAT01513_element_copies.tsv') if r['element'] == 'E1']
cl = sorted([(int(r['start0']), int(r['end']), r) for r in cl])
E1 = 'ACGTGTGTACTGTATGTGTGTAAC'
def ed(x):
    a = edlib.align(E1, x, mode='HW'); b = edlib.align(sq.rc(E1), x, mode='HW'); return min(a['editDistance'], b['editDistance'])
rows = []; used = set()
for a, b, st, g in rx:
    m = [c for c in cl if c[0] < b and c[1] > a]
    if m:
        c = m[0]; used.add(c[0])
        rows.append((CH, a, b, st, g, c[0], c[1], c[2]['divergence_pct'], c[2]['sequence_GT_orientation'], 'both', ed(fa.get(CH, a - 3, b + 3))))
    else:
        rows.append((CH, a, b, st, g, '', '', '', '', 'regex_only', ed(fa.get(CH, a - 3, b + 3))))
for c in cl:
    if c[0] not in used:
        rows.append((CH, '', '', '', '', c[0], c[1], c[2]['divergence_pct'], c[2]['sequence_GT_orientation'], 'cluster_only', ed(fa.get(CH, c[0] - 3, c[1] + 3))))
io.write_table(OUT + 'E1_67_vs_69.tsv', rows, 'chrom\tregex_start0\tregex_end\tregex_strand\tregex_match\tcluster_start0\tcluster_end\tcluster_divergence_pct\tcluster_sequence_GT\tcalled_by\tedit_distance_to_E1_consensus_window')
from collections import Counter
print(len(rx), 'regex;', len(cl), 'cluster;', Counter(r[9] for r in rows))
for r in rows:
    if r[9] != 'both': print(r)
# cluster copies within one regex hit (multiple)?
print('cluster copies outside 365-380 kb:', sum(1 for c in cl if not (A <= c[0] < Z)))
