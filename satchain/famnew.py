#!/usr/bin/env python3
"""Family of each new array class: BLAST of the new class consensuses (new03 03_array_consensus.tsv) against all family consensuses of both
subgenomes; best hit with identity >= 80 % over >= 50 % of the consensus; a same-subgenome family wins over a cross-subgenome one at
equal score; otherwise 'new:<array>'.
BLAST tabular format expected (as run for v4.7): qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen.
2026-11-10 (R2): coverage = query span (qend - qstart + 1) / qlen. It was alignment length / qlen, and the alignment length counts gap
columns, so coverage exceeded 1 on 57 (Gar) / 46 (Mac) v4.7 hits and changed the family of 8 Gar + 2 Mac new classes. A 6- to 11-column
table without qstart/qend falls back to the old rule (stated on stderr). FASTA written with LF line ends on Windows too.
usage: famnew.py export <G> <new03 dir> <fa> | assign <G> <new03 dir> <blast tsv> <out tsv>"""
import sys, csv, collections
csv.field_size_limit(1 << 30)
mode, G, D = sys.argv[1:4]
if mode == 'export':
    with open(sys.argv[4], 'w', newline='') as fh:
        for r in csv.DictReader(open(f'{D}/03_array_consensus.tsv'), delimiter='\t'): fh.write(f">{r['array_id']}|{r['monomer_class']}\n{r['consensus_sequence']}\n")
else:
    best = {}; nfall = 0
    for l in open(sys.argv[4]):
        if not l.strip() or l.startswith('#'): continue
        f = l.rstrip('\n').split('\t'); q, s, pid, ln, ql = f[0], f[1], float(f[2]), int(f[3]), int(f[-2])
        if len(f) >= 12: cov = (abs(int(f[5]) - int(f[4])) + 1) / ql          # query span / qlen (qstart, qend = columns 5, 6)
        else: cov = ln / ql; nfall += 1
        if pid < 80 or cov < 0.5: continue
        g, fam = s.split('|')[0], s.split('|')[1]; sc = pid * cov + (1 if g == G else 0)   # same-subgenome bonus of 1 point (pid x cov is on the 0-100 scale): a same-subgenome hit wins unless the cross-subgenome hit is > 1 point better (audit C19; documented 2026-11-01)
        if q not in best or sc > best[q][0]: best[q] = (sc, fam, g, pid, cov)
    with open(sys.argv[5], 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['array_id', 'monomer_class', 'family', 'hit_subgenome', 'identity', 'coverage'])
        n = collections.Counter()
        for r in csv.DictReader(open(f'{D}/03_array_consensus.tsv'), delimiter='\t'):
            q = f"{r['array_id']}|{r['monomer_class']}"; b = best.get(q)
            if b: w.writerow([r['array_id'], r['monomer_class'], b[1], b[2], b[3], round(b[4], 3)]); n['same' if b[2] == G else 'cross'] += 1
            else: w.writerow([r['array_id'], r['monomer_class'], f"new:{r['array_id']}", 'NA', 'NA', 'NA']); n['new'] += 1
    print(G, dict(n))
    if nfall: print(f'WARNING {nfall} BLAST rows without qstart/qend: coverage = alignment length / qlen for them', file=sys.stderr)
