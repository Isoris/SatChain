#!/usr/bin/env python3
"""Family of each new array class: BLAST of the new class consensuses (new03 03_array_consensus.tsv) against all family consensuses of both
subgenomes; best hit with identity >= 80 % over >= 50 % of the consensus; a same-subgenome family wins over a cross-subgenome one at
equal score; otherwise 'new:<array>'.
BLAST tabular format expected (as run for v4.7): qseqid sseqid pident length qstart qend sstart send evalue bitscore qlen slen.
2026-11-10 (R2): coverage = query span (qend - qstart + 1) / qlen. It was alignment length / qlen, and the alignment length counts gap
columns, so coverage exceeded 1 on 57 (Gar) / 46 (Mac) v4.7 hits and changed the family of 8 Gar + 2 Mac new classes. A 6- to 11-column
table without qstart/qend falls back to the old rule (stated on stderr). FASTA written with LF line ends on Windows too.
2026-11-15 (v4.8, famnew for ALL arrays): (1) the main SAT arrays get their families here too (author decision: uniform, repo-native; the
old step 04 of the v4.5 pipeline is no longer used); 'apply' writes the assigned family into family_id of a 03_monomer_copies.tsv
(subfamily_id = 'unassigned'; nothing downstream reads it). (2) higher-order rule: a query at least HOR_RATIO x as long as the family
consensus (k-mer rescue units, e.g. 1,455 bp over a 200-bp monomer) is scored on the SUBJECT span / slen, so a composite unit that contains
a family's monomer takes that family (query coverage would be < 0.5 by construction).
2026-11-15 (fresh run): BLAST must be run with -dust no -soft_masking false. With the default dust filter, simple-repeat class
consensuses ((TG)n, (TTAGGG)n ...) are masked and get no hit (first fresh pass: 2,708 of 15,633 Gar main-array classes hit; 20 % of copies with a family).
Library BLASTed DOUBLED (each consensus twice) so any phase of a tandem unit aligns in full; slen in the table = the original length,
so the subject-span coverage is capped at 1.
usage: famnew.py export <G> <03 dir> <fa> | assign <G> <03 dir> <blast tsv> <out tsv> | apply <G> <03 dir> <famnew tsv>"""
import sys, csv, collections, os
csv.field_size_limit(1 << 30)
HOR_RATIO = 1.8
mode, G, D = sys.argv[1:4]
if mode == 'apply':
    fam = {(r['array_id'], r['monomer_class']): r['family'] for r in csv.DictReader(open(sys.argv[4]), delimiter='\t')}
    src = f'{D}/03_monomer_copies.tsv'; tmp = src + '.famtmp'; n = collections.Counter()
    with open(src, newline='') as fi, open(tmp, 'w', newline='') as fo:
        rd = csv.reader(fi, delimiter='\t'); w = csv.writer(fo, delimiter='\t', lineterminator='\n'); h = next(rd); w.writerow(h)
        ia, ic, ifam, isub = h.index('array_id'), h.index('monomer_class'), h.index('family_id'), h.index('subfamily_id')
        for row in rd:
            f = fam.get((row[ia], row[ic]), f'new:{row[ia]}'); row[ifam] = f; row[isub] = 'unassigned'
            n['new' if f.startswith('new:') else 'family'] += 1; w.writerow(row)
    os.replace(tmp, src); print(G, 'copies with family', dict(n)); sys.exit(0)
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
        sl = int(f[-1])
        if len(f) >= 12 and ql >= HOR_RATIO * sl: cov = max(cov, min(1.0, (abs(int(f[7]) - int(f[6])) + 1) / sl))   # v4.8: higher-order unit -> subject span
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
