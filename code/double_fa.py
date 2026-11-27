"""double_fa.py (2026-11-15): write each FASTA sequence twice in a row (headers kept), so a BLAST of any rotation (phase) of a tandem unit
aligns over its full length. BLAST output against the doubled DB gets its slen column halved back (wsl_famnew.sh), so famnew / 59d see
the original consensus lengths. usage: double_fa.py in.fa out.fa"""
import sys
seqs = []; h = None
for l in open(sys.argv[1]):
    l = l.rstrip('\r\n')
    if l.startswith('>'): seqs.append([l, []])
    elif l: seqs[-1][1].append(l)
with open(sys.argv[2], 'w', newline='\n') as fh:
    for h, s in seqs: s = ''.join(s); fh.write(f'{h}\n{s}{s}\n')
