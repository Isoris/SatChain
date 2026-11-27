"""p1_scan.py (2026-11-17, pattern 1 'hidden multiples', step 1): period scan of EVERY supported class consensus of both genomes
(family representatives are class consensuses, so they are covered) and of two nulls made from each of them:
  shuffle1 = bases shuffled; shuffle2 = dinucleotide-preserving shuffle (Altschul-Erickson); NREP replicates each.
For each sequence and each n = 2..8 (sub-unit >= 7 bp): adjacent sub-unit identity A_n and the boundaries (p1_common.period_scan).
Outputs (P1_hidden_multiples/): scan_raw_<G>.tsv (one row per class: A_n and boundaries per n, internal short tandem tract),
null_raw_<G>.tsv (one row per class x null x replicate x n).
usage: p1_scan.py [NREP=3]"""
import sys, os, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_common as c
NREP = int(sys.argv[1]) if len(sys.argv) > 1 else 3
os.makedirs(c.OUT, exist_ok=True); t0 = time.time()
for G in ('Gar', 'Mac'):
    cls = c.load_classes(G); rng = random.Random(1117)
    with open(f'{c.OUT}/scan_raw_{G}.tsv', 'w', newline='\n') as fh, open(f'{c.OUT}/null_raw_{G}.tsv', 'w', newline='\n') as fn:
        fh.write('class\tfamily\tsequence_type\tunit_bp\tgood_bp\ttract_motif_bp\ttract_bp\t' + '\t'.join(f'A{n}\tcut{n}' for n in c.NS) + '\n')
        fn.write('class\tsequence_type\tunit_bp\tnull\treplicate\tn\tA\n')
        for r in cls:
            s = r['sequence']; sc = c.period_scan(s); q, t = c.tract(s)
            fh.write(f"{r['key']}\t{r['family']}\t{r['sequence_type']}\t{len(s)}\t{r['good_bp']}\t{q}\t{t}\t" +
                     '\t'.join(f'{sc[n][0]:.4f}\t{",".join(map(str, sc[n][1]))}' if n in sc else 'NA\tNA' for n in c.NS) + '\n')
            if 'N' in s: continue
            for nm, f in (('shuffle1', c.shuffle1), ('shuffle2', c.shuffle2)):
                for k in range(NREP):
                    for n, (a, _) in c.period_scan(f(s, rng)).items(): fn.write(f"{r['key']}\t{r['sequence_type']}\t{len(s)}\t{nm}\t{k}\t{n}\t{a:.4f}\n")
    print(G, len(cls), 'classes', f'{time.time() - t0:.0f} s', flush=True)
