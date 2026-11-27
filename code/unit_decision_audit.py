"""unit_decision_audit.py (2026-11-20; dry run, nothing in the pipeline changes): evidence-based decision for the hidden-multiple split of
step 03, replacing a length floor. Question per proposed reduction: does the shorter unit carry reproducible sequence information beyond
what an even shorter PRIMITIVE motif (1-6 bp) already explains? Measured on the actual genomic copies of the sub-units (v4.9 step-03
copies, imperfections and interruptions included), not only on the consensus.
  primitive share of a sequence = max over p = 1..6 of the share of positions i with s[i] == s[i+p] (the share a tandem of a p-bp motif
  would explain); computed per copy, median over up to NCOPY copies per sub-unit class (reservoir sample), and on the sub-unit consensus.
  information beyond the primitive motif = 1 - primitive share.
Decision (proposal, v2 2026-11-20): REJECT when the sub-unit consensus (mean over slots) OR the genome (median over 100-bp windows starting
at sampled sub-unit copies: real sequence with interruptions, long enough to estimate; single 8-bp copies were too noisy) has primitive
share >= PRIM_MAX 0.85 (the same 85 % as the 'micro' rule of denovo_v3.py); otherwise PROMOTE. REJECT (the shorter unit is a redundant multiple of the
primitive motif: keep the parent class, record the period call). A reduction with several slot classes is promoted when its slots pass
on average. Rows that v4.9 did not apply (weak, guard) are reported but not judged.
Targets checked by name: Mac_SAT01513 C02 (35 -> 4 x 8.8, (AC)n), Mac_SAT01513 K01 (30 -> 3 x 10, CACCACTACA-type), Mac_SAT01280 K03,
MacSat168 = Mac_SAT01422 C01 (641 -> 3 x ~214), MacSat03-type 675 -> 3 x 225 (found by parent length 640-700 and n = 3).
Outputs run/subunit_floor_2026-11-20/unit_decision_audit.tsv and _summary.txt. usage: unit_decision_audit.py (no arguments)"""
import sys, csv, random, collections
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/run/subunit_floor_2026-11-20'; TAB = chr(9); NL = chr(10)
PRIM_MAX, NCOPY, WIN = 0.85, 100, 100; rng = random.Random(11)
csv.field_size_limit(10 ** 9)


def prim(s):
    s = s.upper(); best = 0.0
    for p in range(1, 7):
        if len(s) <= p: continue
        best = max(best, sum(1 for i in range(len(s) - p) if s[i] == s[i + p]) / (len(s) - p))
    return best


rows_out, summ = [], []
FA = {G: io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa') for G in ('Gar', 'Mac')}
for G in ('Gar', 'Mac'):
    for d in (f'{V9}/out/fClaHyb_{G}_satellites', f'{V9}/new03_{G}'):
        red = list(csv.DictReader(open(f'{d}/03_unit_reduction.tsv'), delimiter=TAB))
        want = collections.defaultdict(set)                            # array -> sub-unit classes of applied reductions
        for r in red:
            if r['decision'] == 'applied' and r['subunit_classes'] != 'NA':
                for x in r['subunit_classes'].split(','): want[r['array_id']].add(x.split('>')[-1])
        samp = collections.defaultdict(list); seen = collections.Counter()
        with open(f'{d}/03_monomer_copies.tsv') as fh:
            h = next(fh).rstrip(NL).split(TAB); ia, ic, iq = h.index('array_id'), h.index('monomer_class'), h.index('sequence'); ich, ist = h.index('chrom'), h.index('genomic_start_0based'); iid = h.index('best_alignment_identity')
            for l in fh:
                f = l.rstrip(NL).split(TAB)
                a = f[ia]
                if a not in want or f[ic] not in want[a]: continue
                try:
                    if float(f[iid]) < 80: continue          # 2026-11-20 v3: only copies the run builder would use (>= 80 %); low tiles lie on unrelated sequence
                except ValueError: continue
                k = (a, f[ic]); seen[k] += 1
                v = (f[ich], int(f[ist]))
                if len(samp[k]) < NCOPY: samp[k].append(v)
                else:
                    j = rng.randrange(seen[k])
                    if j < NCOPY: samp[k][j] = v
        for r in red:
            sub = float(r['subunit_bp']); pc = r['parent_consensus']; b = [int(x) for x in r['boundaries'].split(',')]
            subs = [pc[b[i]:b[i + 1]] for i in range(len(b) - 1)]; cons_p = float(np.mean([prim(x) for x in subs]))
            cls = [x.split('>')[-1] for x in r['subunit_classes'].split(',')] if r['subunit_classes'] != 'NA' else []
            cp = [float(np.median([prim(FA[G].get(ch, st, st + WIN)) for ch, st in samp[(r['array_id'], c)]])) for c in cls if samp.get((r['array_id'], c))]
            copy_p = float(np.mean(cp)) if cp else float('nan')
            judged = r['decision'] == 'applied'
            prim_hit = cons_p >= PRIM_MAX or (cp and copy_p >= PRIM_MAX)
            new = ('reject: multiple of a primitive motif' if prim_hit else 'promote') if judged else 'not applied in v4.9 (' + r['decision'] + ')'
            floor = ('promote' if sub >= 100 else 'reject: below 100 bp') if judged else ''
            rows_out.append((G, r['array_id'], r['parent_class'], r['parent_unit_bp'], r['n_subunits'], r['subunit_bp'], r['unit_label'], r['confidence'], r['decision'],
                             round(cons_p, 3), round(copy_p, 3) if cp else '', sum(len(samp.get((r['array_id'], c), [])) for c in cls), new, floor, '|'.join(subs) if len(pc) <= 120 else f'{len(subs)} sub-units'))
io.write_table(f'{OUT}/unit_decision_audit.tsv', rows_out, TAB.join(['genome', 'array_id', 'parent_class', 'parent_unit_bp', 'n_subunits', 'subunit_bp', 'unit_label', 'confidence',
               'v49_decision', 'primitive_share_consensus', 'primitive_share_genome_100bp_windows_median', 'copies_sampled', 'evidence_decision', 'floor100_decision', 'subunits_if_short']))
J = [r for r in rows_out if r[8] == 'applied']
lines = [f'applied v4.9 reductions judged: {len(J)}']
for G in ('Gar', 'Mac'):
    for lo, hi, nm in ((0, 10, '< 10 bp'), (10, 100, '10-99 bp'), (100, 1e9, '>= 100 bp')):
        x = [r for r in J if r[0] == G and lo <= float(r[5]) < hi]
        lines.append(f'{G} sub-unit {nm}: {len(x)} reductions; evidence rule promotes {sum(1 for r in x if r[12] == "promote")}, rejects {sum(1 for r in x if r[12] != "promote")}')
lines.append('disagreements with the 100-bp floor: ' + str(collections.Counter((r[12].split(':')[0], r[13].split(':')[0]) for r in J)))
tg = [('Mac', 'Mac_SAT01513', 'C02'), ('Mac', 'Mac_SAT01513', 'K01'), ('Mac', 'Mac_SAT01280', 'K03'), ('Mac', 'Mac_SAT01422', 'C01'), ('Gar', 'Gar_SAT01022', 'C02')]
for G, a, c in tg:
    for r in rows_out:
        if r[0] == G and r[1] == a and r[2] == c: lines.append(f'TARGET {a} {c}: {r[3]} bp -> {r[4]} x {r[5]} ({r[6]}); primitive share consensus {r[9]}, copies {r[10]} (n {r[11]}) -> {r[12]} | floor: {r[13]} | {r[14][:90]}')
m03 = [r for r in J if 640 <= float(r[3]) <= 700 and r[4] == '3']
for r in m03[:6]: lines.append(f'675-type {r[0]} {r[1]} {r[2]}: {r[3]} -> 3 x {r[5]}; copies {r[10]} -> {r[12]}')
open(f'{OUT}/unit_decision_audit_summary.txt', 'w').write(NL.join(lines)); print(NL.join(lines))
