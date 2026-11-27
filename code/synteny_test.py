"""synteny_test.py (2026-11-15): independent truth for the identity cut-offs. Satellite arrays at the SAME locus of the two haplotype
genomes (Gar, Mac) descend from one ancestral array, whatever their sequence identity is now; arrays at unrelated loci do not.
Locus = the nearest 1:1 orthologue genes left and right of a Gar array (<= FLANK bp away); when both map to one Mac chromosome and lie
<= SPAN apart there, the Mac arrays between them (+- PAD) are the syntenic candidates. For each Gar array: best identity (same rule as
denovo_families.py: circular, both strands, length ratio >= 0.7) between any of its founder class consensuses (C / K) and any founder
class of the syntenic Mac arrays. Control: the same Gar array against the same NUMBER of Mac arrays drawn at random (REPS draws).
Outputs: synteny_pairs.tsv (one row per Gar array with a syntenic candidate), synteny_cutoffs.tsv (share >= cut, syntenic vs random,
per unit-length stratum of the best Gar class)
usage: synteny_test.py <pairs_1to1 tsv> <out dir>"""
import sys, os, csv, bisect, random, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); PAIRS, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True)
FLANK = 500_000; SPAN = 2_000_000; PAD = 100_000; REPS = 5; CUTS = [60, 65, 70, 75, 80, 85, 90, 95]; rng = random.Random(11)
def arrays(G):
    A = {}
    for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
        for r in csv.DictReader(open(d + '/03_array_consensus.tsv'), delimiter='\t'):
            s = r['consensus_sequence'].upper()
            if r['monomer_class'][0] == 'P' or len(s) < 8 or s.count('N') > 0.1 * len(s): continue
            a = A.setdefault(r['array_id'], dict(chrom=r['chrom'], start=int(r['start_0based']), end=int(r['end']), cls=[]))
            a['cls'].append((r['monomer_class'], s, int(r['n_copies_in_class'])))
    return A
GA = arrays('Gar'); MA = arrays('Mac'); print('arrays with founder classes: Gar', len(GA), 'Mac', len(MA), flush=True)
anc = collections.defaultdict(list)
for r in csv.DictReader(open(PAIRS), delimiter='\t'):
    try: anc[r['gc']].append((float(r['gp']), r['mc'], float(r['mp'])))
    except ValueError: pass
for c in anc: anc[c].sort()
mby = collections.defaultdict(list)
for k, a in MA.items(): mby[a['chrom']].append((a['start'], a['end'], k))
for c in mby: mby[c].sort()
mall = list(MA)
def best(ga, mids):
    b = (-1.0, '', '', '', 0)
    for cn, s, _ in ga['cls']:
        for m in mids:
            for mc, t, _ in MA[m]['cls']:
                v = ft.pair_id(s, t, max(b[0], 40))
                if v > b[0]: b = (v, cn, m, mc, len(s))
    return b
rows = []
for k, a in GA.items():
    L = anc.get(a['chrom'])
    if not L: continue
    pos = [x[0] for x in L]; i = bisect.bisect_left(pos, a['start']); j = bisect.bisect_right(pos, a['end'])
    if i == 0 or j >= len(L): continue
    l, r = L[i - 1], L[j]
    if a['start'] - l[0] > FLANK or r[0] - a['end'] > FLANK or l[1] != r[1] or abs(l[2] - r[2]) > SPAN: continue
    lo, hi = min(l[2], r[2]) - PAD, max(l[2], r[2]) + PAD
    mids = [m for s, e, m in mby[l[1]] if e > lo and s < hi]
    if not mids: rows.append((k, a, l[1], lo, hi, 0, None, [])); continue
    rows.append((k, a, l[1], lo, hi, len(mids), best(a, mids), [best(a, rng.sample(mall, len(mids))) for _ in range(REPS)]))
    if len(rows) % 500 == 0: print(len(rows), flush=True)
with open(f'{OUT}/synteny_pairs.tsv', 'w', newline='\n') as fh:
    fh.write('gar_array\tgar_chrom\tgar_start\tgar_end\tmac_chrom\tmac_from\tmac_to\tn_mac_arrays\tbest_identity\tgar_class\tgar_class_length\tmac_array\tmac_class\trandom_best_identities\n')
    for k, a, mc, lo, hi, nm, b, rb in rows:
        fh.write(f"{k}\t{a['chrom']}\t{a['start']}\t{a['end']}\t{mc}\t{int(lo)}\t{int(hi)}\t{nm}\t" + (f"{b[0]:.1f}\t{b[1]}\t{b[4]}\t{b[2]}\t{b[3]}\t" if b and b[0] >= 0 else 'NA\tNA\tNA\tNA\tNA\t')
                 + (','.join(f'{x[0]:.1f}' if x[0] >= 0 else '<40' for x in rb) or 'NA') + '\n')
have = [r for r in rows if r[5] > 0]
print(f'Gar arrays with a bracketed locus: {len(rows)}; with >= 1 Mac array there: {len(have)}')
with open(f'{OUT}/synteny_cutoffs.tsv', 'w', newline='\n') as fh:
    fh.write('length_stratum\tn_gar_arrays\t' + '\t'.join(f'syntenic>={c}\trandom>={c}' for c in CUTS) + '\n')
    for st in ['all'] + [f'{a}-{b - 1}' for a, b in ft.STRATA]:
        def unit(r): return max(len(s) for _, s, _ in r[1]['cls']) if not (r[6] and r[6][0] >= 0) else r[6][4]
        sel = [r for r in have if st == 'all' or ft.stratum(unit(r)) == st]
        if not sel: continue
        sv = np.array([r[6][0] for r in sel]); rv = np.array([x[0] for r in sel for x in r[7]])
        fh.write(f'{st}\t{len(sel)}\t' + '\t'.join(f'{(sv >= c).mean():.3f}\t{(rv >= c).mean():.3f}' for c in CUTS) + '\n')
print('done')
