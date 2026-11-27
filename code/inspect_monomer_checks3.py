"""inspect_monomer_checks3.py (plot inspection 2026-11-17). M: unit-length differences between subfamily / variant groups (length variants hidden by the
projection); N: every multiple-period family against every family of the sub-unit length; P: GarSat273 phase states."""
import csv, os, collections, sys
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from inspect_monomer_checks import project, V, O
comp = str.maketrans('ACGT', 'TGCA'); rc = lambda s: s.translate(comp)[::-1]
def cid(a, b):
    best = 0
    for q in (b, rc(b)):
        d = min(edlib.align(a, q + q, mode='HW', task='distance')['editDistance'], edlib.align(q, a + a, mode='HW', task='distance')['editDistance'])
        best = max(best, 1 - d / max(len(a), len(q)))
    return best
out = open(O + '/MNP_report.txt', 'w', newline='\n')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')
for G in ('Gar', 'Mac'):
    D = f'{V}/denovo_final_2026-11-17/{G}'
    fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
    seqs = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
    cop = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'): cop[r['family']].append(r)
    var = {}
    for r in csv.DictReader(open(f'{D}/copy_variants.tsv'), delimiter='\t'): var[(r['chrom'], r['start0'])] = r['variant']
    gal = set(x[:-4] for x in os.listdir(f'{D}/gallery/png'))
    A = {r['family']: r for r in csv.DictReader(open(f'{O}/A_linked_position_clustering_{G}.tsv'), delimiter='\t')}
    # ---- M
    n = k = 0; cl = [0, 0, 0, 0]
    with open(f'{O}/M_group_length_differences_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('family\tunit_bp\tgroups\tgroup_median_lengths\tlargest_length_difference_bp\tdifference_percent_of_unit\tlength_variant_groups\tlinked_positions_clustered_p\n')
        for f in sorted(gal, key=lambda f: -int(fams[f]['confident_bp'])):
            L = int(fams[f]['rep_length_bp']); g = collections.defaultdict(list)
            for r in cop.get(f, []):
                v = var.get((r['chrom'], r['start0'])); g[r['class_subfamily'] + ('.' + v.split('.', 1)[1] if v else '')].append(len(r['sequence']))
            g = {a: int(np.median(b)) for a, b in g.items() if len(b) >= 8 and '|' not in a and 'minor' not in a}
            if len(g) < 2: continue
            d = max(g.values()) - min(g.values()); lv = int(d >= max(3, 0.02 * L)); n += 1; k += lv
            p = A[f]['p_window'] if f in A else 'NA'
            if f in A: cl[(2 if float(p) <= 0.05 else 0) + lv] += 1
            fh.write(f"{f}\t{L}\t{len(g)}\t{';'.join(f'{a}:{b}' for a, b in sorted(g.items()))}\t{d}\t{100 * d / L:.1f}\t{lv}\t{p}\n")
    say(f'M {G}: gallery families with >= 2 groups (subfamily x variant, >= 8 copies): {n}; with a unit-length difference >= max(3 bp, 2 % of unit) between groups: {k}')
    say(f'   families with >= 3 linked positions: not clustered & no length variant {cl[0]}, not clustered & length variant {cl[1]}, clustered (p <= 0.05) & no length variant {cl[2]}, clustered & length variant {cl[3]}')
    # ---- N
    cx = [(f, seqs[F['representative']], int(F['confident_bp'])) for f, F in fams.items() if F['sequence_type'] == 'complex' and F['representative'] in seqs]
    tot = sum(b for _, _, b in cx); nm = bm = np_ = bp_ = 0
    with open(f'{O}/N_multiple_period_partner_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('family\tunit_bp\tconfident_bp\tdivision\tsubunit_bp\tself_identity_at_shift\tbest_partner_family_at_subunit_length\tpartner_unit_bp\tpartner_confident_bp\tsubunit_identity_to_partner\n')
        for r in csv.DictReader(open(f'{O}/C_subperiod_scan_{G}.tsv'), delimiter='\t'):
            if float(r['identity_at_shift']) < 0.80: continue
            f = r['family']; s = seqs[fams[f]['representative']]; kdiv = int(r['best_division']); L = len(s); sub = s[:round(L / kdiv)]
            nm += 1; bm += int(r['confident_bp']); best = ('none', 0, 0, 0.0)
            for g_, t, b in cx:
                if g_ == f or not 0.85 <= len(t) / len(sub) <= 1.18: continue
                i = cid(t, sub)
                if i > best[3]: best = (g_, len(t), b, i)
            if best[3] >= 0.80: np_ += 1; bp_ += int(r['confident_bp'])
            fh.write(f"{f}\t{L}\t{r['confident_bp']}\t{kdiv}\t{r['subunit_bp']}\t{r['identity_at_shift']}\t{best[0]}\t{best[1]}\t{best[2]}\t{best[3]:.3f}\n")
    say(f'N {G}: complex families scanned (unit >= 24 bp, >= 3 kb or in gallery): multiple-period (self identity >= 0.80 at 1/2, 1/3 or 1/4 unit) {nm} families, {bm / 1e6:.2f} Mb of {tot / 1e6:.2f} Mb complex confident bp; '
        f'of these {np_} ({bp_ / 1e6:.2f} Mb) have another family whose unit is the sub-unit (>= 80 % identical)')
# ---- P GarSat273
D = f'{V}/denovo_final_2026-11-17/Gar'
fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
seqs = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
var = {(r['chrom'], r['start0']): r['variant'] for r in csv.DictReader(open(f'{D}/copy_variants.tsv'), delimiter='\t')}
for f, P in (('GarSat273', [17, 18, 20, 46, 47, 49]), ('GarSat36', [20, 26, 56, 62]), ('GarSat10056', [15, 17, 18, 39, 41, 42])):
    rows = [r for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t') if r['family'] == f]
    ref = seqs[fams[f]['representative']]; M = np.array([project(ref, r['sequence']) for r in rows])
    hap = collections.Counter(''.join('ACGT-'[x] for x in row[[p - 1 for p in P]]) for row in M)
    say(f'P {f} (unit {len(ref)}): states at positions {P} (first half | second half): ' + ', '.join(f'{h[:len(P)//2]}|{h[len(P)//2:]} n{n_}' for h, n_ in hap.most_common(6)))
    # order along the array for the largest array
    by = collections.defaultdict(list)
    for r, row in zip(rows, M): by[r['array_id']].append((int(r['start0']), ''.join('ACGT-'[x] for x in row[[p - 1 for p in P]]), len(r['sequence'])))
    a = max(by, key=lambda k_: len(by[k_])); l_ = sorted(by[a]); gaps = np.diff([x[0] for x in l_])
    say(f'   array {a}: {len(l_)} sampled copies; distance between consecutive sampled copies modulo the unit ({len(ref)}): ' + str(collections.Counter(int(round((g_ % len(ref)) / (len(ref) / 2))) % 2 for g_ in gaps)) + ' (0 = same phase, 1 = shifted by half a unit)')
out.close()
