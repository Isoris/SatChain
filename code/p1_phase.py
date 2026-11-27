"""p1_phase.py (2026-11-17, pattern 1 'hidden multiples', step 4): PHASE ARTEFACTS. In a family whose unit is n sub-units, two
groups (subfamilies V, letters L, copy variants a / b) can be the same unit read k sub-units later. Test (p1_utils.phase_test):
group consensuses on the positions of the family representative; D0 = positions that differ in place, Dk = positions that differ
when the second group is read k slots later (through the sub-unit alignment of the representative). Artefact when
Dk <= max(1, 2 % of the compared positions) and Dk <= 0.34 x D0 and D0 >= 2.
Layers tested for every family whose representative is a multiple (calls_<G>.tsv):
  copies_subfamily  consensus of the sampled copies per copy_variant_group (sampled_copies.tsv; >= 8 copies)
  copies_variant    consensus of the sampled copies per variant (copy_variants.tsv; >= 8 copies)
  class_subfamily   the subfamily representatives (class consensuses) projected on the family representative
  class_letter      the letter representatives projected on the family representative
The projection rotates each copy / consensus onto the representative (satutils.seq.project), so a group can only stay out of phase
when the rotated reading is not better over the whole unit: the test says where that happened.
Also, for every artefact pair of the copy layers: the order of the two groups along the largest array (runs, switches).
Outputs: detector_phase_artefact.tsv (all pairs tested, both genomes), phase_artefacts.tsv (artefact rows only)
usage: p1_phase.py"""
import sys, os, csv, collections, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'satutils_contrib'))
import p1_common as c, p1_utils as u
from satutils import seq as sq
MINC = 8; rows = []
def cons(M):
    return ''.join('ACGT'[np.bincount(col[col < 4], minlength=4).argmax()] if (col < 4).sum() >= max(3, 0.5 * len(col)) else '-' for col in M.T)
for G in ('Gar', 'Mac'):
    D = f'{c.DEF}/{G}'; cls = {r['key']: r for r in c.load_classes(G)}
    calls = {r['class']: r for r in csv.DictReader(open(f'{c.OUT}/calls_{G}.tsv'), delimiter='\t')}
    fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
    mult = {f: calls[F['representative']] for f, F in fams.items() if F['representative'] in calls and int(calls[F['representative']]['n']) > 1}
    var = {(r['chrom'], r['start0']): r['variant'] for r in csv.DictReader(open(f'{D}/copy_variants.tsv'), delimiter='\t')}
    cop = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'):
        if r['family'] in mult: cop[r['family']].append(r)
    subs = collections.defaultdict(list); lets = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/subfamilies.tsv'), delimiter='\t'):
        if r['family'] in mult: subs[r['family']].append(r)
    for r in csv.DictReader(open(f'{D}/letters.tsv'), delimiter='\t'):
        if r['family'] in mult: lets[r['family']].append(r)
    for f, C in sorted(mult.items(), key=lambda x: -int(fams[x[0]]['confident_bp'])):
        ref = cls[C['class']]['sequence']; b = [int(x) for x in C['boundaries'].split(',')]; layers = {}
        if cop[f]:
            M = np.array([sq.project(ref, r['sequence']) for r in cop[f]]); g1 = collections.defaultdict(list); g2 = collections.defaultdict(list)
            for i, r in enumerate(cop[f]):
                if r['copy_variant_group'].startswith('V'): g1[f + '.' + r['copy_variant_group']].append(i)
                v = var.get((r['chrom'], r['start0']))
                if v and v != 'NA' and '|' not in v: g2[v].append(i)
            layers['copies_subfamily'] = {g: (cons(M[ix]), len(ix)) for g, ix in g1.items() if len(ix) >= MINC}
            layers['copies_variant'] = {g: (cons(M[ix]), len(ix)) for g, ix in g2.items() if len(ix) >= MINC}
        pr = lambda k: ''.join('ACGT-'[x] for x in sq.project(ref, cls[k]['sequence']))
        layers['class_subfamily'] = {r['subfamily']: (pr(r['representative']), int(r['confident_bp'])) for r in subs[f]}
        layers['class_letter'] = {r['letter']: (pr(r['representative']), int(r['confident_bp'])) for r in lets[f][:12]}
        for lay, g in layers.items():
            if len(g) < 2: continue
            for r in u.detect_phase_artefact(f, ref, b, g, genome=G, locus=C['array_id']):
                r.update(layer=lay, n=C['n'], unit_bp=len(ref), family_confident_bp=fams[f]['confident_bp'], order_along_largest_array='NA')
                if r['item'] == 'phase artefact' and lay.startswith('copies'):
                    lab = {}
                    for x in cop[f]:
                        gname = f + '.' + x['copy_variant_group'] if lay == 'copies_subfamily' else var.get((x['chrom'], x['start0']))
                        if gname in (r['group_a'], r['group_b']): lab.setdefault(x['array_id'], []).append((int(x['start0']), 'A' if gname == r['group_a'] else 'B'))
                    a = max(lab, key=lambda k: len(lab[k])); s = ''.join(x[1] for x in sorted(lab[a])); sw = sum(1 for i in range(1, len(s)) if s[i] != s[i - 1])
                    r['order_along_largest_array'] = f'{a}: {len(s)} sampled copies, {sw} switches, longest run {max(len(list(x)) for _, x in itertools.groupby(s))}; start {s[:60]}'
                rows.append(r)
h = list(u.SHARED) + ['unit', 'layer', 'group_a', 'group_b', 'copies_a', 'copies_b', 'n', 'unit_bp', 'family_confident_bp', 'order_along_largest_array']
for name, keep in (('detector_phase_artefact.tsv', lambda r: True), ('phase_artefacts.tsv', lambda r: r['item'] == 'phase artefact')):
    with open(f'{c.OUT}/{name}', 'w', newline='\n') as fh:
        fh.write('\t'.join(h) + '\n')
        for r in rows:
            if keep(r): fh.write('\t'.join(str(r.get(k, '')) for k in h) + '\n')
print('pairs tested', len(rows), 'artefacts', sum(r['item'] == 'phase artefact' for r in rows))
for r in rows:
    if r['item'] == 'phase artefact': print(r['genome'], r['layer'], r['group_a'], r['group_b'], r['evidence'], r['copies_a'], r['copies_b'], r['order_along_largest_array'][:120])
