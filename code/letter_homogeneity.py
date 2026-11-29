"""letter_homogeneity.py (2026-11-16): homogeneity inside each letter (subfamily) and each family of denovo_v3.py. Two levels:
  between classes  pairwise identity of the member class consensuses (circular, both strands; rule of denovo_v3.py): mean and minimum
  between copies   identity of the genomic copies to their own class consensus (best_alignment_identity of step 03), over the
                   confident copies (>= 80 %): bp-weighted mean; and confident share = confident bp / all tile bp of the member classes
homogeneity label of a letter: 'homogeneous' when the minimum class-pair identity is >= 90 % (or one class) and the copy mean is >= 90 %;
'variable' otherwise. Simple-repeat groups get the copy level only.
Outputs in <dir>/: letters_homogeneity.tsv, families_homogeneity.tsv
usage: letter_homogeneity.py <G> <denovo_v3 dir of G>"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); G, D = sys.argv[1:3]
def sdirs(G, R):
    """the step-03 folders (existing set, new set) of a genome, from the genome config (sc5: the prefix of the genome) and no longer a
    fixed 'fClaHyb_<G>' (2026-11-29, RUN1: any configured genome); a genome that is not in the config keeps the old pattern"""
    import os, sys
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path: sys.path.insert(0, here)      # the driver runs python -P: the script folder is not on the path
    import sc5
    try: return sc5.out_dir(G, R), sc5.new_dir(G, R)
    except (KeyError, FileNotFoundError): return f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'
seq = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
cls = [r for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t') if r['family'] != 'unsupported']
key = {(r['array_id'], r['monomer_class']): r for r in cls}
cp = collections.defaultdict(lambda: [0.0, 0])           # class -> [sum identity x bp, bp] over confident copies
for d in sdirs(G, R):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); ia, ic, il, ii = [h.index(x) for x in ('array_id', 'monomer_class', 'observed_length_bp', 'best_alignment_identity')]
        for r in rd:
            k = (r[ia], r[ic])
            if k not in key: continue
            try: L = int(r[il]); v = float(r[ii])
            except ValueError: continue
            if v >= 80: c = cp[k]; c[0] += v * L; c[1] += L
def table(level, out):
    mem = collections.defaultdict(list)
    for r in cls: mem[r[level]].append(r)
    with open(out, 'w', newline='\n') as fh:
        fh.write(f'{level}\tfamily\tsequence_type\tn_classes\tn_arrays\tconfident_bp\tclass_pair_identity_mean\tclass_pair_identity_min\tcopy_identity_mean\tconfident_share_of_tiles\thomogeneity\n')
        for name, m in sorted(mem.items(), key=lambda kv: -sum(int(r['good_bp']) for r in kv[1])):
            ks = [(r['array_id'], r['monomer_class']) for r in m]; gb = sum(int(r['good_bp']) for r in m); st = m[0]['sequence_type']
            w = sum(cp[k][1] for k in ks); cm = sum(cp[k][0] for k in ks) / w if w else float('nan')
            share = gb / max(1, sum(int(r['copies']) * int(r['length_bp']) for r in m))
            if st != 'complex' or len(m) == 1: pm = pn = float('nan')
            else:
                top = sorted(m, key=lambda r: -int(r['good_bp']))[:60]; v = []
                for i, a in enumerate(top):
                    for b in top[i + 1:]:
                        x = ft.pair_id(seq[a['array_id'] + '|' + a['monomer_class']], seq[b['array_id'] + '|' + b['monomer_class']], 0); v.append(max(x, 0.0))
                pm, pn = float(np.mean(v)), float(np.min(v))
            lab = 'simple repeat' if st != 'complex' else 'homogeneous' if (len(m) == 1 or pn >= 90) and cm >= 90 else 'variable'
            f = lambda x: 'NA' if x != x else f'{x:.1f}'
            fh.write(f"{name}\t{m[0]['family']}\t{st}\t{len(m)}\t{len({r['array_id'] for r in m})}\t{gb}\t{f(pm)}\t{f(pn)}\t{f(cm)}\t{min(1.0, share):.2f}\t{lab}\n")
table('letter', f'{D}/letters_homogeneity.tsv'); table('family', f'{D}/families_homogeneity.tsv')
if 'subfamily' in cls[0]: table('subfamily', f'{D}/subfamilies_homogeneity.tsv')   # 2026-11-17: three-level definition (denovo_final.py)
L = list(csv.DictReader(open(f'{D}/letters_homogeneity.tsv'), delimiter='\t')); c = collections.Counter(); b = collections.Counter()
for r in L: c[r['homogeneity']] += 1; b[r['homogeneity']] += int(r['confident_bp'])
tot = sum(b.values()); print(G, 'letters:', {k: f'{c[k]} ({100 * b[k] / tot:.1f} % of confident bp)' for k in c})
for r in L[:12]: print('  ', r['letter'], r['n_classes'], 'classes', r['confident_bp'], 'bp | class pairs mean', r['class_pair_identity_mean'], 'min', r['class_pair_identity_min'], '| copies', r['copy_identity_mean'], '|', r['homogeneity'])
