"""denovo_apply.py (2026-11-15): hand the de novo letters / families (denovo_families.py) to the chain, in the files famnew wrote:
<03 dir>/famnew_set.tsv for out/ and new03_<G>/, new03_<G>/famnew.tsv (both sets, read by 59 / 59d), and family_id + subfamily_id
(= letter) of out/.../03_monomer_copies.tsv; out/.../04_satellite_family_consensuses.fa = de novo representatives (v4.5 file kept as *.v45). The BLAST famnew files of the same names are kept as *.blast_pass3. Classes excluded
from the clustering (N > 10 %) keep 'new:<array>'.
usage: denovo_apply.py <G> <denovo dir of G>"""
import sys, os, csv, collections, shutil
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); G, D = sys.argv[1:3]
O = f'{R}/out/fClaHyb_{G}_satellites'; N = f'{R}/new03_{G}'
rows = list(csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t')); fam = {}; let = {}
for d, st in ((O, 'existing'), (N, 'new')):
    p = f'{d}/famnew_set.tsv'
    if os.path.exists(p) and not os.path.exists(p + '.blast_pass3'): shutil.copy2(p, p + '.blast_pass3')
    with open(p, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['array_id', 'monomer_class', 'family', 'hit_subgenome', 'identity', 'coverage', 'letter', 'origin'])
        for r in rows:
            if r['set'] != st: continue
            f = r['family'] if r['family'] != 'N_MASKED' else f"new:{r['array_id']}"; l = r['letter'] if r['family'] != 'N_MASKED' else 'unassigned'
            fam[(r['array_id'], r['monomer_class'])] = f; let[(r['array_id'], r['monomer_class'])] = l
            w.writerow([r['array_id'], r['monomer_class'], f, G, 'NA', 'NA', l, r['origin']])
p = f'{N}/famnew.tsv'
if os.path.exists(p) and not os.path.exists(p + '.blast_pass3'): shutil.copy2(p, p + '.blast_pass3')
with open(p, 'w', newline='\n') as fh:
    fh.write(open(f'{N}/famnew_set.tsv').read()); fh.write(''.join(open(f'{O}/famnew_set.tsv').readlines()[1:]))
src = f'{O}/03_monomer_copies.tsv'; tmp = src + '.famtmp'; n = collections.Counter()
with open(src, newline='') as fi, open(tmp, 'w', newline='') as fo:
    rd = csv.reader(fi, delimiter='\t'); w = csv.writer(fo, delimiter='\t', lineterminator='\n'); h = next(rd); w.writerow(h)
    ia, ic, ifam, isub = h.index('array_id'), h.index('monomer_class'), h.index('family_id'), h.index('subfamily_id')
    for row in rd:
        k = (row[ia], row[ic]); f = fam.get(k, f'new:{row[ia]}'); row[ifam] = f; row[isub] = let.get(k, 'unassigned')
        n['no class row' if k not in fam else 'new:' if f.startswith('new:') else 'family'] += 1; w.writerow(row)
os.replace(tmp, src); print(G, 'copies', dict(n))
# family consensus file read by 59g (other-satellite references): the de novo representatives; the v4.5 library is kept as *.v45
p = f'{O}/04_satellite_family_consensuses.fa'
if not os.path.exists(p + '.v45'): shutil.copy2(p, p + '.v45')
shutil.copy2(f'{D}/family_representatives.fa', p); print(G, 'family consensus file replaced by the de novo representatives')
