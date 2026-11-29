"""denovo_apply_v3.py (2026-11-16): hand the de novo families and letters of denovo_v3.py to the chain, in the files famnew wrote:
  <03 dir>/famnew_set.tsv for out/ and new03_<G>/ ; new03_<G>/famnew.tsv (both sets; read by 59 / 59d)
  out/.../03_monomer_copies.tsv: family_id = family, subfamily_id = letter
  out/.../04_satellite_family_consensuses.fa = the de novo family representatives (read by 59g); v4.5 file kept as *.v45
  new03_<G>/new_allvsall.tsv = EMPTY: unsupported classes (fewer than 8 copies >= 80 % identical to the class) have no family; they
  keep 'new:<array>' and 59d names each on its own (no BLAST grouping of them).
The BLAST famnew files of the same names are kept once as *.blast_pass3.
usage: denovo_apply_v3.py <G> <denovo_v3 dir of G>"""
import sys, os, csv, collections, shutil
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
O, N = sdirs(G, R)
def keep(p):
    if os.path.exists(p) and not os.path.exists(p + '.blast_pass3'): shutil.copy2(p, p + '.blast_pass3')
rows = list(csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t')); fam = {}; let = {}; n = collections.Counter()
for d, st in ((O, 'existing'), (N, 'new')):
    p = f'{d}/famnew_set.tsv'; keep(p)
    with open(p, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['array_id', 'monomer_class', 'family', 'hit_subgenome', 'identity', 'coverage', 'letter', 'sequence_type', 'good_copies'])
        for r in rows:
            if r['set'] != st: continue
            u = r['family'] == 'unsupported'; f = f"new:{r['array_id']}" if u else r['family']; l = 'unassigned' if u else r['letter']
            fam[(r['array_id'], r['monomer_class'])] = f; let[(r['array_id'], r['monomer_class'])] = l; n[(st, 'unsupported' if u else 'family')] += 1
            w.writerow([r['array_id'], r['monomer_class'], f, G, r['identity_to_representative'], 'NA', l, r['sequence_type'], r['good_copies']])
with open(f'{D}/class_assignments.tsv', 'w', newline='\n') as fh:   # v5.0: the assignment as its own table (both sets, per class)
    fh.write('array_id\tmonomer_class\tset\tfamily\tsubfamily\tletter\tsequence_type\tgood_copies\n')
    for r in rows: fh.write('\t'.join([r['array_id'], r['monomer_class'], r['set'], r['family'], r.get('subfamily', ''), r['letter'], r['sequence_type'], r['good_copies']]) + '\n')
p = f'{N}/famnew.tsv'; keep(p)
with open(p, 'w', newline='\n') as fh:
    fh.write(open(f'{N}/famnew_set.tsv').read()); fh.write(''.join(open(f'{O}/famnew_set.tsv').readlines()[1:]))
p = f'{N}/new_allvsall.tsv'; keep(p); open(p, 'w').close()
c = collections.Counter()
for src in [f'{O}/03_monomer_copies.tsv'] + ([f'{N}/03_monomer_copies.tsv'] if os.environ.get('SATCHAIN_APPLY_NEWSET') == '1' else []):   # v5.0: new set only on decision D7
    tmp = src + '.famtmp'
    with open(src, newline='') as fi, open(tmp, 'w', newline='') as fo:
        rd = csv.reader(fi, delimiter='\t'); w = csv.writer(fo, delimiter='\t', lineterminator='\n'); h = next(rd); w.writerow(h)
        ia, ic, ifam, isub = h.index('array_id'), h.index('monomer_class'), h.index('family_id'), h.index('subfamily_id')
        for row in rd:
            k = (row[ia], row[ic]); f = fam.get(k, f'new:{row[ia]}'); row[ifam] = f; row[isub] = let.get(k, 'unassigned')
            c['no class row' if k not in fam else 'unsupported' if f.startswith('new:') else 'family'] += 1; w.writerow(row)
    os.replace(tmp, src)
p = f'{O}/04_satellite_family_consensuses.fa'
if os.path.exists(p) and not os.path.exists(p + '.v45'): shutil.copy2(p, p + '.v45')   # v5.0: the library of record is pinned as *.v45 by the driver
shutil.copy2(f'{D}/family_representatives.fa', p)
print(G, 'classes', dict(n)); print(G, 'copies', dict(c))
