"""patch_07_apply.py: definitions step 5 (denovo_apply_v3.py). It still hands the definitions over to the catalogue the way the catalogue
scripts read them (family_id / subfamily_id inside out/<set>/03_monomer_copies.tsv, famnew files, the family representatives), but:
  - the assignment now also has ITS OWN TABLE: <definitions>/<G>/class_assignments.tsv (array_id, monomer_class, set, family, subfamily,
    letter, sequence_type): one row per class of BOTH sets. Every assignment is per class, so this table is the complete record;
  - the step-03 tables themselves are no longer touched: the driver keeps them untouched in <run>/s03_pristine/<G>/<set>/ (md5 manifest)
    and this step rewrites only the working copies in out/ and new03_<G>/, which the DAG declares as 'updates';
  - SATCHAIN_APPLY_NEWSET=1 (off by default: decision D7) also writes family and letter into new03_<G>/03_monomer_copies.tsv. v4.9b wrote
    them only into the main set, so new-set copies kept family_id = unassigned (review G2 no. 3)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch
p = Patch('denovo_apply_v3.py')
p.rep("""p = f'{N}/famnew.tsv'; keep(p)""",
      """with open(f'{D}/class_assignments.tsv', 'w', newline='\\n') as fh:   # v5.0: the assignment as its own table (both sets, per class)
    fh.write('array_id\\tmonomer_class\\tset\\tfamily\\tsubfamily\\tletter\\tsequence_type\\tgood_copies\\n')
    for r in rows: fh.write('\\t'.join([r['array_id'], r['monomer_class'], r['set'], r['family'], r.get('subfamily', ''), r['letter'], r['sequence_type'], r['good_copies']]) + '\\n')
p = f'{N}/famnew.tsv'; keep(p)""", 'OWN TABLE: <definitions>/<G>/class_assignments.tsv written (both sets, per class)')
p.rep("""src = f'{O}/03_monomer_copies.tsv'; tmp = src + '.famtmp'; c = collections.Counter()
with open(src, newline='') as fi, open(tmp, 'w', newline='') as fo:
    rd = csv.reader(fi, delimiter='\\t'); w = csv.writer(fo, delimiter='\\t', lineterminator='\\n'); h = next(rd); w.writerow(h)
    ia, ic, ifam, isub = h.index('array_id'), h.index('monomer_class'), h.index('family_id'), h.index('subfamily_id')
    for row in rd:
        k = (row[ia], row[ic]); f = fam.get(k, f'new:{row[ia]}'); row[ifam] = f; row[isub] = let.get(k, 'unassigned')
        c['no class row' if k not in fam else 'unsupported' if f.startswith('new:') else 'family'] += 1; w.writerow(row)
os.replace(tmp, src)""",
      """c = collections.Counter()
for src in [f'{O}/03_monomer_copies.tsv'] + ([f'{N}/03_monomer_copies.tsv'] if os.environ.get('SATCHAIN_APPLY_NEWSET') == '1' else []):   # v5.0: new set only on decision D7
    tmp = src + '.famtmp'
    with open(src, newline='') as fi, open(tmp, 'w', newline='') as fo:
        rd = csv.reader(fi, delimiter='\\t'); w = csv.writer(fo, delimiter='\\t', lineterminator='\\n'); h = next(rd); w.writerow(h)
        ia, ic, ifam, isub = h.index('array_id'), h.index('monomer_class'), h.index('family_id'), h.index('subfamily_id')
        for row in rd:
            k = (row[ia], row[ic]); f = fam.get(k, f'new:{row[ia]}'); row[ifam] = f; row[isub] = let.get(k, 'unassigned')
            c['no class row' if k not in fam else 'unsupported' if f.startswith('new:') else 'family'] += 1; w.writerow(row)
    os.replace(tmp, src)""", 'OPTION SATCHAIN_APPLY_NEWSET=1 (off): family and letter also written into the new-set copy table; default behaviour unchanged')
p.rep("""if not os.path.exists(p + '.v45'): shutil.copy2(p, p + '.v45')""", """if os.path.exists(p) and not os.path.exists(p + '.v45'): shutil.copy2(p, p + '.v45')   # v5.0: the library of record is pinned as *.v45 by the driver""",
      'the pinned library (*.v45) is never overwritten; no error when the genome has no earlier library')
p.save()
