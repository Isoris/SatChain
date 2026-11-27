"""patch_01_bugs.py: defects found by the 2026-11-25 review, fixed in the v5.0 copies (run once after assemble_v5.py)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch

# 53 / 53b: runs that step 56 split at an assembly gap carry array_id '<array>~g<n>'; no step-03 copy has that id, so those runs got
# 0 copies (v4.9: 646 Gar and 2,626 Mac satellite runs). The parent array is array_id_v46 (the id without the gap suffix).
p = Patch('53_array_segmentation.py')
p.rep("arrays = [dict(array_id=r['run_id'], parent=r['array_id'], chrom=r['chrom']",
      "arrays = [dict(array_id=r['run_id'], parent=(r.get('array_id_v46') or r['array_id'].split('~')[0]), chrom=r['chrom']",
      "BUG FIX (review G3 no. 2, high): run mode looked up a run's copies with the catalogue array_id; gap-split runs ('<array>~g<n>') matched no step-03 row and got 0 copies. The parent is now array_id_v46 (or the id before '~').")
p.header(["run mode: parent array = array_id_v46 (gap-split runs '<array>~g<n>' had 0 copies before)"]); p.save()

p = Patch('53b_topology_compare.py')
p.rep("arrays = {r['run_id']: dict(array_id=r['run_id'], parent=r['array_id'], chrom=r['chrom']",
      "arrays = {r['run_id']: dict(array_id=r['run_id'], parent=(r.get('array_id_v46') or r['array_id'].split('~')[0]), chrom=r['chrom']",
      "BUG FIX (review G3 no. 2, high): same parent-array fix as 53 (gap-split runs had topology rows built without copies).")
p.header(["run mode: parent array = array_id_v46 (gap-split runs '<array>~g<n>' had no copies before)"]); p.save()

# 59g: the 59b table is keyed on the provisional family of pass 1, the lookup used family_v46: NewSat families lost ratio_59b,
# unit_share and top_class (v4.9: 219 Gar, 83 Mac families).
p = Patch('59g_unit_content.py')
p.rep("b = b59.get(f, {}); ec59b, gf59b = label_59b(rs)",
      "b = b59.get(f) or b59.get(big.get('family', ''), {}); ec59b, gf59b = label_59b(rs)   # v5.0: 59b is keyed on the provisional family",
      "BUG FIX (review G3 no. 9): 59b_gene_arrays is keyed on the provisional family, the lookup used family_v46 only; fall back to the provisional family of the largest run (v4.9: 219 Gar / 83 Mac families had empty ratio_59b, unit_share, top_class).")
p.save()

# 59: centromere intervals. 31_centromere_summary.tsv came from the v4.5 step 31 (computed on the OLD step-03 output); the reader uses only
# chrom / cen_start_0based / cen_end, which step 31 copied from the annotation BED. v5.0 reads that BED when the genome names one.
p = Patch('59_final_catalogue.py')
p.rep("""for r in csv.DictReader(open(os.path.join(P, '31_centromere_summary.tsv')), delimiter='\\t'): cen[r['chrom']].append((int(r['cen_start_0based']), int(r['cen_end'])))""",
      """_cenbed = None
try:
    import sc5 as _sc5; _cenbed = _sc5.g(G, 'centromeres', None)
except Exception: _cenbed = None
if _cenbed:                                                 # v5.0: the annotation BED itself (chrom, start, end); no dependency on the v4.5 step 31
    for l in open(_cenbed):
        c_ = l.rstrip('\\n').split('\\t')
        if len(c_) >= 3 and not l.startswith(('#', 'track')): cen[c_[0]].append((int(c_[1]), int(c_[2])))
    print(f'centromere intervals from {_cenbed}: {sum(len(v) for v in cen.values())}', file=sys.stderr)
else:
    for r in csv.DictReader(open(os.path.join(P, '31_centromere_summary.tsv')), delimiter='\\t'): cen[r['chrom']].append((int(r['cen_start_0based']), int(r['cen_end'])))""",
      "WIRING (review G1 no. 2): centromere intervals are read from the genome's `centromeres` BED of config/genomes.toml when set (identical coordinates to 31_centromere_summary.tsv: Gar 28/28, Mac 27/27), so the catalogue no longer depends on the v4.5 step 31; the old file is still read when no BED is configured.")
p.save()
