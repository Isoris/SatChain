"""emsa_report.py (2026-11-22) - writes E_MSA_REFINEMENT_2026-11-22.tsv (one row per family, with a provenance header) from
RESULTS/emsa_family.tsv of the READ-ONLY local-MSA refinement pilot (emsa_refine.py). Gar = C. gariepinus, Mac = C. macrocephalus.
Provisional pending the v4.9b catalogue. The text report REPORT_E_msa_refinement_2026-11-22.txt is written by hand from these tables.
usage: python -E -P emsa_report.py   (no arguments)"""
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/E_msa_refinement_2026-11-22'
rows = open(f'{OUT}/RESULTS/emsa_family.tsv').read()
hdr = ('# E_MSA_REFINEMENT_2026-11-22 (READ-ONLY local-MSA refinement pilot of compounds_v4 E families; proposals only, nothing applied; '
       'provisional pending catalogue v4.9b). Gar = C. gariepinus, Mac = C. macrocephalus. v4 ids/coordinates kept; per-copy refined '
       'coordinates and indel-aware fingerprints in RESULTS/emsa_copies_<family>.tsv; controls RESULTS/emsa_controls.tsv; modules RESULTS/emsa_modules.tsv.\n'
       '# share80_* = share of copies >= 80 % identical (pipeline rule: NW identity, length ratio >= 0.8); window = best placement within +-10 bp '
       'of the called copy. core_unique_bases = conserved core columns not predicted by the phase of the neighbouring primitive tract. '
       'Ambiguous terminal bases = conserved tract-compatible columns outside the core called as E by >= 5 % of copies.\n')
open(f'{OUT}/E_MSA_REFINEMENT_2026-11-22.tsv', 'w', newline='\n').write(hdr + rows)
print('tsv written')
