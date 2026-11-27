"""patch_35 (2026-11-27): conservation / variability profiles at every level (sat_profiles.py): controls, per-genome profiles, pairs, gate."""
import io, os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
if 'id = "sat_profiles"' in s: sys.exit('already applied')
G4 = 'group = "4 definitions (per genome: family > subfamily > letter)"'
B = '''[[stage]]
id = "sat_profiles_controls"
''' + G4 + '''
title = "PROFILES: planted POS- / NEG- families and pairs (conserved and variable blocks, insertion hotspots, fixed differences)"
scope = "global"
state = "wired"
after = []
inputs = ["{code}/sat_profiles.py", "{code}/evidence_status.py", "{code}/checkpoint.py"]
outputs = ["{run}/sat_profiles/sat_profiles_controls.tsv"]
cmds = [["{py}", "{code}/sat_profiles.py", "controls", "--dest", "{run}/sat_profiles"]]
memcap = 1500
source = "NEW 2026-11-27. Test: 13 of 13 controls pass (planted blocks recovered at Jaccard 0.97, planted 6-bp insertion hotspot at its column; NEG- shuffled columns give a block in 1 of 50)"

[[stage]]
id = "sat_profiles"
''' + G4 + '''
title = "PROFILES: per-position variability, insertion hotspots and per-copy divergence for every family, subfamily (V) and letter (L), pooled per kind and genome; between vs within"
scope = "genome"
state = "wired"
after = ["defs5_apply", "fork_evidence", "sat_profiles_controls"]
inputs = ["{out}/03_monomer_copies.tsv", "{new}/03_monomer_copies.tsv", "{s.defs_final}/{g}/classes_families.tsv", "{s.defs_final}/{g}/family_representatives.fa",
          "{run}/fork/{g}/evidence_classes.tsv", "{run}/sat_profiles/sat_profiles_controls.tsv", "{code}/checkpoint.py"]
outputs = ["{run}/sat_profiles/sat_profiles_units_{g}.tsv", "{run}/sat_profiles/sat_profiles_positions_{g}.tsv.gz", "{run}/sat_profiles/sat_profiles_copies_{g}.tsv.gz",
           "{run}/sat_profiles/sat_profiles_partition_{g}.tsv", "{run}/sat_profiles/sat_profiles_siblings_{g}.tsv"]
cmds = [["{py}", "{code}/sat_profiles.py", "genome", "--genome", "{g}", "--copies-files", "{out}/03_monomer_copies.tsv", "{new}/03_monomer_copies.tsv", "--defs", "{s.defs_final}/{g}",
         "--evidence", "{run}/fork/{g}/evidence_classes.tsv", "--dest", "{run}/sat_profiles", "--workers", "2"]]
memcap = 1500
steps = [
  "sample | sat_profiles.py | up to 300 confident complete copies per unit, stratified by chromosome and array; units under 30 copies are NOT_TESTED, never dropped",
  "alignment | sat_profiles.py | star alignment to the representative (edlib rotation and strand, parasail global affine), insertions kept",
  "per position | sat_profiles.py | consensus base, divergence, entropy, gap and insertion frequency and length; conserved / variable blocks; indel hotspots",
  "per copy | sat_profiles.py | divergence to consensus and representative (K2P, CpG rule), indel events counted once; divergence landscape in 1 % bins",
  "levels | sat_profiles.py | family, subfamily, letter (also in the parent's coordinates); pooled per evidence label, unit-length bin, genome; between vs within children, defining columns",
]
source = "NEW 2026-11-27 (author: characterise with profiles at every level, and compare them). Checkpointed per family. Test: about 30 min per genome with 2 workers; workers under 150 MB"

[[stage]]
id = "sat_profiles_pairs"
''' + G4 + '''
title = "PROFILE COMPARISONS at every level: subfamily vs subfamily, letter vs letter, linked families, families and letters across species"
scope = "joint"
state = "wired"
after = ["sat_profiles", "xsp_update"]
inputs = ["@each:{run}/sat_profiles/sat_profiles_units_{g}.tsv", "{run}/xsp/library/edges.tsv"]
outputs = ["{run}/sat_profiles/sat_profiles_pairs.tsv", "{run}/sat_profiles/sat_profiles_pair_columns.tsv.gz"]
cmds = [["{py}", "{code}/sat_profiles.py", "pairs", "--dest", "{run}/sat_profiles", "--genomes", "@each:{g}", "--defs-dirs", "@each:{s.defs_final}/{g}", "--edges", "{run}/xsp/library/edges.tsv"]]
memcap = 1500
source = "NEW 2026-11-27. Per aligned column: conserved in both / variable in one / variable in both / fixed difference; shared conserved blocks; where stretches sit; correlation of divergence profiles; overlap of copy-divergence distributions"

[[stage]]
id = "gprof"
''' + G4 + '''
title = "GATE gprof: controls pass; every unit profiled or NOT_TESTED with its count; ranges present; pairs complete"
scope = "joint"
state = "wired"
gate = true
after = ["sat_profiles_pairs"]
inputs = ["{run}/sat_profiles/sat_profiles_pairs.tsv", "{run}/sat_profiles/sat_profiles_controls.tsv"]
outputs = ["{run}/logs/gate_gprof.json"]
cmds = [["{py}", "{code}/gates_profiles.py", "gprof", "--dest", "{run}/sat_profiles", "--tree", "{run}", "--defs-dirs", "@each:{s.defs_final}/{g}"]]
source = "NEW 2026-11-27"

'''
a = '[[stage]]\nid = "satlib_labels"\n'
if s.count(a) != 1: sys.exit('!! anchor')
s = s.replace(a, B + a)
old = 'after = ["compare", "merge", "ghor", "garch", "grec", "greport"]'
if s.count(old) != 1: sys.exit('!! gfinal')
s = s.replace(old, 'after = ["compare", "merge", "ghor", "garch", "grec", "greport", "gprof"]')
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
