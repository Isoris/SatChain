"""patch_37 (2026-11-27): the three E measurements kept apart (e_measures.py) + gate gmeasures; rejoin after them."""
import io, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
if 'id = "e_measures"' in s: sys.exit('already applied')
GE = 'group = "6 E WAY: the second library builder, parallel to the definitions (full step-03 input)"'
B = '''[[stage]]
id = "e_measures"
''' + GE + '''
title = "E MEASUREMENTS kept apart: E-element recurrence, module recurrence (tract length free), module periodicity; a status each, copies never erased"
scope = "joint"
state = "wired"
after = ["e_library"]
inputs = ["{run}/epath/library/E_library.tsv", "{run}/epath/library/E_modules_tested.tsv", "@each:{run}/epath/compounds/{g}_element_copies.tsv", "@each:{run}/epath/compounds/{g}_compounds.tsv",
          "{code}/evidence_status.py", "{code}/checkpoint.py"]
updates = ["{run}/epath/library/E_library.tsv", "{run}/epath/library/E_modules_tested.tsv", "{run}/epath/library/MANIFEST.tsv"]
outputs = ["{run}/epath/library/E_measures_family.tsv", "{run}/epath/library/E_measures_block.tsv", "{run}/epath/library/E_modrec_controls.tsv", "{run}/epath/library/E_modrec_power.tsv"]
cmds = [["{py}", "{code}/e_measures.py", "--genomes", "@each:{g}"]]
memcap = 1500
steps = [
  "E-element recurrence | e_measures.py | homologous E copies (>= 3) above shuffled chance; SUPPORTED only when the motif's own controls pass, else the copies stay observed (UNRESOLVED)",
  "module recurrence | e_measures.py (E_MODREC_v1) | E-to-next-E distances concentrated against a null that keeps the interruptions and the tract bp but shuffles their order and splits the tract at random; tract length free; folded for missing copies",
  "module periodicity | module_test.py (unchanged) | regular spacing, given a status only where module recurrence is SUPPORTED; raw result kept in periodic_* columns",
]
source = "NEW 2026-11-27 (author: E-element recurrence, module recurrence and periodicity are three measurements; a negative periodicity result never erases recurrent E elements). Controls: E_MODREC_v1 VALIDATED (299 of 300 reference cells, NEG- 4 of 500); finds 342 Gar / 392 Mac module units the regular-spacing test misses. Checkpointed"

[[stage]]
id = "gmeasures"
''' + GE + '''
title = "GATE gmeasures: three statuses per unit; no module or periodicity status removes an E element or a copy; controls inside limits"
scope = "joint"
state = "wired"
gate = true
after = ["e_measures"]
inputs = ["{run}/epath/library/E_measures_family.tsv", "{run}/epath/library/E_measures_block.tsv", "{run}/epath/library/E_modrec_power.tsv"]
outputs = ["{run}/logs/gate_gmeasures.json"]
cmds = [["{py}", "{code}/gates_layers.py", "gmeasures", "--tree", "{run}"]]
source = "NEW 2026-11-27"

'''
a = '[[stage]]\nid = "e_hosts"\n'
if s.count(a) != 1: sys.exit('!! anchor')
s = s.replace(a, B + a)
old = 'after = ["e_library", "satlib_labels", "D_apply"]'
if s.count(old) != 1: sys.exit('!! rejoin after')
s = s.replace(old, 'after = ["e_library", "gmeasures", "satlib_labels", "D_apply"]')
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
