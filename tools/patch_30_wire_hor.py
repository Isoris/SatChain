"""patch_30 (2026-11-26): the HOR analysis is WIRED (author decision: every analysis is repaired, calibrated and wired with a gate).
Replaces the decision stage 'hor' by hor_controls + hor + ghor (hor_detect_v50.py); 62 / 65 / hor01-03 stay in the tree as the baseline."""
import io, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
if 'id = "hor_controls"' in s: sys.exit('already applied')
G7 = 'group = "7 catalogue (runs, catalogue of record, products)"'
if s.count(G7) < 1: sys.exit('!! group 7 not found')
NEW = '''[[stage]]
id = "hor_controls"
''' + G7 + '''
title = "HOR: planted POS- / NEG- controls of the lag test (power per cell, false-call rate, method validation per unit tier)"
scope = "global"
state = "wired"
after = []
inputs = ["{code}/hor_detect_v50.py", "{code}/62_hor_detect.py", "{code}/65_hor_mining.py", "{code}/evidence_status.py"]
outputs = ["{run}/run/hor/hor_controls.tsv", "{run}/run/hor/hor_power.tsv", "{run}/run/hor/hor_controls_summary.tsv", "{run}/run/hor/hor_method.json"]
cmds = [["{py}", "{code}/hor_detect_v50.py", "controls", "--dest", "{run}/run/hor", "--reps", "8", "--workers", "2"]]
memcap = 1500
source = "NEW 2026-11-26. Synthetic, fixed seeds, no pipeline input; about 80 min with 2 workers. Test: 5,352 arrays; POS- recovered 0.97 / 1.00 / 0.98 in the unit tiers 20-59 / 60-400 / 401-1,000 bp; NEG- (one variant, shuffled order, gradient, two domains, blocks) 0 of 1,100 called"

[[stage]]
id = "hor"
''' + G7 + '''
title = "Higher-order repeats on the copy chain of every run: order by support, unit bp from genomic distance and k-mer spectrum, domains, evidence status"
scope = "genome"
state = "wired"
after = ["F_o2", "arch_axes", "hor_controls"]
inputs = ["{run}/run/cat59/59_catalogue_{g}.tsv", "{out}/03_monomer_copies.tsv", "{new}/03_monomer_copies.tsv", "{g.fasta}", "{run}/run/hor/hor_method.json", "{run}/run/hor/hor_power.tsv",
          "{run}/run/cat53/o2/53b_o2_runs.tsv", "{out}/03_unit_reduction.tsv", "?{new}/03_unit_reduction.tsv", "?{s.arch}/level1_runs.tsv", "?{s.arch}/multi_family_units.tsv"]
outputs = ["{run}/run/hor/hor_calls_{g}.tsv", "{run}/run/hor/hor_lags_{g}.tsv", "{run}/run/hor/hor_windows_{g}.tsv", "{run}/run/hor/hor_promoted_{g}.tsv", "{run}/run/hor/hor_summary_{g}.tsv"]
cmds = [["{py}", "{code}/hor_detect_v50.py", "run", "--genome", "{g}", "--catalogue", "{run}/run/cat59/59_catalogue_{g}.tsv",
         "--copies", "{out}/03_monomer_copies.tsv", "{new}/03_monomer_copies.tsv", "--fasta", "{g.fasta}", "--dest", "{run}/run/hor",
         "--o2", "{run}/run/cat53/o2/53b_o2_runs.tsv", "--reduction", "{out}/03_unit_reduction.tsv", "{new}/03_unit_reduction.tsv",
         "--level1", "{s.arch}/level1_runs.tsv", "--multi-family", "{s.arch}/multi_family_units.tsv", "--workers", "2"]]
memcap = 1500
steps = [
  "lag profile | hor_detect_v50.py (null draws and call_hor of 62_hor_detect.py reused) | identity of copy i to copy i+n for every lag with >= 8 pairs, up to lag 80, against random copy pairs",
  "order by support | hor_detect_v50.py | the smallest lag whose excess is comparable with the largest; weaker divisors are sub-periods; the first passing order of step 62 is kept as a column",
  "unit length | hor_detect_v50.py | median genomic distance between copy i and copy i + order, and the long peak of the k-mer interval spectrum; never order x nominal unit",
  "domains | hor_detect_v50.py | runs of 240 copies or more are also tested in windows of 120 copies",
  "status | evidence_status.py | SUPPORTED / NOT_DETECTED_WITH_VALIDATED_POWER (with the power cell) / UNRESOLVED / NOT_TESTED (unit under 20 bp, fewer than 20 confident copies); gene arrays tested and flagged",
  "joins | hor_detect_v50.py | step-03 reduction label, 53b hit, architecture higher-order run, multi-family unit: one row says what each step sees",
]
source = "NEW 2026-11-26: replaces the decision stage (62 / 65 / hor01-03 stay in the tree as the baseline). Annotation layer: changes no run, family or catalogue; only hor_promoted_<G>.tsv (SUPPORTED rows) may be copied onward. Test on the v4.9 catalogue: SUPPORTED Gar 70, Mac 83; Mac LG20 = order 6, 1,455 bp (step 62 alone: 2); 74 Gar and 80 Mac calls are seen by no other step. Open with the author: gene arrays, 2-3-monomer calls, short units (OPEN_DECISIONS)"

[[stage]]
id = "ghor"
''' + G7 + '''
title = "GATE ghor: controls stored and recomputed; one row and one status per run; no absence without power; only SUPPORTED rows promoted"
scope = "joint"
state = "wired"
gate = true
after = ["hor"]
inputs = ["@each:{run}/run/hor/hor_calls_{g}.tsv", "{run}/run/hor/hor_controls.tsv"]
outputs = ["{run}/logs/gate_ghor.json"]
cmds = [["{py}", "{code}/gates_hor.py", "ghor", "--tree", "{run}"]]
source = "NEW 2026-11-26"
'''
m = re.search(r'\[\[stage\]\]\nid = "hor"\n.*?(?=\n\[\[stage\]\]|\Z)', s, re.S)
if not m: sys.exit('!! old hor stage not found')
s = s[:m.start()] + NEW + s[m.end():]
old = 'after = ["compare", "merge"]\ninputs = ["{run}/run/NUMBERS_v50.tsv"]'
if s.count(old) != 1: sys.exit('!! gfinal')
s = s.replace(old, 'after = ["compare", "merge", "ghor", "garch"]\ninputs = ["{run}/run/NUMBERS_v50.tsv"]')
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
