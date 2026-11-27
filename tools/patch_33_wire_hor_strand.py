"""patch_33 (2026-11-27): HOR checkpointing recorded in the stage inputs; the strand (orientation) reading of the HOR detector wired
(hor_strand_controls, hor_strand); ghor after both."""
import io, os, re, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
if 'id = "hor_strand"' in s: sys.exit('already applied')
G7 = 'group = "7 catalogue (runs, catalogue of record, products)"'


def one(old, new):
    global s
    if s.count(old) != 1: sys.exit(f'!! {s.count(old)} x {old[:80]!r}')
    s = s.replace(old, new)


one('inputs = ["{code}/hor_detect_v50.py", "{code}/62_hor_detect.py", "{code}/65_hor_mining.py", "{code}/evidence_status.py"]',
    'inputs = ["{code}/hor_detect_v50.py", "{code}/62_hor_detect.py", "{code}/65_hor_mining.py", "{code}/evidence_status.py", "{code}/checkpoint.py"]')
one('"{run}/run/cat53/o2/53b_o2_runs.tsv", "{out}/03_unit_reduction.tsv", "?{new}/03_unit_reduction.tsv", "?{s.arch}/level1_runs.tsv", "?{s.arch}/multi_family_units.tsv"]',
    '"{run}/run/cat53/o2/53b_o2_runs.tsv", "{out}/03_unit_reduction.tsv", "?{new}/03_unit_reduction.tsv", "?{s.arch}/level1_runs.tsv", "?{s.arch}/multi_family_units.tsv", "{code}/checkpoint.py"]')
NEW = '''[[stage]]
id = "hor_strand_controls"
''' + G7 + '''
title = "HOR strand reading: planted orientation units, single inversions, random orientation, palindromic monomers (power, false calls)"
scope = "global"
state = "wired"
after = []
inputs = ["{code}/hor_strand_v50.py", "{code}/evidence_status.py", "{code}/checkpoint.py"]
outputs = ["{run}/run/hor/hor_strand_controls.tsv", "{run}/run/hor/hor_strand_power.tsv", "{run}/run/hor/hor_strand_cut_power.tsv", "{run}/run/hor/hor_strand_controls_summary.tsv", "{run}/run/hor/hor_strand_method.json"]
cmds = [["{py}", "{code}/hor_strand_v50.py", "controls", "--dest", "{run}/run/hor", "--reps", "10"]]
memcap = 1500
source = "NEW 2026-11-27. Synthetic, fixed seeds, checkpointed per array; about 5 min. Test: orientation units VALIDATED in all unit tiers (POS- 0.93-0.95, NEG- 0 of 240); single-inversion cut found within 3 copies in 148 of 150, negatives called two_domains 0 of 1,920"

[[stage]]
id = "hor_strand"
''' + G7 + '''
title = "HOR strand reading per run: single strand / two domains (breakpoint) / scattered flips / periodic orientation / uncertain, beside the sequence reading"
scope = "genome"
state = "wired"
after = ["hor", "hor_strand_controls"]
inputs = ["{run}/run/cat59/59_catalogue_{g}.tsv", "{out}/03_monomer_copies.tsv", "{new}/03_monomer_copies.tsv", "{out}/class_consensus.fa", "?{new}/class_consensus.fa",
          "{run}/run/hor/hor_calls_{g}.tsv", "{run}/run/hor/hor_strand_method.json", "{g.gaps}", "?{run}/run/cat59/59e_interruptions_{g}.tsv"]
outputs = ["{run}/run/hor/hor_strand_{g}.tsv", "{run}/run/hor/hor_strand_breakpoints_{g}.tsv", "{run}/run/hor/hor_strand_promoted_{g}.tsv", "{run}/run/hor/hor_strand_summary_{g}.tsv"]
cmds = [["{py}", "{code}/hor_strand_v50.py", "run", "--genome", "{g}", "--catalogue", "{run}/run/cat59/59_catalogue_{g}.tsv", "--copies", "{out}/03_monomer_copies.tsv", "{new}/03_monomer_copies.tsv",
         "--class-consensus", "{out}/class_consensus.fa", "{new}/class_consensus.fa", "--calls", "{run}/run/hor/hor_calls_{g}.tsv", "--dest", "{run}/run/hor",
         "--gaps", "{g.gaps}", "--interruptions", "{run}/run/cat59/59e_interruptions_{g}.tsv"]]
memcap = 1500
steps = [
  "confident orientation | hor_strand_v50.py | step-03 strand of a copy counts when resolved with margin >= 10, complete, not nested, and its class oriented in the run's frame",
  "classes | hor_strand_v50.py | uncertain > single strand > periodic orientation (shuffle null, p <= 0.001) > two domains (one-cut purity null, p <= 0.01; breakpoint position and spans) > scattered flips",
  "beside the sequence reading | hor_strand_v50.py | order of orientation vs order of sequence; slot x orientation counts; the sequence tables are only read, never changed",
]
source = "NEW 2026-11-27. Test on the v4.9 catalogue: periodic orientation 0 runs in both genomes; two domains Gar 14, Mac 47 (37 of them CmaSat001-225 runs on LG09 / LG14 split by TE insertions); the old mixed_strand flag disappears in 360 Gar / 350 Mac runs once only confident copies count; sequence-reading statuses unchanged (md5)"

'''
one('[[stage]]\nid = "ghor"\n', NEW + '[[stage]]\nid = "ghor"\n')
one('after = ["hor"]\ninputs = ["@each:{run}/run/hor/hor_calls_{g}.tsv", "{run}/run/hor/hor_controls.tsv"]',
    'after = ["hor", "hor_strand"]\ninputs = ["@each:{run}/run/hor/hor_calls_{g}.tsv", "{run}/run/hor/hor_controls.tsv", "@each:{run}/run/hor/hor_strand_{g}.tsv"]')
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
