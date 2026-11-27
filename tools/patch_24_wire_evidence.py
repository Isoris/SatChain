"""patch_24 (2026-11-26): stage fork_evidence in dag/stages.toml; the E seeds and the labelled satDNA library read its tables."""
import io, os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
if 'id = "fork_evidence"' in s: sys.exit('already applied')
B = '''[[stage]]
id = "fork_evidence"
group = "3 THE FORK (after step 03, before any family)"
title = "FORK, evidence labels: motif_tract / compound_module / monomer_satellite / unresolved for every class and segment (labels are columns; no copy is moved)"
scope = "genome"
state = "wired"
after = ["fork"]
inputs = ["{run}/s03_pristine/{g}/existing/03_monomer_copies.tsv", "{run}/s03_pristine/{g}/existing/03_array_consensus.tsv", "{run}/s03_pristine/{g}/existing/02_satellite_arrays.tsv",
          "?{run}/s03_pristine/{g}/existing/03_unit_reduction.tsv", "{run}/s03_pristine/{g}/new/03_monomer_copies.tsv", "{run}/s03_pristine/{g}/new/03_array_consensus.tsv",
          "{run}/s03_pristine/{g}/new/02_satellite_arrays.tsv", "{g.fasta}"]
outputs = ["{run}/fork/{g}/evidence_classes.tsv", "{run}/fork/{g}/evidence_segments.tsv", "{run}/fork/{g}/evidence_controls.tsv", "{run}/fork/{g}/evidence_summary.tsv",
           "{run}/fork/{g}/evidence_validation.tsv", "{run}/fork/{g}/evidence_disagreement.tsv"]
cmds = [["{py}", "{code}/fork_evidence.py", "--genome", "{g}", "--set", "existing={run}/s03_pristine/{g}/existing", "--set", "new={run}/s03_pristine/{g}/new",
         "--fasta", "{g.fasta}", "--dest", "{run}/fork/{g}", "--workers", "{s.workers}"]]
env = { SATCHAIN_SIZE_RULE = "{s.size_rule}" }
memcap = 6000
steps = [
  "stretch | fork_evidence.py | longest block of consecutive copies of a class (gap <= one unit), else the interleaved block; FASTA through the .fai, cap 20 kb",
  "tests | fork_evidence.py | R1 distinct, R2 periodic, R3 motif-explained (delta from NEG-microsat, recomputed for 1-6 and 1-9 bp), R4 support",
  "module test | fork_evidence.py + module_test.py | E part of a compound consensus located in the stretch; NEG-uniform, NEG-phase, BH within genome, shift robustness",
  "label | fork_evidence.py | motif_tract / compound_module / monomer_satellite / unresolved with reason; size bin = report column under both rule sets",
  "controls | fork_evidence.py | NEG-shuffled, NEG-microsat, POS-synthetic (+ 3x multiple, compound); POS- / NEG- baseline classes when a baseline table is given",
]
source = "NEW (docs/SPEC_fork_evidence_layers_v5.0.md sections 2-4). Tests of lane gdefs_gate_redesign_2026-11-23 copied; module test copied into module_test.py. NOT VALIDATED as a classifier yet (2026-11-26: MacSat03 / GarSat04 classes only partly monomer_satellite): the labels are annotation columns and decide no step of the chain"

'''
a = '[[stage]]\nid = "gfork"\n'
assert s.count(a) == 1; s = s.replace(a, B + a)
for old, new in [('title = "E seeds: every short-motif tract anywhere (labelled segments, 03c blocks, direct scan of every step-02 interval, compound units)"\nscope = "genome"\nstate = "wired"\nafter = ["gfork"]',
                  'title = "E seeds: every short-motif tract anywhere (labelled segments, 03c blocks, direct scan of every step-02 interval, compound units)"\nscope = "genome"\nstate = "wired"\nafter = ["gfork", "fork_evidence"]'),
                 ('after = ["defs5_apply", "gfork"]', 'after = ["defs5_apply", "gfork", "fork_evidence"]'),
                 ('"?{run}/fork/{g}/evidence_segments.tsv", "?{run}/fork/{g}/evidence_classes.tsv", "{g.fasta}"]', '"{run}/fork/{g}/evidence_segments.tsv", "{run}/fork/{g}/evidence_classes.tsv", "{g.fasta}"]'),
                 ('"?@each:{run}/fork/{g}/evidence_classes.tsv",', '"@each:{run}/fork/{g}/evidence_classes.tsv",')]:
    assert s.count(old) == 1, old[:60]; s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
