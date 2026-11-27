"""patch_29 (2026-11-26): stages arch_evidence and garch (planted controls and evidence status for the rule-based architecture calls;
new tables only, classes unchanged). Author decision 2026-11-26: every analysis is wired with a validation gate and evidence statuses."""
import io, os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
if 'id = "arch_evidence"' in s: sys.exit('already applied')
B = '''[[stage]]
id = "arch_evidence"
group = "8 architecture layer"
title = "Architecture evidence: planted POS- / NEG- controls and an evidence status per locus and structure type (new tables; classes unchanged)"
scope = "joint"
state = "wired"
after = ["arch_axes"]
inputs = ["{s.arch}/loci.tsv", "{s.arch}/features.tsv", "?{s.arch}/composite_units.tsv", "?{s.arch}/level5_loci.tsv", "?{s.arch}/unit_period.tsv", "?{s.arch}/level4_type_order.tsv", "?{s.arch}/level1_runs.tsv",
          "?{s.arch}/multi_family_units.tsv", "?{s.arch}/assoc_edges_fine.tsv", "?{s.arch}/assoc_edges_per_locus_fine.tsv"]
outputs = ["{s.arch}/evidence/arch_evidence_loci.tsv", "{s.arch}/evidence/arch_evidence_controls.tsv", "{s.arch}/evidence/arch_evidence_power.tsv", "{s.arch}/evidence/arch_evidence_confusion.tsv",
           "{s.arch}/evidence/arch_evidence_promoted.tsv", "{s.arch}/evidence/arch_evidence_edges.tsv", "{s.arch}/evidence/arch_evidence_MANIFEST.json"]
cmds = [["{py}", "{code}/arch_evidence.py", "--arch", "{s.arch}", "--out", "{s.arch}/evidence", "--reps", "20", "--seed", "1", "--assoc-null", "3", "--fasta-check", "40"]]
memcap = 1500
steps = [
  "planted loci | arch_planted.py | POS- composite units (spacer divergence, unit-length jitter), two alternating spacers, multi-family units, planted adjacency; NEG- unrelated spacers, same spacer at irregular positions, one element family inserted at random, shuffled order",
  "methods measured | arch_planted.py (functions of array_architecture.py, array_levels.py, multi_family_units.py, feature_association_graph.py imported or copied unchanged) | recovery and false calls per cell (units x divergence x jitter); VALIDATED / PROVISIONAL / FAILED_VALIDATION per method and size",
  "status per locus | arch_evidence.py + evidence_status.py | observed, SUPPORTED / SUPPORTED_PROVISIONAL / NOT_DETECTED_WITH_VALIDATED_POWER / UNRESOLVED / NOT_TESTED, with the power of the locus's own cell",
  "two added tests (new columns) | arch_evidence.py | unit period given the interruption lengths; spacer orientation coupled: both pass their controls where the rule-based calls do not",
  "confusion table | arch_evidence.py | existing class P / C / V / I / S / R / G x evidence status; the classes and their thresholds are not changed",
]
source = "NEW (author decision 2026-11-26). Test on the v4.9b architecture tables: the rule-based calls (same_sequence_share, unit_regularity, class P criteria, recurrent_spacer) recover planted composite units but call at least one NEG- case far above 5 %, so all 44 P loci are SUPPORTED_PROVISIONAL by the rule; the two added tests support 24 of 44. About 45 min (controls, single process)"

[[stage]]
id = "garch"
group = "8 architecture layer"
title = "GATE garch: controls inside limits or the method is FAILED_VALIDATION; one status per locus and structure; no absence without power; only SUPPORTED promoted"
scope = "joint"
state = "wired"
gate = true
after = ["arch_evidence"]
inputs = ["{s.arch}/evidence/arch_evidence_loci.tsv", "{s.arch}/evidence/arch_evidence_controls.tsv", "{s.arch}/evidence/arch_evidence_MANIFEST.json"]
outputs = ["{run}/logs/gate_garch.json"]
cmds = [["{py}", "{code}/gates_arch.py", "garch", "--tree", "{run}", "--arch", "{s.arch}", "--evidence", "{s.arch}/evidence"]]
source = "NEW. A method that is FAILED_VALIDATION does not stop the run: it is listed, and none of its rows can be SUPPORTED"

'''
a = '[[stage]]\nid = "satlib_labels"\n'
if s.count(a) != 1: sys.exit('!! anchor')
s = s.replace(a, B + a)
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
