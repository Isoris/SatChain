"""patch_32 (2026-11-27): the final satDNA composition report (EDTA style) and its gate; settings key report_priority."""
import io, os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
if 'id = "satdna_report"' in s: sys.exit('already applied')
B = '''[[stage]]
id = "satdna_report"
group = "9 REJOIN of the two ways, matrices, numbers"
title = "FINAL satDNA composition, EDTA style: <G>.satDNA.out / .gff3 / .layers.gff3 / .bed, .sum (union and exclusive), families, chromosomes, size bins, overlaps, TE overlap; genomes compared"
scope = "joint"
state = "wired"
after = ["merge", "satlib_labels", "grejoin"]
inputs = ["@each:{run}/run/cat59/59_catalogue_{g}.tsv", "@each:{run}/rejoin/feature_layers_{g}.tsv", "{run}/rejoin/sources.tsv", "{run}/satlib_labels/satDNA_library.tsv", "@each:{g.gaps}"]
outputs = ["@each:{run}/satdna_report/{g}.satDNA.out", "@each:{run}/satdna_report/{g}.satDNA.sum.tsv", "@each:{run}/satdna_report/{g}.satDNA.sum", "{run}/satdna_report/satDNA.sum.compare.tsv",
           "{run}/satdna_report/sources.tsv", "{run}/satdna_report/satdna_report_params.json", "{run}/satdna_report/DONE.json"]
cmds = [["{py}", "{code}/satdna_report.py", "--genomes", "@each:{g}"]]
env = { SATCHAIN_SIZE_RULE = "{s.size_rule}" }
memcap = 1000
steps = [
  "kinds | satdna_report.py | gene_array (catalogue element class), monomer_satellite, compound_module, motif_tract, unresolved (evidence labels of the class segments under a run, else the family majority); never from unit length; size bins are columns",
  "union table | satdna_report.py | bp covered by each kind on its own, % of the assembly and of non-N bp; lines do not add up",
  "exclusive table | satdna_report.py | each base once by the priority report_priority; lines sum to the total satDNA bp; E elements are their own union line",
  "annotation | satdna_report.py | RepeatMasker .out (class Satellite/<kind>), GFF3 of the exclusive view and of every layer, BED",
  "context | satdna_report.py | per family, per chromosome, kind x size bin, overlaps between kinds, bp overlapping EDTA TEs (reported, never subtracted), Gar vs Mac",
]
source = "NEW 2026-11-27 (author: processed together, separated only in the final report). Atomic outputs, DONE.json last; no checkpoint (minutes). Test on the v4.9 catalogue + three-locus E layers: total satDNA Gar 25.23 Mb (2.62 %), Mac 24.04 Mb (2.69 %); gene arrays equal the catalogue's"

[[stage]]
id = "greport"
group = "9 REJOIN of the two ways, matrices, numbers"
title = "GATE greport: exclusive lines = union of all features; no base twice; every catalogue run reported or listed with a reason; percentages from bp and .fai; DONE.json complete"
scope = "joint"
state = "wired"
gate = true
after = ["satdna_report"]
inputs = ["{run}/satdna_report/satdna_report_params.json", "{run}/satdna_report/DONE.json"]
outputs = ["{run}/logs/gate_greport.json"]
cmds = [["{py}", "{code}/gates_report.py", "greport", "--tree", "{run}"]]
source = "NEW 2026-11-27"

'''
a = '[[stage]]\nid = "numbers"\n'
if s.count(a) != 1: sys.exit('!! anchor')
s = s.replace(a, B + a)
old = 'after = ["compare", "merge", "ghor", "garch", "grec"]'
if s.count(old) != 1: sys.exit('!! gfinal')
s = s.replace(old, 'after = ["compare", "merge", "ghor", "garch", "grec", "greport"]')
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('stages ok')
q = os.path.join(R, 'config', 'settings.toml'); t = io.open(q, encoding='utf-8', newline='').read()
anchor = 'report_views = "all"\n'
if 'report_priority' not in t:
    if t.count(anchor) != 1: sys.exit('!! settings anchor')
    t = t.replace(anchor, anchor + '# ---- final composition report (code/satdna_report.py): order in which a base covered by several kinds is counted ONCE in the exclusive\n'
                  '#      table (the union table counts each kind on its own). Add E_element to the list to count E elements in the exclusive sum.\n'
                  'report_priority = "gene_array,monomer_satellite,compound_module,motif_tract,unresolved"\n')
    io.open(q, 'w', encoding='utf-8', newline='').write(t); print('settings ok')
