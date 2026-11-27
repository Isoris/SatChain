"""patch_23 (2026-11-26): the DAG page draws two library builders in parallel (monomer way, E way) and their rejoin, not a split."""
import io, os, sys
p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'build_dag_page.py'); s = io.open(p, encoding='utf-8', newline='').read()
P = [
 ("LANES = [('small', 'Small-repeat lane', 'micro and mini units: compound (motif)n regions, E elements, modules'),",
  "LANES = [('small', 'E way', 'every short-motif tract in every array: E elements, compound modules, E library'),"),
 ("('trunk', 'Trunk', 'genome, candidate arrays, step 03, the fork; then the merge'),", "('trunk', 'Trunk', 'genome, candidate arrays, step 03, the fork; then the rejoin'),"),
 ("('sat', 'Satellite DNA lane', 'units of 100 bp or more: families, runs, catalogue, topology, architecture'),", "('sat', 'Monomer way', 'every copy of every unit size: families, satDNA library, runs, catalogue, architecture'),"),
 ("return {'small': 'small repeats and E elements', 'xsp': 'cross-species', 'trunk': 'trunk', 'sat': 'satellite DNA'}", "return {'small': 'E way', 'xsp': 'cross-species', 'trunk': 'trunk', 'sat': 'monomer way'}"),
 ("FORK = {('fork_split', 'gsplit'), ('gfork', 'e_scan')}", "FORK = {('fork_split', 'gsplit'), ('gfork', 'e_seeds')}"),
 ("if 'fork_split' in pos and 'e_scan' in pos:", "if 'fork_split' in pos and 'e_seeds' in pos:"),
 ("fx, fy = pos['fork_split']; sx_, sy_ = pos['e_scan']", "fx, fy = pos['fork_split']; sx_, sy_ = pos['e_seeds']"),
 ("edge('gfork', 'e_scan', 'edf', 'arb', 'micro and mini units')", "edge('gfork', 'e_seeds', 'edf', 'arb', 'every tract, every array')"),
 ("<text x=\"{kx + 8}\" y=\"{ky + 18}\" class=\"nt\">unrouted table</text><text x=\"{kx + 8}\" y=\"{ky + 34}\" class=\"ns\">every segment with its reason</text>",
  "<text x=\"{kx + 8}\" y=\"{ky + 18}\" class=\"nt\">sink table</text><text x=\"{kx + 8}\" y=\"{ky + 34}\" class=\"ns\">weak segments, with reason</text>"),
 ("<section class=\"callout\"><h2>The fork is a split</h2>\n<p>After step 03 every stretch of copies is routed by the size of its unit. Stage <span class=\"id\">fork_split</span> then writes the step-03 tables each lane works on: the satellite DNA lane (definitions, catalogue, architecture) reads them, the small-repeat lane starts its compound scan from the routed segments, and segments without a confident copy or below the tandem floor go to a table with the reason.</p>",
  "<section class=\"callout\"><h2>Two library builders in parallel, then the rejoin</h2>\n<p>After step 03 the chain works on everything; unit length decides nothing. The <b>monomer way</b> takes every step-03 copy to families and the satDNA library. The <b>E way</b> takes every short-motif tract of every array, also inside large arrays, to E elements, compound modules and the E library. Stage <span class=\"id\">rejoin</span> puts both libraries and all feature layers in one coordinate table, where one interval can carry several descriptions, and the architecture join reads it.</p>"),
 ("<span><i class=\"sw\" style=\"background:var(--l-sat)\"></i>satellite DNA lane</span><span><i class=\"sw\" style=\"background:var(--l-small)\"></i>small-repeat lane</span>",
  "<span><i class=\"sw\" style=\"background:var(--l-sat)\"></i>monomer way</span><span><i class=\"sw\" style=\"background:var(--l-small)\"></i>E way</span>"),
 ("<span>thick red arrows: the three outputs of the fork</span>", "<span>thick red arrows: what leaves the fork (all copies to the monomer way, all tracts to the E way, the sink table)</span>"),
 ("The fork has no mode: every copy stays on the satellite DNA path and the small-repeat / E path reads the same coordinates. Labels come from sequence evidence;",
  "The fork has no mode and is not exclusive. Labels (motif tract, compound module, monomer satellite, unresolved) come from sequence evidence;"),
]
for old, new in P:
    if s.count(old) != 1: sys.exit(f'!! {s.count(old)} x {old[:70]!r}')
    s = s.replace(old, new)
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('ok')
