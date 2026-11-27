"""patch_25 (2026-11-26): merge reads the rejoin layers; stage report_views; memory caps; report_views always writes views/VIEWS.tsv."""
import io, os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def sub(path, pairs):
    p = os.path.join(R, path); s = io.open(p, encoding='utf-8', newline='').read()
    for old, new in pairs:
        if s.count(old) != 1: sys.exit(f'!! {path}: {s.count(old)} x {old[:70]!r}')
        s = s.replace(old, new)
    io.open(p, 'w', encoding='utf-8', newline='').write(s); print(path, 'ok')
sub('code/report_views.py', [
 ("    if not want: print('report_views = all: the final tables are the report; no view written'); return\n",
  "    os.makedirs(OUT, exist_ok=True)\n"
  "    with open(os.path.join(OUT, 'VIEWS.tsv'), 'w', encoding='utf-8', newline='\n') as fh:      # always written: the stage has one fixed output\n"
  "        fh.write('view\tfilter\tfolder\n' + 'all\tnone: the final tables are the report\t(the run tree)\n' + ''.join(f'{v}\t{VIEWS[v][2]}\t{v}\n' for v in want))\n"
  "    if not want: print('report_views = all: the final tables are the report; no view written'); return\n")])
VIEWS = '''[[stage]]
id = "report_views"
group = "9 REJOIN of the two ways, matrices, numbers"
title = "Optional filtered copies of the final tables (setting report_views; 'all' = no copy)"
scope = "joint"
state = "wired"
after = ["merge", "satlib_labels"]
inputs = ["{run}/satlib_labels/satDNA_library.tsv", "{run}/satlib_labels/satDNA_library.fa", "@each:{run}/run/cat59/59_catalogue_{g}.tsv", "{run}/merge/locus_table.tsv", "{run}/merge/locus_objects.tsv"]
outputs = ["{run}/views/VIEWS.tsv"]
cmds = [["{py}", "{code}/report_views.py", "--genomes", "@each:{g}"]]
env = { SATCHAIN_SIZE_RULE = "{s.size_rule}" }
memcap = 3000
source = "NEW (author 2026-11-26: the chain runs on everything; a reader who wants only the large units gets a filtered copy). Reads final tables only and never changes them; each view folder has VIEW_MANIFEST.tsv (filter, rows in, rows kept)"

'''
sub('dag/stages.toml', [
 ('title = "MERGE: one coordinate-linked locus table (runs, routed segments, compounds, architecture, global families)"', 'title = "LOCUS TABLE: loci from the rejoin layers (runs, class segments, compound blocks form; tracts, E copies, modules, gaps attach)"'),
 ('after = ["arch_tables", "e_catalogue", "gxsp", "grejoin"]\ninputs = ["@each:{run}/run/cat59/59_catalogue_{g}.tsv", "@each:{run}/fork/{g}/route_segments.tsv", "@each:{run}/epath/compounds/{g}_compounds.tsv", "{run}/epath/compounds/catalogue/catalogue_all.tsv",\n          "{s.arch}/loci.tsv", "{run}/xsp/library/global_ids.tsv", "@each:{g.gaps}"]',
  'after = ["arch_tables", "gxsp", "grejoin"]\ninputs = ["@each:{run}/rejoin/feature_layers_{g}.tsv", "{run}/rejoin/sources.tsv", "{s.arch}/loci.tsv", "{run}/xsp/library/global_ids.tsv"]'),
 ('"{run}/merge/locus_distance_sweep.tsv", "{run}/merge/architecture_x_family.tsv"]', '"{run}/merge/locus_distance_sweep.tsv", "{run}/merge/architecture_x_family.tsv", "{run}/merge/locus_table_params.tsv"]'),
 ('memcap = 3000\nsource = "NEW (03_FORK_SPEC.md no. 4). Key = coordinates.', 'memcap = 6000\nsource = "NEW; reads ONE table per genome, the rejoin feature layers (no lane, no route). Key = coordinates.'),
 ('memcap = 4000\nsource = "NEW (spec section 5). Joined by coordinate only;', 'memcap = 6000\nsource = "NEW (spec section 5). Joined by coordinate only;'),
 ('memcap = 3000\nsource = "NEW (docs/SPEC_fork_evidence_layers_v5.0.md section 4). No selection by unit length.', 'memcap = 6000\nsource = "NEW (docs/SPEC_fork_evidence_layers_v5.0.md section 4). No selection by unit length.'),
 ('[[stage]]\nid = "numbers"\n', VIEWS + '[[stage]]\nid = "numbers"\n'),
])
