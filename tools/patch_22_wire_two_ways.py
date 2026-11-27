"""patch_22 (2026-11-26): wire the E way and the rejoin into dag/stages.toml (two library builders in parallel, then the rejoin).
New stages: e_seeds, gseeds, e_library, satlib_labels, rejoin, grejoin, arch_layers. e_scan reads e_seeds.tsv. merge runs after grejoin."""
import io, os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
p = os.path.join(R, 'dag', 'stages.toml'); s = io.open(p, encoding='utf-8', newline='').read()
if 'id = "e_seeds"' in s: sys.exit('already applied')
GE = 'group = "6 E WAY: the second library builder, parallel to the definitions (full step-03 input)"'
GM = 'group = "9 REJOIN of the two ways, matrices, numbers"'


def one(old, new, count=1):
    global s
    if s.count(old) != count: sys.exit(f'!! {s.count(old)} x {old[:70]!r}')
    s = s.replace(old, new)


one('group = "6 SMALL-REPEAT / E PATH (from the fork table)"', GE, 11)
one('group = "9 MERGE of the two paths, matrices, numbers"', GM, 4)

E_SEEDS = '''[[stage]]
id = "e_seeds"
''' + GE + '''
title = "E seeds: every short-motif tract anywhere (labelled segments, 03c blocks, direct scan of every step-02 interval, compound units)"
scope = "genome"
state = "wired"
after = ["gfork"]
inputs = ["{run}/s03_pristine/{g}/existing/02_satellite_arrays.tsv", "{run}/s03_pristine/{g}/existing/03_array_consensus.tsv", "{run}/s03_pristine/{g}/existing/03_architecture.tsv",
          "{run}/s03_pristine/{g}/new/02_satellite_arrays.tsv", "{run}/s03_pristine/{g}/new/03_array_consensus.tsv", "{run}/fork/{g}/route_segments.tsv", "{run}/fork/{g}/route_classes.tsv",
          "?{run}/fork/{g}/evidence_segments.tsv", "?{run}/fork/{g}/evidence_classes.tsv", "{g.fasta}"]
outputs = ["{run}/fork/{g}/e_seeds.tsv", "{run}/fork/{g}/e_seed_inputs.tsv", "{run}/fork/{g}/e_seeds_summary.tsv", "{run}/fork/{g}/e_seeds_sources.tsv"]
cmds = [["{py}", "{code}/e_seed_tracts.py", "--genome", "{g}", "--set", "existing={run}/s03_pristine/{g}/existing", "--set", "new={run}/s03_pristine/{g}/new", "--fork", "{run}/fork/{g}", "--dest", "{run}/fork/{g}"]]
env = { SATCHAIN_SIZE_RULE = "{s.size_rule}" }
memcap = 3000
source = "NEW (docs/SPEC_fork_evidence_layers_v5.0.md section 4). No selection by unit length. Without the evidence tables the fall-back is said aloud (evidence_label = not_computed)"
steps = [
  "motif_tract_segment | e_seed_tracts.py | segments labelled motif_tract, any unit length",
  "block_03c | e_seed_tracts.py | primitive-motif blocks of 03_architecture.tsv",
  "tract_in_array | e_seed_tracts.py | exact (motif)n tracts >= max(12 bp, 4 periods) inside every step-02 interval of both sets, padded 500 bp (so tracts in the spacers of large arrays are seeds)",
  "compound_unit | e_seed_tracts.py | classes labelled compound_module, and any class whose consensus holds a tract part",
]

'''
one('[[stage]]\nid = "e_scan"\n', E_SEEDS + '[[stage]]\nid = "e_scan"\n')
one('  "regions | e_compound_scan.py | small-repeat segments of the fork, merged within 2 kb, padded 500 bp, per primitive motif",',
    '  "regions | e_compound_scan.py | the seeds of stage e_seeds (every short-motif tract, in every array), merged within 2 kb, padded 500 bp, per primitive motif",')
one('after = ["gfork"]\ninputs = ["{run}/fork/{g}/small_repeat_seeds.tsv", "{g.fasta}"]', 'after = ["e_seeds"]\ninputs = ["{run}/fork/{g}/e_seeds.tsv", "{g.fasta}"]')
one('source = "compound_scan_v4.py (hand-run lane), re-seeded from the fork table instead of catalogue family names. It needs no catalogue, so it runs in parallel with the definitions. Motifs above e_motif_max_bp are listed, not scanned (decision D2)"',
    'source = "compound_scan_v4.py (hand-run lane), seeded from e_seeds.tsv (every tract, also inside large arrays), not from catalogue family names and not from the small units only. It needs no catalogue, so it runs in parallel with the definitions. Every seed not scanned is one row of <G>_seeds_not_scanned.tsv with its reason (motif above e_motif_max_bp: decision D2)"')

GSEEDS = '''[[stage]]
id = "gseeds"
''' + GE + '''
title = "GATE gseeds: every motif-tract segment and every tract inside an array is a seed, scanned or listed with a reason"
scope = "joint"
state = "wired"
gate = true
after = ["e_scan"]
inputs = ["@each:{run}/fork/{g}/e_seeds.tsv", "@each:{run}/fork/{g}/e_seed_inputs.tsv", "@each:{run}/epath/compounds/{g}_regions.tsv", "@each:{run}/epath/compounds/{g}_seeds_not_scanned.tsv"]
outputs = ["{run}/logs/gate_gseeds.json"]
cmds = [["{py}", "{code}/gates_layers.py", "gseeds", "--tree", "{run}"]]
memcap = 3000
source = "NEW (spec section 7)"

'''
one('[[stage]]\nid = "e_guided"\n', GSEEDS + '[[stage]]\nid = "e_guided"\n')

ELIB = '''[[stage]]
id = "e_library"
''' + GE + '''
title = "E LIBRARY: primitive motifs, E elements, compound modules (FASTA + table + manifest; same form as the satDNA library)"
scope = "joint"
state = "wired"
after = ["e_catalogue", "gseeds"]
inputs = ["@each:{run}/epath/compounds/{g}_elements.tsv", "@each:{run}/epath/compounds/{g}_element_copies.tsv", "@each:{run}/epath/compounds/{g}_compounds.tsv", "@each:{run}/fork/{g}/e_seeds.tsv",
          "?{run}/epath/compounds/catalogue/catalogue_all.tsv", "@each:{g.fasta}"]
outputs = ["{run}/epath/library/E_library.tsv", "{run}/epath/library/E_library.fa", "{run}/epath/library/E_modules_tested.tsv", "{run}/epath/library/MANIFEST.tsv"]
cmds = [["{py}", "{code}/e_library.py", "--genomes", "@each:{g}"]]
memcap = 3000
source = "NEW (spec section 5). Needs no definitions and no catalogue of runs. Module test per block x element (module_test of epm_modules), BH per genome"

'''
one('[[stage]]\nid = "e_hosts"\n', ELIB + '[[stage]]\nid = "e_hosts"\n')

TAIL = '''[[stage]]
id = "satlib_labels"
group = "4 definitions (per genome: family > subfamily > letter)"
title = "satDNA LIBRARY: the family library with evidence label and size bins as columns (all families; same form as the E library)"
scope = "joint"
state = "wired"
after = ["defs5_apply", "gfork"]
inputs = ["@each:{s.defs_final}/{g}/families.tsv", "@each:{s.defs_final}/{g}/classes_families.tsv", "@each:{s.defs_final}/{g}/family_representatives.fa", "?@each:{run}/fork/{g}/evidence_classes.tsv",
          "@each:{run}/fork/{g}/route_classes.tsv"]
outputs = ["{run}/satlib_labels/satDNA_library.tsv", "{run}/satlib_labels/satDNA_library.fa", "{run}/satlib_labels/MANIFEST.tsv"]
cmds = [["{py}", "{code}/satlib_labels.py", "--genomes", "@each:{g}"]]
memcap = 2000
source = "NEW (spec section 5). A labelled COPY: families.tsv is not changed. The library is never cut by unit length"

[[stage]]
id = "rejoin"
''' + GM + '''
title = "REJOIN: the two libraries + one coordinate table of feature layers (overlap kept: one interval, several descriptions)"
scope = "joint"
state = "wired"
after = ["e_library", "satlib_labels", "D_apply"]
inputs = ["@each:{run}/run/cat59/59_catalogue_{g}.tsv", "?@each:{run}/run/cat59/59e_interruptions_{g}.tsv", "@each:{run}/fork/{g}/e_seeds.tsv", "@each:{run}/epath/compounds/{g}_element_copies.tsv",
          "@each:{run}/epath/compounds/{g}_compounds.tsv", "{run}/epath/library/MANIFEST.tsv", "{run}/satlib_labels/MANIFEST.tsv", "@each:{g.gaps}"]
outputs = ["@each:{run}/rejoin/feature_layers_{g}.tsv", "@each:{run}/rejoin/interval_labels_{g}.tsv", "{run}/rejoin/library_manifest.tsv", "{run}/rejoin/sources.tsv"]
cmds = [["{py}", "{code}/rejoin_layers.py", "--genomes", "@each:{g}"]]
memcap = 4000
source = "NEW (spec section 5). Joined by coordinate only; an absent optional source is a row in sources.tsv, never zeros. memcap is a guess: only three loci were run in the test"

[[stage]]
id = "grejoin"
''' + GM + '''
title = "GATE grejoin: feature rows = rows of their sources; both library md5 match their manifests"
scope = "joint"
state = "wired"
gate = true
after = ["rejoin"]
inputs = ["@each:{run}/rejoin/feature_layers_{g}.tsv", "{run}/rejoin/sources.tsv", "{run}/rejoin/library_manifest.tsv"]
outputs = ["{run}/logs/gate_grejoin.json"]
cmds = [["{py}", "{code}/gates_layers.py", "grejoin", "--tree", "{run}"]]
source = "NEW (spec section 7)"

[[stage]]
id = "arch_layers"
group = "8 architecture layer"
title = "Architecture loci and features joined to the feature layers (new tables; architecture classes unchanged)"
scope = "joint"
state = "wired"
after = ["arch_tables", "grejoin"]
inputs = ["{s.arch}/loci.tsv", "{s.arch}/features.tsv", "@each:{run}/rejoin/feature_layers_{g}.tsv", "@each:{run}/rejoin/interval_labels_{g}.tsv"]
outputs = ["{run}/rejoin/architecture/loci_layers.tsv", "{run}/rejoin/architecture/features_layers.tsv"]
cmds = [["{py}", "{code}/arch_layers.py", "--genomes", "@each:{g}"]]
memcap = 3000
source = "NEW (author spec 2026-11-24, section 4). Join keys: genome + locus_id; genome + locus_id + order. E features inside the architecture feature strings = a later edit of array_architecture.py (OPEN_DECISIONS)"

'''
one('[[stage]]\nid = "merge"\n', TAIL + '[[stage]]\nid = "merge"\n')
one('after = ["arch_tables", "e_catalogue", "gxsp"]', 'after = ["arch_tables", "e_catalogue", "gxsp", "grejoin"]')
io.open(p, 'w', encoding='utf-8', newline='').write(s); print('stages.toml: 7 stages added')

q = os.path.join(R, 'tests', 'run_claims.py'); t = io.open(q, encoding='utf-8', newline='').read()
old = """@claim('C09', 'The fork has three outputs that are consumed or kept: satDNA lane (definitions), small-repeat lane (compound scan), unrouted table', 'dag: declared outputs of fork / fork_split and their consumers')
def _():
    outs = ' '.join(by['fork_split']['outputs'] + by['fork']['outputs']); e_in = ' '.join(by['e_scan']['inputs'])
    ok = 'unrouted_segments.tsv' in outs and 'small_lane' in outs and 'small_repeat_seeds.tsv' in e_in and 'gfork' in anc('e_scan')
    return ok, 'unrouted_segments.tsv and small_lane declared; e_scan reads small_repeat_seeds.tsv'
"""
new = """@claim('C09', 'TWO LIBRARY BUILDERS IN PARALLEL: the E way reads every tract of every array (e_seeds.tsv), needs no definition stage, and both libraries meet in the rejoin that the architecture join reads', 'dag: inputs and ancestors of e_seeds, e_scan, e_library, satlib_labels, rejoin, arch_layers')
def _():
    e_in = ' '.join(by['e_scan']['inputs']); defs = {x for x in by if x.startswith('defs') or x in ('fam_export', 'A_runs', 'C_catalogue', 'D_apply')}
    eway = ['e_seeds', 'e_scan', 'gseeds']; dep = [x for x in eway if anc(x) & defs]
    ok = ('e_seeds.tsv' in e_in and 'small_repeat_seeds' not in e_in and 'small_lane' not in ' '.join(by['e_seeds']['inputs']) and not dep
          and {'e_library', 'satlib_labels'} <= anc('rejoin') and 'grejoin' in anc('arch_layers') and 'grejoin' in anc('merge'))
    return ok, f'e_scan reads e_seeds.tsv; E-way stages that need a definition stage: {dep or "none"}; rejoin after both libraries; arch_layers and merge after grejoin'
"""
if t.count(old) != 1: sys.exit('!! claim C09 not found')
io.open(q, 'w', encoding='utf-8', newline='').write(t.replace(old, new)); print('claims: C09 rewritten')
