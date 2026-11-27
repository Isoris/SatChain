"""patch_28 (2026-11-26): stages.toml after round 3 of the E way / rejoin (tract table, module guard, stronger gates); claim C37."""
import io, os, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def sub(path, pairs):
    p = os.path.join(R, path); s = io.open(p, encoding='utf-8', newline='').read()
    for old, new in pairs:
        if s.count(old) != 1: sys.exit(f'!! {path}: {s.count(old)} x {old[:80]!r}')
        s = s.replace(old, new)
    io.open(p, 'w', encoding='utf-8', newline='').write(s); print(path, 'ok')


sub('dag/stages.toml', [
 # e_seeds
 ('outputs = ["{run}/fork/{g}/e_seeds.tsv", "{run}/fork/{g}/e_seed_inputs.tsv", "{run}/fork/{g}/e_seeds_summary.tsv", "{run}/fork/{g}/e_seeds_sources.tsv"]',
  'outputs = ["{run}/fork/{g}/e_seeds.tsv", "{run}/fork/{g}/e_tracts.tsv", "{run}/fork/{g}/e_seed_classes.tsv", "{run}/fork/{g}/e_seed_inputs.tsv", "{run}/fork/{g}/e_seeds_summary.tsv", "{run}/fork/{g}/e_seeds_sources.tsv"]'),
 ('title = "E seeds: every short-motif tract anywhere (labelled segments, 03c blocks, direct scan of every step-02 interval, compound units)"',
  'title = "E seeds and tracts: every exact (motif)n tract of every array (e_tracts.tsv) and the regions the scan reads (e_seeds.tsv)"'),
 ('  "compound_unit | e_seed_tracts.py | classes labelled compound_module, and any class whose consensus holds a tract part",\n]',
  '  "compound_unit | e_seed_tracts.py | classes labelled compound_module, and any class whose consensus holds a tract part",\n'
  '  "short_period_class | e_seed_tracts.py | every class with a short primitive period, whatever its label; e_seed_classes.tsv lists every class as seeded or not seeded with the reason",\n'
  '  "tracts are not seeds | e_seed_tracts.py | e_tracts.tsv = the exact tracts (the motif_tract layer of the rejoin); e_seeds.tsv = regions to read (about 20-30 % of their span is exact tract)",\n]'),
 # e_scan
 ('"{run}/epath/compounds/{g}_seeds_not_scanned.tsv", "{run}/epath/compounds/{g}_element_copies.tsv"]',
  '"{run}/epath/compounds/{g}_seeds_not_scanned.tsv", "{run}/epath/compounds/{g}_element_copies.tsv", "{run}/epath/compounds/{g}_long_breaks_rejected.tsv"]'),
 ('Every seed not scanned is one row of <G>_seeds_not_scanned.tsv with its reason (motif above e_motif_max_bp: decision D2)"',
  'Every seed not scanned is one row of <G>_seeds_not_scanned.tsv with its reason (motif above e_motif_max_bp: decision D2). CHANGED statistics (2026-11-26): module guard MODULE_GUARD_MIN_TRACT_TO_BREAK = 1.0 (a recurring long break is a module boundary only when the module it closes holds at least as much tract as the break; without it a monomer with one tract per copy was read as a module: 3,337 false boundaries in one GarSat04 locus); rejected breaks are listed; NEG- synthetic monomer arrays added to the controls; one random stream per motif. SATCHAIN_E_MODULE_GUARD=off gives the v4.9 rule"'),
 # gseeds
 ('inputs = ["@each:{run}/fork/{g}/e_seeds.tsv", "@each:{run}/fork/{g}/e_seed_inputs.tsv", "@each:{run}/epath/compounds/{g}_regions.tsv", "@each:{run}/epath/compounds/{g}_seeds_not_scanned.tsv"]',
  'inputs = ["@each:{run}/fork/{g}/e_seeds.tsv", "@each:{run}/fork/{g}/e_tracts.tsv", "@each:{run}/fork/{g}/e_seed_classes.tsv", "@each:{run}/fork/{g}/e_seed_inputs.tsv", "@each:{run}/epath/compounds/{g}_regions.tsv", "@each:{run}/epath/compounds/{g}_seeds_not_scanned.tsv",\n'
  '          "@each:{run}/s03_pristine/{g}/existing/02_satellite_arrays.tsv", "@each:{g.fasta}"]'),
 ('memcap = 3000\nsource = "NEW (spec section 7)"',
  'memcap = 3000\nsource = "NEW (spec section 7). Re-scan with an independent implementation (regex) on a stratified sample of arrays over the whole size range; a missing 02 table or FASTA is a FAIL. Limit: a tract removed from BOTH tables outside the sample is seen only by a full re-scan (--sample larger than the number of arrays)"'),
 # e_library
 ('"@each:{run}/epath/compounds/{g}_compounds.tsv", "@each:{run}/fork/{g}/e_seeds.tsv",\n          "?{run}/epath/compounds/catalogue/catalogue_all.tsv", "@each:{g.fasta}"]',
  '"@each:{run}/epath/compounds/{g}_compounds.tsv", "@each:{run}/fork/{g}/e_seeds.tsv", "@each:{run}/fork/{g}/e_tracts.tsv",\n          "?{run}/epath/compounds/catalogue/catalogue_all.tsv", "@each:{g.fasta}"]'),
 # rejoin
 ('inputs = ["@each:{run}/run/cat59/59_catalogue_{g}.tsv", "?@each:{run}/run/cat59/59e_interruptions_{g}.tsv", "@each:{run}/fork/{g}/e_seeds.tsv", "@each:{run}/epath/compounds/{g}_element_copies.tsv",',
  'inputs = ["@each:{run}/run/cat59/59_catalogue_{g}.tsv", "?@each:{run}/run/cat59/59e_interruptions_{g}.tsv", "@each:{run}/fork/{g}/e_tracts.tsv", "@each:{run}/fork/{g}/e_seeds.tsv", "@each:{run}/fork/{g}/evidence_segments.tsv", "@each:{run}/epath/compounds/{g}_element_copies.tsv",'),
 ('memcap = 6000\nsource = "NEW (spec section 5). Joined by coordinate only; an absent optional source is a row in sources.tsv, never zeros. memcap is a guess: only three loci were run in the test"',
  'memcap = 3000\nsource = "NEW (spec section 5). Joined by coordinate only; an absent optional source is a row in sources.tsv, never zeros. The motif_tract layer is the exact tracts, not the seeds. Measured whole genome: Mac 1,773,760 rows, 412 MB peak, 497 s"'),
 ('title = "GATE grejoin: feature rows = rows of their sources; both library md5 match their manifests"',
  'title = "GATE grejoin: feature rows = rows of their sources; source md5 unchanged since the rejoin; fields spot-checked; both library md5 match"'),
])

sub('tests/run_claims.py', [
 ("\nwith open(os.path.join(HERE, 'CLAIMS_RESULTS.tsv')",
  "\n@claim('C37', 'LAYER CODE unit tests pass: tract scan (rotations, strands, phases, borders), seed merge, union bp, label majority, module guard, rejoin row conservation, gates failing on damaged copies', 'unit: tests/test_layers.py (synthetic, no genome)')\n"
  "def _():\n"
  "    r = subprocess.run(PY + [os.path.join(HERE, 'test_layers.py')], capture_output=True, text=True); tail = (r.stdout.strip().split('\\n') or [''])[-1]\n"
  "    return r.returncode == 0, tail[:180] or (r.stderr.strip().split('\\n') or [''])[-1][:180]\n"
  "\nwith open(os.path.join(HERE, 'CLAIMS_RESULTS.tsv')"),
])
