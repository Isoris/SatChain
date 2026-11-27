"""patch_05_epath.py: THE SMALL-REPEAT / E PATH AS CHAIN STAGES. The scanner and its calibration ran by hand from extras/ lanes with the
v4.9 tree written into every file, and the scan started from catalogue family NAMES (Micro / LowC). v5.0:
  code/e_compound_scan.py   derived from compound_scan_v4.py: same scanner (every function and parameter before 'fa_cache = {}' is
                            unchanged), but the regions come from the FORK table (fork/<G>/small_repeat_seeds.tsv: motif measured from
                            the step-03 class consensus), one genome per call, paths from config. compound_scan_v4.py stays in the tree
                            unchanged as the v4.9 lane script (it can still reproduce the v4 baseline for the coordinate comparison).
  c4_common.py, eg_common.py, epm_common.py   paths under the run root (<run>/epath/...), genomes and FASTA from config.
  c4_*.py, eg_build.py, epm_*.py              loops over the genomes of the call.
Run once after patch_04_root.py."""
import os, sys, shutil, datetime
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from patch_lib import Patch, CODE, LOG

W = 'GENOMES: hard-coded Gar / Mac replaced by the genomes of the call'
dst = os.path.join(CODE, 'e_compound_scan.py')
if not os.path.exists(dst):
    shutil.copy2(os.path.join(CODE, 'compound_scan_v4.py'), dst)
    open(LOG, 'a', encoding='utf-8', newline='\n').write(f'{datetime.date.today()}\te_compound_scan.py\tNEW FILE derived from compound_scan_v4.py (md5 of the source in SOURCES.tsv); edits listed below\n')
p = Patch('e_compound_scan.py')
p.header(['e_compound_scan.py = compound_scan_v4.py with the regions taken from the fork table (small_repeat_seeds.tsv) instead of catalogue family names;',
          'one genome per call; paths from config. The scanner itself (everything before "fa_cache = {}") is unchanged. usage: e_compound_scan.py <genome>',
          'environment: SATCHAIN_E_SEEDS (default <run>/fork/<G>/small_repeat_seeds.tsv), SATCHAIN_E_OUT (default <run>/epath/compounds),',
          'SATCHAIN_E_MOTIF_MAX_BP (settings e_motif_max_bp): largest primitive motif scanned; larger motifs are listed in <G>_seeds_not_scanned.tsv, never dropped silently.'])
p.rep("sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')\nfrom satutils import io, seq as sq",
      "sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))\nfrom satutils import io, seq as sq\nimport sc5", 'PATH: satutils from the tree; config access')
p.rep("MODE = sys.argv[1] if len(sys.argv) > 1 else 'both'; TEST = MODE == 'test'; TEST_ARRAY = 'Mac_SAT01513'",
      "MODE = sys.argv[1] if len(sys.argv) > 1 else 'both'; TEST = MODE in ('test', 'functions'); TEST_ARRAY = 'functions_only'", 'one genome per call; "functions" = load the scanner functions only (c4_common.scanner)')
p.rep("V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/compounds_v4' + (f'/test_{TEST_ARRAY}' if TEST else ''); os.makedirs(OUT, exist_ok=True); TAB = chr(9)",
      "OUT = os.environ.get('SATCHAIN_E_OUT') or f'{sc5.run_root()}/epath/compounds'; TAB = chr(9)\nif not TEST: os.makedirs(OUT, exist_ok=True)", 'PATH: output under the run root')
p.rep("GEN = ['Mac'] if TEST else ['Gar', 'Mac'] if MODE == 'both' else [MODE]", "GEN = [] if TEST else sc5.genomes() if MODE == 'both' else [MODE]", W)
p.rep("rng = random.Random(20261120)", "rng = random.Random(20261120)   # v5.0: one genome per call, so every genome starts from this seed (v4 mode 'both' shared one generator: review G5 no. 8)", 'note on the random generator')
p.rep("    fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')", "    fa = io.Fasta(sc5.fasta(G))", 'PATH: genome FASTA from config')
p.rep("""    cat = list(csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB))
    if TEST:
        ta = [r for r in cat if r['array_id'] == TEST_ARRAY]; TCH = ta[0]['chrom']; TLO = min(int(r['start0']) for r in ta); THI = max(int(r['end']) for r in ta)
    runs = collections.defaultdict(list)
    for r in cat:
        f = r['family']
        if 'Micro' not in f and 'LowC' not in f: continue
        if TEST and not (r['chrom'] == TCH and int(r['end']) > TLO - MERGE and int(r['start0']) < THI + MERGE): continue
        m = canonical(primitive(f.split('_')[-1].upper())); runs[m].append((r['chrom'], int(r['start0']), int(r['end'])))""",
      """    # v5.0 THE FORK: regions = the small-repeat segments of the routing table (fork_route.py), motif measured from the step-03 class
    # consensus. Before: catalogue runs of families NAMED Micro / LowC, motif taken from the name (so AC tracts inside other loci were
    # never scanned and 30-80 bp low-complexity units were collapsed to a dinucleotide; review G5 no. 1).
    seedp = os.environ.get('SATCHAIN_E_SEEDS') or f'{sc5.run_root()}/fork/{G}/small_repeat_seeds.tsv'
    MMAX = int(os.environ.get('SATCHAIN_E_MOTIF_MAX_BP') or sc5.switch('e_motif_max_bp', 6)); MINSEED = int(sc5.switch('e_min_seed_bp', 0) or 0)
    runs = collections.defaultdict(list); skipped = collections.Counter(); skipped_bp = collections.Counter()
    for r in csv.DictReader(open(seedp, encoding='utf-8'), delimiter=TAB):
        m = canonical(primitive(r['motif'].upper())); n = int(r['end']) - int(r['start0'])
        if len(m) > MMAX or n < MINSEED: skipped[m] += 1; skipped_bp[m] += n; continue
        runs[m].append((r['chrom'], int(r['start0']), int(r['end'])))
    io.write_table(f'{OUT}/{G}_seeds_not_scanned.tsv', [(G, m, len(m), skipped[m], skipped_bp[m], f'primitive motif longer than {MMAX} bp or seed shorter than {MINSEED} bp') for m in sorted(skipped, key=lambda k: -skipped_bp[k])],
                   TAB.join(['genome', 'motif', 'period_bp', 'segments', 'bp', 'reason']))
    print(f'{G}: seeds from {seedp}: {sum(len(v) for v in runs.values())} segments of {len(runs)} motifs scanned; {sum(skipped.values())} segments of {len(skipped)} motifs not scanned (listed)', flush=True)""",
      'THE FORK: scan regions come from fork/<G>/small_repeat_seeds.tsv (step-03 copies), not from catalogue family names; motifs above e_motif_max_bp are listed in <G>_seeds_not_scanned.tsv')
p.save()

p = Patch('c4_common.py')
p.rep("sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')\nfrom satutils import io, seq as sq",
      "sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))\nfrom satutils import io, seq as sq\nimport sc5", 'PATH: satutils from the tree (the lane imported v4.8 code while reading v4.9 tables)')
p.rep("V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; C4 = f'{V9}/extras/compounds_v4'; C4T = f'{C4}/test_Mac_SAT01513'; TAB = '\\t'",
      "V9 = sc5.run_root(); C4 = os.environ.get('SATCHAIN_E_OUT') or f'{V9}/epath/compounds'; C4T = f'{C4}/test_span'; TAB = '\\t'   # v5.0: the run root", 'PATH: compound tables under <run>/epath/compounds')
p.rep("SCAN = f'{V9}/code/compound_scan_v4.py'", "SCAN = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'e_compound_scan.py')", 'PATH: scanner = code/e_compound_scan.py')
p.rep("FASTA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'",
      "class _Fa:\n    def format(self, G): return sc5.fasta(G)\nFASTA = _Fa()   # v5.0: FASTA.format(G=...) returns the genome FASTA of config/genomes.toml", 'PATH: genome FASTA from config')
p.rep("    argv = sys.argv; sys.argv = [argv[0], mode]; ns = {'__name__': 'c4_scanner'}", "    argv = sys.argv; sys.argv = [argv[0], 'functions']; ns = {'__name__': 'c4_scanner', '__file__': SCAN}", 'scanner(): loads the functions only (no test folder is created as a side effect; review G5 no. 5)')
p.rep("""    return C4 if os.path.exists(f'{C4}/{G}_tests.tsv') and os.path.exists(f'{C4}/{G}_cluster_members.tsv') else C4T""",
      """    if os.path.exists(f'{C4}/{G}_tests.tsv') and os.path.exists(f'{C4}/{G}_cluster_members.tsv'): return C4
    raise FileNotFoundError(f'{C4}/{G}_tests.tsv missing: run stage e_scan for {G} first (v5.0: no silent fall-back to a test span; review G5 no. 5)')""",
      'BUG FIX (review G5 no. 5): src() fell back silently to the Mac_SAT01513 test tables, so calibration could run on the test span; it now stops')
p.rep("""PRIORITY = [('GT15', 'Mac', 'AC', 'C_mac_LG22', 368996, 373543, 'priority (tuning: ground truth)'),
            ('GT72', 'Mac', 'AC', 'C_mac_LG22', 423921, 426674, 'priority (tuning: ground truth)'),
            ('Gar_AG258', 'Gar', 'AG', 'C_gar_LG12', 3231327, 3236714, 'priority'),
            ('Mac_LG24_AC11090_11091', 'Mac', 'AC', 'C_mac_LG24', 304250, 329167, 'priority')]
TUNING_SPAN = ('Mac', 'C_mac_LG22', 363000, 530000)                   # Mac_SAT01513: used to tune v3; never held out""",
      """# v5.0: the named loci are DATA (config/e_priority_loci.tsv: name, genome, motif, chrom, start0, end, role; role 'tuning span' = never held out)
def _loci():
    p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'config', 'e_priority_loci.tsv'); pr, tun = [], []
    if os.path.exists(p):
        for r in csv.DictReader(open(p, encoding='utf-8'), delimiter='\\t'):
            row = (r['name'], r['genome'], r['motif'], r['chrom'], int(r['start0']), int(r['end']), r['role'])
            (tun if r['role'] == 'tuning span' else pr).append(row)
    return pr, tun
PRIORITY, _TUN = _loci()
TUNING_SPAN = (_TUN[0][1], _TUN[0][3], _TUN[0][4], _TUN[0][5]) if _TUN else ('', '', 0, 0)""",
      'DATA OUT OF CODE: priority loci and the tuning span moved to config/e_priority_loci.tsv (same four loci and span)')
p.rep("rng = random.Random(seed + (G == 'Mac'))", "rng = random.Random(seed + sc5.all_genomes().index(G))   # v5.0: genome index (Gar 0, Mac 1: as before)", W)
p.save()

p = Patch('c4_guided.py').use_sc5()
p.rep("for G in ('Gar', 'Mac'):", "for G in sc5.genomes():", W)
p.rep("    if T['dir'] == C.C4T and G == 'Gar': continue\n", "", 'the test-span special case is gone with the fall-back'); p.save()
p = Patch('c4_sweep.py').use_sc5()
p.rep("for G in ('Gar', 'Mac'):", "for G in sc5.genomes():", W)
p.rep("GC = {'Gar': '#4E79A7', 'Mac': '#F28E2B'}", "GC = dict(zip(sc5.genomes(), ('#4E79A7', '#F28E2B', '#59A14F', '#B07AA1', '#9C755F', '#76B7B2')))", 'one colour per genome')
p.rep("for k, G in enumerate(('Gar', 'Mac')):", "for k, G in enumerate(sc5.genomes()):", W)
p.rep("handles=[Patch(color=GC['Gar'], label=r'Gar = $\\it{C.\\ gariepinus}$'), Patch(color=GC['Mac'], label=r'Mac = $\\it{C.\\ macrocephalus}$')]",
      "handles=[Patch(color=GC[t], label=sc5.short_label(t)) for t in sc5.genomes()]", 'legend from config species'); p.save()
p = Patch('c4_calibrate.py').use_sc5()
p.rep("if MODE in ('Gar', 'Mac', 'both'):", "if MODE != 'pos':", W)
p.rep("    for G in (['Gar', 'Mac'] if MODE == 'both' else [MODE]):", "    for G in (sc5.genomes() if MODE == 'both' else [MODE]):", W); p.save()
p = Patch('c4_calib_summary.py').use_sc5()
p.rep("for G in ('Gar', 'Mac'):", "for G in sc5.genomes():", W)
p.rep("for i, G in enumerate(('Gar', 'Mac')):", "for i, G in enumerate(sc5.genomes()):", W); p.save()
p = Patch('c4_catalogue.py').use_sc5()
p.rep("for G in ('Gar', 'Mac'):", "for G in sc5.genomes():", W)
p.rep("for G in ('Gar', 'Mac', 'combined'):", "for G in (*sc5.genomes(), 'combined'):", W); p.save()

p = Patch('eg_common.py')
p.rep("V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'\nEX = f'{V9}/extras'\nLANE = f'{EX}/E_genome_map_graph_2026-11-22'\nRES = f'{LANE}/RESULTS'\nC4 = f'{EX}/compounds_v4'",
      "import os as _os\nsys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))\nimport sc5\nV9 = sc5.run_root()                 # v5.0: the run root\nEX = f'{V9}/epath'\nLANE = f'{EX}/hosts'\nRES = LANE\nC4 = f'{EX}/compounds'",
      'PATH: lane folders under <run>/epath (compounds, hosts)')
p.rep("MSA = f'{EX}/E_msa_refinement_2026-11-22/E_MSA_REFINEMENT_2026-11-22.tsv'", "MSA = f'{EX}/msa/E_MSA_REFINEMENT.tsv'", 'PATH')
p.rep("HMM_INDEX = f'{EX}/E_family_HMM_library_2026-11-22/library/LIBRARY_INDEX.tsv'", "HMM_INDEX = f'{EX}/hmm/library/LIBRARY_INDEX.tsv'", 'PATH')
p.rep("FAI = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa.fai'", "class _Fai:\n    def format(self, G): return sc5.fasta(G) + '.fai'\nFAI = _Fai()", 'PATH: genome index from config')
p.rep("GENOMES = ('Gar', 'Mac')", "GENOMES = tuple(sc5.genomes())", W)
p.rep("SPECIES = {'Gar': 'C. gariepinus', 'Mac': 'C. macrocephalus'}", "SPECIES = {G: sc5.short_label(G).rsplit(' (', 1)[0] for G in sc5.all_genomes()}", 'labels from config')
p.rep("STAMP = 'exploratory, v4 catalogue, pending v4.9b + validated models'", "STAMP = 'SatChain v5.0 E path (compound scan from the fork table)'", 'stamp'); p.save()

p = Patch('epm_common.py')
p.rep("V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'\nEX = f'{V9}/extras'\nLANE = f'{EX}/E_period_modules_2026-11-23'\nRES = f'{LANE}/RESULTS'\nPNG = f'{LANE}/png'\nOLD = f'{EX}/E_genome_map_graph_2026-11-22/RESULTS'\nE_TABLE_IN = f'{OLD}/E_GENOME_TABLE_2026-11-22.tsv'",
      "sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))\nimport sc5\nV9 = sc5.run_root()                 # v5.0: the run root\nEX = f'{V9}/epath'\nLANE = f'{EX}/modules'\nRES = LANE\nPNG = f'{LANE}/png'\nOLD = f'{EX}/hosts'\nE_TABLE_IN = f'{OLD}/E_GENOME_TABLE_2026-11-22.tsv'",
      'PATH: lane folders under <run>/epath (hosts, modules)')
p.rep("DETECTOR = f'{EX}/underdetected_2026-11-20/detector_scan_{{G}}.tsv.gz'", "DETECTOR = f'{EX}/detector/detector_scan_{{G}}.tsv.gz'", 'PATH')
p.rep("HMM_INDEX = f'{EX}/E_family_HMM_library_2026-11-22/library/LIBRARY_INDEX.tsv'", "HMM_INDEX = f'{EX}/hmm/library/LIBRARY_INDEX.tsv'", 'PATH')
p.rep("C4 = f'{EX}/compounds_v4'", "C4 = f'{EX}/compounds'", 'PATH')
p.rep("FA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'", "class _Fa:\n    def format(self, G): return sc5.fasta(G)\nFA = _Fa()", 'PATH: genome FASTA from config')
p.rep("ACN = f'{EX}/ACn_split_check'", "ACN = f'{EX}/acn_split_check'", 'PATH')
p.rep("GENOMES = ('Gar', 'Mac')", "GENOMES = tuple(sc5.genomes())", W)
p.rep("SPECIES = {'Gar': 'C. gariepinus', 'Mac': 'C. macrocephalus'}", "SPECIES = {G: sc5.short_label(G).rsplit(' (', 1)[0] for G in sc5.all_genomes()}", 'labels from config')
p.rep("STAMP = 'exploratory, v4 catalogue, pending v4.9b + validated models'", "STAMP = 'SatChain v5.0 E path (compound scan from the fork table)'", 'stamp'); p.save()
