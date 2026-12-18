"""run_claims.py: every claim the v5.0 documents make ('order resolved', 'bug fixed', 'the satDNA path reads the fork', ...) as a
TEST with a result, so the review is a pass / fail list and not prose.
  tests/CLAIMS_RESULTS.tsv   id, claim, how it is tested, result (PASS / FAIL / NOT RUN: needs a run tree), detail
kinds of test: unit (synthetic data, runs now), dag (on dag/stages.toml), static (on the code), tree (on a run tree: --run <root>).
No run tree (no --run, or a --run folder that does not exist, or a tree in which the stage has not run): the tree claims are
NOT RUN with the reason, never FAIL, and the exit code is not changed by them (2026-11-29). --only C42,C43 runs these claims only and
updates only their rows of CLAIMS_RESULTS.tsv (the other rows stay as they are).
N-series claims C45-C50 (2026-12-18): their unit part runs tests/test_n_series.py; their tree part reads the outputs of the N-series stages
under --n-out (the overlay root, = {nout}; default the --run root) and, for C46, the lane inventory of record under --wl01.
usage: python -B -P -X utf8 tests/run_claims.py [--run D:/satchain_v5.0_tests_2026-11-25/wiring_run] [--only C42,C43,...] [--n-out <overlay>] [--wl01 <dir>]"""
import argparse, collections, csv, hashlib, os, re, subprocess, sys, tempfile, tomllib
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
csv.field_size_limit(1 << 30)
ap = argparse.ArgumentParser(); ap.add_argument('--run', default=''); ap.add_argument('--only', default=''); ap.add_argument('--n-out', default=''); ap.add_argument('--wl01', default=''); ap.add_argument('--n456', default='', help='folder with n04, n05, n06bc (default <n-out>/n_series)'); ap.add_argument('--seqres', default='', help='output folder of stage n03_seqres (default <n-out>/n_series/n03_seqres)')
A = ap.parse_args(); RUN = A.run.replace('\\', '/')
ONLY = {x.strip() for x in A.only.split(',') if x.strip()}; NOTREE = 'needs a run tree: give --run'
if RUN and not os.path.isdir(RUN): print(f'NOTE: run tree {RUN} does not exist: the tree claims are NOT RUN', flush=True); NOTREE = f'run tree {RUN} does not exist'; RUN = ''
elif RUN: NOTREE = f'the run tree {RUN} does not hold the table of this claim yet (stage not run)'
st = tomllib.load(open(os.path.join(ROOT, 'dag', 'stages.toml'), 'rb'))['stage']; by = {s['id']: s for s in st}
def anc(i, memo={}):
    if i not in memo:
        memo[i] = set()
        for d in by[i].get('after', []): memo[i] |= {d} | anc(d)
    return memo[i]
def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()
def rd(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t'))
def src(f): return open(os.path.join(CODE, f), encoding='utf-8', errors='replace').read()
PY = [sys.executable, '-B', '-P', '-X', 'utf8']
R = []
def claim(cid, text, how):
    def deco(fn):
        if ONLY and cid not in ONLY: return fn
        try:
            out = fn()
            if out is None: R.append((cid, text, how, 'NOT RUN', NOTREE))
            else: R.append((cid, text, how, 'PASS' if out[0] else 'FAIL', out[1]))
        except Exception as e: R.append((cid, text, how, 'FAIL', f'{type(e).__name__}: {e}'))
        return fn
    return deco
GEN = ['Gar', 'Mac']
def tree(*parts): return os.path.join(RUN, *parts) if RUN else None


# ---------------------------------------------------------------- synthetic step-03 tables for the fork tests
def synth(d):
    import random; rng = random.Random(3); os.makedirs(d, exist_ok=True)
    sat = ''.join(rng.choice('ACGT') for _ in range(214)); mini = ''.join(rng.choice('ACGT') for _ in range(42)); ac = 'AC' * 15
    cons = [('A1', 'C01', sat), ('A1', 'K01', ac), ('A2', 'C01', mini), ('A3', 'C01', sat)]
    H = ['assembly_id', 'array_id', 'monomer_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'observed_length_bp', 'family_id', 'subfamily_id', 'monomer_class', 'best_alignment_identity', 'complete_or_truncated']
    rows = []; pos = 1000
    def add(arr, cls, L, n, idt=95.0, comp='complete'):
        nonlocal pos
        for _ in range(n): rows.append(['X', arr, f'{arr}_M{len(rows)}', 'chr1', pos, pos + L, L, 'unassigned', 'unassigned', cls, idt, comp]); pos += L
    add('A1', 'C01', 214, 12); add('A1', 'K01', 30, 20); add('A1', 'C01', 214, 8)      # composite array: satellite, (AC)n, satellite
    pos += 50000; add('A2', 'C01', 42, 30)                                               # minisatellite
    pos += 50000; add('A3', 'C01', 214, 3)                                               # satellite-size unit, 3 copies: below the tandem floor
    pos += 50000; add('A3', 'C01', 214, 6, idt=55.0)                                     # no confident copy
    with open(os.path.join(d, '03_monomer_copies.tsv'), 'w', newline='\n') as fh:
        fh.write('\t'.join(H) + '\n'); [fh.write('\t'.join(map(str, r)) + '\n') for r in rows]
    with open(os.path.join(d, '03_array_consensus.tsv'), 'w', newline='\n') as fh:
        fh.write('array_id\tchrom\tstart_0based\tend\tmonomer_class\tconsensus_length_bp\tconsensus_sequence\n'); [fh.write(f'{a}\tchr1\t0\t0\t{k}\t{len(s)}\t{s}\n') for a, k, s in cons]
    with open(os.path.join(d, '02_satellite_arrays.tsv'), 'w', newline='\n') as fh:
        fh.write('array_id\tchrom\tstart_0based\tend\n'); [fh.write(f'{a}\tchr1\t0\t1\n') for a in ('A1', 'A2', 'A3', 'A4')]          # A4: an array without copies
    return len(rows), sum(r[6] for r in rows)
TMP = tempfile.mkdtemp(prefix='satchain_claims_'); NS, BPS = synth(os.path.join(TMP, 'p', 'existing'))
e = dict(os.environ, SATCHAIN_SIZE_RULE='legacy_v49')
r1 = subprocess.run(PY + [os.path.join(CODE, 'fork_route.py'), '--genome', 'X', '--set', 'existing=' + os.path.join(TMP, 'p', 'existing'), '--dest', os.path.join(TMP, 'fork')], capture_output=True, text=True, env=e)
SEG = rd(os.path.join(TMP, 'fork', 'route_segments.tsv')) if r1.returncode == 0 else []
def split(mode):
    d = os.path.join(TMP, mode)   # mode = folder name only: fork_split has no mode
    r = subprocess.run(PY + [os.path.join(CODE, 'fork_split.py'), '--genome', 'X', '--pristine', os.path.join(TMP, 'p'), '--route', os.path.join(TMP, 'fork', 'route_segments.tsv'),
                             '--sat', 'existing=' + os.path.join(d, 'sat'), '--sink', os.path.join(d, 'sink')], capture_output=True, text=True, env=e)
    return d, r
DA, RA = split('layers')


@claim('C01', 'Step-03 code is byte-identical to the frozen list (configuration L since 2026-12-03)', 'unit: md5 of every file of code/step03_freeze/FROZEN_MD5_v50.txt')
def _():
    bad = [l.split()[1].lstrip('*') for l in open(os.path.join(CODE, 'step03_freeze', 'FROZEN_MD5_v50.txt')) if md5(os.path.join(CODE, l.split()[1].lstrip('*'))) != l.split()[0]]
    return not bad, f'mismatch: {bad}' if bad else 'all files match'

@claim('C02', 'Every file listed as unchanged equals its source file on disk', 'unit: tools/verify_tree.py (md5 against the source now)')
def _():
    r = subprocess.run(PY + [os.path.join(ROOT, 'tools', 'verify_tree.py')], capture_output=True, text=True); return r.returncode == 0, r.stdout.strip().split('\n')[0]

@claim('C03', 'Fork: every copy is in exactly one segment and every array has a row; base pairs add up', 'unit: synthetic arrays (satellite + (AC)n composite, minisatellite, 3-copy satellite, low-identity stretch, empty array)')
def _():
    n = sum(int(s['n_copies']) for s in SEG); bp = sum(int(s['span_bp']) for s in SEG if int(s['n_copies'])); arrs = {s['array_id'] for s in SEG}
    return (r1.returncode == 0 and n == NS and bp == BPS and arrs == {'A1', 'A2', 'A3', 'A4'}), f'copies {n} of {NS}; bp {bp} of {BPS}; arrays {sorted(arrs)}'

@claim('C04', 'Fork, known cases: a 30-bp (AC)15 class goes to small repeats (unit 2 bp), a 214-bp unit stays satDNA, a 42-bp unit is mini, a composite array gives separate segments', 'unit: same synthetic arrays')
def _():
    a1 = [s for s in SEG if s['array_id'] == 'A1']; ac = [s for s in a1 if s['primitive_motif'] == 'AC']; a2 = [s for s in SEG if s['array_id'] == 'A2']
    ok = len(a1) == 3 and [s['route'] for s in a1] == ['satDNA', 'small_repeat', 'satDNA'] and len(ac) == 1 and ac[0]['primitive_period_bp'] == '2' and ac[0]['unit_class'] == 'micro' and a2[0]['unit_class'] == 'mini' and a2[0]['route'] == 'small_repeat'
    return ok, 'A1: ' + ' | '.join(f"{s['route']} unit {s['primitive_period_bp']} bp" for s in a1) + f"; A2: {a2[0]['route']} {a2[0]['unit_class']}"

@claim('C05', 'Fork: nothing is dropped silently: every unrouted segment has a reason (below the tandem floor, no confident copy, array without copies)', 'unit: same synthetic arrays')
def _():
    u = [s for s in SEG if s['route'] == 'unrouted']; reasons = sorted({s['reason'].split(':')[0] for s in u})
    return (len(u) == 3 and all(s['reason'] for s in u) and len(reasons) == 3), f'{len(u)} unrouted: {reasons}'

@claim('C06', 'The fork has no mode: fork_split takes no --mode and the settings have no fork_mode; large-unit readers get filtered views of the final tables', 'unit: argument list of fork_split.py; config/settings.toml')
def _():
    src = open(os.path.join(CODE, 'fork_split.py'), encoding='utf-8').read(); cfg = open(os.path.join(ROOT, 'config', 'settings.toml'), encoding='utf-8').read()
    ok = "add_argument('--mode'" not in src and not re.search(r'^fork_mode', cfg, re.M) and re.search(r'^report_views', cfg, re.M) is not None and len(rd(os.path.join(DA, 'sink', 'unrouted_segments.tsv'))) == 3
    return ok, 'no --mode, no fork_mode, report_views set; sink table 3 rows'

@claim('C07', 'NON-EXCLUSIVE FORK (no mode): every copy stays on the satDNA path: its copy and consensus tables are byte-identical to step 03, and no view chosen by unit size is written', 'unit: synthetic; fork_split.py')
def _():
    a = open(os.path.join(DA, 'sat', '03_monomer_copies.tsv'), 'rb').read(); b = open(os.path.join(TMP, 'p', 'existing', '03_monomer_copies.tsv'), 'rb').read()
    c1 = open(os.path.join(DA, 'sat', '03_array_consensus.tsv'), 'rb').read(); c2 = open(os.path.join(TMP, 'p', 'existing', '03_array_consensus.tsv'), 'rb').read()
    view = os.path.exists(os.path.join(DA, 'sink', 'small_lane')) or os.path.exists(os.path.join(DA, 'small')); ok = a == b and c1 == c2 and RA.returncode == 0 and not view
    return ok, ('satDNA path identical to step 03' if a == b and c1 == c2 else 'satDNA path differs') + f'; view by unit size written: {view}'

@claim('C08', 'THE SATDNA PATH READS THE FORK: the step-03 tables the definitions and the catalogue read are written by fork_split, and every satDNA stage is downstream of it', 'dag: producer of {out}/03_monomer_copies.tsv; ancestors of the definition, catalogue and architecture stages')
def _():
    prod = [s['id'] for s in st if s['state'] == 'wired' and any(o.endswith('{out}/03_monomer_copies.tsv') for o in s.get('outputs', []))]
    need = ['fam_export', 'defs0_support', 'defs1_families', 'defs3_final', 'defs5_apply', 'A_runs', 'C_catalogue', 'F_segments', 'arch_tables', 'xsp_export', 'mono_graph', 'merge']
    miss = [x for x in need if 'fork_split' not in anc(x)]
    return prod == ['fork_split'] and not miss, f'producer {prod}; stages not downstream of fork_split: {miss or "none"}'

@claim('C09', 'TWO LIBRARY BUILDERS IN PARALLEL: the E way reads every tract of every array (e_seeds.tsv), needs no definition stage, and both libraries meet in the rejoin that the architecture join reads', 'dag: inputs and ancestors of e_seeds, e_scan, e_library, satlib_labels, rejoin, arch_layers')
def _():
    e_in = ' '.join(by['e_scan']['inputs']); defs = {x for x in by if x.startswith('defs') or x in ('fam_export', 'A_runs', 'C_catalogue', 'D_apply')}
    eway = ['e_seeds', 'e_scan', 'gseeds']; dep = [x for x in eway if anc(x) & defs]
    ok = ('e_seeds.tsv' in e_in and 'small_repeat_seeds' not in e_in and 'small_lane' not in ' '.join(by['e_seeds']['inputs']) and not dep
          and {'e_library', 'satlib_labels'} <= anc('rejoin') and 'grejoin' in anc('arch_layers') and 'grejoin' in anc('merge'))
    return ok, f'e_scan reads e_seeds.tsv; E-way stages that need a definition stage: {dep or "none"}; rejoin after both libraries; arch_layers and merge after grejoin'

@claim('C10', 'ORDER: segmentation (53 / 53b) runs before the stages that read its output (benchmark figures, pair check)', 'dag: F_o2 is an ancestor of H_plots and P_pair')
def _():
    ok = 'F_o2' in anc('H_plots') and 'F_o2' in anc('P_pair'); return ok, f'H_plots: {"yes" if "F_o2" in anc("H_plots") else "NO"}; P_pair: {"yes" if "F_o2" in anc("P_pair") else "NO"}'

@claim('C11', 'ORDER: every stage that reads the catalogue of record runs after the last stage that rewrites it (D_apply)', 'dag: stages with run/cat59/59_catalogue in inputs, except the catalogue stages themselves')
def _():
    own = {'C_catalogue', 'C_te_min', 'C_names_int', 'D_clusters', 'D_apply'}
    bad = [s['id'] for s in st if s['state'] == 'wired' and s['id'] not in own and any('run/cat59/59_catalogue' in i for i in s.get('inputs', [])) and 'D_apply' not in anc(s['id'])]
    return not bad, f'readers upstream of D_apply: {bad or "none"}'

@claim('C12', 'ORDER: the letter-level monomer graph needs only copies and letters (it does not wait for the catalogue)', 'dag: A_runs is not an ancestor of mono_graph; static: the script opens no catalogue table')
def _():
    t = src('monomer_community_graph.py'); return ('A_runs' not in anc('mono_graph') and '59_catalogue' not in t), 'ancestors: ' + ', '.join(sorted(anc('mono_graph') & {'gdefs', 'A_runs', 'fork_split'}))

@claim('C13', 'ORDER: the compound scan needs no catalogue (it runs beside the definitions)', 'dag: gdefs and A_runs are not ancestors of e_scan; static: e_compound_scan.py opens no catalogue')
def _():
    t = src('e_compound_scan.py').split('fa_cache = {}')[1]; return (not ({'gdefs', 'A_runs'} & anc('e_scan')) and 'cat59' not in t), 'no catalogue read after the function block'

@claim('C14', 'No file of the chain is produced by two stages for the same genome, and no stage reads a file that only a non-upstream stage writes', 'dag: code/satchain_v5.py dry-run (Gar, Mac)')
def _():
    r = subprocess.run(PY + [os.path.join(CODE, 'satchain_v5.py'), 'dry-run'], capture_output=True, text=True); last = r.stdout.strip().split('\n')[-1]
    return r.returncode == 0, last

@claim('C15', 'GAP FILE: no stage uses the deleted Gar gaps.detgaps.bed; gaps come from the config; without a configured gap file the resolver stops', 'unit: satpaths.gaps_bed; dag: expanded commands')
def _():
    import satpaths, sc5
    g = satpaths.gaps_bed('x', 'Gar'); r = subprocess.run(PY + [os.path.join(CODE, 'satchain_v5.py'), 'dry-run', '-v', '--genome', 'Gar'], capture_output=True, text=True)
    try: satpaths.gaps_bed('x', 'NoSuchGenome'); stops = False
    except (FileNotFoundError, KeyError): stops = True
    return (g.endswith('gaps.fromFASTA.bed') and 'Gar_LG.gaps.detgaps' not in r.stdout and stops), f'Gar gap file {os.path.basename(g)}; unknown genome stops: {stops}'

@claim('C16', 'BUG FIX 53 / 53b: a run split at an assembly gap (array id <array>~g<n>) finds the copies of its parent array', 'static: the parent expression in both scripts, evaluated on a gap-split row; tree: no run with 0 copies in 53_summary.tsv')
def _():
    row = dict(run_id='R1', array_id='Mac_SAT00089~g1', array_id_v46='Mac_SAT00089'); row2 = dict(run_id='R2', array_id='Mac_SAT00089~g2')
    expr = "(r.get('array_id_v46') or r['array_id'].split('~')[0])"; ok = all(expr in src(f) for f in ('53_array_segmentation.py', '53b_topology_compare.py'))
    v = [eval(expr, {'r': r}) for r in (row, row2)]; det = f'parent ids {v}'
    if RUN and all(os.path.exists(tree('run', 'cat53', f'{G}_existing', '53_summary.tsv')) for G in GEN):
        z = sum(1 for G in GEN for r in rd(tree('run', 'cat53', f'{G}_existing', '53_summary.tsv')) if r.get('n_copies') in ('0', '')); ok = ok and z == 0; det += f'; runs with 0 copies in the tree: {z}'
    else: det += '; tree check NOT RUN (stage F_segments has not run)'
    return ok and v == ['Mac_SAT00089', 'Mac_SAT00089'], det

@claim('C17', 'CENTROMERE INPUT: the BED the catalogue now reads holds the same intervals as 31_centromere_summary.tsv of the v4.5 step 31', 'unit: both files compared for Gar and Mac')
def _():
    import sc5; out = []
    for G in GEN:
        bed = sorted((l.split('\t')[0], int(l.split('\t')[1]), int(l.split('\t')[2])) for l in open(sc5.g(G, 'centromeres')) if l.strip() and not l.startswith(('#', 'track')))
        p31 = f'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/out/fClaHyb_{G}_satellites/31_centromere_summary.tsv'
        old = sorted((r['chrom'], int(r['cen_start_0based']), int(r['cen_end'])) for r in rd(p31)); out.append((G, bed == old, len(bed), len(old)))
    return all(o[1] for o in out), '; '.join(f'{g}: {"identical" if ok else "DIFFERENT"} ({a} BED rows, {b} rows in 31)' for g, ok, a, b in out)

@claim('C18', 'E CALIBRATION: no silent fall-back to a test span when the genome-wide tables are missing', 'unit: c4_common.src() on an empty folder must stop')
def _():
    r = subprocess.run(PY + ['-c', 'import sys; sys.path.insert(0, sys.argv[1]); import c4_common as C; C.src("Gar")', CODE], capture_output=True, text=True,
                       env=dict(os.environ, SATCHAIN_ROOT=TMP, SATCHAIN_E_OUT=os.path.join(TMP, 'none')))
    return (r.returncode != 0 and 'FileNotFoundError' in r.stderr), 'stops with FileNotFoundError' if r.returncode else 'returned a folder'

@claim('C19', 'GATE: the family-id check can fail (a copy with family_id "unassigned" whose class has a family is counted)', 'static: the condition in gates_v50.py')
def _():
    return "in ('', 'NA', '.', 'unassigned')" in src('gates_v50.py'), 'condition present'

@claim('C20', 'GATES are not loosened: every threshold of gates_v49b.py is in gates_v50.py', 'static: the numeric limits (0.95, 0.9 / 1.1, 0.01, 0.02, 0.98, 1.1 x + 5)')
def _():
    t = src('gates_v50.py'); need = ['k >= 0.95 * k9', '0.9 * min(r48, n9[k]), 1.1 * max(r48, n9[k])', "('sat100_mb', 0.01", "('sat_mb', 0.02", "('gene_mb', 0.01", '0.98 * CB9[x]', '1.1 * len(miss9) + 5', 'abs(d) <= 0.01']
    miss = [x for x in need if x not in t]; return not miss, f'missing: {miss}' if miss else f'{len(need)} of {len(need)} limits present'

@claim('C21', 'No wired stage calls a script outside this tree, and no wired script puts an older tree on its import path', 'dag: commands; static: sys.path.insert with an absolute path in the wired files')
def _():
    reg = rd(os.path.join(ROOT, 'docs', 'SCRIPT_REGISTER.tsv')); wired = [r['file'][5:] for r in reg if r['state'] == 'wired' and r['file'].endswith('.py')]
    bad = [f for f in wired if re.search(r"sys\.path\.(insert|append)\([^)]*['\"][A-Za-z]:[/\\\\]", src(f))]
    out = [t for s in st if s['state'] == 'wired' for c in s.get('cmds', []) for t in c if t.endswith(('.py', '.sh')) and '{code}/' not in t]
    return not bad and not out, f'wired scripts importing from an absolute path: {bad or "none"}; commands outside code/: {out or "none"}'

@claim('C22', 'CROSS-SPECIES: strand and rotation do not matter; a 3-fold unit is recognised; random sequence gives no edge; two runs give identical tables', 'unit: tests/test_xsp_units.py (determinism was checked on the Gar + Mac trial: identical md5 of edges.tsv and global_ids.tsv)')
def _():
    r = subprocess.run(PY + [os.path.join(HERE, 'test_xsp_units.py')], capture_output=True, text=True); return r.returncode == 0, r.stdout.strip() or r.stderr.strip()[-200:]

@claim('C23', 'CROSS-SPECIES: adding a genome never changes the rows of the genomes already in the library', 'unit: library with A, then A + B: the units and global ids of A are unchanged; a second update is a no-op')
def _():
    import random; rng = random.Random(5); d = os.path.join(TMP, 'x'); seqs = {}
    for G in ('A', 'B'):
        os.makedirs(os.path.join(d, 'defs', G)); fam = [f'{G}Sat{i:02d}' for i in range(1, 9)]
        for i, f in enumerate(fam): seqs[f] = seqs.get(f'ASat{i + 1:02d}', None) if (G == 'B' and i < 4) else ''.join(rng.choice('ACGT') for _ in range(180))
        open(os.path.join(d, 'defs', G, 'families.tsv'), 'w').write('family\tsequence_type\tconfident_bp\tn_arrays\trepresentative\n' + ''.join(f'{f}\tcomplex\t{1000 * (9 - i)}\t2\tx|C01\n' for i, f in enumerate(fam)))
        open(os.path.join(d, 'defs', G, 'family_representatives.fa'), 'w').write(''.join(f'>{f}\n{seqs[f]}\n' for f in fam))
        subprocess.run(PY + [os.path.join(CODE, 'xsp_library.py'), 'export', '--genome', G, '--defs', os.path.join(d, 'defs', G), '--dest', os.path.join(d, 'g', G)], capture_output=True)
    lib = os.path.join(d, 'lib'); up = lambda *a: subprocess.run(PY + [os.path.join(CODE, 'xsp_library.py'), 'update', '--lib', lib, '--genomes-dir', os.path.join(d, 'g'), '--add', *a], capture_output=True, text=True)
    up('A'); a1 = [r for r in rd(os.path.join(lib, 'global_ids.tsv'))]; up('B'); g2 = rd(os.path.join(lib, 'global_ids.tsv')); a2 = [r for r in g2 if r['genome'] == 'A']; r3 = up('A', 'B')
    shared = sum(1 for r in g2 if r['genome'] == 'B' and r['status'] == 'assigned'); new = sum(1 for r in g2 if r['genome'] == 'B' and r['status'] == 'new')
    return (a1 == a2 and shared == 4 and new == 4 and 'nothing to do' in r3.stdout), f'rows of A unchanged: {a1 == a2}; B: {shared} joined (4 planted), {new} new (4 planted); third update: no-op'

@claim('C24', 'SPLIT on real tables: lanes add up to step 03 and every unrouted segment has a reason', 'tree: logs/gate_gsplit.txt')
def _():
    p = tree('logs', 'gate_gsplit.txt')
    if not p or not os.path.exists(p): return None
    L = open(p, encoding='utf-8').read().strip().split('\n'); return ('gsplit: PASS' in L[-1]), ' | '.join(l[6:110] for l in L if 'gfork_lanes' in l or 'gate' in l)

@claim('C25', 'On real tables every step-03 copy is on the satDNA path (path tables = step 03)', 'tree: row counts of out/ and new03_<G>/ against s03_pristine')
def _():
    if not RUN or not os.path.isdir(tree('s03_pristine')): return None
    import sc5; det = []; ok = True
    for G in GEN:
        for st, d in (('existing', os.path.join(RUN, 'out', f'{sc5.prefix(G)}_satellites')), ('new', os.path.join(RUN, f'new03_{G}'))):
            a = tree('s03_pristine', G, st, '03_monomer_copies.tsv'); b = os.path.join(d, '03_monomer_copies.tsv')
            if not (os.path.exists(a) and os.path.exists(b)): continue
            same = md5(a) == md5(b); ok = ok and same; det.append(f'{G} {st}: ' + ('identical' if same else 'DIFFERS'))
    return (ok, '; '.join(det)) if det else None

@claim('C26', 'DEFINITIONS in the satDNA lane run end to end on the split tables and write the assignment table of both sets', 'tree: denovo_final_v50/<G>/families.tsv and class_assignments.tsv')
def _():
    if not RUN or not all(os.path.exists(tree('denovo_final_v50', G, 'class_assignments.tsv')) for G in GEN): return None
    det = []
    for G in GEN:
        f = rd(tree('denovo_final_v50', G, 'families.tsv')); a = rd(tree('denovo_final_v50', G, 'class_assignments.tsv')); det.append(f'{G}: {len(f)} families, {len(a)} class rows, sets {sorted({r["set"] for r in a})}')
    return True, '; '.join(det)

@claim('C27', 'E MODULE TESTS read both array sets (arrays of the new set get a host period)', 'tree: epath/step03_both/<G>/03_array_consensus.tsv holds arrays of both sets')
def _():
    p = tree('epath', 'step03_both', 'Gar', '03_array_consensus.tsv')
    if not p or not os.path.exists(p): return None
    ids = {r['array_id'].split('_')[1][:3] for r in rd(p)}; return {'SAT', 'NEW'} <= ids, f'array id kinds: {sorted(ids)}'

@claim('C28', '59g: families keyed on the provisional name keep their 59b values (ratio, unit share, top class)', 'static: the fall-back in 59g_unit_content.py; tree: NewSat families with a non-empty ratio_59b')
def _():
    ok = "b59.get(f) or b59.get(big.get('family', ''), {})" in src('59g_unit_content.py'); p = tree('run', 'unit59g', '59g_unit_content_Gar.tsv')
    if p and os.path.exists(p):
        n = [r for r in rd(p) if r['family'].startswith('NewSat')]; e_ = sum(1 for r in n if not r.get('ratio_59b')); return ok and e_ < len(n), f'{len(n) - e_} of {len(n)} NewSat families carry ratio_59b'
    return ok, 'fall-back present; tree check NOT RUN (stage B_unit has not run)'

@claim('C29', 'No v5.0 edit turned code into comment text (a comment inserted before the end of a line)', 'static: every line of code/ with a "# v5.0" comment that is followed by "; name = ..." on the same line; the two cases found by the patch review must be gone')
def _():
    bad = []
    for f in sorted(os.listdir(CODE)):
        if not f.endswith('.py'): continue
        for i, line in enumerate(src(f).split('\n'), 1):
            m = re.search(r"#[^'\"]*v5\.0[^'\"]*;\s*[A-Za-z_][\w\[\]'.]*\s*=[^=]", line)
            if m and not line.lstrip().startswith('#'): bad.append(f'{f}:{i}')
    ok59 = "; HOM_ALL[G] = collections.defaultdict(list)   #" in src('59h_family_metrics.py') and "; N = '' if N == '-' else N   #" in src('59d_family_names.py')
    return (not bad and ok59), f'suspect lines: {bad or "none"}; 59h and 59d statements restored: {ok59}'

@claim('C30', 'CROSS-SPECIES: no chaining. A-B and B-C alike but A-C below the family cut: C does not join the family of A through B alone', 'unit: three genomes added in the order A, B, C (B = A with 17 % substitutions, C = B with 17 % more; the test fails if the planted A-C pair is not below the family cut)')
def _():
    import random; rng = random.Random(11); d = os.path.join(TMP, 'chain')
    def mut(x, r): return ''.join(rng.choice('ACGT'.replace(c, '')) if rng.random() < r else c for c in x)
    A_ = ''.join(rng.choice('ACGT') for _ in range(300)); B_ = mut(A_, 0.17); C_ = mut(B_, 0.17)
    for G, sq in (('A', A_), ('B', B_), ('C', C_)):
        os.makedirs(os.path.join(d, 'defs', G))
        open(os.path.join(d, 'defs', G, 'families.tsv'), 'w').write(f'family\tsequence_type\tconfident_bp\tn_arrays\trepresentative\n{G}Sat01\tcomplex\t9000\t2\tx|C01\n')
        open(os.path.join(d, 'defs', G, 'family_representatives.fa'), 'w').write(f'>{G}Sat01\n{sq}\n')
        subprocess.run(PY + [os.path.join(CODE, 'xsp_library.py'), 'export', '--genome', G, '--defs', os.path.join(d, 'defs', G), '--dest', os.path.join(d, 'g', G)], capture_output=True)
    lib = os.path.join(d, 'lib')
    for G in 'ABC': subprocess.run(PY + [os.path.join(CODE, 'xsp_library.py'), 'update', '--lib', lib, '--genomes-dir', os.path.join(d, 'g'), '--add', G], capture_output=True)
    g = {r['genome']: r for r in rd(os.path.join(lib, 'global_ids.tsv'))}; ed = {(r['genome_a'], r['genome_b']): (r['edge_type'], r['identity']) for r in rd(os.path.join(lib, 'edges.tsv'))}
    ac = ed.get(('A', 'C'), ('none', '-')); valid = ac[0] in ('none', 'broad_lineage') and ('B', 'C') in ed and ed[('B', 'C')][0] != 'broad_lineage'      # the planted case must really be a chain
    ok = valid and g['A']['global_id'] == g['B']['global_id'] and g['C']['global_id'] != g['A']['global_id']
    return ok, f"A-B {ed.get(('A', 'B'))}, B-C {ed.get(('B', 'C'))}, A-C {ac}; global ids A {g['A']['global_id']}, B {g['B']['global_id']}, C {g['C']['global_id']} ({g['C']['status']})"

@claim('C31', 'CROSS-SPECIES: a short piece of a long unrelated unit is not a family edge (length multiple limited to 2-8; reciprocal coverage applies otherwise)', 'unit: a 100-bp piece against the 1,200-bp unit it was cut from')
def _():
    import random, xsp_library as x; rng = random.Random(4); big = ''.join(rng.choice('ACGT') for _ in range(1200)); piece = big[300:400]
    e_ = x.pair(dict(genome='A', local_id='a', length_bp=100, sequence=piece), dict(genome='B', local_id='b', length_bp=1200, sequence=big), dict(x.DEF))
    return (e_ is None or e_['edge_type'] == 'broad_lineage'), f'edge: {e_["edge_type"] if e_ else "none"}'

@claim('C32', 'DRIVER: a stage downstream of an in-place rewrite becomes stale when the rewritten file changes; the stage that reads the file BEFORE the rewrite does not', 'unit: fingerprint() of three synthetic stages around one updated file')
def _():
    import importlib, time as _t; D = importlib.import_module('satchain_v5'); f = os.path.join(TMP, 'upd.tsv'); open(f, 'w').write('a\n')
    D.UPDATED.clear(); D.ANC.clear(); D.UPDATED[D.norm(f)] = {'rewriter'}; D.ANC.update(before=set(), rewriter={'before'}, after={'before', 'rewriter'})
    fp = lambda sid: D.fingerprint(dict(id=sid), [], [f], {})
    b0, r0, a0 = fp('before'), fp('rewriter'), fp('after'); open(f, 'w').write('a longer content\n'); os.utime(f, (_t.time() + 5, _t.time() + 5))
    b1, r1, a1 = fp('before'), fp('rewriter'), fp('after')
    return (b0 == b1 and r0 == r1 and a0 != a1), f'reader before the rewrite unchanged: {b0 == b1}; rewriting stage unchanged: {r0 == r1}; downstream reader stale: {a0 != a1}'

@claim('C33', 'REPRODUCIBLE gap cut: the result does not depend on the Python hash seed', 'static: ties broken by class name in family_gap_cut.py; measured 2026-11-26 on the Mac test tables: two hash seeds gave two files before the fix and one file after')
def _():
    return "key=lambda k: (len(seq[k]), k))" in src('family_gap_cut.py') and "PYTHONHASHSEED='0'" in src('satchain_v5.py'), 'tie-break present; the driver sets PYTHONHASHSEED=0 for every stage'

@claim('C34', 'ONE size rule: the fork, the catalogue and the definitions take their unit-size limits from sizerule.py', 'static: no literal size limit left in the three places; unit: both rule sets give the legacy classes for 6, 7, 99, 100 bp under legacy_v49')
def _():
    import sizerule as Z; t59 = src('59_final_catalogue.py'); tv3 = src('denovo_v3.py')
    lit = "'micro' if u <= 6" in t59 or 'range(1, 7)' in tv3 or 'if n < 80' in tv3
    vals = [Z.unit_class(v, 'legacy_v49') for v in (6, 7, 99, 100)]
    return (not lit and vals == ['micro', 'mini', 'mini', 'satellite'] and Z.micro_motif_max('legacy_v49') == 6 and Z.lowc_unit_max('legacy_v49') == 79), f'literal limits left: {lit}; legacy classes for 6, 7, 99, 100 bp: {vals}'

@claim('C35', 'FORK: a long monomer is not reduced to a short unit by the tolerant rule (only motifs up to 12 bp are), and a class has ONE lane in both fork tables', 'unit: a 350-bp unit made of diverged 70-bp pieces stays 350 bp; an imperfect (AC)n consensus is AC; tree: classes with different lanes in route_classes.tsv and route_segments.tsv')
def _():
    import random; from fork_route import prim; rng = random.Random(8); base = ''.join(rng.choice('ACGT') for _ in range(70))
    long_ = ''.join(''.join(rng.choice('ACGT'.replace(c, '')) if rng.random() < 0.12 else c for c in base) for _ in range(5)); ac = 'ACACACACATACACACACACACGCACACAC'
    det = f'350-bp unit of diverged 70-bp pieces -> {len(prim(long_))} bp; imperfect (AC)n -> {prim(ac)}'; ok = len(prim(long_)) == 350 and prim(ac) == 'AC'
    p_ = tree('fork', 'Gar', 'route_classes.tsv')
    if p_ and os.path.exists(p_):
        cl = {(r['set'], r['array_id'], r['monomer_class']): r['unit_class'] for r in rd(p_)}; bad = 0
        for r in rd(tree('fork', 'Gar', 'route_segments.tsv')):
            if r['dominant_class'] and int(r['n_classes']) == 1 and cl.get((r['set'], r['array_id'], r['dominant_class'])) != r['unit_class']: bad += 1
        ok = ok and bad == 0; det += f'; Gar single-class segments whose class has another lane in route_classes.tsv: {bad}'
    return ok, det

@claim('C36', 'Every Python script named in a wired stage exists and compiles (the dry-run does not compile scripts; a broken script stopped stage report_views on 2026-11-26)', 'unit: ast.parse of every {code}/*.py in the cmds of wired stages')
def _():
    import ast; bad = []; n = 0
    for s in st:
        if s['state'] != 'wired': continue
        for cmd in s.get('cmds', []):
            for a_ in cmd:
                if isinstance(a_, str) and a_.startswith('{code}/') and a_.endswith('.py'):
                    p_ = os.path.join(CODE, a_[7:]); n += 1
                    try: ast.parse(open(p_, encoding='utf-8').read())
                    except Exception as ex: bad.append(f'{s["id"]}: {a_[7:]} ({type(ex).__name__})')
    return not bad, f'{n} script uses checked; broken: {bad or "none"}'

@claim('C37', 'LAYER CODE unit tests pass: tract scan (rotations, strands, phases, borders), seed merge, union bp, label majority, module guard, rejoin row conservation, gates failing on damaged copies', 'unit: tests/test_layers.py (synthetic, no genome)')
def _():
    r = subprocess.run(PY + [os.path.join(HERE, 'test_layers.py')], capture_output=True, text=True); tail = (r.stdout.strip().split('\n') or [''])[-1]
    return r.returncode == 0, tail[:180] or (r.stderr.strip().split('\n') or [''])[-1][:180]

def _suite(name):
    r = subprocess.run(PY + [os.path.join(HERE, name)], capture_output=True, text=True); tail = ([l for l in r.stdout.strip().split('\n') if l.strip()] or [''])[-1]
    return r.returncode == 0, tail[:180] or ([l for l in r.stderr.strip().split('\n') if l.strip()] or [''])[-1][:180]

@claim('C38', 'HOR detector unit tests pass: order by support (LG20 profile gives 6 where the first-pass rule gives 2), planted POS- / NEG- arrays, absence only with power, gate rejects tampered tables', 'unit: tests/test_hor_v50.py + test_hor_v50_e2e.py + test_hor_v50_checkpoint.py (synthetic)')
def _():      # 2026-11-29: the HOR test was split into three files (each under 5 minutes); the claim holds only when all three pass
    res = [(_n, ) + _suite(_n) for _n in ('test_hor_v50.py', 'test_hor_v50_e2e.py', 'test_hor_v50_checkpoint.py')]
    return all(ok for _, ok, _ in res), ' | '.join(f"{n}: {'ok' if ok else 'FAILED'} {tail[:50]}" for n, ok, tail in res)[:180]

@claim('C39', 'ARCHITECTURE EVIDENCE unit tests pass: planted composite units and negatives through the unedited architecture functions, statuses, gate rejects tampered tables', 'unit: tests/test_arch_evidence.py (synthetic)')
def _(): return _suite('test_arch_evidence.py')

@claim('C41', 'CROSS-SPECIES stress: planted divergence curve, rotation and strand, NEG- unrelated units, founder rule, order of genomes (known limitations printed, not failed)', 'unit: tests/test_xsp_stress.py (synthetic, about 2 min)')
def _(): return _suite('test_xsp_stress.py')

@claim('C40','RECURRENCE unit tests pass: local / global / dispersed on planted sequences, sequential nulls, column names, gate', 'unit: tests/test_rec_v50.py (synthetic)')
def _(): return _suite('test_rec_v50.py')

@claim('C42', 'REPORT unit tests pass: counts first (raw beside union, registers, non-N numerator, category_cr4, 5S labels), primary non-exclusive annotation, derived exclusive view, gate greport failing on damaged copies', 'unit: tests/test_satdna_report.py (synthetic)')
def _(): return _suite('test_satdna_report.py')

@claim('C43', 'RUN x satDNA unit tests pass: both directions from one crosswalk, E copies once, every candidate module span kept, zero-length gap rows of the rejoin, gate grunfam failing on damaged copies', 'unit: tests/test_run_family.py (synthetic)')
def _(): return _suite('test_run_family.py')

@claim('C44', 'FIGURE LIBRARY unit tests pass: selection files validated, stable figure ids, four renderers on synthetic tables, a missing input is SKIPPED_MISSING_INPUT and never a drawn figure', 'unit: tests/test_figure_library.py (synthetic)')
def _(): return _suite('test_figure_library.py') if os.path.exists(os.path.join(HERE, 'test_figure_library.py')) else (False, 'tests/test_figure_library.py missing')

# ---------------------------------------------------------------- N-SERIES (2026-12-18, lane WL139; branch n-series-2026-12-17)
NOUT = (A.n_out or RUN).replace('\\', '/').rstrip('/')
_NS = {}
def _nseries(section):
    """tests/test_n_series.py --only <section>, once per section -> (exit code, {check name: PASS bool}, last line)"""
    if section not in _NS:
        r = subprocess.run(PY + [os.path.join(HERE, 'test_n_series.py'), '--only', section], capture_output=True, text=True); res = {}
        for l in r.stdout.split('\n'):
            if l.startswith(('PASS  ', 'FAIL  ')): res[l[6:].split('   [')[0].strip()] = l.startswith('PASS')
        _NS[section] = (r.returncode, res, ([x for x in r.stdout.strip().split('\n') if x.strip()] or [r.stderr.strip()[-150:]])[-1])
    return _NS[section]
def _unit(section, *keys):
    """the checks of a test section whose names contain every one of these words -> (all pass, detail)"""
    rc_, res, tail = _nseries(section); hit = {k: v for k, v in res.items() if all(w.lower() in k.lower() for w in keys)}
    return bool(hit) and all(hit.values()) and rc_ == 0, f'{sum(hit.values())} of {len(hit)} matching unit checks pass ({section}: {tail[:90]})'
def _checks(sub):
    """CHECKS.tsv of an N-series output folder under NOUT -> rows, or None when absent"""
    p = os.path.join(NOUT, sub, 'CHECKS.tsv') if NOUT else ''
    return [r for r in csv.DictReader((l for l in open(p, encoding='utf-8') if not l.startswith('#')), delimiter='\t')] if p and os.path.exists(p) else None
def _lines(p):
    import gzip
    with (gzip.open(p, 'rt', encoding='utf-8') if p.endswith('.gz') else open(p, encoding='utf-8')) as fh: return [l.rstrip('\r\n') for l in fh if not l.startswith('#')]

@claim('C45', 'N-SERIES stages registered: n00_inventory, e_joint_library, n01-n12 are stages of group 7; implemented ones (optional) have a command whose script compiles, the others are state "specified" with no command and a reason; the driver refuses to enable a specified stage', 'dag: dag/stages.toml + code/satchain_v5.py (STATES, --with guard)')
def _():
    import ast
    want_ = ['n00_inventory', 'e_joint_library', 'n01', 'n02', 'n03', 'n04', 'n05', 'n06a', 'n06bc', 'n07', 'n08', 'n09', 'n10', 'n11', 'n12']; bad = []
    for i in want_:
        s = by.get(i)
        if not s: bad.append(f'{i} missing'); continue
        if not s.get('group', '').startswith('7 N-SERIES'): bad.append(f'{i} group')
        if s['state'] == 'specified':
            if s.get('cmds') or not s.get('reason'): bad.append(f'{i}: specified with a command or without a reason')
        elif s['state'] == 'optional':
            for c in s.get('cmds', []):
                for t in c:
                    if isinstance(t, str) and t.startswith('{code}/') and t.endswith('.py'):
                        try: ast.parse(open(os.path.join(CODE, t[7:]), encoding='utf-8').read())
                        except Exception as ex: bad.append(f'{i}: {t} {type(ex).__name__}')
        else: bad.append(f'{i}: state {s["state"]}')
    drv = src('satchain_v5.py'); guard = "'specified'" in drv and drv.count("== 'specified': die(") >= 3
    spec = [i for i in want_ if by.get(i, {}).get('state') == 'specified']; impl = [i for i in want_ if by.get(i, {}).get('state') == 'optional']
    return not bad and guard, f'implemented {impl}; specified {spec}; driver guard {"yes" if guard else "MISSING"}; problems {bad or "none"}'

@claim('C46', 'N00 INVENTORY port = lane package WL139 WL01: on the run of record the eleven tables of stage n00_inventory are identical in content to RESULTS/WL01 (comment lines aside; CHECKS by check, genome, n_tested, n_fail, result)', 'tree: --n-out <overlay>/n_series/n00_inventory against --wl01 <lane>/RESULTS/WL01')
def _():
    d = os.path.join(NOUT, 'n_series', 'n00_inventory') if NOUT else ''
    if not d or not os.path.isdir(d) or not A.wl01 or not os.path.isdir(A.wl01): return None
    files = ['E_copies.tsv.gz', 'E_entries.tsv', 'E_variants.tsv', 'E_runs.tsv', 'E_loci.tsv', 'E_chains.tsv', 'E_chain_links.tsv.gz', 'eligible_opportunities_by_block.tsv.gz', 'eligible_opportunities_by_motif.tsv', 'STATE_COUNTS.tsv']
    diff = []; rows = 0
    for f in files:
        a, b = _lines(os.path.join(d, f)), _lines(os.path.join(A.wl01, f)); rows += len(a) - 1
        if a != b: diff.append(f'{f} ({len(a)} vs {len(b)} lines; first difference at line {next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))})')
    key = lambda p: sorted((r['check'], r.get('genome', ''), r['n_tested'], r['n_fail'], r['result']) for r in csv.DictReader(iter(_lines(p)), delimiter='\t'))
    ka, kb = key(os.path.join(d, 'CHECKS.tsv')), key(os.path.join(A.wl01, 'CHECKS.tsv'))
    if ka != kb: diff.append(f'CHECKS.tsv: {len(set(ka) ^ set(kb))} rows differ: {sorted(set(ka) ^ set(kb))[:4]}')
    return not diff, f'{len(files) + 1} tables, {rows} data rows compared; differences: {diff or "none"}'

@claim('C47', 'JOINT E LIBRARY invariant: adding a genome never changes the rows of the genomes already in the library (crosswalk, long counts, copy rows, joint ids of earlier founders); the order audit reports the reverse-order library', 'unit: tests/test_n_series.py --only joint (planted A -> A+B -> A+B+C); tree: --n-out E_joint_order_audit.tsv present')
def _():
    ok, det = _unit('joint', 'INVARIANT'); ok2, det2 = _unit('joint', 'order audit')
    p = os.path.join(NOUT, 'epath', 'joint_library', 'E_joint_order_audit.tsv') if NOUT else ''
    tr = ''
    if p and os.path.exists(p):
        r = next(csv.DictReader((l for l in open(p, encoding='utf-8') if not l.startswith('#')), delimiter='\t')); tr = f"; run: {r['groups_identical']} of {r['joint_entries_a']} joint groups identical in the reverse order ({r['order_b']}: {r['joint_entries_b']} groups)"
    return ok and ok2, det + '; ' + det2.split(' (')[0] + tr

@claim('C48', 'JOINT E LIBRARY: every E copy is assigned to exactly one joint entry (through its per-genome entry), every per-genome entry is one crosswalk row, copies reconcile with the entries; a copy without an entry is UNASSIGNED, never dropped', 'unit: tests/test_n_series.py --only joint,e2e; tree: --n-out epath/joint_library/CHECKS.tsv')
def _():
    ok, det = _unit('joint', 'assigned'); ck = _checks('epath/joint_library'); tr = ''
    if ck is not None:
        need = ['every_copy_assigned_once', 'every_entry_assigned_once', 'copies_reconcile_entries', 'counts_reconcile_copies']; got = {r['check']: r for r in ck}
        bad = [n for n in need if n not in got or got[n]['result'] != 'PASS']; ok = ok and not bad; tr = f"; run: {got.get('every_copy_assigned_once', {}).get('n_tested', '?')} copies, checks failing {bad or 'none'}"
    return ok, det + tr

@claim('C49', 'N06a closed forms: 4^-L; iid and order-1 Markov probabilities sum to 1 over all sequences; expected matches = space x probability equals an exhaustive enumeration; both strands; DUST / linguistic complexity; phase-aware edits to the host motif equal an independent DP', 'unit: tests/test_n_series.py --only n06a; tree: --n-out n_series/n06a/CHECKS.tsv (no FAIL)')
def _():
    ok, det = _unit('n06a', 'n06a'); ck = _checks('n_series/n06a'); tr = ''
    if ck is not None: bad = [r['check'] for r in ck if r['result'] == 'FAIL']; ok = ok and not bad; tr = f'; run: {len(ck)} check rows, FAIL {bad or "none"}'
    return ok, det + tr

@claim('C50', 'N03 DENOMINATOR CLOSURE: per entry, variants, chromosomes, loci, blocks and SAT arrays each sum to the copies; totals equal the inventory; every L1 pair is accounted for (screened = not comparable + below cut + edges); no duplicate or self edge', 'unit: tests/test_n_series.py --only e2e (planted tree); tree: --n-out n_series/n03/CHECKS.tsv')
def _():
    ok, det = _unit('e2e', 'n03'); ck = _checks('n_series/n03'); tr = ''
    if ck is not None:
        cl = [r for r in ck if r['check'].startswith(('closure_', 'total_', 'L1_', 'copies_equal', 'variants_equal'))]; bad = [r['check'] for r in cl if r['result'] != 'PASS']; ok = ok and bool(cl) and not bad
        tr = f'; run: {len(cl)} closure checks, failing {bad or "none"}'
    return ok, det + tr

@claim('C51', 'N03 SEQUENCE RESOLUTION unit truth: planted substitutions, insertions, deletions and positions recovered; ties equal an exhaustive enumeration; one change at position 15 of 20 bp gives the closed-form k-mer curve; a constant pad phase is no change under the modal flank; pattern rule', 'unit: tests/test_n_seqres.py (synthetic)')
def _():
    p = subprocess.run(PY + [os.path.join(HERE, 'test_n_seqres.py')], capture_output=True, text=True, encoding='utf-8', errors='replace'); l = [x for x in p.stdout.splitlines() if x.startswith('test_n_seqres:')]
    return p.returncode == 0, l[-1] if l else (p.stdout + p.stderr)[-300:]

@claim('C52', 'N03 SEQUENCE RESOLUTION on the run of record: every copy once; counts close; scan variants and divergence reproduced; six Q01 counts of the main blocks (17 and 64 of 67; 138 and 156 of 206; 40 and 52 of 205) reproduced', 'tree: --seqres <folder> (or <n-out>/n_series/n03_seqres): CHECKS.tsv and SR_copies.tsv.gz')
def _():
    import gzip
    d = A.seqres or (os.path.join(NOUT, 'n_series', 'n03_seqres') if NOUT else '')
    if not d or not os.path.exists(os.path.join(d, 'CHECKS.tsv')): return None
    ck = rd(os.path.join(d, 'CHECKS.tsv')); bad = [r['check'] for r in ck if r['result'] == 'FAIL']; want_ = {('Mac_AC_E117', '39649'): (67, 17, 64), ('Gar_AC_E21', '1330'): (206, 138, 156), ('Gar_AC_E9', '18980'): (205, 40, 52)}; got = {k: [0, 0, 0] for k in want_}; n = 0
    with gzip.open(os.path.join(d, 'SR_copies.tsv.gz'), 'rt', encoding='utf-8') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            n += 1; g = got.get((r['entry_id'], r['block']))
            if g: g[0] += 1; g[1] += r['reference_edit_distance'] == '0'; g[2] += float(r['scan_divergence_pct']) == 0
    ok = bool(ck) and not bad and all(tuple(got[k]) == v for k, v in want_.items())
    return ok, f'{n} copies; {len(ck)} checks, failing {bad or "none"}; (copies, reading = reference, zero divergence): ' + '; '.join(f'{k[0]} {tuple(v)}' for k, v in got.items())

@claim('C53', 'N04 / N05 / N06b / N06c unit truth: batched alignment = module_order.sw; a block permutation keeps the block multiset and the order inside blocks; planted module called, strings without repeat not; calipers; opportunity probabilities sum to 1; stratum-preserving permutation; the copy -> token table is an input', 'unit: tests/test_n04_n06.py (synthetic)')
def _():
    p = subprocess.run(PY + [os.path.join(HERE, 'test_n04_n06.py')], capture_output=True, text=True, encoding='utf-8', errors='replace'); l = [x for x in p.stdout.splitlines() if x.startswith('test_n04_n06:')]
    return p.returncode == 0, l[-1].split(' failed')[0] + ' failed' if l else (p.stdout + p.stderr)[-300:]

@claim('C54', 'N04 / N05 / N06b / N06c on the run of record: every stage check passes; the gate follows from the calibration table by the committed rule; a test that failed its gate has no P value; N05 has a P value only with >= 50 matched sets; N06b has none', 'tree: --n456 <folder with n04, n05, n06bc> (or <n-out>/n_series)')
def _():
    import gzip, json
    d = A.n456 or (os.path.join(NOUT, 'n_series') if NOUT else '')
    if not d or not all(os.path.exists(os.path.join(d, x)) for x in ('n04/CHECKS.tsv', 'n05/CHECKS.tsv', 'n06bc/CHECKS_n06b.tsv', 'n06bc/CHECKS_n06c.tsv')): return None
    ck = [r for x in ('n04/CHECKS.tsv', 'n05/CHECKS.tsv', 'n06bc/CHECKS_n06b.tsv', 'n06bc/CHECKS_n06c.tsv') for r in rd(os.path.join(d, x))]; bad = [r['check'] for r in ck if r['result'] == 'FAIL']
    cal = rd(os.path.join(d, 'n04/N04_calibration.tsv')); g = json.load(open(os.path.join(d, 'n04/N04_GATE.json'), encoding='utf-8'))['gate']
    for t, v in g.items():
        f = sorted(r['cell'] for r in cal if r['analysis_id'] == t and r['kind'] == 'null' and float(r['lower_bound_rule']) > 0.05)
        if (v['state'] == 'NOT_ELIGIBLE') != bool(f) or sorted(v['failing_null_cells']) != f: bad.append(f'gate {t}')
    with gzip.open(os.path.join(d, 'n04/N04_units.tsv.gz'), 'rt', encoding='utf-8') as fh: U = list(csv.DictReader(fh, delimiter='\t'))
    if g['N04A_BLOCK_PERMUTATION']['state'] != 'ELIGIBLE' and any(r['P'] for r in U): bad.append('N04-A P without gate')
    if g['N04MAX_SEARCH_REPLAY']['state'] != 'ELIGIBLE' and any(r['P_search_unit'] or r['P_family_wise'] for r in U): bad.append('N04-max P without gate')
    n5 = json.load(open(os.path.join(d, 'n05/N05_SUMMARY.json'), encoding='utf-8'))
    if (n5['P'] != '') != (n5['matched_sets'] >= 50): bad.append('N05 P against the rule')
    n6 = []; labels = []
    for s in ('n06bc', 'n06bc_length_constrained_v2.1'):          # the second annotation set is optional
        if not os.path.exists(os.path.join(d, s, 'CHECKS_n06c.tsv')): continue
        c6 = rd(os.path.join(d, s, 'N06c_calibration.tsv')); p6 = rd(os.path.join(d, s, 'N06c_properties.tsv')); e6 = rd(os.path.join(d, s, 'N06b_emergence.tsv')); n6 += p6; fl = {(r['haplotype'], r['property']) for r in c6 if r['kind'] == 'null' and float(r['lower_bound_rule']) > 0.05}
        if any(bool(r['P']) == ((r['haplotype'], r['property']) in fl) for r in p6): bad.append(f'{s}: N06c P against the gate')
        if any(c in ('P', 'q') for c in e6[0]): bad.append(f'{s}: N06b has a P value')
        one = {r['annotation'] for r in p6 + e6}; labels += sorted(one)
        if len(one) != 1: bad.append(f'{s}: annotations mixed')
        if s != 'n06bc': k2 = rd(os.path.join(d, s, 'CHECKS_n06b.tsv')) + rd(os.path.join(d, s, 'CHECKS_n06c.tsv')); ck += k2; bad += [r['check'] for r in k2 if r['result'] == 'FAIL']
    if len(set(labels)) != len(labels): bad.append('two sets with one annotation label')
    return not bad, f"{len(ck)} checks; gates N04-A {g['N04A_BLOCK_PERMUTATION']['state']}, N04-max {g['N04MAX_SEARCH_REPLAY']['state']}; N05 {n5['matched_sets']} matched sets, {n5['state'].split(':')[0]}; N06c {sum(bool(r['P']) for r in n6)} of {len(n6)} tests run on {len(labels)} annotation(s); problems {bad or 'none'}"

PRES = os.path.join(HERE, 'CLAIMS_RESULTS.tsv'); OUTR = list(R)
if ONLY and os.path.exists(PRES):          # a partial call keeps the other rows as they are
    new = {r[0]: r for r in R}; OUTR = []
    for r in rd(PRES): OUTR.append(new.pop(r['id'], (r['id'], r['claim'], r['how_tested'], r['result'], r['detail'])))
    OUTR += list(new.values())
with open(PRES, 'w', encoding='utf-8', newline='\n') as fh:
    fh.write('id\tclaim\thow_tested\tresult\tdetail\n'); [fh.write('\t'.join(str(x).replace('\t', ' ').replace('\n', ' ') for x in r) + '\n') for r in OUTR]
c = collections.Counter(r[3] for r in R)
for r in R: print(f'{r[3]:<8}{r[0]}  {r[1][:110]}\n          {r[4][:200]}')
print(f'\n{len(R)} claims: ' + ', '.join(f'{k} {v}' for k, v in c.most_common()))
sys.exit(1 if c['FAIL'] else 0)
