#!/usr/bin/env python3
"""tests/test_arch_min_locus_bp.py (SatChain v5.0; 2026-12-01, lane DRIVERREQ; limit of receipt WIRING: "--min-locus-bp has no end-to-end
fixture"): code/array_architecture.py run as a command on a SYNTHETIC run tree (a toy genome config, a hand-written run catalogue,
empty annotation layers; no genome FASTA is read: --no-kmer). The argument sets the run bp a locus needs to enter the tables: the
default is the 10,000 bp of the table of record; stage rec_loci_B passes settings rec_phase_b_min_locus_bp (0) for recurrence phase B.
  NEG- M01 default floor: the 12,000-bp and the 10,000-bp locus are kept (>=), the 9,999-bp and the 3,000-bp locus are dropped;
           thresholds.tsv states MIN_LOCUS_BP = 10000
  POS- M02 --min-locus-bp 0: every locus that holds a run is kept, the small ones with their features; thresholds.tsv states 0;
           the loci of the default call have the same rows (the floor selects loci, it changes no measured column)
  POS- M03 --min-locus-bp 5000: 3 loci (the floor is the argument, not two fixed states)
  NEG- M04 the folder of the first call is not touched by the second (own output folder per floor); an absent catalogue stops the
           script with a non-zero exit that names the file
  M05 the stage block rec_loci_B passes the settings value: --min-locus-bp {s.rec_phase_b_min_locus_bp}, own folder, and that setting is 0
usage: python -B -P -X utf8 tests/test_arch_min_locus_bp.py [--keep]"""
import csv, gzip, hashlib, os, shutil, subprocess, sys, tempfile, time, tomllib
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code')
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_archfloor_').replace('\\', '/'); KEEP = '--keep' in sys.argv
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; TAB = '\t'


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + f' | [{time.time() - T0:.0f}s] ' + text, flush=True)


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(x) for x in r) + '\n')


def rd(path):
    with open(path, encoding='utf-8', newline='') as fh: return list(csv.DictReader(fh, delimiter=TAB))


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


# ---- the synthetic run tree: genome T, one chromosome, four loci (run bp 12,000 / 10,000 / 9,999 / 3,000)
RUN = f'{TMP}/run/run'; DEFS = f'{TMP}/defs'; FUNC = f'{TMP}/func/T'
CAT = ['run_id', 'array_id', 'chrom', 'start0', 'end', 'element_class', 'family', 'unit_bp', 'mean_identity_conf', 'reverse_fraction', 'putative_centromeric_array_L1', 'cen_candidate_ror']
runs = [('r1', 'T_big', 'T_LG01', 100000, 107000), ('r2', 'T_big', 'T_LG01', 109000, 114000),            # 7,000 + 5,000 = 12,000 bp, one interruption of 2,000 bp
        ('r3', 'T_edge', 'T_LG01', 300000, 306000), ('r4', 'T_edge', 'T_LG01', 307000, 311000),          # 6,000 + 4,000 = 10,000 bp: exactly the default floor
        ('r5', 'T_under', 'T_LG01', 500000, 505000), ('r6', 'T_under', 'T_LG01', 506000, 510999),        # 5,000 + 4,999 = 9,999 bp: one base under it
        ('r7', 'T_small', 'T_LG01', 700000, 703000)]                                                       # 3,000 bp, one run
wr(f'{RUN}/cat59/59_catalogue_T.tsv', CAT, [(rid, aid, ch, a, b, 'satellite', 'TSat01', 180, 95.0, 0.0, 'no', 'no') for rid, aid, ch, a, b in runs])
wr(f'{RUN}/runs_of_record/T/centromere_check.tsv', ['chrom', 'cen_start0', 'cen_end'], [])
wr(f'{DEFS}/T/classes_families.tsv', ['array_id', 'monomer_class', 'family', 'subfamily', 'letter'], [])
os.makedirs(f'{DEFS}/T', exist_ok=True); open(f'{DEFS}/T/family_representatives.fa', 'w', newline='\n').write('>TSat01\n' + 'ACGTTGCA' * 22 + 'ACGT\n')
os.makedirs(f'{FUNC}/fClaHyb_T_repeats_EDTA', exist_ok=True)
with gzip.open(f'{FUNC}/fClaHyb_T_repeats_EDTA/fClaHyb_T.TEanno.sorted.gff3.gz', 'wt') as fh: fh.write('##gff-version 3\n')
open(f'{TMP}/gaps.bed', 'w').close(); os.makedirs(f'{TMP}/overlays/T', exist_ok=True)
open(f'{TMP}/genomes.toml', 'w', newline='\n').write(f'[genome.T]\nuse = true\nspecies = "synthetic"\nprefix = "fClaHyb_T"\nfunc_dir = "{FUNC}"\ngaps = "{TMP}/gaps.bed"\noverlays = "{TMP}/overlays/T"\n')
ENV = dict(os.environ, SATCHAIN_CONFIG=f'{TMP}/genomes.toml', SATCHAIN_GENOMES='T', SATCHAIN_ROOT=f'{TMP}/run')


def arch(out, *extra, run=RUN):
    c = PY + [f'{CODE}/array_architecture.py', run, out, '--defs', DEFS, '--root', f'{TMP}/run', '--func', f'{TMP}/func', '--overlays', f'{TMP}/overlays', '--rte-hits', '', '--insert-hits', '',
              '--v46-index', f'{TMP}/no_index.tsv', '--v46-types', '', '--no-kmer', '--genomes', 'T'] + list(extra)
    return subprocess.run(c, capture_output=True, text=True, encoding='utf-8', errors='replace', env=ENV)


def tables(out):
    L = {r['locus_id']: r for r in rd(f'{out}/loci.tsv')} if os.path.exists(f'{out}/loci.tsv') else {}
    F = rd(f'{out}/features.tsv') if os.path.exists(f'{out}/features.tsv') else []; TH = {r['threshold']: r['value'] for r in rd(f'{out}/thresholds.tsv')} if os.path.exists(f'{out}/thresholds.tsv') else {}
    return L, F, TH


t = time.time(); p1 = arch(f'{TMP}/arch_default'); L1, F1, TH1 = tables(f'{TMP}/arch_default'); sec1 = time.time() - t
check('NEG- M01 default floor (10,000 bp): 12,000 and exactly 10,000 kept; 9,999 and 3,000 dropped; the threshold is written', p1.returncode == 0 and sorted(L1) == ['T_big', 'T_edge'] and TH1.get('MIN_LOCUS_BP') == '10000'
      and {f['locus_id'] for f in F1} == {'T_big', 'T_edge'} and L1.get('T_edge', {}).get('run_bp') == '10000', f'exit {p1.returncode}; loci {sorted(L1)}; MIN_LOCUS_BP {TH1.get("MIN_LOCUS_BP")}; {sec1:.0f} s; {p1.stderr.strip()[-300:]}')
h1 = {f: md5(f'{TMP}/arch_default/{f}') for f in sorted(os.listdir(f'{TMP}/arch_default')) if f.endswith('.tsv')}

p0 = arch(f'{TMP}/arch_phaseB', '--min-locus-bp', '0'); L0, F0, TH0 = tables(f'{TMP}/arch_phaseB')
same_rows = all({k: v for k, v in L0.get(i, {}).items() if not k.startswith('sweep_')} == {k: v for k, v in L1[i].items() if not k.startswith('sweep_')} for i in L1)
check('POS- M02 --min-locus-bp 0: every locus that holds a run is kept (the 3,000-bp single run and the 9,999-bp locus too), with features; threshold 0 written; rows of the other loci unchanged',
      p0.returncode == 0 and sorted(L0) == ['T_big', 'T_edge', 'T_small', 'T_under'] and TH0.get('MIN_LOCUS_BP') == '0' and L0['T_small']['run_bp'] == '3000' and L0['T_small']['n_runs'] == '1' and L0['T_small']['arch_class'] == 'R'
      and L0['T_under']['run_bp'] == '9999' and sum(1 for f in F0 if f['locus_id'] == 'T_small' and f['kind'] == 'RUN_SAT') == 1 and sum(1 for f in F0 if f['locus_id'] == 'T_under' and f['kind'] == 'RUN_SAT') == 2 and same_rows,
      f'exit {p0.returncode}; loci {sorted(L0)}; MIN_LOCUS_BP {TH0.get("MIN_LOCUS_BP")}; classes { {k: v["arch_class"] for k, v in L0.items()} }; same rows {same_rows}; {p0.stderr.strip()[-300:]}')

p5 = arch(f'{TMP}/arch_5000', '--min-locus-bp', '5000'); L5, _, TH5 = tables(f'{TMP}/arch_5000')
check('POS- M03 --min-locus-bp 5000: the floor is the argument (9,999 kept, 3,000 dropped)', p5.returncode == 0 and sorted(L5) == ['T_big', 'T_edge', 'T_under'] and TH5.get('MIN_LOCUS_BP') == '5000', f'loci {sorted(L5)}')

h2 = {f: md5(f'{TMP}/arch_default/{f}') for f in sorted(os.listdir(f'{TMP}/arch_default')) if f.endswith('.tsv')}
pa = arch(f'{TMP}/arch_absent', '--min-locus-bp', '0', run=f'{TMP}/run/no_such_run')
check('NEG- M04 the folder of the default call is unchanged by the other calls; an absent catalogue stops the script (non-zero exit, file named, no locus table)', h1 == h2 and len(h1) >= 5 and pa.returncode != 0
      and '59_catalogue_T.tsv' in pa.stderr and not os.path.exists(f'{TMP}/arch_absent/loci.tsv'), f'exit {pa.returncode}; {pa.stderr.strip()[-200:]}')

with open(f'{ROOT}/dag/stages.toml', 'rb') as fh: ST = {s['id']: s for s in tomllib.load(fh)['stage']}
with open(f'{ROOT}/config/settings.toml', 'rb') as fh: SET = tomllib.load(fh)
c = ST['rec_loci_B']['cmds'][0]; a0 = ST['arch_tables']['cmds'][0]
check('M05 stage rec_loci_B: --min-locus-bp from settings rec_phase_b_min_locus_bp (= 0, PROPOSAL; decision 25: every locus that holds a run), own folder; arch_tables passes no floor (table of record)',
      c[c.index('--min-locus-bp') + 1] == '{s.rec_phase_b_min_locus_bp}' and SET['switches']['rec_phase_b_min_locus_bp'] == 0 and c[3] == '{s.arch_phase_b}' and SET['paths']['arch_phase_b'] != SET['paths']['arch']
      and '--min-locus-bp' not in a0 and all('{s.arch_phase_b}/' in o for o in ST['rec_loci_B']['outputs']), f'{c[c.index("--min-locus-bp"):][:2]} out {c[3]}')

bad = [n for n, o in RES if not o]
print(f'\n{len(RES) - len(bad)} of {len(RES)} checks passed in {time.time() - T0:.1f} s' + (f'; FAILED: {bad}' if bad else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
