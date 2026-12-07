#!/usr/bin/env python3
"""test_pending_fixes.py (2026-12-04, lane WL45 L13): the fixes of stages that had not yet run in the cfg L run, and the MacSat06 rule.
  A  WL45.PENDING.COORD_JOIN        code/coord_crosswalk.py: exact / partial / split / merged / ambiguous / unmatched; an older id that
                                    exists in the run but lies elsewhere is NOT attached; runs_of_record.py writes hist_v46_* columns
                                    (no rlvl1 / rlvl2), joined by coordinates
  B  WL45.PENDING.STEP54_REPORT_ONLY  code/step54_hist.py (the v4.5 insertion set, coverage states); 59e_interruptions.py: the column class
                                    no longer reads the step-54 tables; what they said is in hist_v45_step54_* columns
  C  WL45.PENDING.DROP_STEP36       val56_runfilter.py: a v4.5 step-36 interval outside every array of the run no longer changes the
                                    background threshold; the shared36 comparison columns are still written
  D  WL45.PENDING.DECLARE_INPUTS    dag/stages.toml: the files read by the E-path stages, the TE / interruption stages and two gates are
                                    declared inputs
  E  WL45.MACSAT06.EVIDENCE         classify_rules.hand_check: agree / disagree / no-evidence from the 59g row of the run
Synthetic inputs only; writes a temporary folder. usage: python -B -X utf8 tests/test_pending_fixes.py     (exit 0 = every line PASS or SKIP)"""
import sys, os, csv, gzip, shutil, subprocess, tempfile, tomllib, contextlib, io
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
import coord_crosswalk as XW, step54_hist as H54, classify_rules as CR
FAILS = []; SKIPS = []
def check(name, ok, txt=''):
    print(f'{"PASS" if ok else "FAIL"}  {name}  {txt}', flush=True)
    if not ok: FAILS.append(name)
def skip(name, why):
    print(f'SKIP  {name}  {why}', flush=True); SKIPS.append(name)
TMP = tempfile.mkdtemp(prefix='pending_').replace('\\', '/')
def w(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True); open(path, 'w', newline='\n', encoding='utf-8').write(text); return path
def tsv(path, cols, rows): return w(path, '\t'.join(cols) + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
def rd(p): return list(csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t'))
def proc(script, *args, env=None):
    r = subprocess.run([sys.executable, '-B', '-X', 'utf8', os.path.join(CODE, script)] + list(args), capture_output=True, text=True, encoding='utf-8', errors='replace', env=env)
    return r.returncode, r.stdout + r.stderr

# ---------------------------------------------------------------------------------------------------------------- A crosswalk by coordinates
NEW = [('R_A', 'chrA', 1000, 4000), ('R_B', 'chrA', 10000, 12000), ('R_C', 'chrA', 20000, 21000), ('R_D', 'chrA', 22000, 23000), ('R_E', 'chrA', 30000, 35000),
       ('R_F', 'chrA', 40000, 41000), ('R_G', 'chrA', 41500, 42500), ('R_H', 'chrA', 50000, 51000), ('R_I', 'chrB', 1000, 4000)]
OLD = [('O_1', 'chrA', 1000, 4000), ('O_2', 'chrA', 10500, 13000), ('O_3', 'chrA', 20000, 23000), ('O_4', 'chrA', 30000, 31000), ('O_5', 'chrA', 33000, 34000),
       ('O_6', 'chrA', 40500, 42000), ('O_7', 'chrA', 42400, 43000), ('R_H', 'chrA', 60000, 61000), ('O_9', 'chrA', 4000, 4500)]
X = XW.crosswalk(NEW, OLD); st = {k: v['status'] for k, v in X.items()}
check('A01 the six states', st == dict(R_A='exact', R_B='partial', R_C='split', R_D='split', R_E='merged', R_F='split', R_G='ambiguous', R_H='unmatched', R_I='unmatched'), str(st))
check('A02 an older array with the SAME id at another place is not attached (the id join attached it)', X['R_H']['old_ids'] == [] and XW.single(X['R_H']) is None)
check('A03 the same coordinates on another chromosome do not match; an older array that only touches the end (half-open) does not overlap', X['R_I']['old_ids'] == [] and X['R_A']['old_ids'] == ['O_1'])
check('A04 older ids and overlap bp are kept', X['R_E']['old_ids'] == ['O_4', 'O_5'] and X['R_E']['overlap_bp'] == 2000 and X['R_B']['overlap_bp'] == 1500 and X['R_G']['old_ids'] == ['O_6', 'O_7'])
check('A05 single(): one older id for exact / partial / split, none for merged / ambiguous / unmatched', [XW.single(X[k]) for k in ('R_A', 'R_B', 'R_C', 'R_E', 'R_G', 'R_H')] == ['O_1', 'O_2', 'O_3', None, None, None])
try: XW.crosswalk(NEW + [NEW[0]], OLD); dup = False
except ValueError: dup = True
check('A06 NEG a run array id twice raises', dup)
check('A07 counts text names every state', XW.counts(X) == 'exact 1, partial 1, split 3, merged 1, ambiguous 1, unmatched 2', XW.counts(X))

try: import pandas  # noqa: F401
except Exception as e: pandas = None; skip('A10-A14 runs_of_record.py on a synthetic catalogue', f'pandas cannot be imported ({e!r})')
if pandas is not None:
    RR = f'{TMP}/ror'; w(f'{RR}/g/Tst.fa.fai', 'chrA\t100000\t6\t60\t61\nchrB\t100000\t101700\t60\t61\n'); w(f'{RR}/g/Tst.fa', '>chrA\n')
    cfg = w(f'{RR}/genomes.toml', f'[genome.Tst]\nuse = true\nfasta = "{RR}/g/Tst.fa"\ngaps = "{RR}/g/Tst.bed"\n')
    runs = [('R_A', 1000, 2000), ('R_A~g1', 3000, 4000), ('R_B', 10000, 12000), ('R_C', 20000, 21000), ('R_D', 22000, 23000), ('R_E', 30000, 35000), ('R_F', 40000, 41000), ('R_G', 41500, 42500), ('R_H', 50000, 51000)]
    tsv(f'{RR}/cat59/59_catalogue_Tst.tsv', ['run_id', 'chrom', 'start0', 'end', 'bp', 'family', 'unit_bp', 'unit_class', 'n_conf', 'array_id', 'element_class', 'putative_centromeric_array_L1', 'tier', 'gates_passed', 'consensus_GC'],
        [[f'run{i}', 'chrA', s, e, e - s, 'F1', 150, 'satellite', 5, a, 'satellite', 'no', 'T1', 'yes', '40.0'] for i, (a, s, e) in enumerate(runs)])
    tsv(f'{RR}/levels/array_levels_Tst.tsv', ['array_id', 'chrom', 'lo', 'hi', 'rlvl1', 'rlvl2'], [[o[0], o[1], o[2], o[3], 'L1_' + o[0], 'L2_' + o[0]] for o in OLD])
    rc, out = proc('runs_of_record.py', f'{RR}/cat59', f'{RR}/func', f'{RR}/out', '--levels', f'{RR}/levels', '--tags', 'Tst', env=dict(os.environ, SATCHAIN_CONFIG=cfg, SATCHAIN_ROOT=RR, PYTHONIOENCODING='utf-8'))
    T = {r['array_id']: r for r in rd(f'{RR}/out/Tst/runs_of_record.tsv')} if rc == 0 else {}
    check('A10 runs_of_record.py runs; the table has the hist_v46_* columns and no rlvl1 / rlvl2 column', rc == 0 and {'hist_v46_array_id', 'hist_v46_crosswalk', 'hist_v46_rlvl1', 'hist_v46_rlvl2'} <= set(T.get('R_A', {})) and 'rlvl1' not in T['R_A'] and 'rlvl2' not in T['R_A'], out[-500:])
    if T:
        check('A11 an array = first start .. last end of its runs (the gap-split id belongs to its array): exact, with the v4.6 level', T['R_A']['hist_v46_crosswalk'] == 'exact' and T['R_A~g1']['hist_v46_crosswalk'] == 'exact' and T['R_A~g1']['hist_v46_rlvl1'] == 'L1_O_1' and T['R_A']['hist_v46_array_id'] == 'O_1')
        check('A12 partial and split carry the level of the one older array; merged and ambiguous carry the ids and NO level', T['R_B']['hist_v46_rlvl2'] == 'L2_O_2' and T['R_C']['hist_v46_rlvl1'] == T['R_D']['hist_v46_rlvl1'] == 'L1_O_3'
              and (T['R_E']['hist_v46_crosswalk'], T['R_E']['hist_v46_array_id'], T['R_E']['hist_v46_rlvl1']) == ('merged', 'O_4;O_5', '') and (T['R_G']['hist_v46_crosswalk'], T['R_G']['hist_v46_rlvl2']) == ('ambiguous', ''))
        check('A13 the id that the v4.6 table uses for another place gets nothing (the id join gave it L1_R_H)', (T['R_H']['hist_v46_crosswalk'], T['R_H']['hist_v46_array_id'], T['R_H']['hist_v46_rlvl1'], T['R_H']['hist_v46_rlvl2']) == ('unmatched', '', '', ''))
        check('A14 the status counts are printed', 'joined by coordinates' in out and 'exact 1, partial 1, split 3, merged 1, ambiguous 1, unmatched 1' in out, out[-300:])
src = open(os.path.join(CODE, 'array_architecture.py'), encoding='utf-8').read()
check('A15 array_architecture.py: no v4.6 table is read through the id of a run locus any more (old_typ.get(k) / old_idx.get(k)); the join goes through coord_crosswalk', 'old_typ.get(k)' not in src.replace('(was old_typ.get(k), old_idx.get(k): by id)', '').replace('(old_typ.get(k), old_idx.get(k))', '')
      and "oi['array_id'] == k" not in src and 'XW.crosswalk(' in src and "'hist_v46_array_id', 'hist_v46_crosswalk'" in src)

# ---------------------------------------------------------------------------------------------------------------- B step 54 = the v4.5 insertion set, report only
INS = f'{TMP}/ins54'
tsv(f'{INS}/54c_ins_families_classified.tsv', ['family', 'class'], [['INSF1', 'known_TE'], ['INSF2', 'unknown']])
tsv(f'{INS}/54b_ins_members.tsv', ['family', 'ins_id', 'is_rep', 'degree'], [['INSF1', 'Tst|OLD1|chrA:2100-2900', 0, 1], ['INSF2', 'Tst|OLD1|chrA:1500-1600', 0, 1], ['INSF2', 'Tst|OLD2|chrA:6000-6100', 0, 1],
                                                                              ['INSF2', 'Tst|OLD2|chrA:6900-7000', 0, 1], ['INSF1', 'Oth|OLD9|chrA:4100-4900', 0, 1]])
H = H54.load(INS, 'Tst')
check('B01 load: the members of the genome only; known-TE members separately; one span per v4.5 array', H['n_members'] == 4 and H['known'] == {'chrA': [(2100, 2900, 'INSF1')]} and sorted(H['spans']['chrA']) == [(1500, 2900, 'OLD1'), (6000, 7000, 'OLD2')])
check('B02 coverage from the member table: inside a member span / partly / no record', [H54.coverage(H, 'chrA', 2000, 2500), H54.coverage(H, 'chrA', 2000, 3000), H54.coverage(H, 'chrA', 4000, 5000), H54.coverage(H, 'chrB', 2000, 2500)]
      == ['inside_member_span', 'partly_inside_member_span', 'no_record', 'no_record'])
tsv(f'{INS}/arrays45.tsv', ['array_id', 'chrom', 'start_0based', 'end'], [['OLD1', 'chrA', 1000, 3500], ['OLD3', 'chrA', 4000, 5000]])
H2 = H54.load(INS, 'Tst', f'{INS}/arrays45.tsv')
check('B03 with the table of the arrays step 54 searched (not given by the stages): searched / partly_searched / not_searched', [H54.coverage(H2, 'chrA', 2000, 3000), H54.coverage(H2, 'chrA', 4500, 5500), H54.coverage(H2, 'chrA', 6000, 7000)] == ['searched', 'partly_searched', 'not_searched'])
m = H54.missingness([('no_record', 1000), ('inside_member_span', 3000), ('no_record', 2000)], 'runs')
check('B04 missingness text: the label of the set, counts and bp per state, and what no_record means', H54.LABEL in m and 'no_record 2 (66.7 %, 0.00 Mb)' in m and 'not searched by step 54 OR searched without a finding' in m, m)
# 59e on a synthetic catalogue: gap 1 is covered by a step-54 known-TE member only, gap 2 by an EDTA TE, gap 3 by nothing
FUNC = f'{TMP}/func'; C59 = f'{TMP}/cat59'
def gz(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with gzip.open(path, 'wt', encoding='utf-8', newline='\n') as fh: fh.write(text)
gz(f'{FUNC}/fClaHyb_Tst_repeats_EDTA/fClaHyb_Tst.TEanno.sorted.gff3.gz', '##gff-version 3\nchrA\tEDTA\tGypsy_LTR_retrotransposon\t4101\t4900\t.\t+\t.\tID=te1;Name=TE_1;classification=LTR/Gypsy\n')
gz(f'{FUNC}/fClaHyb_Tst_genes_lifton/fClaHyb_Tst.lifton.sorted.gff3.gz', '##gff-version 3\n'); os.makedirs(f'{FUNC}/fClaHyb_Tst_TR', exist_ok=True)
tsv(f'{C59}/59_catalogue_Tst.tsv', ['run_id', 'chrom', 'start0', 'end', 'family', 'array_id', 'element_class'], [[f'r{i}', 'chrA', s, s + 1000, 'F1', 'A1', 'satellite'] for i, s in enumerate((1000, 3000, 5000, 7000))])
tsv(f'{C59}/59c_te_Tst.tsv', ['run_id', 'intrinsic_labels_0.2', 'intrinsic_labels_0.3', 'intrinsic_labels_0.5'], [[f'r{i}', 'none', 'none', 'none'] for i in range(4)])
rc, out = proc('59e_interruptions.py', 'Tst', C59, FUNC, INS)
E = rd(f'{C59}/59e_interruptions_Tst.tsv') if rc == 0 else []
check('B10 59e runs on the synthetic catalogue: three interruptions', rc == 0 and [(r['start0'], r['end']) for r in E] == [('2000', '3000'), ('4000', '5000'), ('6000', '7000')], out[-600:])
if E:
    check('B11 the column class does not read the step-54 tables: the gap that only a step-54 known-TE member covers is unannotated (was missed_TE_54); the EDTA gap is TE_insertion', [r['class'] for r in E] == ['unannotated', 'TE_insertion', 'unannotated'], str([r['class'] for r in E]))
    check('B12 what the v4.5 insertion set said is kept in history columns: former class, cover fraction', [r['hist_v45_step54_class'] for r in E] == ['missed_TE_54', '', ''] and [r['hist_v45_step54_frac'] for r in E] == ['0.8', '0.0', '0.0'])
    check('B13 coverage column per interruption', [r['hist_v45_step54_coverage'] for r in E] == ['partly_inside_member_span', 'no_record', 'inside_member_span'], str([r['hist_v45_step54_coverage'] for r in E]))
    check('B14 no column and no class value carries the old names', 'missed_TE54_frac' not in E[0] and not any(r['class'] == 'missed_TE_54' for r in E) and 'REPORT ONLY' in out and 'would have called missed_TE_54: 1' in out, out[-400:])
    os.rename(f'{INS}/54b_ins_members.tsv', f'{INS}/off.tsv'); tsv(f'{INS}/54b_ins_members.tsv', ['family', 'ins_id', 'is_rep', 'degree'], [])
    rc2, out2 = proc('59e_interruptions.py', 'Tst', C59, FUNC, INS, '--suffix', '_no54'); E2 = rd(f'{C59}/59e_interruptions_Tst_no54.tsv') if rc2 == 0 else []
    check('B15 with an EMPTY step-54 member table every class is the same: the tables cannot change a class', rc2 == 0 and [r['class'] for r in E2] == [r['class'] for r in E] and [r['top_TE_label'] for r in E2] == [r['top_TE_label'] for r in E], out2[-300:])
    os.remove(f'{INS}/54b_ins_members.tsv'); os.rename(f'{INS}/off.tsv', f'{INS}/54b_ins_members.tsv')
s59c = open(os.path.join(CODE, '59c_te_layer.py'), encoding='utf-8').read()
check('B16 59c_te_layer.py: the step-54 columns are named hist_v45_step54_* with a coverage column; the old column names are not written', all(f"rec['{k}']" in s59c for k in ('hist_v45_step54_insertions', 'hist_v45_step54_bp', 'hist_v45_step54_coverage'))
      and "rec['missed_TE" not in s59c and 'H54.missingness(' in s59c)
sa = open(os.path.join(CODE, 'array_architecture.py'), encoding='utf-8').read()
check('B17 array_architecture.py: the interruption class is the 59e column class; the step-54 history is in the detail text only', "elif k59: cls = k59['class']" in sa and "d['hist_v45_step54_class']" in sa and "hist_v45_step54_class={d['hist_v45_step54_class'] or 'none'}" in sa)

# ---------------------------------------------------------------------------------------------------------------- C val56 background without the v4.5 step-36 intervals
import val56_runfilter as V
VD = f'{TMP}/val56'
tsv(f'{VD}/a02.tsv', ['array_id', 'chrom', 'start_0based', 'end'], [['A1', 'chrA', 10000, 20000]])
w(f'{VD}/runs.bed', 'chrA\t12000\t15000\tA1|r1|5|5|0.99\n')
tsv(f'{VD}/scan57.tsv', ['chrom', 'start', 'end', 'scale', 'max_excess', 'best_lag'], [['chrA', s, s + 1000, 'small', 9.0 if 10000 <= s < 20000 else 5.0 if 50000 <= s < 60000 else 0.1, 150] for s in range(0, 100000, 1000)])
w(f'{VD}/bed36_far.bed', 'chrA\t50000\t60000\told36_far\nchrA\t12000\t13000\told36_in\n'); w(f'{VD}/bed36_none.bed', '')
def val56(bed36, dest):
    old = sys.argv; sys.argv = ['val56_runfilter.py', '--tag', 'Tst', '--runs', f'{VD}/runs.bed', '--bed36', bed36, '--a02', f'{VD}/a02.tsv', '--dest', dest, '--scan57', f'{VD}/scan57.tsv', '--q', '0.95']; buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf): V.main()
    finally: sys.argv = old
    return rd(f'{dest}/val56_benchmark_Tst.tsv')[0], rd(f'{dest}/val56_runs_Tst.tsv')[0]
b1, r1 = val56(f'{VD}/bed36_far.bed', f'{VD}/out_far'); b0, r0 = val56(f'{VD}/bed36_none.bed', f'{VD}/out_none')
check('C01 a v4.5 step-36 interval outside every array of the run stays IN the background: 90 background bins, threshold from its bins (5.0), with or without the 36 table',
      (b1['background_bins'], b1['threshold']) == ('90', '5.0') == (b0['background_bins'], b0['threshold']), f'with 36: {b1["background_bins"]} bins thr {b1["threshold"]}; without: {b0["background_bins"]} bins thr {b0["threshold"]}')
check('C02 the kept decision of the run is the same with and without the 36 table', r1['kept_q0.95'] == r0['kept_q0.95'] == 'yes' and r1['score'] == r0['score'])
check('C03 the comparison columns are still written: shared36_bp per run, shared / fraction of the 36 bp in the benchmark', r1['shared36_bp'] == '1000' and r0['shared36_bp'] == '0' and b1['shared_with_36_Mb'] == '0.001' and float(b1['frac_36_bp_kept']) > 0 and b0['frac_36_bp_kept'] == 'NA')

# ---------------------------------------------------------------------------------------------------------------- D declared inputs
DAG = {s['id']: s for s in tomllib.load(open(os.path.join(ROOT, 'dag', 'stages.toml'), 'rb'))['stage']}
check('D01 config/e_priority_loci.tsv is a declared input of e_guided, e_sweep, e_calibrate, e_catalogue', all('{root}/config/e_priority_loci.tsv' in DAG[i]['inputs'] for i in ('e_guided', 'e_sweep', 'e_calibrate', 'e_catalogue')))
check('D02 the two step-54 tables are declared inputs of C_catalogue, C_te_min, C_names_int', all({'{s.step54}/54b_ins_members.tsv', '{s.step54}/54c_ins_families_classified.tsv'} <= set(DAG[i]['inputs']) for i in ('C_catalogue', 'C_te_min', 'C_names_int')))
check('D03 config/gate_review_accept.toml is a declared input of the gates that call Gate.review (g03, g03all)', all('{root}/config/gate_review_accept.toml' in DAG[i]['inputs'] for i in ('g03', 'g03all')))
check('D04 config/selected_configuration.toml is a declared input of g03 and gannot', all('{root}/config/selected_configuration.toml' in DAG[i]['inputs'] for i in ('g03', 'gannot')))
gsrc = open(os.path.join(CODE, 'gates_v50.py'), encoding='utf-8').read()
import re
users = sorted(set(re.findall(r'^def (\w+)\(a', gsrc, re.M)) & {m.group(1) for m in re.finditer(r'^def (\w+)\(a[^\n]*\n(?:(?!^def ).*\n)*?.*g\.review\(', gsrc, re.M)})
check('D05 the gate functions of gates_v50.py that call g.review are g03 and g03all only (so D03 covers every reader of the acceptance file)', users == ['g03', 'g03all'], str(users))
check('D06 the hand-decision check table is an output of C_catalogue and an input of gcat', '{run}/run/cat59/59_hand_decision_check_{g}.tsv' in DAG['C_catalogue']['outputs'] and '@each:{run}/run/cat59/59_hand_decision_check_{g}.tsv' in DAG['gcat']['inputs'])

# ---- defs3b_names turns stale when defs3_final has to rerun (coordinator decision of 4 Dec 2026 on open point 1 of lane WL45 L13)
import importlib.util, types, json, time
spec = importlib.util.spec_from_file_location('satchain_v5', os.path.join(CODE, 'satchain_v5.py')); DRV = importlib.util.module_from_spec(spec); sys.modules['satchain_v5'] = DRV; spec.loader.exec_module(DRV)
RR2 = f'{TMP}/fp_run'
ctx, stages = DRV.load_all(types.SimpleNamespace(genomes_toml=os.path.join(ROOT, 'config', 'genomes_v102.toml'), run_root=RR2, stages=[], genome=None, with_=None))
DRV.ANC.update(DRV.ancestors(stages)); PL = DRV.plan(ctx, stages)
for s_, u_, kw_, ins_, outs_, ups_, cmds_ in PL:
    for x in ups_: DRV.UPDATED.setdefault(DRV.norm(x), set()).add(s_['id'])
def fp_of(sid, unit):
    s_, u_, kw_, ins_, outs_, ups_, cmds_ = next(r for r in PL if r[0]['id'] == sid and r[1] == unit)
    return DRV.fingerprint2(ctx, s_, kw_, cmds_, ins_, {k: ctx.expand(str(v), **kw_) for k, v in s_['env'].items()})
for g_ in ('Gar', 'Mac'):
    w(f'{RR2}/denovo_v3_v50/{g_}/classes_families.tsv', 'a\n'); w(f'{RR2}/gapcut_v50/{g_}/family_gap_cut.tsv', 'a\n'); w(f'{RR2}/denovo_final_v50/{g_}/families.tsv', 'family\nF1\n')
f0, p0 = fp_of('defs3b_names', 'all'); d0, _ = fp_of('defs3_final', 'Gar')
check('D10 defs3b_names: the two inputs of defs3_final are fingerprint parts of every genome; families.tsv (a file the stage rewrites itself) is not', all(any(k.startswith('input:') and k.replace('\\', '/').endswith(f'{d}/{g_}/{f}') for k in p0)
      for g_ in ('Gar', 'Mac') for d, f in (('denovo_v3_v50', 'classes_families.tsv'), ('gapcut_v50', 'family_gap_cut.tsv'))) and not any(k.replace('\\', '/').endswith('denovo_final_v50/Gar/families.tsv') for k in p0), str(sorted(k for k in p0 if k.startswith('input:')))[:400])
w(f'{RR2}/denovo_final_v50/Gar/families.tsv', 'family\nF1\nF2\nF3\n')
check('D11 the state before the fix, shown: a rewritten families.tsv alone does not change the fingerprint of defs3b_names', fp_of('defs3b_names', 'all')[0] == f0)
w(f'{RR2}/gapcut_v50/Gar/family_gap_cut.tsv', 'a\nb\nc\n')      # what a rerun of defs2_gapcut leaves: another table
f1, p1 = fp_of('defs3b_names', 'all'); d1, _ = fp_of('defs3_final', 'Gar')
check('D12 a rewritten gap-cut table (defs2_gapcut reran) makes defs3_final [Gar] stale AND defs3b_names stale: the driver plans both', d1 != d0 and f1 != f0 and DRV.freeze_lib().diff_parts(p0, p1) != [], str(DRV.freeze_lib().diff_parts(p0, p1))[:300])
w(f'{RR2}/denovo_v3_v50/Mac/classes_families.tsv', 'a\nb\n'); f2, _ = fp_of('defs3b_names', 'all')
check('D13 the same through the class table of the other genome (the stage is joint: one unit for all genomes)', f2 != f1)
check('D14 defs3b_names runs after defs3_final in the plan, defs4_homogeneity after defs3b_names', [r[0]['id'] for r in PL].index('defs3b_names') > max(i for i, r in enumerate(PL) if r[0]['id'] == 'defs3_final')
      and 'defs3b_names' in DRV.ANC['defs4_homogeneity'])

# ---------------------------------------------------------------------------------------------------------------- E hand decision against the evidence of the run
g5 = dict(sequence_axis='intact_gene', unit_organization='gene_plus_spacer', unit_content_rule='unresolved', gene_best_class='5S', gene_best_ident='1.0', gene_best_refcov='1.0', element_class_59b='satellite')
check('E01 gene_array: intact gene + spacer in the unit consensus of this run -> agree, whatever the annotation axis (59b) and the 59g rule say', CR.hand_check('gene_array', g5)[0] == 'agree' and CR.hand_check('gene_array', dict(g5, unit_content_rule='gene_array', element_class_59b='gene_array:5S_rRNA'))[0] == 'agree')
check('E02 gene_array: a gene-derived (not intact) unit -> disagree; no gene homology -> disagree; intact gene in a long unit -> disagree', [CR.hand_check('gene_array', dict(g5, **k))[0] for k in (dict(sequence_axis='gene_derived'), dict(sequence_axis='none', unit_organization='no_gene'),
      dict(unit_organization='gene_in_long_unit'))] == ['disagree'] * 3)
check('E03 no 59g row for the family in this run, or a row without a sequence axis -> no-evidence', CR.hand_check('gene_array', None)[0] == 'no-evidence' and CR.hand_check('gene_array', {})[0] == 'no-evidence' and CR.hand_check('gene_array', dict(g5, sequence_axis=''))[0] == 'no-evidence')
check('E04 the other decisions: satellite needs no gene homology, gene_derived_satellite a gene-derived unit, unresolved the unresolved rule', CR.hand_check('satellite', dict(g5, sequence_axis='none'))[0] == 'agree' and CR.hand_check('satellite', g5)[0] == 'disagree'
      and CR.hand_check('gene_derived_satellite', dict(g5, sequence_axis='gene_derived'))[0] == 'agree' and CR.hand_check('unresolved', g5)[0] == 'agree' and CR.hand_check('unresolved', dict(g5, unit_content_rule='satellite'))[0] == 'disagree')
check('E05 the evidence text names the axis values of this run', all(x in CR.hand_check('gene_array', g5)[1] for x in ('sequence_axis=intact_gene', 'best gene 5S', 'unit_organization=gene_plus_spacer', 'unit_content_rule=unresolved')))
try: CR.hand_check('gene', g5); bad = False
except ValueError: bad = True
check('E06 NEG an unknown decision raises', bad)
c59 = open(os.path.join(CODE, '59_final_catalogue.py'), encoding='utf-8').read()
check('E07 59_final_catalogue.py: the hand decision is the label only when the check is agree; the three columns and the check table are written', "if h and hc == 'agree': lab, src = h['hand_decision'], 'hand_decision'" in c59
      and "if h: lab, src = h['hand_decision'], 'hand_decision'" not in c59 and "['hand_decision_check', 'hand_decision_applied', 'hand_decision_evidence']" in c59 and '59_hand_decision_check_{G}.tsv' in c59)

shutil.rmtree(TMP, ignore_errors=True)
print(f'\n{"ALL PASS" if not FAILS else "FAILED: " + ", ".join(FAILS)}' + (f'  ({len(SKIPS)} SKIP)' if SKIPS else ''))
sys.exit(1 if FAILS else 0)
