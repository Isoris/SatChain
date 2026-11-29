#!/usr/bin/env python3
"""tests/test_export_package.py (SatChain v5.0; 2026-11-29): the export package of the report lane (code/export_package.py; author addendum
'Packaging: all analytical data, not only plotted results') on SYNTHETIC tables. No real genome, no run tree, no deposit.
The tree: a small satdna_report set with its DONE.json, the run x satDNA tables written by run_family_tables.py from a small synthetic
rejoin table (with a run without E copies and a module span without support: negative results that must be exported), and a hand-made
figure-library inventory with one rendered figure, its source-data table and the result table it was drawn from.
  T01 every file of every set is exported whole, with source md5 = copy md5; negative results and blank cells are in the copies
  T02 Supplementary Data ids come from the map only: kept as given, UNASSIGNED otherwise, never created
  T03 data dictionary: every column of every exported table has a row; a column nobody described is NOT_DESCRIBED, not guessed
  T04 figure id -> source-data table (observations) -> result table with the md5 at render and now (SAME_FROZEN_OUTPUT)
  T05 the numbers of the text are cells of the exported tables; an absent value is NOT_AVAILABLE with a reason
  T06 a large file is listed for a repository and not copied; nothing says a deposit was made
  T07 --verify passes on the package and fails after a copy is changed
  T08 a table changed after its DONE.json refuses the package (no PACKAGE_DONE.json); a figure whose result table changed is flagged
usage: python -B -P -X utf8 tests/test_export_package.py [--keep]"""
import csv, hashlib, json, os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_package_').replace('\\', '/'); KEEP = '--keep' in sys.argv
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; TAB = '\t'


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def wr(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(r.get(c, '')) for c in cols) + '\n')


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


def text(path, s):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write(s)


text(f'{TMP}/genome/pk.fa.fai', 'chr1\t20000\t6\t80\t81\n'); text(f'{TMP}/genome/pk.gaps.bed', 'chr1\t9000\t9100\n')
text(f'{TMP}/config/genomes.toml', f'[genome.Pk]\nuse = true\nspecies = "Synthetic"\nprefix = "Pk"\nfasta = "{TMP}/genome/pk.fa"\ngaps = "{TMP}/genome/pk.gaps.bed"\n')
text(f'{TMP}/config/settings.toml', f'[paths]\nrun_root = "{TMP}"\n[switches]\nsize_rule = "legacy_v49"\n')
ENV = dict(os.environ, SATCHAIN_CONFIG=f'{TMP}/config/genomes.toml', SATCHAIN_SETTINGS=f'{TMP}/config/settings.toml', SATCHAIN_ROOT=TMP, PYTHONHASHSEED='0')
def run(script, args):
    p = subprocess.run(PY + [os.path.join(CODE, script)] + args, capture_output=True, text=True, encoding='utf-8', env=ENV); return p.returncode, p.stdout + p.stderr
# ---- run x satDNA tables from a small rejoin table
FC = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'layer', 'feature_id', 'bp', 'strand', 'feature_class', 'library', 'library_id', 'evidence_label', 'evidence_label_overlap', 'status', 'motif', 'unit_bp',
      'size_bin_legacy_v49', 'size_bin_design', 'source', 'source_row', 'detail']
F = [dict(layer='monomer_run', feature_id='R1', start0=1000, end=2000, array_id='X1', library='satDNA', library_id='famA', detail='n_conf=9'), dict(layer='monomer_run', feature_id='R2', start0=4000, end=4500, array_id='X2', library='satDNA', library_id='famB', detail='n_conf=5'),
     dict(layer='class_segment', feature_id='S1', start0=1000, end=2000, library='satDNA', library_id='famA', evidence_label='monomer_satellite'), dict(layer='E_element', feature_id='E1', start0=1100, end=1120, strand='+', library='E', library_id='Pk_E_a', status='scan=element'),
     dict(layer='compound_module', feature_id='M1', start0=1050, end=1300, feature_class='E_module_span', library='E', library_id='Pk_CM_a', status='test=no_module_support;reason=low_power')]
wr(f'{TMP}/rejoin/feature_layers_Pk.tsv', FC, sorted((dict(dict(genome='Pk', chrom='chr1', bp=r['end'] - r['start0'], source='s', source_row=i), **r) for i, r in enumerate(F, 1)), key=lambda r: r['start0']))
wr(f'{TMP}/rejoin/sources.tsv', ['genome', 'source', 'layer', 'state', 'path', 'rows_in_file', 'rows_in_scope', 'rows_written', 'md5', 'note'], [dict(genome='Pk', source='element_copies', layer='E_element', state='present', path='x', rows_in_file=1, rows_in_scope=1, rows_written=1)])
rc, log = run('run_family_tables.py', ['--genomes', 'Pk'])
if rc: print(log); sys.exit(1)
# ---- a small composition set with its DONE.json (the columns the package reads)
SR_ = f'{TMP}/satdna_report'
wr(f'{SR_}/Pk.satDNA.sum.tsv', ['genome', 'table', 'category', 'features', 'bp', 'pct_of_assembly', 'bp_overlapping_TE', 'covered_nonN_bp', 'coverage_pct_nonN', 'headline_denominator', 'my_new_column_x'],
   [dict(genome='Pk', table='genome', category='assembly', bp=20000), dict(genome='Pk', table='genome', category='assembly_without_N', bp=19900), dict(genome='Pk', table='genome', category='assembly_N', bp=100),
    dict(genome='Pk', table='union', category='all_categories', features=2, bp=1500, pct_of_assembly=7.5, bp_overlapping_TE='', covered_nonN_bp=1500, coverage_pct_nonN=7.5377, headline_denominator='assembly_without_N'),
    dict(genome='Pk', table='union', category='monomer_satellite', features=2, bp=1500, pct_of_assembly=7.5, covered_nonN_bp=1500, coverage_pct_nonN=7.5377), dict(genome='Pk', table='union', category='gene_array', features=0, bp=0, pct_of_assembly=0.0, covered_nonN_bp=0, coverage_pct_nonN=0.0)], ['synthetic composition table'])
wr(f'{SR_}/Pk.satDNA.counts.tsv', ['genome', 'table', 'kind', 'name', 'features', 'bp_raw_summed', 'bp_union'], [dict(genome='Pk', table='layer_register', name='E_element', features=1, bp_raw_summed=20, bp_union=20),
                                                                                                                 dict(genome='Pk', table='layer_register', name='compound_module_span_without_module_support', features=1, bp_raw_summed=250, bp_union=250)])
text(f'{SR_}/Pk.satDNA.features.bed', 'chr1\t1000\t2000\tfamA|monomer_satellite\t950\t+\tmonomer_satellite\tR1\tmonomer_run\ttandem_repeat\tmonomer_satellite\n'); text(f'{SR_}/Pk.satDNA.big.tsv', 'a\tb\n' + '1\t2\n' * 3000)
def done_report(): json.dump(dict(stage='satdna_report', script_md5='0' * 32, outputs=[dict(file=f, bytes=os.path.getsize(f'{SR_}/{f}')) for f in sorted(os.listdir(SR_)) if f != 'DONE.json']), open(f'{SR_}/DONE.json', 'w', encoding='utf-8'))
done_report()
# ---- a figure-library inventory: one rendered figure, its source data, the result table it read; one figure not rendered
LIB = f'{TMP}/FIGURE_LIBRARY_v50'; FID = 'SCF_CMP_0123456789'; SD_ = '01_exploration/single_genome/Pk/composition_counts/' + FID + '__v__abc.tsv'
wr(f'{LIB}/{SD_}', ['genome_id', 'series', 'coverage_pct_nonN'], [dict(genome_id='Pk', series='union: all_categories', coverage_pct_nonN=7.5377), dict(genome_id='Pk', series='union: monomer_satellite', coverage_pct_nonN=7.5377)])
import figure_library as FL
wr(f'{LIB}/00_inventory/figures_manifest.tsv', FL.MAN_COLS, [dict(figure_id=FID, figure_type='composition_counts', scope='single_genome', genome_ids='Pk', render_status='RENDERED', tsv_path=SD_, curation_status='UNREVIEWED'),
                                                               dict(figure_id='SCF_FAL_aaaaaaaaaa', figure_type='family_alignment', scope='single_genome', genome_ids='Pk', render_status='SKIPPED_MISSING_INPUT', curation_status='UNREVIEWED')])
wr(f'{LIB}/00_inventory/inputs_used.tsv', ['figure_id', 'role', 'path', 'md5', 'bytes', 'method_version'], [dict(figure_id=FID, role='sum', path=f'{SR_}/Pk.satDNA.sum.tsv', md5=md5(f'{SR_}/Pk.satDNA.sum.tsv'), bytes=1, method_version='t'),
                                                                                                            dict(figure_id=FID, role='figure_source_data', path=SD_, md5=md5(f'{LIB}/{SD_}'), bytes=1, method_version='t')])
wr(f'{TMP}/sd_map.tsv', ['export_id', 'supplementary_data_id'], [dict(export_id='satdna_report/Pk.satDNA.sum.tsv', supplementary_data_id='Supplementary Data 7'), dict(export_id='run_family/Pk/*', supplementary_data_id='Supplementary Data 12'),
                                                                 dict(export_id='satdna_report/no_such_table.tsv', supplementary_data_id='Supplementary Data 99')])

# ------------------------------------------------------------------------------------------------ T01 - T06
OUT = f'{TMP}/export_package'; ARGS = ['--run', TMP, '--sd-map', f'{TMP}/sd_map.tsv', '--repo-min-mb', '0.01']; rc, log = run('export_package.py', ARGS)
check('T00 the package is written from the run tree alone (exit 0, PACKAGE_DONE.json last)', rc == 0 and os.path.exists(f'{OUT}/PACKAGE_DONE.json'), log[-900:])
if rc: print(log); sys.exit(1)
M = {r['export_id']: r for r in rd(f'{OUT}/EXPORT_MANIFEST.tsv')}; src_files = [f for f in os.listdir(SR_) if f != 'DONE.json'] + [f for f in os.listdir(f'{TMP}/run_family/Pk') if f != 'DONE.json']
check('T01 every file of both result sets is in the manifest (17 = 4 + 13), each frozen, each copy with the md5 of its source', len(M) == len(src_files) == 17 and all(r['frozen_state'] == 'FROZEN' for r in M.values())
      and all(r['exported_md5'] == r['source_md5'] == md5(f"{OUT}/{r['exported_path']}") for r in M.values() if r['exported_path']) and all(len(r['code_commit']) > 6 and 'settings.toml:' in r['config_md5'] for r in M.values()), f'{len(M)} rows')
el = rd(f'{OUT}/tables/run_family/Pk/satDNA_E_composition_by_locus.tsv'); sp = rd(f'{OUT}/tables/run_family/Pk/candidate_module_spans.tsv'); sm = rd(f'{OUT}/tables/satdna_report/Pk.satDNA.sum.tsv')
check('T01 complete, not only what a figure shows: the run without E copies (no_E_detected), the module span without support with its reason, and a blank cell of an absent input are in the copies',
      {r['run_id']: r['E_state'] for r in el} == {'R1': 'E_detected', 'R2': 'no_E_detected'} and [(r['span_class'], r['reason_not_promoted']) for r in sp] == [('candidate_module_span', 'low_power')]
      and next(r for r in sm if r['category'] == 'all_categories')['bp_overlapping_TE'] == '' and M['run_family/Pk/satDNA_E_composition_by_locus.tsv']['rows'] == '2' and 'no filter' in M['satdna_report/Pk.satDNA.sum.tsv']['completeness'])
check('T02 Supplementary Data ids are those of the map (one exact, one by pattern); a file without an entry is UNASSIGNED; an entry that matches nothing is a warning; no id is made up', M['satdna_report/Pk.satDNA.sum.tsv']['supplementary_data_id'] == 'Supplementary Data 7'
      and all(r['supplementary_data_id'] == 'Supplementary Data 12' for k, r in M.items() if k.startswith('run_family/')) and M['satdna_report/Pk.satDNA.counts.tsv']['supplementary_data_id'] == 'UNASSIGNED'
      and {r['supplementary_data_id'] for r in M.values()} == {'Supplementary Data 7', 'Supplementary Data 12', 'UNASSIGNED'} and 'no_such_table.tsv (Supplementary Data 99) matches no exported file' in log)
DD = rd(f'{OUT}/DATA_DICTIONARY.tsv'); dd = {(r['export_id'], r['column']): r for r in DD}; ncol = sum(len(open(f"{r['source_path']}", encoding='utf-8').read().split('\n')[[l.startswith('#') for l in open(r['source_path'], encoding='utf-8').read().split('\n')].index(False)].split(TAB)) for r in M.values() if r['file'].endswith('.tsv'))
check('T03 data dictionary: one row per column of every exported table; written descriptions with units; a column nobody described is NOT_DESCRIBED (POS- my_new_column_x), never guessed', len(DD) == ncol
      and dd[('satdna_report/Pk.satDNA.sum.tsv', 'coverage_pct_nonN')]['description_source'] == 'dictionary' and dd[('satdna_report/Pk.satDNA.sum.tsv', 'coverage_pct_nonN')]['unit'] == '%'
      and dd[('satdna_report/Pk.satDNA.sum.tsv', 'my_new_column_x')]['description'] == 'NOT_DESCRIBED' and dd[('run_family/Pk/run_satDNA_links.tsv', 'frac_run_nonN')]['description_source'] == 'dictionary'
      and 'synthetic composition table' in dd[('satdna_report/Pk.satDNA.sum.tsv', 'genome')]['table_notes'], f'{len(DD)} columns, {sum(1 for r in DD if r["description_source"] == "NOT_DESCRIBED")} NOT_DESCRIBED')
FS = rd(f'{OUT}/FIGURE_SOURCE_DATA.tsv'); f1 = [r for r in FS if r['figure_id'] == FID]; f2 = [r for r in FS if r['figure_id'] == 'SCF_FAL_aaaaaaaaaa']
check('T04 figure id -> source-data table (2 observation rows, copied, md5 as at render) -> result table (same md5 as at render: SAME_FROZEN_OUTPUT) -> its export_id; a figure that was not rendered has no source data', len(f1) == 1
      and (f1[0]['source_data_state'], f1[0]['observation_rows'], f1[0]['link_state'], f1[0]['export_id_in_package'], f1[0]['result_table_role']) == ('MATCH', '2', 'SAME_FROZEN_OUTPUT', 'satdna_report/Pk.satDNA.sum.tsv', 'sum')
      and md5(f'{OUT}/figure_source_data/{FID}.tsv') == f1[0]['source_data_md5'] and f1[0]['result_md5_now'] == M['satdna_report/Pk.satDNA.sum.tsv']['source_md5'] and len(f2) == 1 and f2[0]['link_state'].startswith('NOT_RENDERED'), str(f1)[:300])
TN = {r['number_id']: r for r in rd(f'{OUT}/TEXT_NUMBERS.tsv')}
check('T05 numbers of the text = cells of the exported tables (value, table, row, column, md5); the drawn value and the quoted value come from the same file', (TN['Pk.union.all_categories.coverage_pct_nonN']['value'], TN['Pk.assembly_nonN_bp']['value'], TN['Pk.assembly_N_bp']['value']) == ('7.5377', '19900', '100')
      and TN['Pk.union.all_categories.coverage_pct_nonN']['source_md5'] == f1[0]['result_md5_now'] and TN['Pk.union.all_categories.coverage_pct_nonN']['column'] == 'coverage_pct_nonN'
      and (TN['Pk.runs']['value'], TN['Pk.runs_no_E_detected']['value'], TN['Pk.candidate_module_span.spans']['value'], TN['Pk.supported_module_span.spans']['value'], TN['Pk.register.E_element.features']['value']) == ('2', '1', '1', '0', '1'), str({k: r['value'] for k, r in list(TN.items())[:6]}))
check('T05 a value that is not in the tables is NOT_AVAILABLE with its reason, never filled in (NEG-: kinds without a row in the synthetic table)', TN['Pk.union.motif_tract.coverage_pct_nonN']['value'] == 'NOT_AVAILABLE' and '0 matching rows' in TN['Pk.union.motif_tract.coverage_pct_nonN']['reason']
      and TN['Pk.union.gene_array.coverage_pct_nonN']['value'] == '0.0')
RE = rd(f'{OUT}/REPOSITORY_EXPORTS.tsv'); big = M['satdna_report/Pk.satDNA.big.tsv']; readme = open(f'{OUT}/README_PACKAGE.md', encoding='utf-8').read(); PD = json.load(open(f'{OUT}/PACKAGE_DONE.json', encoding='utf-8'))
check('T06 a file above the size limit is listed for a repository with its md5 and is not copied; the package states that no deposit was made', [r['export_id'] for r in RE] == ['satdna_report/Pk.satDNA.big.tsv'] and big['role'] == 'repository_export' and big['exported_path'] == ''
      and not os.path.exists(f'{OUT}/tables/satdna_report/Pk.satDNA.big.tsv') and RE[0]['md5'] == big['source_md5'] and 'No deposit has been made' in readme and PD['deposit'] == 'none made, none claimed' and M['satdna_report/Pk.satDNA.sum.tsv']['role'] == 'canonical_result')

# ------------------------------------------------------------------------------------------------ T07 / T08
r1 = run('export_package.py', ARGS + ['--verify']); P2 = f'{TMP}/package_copy'; shutil.copytree(OUT, P2)
with open(f'{P2}/tables/satdna_report/Pk.satDNA.sum.tsv', 'a', encoding='utf-8', newline='\n') as fh: fh.write('Pk\tunion\ttyped_by_hand\t1\t1\n')
r2 = run('export_package.py', ['--run', TMP, '--out', P2, '--verify'])
check('T07 --verify passes on the package (POS-) and fails when a copy was edited by hand (NEG-)', r1[0] == 0 and 'differences: 0' in r1[1] and r2[0] == 1 and 'satdna_report/Pk.satDNA.sum.tsv' in r2[1], r1[1][-150:] + ' | ' + r2[1][-150:])
with open(f'{SR_}/Pk.satDNA.sum.tsv', 'a', encoding='utf-8', newline='\n') as fh: fh.write('Pk\tunion\tunresolved\t1\t10\n')
r3 = run('export_package.py', ARGS)
check('T08 a table changed after the DONE.json of its set: the package is refused (exit 1, no PACKAGE_DONE.json) and the file is named', r3[0] == 1 and 'STALE satdna_report/Pk.satDNA.sum.tsv: CHANGED_SINCE_DONE' in r3[1] and not os.path.exists(f'{OUT}/PACKAGE_DONE.json'), r3[1][-300:])
done_report(); r4 = run('export_package.py', ARGS); f1 = [r for r in rd(f'{OUT}/FIGURE_SOURCE_DATA.tsv') if r['figure_id'] == FID]; PD = json.load(open(f'{OUT}/PACKAGE_DONE.json', encoding='utf-8')) if r4[0] == 0 else {}
check('T08 after the stage wrote its outputs again the package passes, and the figure drawn from the older table is flagged CHANGED_SINCE_RENDER (figure and table are no longer the same frozen output)', r4[0] == 0 and f1[0]['link_state'] == 'CHANGED_SINCE_RENDER'
      and PD.get('figures_not_on_the_same_frozen_output') == 1 and '1 links not on the same frozen output' in r4[1], r4[1][-300:])
text(f'{TMP}/views/VIEWS.tsv', 'view\tfilter\tfolder\nall\tnone\t(the run tree)\n'); r5 = run('export_package.py', ARGS); M5 = {r['export_id']: r for r in rd(f'{OUT}/EXPORT_MANIFEST.tsv')}
check('T08 a set without DONE.json (the optional views) is exported with NO_DONE_MARKER as a supplementary export, with a warning', r5[0] == 0 and (M5['views/VIEWS.tsv']['frozen_state'], M5['views/VIEWS.tsv']['role']) == ('NO_DONE_MARKER', 'supplementary_export') and 'WARNING views: no DONE.json' in r5[1])

nfail = sum(1 for _, ok in RES if not ok); print(f'\n{len(RES) - nfail} of {len(RES)} checks passed; {round(time.time() - T0, 1)} s; folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nfail else 0)
