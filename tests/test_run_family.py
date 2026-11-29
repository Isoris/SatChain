#!/usr/bin/env python3
"""tests/test_run_family.py (SatChain v5.0; 2026-11-29): the run x satDNA tables (code/run_family_tables.py; decisions CR2, CR5, CR6, CR7),
their gate (gates_report.py grunfam) and the zero-length gap rows of the rejoin (code/rejoin_layers.py), on a synthetic rejoin table
with KNOWN ANSWERS. No real genome, no run tree: a temporary folder (removed at the end; --keep leaves it).

Genome Fam: chr1 30,000 bp, chr2 5,000 bp; N chr1 10100-10200; a zero-length contig join at chr1 15050; a 0-0 row.
  runs  A1 1000-2000 famA   class segments famA 1000-1600 (12 copies), famB 1600-2000 (8)                 a run with two families
        A2 3000-3500 famA   segment famA 3000-3300 (6)                                                    200 bp not assigned
        A3 5000-5400 famC   no class segment: the family of the catalogue run (7 confident copies)        fallback, said in the row
        A4 10000-10400 famA segment famA 10000-10400 (8); 100 bp on N                                     non-N denominator 300
        A5 15000-15100 famB segments famB 15000-15060, famD 15040-15100; over the contig join             20 bp carry two families
        A6 20000-20200 (no family, no segment)                                                            no link row
        A7 chr2 100-300 famA segment famA 50-250 (crosses the run border)                                 150 bp inside
        A8 1500-2200 famB   overlaps A1 (the same class segments: famA 100 bp, famB 400 bp)               runs that overlap
  famA: 5 runs, 1550 bp summed over its runs, 1450 bp genome-wide union, 1350 bp off N = 3.8682 % of 34,900 non-N bp
  tracts T1 inside famA of A1; T2 over the famA / famB border; T3 in A2 outside its segment; T4 over the border of A2; T5 outside every run
  E copies E1, E2 (in A1), E3 (in A1 and A8: one copy, two parent runs), E4 outside every run
  module spans M1 supported (A1), M4 candidate overlapping M1 by 50 bp, M2 and M3 candidates in A2 (overlap 50), J1 a recurring junction
Genome Fam2: the same runs and segments, no E layer (source absent): E columns blank, E_state not_scanned.
  T01 tables written; links (both fractions, non-N, multi-label, fallback, border); T02 family view; T03 run view; T04 nested features;
  T05 E tables (once per copy; zero is not 'not scanned'); T06 module spans (every candidate kept, never promoted); T07 audit rows;
  T08 checkpoint and determinism; T09 gate grunfam passes and fails on damaged copies; T10 rejoin: zero-length gap rows stay zero-length
usage: python -B -P -X utf8 tests/test_run_family.py [--keep]"""
import collections, csv, hashlib, os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_runfam_').replace('\\', '/'); KEEP = '--keep' in sys.argv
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


def text(path, s):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write(s)


text(f'{TMP}/genome/fam.fa.fai', 'chr1\t30000\t6\t80\t81\nchr2\t5000\t40000\t80\t81\n'); text(f'{TMP}/genome/fam.gaps.bed', 'chr1\t0\t0\nchr1\t10100\t10200\nchr1\t15050\t15050\n')
text(f'{TMP}/config/genomes.toml', ''.join(f'[genome.{g}]\nuse = true\nspecies = "Synthetic"\nprefix = "{g}"\nfasta = "{TMP}/genome/fam.fa"\ngaps = "{TMP}/genome/fam.gaps.bed"\n\n' for g in ('Fam', 'Fam2', 'Gp')))
text(f'{TMP}/config/settings.toml', f'[paths]\nrun_root = "{TMP}"\n[switches]\nsize_rule = "legacy_v49"\n')
ENV = dict(os.environ, SATCHAIN_CONFIG=f'{TMP}/config/genomes.toml', SATCHAIN_SETTINGS=f'{TMP}/config/settings.toml', SATCHAIN_ROOT=TMP, PYTHONHASHSEED='0')
for k in ('SATCHAIN_GENOMES', 'SATCHAIN_GATE_ACCEPT'): ENV.pop(k, None)
FC = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'layer', 'feature_id', 'bp', 'strand', 'feature_class', 'library', 'library_id', 'evidence_label', 'evidence_label_overlap', 'status', 'motif', 'unit_bp',
      'size_bin_legacy_v49', 'size_bin_design', 'source', 'source_row', 'detail']
F = []
def feat(layer, fid, c, s, e, **kw): F.append(dict(dict(genome='Fam', chrom=c, start0=s, end=e, layer=layer, feature_id=fid, bp=e - s, source=layer + '_src', source_row=len(F) + 1), **kw))
for i, c, s, e, fam, arr, nc in (('A1', 'chr1', 1000, 2000, 'famA', 'X1', 20), ('A2', 'chr1', 3000, 3500, 'famA', 'X2', 9), ('A3', 'chr1', 5000, 5400, 'famC', 'X3', 7), ('A4', 'chr1', 10000, 10400, 'famA', 'X4', 8), ('A5', 'chr1', 15000, 15100, 'famB', 'X5', 5),
                                 ('A6', 'chr1', 20000, 20200, '', 'X7', 4), ('A7', 'chr2', 100, 300, 'famA', 'X6', 4), ('A8', 'chr1', 1500, 2200, 'famB', 'X1b', 14)):
    feat('monomer_run', i, c, s, e, array_id=arr, library='satDNA', library_id=fam, feature_class='satellite', detail=f'tier=major;n_conf={nc};label_source=x')
SEG = [('S1', 'chr1', 1000, 1600, 'famA', 12), ('S2', 'chr1', 1600, 2000, 'famB', 8), ('S3', 'chr1', 3000, 3300, 'famA', 6), ('S4', 'chr1', 10000, 10400, 'famA', 8), ('S5', 'chr1', 15000, 15060, 'famB', 3), ('S6', 'chr1', 15040, 15100, 'famD', 3), ('S7', 'chr2', 50, 250, 'famA', 4)]
for i, c, s, e, fam, n in SEG: feat('class_segment', i, c, s, e, library='satDNA', library_id=fam, evidence_label='monomer_satellite')
for i, s, e in (('T1', 1100, 1150), ('T2', 1580, 1620), ('T3', 3350, 3400), ('T4', 3480, 3520), ('T5', 25000, 25050)): feat('motif_tract', i, 'chr1', s, e, strand='+', feature_class='exact_tract', library='E', library_id='Fam_M_AC', motif='AC', unit_bp=2)
for i, s, e, lib, sd in (('E1', 1200, 1220, 'Fam_E_a', '+'), ('E2', 1300, 1330, 'Fam_E_b', '-'), ('E3', 1900, 1920, 'Fam_E_a', '+'), ('E4', 26000, 26010, 'Fam_E_a', '+')):
    feat('E_element', i, 'chr1', s, e, strand=sd, library='E', library_id=lib, motif='AC', status='scan=element;calibrated=element;e_recurrence=SUPPORTED_PROVISIONAL;module_recurrence=NOT_TESTED;module_periodicity=NOT_TESTED')
feat('compound_module', 'M1', 'chr1', 1150, 1350, feature_class='E_module_span', library='E', library_id='Fam_CM_a', motif='AC', status='test=module_support;e_recurrence=SUPPORTED;module_recurrence=SUPPORTED_PROVISIONAL;module_periodicity=UNRESOLVED')
feat('compound_module', 'M4', 'chr1', 1300, 1400, feature_class='E_module_span', library='E', library_id='Fam_CM_b', motif='AC', status='test=no_module_support;reason=few_copies')
feat('compound_module', 'M2', 'chr1', 3100, 3250, feature_class='E_module_span', library='E', library_id='Fam_CM_a', motif='AC', status='test=no_module_support;reason=low_power')
feat('compound_module', 'M3', 'chr1', 3200, 3300, feature_class='E_module_span', library='E', library_id='Fam_CM_a', motif='AC', status='test=no_module_support')
feat('compound_module', 'J1', 'chr1', 5100, 5110, feature_class='recurring_junction', motif='AC', status='copies_in_group=4'); feat('compound_block', 'B1', 'chr1', 1150, 1350, feature_class='compound', library='E', library_id='Fam_E_a;Fam_E_b', motif='AC')
feat('gap', 'G0', 'chr1', 0, 0, feature_class='zero_length_row_at_chromosome_start'); feat('gap', 'G1', 'chr1', 10100, 10200, feature_class='assembly_gap'); feat('gap', 'G2', 'chr1', 15050, 15050, feature_class='contig_join_zero_length')
F.sort(key=lambda r: (r['chrom'], r['start0'], r['end'], r['layer'], r['feature_id'])); wr(f'{TMP}/rejoin/feature_layers_Fam.tsv', FC, F, ['synthetic rejoin table'])
F2 = [dict(r, genome='Fam2') for r in F if r['layer'] != 'E_element']; wr(f'{TMP}/rejoin/feature_layers_Fam2.tsv', FC, F2)
SRCC = ['genome', 'source', 'layer', 'state', 'path', 'rows_in_file', 'rows_in_scope', 'rows_written', 'md5', 'note']
wr(f'{TMP}/rejoin/sources.tsv', SRCC, [dict(genome='Fam', source='element_copies', layer='E_element', state='present', path='x', rows_in_file=4, rows_in_scope=4, rows_written=4), dict(genome='Fam2', source='element_copies', layer='E_element', state='absent', path='nowhere')])
wr(f'{TMP}/fork/Fam/evidence_segments.tsv', ['genome', 'segment_id', 'chrom', 'start0', 'end', 'n_copies'], [dict(genome='Fam', segment_id=i, chrom=c, start0=s, end=e, n_copies=n) for i, c, s, e, fam, n in SEG])


def run(script, args):
    p = subprocess.run(PY + [os.path.join(CODE, script)] + args, capture_output=True, text=True, encoding='utf-8', env=ENV); return p.returncode, p.stdout + p.stderr


# ------------------------------------------------------------------------------------------------ T01 links
rc, log = run('run_family_tables.py', ['--genomes', 'Fam', 'Fam2']); O = f'{TMP}/run_family/Fam'; O2 = f'{TMP}/run_family/Fam2'
check('T01 the tables are written for both genomes (paths from the config), DONE.json last, no .tmp left', rc == 0 and os.path.exists(f'{O}/DONE.json') and len([f for f in os.listdir(O) if f.endswith('.tsv')]) == 13 and not [f for f in os.listdir(O) if f.endswith('.tmp')], log[-800:] if rc else '')
if rc: print(log); sys.exit(1)
LK = {(r['run_id'], r['family_id']): r for r in rd(f'{O}/run_satDNA_links.tsv')}; g = lambda k, *c: tuple(LK[k][x] for x in c)
check('T01 a run with two families: one link each, fractions of the run on both denominators', sorted(k for k in LK if k[0] == 'A1') == [('A1', 'famA'), ('A1', 'famB')]
      and g(('A1', 'famA'), 'within_run_family_union_bp', 'frac_run_nonN', 'frac_run_total', 'n_monomer_copies', 'is_catalogue_family') == ('600', '0.6', '0.6', '12', 'yes') and g(('A1', 'famB'), 'within_run_family_union_bp', 'frac_run_nonN', 'is_catalogue_family') == ('400', '0.4', 'no'),
      str(g(('A1', 'famA'), 'within_run_family_union_bp', 'frac_run_nonN', 'n_monomer_copies')))
check('T01 a run on N: the non-N numerator and denominator (POS- A4: 300 of 300 non-N bp; total 400 of 400); a run off N has equal denominators (NEG- A2)',
      g(('A4', 'famA'), 'within_run_family_union_bp', 'within_run_family_nonN_bp', 'run_total_bp', 'run_nonN_bp', 'frac_run_nonN', 'frac_run_total') == ('400', '300', '400', '300', '1.0', '1.0')
      and g(('A2', 'famA'), 'within_run_family_union_bp', 'within_run_family_nonN_bp', 'run_total_bp', 'run_nonN_bp', 'frac_run_nonN') == ('300', '300', '500', '500', '0.6'), str(g(('A4', 'famA'), 'within_run_family_nonN_bp', 'run_nonN_bp')))
check('T01 no class segment under the run: the family of the catalogue run, said in the row, copies from n_conf; a run without any family has no link',
      g(('A3', 'famC'), 'assignment_source', 'within_run_family_union_bp', 'n_monomer_copies', 'copies_basis') == ('catalogue_run_family', '400', '7', 'n_conf of the catalogue run') and not [k for k in LK if k[0] == 'A6'] and LK[('A1', 'famA')]['assignment_source'] == 'class_segments')
check('T01 two families on the same bases: multi-label bp reported, never given to one family (POS- A5 20 bp; NEG- A1 0 bp)', g(('A5', 'famB'), 'within_run_family_union_bp', 'multi_label_bp') == ('60', '20') and g(('A5', 'famD'), 'within_run_family_union_bp', 'multi_label_bp') == ('60', '20')
      and LK[('A1', 'famA')]['multi_label_bp'] == '0')
check('T01 a segment crossing the run border is clipped to the run; share of the family that lies in the run', g(('A7', 'famA'), 'within_run_family_union_bp', 'frac_run_total') == ('150', '0.75')
      and g(('A1', 'famA'), 'frac_of_family_union_in_run') == ('0.413793',) and g(('A3', 'famC'), 'frac_of_family_union_in_run') == ('1.0',), str(g(('A1', 'famA'), 'frac_of_family_union_in_run')))

# ------------------------------------------------------------------------------------------------ T02 family view
FS = {r['family_id']: r for r in rd(f'{O}/satDNA_by_run_summary.tsv')}; a = FS['famA']
check('T02 view A: runs, arrays, chromosomes, copies and bp of a family are separate numbers', (a['n_distinct_runs'], a['n_distinct_arrays'], a['n_distinct_chromosomes'], a['copy_count'], a['assigned_raw_bp'], a['sum_of_within_run_union_bp'], a['assigned_union_bp'], a['assigned_union_nonN_bp'])
      == ('5', '5', '2', '42', '1550', '1550', '1450', '1350') and (FS['famB']['n_distinct_runs'], FS['famB']['sum_of_within_run_union_bp'], FS['famB']['assigned_union_bp']) == ('3', '860', '460') and set(FS) == {'famA', 'famB', 'famC', 'famD'},
      str({k: (r['n_distinct_runs'], r['assigned_union_bp']) for k, r in FS.items()}))
check('T02 percentages with their denominator: non-N first (1350 / 34,900), assembly kept (1450 / 35,000); share of the 8 eligible runs', (a['pct_nonN_genome'], a['pct_total_genome'], a['headline_denominator'], a['eligible_runs'], a['pct_of_eligible_runs'], a['assembly_nonN_bp'])
      == ('3.8682', '4.1429', 'assembly_without_N', '8', '62.5', '34900'), str((a['pct_nonN_genome'], a['pct_total_genome'], a['pct_of_eligible_runs'])))

# ------------------------------------------------------------------------------------------------ T03 run view
RC = {r['run_id']: r for r in rd(f'{O}/run_composition_summary.tsv')}; h = lambda i, *c: tuple(RC[i][x] for x in c)
check('T03 view B: every run has a row (8), with its composition vector, dominant and minor family', len(RC) == 8 and h('A1', 'n_families', 'family_composition', 'dominant_family', 'minor_families', 'dominant_frac_run_nonN', 'satDNA_union_bp', 'unassigned_bp') == ('2', 'famA:600;famB:400', 'famA', 'famB', '0.6', '1000', '0')
      and h('A8', 'family_composition', 'dominant_family', 'unassigned_bp') == ('famB:400;famA:100', 'famB', '200'), str(h('A8', 'family_composition', 'unassigned_bp')))
check('T03 the part of a run that no family covers is reported, not forced into a family; a run without family keeps its row', h('A2', 'satDNA_union_bp', 'unassigned_bp', 'unassigned_nonN_bp') == ('300', '200', '200') and h('A6', 'n_families', 'assignment_source', 'unassigned_bp', 'dominant_family') == ('0', 'no_family', '200', ''))
check('T03 N and joins of a run: N bp outside the non-N denominator (A4), a zero-length join counted (A5), none elsewhere (NEG- A1)', h('A4', 'run_N_bp', 'run_nonN_bp', 'satDNA_union_bp', 'satDNA_union_nonN_bp', 'unassigned_nonN_bp', 'n_joins_inside') == ('100', '300', '400', '300', '0', '0')
      and h('A5', 'n_joins_inside', 'run_N_bp', 'multi_label_bp', 'satDNA_union_bp') == ('1', '0', '20', '100') and h('A1', 'n_joins_inside', 'run_N_bp') == ('0', '0'), str(h('A5', 'n_joins_inside', 'multi_label_bp')))
check('T03 nested features of a run counted on their own (raw beside union): tracts, E copies, supported and candidate module spans', h('A1', 'motif_tracts', 'motif_union_bp', 'E_copies', 'E_raw_bp', 'E_union_bp', 'supported_module_spans', 'candidate_module_spans', 'compound_blocks') == ('2', '90', '3', '70', '70', '1', '1', '1')
      and h('A2', 'candidate_module_spans', 'candidate_module_raw_bp', 'candidate_module_union_bp', 'supported_module_spans', 'motif_tracts', 'motif_raw_bp') == ('2', '250', '200', '0', '2', '70') and h('A3', 'recurring_junctions') == ('1',), str(h('A2', 'candidate_module_raw_bp', 'candidate_module_union_bp')))

# ------------------------------------------------------------------------------------------------ T04 nested features
PR = {(r['run_id'], r['feature'], r['sub_id'], r['relation']): r for r in rd(f'{O}/run_feature_profiles.tsv')}
check('T04 view C: relation of a nested feature to the family segments (inside one family, over two families, outside the segments, over the run border)',
      PR[('A1', 'motif_tract', '(AC)n', 'inside_one_family')]['family_ids'] == 'famA' and PR[('A1', 'motif_tract', '(AC)n', 'spans_two_or_more_families')]['family_ids'] == 'famA;famB' and PR[('A2', 'motif_tract', '(AC)n', 'outside_family_segments')]['bp_union'] == '50'
      and PR[('A2', 'motif_tract', '(AC)n', 'crosses_run_border')]['bp_raw'] == '20' and PR[('A1', 'E_element', 'Fam_E_a', 'inside_one_family')]['n_features'] == '1' and ('A1', 'supported_module_span', 'Fam_CM_a', 'inside_one_family') in PR
      and ('A1', 'candidate_module_span', 'Fam_CM_b', 'inside_one_family') in PR, str(sorted(k for k in PR if k[0] == 'A1'))[:400])

# ------------------------------------------------------------------------------------------------ T05 E tables (CR2)
EI = {r['E_copy_id']: r for r in rd(f'{O}/satDNA_E_instances.tsv')}; EL = {r['run_id']: r for r in rd(f'{O}/satDNA_E_composition_by_locus.tsv')}; EFL = {(r['run_id'], r['E_library_id']): r for r in rd(f'{O}/satDNA_E_family_locus_counts.tsv')}
check('T05 every E copy once: a copy in two runs is one row with two parents; a copy outside every run is kept', len(EI) == 4 and (EI['E3']['n_parent_runs'], EI['E3']['parent_run_ids'], EI['E3']['relation_to_runs']) == ('2', 'A1;A8', 'inside_run') and EI['E4']['relation_to_runs'] == 'outside_runs'
      and (EI['E1']['supported_module_span_ids'], EI['E2']['supported_module_span_ids'], EI['E2']['candidate_module_span_ids'], EI['E1']['satDNA_family_ids']) == ('M1', 'M1', 'M4', 'famA'), str({k: r['parent_run_ids'] for k, r in EI.items()}))
check('T05 E composition per run: counts, per-family shares, rate per non-N kb; a run without E copies stays in the table as no_E_detected (not validated absence)', (EL['A1']['E_state'], EL['A1']['n_E_instances'], EL['A1']['n_E_families'], EL['A1']['E_family_composition'], EL['A1']['E_instances_per_kb_nonN'])
      == ('E_detected', '3', '2', 'Fam_E_a:2;Fam_E_b:1', '3.0') and (EL['A2']['E_state'], EL['A2']['n_E_instances'], EL['A2']['scan_power_status']) == ('no_E_detected', '0', 'NOT_TESTED') and len(EL) == 8
      and (EFL[('A1', 'Fam_E_a')]['n_copies'], EFL[('A1', 'Fam_E_a')]['proportion_of_run_E_copies'], EFL[('A8', 'Fam_E_a')]['n_copies']) == ('2', '0.666667', '1'), str((EL['A1']['E_family_composition'], EL['A2']['E_state'])))
EF = {r['catalogue_family']: r for r in rd(f'{O}/satDNA_E_composition_by_family.tsv')}
check('T05 per family: the equal-locus mean (0.75 per kb over 4 runs) and the abundance-weighted rate (1.5 per kb) side by side', (EF['famA']['n_runs'], EF['famA']['n_runs_with_E'], EF['famA']['equal_locus_mean_E_per_kb_nonN'], EF['famA']['abundance_weighted_E_per_kb_nonN'], EF['famA']['E_state'])
      == ('4', '1', '0.75', '1.5', 'E_detected') and EF['famC']['E_state'] == 'no_E_detected', str((EF['famA']['equal_locus_mean_E_per_kb_nonN'], EF['famA']['abundance_weighted_E_per_kb_nonN'])))
EL2 = {r['run_id']: r for r in rd(f'{O2}/satDNA_E_composition_by_locus.tsv')}; R2 = {r['run_id']: r for r in rd(f'{O2}/run_composition_summary.tsv')}
check('T05 E layer absent (genome Fam2): not_scanned and blank cells, never zero; the instance table is empty', len(EL2) == 8 and all(r['E_state'] == 'not_scanned' and r['n_E_instances'] == '' and r['E_union_bp'] == '' for r in EL2.values()) and R2['A1']['E_copies'] == ''
      and rd(f'{O2}/satDNA_E_instances.tsv') == [] and R2['A1']['satDNA_union_bp'] == '1000', str(EL2['A1']['E_state']))
EO = {(r['run_id'], r['E_left'], r['E_right']): r for r in rd(f'{O}/satDNA_E_order_profiles.tsv')}; EV = {r['layer']: r for r in rd(f'{O}/satDNA_E_overlaps.tsv')}
check('T05 neighbouring E copies are described and carry NOT_TESTED; E union bp inside other layers', (EO[('A1', 'Fam_E_a', 'Fam_E_b')]['spacing_bp_median'], EO[('A1', 'Fam_E_a', 'Fam_E_b')]['strand_right'], EO[('A1', 'Fam_E_a', 'Fam_E_b')]['evidence_status']) == ('80', '-', 'NOT_TESTED')
      and all(r['evidence_status'] == 'NOT_TESTED' for r in EO.values()) and (EV['monomer_run']['E_union_bp_in_layer'], EV['supported_module_span']['E_union_bp_in_layer'], EV['candidate_module_span']['E_union_bp_in_layer'], EV['monomer_run']['E_union_bp']) == ('70', '50', '30', '80'),
      str({k: r['E_union_bp_in_layer'] for k, r in EV.items()}))

# ------------------------------------------------------------------------------------------------ T06 module spans (CR7)
SP = {r['span_id']: r for r in rd(f'{O}/candidate_module_spans.tsv')}; MC = {r['span_class']: r for r in rd(f'{O}/module_span_counts.tsv')}
check('T06 every tested span is kept with its class; a span without module support is a candidate with its reason, never a supported module (POS- M1; NEG- M2, M3, M4)', len(SP) == 5 and {k: r['span_class'] for k, r in SP.items()}
      == dict(M1='supported_module_span', M2='candidate_module_span', M3='candidate_module_span', M4='candidate_module_span', J1='recurring_junction') and (SP['M2']['test_result'], SP['M2']['reason_not_promoted'], SP['M3']['reason_not_promoted']) == ('no_module_support', 'low_power', '')
      and SP['M1']['reason_not_promoted'] == '', str({k: r['span_class'] for k, r in SP.items()}))
check('T06 statuses as the layer gives them, NOT_TESTED where it gives none; links to runs, families, E copies and to the supported span a candidate overlaps', (SP['M1']['module_recurrence_status'], SP['M1']['module_periodicity_status'], SP['M2']['module_recurrence_status'], SP['M2']['cross_species_status'])
      == ('SUPPORTED_PROVISIONAL', 'UNRESOLVED', 'NOT_TESTED', 'NOT_TESTED') and (SP['M1']['run_ids'], SP['M1']['E_copy_ids'], SP['M1']['E_composition'], SP['M4']['overlapping_supported_span_ids'], SP['M2']['overlapping_candidate_span_ids'], SP['M2']['satDNA_family_ids'])
      == ('A1', 'E1;E2', 'Fam_E_a:1;Fam_E_b:1', 'M1', 'M3', 'famA'), str((SP['M1']['E_copy_ids'], SP['M4']['overlapping_supported_span_ids'])))
m = lambda k: (MC[k]['spans'], MC[k]['bp_raw_summed'], MC[k]['bp_union'])
check('T06 counts per class, raw beside union: supported 1 / 200 / 200; candidates 3 / 350 / 300; junction 1 / 10 / 10', (m('supported_module_span'), m('candidate_module_span'), m('recurring_junction')) == (('1', '200', '200'), ('3', '350', '300'), ('1', '10', '10'))
      and '50 bp shared with supported spans' in MC['candidate_module_span']['note'], str(m('candidate_module_span')))

# ------------------------------------------------------------------------------------------------ T07 audit
AU = collections.defaultdict(list)
for r in rd(f'{O}/overlap_audit.tsv'): AU[r['check']].append(r)
ids = lambda c: sorted(r['id'] for r in AU[c])
check('T07 audit: links reproduce both summaries (OK); overlapping runs, N, join, multi-label bp, a run without family and a segment over a border are FLAG rows', AU['links_reproduce_family_summary'][0]['state'] == 'OK' and AU['links_reproduce_run_summary'][0]['state'] == 'OK'
      and ids('family_union_vs_sum_of_runs') == ['famA', 'famB'] and ids('run_on_N') == ['A4'] and ids('run_over_contig_join') == ['A5'] and ids('run_multi_label_bp') == ['A5'] and ids('run_without_family') == ['A6']
      and (AU['class_segments_crossing_a_run_border'][0]['value'], AU['class_segments_crossing_a_run_border'][0]['state']) == ('2', 'FLAG'), str({k: ids(k) for k in AU})[:500])
ou = {r['id']: r for r in AU['features_outside_every_run']}; pi = {r['id']: r['value'] for r in AU['layer_pair_intersection_bp']}
check('T07 audit: features outside every run are counted (tract T5, E copy E4), layer x layer intersections kept (runs x exact tracts 160 bp)', (ou['motif_tract']['value'], ou['E_element']['value']) == ('1', '1') and '50 bp' in ou['motif_tract']['note']
      and pi['monomer_run x motif_tract'] == '160' and pi['motif_tract x E_element'] == '0', str(pi))

# ------------------------------------------------------------------------------------------------ T08 checkpoint, determinism
def digest(d): return {f: hashlib.md5(open(os.path.join(d, f), 'rb').read()).hexdigest() for f in sorted(os.listdir(d)) if f.endswith('.tsv')}
d1 = digest(O); rc, log = run('run_family_tables.py', ['--genomes', 'Fam']); skip = 'taken from the checkpoint' in log; rc2, log2 = run('run_family_tables.py', ['--genomes', 'Fam', '--fresh'])
check('T08 a finished genome is skipped when its inputs are unchanged; --fresh does it again and gives the same bytes (13 tables)', rc == 0 and skip and rc2 == 0 and 'taken from the checkpoint' not in log2 and digest(O) == d1 and len(d1) == 13, log[-200:])

# ------------------------------------------------------------------------------------------------ T09 the gate
def gate(rep, tag): return run_env('gates_report.py', ['grunfam', '--tree', TMP, '--report', rep], dict(ENV, SATCHAIN_GATE_LOGDIR=f'{TMP}/logs_{tag}'))
def run_env(script, args, env):
    p = subprocess.run(PY + [os.path.join(CODE, script)] + args, capture_output=True, text=True, encoding='utf-8', env=env); return p.returncode, p.stdout + p.stderr
rc, lg = gate(f'{TMP}/run_family', 'ok'); npass = sum(l.startswith('PASS') for l in lg.split('\n'))
check('T09 gate grunfam PASSES on both genomes (7 items each)', rc == 0 and 'FAIL' not in lg and npass == 14, f'exit {rc}; {npass} PASS' + ('' if rc == 0 else '\n' + lg[-1500:]))
def cell(path, pick, col, val):
    L = open(path, encoding='utf-8').read().split('\n'); hh = next(i for i, l in enumerate(L) if l and not l.startswith('#')); cols = L[hh].split(TAB); n = 0
    for i in range(hh + 1, len(L)):
        if not L[i]: continue
        f = L[i].split(TAB); r = dict(zip(cols, f))
        if pick(r): f[cols.index(col)] = str(val); L[i] = TAB.join(f); n += 1
    assert n == 1, (path, col, n)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write('\n'.join(L))
def lines(path, fn):
    s = open(path, encoding='utf-8').read(); t = fn(s); assert t != s, path
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write(t)
def damaged(tag, fn):
    d = f'{TMP}/damaged_{tag}'; shutil.copytree(f'{TMP}/run_family', d); fn(f'{d}/Fam'); rc, lg = gate(d, 'dmg_' + tag); return rc, [l.split()[1] for l in lg.split('\n') if l.startswith('FAIL')]
D = {t: damaged(t, f) for t, f in (
    ('link', lambda d: cell(f'{d}/run_satDNA_links.tsv', lambda r: (r['run_id'], r['family_id']) == ('A4', 'famA'), 'within_run_family_nonN_bp', 400)),
    ('frac', lambda d: cell(f'{d}/run_satDNA_links.tsv', lambda r: (r['run_id'], r['family_id']) == ('A2', 'famA'), 'frac_run_nonN', 1.0)),
    ('fam', lambda d: cell(f'{d}/satDNA_by_run_summary.tsv', lambda r: r['family_id'] == 'famB', 'n_distinct_runs', 5)),
    ('run', lambda d: cell(f'{d}/run_composition_summary.tsv', lambda r: r['run_id'] == 'A2', 'unassigned_bp', 0)),
    ('norun', lambda d: lines(f'{d}/run_composition_summary.tsv', lambda s: '\n'.join(l for l in s.split('\n') if '\tA6\t' not in l))),
    ('etwice', lambda d: lines(f'{d}/satDNA_E_instances.tsv', lambda s: s + next(l for l in s.split('\n') if '\tE3\t' in l or l.startswith('Fam\tE3\t')) + '\n')),
    ('lost', lambda d: lines(f'{d}/candidate_module_spans.tsv', lambda s: '\n'.join(l for l in s.split('\n') if '\tM3\t' not in l))),
    ('promoted', lambda d: cell(f'{d}/candidate_module_spans.tsv', lambda r: r['span_id'] == 'M2', 'span_class', 'supported_module_span')),
    ('done', lambda d: os.remove(f'{d}/DONE.json')))}
check('T09 gate FAILS when the non-N bp of a link still hold the bp on N', D['link'][0] == 1 and 'grunfam_links_Fam' in D['link'][1], str(D['link']))
check('T09 gate FAILS on a fraction that does not follow from its bp', D['frac'][0] == 1 and D['frac'][1] == ['grunfam_links_Fam'], str(D['frac']))
check('T09 gate FAILS when a family row does not equal its links', D['fam'][0] == 1 and D['fam'][1] == ['grunfam_families_Fam'], str(D['fam']))
check('T09 gate FAILS when the unassigned bp of a run are forced to zero', D['run'][0] == 1 and D['run'][1] == ['grunfam_run_composition_Fam'], str(D['run']))
check('T09 gate FAILS when a run (the one without a family) is dropped from the run table', D['norun'][0] == 1 and 'grunfam_runs_Fam' in D['norun'][1], str(D['norun']))
check('T09 gate FAILS when an E copy has two rows', D['etwice'][0] == 1 and D['etwice'][1] == ['grunfam_E_once_Fam'], str(D['etwice']))
check('T09 gate FAILS when a candidate module span is deleted', D['lost'][0] == 1 and D['lost'][1] == ['grunfam_module_spans_Fam'], str(D['lost']))
check('T09 gate FAILS when a span without module support is written as supported', D['promoted'][0] == 1 and D['promoted'][1] == ['grunfam_module_spans_Fam'], str(D['promoted']))
check('T09 gate FAILS on an unfinished genome folder (no DONE.json)', D['done'][0] == 1, str(D['done']))

# ------------------------------------------------------------------------------------------------ T10 rejoin: zero-length rows of the gap BED
import layers_common as LC
wr(f'{TMP}/run/cat59/59_catalogue_Gp.tsv', ['run_id', 'chrom', 'start0', 'end', 'source', 'array_id', 'unit_bp', 'dominant_class', 'family', 'element_class', 'tier', 'n_conf'],
   [dict(run_id='Gp_R1', chrom='chr1', start0=15000, end=15100, source='existing', array_id='Gp_A1', unit_bp=50, dominant_class='C01', family='GpSat01', element_class='satellite', tier='major', n_conf=6)])
for lib, f in (('satlib_labels', 'satDNA_library.tsv'), ('epath/library', 'E_library.tsv')):
    wr(f'{TMP}/{lib}/{f}', ['library_id', 'entry_type', 'genome', 'scan_name'], []); wr(f'{TMP}/{lib}/MANIFEST.tsv', LC.MANIFEST_COLS, [dict(file=f, rows=0, md5=LC.md5(f'{TMP}/{lib}/{f}'), source_stage='test', library=lib, version='test')])
wr(f'{TMP}/fork/Gp/evidence_classes.tsv', ['genome', 'set', 'array_id', 'monomer_class', 'evidence_label'], []); wr(f'{TMP}/fork/Gp/evidence_segments.tsv', ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'segment_id', 'evidence_label'], [])
rc, log = run('rejoin_layers.py', ['--genomes', 'Gp', '--run', TMP, '--out', f'{TMP}/rejoin_gp', '--defs', f'{TMP}/nodefs', '--fresh']); GP = [r for r in rd(f'{TMP}/rejoin_gp/feature_layers_Gp.tsv') if r['layer'] == 'gap'] if rc == 0 else []
gp = {r['start0']: r for r in GP}
check('T10 rejoin: a zero-length row of the gap BED stays zero-length (bp 0) and says what it is; a row with N is an assembly gap (POS- join at 15050, 0-0 row; NEG- N block)', rc == 0 and len(GP) == 3
      and (gp['15050']['end'], gp['15050']['bp'], gp['15050']['feature_class']) == ('15050', '0', 'contig_join_zero_length') and (gp['0']['end'], gp['0']['bp'], gp['0']['feature_class']) == ('0', '0', 'zero_length_row_at_chromosome_start')
      and (gp['10100']['end'], gp['10100']['bp'], gp['10100']['feature_class']) == ('10200', '100', 'assembly_gap') and sum(int(r['bp']) for r in GP) == 100, log[-600:] if rc else str([(r['start0'], r['end'], r['feature_class']) for r in GP]))
SG = [r for r in rd(f'{TMP}/rejoin_gp/sources.tsv') if r['layer'] == 'gap'] if rc == 0 else [{}]
check('T10 rejoin: the three rows of the gap BED are conserved (rows in the file = rows written)', rc == 0 and (SG[0]['rows_in_file'], SG[0]['rows_written']) == ('3', '3'), str(SG[0]))
rc, log = run('rejoin_layers.py', ['--genomes', 'Gp', '--run', TMP, '--out', f'{TMP}/rejoin_gp_old', '--defs', f'{TMP}/nodefs', '--fresh', '--joins-as-1bp']); OLD = [r for r in rd(f'{TMP}/rejoin_gp_old/feature_layers_Gp.tsv') if r['layer'] == 'gap'] if rc == 0 else []
check('T10 way back: --joins-as-1bp writes the rows as before (1 bp, assembly_gap)', rc == 0 and sorted((r['start0'], r['end'], r['feature_class']) for r in OLD) == [('0', '1', 'assembly_gap'), ('10100', '10200', 'assembly_gap'), ('15050', '15051', 'assembly_gap')], str(OLD)[:300])
rc, log = run('rejoin_layers.py', ['--genomes', 'Gp', '--run', TMP, '--out', f'{TMP}/rejoin_gp_reg', '--defs', f'{TMP}/nodefs', '--fresh', '--region', 'chr1:15000-15100']); RG = [r for r in rd(f'{TMP}/rejoin_gp_reg/feature_layers_Gp.tsv') if r['layer'] == 'gap'] if rc == 0 else []
check('T10 a zero-length join inside a test region is still in scope', rc == 0 and [(r['start0'], r['end']) for r in RG] == [('15050', '15050')], str(RG)[:200])

nfail = sum(1 for _, ok in RES if not ok); print(f'\n{len(RES) - nfail} of {len(RES)} checks passed; {round(time.time() - T0, 1)} s; folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nfail else 0)
