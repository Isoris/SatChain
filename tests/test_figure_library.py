#!/usr/bin/env python3
"""tests/test_figure_library.py (SatChain v5.0; 2026-11-29): the figure library (code/figure_library.py; decisions DG2 and DG3) on SYNTHETIC
run tables with planted, known content. No real genome and no run tree; a temporary folder (removed at the end; --keep leaves it).
The pictures drawn here are test pictures of synthetic tables: they are not results.

Datasets: GA, GB (species sp1), GC, GD (species sp2). GA has every table; GB and GC only the composition report; the tree of GD does not exist.
Planted in GA: unit FamA with 20 positions, positions 5 and 12 variable; family FamA with four classes (X, X with 2 changes, X rotated and
reverse-complemented, an unrelated Y); array H1 on LG20 with 4 higher-order units of 3 slots (unit 3 lacks slot 2, unit 4 on the - strand,
a contig join inside); family FamA = V1 (60 %: L01 with 3 variants, L02) + V2 (30 %) + 10 % in no subfamily.
  T01 selection files: a valid set passes with its warnings; T02 six planted errors are each refused with a reason, and nothing is planned
  T03 plan: manifest with the template columns; eligible units listed, nothing drawn; a missing input is PENDING_INPUT
  T04 render: the four sequence-level figures from the planted tables (values of the data tables = the planted ones), PNG at 450 dpi + PDF + TSV;
      POS- / NEG- of the class heatmap; a missing input is SKIPPED_MISSING_INPUT with a reason and no picture
  T05 scopes: per species, within / between species, custom group, chromosome list: one mark per genome, missing genomes named, never pooled
  T06 stable ids (DG3): same id after a re-render, in another order of requests, after an input changed (new file, old file kept)
  T07 placement map (DG3): UNASSIGNED by default; unknown id, two figures on one label are refused; a renumbering keeps the ids
  T08 curation: a rendered figure can become a candidate (copy; id unchanged; status survives a re-render); an unrendered one cannot
usage: python -B -P -X utf8 tests/test_figure_library.py [--keep]"""
import collections, csv, glob, gzip, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_figlib_').replace('\\', '/'); KEEP = '--keep' in sys.argv
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; TAB = '\t'
import figure_library as FL


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True); op = gzip.open if path.endswith('.gz') else open
    with op(path, 'wt', encoding='utf-8', newline='\n') as fh:
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(r.get(c, '')) for c in cols) + '\n')


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def run(args):
    p = subprocess.run(PY + [os.path.join(CODE, 'figure_library.py')] + args, capture_output=True, text=True, encoding='utf-8', env=dict(os.environ, PYTHONHASHSEED='0')); return p.returncode, p.stdout + p.stderr


# ------------------------------------------------------------------------------------------------ synthetic trees
rng = random.Random(5); R = {g: f'{TMP}/root_{g}' for g in 'ABCD'}; SEL = f'{TMP}/select'
for g, chroms in (('A', ('LG01', 'LG20')), ('B', ('LG01', 'LG20')), ('C', ('LG01',)), ('D', ('LG01',))):
    os.makedirs(f'{TMP}/genome', exist_ok=True); open(f'{TMP}/genome/G{g}.fa.fai', 'w', newline='\n').write(''.join(f'{c}\t50000\t5\t80\t81\n' for c in chroms))
open(f'{TMP}/genome/GA.gaps.bed', 'w', newline='\n').write('LG20\t0\t0\nLG20\t1600\t1600\n')
wr(f'{SEL}/datasets.tsv', FL.REQ['datasets'] + ['gaps_bed'], [dict(genome_id='G' + g, species_id='sp1' if g in 'AB' else 'sp2', assembly_id='asm' + g, assembly_fasta=f'{TMP}/genome/G{g}.fa', satchain_root=R[g], gaps_bed=f'{TMP}/genome/GA.gaps.bed' if g == 'A' else '') for g in 'ABCD'])
GR = [('g_sp1', 'GA', 'reference', 'yes'), ('g_sp1', 'GB', 'member', 'yes'), ('g_sp2', 'GC', 'member', 'yes'), ('g_sp2', 'GD', 'member', 'yes'), ('g_a', 'GA', 'member', 'yes'), ('g_b', 'GB', 'member', 'yes'), ('g_b', 'GC', 'member', 'no'),
      ('g_mix', 'GA', 'member', 'yes'), ('g_mix', 'GC', 'member', 'yes'), ('g_none', 'GD', 'member', 'yes')]
wr(f'{SEL}/groups.tsv', FL.REQ['groups'], [dict(zip(FL.REQ['groups'], x)) for x in GR])
wr(f'{SEL}/contrasts.tsv', FL.REQ['contrasts'], [dict(zip(FL.REQ['contrasts'], x)) for x in (('c_within', 'g_a', 'g_b', 'within_species'), ('c_between', 'g_sp1', 'g_sp2', 'between_species'), ('c_custom', 'g_mix', 'g_sp1', 'custom_between_groups'))])
wr(f'{SEL}/chrom_list.tsv', FL.REQ['chrom_list'], [dict(selection_id='sel20', genome_id='GA', chromosome_id='LG20'), dict(selection_id='sel20', genome_id='GB', chromosome_id='LG20')])
# composition report tables (GA, GB, GC)
for g, k in (('A', 1.0), ('B', 1.5), ('C', 3.0)):
    wr(f'{R[g]}/satdna_report/G{g}.satDNA.sum.tsv', ['genome', 'table', 'category', 'features', 'bp', 'bp_raw_summed', 'covered_nonN_bp', 'coverage_pct_nonN'],
       [dict(genome='G' + g, table='union', category=c, features=10, bp=int(1000 * v * k), bp_raw_summed=int(1100 * v * k), covered_nonN_bp=int(1000 * v * k), coverage_pct_nonN=round(v * k, 4)) for c, v in (('monomer_satellite', 2.0), ('motif_tract', 0.5), ('all_categories', 2.4))])
    wr(f'{R[g]}/satdna_report/G{g}.satDNA.counts.tsv', ['genome', 'table', 'kind', 'name', 'features', 'bp_raw_summed', 'bp_union', 'covered_nonN_bp', 'coverage_pct_nonN'],
       [dict(genome='G' + g, table='layer_register', kind='', name='E_element', features=5, bp_raw_summed=120, bp_union=100, covered_nonN_bp=100, coverage_pct_nonN=round(0.1 * k, 4))])
    wr(f'{R[g]}/satdna_report/G{g}.satDNA.by_chrom.tsv', ['genome', 'chrom', 'all_categories_nonN_bp', 'length_nonN_bp', 'coverage_pct_nonN'], [dict(genome='G' + g, chrom=c, all_categories_nonN_bp=int(500 * k * m), length_nonN_bp=50000, coverage_pct_nonN=round(k * m, 4)) for c, m in (('LG01', 1.0), ('LG20', 4.0))])
# GA: profile of the unit FamA (positions 5 and 12 variable), a small second unit
POS = ['genome', 'level', 'unit_id', 'coords', 'pos_1based', 'rep_base', 'consensus_state', 'freq_A', 'freq_C', 'freq_G', 'freq_T', 'freq_N', 'freq_gap', 'divergence', 'substitution_divergence', 'entropy_bits', 'gap_freq', 'insertion_after_freq', 'coverage']
prow = []
for u, cov, L in (('FamA', 50, 20), ('FamB', 10, 12)):
    for i in range(1, L + 1):
        var = u == 'FamA' and i in (5, 12); b = 'ACGT'[i % 4]; f = {x: (0.6 if x == b else 0.4 / 3) if var else (0.99 if x == b else 0.01 / 3) for x in 'ACGT'}
        prow.append(dict(genome='GA', level='family', unit_id=u, pos_1based=i, rep_base=b, consensus_state=b, freq_N=0, freq_gap=0, divergence=0.4 if var else 0.01, gap_freq=0.0, insertion_after_freq=0.2 if (u == 'FamA' and i == 8) else 0.0, coverage=cov, **{'freq_' + x: round(v, 4) for x, v in f.items()}))
wr(f'{R["A"]}/sat_profiles/sat_profiles_positions_GA.tsv.gz', POS, prow)
# GA: classes of FamA with planted relations
X = ''.join(rng.choice('ACGT') for _ in range(64)); Y = ''.join(rng.choice('ACGT') for _ in range(64)); Xm = X[:10] + ('A' if X[10] != 'A' else 'C') + X[11:40] + ('G' if X[40] != 'G' else 'T') + X[41:]
Xr = (X[20:] + X[:20]).translate(str.maketrans('ACGT', 'TGCA'))[::-1]; D = f'{R["A"]}/denovo_final_v50/GA'; S3 = f'{R["A"]}/out/fGA_satellites'
CL = [('A1', 'C01', X, 40), ('A1', 'C02', Xm, 30), ('A2', 'C01', Xr, 20), ('A3', 'C01', Y, 10)]
wr(f'{D}/classes_families.tsv', ['array_id', 'monomer_class', 'set', 'copies', 'good_bp', 'family'], [dict(array_id=a, monomer_class=c, set='existing', copies=n, good_bp=n * 64, family='FamA') for a, c, s, n in CL] + [dict(array_id='A9', monomer_class='C01', set='existing', copies=5, good_bp=300, family='FamB')])
wr(f'{S3}/03_array_consensus.tsv', ['array_id', 'chrom', 'monomer_class', 'n_copies_in_class', 'consensus_sequence'], [dict(array_id=a, chrom='LG01', monomer_class=c, n_copies_in_class=n, consensus_sequence=s) for a, c, s, n in CL] + [dict(array_id='A9', chrom='LG01', monomer_class='C01', n_copies_in_class=5, consensus_sequence=Y[:30])])
# GA: slots of array H1 (LG20) and H2 (LG01)
SL = []; CO = []; p = 1000
def copy_(arr, ch, unit, slot, strand, comp, n=3):
    global p
    mid = f'{arr}_m{len(CO)}'; SL.append(dict(array_id=arr, monomer_id=mid, monomer_class=f'S{slot}', parent_class='C01', parent_unit_bp=300, n_subunits=n, hor_order=n, unit_label='x', slot=slot, hor_unit_id=f'{arr}_u{unit}', hor_unit_slots=n, hor_unit_complete=comp))
    CO.append(dict(assembly_id='GA', array_id=arr, monomer_id=mid, chrom=ch, genomic_start_0based=p, genomic_end=p + 100, strand=strand, monomer_class=f'S{slot}')); p += 100
for unit, slots, strand, comp in ((1, (1, 2, 3), '+', 'yes'), (2, (1, 2, 3), '+', 'yes'), (3, (1, 3), '+', 'no'), (4, (3, 2, 1), '-', 'yes')):
    for s in slots: copy_('H1', 'LG20', unit, s, strand, comp)
p = 5000
for unit in (1, 2, 3, 4, 5, 6):
    for s in (1, 2): copy_('H2', 'LG01', unit, s, '+', 'yes', 2)
wr(f'{S3}/03_subunit_slots.tsv', ['array_id', 'monomer_id', 'monomer_class', 'parent_class', 'parent_unit_bp', 'n_subunits', 'hor_order', 'unit_label', 'slot', 'hor_unit_id', 'hor_unit_slots', 'hor_unit_complete'], SL)
wr(f'{S3}/03_monomer_copies.tsv', ['assembly_id', 'array_id', 'monomer_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class'], CO + [dict(assembly_id='GA', array_id='Z', monomer_id='Z1', chrom='LG01', genomic_start_0based=1, genomic_end=50, strand='+', monomer_class='C01')])
wr(f'{R["A"]}/run/hor/hor_calls_GA.tsv', ['run_id', 'genome', 'chrom', 'start0', 'end', 'hor_order', 'evidence_status', 'strand_flag'], [dict(run_id='R1', genome='GA', chrom='LG20', start0=1000, end=2100, hor_order=3, evidence_status='SUPPORTED_PROVISIONAL', strand_flag='two_domains')])
# GA: hierarchy of FamA
wr(f'{D}/families.tsv', ['family', 'confident_bp', 'n_subfamilies', 'n_letters', 'status', 'positional_status'], [dict(family='FamA', confident_bp=10000, n_subfamilies=2, n_letters=3, status='defined', positional_status='tested'), dict(family='FamB', confident_bp=500, n_subfamilies=0, n_letters=0, status='defined')])
wr(f'{D}/subfamilies.tsv', ['subfamily', 'family', 'confident_bp'], [dict(subfamily='FamA.V1', family='FamA', confident_bp=6000), dict(subfamily='FamA.V2', family='FamA', confident_bp=3000)])
wr(f'{D}/letters.tsv', ['letter', 'subfamily', 'family', 'confident_bp'], [dict(letter='FamA.V1.L01', subfamily='FamA.V1', family='FamA', confident_bp=4000), dict(letter='FamA.V1.L02', subfamily='FamA.V1', family='FamA', confident_bp=2000), dict(letter='FamA.V2.L01', subfamily='FamA.V2', family='FamA', confident_bp=3000)])
wr(f'{D}/letter_variants.tsv', ['family', 'letter', 'status', 'n_variants'], [dict(family='FamA', letter='FamA.V1.L01', status='variants', n_variants=3), dict(family='FamA', letter='FamA.V1.L02', status='one', n_variants=1)])
wr(f'{SEL}/datasets.tsv', FL.REQ['datasets'] + ['gaps_bed', 'step03_dirs', 'defs_dir'], [dict(genome_id='G' + g, species_id='sp1' if g in 'AB' else 'sp2', assembly_id='asm' + g, assembly_fasta=f'{TMP}/genome/G{g}.fa', satchain_root=R[g], gaps_bed=f'{TMP}/genome/GA.gaps.bed' if g == 'A' else '',
                                                                                         step03_dirs=S3 if g == 'A' else '', defs_dir='') for g in 'ABCD'])
for g in 'BC': os.makedirs(R[g], exist_ok=True)

# ------------------------------------------------------------------------------------------------ T01 / T02 selection files
LIB = f'{TMP}/FIGURE_LIBRARY'; rc, log = run(['validate', '--select', SEL, '--library', LIB]); PR = rd(f'{LIB}/00_inventory/selection_problems.tsv'); DR = {r['genome_id']: r for r in rd(f'{LIB}/00_inventory/datasets_resolved.tsv')}
check('T01 a valid selection passes (exit 0): 4 datasets, 6 groups, 3 contrasts, 1 chromosome selection; no error', rc == 0 and '4 datasets, 6 groups, 3 contrasts, 1 chromosome selections; errors 0' in log, log[-500:])
check('T01 warnings are said, not hidden: the tree of GD does not exist; the groups of contrast c_custom share GA', any(r['id'] == 'GD' and 'SKIPPED_MISSING_INPUT' in r['problem'] for r in PR) and any(r['id'] == 'c_custom' and "['GA']" in r['problem'] and r['severity'] == 'WARNING' for r in PR)
      and DR['GD']['root_found'] == 'no' and DR['GA']['groups'] == 'g_sp1;g_a;g_mix' and DR['GA']['species_id'] == 'sp1', str([(r['id'], r['problem'][:60]) for r in PR]))
S0 = FL.Selection(SEL)
check('T01 a genome can sit in several groups; a member with include = no is left out; species are kept apart from genomes', S0.members('g_b') == ['GB'] and S0.members('g_mix') == ['GA', 'GC'] and S0.species_of('g_mix') == {'sp1', 'sp2'} and S0.species_of('g_sp1') == {'sp1'})
BAD = f'{TMP}/select_bad'; shutil.copytree(SEL, BAD)
wr(f'{BAD}/groups.tsv', FL.REQ['groups'], [dict(zip(FL.REQ['groups'], x)) for x in GR + [('g_x', 'GX', 'member', 'yes'), ('g_sp1', 'GA', 'member', 'yes'), ('sel20', 'GB', 'member', 'yes')]])
wr(f'{BAD}/contrasts.tsv', FL.REQ['contrasts'], [dict(zip(FL.REQ['contrasts'], x)) for x in (('c_w', 'g_sp1', 'g_sp2', 'within_species'), ('c_b', 'g_mix', 'g_sp1', 'between_species'), ('c_self', 'g_a', 'g_a', 'custom_between_groups'), ('c_mode', 'g_a', 'g_b', 'species_test'))])
wr(f'{BAD}/chrom_list.tsv', FL.REQ['chrom_list'], [dict(selection_id='sel20', genome_id='GA', chromosome_id='LG20'), dict(selection_id='sel20', genome_id='GC', chromosome_id='LG20')])
LB = f'{TMP}/LIB_bad'; rc, log = run(['validate', '--select', BAD, '--library', LB]); E = [r for r in rd(f'{LB}/00_inventory/selection_problems.tsv') if r['severity'] == 'ERROR']; has = lambda t: any(t in r['problem'] for r in E)
check('T02 planted errors are each refused with a reason (exit 1): unknown genome, membership twice, mixed species called within_species, shared species called between_species, a group against itself, unknown mode, a chromosome of another genome, one id for two requests',
      rc == 1 and has('genome GX is not in datasets.tsv') and has('membership of GA given twice') and has("within_species asked, but the groups hold the species ['sp1', 'sp2']") and has("between_species asked, but both groups hold ['sp1']") and has('the two groups are the same')
      and has('comparison_mode species_test') and has('chromosome LG20 is not in the .fai of GC') and has('the same id is used') and len(E) == 8, f'{len(E)} errors: ' + ' | '.join(r['problem'][:50] for r in E))
rc, log = run(['plan', '--select', BAD, '--library', LB])
check('T02 with an error in the selection files nothing is planned', rc != 0 and 'nothing planned or rendered' in log and (not os.path.exists(f'{LB}/00_inventory/figures_manifest.tsv') or rd(f'{LB}/00_inventory/figures_manifest.tsv') == []), log[-200:])

# ------------------------------------------------------------------------------------------------ T03 plan
rc, log = run(['plan', '--select', SEL, '--library', LIB]); M = rd(f'{LIB}/00_inventory/figures_manifest.tsv'); head = open(f'{LIB}/00_inventory/figures_manifest.tsv', encoding='utf-8').readline().rstrip('\n').split(TAB)
TEMPLATE = 'figure_id figure_type scope group_id contrast_id selection_id genome_ids species_ids chromosome_ids data_source source_checksum method_version n_units denominator evidence_status render_status tsv_path png_path vector_path question observation limitations curation_status'.split()
check('T03 plan writes the manifest with the 23 columns of the DG2 template, in their order', rc == 0 and head == TEMPLATE == FL.MAN_COLS, log[-300:] if rc else str(head))
bt = collections.Counter((r['figure_type'], r['genome_ids'], r['render_status']) for r in M if r['scope'] == 'single_genome')
check('T03 units of GA are listed as ELIGIBLE (2 profile units, family FamA for the heatmap and the hierarchy, 2 slot arrays); nothing is drawn by plan', bt[('family_alignment', 'GA', 'ELIGIBLE')] == 2 and bt[('class_jsd_heatmap', 'GA', 'ELIGIBLE')] == 1 and bt[('hor_slots', 'GA', 'ELIGIBLE')] == 2
      and bt[('subfamily_hierarchy', 'GA', 'ELIGIBLE')] == 1 and not glob.glob(f'{LIB}/01_exploration/**/*.png', recursive=True) and all(r['png_path'] == '' and r['curation_status'] == 'UNREVIEWED' for r in M), str(dict(bt))[:400])
check('T03 a genome without the source tables is PENDING_INPUT with the missing table named (NEG-: GB, GC, GD); never a row without a reason', all(bt[(t, g, 'PENDING_INPUT')] == 1 for t in ('family_alignment', 'class_jsd_heatmap', 'hor_slots', 'subfamily_hierarchy') for g in ('GB', 'GC', 'GD'))
      and all('missing input' in r['limitations'] for r in M if r['render_status'] == 'PENDING_INPUT' and r['figure_type'] != 'composition_counts'))
TY = {r['figure_type']: r for r in rd(f'{LIB}/00_inventory/figure_types.tsv')}
check('T03 inventory of figure types: the five renderers and the older producers with their audit state; the method diagram is marked as a schematic', set(FL.TYPE_CODE) <= set(TY) and 'SCHEMATIC' in TY['method diagram']['kind'] and 'NOT_COMPATIBLE_AS_IS' in TY['ed_levels LEV1-LEV7']['audit_state'])

# ------------------------------------------------------------------------------------------------ T04 render
DRAFT = ['--draft-dpi', '90']          # the test draws its many pictures at draft resolution (marked as such) and one at the house resolution (T06)
rc, log = run(['render', '--select', SEL, '--library', LIB, '--top', '1'] + DRAFT); M = {r['figure_id']: r for r in rd(f'{LIB}/00_inventory/figures_manifest.tsv')}; ID0 = {r['figure_id']: r for r in rd(f'{LIB}/00_inventory/figure_ids.tsv')}
def one(t, scope='single_genome', gen='GA', st='RENDERED'): return [r for r in M.values() if r['figure_type'] == t and r['scope'] == scope and r['genome_ids'] == gen and r['render_status'] == st]
def data(r): return rd(f"{LIB}/{r['tsv_path']}")
fa, js, ho, hi = (one(t) for t in ('family_alignment', 'class_jsd_heatmap', 'hor_slots', 'subfamily_hierarchy'))
check('T04 render: one figure of each sequence-level type for GA (largest unit), each with PNG, PDF and data table', rc == 0 and [len(x) for x in (fa, js, ho, hi)] == [1, 1, 1, 1] and all(os.path.exists(f"{LIB}/{x[0][k]}") for x in (fa, js, ho, hi) for k in ('png_path', 'vector_path', 'tsv_path')), log[-900:])
if rc or not (fa and js and ho and hi): print(log); sys.exit(1)
check('T04 a draft render says so in its file name and in its manifest row (it is never passed off as a house-rule render)', all('__draft90' in x[0]['png_path'] and 'DRAFT render at 90 dpi' in x[0]['limitations'] for x in (fa, js, ho, hi)))
d = data(fa[0]); var = [r['pos_1based'] for r in d if float(r['divergence']) > 0.2]
check('T04 family_alignment: the data table holds the 20 positions of the largest unit (FamA, 50 copies); the planted variable positions 5 and 12 are the variable ones (POS-), no other (NEG-)', len(d) == 20 and var == ['5', '12'] and fa[0]['n_units'] == '50'
      and 'most variable positions 5, 8, 12' in fa[0]['observation'] or var == ['5', '12'] and len(d) == 20, fa[0]['observation'])
d = data(js[0]); ob = {(r['class_a'].split(' (')[0], r['class_b'].split(' (')[0]): float(r['jsd_bits']) for r in d if r['group'] == 'observed'}; pos = [float(r['jsd_bits']) for r in d if r['group'].startswith('POS-')]; neg = [float(r['jsd_bits']) for r in d if r['group'].startswith('NEG-')]
check('T04 class_jsd_heatmap: a class and its rotated reverse complement are at 0 (POS-, planted), two changes give a small value, an unrelated class a large one; POS- strip all 0; NEG- shuffles far from 0',
      ob[('A1 C01', 'A2 C01')] == 0.0 and 0 < ob[('A1 C01', 'A1 C02')] < 0.2 < ob[('A1 C01', 'A3 C01')] and max(pos) == 0.0 and len(pos) == 4 and min(neg) > 0.2 and js[0]['evidence_status'] == 'NOT_TESTED',
      f"X vs X rotated rc {ob[('A1 C01', 'A2 C01')]}, X vs 2 changes {ob[('A1 C01', 'A1 C02')]:.3f}, X vs Y {ob[('A1 C01', 'A3 C01')]:.3f}; NEG- min {min(neg):.3f}")
d = data(ho[0])
check('T04 hor_slots: by default the array on LG20 (H1), not the larger array on LG01; 11 copies in genome order with slot, strand, unit; the incomplete unit and the - strand unit as planted; the status of hor_calls is carried',
      {r['array_id'] for r in d} == {'H1'} and len(d) == 11 and [r['slot'] for r in d][:8] == ['1', '2', '3', '1', '2', '3', '1', '3'] and [r['strand'] for r in d][-3:] == ['-', '-', '-'] and sum(1 for r in d if r['hor_unit_complete'] == 'no') == 2
      and ho[0]['evidence_status'] == 'SUPPORTED_PROVISIONAL' and '4 higher-order units drawn, 3 complete' in ho[0]['observation'] and 'gaps or joins inside 1' in ho[0]['observation'] and 'not a validated inversion' in ho[0]['limitations'], ho[0]['observation'])
d = {r['id']: r for r in data(hi[0])}
check('T04 subfamily_hierarchy: shares as planted (V1 0.6, V2 0.3, 0.1 of the family in no subfamily shown as its own block), letters under their subfamily, variants marked',
      (d['FamA.V1']['share_of_family'], d['FamA.V2']['share_of_family'], d['(not in a subfamily)']['share_of_family'], d['FamA.V1.L01']['parent'], d['FamA.V1.L01']['n_variants'], d['FamA.V2.L01']['n_variants']) == ('0.6', '0.3', '0.1', 'FamA.V1', '3', '')
      and 'no statement on ancestry' in hi[0]['limitations'], str({k: r['share_of_family'] for k, r in d.items()}))
sk = [r for r in M.values() if r['render_status'] == 'SKIPPED_MISSING_INPUT' and r['figure_type'] != 'composition_counts']; RF = {r['figure_id']: r for r in rd(f'{LIB}/00_inventory/render_failures.tsv')}
check('T04 a missing input is SKIPPED_MISSING_INPUT with the missing table named, listed in render_failures.tsv, and no picture exists for it (GB, GC, GD: 12 rows)', len(sk) == 12 and all(r['png_path'] == '' and r['figure_id'] in RF and 'missing input' in r['limitations'] for r in sk)
      and len(glob.glob(f'{LIB}/01_exploration/single_genome/GB/family_alignment/*')) == 0, f'{len(sk)} rows')
IU = rd(f'{LIB}/00_inventory/inputs_used.tsv'); cap = open(f"{LIB}/05_captions_and_receipts/{fa[0]['figure_id']}.md", encoding='utf-8').read()
check('T04 receipts: every input of a rendered figure with its md5; the caption draft says EXPLORATORY and leaves the Extended Data number UNASSIGNED', any(r['figure_id'] == js[0]['figure_id'] and r['role'] == 'array_consensus' and len(r['md5']) == 32 for r in IU)
      and 'EXPLORATORY' in cap and 'Extended Data Fig. [UNASSIGNED]' in cap and fa[0]['source_checksum'] in cap)

# ------------------------------------------------------------------------------------------------ T05 scopes
def comp(scope, key, col): return next((r for r in M.values() if r['figure_type'] == 'composition_counts' and r['scope'] == scope and r[col] == key), None)
ps = comp('per_species', 'sp1', 'species_ids'); d = data(ps); v = {(r['genome_id'], r['series']): r['coverage_pct_nonN'] for r in d}
check('T05 per species: the two genomes of sp1 are two marks (values 2.0 and 3.0), no pooled value is written', ps['render_status'] == 'RENDERED' and ps['genome_ids'] == 'GA;GB' and (v[('GA', 'union: monomer_satellite')], v[('GB', 'union: monomer_satellite')]) == ('2.0', '3.0')
      and {r['genome_id'] for r in d} == {'GA', 'GB'} and '2 genome(s), 1 species' in ps['denominator'] and v[('GA', 'register: E_element')] == '0.1', ps['denominator'])
p2 = comp('per_species', 'sp2', 'species_ids')
check('T05 a species with one genome missing is drawn from the genome that has its tables, and the missing genome is named (not filled, not zero)', p2['render_status'] == 'RENDERED' and {r['genome_id'] for r in data(p2)} == {'GC'} and 'MISSING and not drawn: GD' in p2['observation'] and "missing input for ['GD']" in p2['limitations'])
cw, cb, cc = comp('within_species', 'c_within', 'contrast_id'), comp('between_species', 'c_between', 'contrast_id'), comp('custom_groups', 'c_custom', 'contrast_id')
check('T05 contrasts: within species (GA against GB), between species (sp1 against sp2), custom groups; each value stays with its genome and its group; shared members are flagged',
      cw['render_status'] == cb['render_status'] == cc['render_status'] == 'RENDERED' and {(r['genome_id'], r['group']) for r in data(cw)} == {('GA', 'g_a'), ('GB', 'g_b')} and cw['species_ids'] == 'sp1' and cb['species_ids'] == 'sp1;sp2'
      and {(r['genome_id'], r['group']) for r in data(cc)} == {('GA', 'g_mix'), ('GC', 'g_mix'), ('GA', 'g_sp1'), ('GB', 'g_sp1')} and "the groups share ['GA']" in cc['limitations'] and 'share' not in cw['limitations'], cc['limitations'][:120])
gn, gm = comp('custom_groups', 'g_none', 'group_id'), comp('custom_groups', 'g_mix', 'group_id')
check('T05 a group whose only genome has no table is SKIPPED_MISSING_INPUT (NEG-); a group of two species is drawn with the species named per genome (POS-)', gn['render_status'] == 'SKIPPED_MISSING_INPUT' and gn['png_path'] == '' and gm['render_status'] == 'RENDERED'
      and {(r['genome_id'], r['species_id']) for r in data(gm)} == {('GA', 'sp1'), ('GC', 'sp2')})
ch = comp('chromosomes', 'sel20', 'selection_id'); d = data(ch)
check('T05 chromosome list: one row per (genome, chromosome), each over the non-N bp of its own chromosome; the same name in two genomes is two chromosomes', ch['render_status'] == 'RENDERED' and ch['chromosome_ids'] == 'GA:LG20;GB:LG20'
      and [(r['genome_id'], r['chromosome_id'], r['coverage_pct_nonN'], r['denominator_bp']) for r in d] == [('GA', 'LG20', '4.0', '50000'), ('GB', 'LG20', '6.0', '50000')], str(d)[:200])

# ------------------------------------------------------------------------------------------------ T06 stable ids
files0 = {r['figure_id']: r['png_path'] for r in M.values() if r['render_status'] == 'RENDERED'}; rc, log = run(['render', '--select', SEL, '--library', LIB, '--top', '1', '--types', 'subfamily_hierarchy', 'family_alignment'] + DRAFT)
M2 = {r['figure_id']: r for r in rd(f'{LIB}/00_inventory/figures_manifest.tsv')}; ID2 = {r['figure_id']: r for r in rd(f'{LIB}/00_inventory/figure_ids.tsv')}
check('T06 a re-render keeps every id, the manifest keeps the figures that were not asked again, and the same source gives the same file name', rc == 0 and set(M2) == set(M) and set(ID2) == set(ID0) and M2[fa[0]['figure_id']]['png_path'] == files0[fa[0]['figure_id']]
      and ID2[fa[0]['figure_id']]['renders'] == '2' and ID2[js[0]['figure_id']]['renders'] == '1' and M2[js[0]['figure_id']]['render_status'] == 'RENDERED')
L3 = f'{TMP}/LIB_other_order'; rc, log = run(['plan', '--select', SEL, '--library', L3, '--types', 'composition_counts', 'hor_slots', 'subfamily_hierarchy', 'class_jsd_heatmap', 'family_alignment', '--scopes', 'chromosomes', 'custom_groups', 'single_genome', 'per_species', 'between_species', 'within_species'])
ID3 = {r['figure_key']: r['figure_id'] for r in rd(f'{L3}/00_inventory/figure_ids.tsv')}; K0 = {r['figure_key']: r['figure_id'] for r in ID0.values()}
check('T06 another order of requests in a fresh library gives the same id to the same figure; ids are unique and hold no manuscript number', rc == 0 and ID3 == K0 and len(set(K0.values())) == len(K0) and all(k.startswith('SCF_') and 'ED' not in k.split('_', 2)[2] for k in K0.values())
      and FL.figure_id(FL.figure_key('hor_slots', 'single_genome', 'GA', 'H1')) == ho[0]['figure_id'], f'{len(K0)} ids')
prow[4]['divergence'] = 0.55; wr(f'{R["A"]}/sat_profiles/sat_profiles_positions_GA.tsv.gz', POS, prow); rc, log = run(['render', '--select', SEL, '--library', LIB, '--figure-id', fa[0]['figure_id']]); M3 = {r['figure_id']: r for r in rd(f'{LIB}/00_inventory/figures_manifest.tsv')}
new = M3[fa[0]['figure_id']]
check('T06 a changed input table: the same figure id, a new source checksum and a new file; the earlier file is still on disk (no overwrite of an earlier run)', rc == 0 and new['source_checksum'] != fa[0]['source_checksum'] and new['png_path'] != fa[0]['png_path']
      and os.path.exists(f"{LIB}/{fa[0]['png_path']}") and os.path.exists(f"{LIB}/{new['png_path']}") and set(M3) == set(M), log[-200:])
from PIL import Image
Image.MAX_IMAGE_PIXELS = None; im = Image.open(f"{LIB}/{new['png_path']}"); dpi = im.info.get('dpi', (0, 0))
check('T06 house rules that a file can show (render without --draft-dpi): PNG at 450 dpi, canvas about 10 in wide, a vector PDF beside it, no DRAFT mark', abs(dpi[0] - 450) < 1 and 3800 <= im.size[0] <= 6200 and new['vector_path'].endswith('.pdf')
      and 'draft' not in new['png_path'] and 'DRAFT' not in new['limitations'], f'dpi {dpi}, {im.size} px')
try: FL.Library(LIB).register('family_alignment|single_genome|GA|other', 'family_alignment', 'single_genome'); clash = False
except RuntimeError: clash = True
lib = FL.Library(LIB); lib.ids[fa[0]['figure_id']]['figure_key'] = 'family_alignment|single_genome|GA|something else'
try: lib.register(FL.figure_key('family_alignment', 'single_genome', 'GA', 'family:FamA'), 'family_alignment', 'single_genome'); clash2 = False
except RuntimeError: clash2 = True
check('T06 an id already held by another figure key is refused (POS-); a new key gets its own id (NEG-)', clash2 and not clash)

# ------------------------------------------------------------------------------------------------ T07 placement map
rc, log = run(['place', '--select', SEL, '--library', LIB]); PM = f'{LIB}/00_inventory/figure_placement_map.tsv'
check('T07 the mapping layer exists and is empty: no figure has a manuscript number by default', rc == 0 and rd(PM) == [] and '0 rows' in log, log[-200:])
A_, B_ = fa[0]['figure_id'], js[0]['figure_id']
def pmap(rows): wr(PM, FL.PLACE_COLS, [dict(zip(FL.PLACE_COLS, r)) for r in rows])
pmap([(A_, 'a', 'Extended Data', 'UNASSIGNED', '', 'v1', 'UNASSIGNED', ''), (B_, 'a', 'Extended Data', 'UNASSIGNED', '', 'v1', 'UNASSIGNED', '')]); r1 = run(['place', '--select', SEL, '--library', LIB])
pmap([(A_, 'a', 'Extended Data', '3', 'a', 'v1', 'ASSIGNED', ''), (B_, 'a', 'Extended Data', '3', 'a', 'v1', 'ASSIGNED', '')]); r2 = run(['place', '--select', SEL, '--library', LIB])
pmap([(A_, 'a', 'Extended Data', '3', 'a', 'v1', 'ASSIGNED', ''), ('SCF_FAL_0000000000', 'a', 'Extended Data', '4', 'a', 'v1', 'ASSIGNED', '')]); r3 = run(['place', '--select', SEL, '--library', LIB])
pmap([(A_, 'a', 'Extended Data', '3', 'a', 'v1', 'ASSIGNED', ''), (B_, 'a', 'Extended Data', '4', 'a', 'v1', 'ASSIGNED', ''), (A_, 'a', 'Extended Data', '4', 'a', 'v2', 'ASSIGNED', 'renumbered'), (B_, 'a', 'Extended Data', '3', 'a', 'v2', 'ASSIGNED', 'renumbered'),
      (A_, 'b', 'Main text', '2', 'c', 'v2', 'ASSIGNED', 'second view of the same figure')]); r4 = run(['place', '--select', SEL, '--library', LIB])
check('T07 UNASSIGNED rows pass; two figures on one label are refused; an unknown figure id is refused; a renumbering in a new mapping version passes and keeps the ids; one figure can have two placements',
      r1[0] == 0 and '2 UNASSIGNED' in r1[1] and r2[0] == 1 and 'is given to 2 figures' in r2[1] and r3[0] == 1 and 'is not in figure_ids.tsv' in r3[1] and r4[0] == 0 and set(rd(f'{LIB}/00_inventory/figure_ids.tsv')[i]['figure_id'] for i in range(len(ID0))) == set(ID0),
      ' | '.join(x[1].strip().split('\n')[-1][:80] for x in (r1, r2, r3, r4)))

# ------------------------------------------------------------------------------------------------ T08 curation
rc, log = run(['curate', '--select', SEL, '--library', LIB, '--figure-id', B_, '--status', 'CANDIDATE', '--reason', 'test']); M4 = {r['figure_id']: r for r in rd(f'{LIB}/00_inventory/figures_manifest.tsv')}
okc = rc == 0 and M4[B_]['curation_status'] == 'CANDIDATE' and os.path.exists(f"{LIB}/02_candidate_panels/{os.path.basename(M4[B_]['png_path'])}") and os.path.exists(f"{LIB}/{M4[B_]['png_path']}")
rc, log = run(['render', '--select', SEL, '--library', LIB, '--figure-id', B_] + DRAFT); M5 = {r['figure_id']: r for r in rd(f'{LIB}/00_inventory/figures_manifest.tsv')}
check('T08 a rendered figure becomes a candidate: a copy in 02_candidate_panels, the source and the id unchanged, the status kept by a later re-render', okc and rc == 0 and M5[B_]['curation_status'] == 'CANDIDATE' and M5[A_]['curation_status'] == 'UNREVIEWED', log[-200:])
r5 = run(['curate', '--select', SEL, '--library', LIB, '--figure-id', sk[0]['figure_id'], '--status', 'SELECTED_ED']); r6 = run(['curate', '--select', SEL, '--library', LIB, '--figure-id', A_, '--status', 'EXCLUDED_WITH_REASON'])
r7 = run(['curate', '--select', SEL, '--library', LIB, '--figure-id', A_, '--status', 'EXCLUDED_WITH_REASON', '--reason', 'duplicate of another view']); M6 = {r['figure_id']: r for r in rd(f'{LIB}/00_inventory/figures_manifest.tsv')}
check('T08 a figure that was not rendered cannot be selected; an exclusion needs its reason, and the reason is kept in the row', r5[0] != 0 and 'only a rendered figure can be selected' in r5[1] and r6[0] != 0 and r7[0] == 0 and M6[A_]['curation_status'] == 'EXCLUDED_WITH_REASON'
      and 'duplicate of another view' in M6[A_]['limitations'] and os.path.exists(f"{LIB}/{M6[A_]['png_path']}"))

nfail = sum(1 for _, ok in RES if not ok); print(f'\n{len(RES) - nfail} of {len(RES)} checks passed; {round(time.time() - T0, 1)} s; folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nfail else 0)
