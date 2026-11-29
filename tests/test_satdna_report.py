#!/usr/bin/env python3
"""tests/test_satdna_report.py (SatChain v5.0): the final satDNA report (code/satdna_report.py) and its gate (code/gates_report.py) on a
synthetic genome with overlapping layers and KNOWN ANSWERS. No real genome, no run tree: everything is built in a temporary folder
(removed at the end; --keep leaves it). Runs in well under one minute.

Synthetic genome Syn: chr1 10,000 bp, chrU 2,000 bp; N: chr1 6000-6100 (+ one zero-length gap row); TE: chr1 500-1100, 7020-7040, 7030-7060
(+ a repeat_region row over the whole chromosome that must NOT be read).
  runs   R1 chr1 100-600 famA (library: uniform monomer_satellite)       R2 chr1 1000-1400 gene_array:5S_rRNA
         R3 chr1 2000-2300 famM (library: mixed; class segments under it: motif_tract 200 bp, monomer_satellite 100 bp)
         R4 chr1 3000-3200 famN (not in the library, no segment, no label)   R5 chrU 100-300 famM (mixed, no segment, no rejoin row; reverse_fraction 0.7)
         R6 chr1 5000-5100 famT (uniform motif_tract), inside the supported module span M1
  tracts T1 150-180 (inside R1), T2 580-640 (20 bp inside R1), T3 7000-7050, T4 1390-1420 (10 bp inside R2), T5 6090-6110 (10 bp on N)
  module spans M1 4950-5150 (module_support), M2 8000-8100 (no_module_support: a layer line only)
  E elements E1 5000-5020 (inside M1 and R6), E2 8050-8060 (in no category)
  class segments 2000-2200 motif_tract, 2200-2300 monomer_satellite, 9000-9100 unresolved (outside every run)
Known answers (bp):                      gene_array  monomer_satellite  compound_module  motif_tract  unresolved   all
  union                                      400           700               200            590          200       1930
  exclusive, default priority                400           700               200            430          200       1930
  exclusive, motif_tract > compound_module > monomer_satellite > gene_array > unresolved
                                             390           650               100            590          200       1930
  TE overlap of the union                    100           100                 0             90            0
  bp in two or more kinds 160; E_element named first in the priority: E 30, compound_module 180, all 1940

  T01 merge / subtract / intersect / exclusive against per-base sets on random intervals (per-base arrays are allowed in a TEST)
  T02 the report on Syn, default priority: union, exclusive, TE and N overlap, percentages on both denominators, kinds and routes,
      the .out line of R1, strand of R5, not_reported, layer lines, families, chromosomes, size bins; a per-base recount of the views
  T03 priority from the command line (second order) and from settings.toml (report_priority); E_element named in the priority
  T04 absent inputs (genome Syn2: catalogue only): blank cells and 'absent' rows, never zeros; the comparison table
  T05 gate greport PASSES on the reports of T02-T04 and FAILS on five damaged copies
  T06 two runs give the same bytes
  T07 counts first on Syn (CR1 stage 1, CR3, CR4, CR6)
  T08 second synthetic genome Syn3 (chrA 20,000 bp; N 5000-5200, a zero-length join at 9000, a 0-0 row), known answers:
        Q1 1000-2000 famS sequence_origin 5S-derived      Q2 3000-3400 famR tRNA-derived     (kind monomer_satellite, unchanged by the flag)
        Q3 4900-5400 famK, kind motif_tract, 200 bp on N; exact tracts U1 5300-5450 and U2 5150-5250 overlap it (two registers, 200 bp shared)
        Q4 7000-7100 unresolved, 2 confident copies (NEG-: stays unresolved)     Q5 8000-8300 unresolved, 12 copies (POS-: unclassified tandem repeat)
        Q6 8950-9050 famS over the zero-length join (no N base)
        module spans M3 12000-12300 and M4 12200-12400 without support (candidates), M5 13000-13100 with support; E copies 12050-12070, 12060-12090, 1100-1120
      union: monomer_satellite 1500, motif_tract 550 (350 off N), unresolved 400, compound_module 100, all 2550 (2350 off N; 11.8687 % of 19,800 non-N bp)
      primary annotation 9 features, 2750 bp summed; the old file names with --legacy-names; 5S class table joined as a label
  T09 gate greport PASSES on Syn3 and FAILS on damaged copies of the new columns (non-N numerator, raw length, registers, category_cr4, primary file)
usage: python -B -P -X utf8 tests/test_satdna_report.py [--keep]"""
import collections, csv, hashlib, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_report_').replace('\\', '/'); KEEP = '--keep' in sys.argv
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; TAB = '\t'


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def wr(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        if cols: fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(r.get(c, '')) for c in cols) + '\n' if cols else TAB.join(str(x) for x in r) + '\n')


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def text(path, s):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write(s)


# ------------------------------------------------------------------------------------------------ the synthetic tree
LEN = {'chr1': 10000, 'chrU': 2000}
text(f'{TMP}/genome/syn.fa.fai', ''.join(f'{c}\t{n}\t10\t80\t81\n' for c, n in LEN.items()))
text(f'{TMP}/genome/syn.gaps.bed', 'chr1\t0\t0\nchr1\t6000\t6100\n')
text(f'{TMP}/genome/syn.TEanno.gff3', '##gff-version 3\n' + ''.join(f'chr1\tEDTA\t{t}\t{s + 1}\t{e}\t.\t+\t.\tID=te{i}\n' for i, (t, s, e) in enumerate(
    [('repeat_region', 0, 10000), ('Gypsy_LTR_retrotransposon', 500, 1100), ('CACTA_TIR_transposon', 7020, 7040), ('helitron', 7030, 7060)])))
text(f'{TMP}/config/genomes.toml', f'''[genome.Syn]
use = true
species = "Synthetic one"
prefix = "Syn"
fasta = "{TMP}/genome/syn.fa"
gaps = "{TMP}/genome/syn.gaps.bed"
te_gff = "{TMP}/genome/syn.TEanno.gff3"

[genome.Syn2]
use = true
species = "Synthetic two"
prefix = "Syn2"
fasta = "{TMP}/genome/syn.fa"
''')
def settings(extra=''):
    text(f'{TMP}/config/settings.toml', f'[paths]\nrun_root = "{TMP}"\nfunc_root = "{TMP}/no_annotation_root"\n[switches]\nsize_rule = "legacy_v49"\n{extra}')
settings()
ENV = dict(os.environ, SATCHAIN_CONFIG=f'{TMP}/config/genomes.toml', SATCHAIN_SETTINGS=f'{TMP}/config/settings.toml', SATCHAIN_ROOT=TMP, PYTHONHASHSEED='0')
for k in ('SATCHAIN_REPORT_PRIORITY', 'SATCHAIN_GENOMES', 'SATCHAIN_GATE_ACCEPT'): ENV.pop(k, None)
os.environ.update({k: ENV[k] for k in ('SATCHAIN_CONFIG', 'SATCHAIN_SETTINGS', 'SATCHAIN_ROOT')})

CATC = ['run_id', 'subgenome', 'chrom', 'start0', 'end', 'bp', 'source', 'array_id', 'unit_bp', 'n_conf', 'n_weak', 'n_junk', 'mean_identity_conf', 'reverse_fraction', 'dominant_class', 'family', 'element_class', 'name_v46']
RUNS = [('R1', 'chr1', 100, 600, 'A1', 50, 10, 95.0, 0.0, 'famA', 'satellite'), ('R2', 'chr1', 1000, 1400, 'A2', 100, 4, 99.0, 1.0, 'famG', 'gene_array:5S_rRNA'), ('R3', 'chr1', 2000, 2300, 'A3', 30, 10, 90.0, 0.0, 'famM', 'satellite'),
        ('R4', 'chr1', 3000, 3200, 'A4', 20, 10, 88.0, 0.0, 'famN', 'satellite'), ('R5', 'chrU', 100, 300, 'A5', 40, 5, 92.0, 0.7, 'famM', 'satellite'), ('R6', 'chr1', 5000, 5100, 'A6', 4, 25, 97.0, 0.0, 'famT', 'satellite')]
def cat_rows(runs): return [dict(run_id=i, subgenome='Syn', chrom=c, start0=s, end=e, bp=e - s, source='existing', array_id=a, unit_bp=u, n_conf=n, n_weak=1, n_junk=0, mean_identity_conf=idn, reverse_fraction=rf, dominant_class='C01', family=f,
                                    element_class=ec, name_v46='Disp_' + f) for i, c, s, e, a, u, n, idn, rf, f, ec in runs]
wr(f'{TMP}/run/cat59/59_catalogue_Syn.tsv', CATC, cat_rows(RUNS)); wr(f'{TMP}/run/cat59/59_catalogue_Syn2.tsv', CATC, cat_rows(RUNS))
LIBC = ['library_id', 'entry_type', 'genome', 'sequence', 'length_bp', 'copies', 'evidence_label', 'size_bin_legacy_v49', 'size_bin_design', 'status', 'source_table', 'family', 'evidence_label_state']
wr(f'{TMP}/satlib_labels/satDNA_library.tsv', LIBC, [dict(library_id=f, entry_type='satDNA_family', genome='Syn', sequence='ACGT', length_bp=u, copies=10, evidence_label=lab, family=f, evidence_label_state=st)
                                                     for f, u, lab, st in (('famA', 50, 'monomer_satellite', 'uniform'), ('famM', 30, 'monomer_satellite', 'mixed'), ('famT', 4, 'motif_tract', 'uniform'), ('famG', 100, 'monomer_satellite', 'uniform'))])
FC = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'layer', 'feature_id', 'bp', 'strand', 'feature_class', 'library', 'library_id', 'evidence_label', 'evidence_label_overlap', 'status', 'motif', 'unit_bp',
      'size_bin_legacy_v49', 'size_bin_design', 'source', 'source_row', 'detail']
F = []
def feat(layer, fid, s, e, **kw): F.append(dict(dict(genome='Syn', chrom='chr1', start0=s, end=e, layer=layer, feature_id=fid, bp=e - s, source=layer + '_src', source_row=len(F) + 1), **kw))
for i, c, s, e, a, u, n, idn, rf, f, ec in RUNS:
    if c == 'chr1': feat('monomer_run', i, s, e, array_id=a, feature_class=ec, library='satDNA', library_id=f, unit_bp=u, size_bin_legacy_v49='micro' if u <= 6 else 'mini' if u < 100 else 'satellite', size_bin_design='micro' if u <= 9 else 'mini' if u < 100 else 'satellite',
                         evidence_label_overlap='motif_tract:200;monomer_satellite:100' if i == 'R3' else '')
for i, (s, e, sd) in enumerate([(150, 180, '+'), (580, 640, '-'), (7000, 7050, '+'), (1390, 1420, '+'), (6090, 6110, '+')], 1):
    feat('motif_tract', f'T{i}', s, e, strand=sd, feature_class='exact_tract', library='E', library_id='Syn_M_AC', motif='AC', unit_bp=2, size_bin_legacy_v49='micro', size_bin_design='micro')
feat('compound_module', 'M1', 4950, 5150, feature_class='E_module_span', library='E', library_id='Syn_CM_AC_1', motif='AC', status='test=module_support')
feat('compound_module', 'M2', 8000, 8100, feature_class='E_module_span', library='E', library_id='Syn_CM_AC_2', motif='AC', status='test=no_module_support;reason=q')
feat('E_element', 'E1', 5000, 5020, strand='-', library='E', library_id='Syn_E_AC_1', status='scan=element'); feat('E_element', 'E2', 8050, 8060, strand='+', library='E', library_id='Syn_E_AC_1', status='scan=element')
feat('class_segment', 'S1', 2000, 2200, evidence_label='motif_tract', library='satDNA', library_id='famM'); feat('class_segment', 'S2', 2200, 2300, evidence_label='monomer_satellite', library='satDNA', library_id='famM')
feat('class_segment', 'S3', 9000, 9100, evidence_label='unresolved'); feat('gap', 'G1', 6000, 6100, feature_class='assembly_gap')
F.sort(key=lambda r: (r['start0'], r['end'], r['layer']))
wr(f'{TMP}/rejoin/feature_layers_Syn.tsv', FC, F, ['synthetic rejoin table'])
SRCC = ['genome', 'source', 'layer', 'state', 'path', 'rows_in_file', 'rows_in_scope', 'rows_written', 'md5', 'note']
wr(f'{TMP}/rejoin/sources.tsv', SRCC, [dict(genome='Syn', source='59e_interruptions', layer='interruption', state='absent', path='nowhere'), dict(genome='Syn', source='e_tracts', layer='motif_tract', state='present', path='x', rows_in_file=5, rows_in_scope=5, rows_written=5)])

import satdna_report as SR


def run(script, args, env=None):
    p = subprocess.run(PY + [os.path.join(CODE, script)] + args, capture_output=True, text=True, encoding='utf-8', env=env or ENV)
    return p.returncode, p.stdout + p.stderr


def brute(prio, with_e=False):
    """per-base recount of the views on the synthetic genome (the stage itself never uses per-base arrays)"""
    kind_of = dict(R1='monomer_satellite', R2='gene_array', R3='motif_tract', R4='unresolved', R5='monomer_satellite', R6='motif_tract')
    cov = {k: set() for k in prio}
    for i, c, s, e, *_ in RUNS: cov[kind_of[i]].update((c, x) for x in range(s, e))
    for r in F:
        if r['layer'] == 'motif_tract' or (r['layer'] == 'compound_module' and r['status'] == 'test=module_support') or (with_e and r['layer'] == 'E_element'):
            cov['motif_tract' if r['layer'] == 'motif_tract' else 'E_element' if r['layer'] == 'E_element' else 'compound_module'].update(('chr1', x) for x in range(r['start0'], r['end']))
    te = {('chr1', x) for s, e in ((500, 1100), (7020, 7040), (7030, 7060)) for x in range(s, e)}; seen = set(); ex = {}; exte = {}
    for k in prio: ex[k] = len(cov[k] - seen); exte[k] = len((cov[k] - seen) & te); seen |= cov[k]
    return {k: len(v) for k, v in cov.items()}, ex, len(seen), {k: len(v & te) for k, v in cov.items()}, exte


def table(out, G):
    S = {(r['table'], r['category']): r for r in rd(f'{out}/{G}.satDNA.sum.tsv')}
    return S, lambda t, c, col='bp': int(S[(t, c)][col]) if S[(t, c)][col] != '' else None


# ------------------------------------------------------------------------------------------------ T01 interval arithmetic
rng = random.Random(7); bad = 0
for _ in range(300):
    A = [(a, a + rng.randint(0, 30)) for a in (rng.randint(0, 300) for _ in range(rng.randint(0, 12)))]; B = [(a, a + rng.randint(0, 30)) for a in (rng.randint(0, 300) for _ in range(rng.randint(0, 12)))]
    sa = {x for s, e in A for x in range(s, e)}; sb = {x for s, e in B for x in range(s, e)}; ma, mb = SR.merge(A), SR.merge(B)
    flat = lambda m: {x for s, e in m for x in range(s, e)}
    ok = SR.bp(ma) == len(sa) and all(ma[i][1] < ma[i + 1][0] for i in range(len(ma) - 1)) and flat(SR.intersect(ma, mb)) == sa & sb and flat(SR.subtract(ma, mb)) == sa - sb and SR.bp(SR.subtract(ma, mb)) == len(sa - sb)
    kinds = ['k1', 'k2', 'k3']; feats = [(s, e, rng.choice(kinds), i) for i, (s, e) in enumerate(A + B)]; U, X, P, ALL = SR.exclusive(feats, kinds)
    cov = {k: {x for s, e, kk, _ in feats if kk == k for x in range(s, e)} for k in kinds}; seen = set()
    for k in kinds: ok = ok and flat(X[k]) == cov[k] - seen and SR.bp(U[k]) == len(cov[k]); seen |= cov[k]
    pb = [x for s, e, _, _ in P for x in range(s, e)]; ok = ok and len(pb) == len(set(pb)) == len(seen) == SR.bp(ALL) and all(s >= feats[i][0] and e <= feats[i][1] and k == feats[i][2] for s, e, k, i in P)
    d = SR.depth_bp([U[k] for k in kinds]); ok = ok and sum(d.values()) == len(seen) and sum(n * v for n, v in d.items()) == sum(len(v) for v in cov.values())
    bad += not ok
check('T01 merge / subtract / intersect / exclusive / depth = per-base sets on 300 random cases', bad == 0, f'{bad} cases differ')
check('T01 priority list: named kinds first, the others appended, E_element only when named', SR.parse_priority('motif_tract') == ['motif_tract', 'gene_array', 'monomer_satellite', 'compound_module', 'unresolved']
      and SR.parse_priority('') == SR.KINDS and SR.parse_priority('E_element,gene_array')[:2] == ['E_element', 'gene_array'])

# ------------------------------------------------------------------------------------------------ T02 default priority
O1 = f'{TMP}/satdna_report'; rc, log = run('satdna_report.py', ['--genomes', 'Syn', '--note', 'synthetic test'])
check('T02 the report runs (paths and priority from the config)', rc == 0 and 'priority gene_array > monomer_satellite > compound_module > motif_tract > unresolved (default)' in log, log[-600:] if rc else '')
if rc: print(log)
S, v = table(O1, 'Syn'); K = SR.KINDS
want_u = dict(gene_array=400, monomer_satellite=700, compound_module=200, motif_tract=590, unresolved=200); want_x = dict(gene_array=400, monomer_satellite=700, compound_module=200, motif_tract=430, unresolved=200)
got_u = {k: v('union', k) for k in K}; got_x = {k: v('exclusive', k) for k in K}
check('T02 union per kind = known answers', got_u == want_u and v('union', 'all_categories') == 1930 and v('union', 'bp_in_two_or_more_categories') == 160, str(got_u))
check('T02 exclusive per kind = known answers; lines add up to the union of all', got_x == want_x and v('exclusive', 'all_categories') == 1930 == sum(got_x.values()), str(got_x))
bu, bx, ball, bte, bxte = brute(K)
check('T02 per-base recount = the tables (union, exclusive, TE overlap)', bu == got_u and bx == got_x and ball == 1930 and all(v('union', k, 'bp_overlapping_TE') == bte[k] and v('exclusive', k, 'bp_overlapping_TE') == bxte[k] for k in K), f'TE union {bte}; TE exclusive {bxte}')
check('T02 TE overlap = known answers (reported, not subtracted; the repeat_region row is not read)', {k: v('union', k, 'bp_overlapping_TE') for k in K} == dict(gene_array=100, monomer_satellite=100, compound_module=0, motif_tract=90, unresolved=0)
      and v('exclusive', 'motif_tract', 'bp_overlapping_TE') == 70 and v('union', 'all_categories', 'bp_overlapping_TE') == 270)
check('T02 denominators: assembly 12000 bp, without N 11900 bp; percentages on both', v('genome', 'assembly') == 12000 and v('genome', 'assembly_without_N') == 11900 and S[('union', 'all_categories')]['pct_of_assembly'] == '16.0833'
      and S[('union', 'all_categories')]['pct_of_assembly_without_N'] == '16.2185' and v('union', 'motif_tract', 'bp_overlapping_N') == 10, S[('union', 'all_categories')]['pct_of_assembly'] + ' / ' + S[('union', 'all_categories')]['pct_of_assembly_without_N'])
RT = {(r['route'], r['kind']): (int(r['runs']), int(r['bp'])) for r in rd(f'{O1}/Syn.satDNA.kind_routes.tsv')}
check('T02 kind of a run: the six routes', RT == {('family_uniform_label', 'monomer_satellite'): (1, 500), ('catalogue_element_class_gene_array', 'gene_array'): (1, 400), ('class_segments_under_run', 'motif_tract'): (1, 300),
                                              ('no_label_available', 'unresolved'): (1, 200), ('family_majority_label', 'monomer_satellite'): (1, 200), ('family_uniform_label', 'motif_tract'): (1, 100)}, str(RT))
OUTL = [l.split() for l in open(f'{O1}/Syn.satDNA.exclusive_view.out', encoding='utf-8').read().split('\n')[3:] if l.strip()]; head = open(f'{O1}/Syn.satDNA.exclusive_view.out', encoding='utf-8').read().split('\n')[:3]
r1 = [o for o in OUTL if o[9] == 'famA']; r5 = [o for o in OUTL if o[4] == 'chrU']
check('T02 .out: RepeatMasker header, 1-based inclusive positions, score, divergence, (left), class/family', head[0].startswith('   SW   perc perc perc  query') and head[1].startswith(' score   div. del. ins.  sequence') and head[2] == ''
      and len(r1) == 1 and r1[0] == ['475', '5.0', '0.0', '0.0', 'chr1', '101', '600', '(9400)', '+', 'famA', 'Satellite/monomer_satellite', '1', '50', '(0)', r1[0][14]], str(r1))
G3 = [dict(x.split('=', 1) for x in l.rstrip('\n').split(TAB)[8].split(';')) | dict(_strand=l.split(TAB)[6], _s=l.split(TAB)[3], _e=l.split(TAB)[4], _type=l.split(TAB)[2]) for l in open(f'{O1}/Syn.satDNA.exclusive_view.gff3', encoding='utf-8') if not l.startswith('#')]
g5 = [x for x in G3 if x['feature_id'] == 'R5']; g2 = [x for x in G3 if x['feature_id'] == 'R2']
check('T02 strand: mixed run reported by majority (C) and flagged in the GFF3; a gene array is typed tandem_repeat', len(r5) == 1 and r5[0][8] == 'C' and r5[0][11:14] == ['(0)', '40', '1'] and g5[0]['strand_flag'] == 'mixed_majority_reverse'
      and g5[0]['_strand'] == '-' and g5[0]['kind_route'] == 'family_majority_label' and g2[0]['_type'] == 'tandem_repeat' and g2[0]['kind'] == 'gene_array', str(r5))
need = {'ID', 'Name', 'kind', 'evidence_label', 'unit_bp', 'size_bin_legacy_v49', 'size_bin_design', 'copies', 'strand_flag', 'layer', 'library_id'}
check('T02 GFF3 of the exclusive view: the eleven attributes on every run line; ids unique', all(need <= set(x) for x in G3 if x['layer'] == 'monomer_run' and x['feature_id'] in ('R1', 'R3', 'R5')) and len({x['ID'] for x in G3}) == len(G3), str(sorted(need - set(g5[0]))))
NR = rd(f'{O1}/Syn.satDNA.not_reported.tsv'); inout = {x['feature_id'] for x in G3 if x['layer'] == 'monomer_run'}
check('T02 every run is in the .out or listed with a reason (R6 lies under a supported module span)', inout == {'R1', 'R2', 'R3', 'R4', 'R5'} and [(r['run_id'], r['reason']) for r in NR] == [('R6', 'no base left in the exclusive view: covered by compound_module')], str(NR))
BED = [l.rstrip('\n').split(TAB) for l in open(f'{O1}/Syn.satDNA.exclusive_view.bed', encoding='utf-8')]; t2 = [b for b in BED if b[7] == 'T2']; t5 = [b for b in BED if b[7] == 'T5']
check('T02 BED: 0-based pieces; a tract cut by a run keeps only its free part', sum(int(b[2]) - int(b[1]) for b in BED) == 1930 and t2 == [['chr1', '600', '640', '(AC)n|motif_tract', '1000', '-', 'motif_tract', 'T2']] and t5[0][1:3] == ['6090', '6110'], str(t2))
L = {r['category']: r for r in rd(f'{O1}/Syn.satDNA.sum.tsv') if r['table'] == 'layer'}
check('T02 layer lines: E elements, class segments (all, per label, outside runs), module span without support; an absent layer is blank, not zero',
      (L['E_element']['features'], L['E_element']['bp']) == ('2', '30') and L['class_segment']['bp'] == '400' and L['class_segment:motif_tract']['bp'] == '200' and L['class_segment_outside_catalogue_runs']['bp'] == '100'
      and L['compound_module_span_without_module_support']['bp'] == '100' and L['interruption']['bp'] == '' and 'absent' in L['interruption']['note'] and L['union_of_categories_E_element_class_segment_compound_block']['bp'] == '2040', str({k: r['bp'] for k, r in L.items()}))
FM = {(r['kind'], r['family']): r for r in rd(f'{O1}/Syn.satDNA.families.tsv')}
check('T02 families: bp, copies, unit, bins; the exclusive bp of a kind add up to its line', FM[('monomer_satellite', 'famA')]['bp_exclusive'] == '500' and FM[('monomer_satellite', 'famM')]['bp_exclusive'] == '200' and FM[('motif_tract', '(AC)n')]['bp_union'] == '190'
      and FM[('motif_tract', '(AC)n')]['bp_exclusive'] == '130' and FM[('motif_tract', 'famM')]['bp_exclusive'] == '300' and FM[('motif_tract', 'famT')]['bp_exclusive'] == '0' and FM[('monomer_satellite', 'famA')]['copies_confident'] == '10'
      and FM[('monomer_satellite', 'famA')]['unit_bp'] == '50' and FM[('monomer_satellite', 'famA')]['size_bin_legacy_v49'] == 'mini' and FM[('gene_array', 'famG')]['element_class'] == 'gene_array:5S_rRNA'
      and all(sum(int(r['bp_exclusive']) for (k, _), r in FM.items() if k == kk) == want_x[kk] for kk in K), str({k: r['bp_exclusive'] for k, r in FM.items()}))
BC = {r['chrom']: r for r in rd(f'{O1}/Syn.satDNA.by_chrom.tsv')}
check('T02 per chromosome: totals, N, percentages', BC['chr1']['all_categories_bp'] == '1730' and BC['chrU']['all_categories_bp'] == '200' and BC['chr1']['N_bp'] == '100' and BC['chrU']['pct_of_chromosome'] == '10.0' and BC['chr1']['bp_overlapping_TE'] == '270')
SB = rd(f'{O1}/Syn.satDNA.size_bins.tsv'); OV = {(r['category_a'], r['category_b']): int(r['bp_in_both']) for r in rd(f'{O1}/Syn.satDNA.overlaps.tsv')}
check('T02 size-bin cross table (report columns): each rule set adds up to the exclusive total; the kind does not follow the bin', all(sum(int(r['bp_exclusive']) for r in SB if r['rule_set'] == rs) == 1930 for rs in ('legacy_v49', 'design'))
      and any(r['kind'] == 'monomer_satellite' and r['size_bin'] == 'mini' for r in SB) and any(r['kind'] == 'motif_tract' and r['size_bin'] == 'mini' for r in SB))
check('T02 overlap table: pairs and depth', OV[('monomer_satellite', 'motif_tract')] == 50 and OV[('gene_array', 'motif_tract')] == 10 and OV[('compound_module', 'motif_tract')] == 100 and OV[('gene_array', 'monomer_satellite')] == 0
      and OV[('covered_by_1_categories', '')] == 1770 and OV[('covered_by_2_categories', '')] == 160 and OV[('compound_module', 'E_element')] == 20 and OV[('E_element', 'outside_all_categories')] == 10, str(OV))
LG = [l for l in open(f'{O1}/Syn.satDNA.layers.gff3', encoding='utf-8') if not l.startswith('#')]
check('T02 layers GFF3: every row of the rejoin, plus the run that has no rejoin row; category features carry kind=', len(LG) == len(F) + 1 and sum('kind=' in l.replace('kind_route=', '') for l in LG) == 6 + 5 + 1, f'{len(LG)} lines')
EU = S[('union', 'E_element')]
check('T02 E_element: own union line (30 bp, TE 0), outside all_categories (1930) and outside the exclusive table', EU['bp'] == '30' and EU['features'] == '2' and EU['bp_overlapping_TE'] == '0' and v('union', 'all_categories') == 1930
      and ('exclusive', 'E_element') not in S, str({k: EU[k] for k in ('bp', 'features', 'bp_overlapping_TE')}))
import json as _json
DJ = _json.load(open(f'{O1}/DONE.json', encoding='utf-8')); DO = {o['file']: o for o in DJ['outputs']}
check('T02 atomic outputs: no .tmp left; DONE.json lists the inputs (md5) and every output with bytes and lines', not [f for f in os.listdir(O1) if f.endswith('.tmp')] and DO['Syn.satDNA.exclusive_view.bed']['lines'] == sum(1 for _ in open(f'{O1}/Syn.satDNA.exclusive_view.bed', encoding='utf-8')) > 0
      and DO['Syn.satDNA.exclusive_view.bed']['bytes'] == os.path.getsize(f'{O1}/Syn.satDNA.exclusive_view.bed') and any(i['source'].startswith('catalogue') and len(i['md5']) == 32 and i['bytes'] for i in DJ['inputs']) and len(DJ['script_md5']) == 32,
      f"{len(DJ['outputs'])} outputs, {len(DJ['inputs'])} inputs")
sm = open(f'{O1}/Syn.satDNA.sum', encoding='utf-8').read()
check('T02 text table laid out like an EDTA .sum; percentages with two decimals', 'Total Sequences: 2' in sm and 'Total Length: 12000 bp' in sm and '16.08%' in sm and 'do NOT add up' in sm and 'Repeat Stats' in sm and 'total (sum)' in sm)

# ------------------------------------------------------------------------------------------------ T03 other priorities
PB = 'motif_tract,compound_module,monomer_satellite,gene_array,unresolved'; O2 = f'{TMP}/report_priority_B'; rc, log = run('satdna_report.py', ['--genomes', 'Syn', '--out', O2, '--priority', PB])
S2, v2 = table(O2, 'Syn'); kb = PB.split(','); got = {k: v2('exclusive', k) for k in kb}; bu, bx, ball, _, _ = brute(kb)
check('T03 second priority order (--priority): exclusive = known answers and the per-base recount; union unchanged', rc == 0 and got == dict(motif_tract=590, compound_module=100, monomer_satellite=650, gene_array=390, unresolved=200) == bx
      and {k: v2('union', k) for k in K} == want_u and v2('exclusive', 'all_categories') == 1930 and rd(f'{O2}/Syn.satDNA.not_reported.tsv') == [], str(got))
m1 = [l.split() for l in open(f'{O2}/Syn.satDNA.exclusive_view.out', encoding='utf-8').read().split('\n')[3:] if 'Syn_CM_AC_1' in l]
check('T03 a feature cut in two by a kind of higher priority: two lines, one ID', len(m1) == 2 and m1[0][14] == m1[1][14] and [m1[0][5], m1[0][6], m1[1][5], m1[1][6]] == ['4951', '5000', '5101', '5150'], str(m1))
settings('report_priority = "motif_tract,compound_module"\n'); O3 = f'{TMP}/report_priority_settings'; rc, log = run('satdna_report.py', ['--genomes', 'Syn', '--out', O3]); S3, v3 = table(O3, 'Syn')
check('T03 priority from settings.toml [switches] report_priority (categories not named are appended in the default order)', rc == 0 and 'settings.toml [switches] report_priority' in log
      and [r['category'] for r in rd(f'{O3}/Syn.satDNA.sum.tsv') if r['table'] == 'exclusive'][:5] == ['motif_tract', 'compound_module', 'gene_array', 'monomer_satellite', 'unresolved'] and v3('exclusive', 'gene_array') == 390 and v3('exclusive', 'monomer_satellite') == 650)
settings(); O4 = f'{TMP}/report_priority_E'; rc, log = run('satdna_report.py', ['--genomes', 'Syn', '--out', O4, '--priority', 'E_element']); S4, v4 = table(O4, 'Syn'); ke = ['E_element'] + K; bu, bx, ball, _, _ = brute(ke, True)
check('T03 E_element enters the exclusive sum only when the priority names it', rc == 0 and v4('exclusive', 'E_element') == 30 and v4('exclusive', 'compound_module') == 180 and v4('exclusive', 'all_categories') == 1940 == ball and {k: v4('exclusive', k) for k in ke} == bx
      and ('exclusive', 'E_element') not in S, str({k: v4('exclusive', k) for k in ke}))
rc, log = run('satdna_report.py', ['--genomes', 'Syn', '--out', f'{TMP}/report_bad', '--priority', 'true_satellite'])
check('T03 a category outside the allowed set is refused', rc != 0 and 'not in the allowed set' in log)

# ------------------------------------------------------------------------------------------------ T04 absent inputs, comparison
rc, log = run('satdna_report.py', ['--genomes', 'Syn2', '--status', 'hor={TMP}/no_such_{g}.tsv'.replace('{TMP}', TMP)]); S5, v5 = table(O1, 'Syn2'); SRC = rd(f'{O1}/sources.tsv'); ab = [r for r in SRC if r['genome'] == 'Syn2' and r['state'] == 'absent']
L5 = {r['category']: r for r in rd(f'{O1}/Syn2.satDNA.sum.tsv') if r['table'] == 'layer'}
check('T04 catalogue only (no gap BED, no TE annotation, no rejoin, no library row, no status table): the report is written', rc == 0 and v5('union', 'gene_array') == 400 and v5('union', 'unresolved') == 1300 and v5('union', 'monomer_satellite') == 0 and v5('exclusive', 'all_categories') == 1700, log[-400:] if rc else '')
check('T04 absent is a row and a blank cell, never zero', len(ab) == 5 and all(r['rows_in_file'] == '' for r in ab) and S5[('union', 'gene_array')]['bp_overlapping_TE'] == '' and S5[('union', 'gene_array')]['pct_of_assembly_without_N'] == ''
      and S5[('genome', 'assembly_without_N')]['bp'] == '' and all(r['bp'] == '' and 'absent' in r['note'] for r in L5.values()) and S5[('union', 'gene_array')]['pct_of_assembly'] == '3.3333', f'{len(ab)} absent source rows: ' + '; '.join(r['source'][:40] for r in ab))
CP = {(r['table'], r['category']): r for r in rd(f'{O1}/satDNA.sum.compare.tsv')}
check('T04 comparison table: both genomes side by side; rows of Syn kept in sources.tsv', CP[('union', 'gene_array')]['Syn_bp'] == '400' and CP[('union', 'gene_array')]['Syn2_bp'] == '400' and CP[('exclusive', 'motif_tract')]['Syn_bp'] == '430'
      and CP[('exclusive', 'motif_tract')]['Syn2_bp'] == '0' and CP[('layer', 'E_element')]['Syn2_bp'] == '' and CP[('union', 'all_categories')]['Syn_pct_of_assembly'] == '16.0833' and any(r['genome'] == 'Syn' for r in SRC))

# ------------------------------------------------------------------------------------------------ T05 the gate
def gate(rep, tag):
    return run('gates_report.py', ['greport', '--tree', TMP, '--report', rep], dict(ENV, SATCHAIN_GATE_LOGDIR=f'{TMP}/logs_{tag}'))
res = {t: gate(o, t) for t, o in (('default', O1), ('B', O2), ('settings', O3), ('E', O4))}
check('T05 gate greport PASSES on the four reports (Syn and Syn2; three other priorities)', all(rc == 0 and 'FAIL' not in lg for rc, lg in res.values()) and sum(l.startswith('PASS') for l in res['default'][1].split('\n')) == 32, '; '.join(f'{t}: exit {rc}, {lg.count("PASS")} PASS' for t, (rc, lg) in res.items()))
if any(rc for rc, _ in res.values()): print('\n'.join(lg for _, lg in res.values()))
def damaged(tag, fn):
    d = f'{TMP}/damaged_{tag}'; shutil.copytree(O2, d); fn(d); rc, lg = gate(d, 'dmg_' + tag); return rc, [l.split()[1] for l in lg.split('\n') if l.startswith('FAIL')]
def edit(path, fn):
    s = open(path, encoding='utf-8').read(); t = fn(s); assert t != s, path
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write(t)
def d_sum(d): edit(f'{d}/Syn.satDNA.sum.tsv', lambda s: s.replace('\texclusive\tmonomer_satellite\t3\t2\t2\t3\t650\t', '\texclusive\tmonomer_satellite\t3\t2\t2\t3\t651\t'))
def d_twice(d):
    for x, a, b in (('.bed', '\t100\t150\tfamA', '\t100\t200\tfamA'), ('.out', '     101      150      (9850)', '     101      200      (9800)'), ('.gff3', '\t101\t150\t', '\t101\t200\t')): edit(f'{d}/Syn.satDNA.exclusive_view{x}', lambda s: s.replace(a, b))
def d_run(d):
    for x in ('.bed', '.out', '.gff3'): edit(f'{d}/Syn.satDNA.exclusive_view{x}', lambda s: '\n'.join(l for l in s.split('\n') if 'famN' not in l))
def d_name(d): edit(f'{d}/Syn.satDNA.exclusive_view.out', lambda s: s.replace('Satellite/unresolved', 'Satellite/true_satDNA'))
def d_pct(d): edit(f'{d}/Syn.satDNA.sum.tsv', lambda s: s.replace('\t16.0833\t16.2185\t', '\t16.0900\t16.2185\t'))
def d_done(d): os.remove(f'{d}/DONE.json'); text(f'{d}/Syn.satDNA.exclusive_view.out.tmp', 'left by an interrupted call\n')
D = {t: damaged(t, f) for t, f in (('sum', d_sum), ('twice', d_twice), ('run', d_run), ('name', d_name), ('pct', d_pct), ('done', d_done))}
check('T05 gate FAILS on an unfinished call (no DONE.json, a .tmp left)', D['done'][0] == 1 and D['done'][1] == ['greport_finished_Syn'], str(D['done']))
check('T05 gate FAILS on a changed bp of the composition table', D['sum'][0] == 1 and 'greport_exclusive_Syn' in D['sum'][1] and 'greport_lines_add_up_Syn' in D['sum'][1], str(D['sum']))
check('T05 gate FAILS when a base is counted twice in the exclusive view', D['twice'][0] == 1 and 'greport_each_base_once_Syn' in D['twice'][1], str(D['twice']))
check('T05 gate FAILS when a catalogue run is neither in the .out nor listed', D['run'][0] == 1 and 'greport_runs_Syn' in D['run'][1] and 'greport_lines_add_up_Syn' in D['run'][1], str(D['run']))
check('T05 gate FAILS on a category name outside the allowed set', D['name'][0] == 1 and 'greport_names_Syn' in D['name'][1], str(D['name']))
check('T05 gate FAILS on a percentage that does not follow from bp and the .fai', D['pct'][0] == 1 and D['pct'][1] == ['greport_percentages_Syn'], str(D['pct']))

# ------------------------------------------------------------------------------------------------ T06 determinism
def digest(d): return {f: hashlib.md5(open(os.path.join(d, f), 'rb').read()).hexdigest() for f in sorted(os.listdir(d)) if f.startswith('Syn.') or f == 'satDNA.sum.compare.tsv'}
O6 = f'{TMP}/report_again'; rc, log = run('satdna_report.py', ['--genomes', 'Syn', '--out', O6, '--priority', PB]); a, b = digest(O2), digest(O6)
check('T06 two runs give the same bytes (17 files)', rc == 0 and a == b and len(a) == 17, str([f for f in a if a[f] != b.get(f)]))

# ------------------------------------------------------------------------------------------------ T07 counts first (CR1 stage 1, CR3, CR4, CR6; 2026-11-29)
sys.path.insert(0, CODE) if CODE not in sys.path else None
import satdna_report as SR
S7 = rd(f'{O2}/Syn.satDNA.sum.tsv'); C7 = rd(f'{O2}/Syn.satDNA.counts.tsv'); F7 = rd(f'{O2}/Syn.satDNA.families.tsv'); GN7 = int(next(r['bp'] for r in S7 if r['category'] == 'assembly_without_N'))
U7 = {r['category']: r for r in S7 if r['table'] == 'union' and r['bp'] != '' and r['bp_overlapping_N'] != ''}
ok = all(int(r['covered_nonN_bp']) == int(r['bp']) - int(r['bp_overlapping_N']) and abs(float(r['coverage_pct_nonN']) - round(100.0 * int(r['covered_nonN_bp']) / GN7, 4)) < 1e-9 and r['headline_denominator'] == 'assembly_without_N' for r in U7.values())
check('T07 CR3: non-N numerator and percentage follow from bp, bp on N and the assembly without N', ok and len(U7) >= 5, str({k: (r['bp'], r['bp_overlapping_N'], r['covered_nonN_bp'], r['coverage_pct_nonN']) for k, r in U7.items()}))
onN = [k for k, r in U7.items() if int(r['bp_overlapping_N']) > 0]
check('T07 CR3: a feature crossing N has fewer non-N bp than bp (POS-), a category off N has the same (NEG-)', bool(onN) and all(int(U7[k]['covered_nonN_bp']) < int(U7[k]['bp']) for k in onN) and any(int(r['bp_overlapping_N']) == 0 and r['covered_nonN_bp'] == r['bp'] for r in U7.values()),
      f'categories with bp on N: {onN}')
kinds7 = [k for k in U7 if k in SR.KINDS]
check('T07 CR1: raw summed length >= union bp, per category', all(int(U7[k]['bp_raw_summed']) >= int(U7[k]['bp']) for k in kinds7) and any(int(U7[k]['bp_raw_summed']) > int(U7[k]['bp']) for k in kinds7 + ['all_categories']),
      str({k: (U7[k]['bp_raw_summed'], U7[k]['bp']) for k in kinds7 + ['all_categories']}))
REG = [r for r in C7 if r['table'] == 'register' and r['name'] != 'in_two_or_more_registers']; TWO = {r['kind']: int(r['bp_union']) for r in C7 if r['name'] == 'in_two_or_more_registers'}
okr = True; multi = []
for k in kinds7:
    rs = [r for r in REG if r['kind'] == k]
    okr &= sum(int(r['features']) for r in rs) == int(U7[k]['features']) and sum(int(r['bp_raw_summed']) for r in rs) == int(U7[k]['bp_raw_summed']) and all(r['counting_unit'] for r in rs)
    if len(rs) == 2: multi.append(k); okr &= sum(int(r['bp_union']) for r in rs) - TWO.get(k, 0) == int(U7[k]['bp'])
    if len(rs) == 1: okr &= int(rs[0]['bp_union']) == int(U7[k]['bp']) and k not in TWO
check('T07 CR6: the registers of a kind (own counting unit) add up to the kind only through their intersection', okr and bool(multi), f'kinds with two registers: {multi}; intersections {TWO}')
C4 = [r for r in C7 if r['table'] == 'category_cr4']; un = [r for r in C4 if r['kind'] == 'unresolved']
check('T07 CR4: object type beside the kind; an unresolved run is an unclassified tandem repeat only with established tandem organisation',
      SR.object_type('monomer_run', 3) == 'tandem_repeat' and SR.object_type('monomer_run', 2) == 'tandem_repeat_not_established' and SR.object_type('monomer_run', None) == 'tandem_repeat_not_established'
      and SR.category_cr4('unresolved', 'tandem_repeat') == 'unclassified_tandem_repeat' and SR.category_cr4('unresolved', 'tandem_repeat_not_established') == 'unresolved' and SR.category_cr4('monomer_satellite', 'tandem_repeat_not_established') == 'monomer_satellite'
      and all(r['name'] in ('unclassified_tandem_repeat', 'unresolved') for r in un) and all((r['name'] == 'unclassified_tandem_repeat') == (r['object_type'] == 'tandem_repeat') for r in un)
      and all(r['name'] == r['kind'] for r in C4 if r['kind'] != 'unresolved') and sum(int(r['features']) for r in un) == int(U7['unresolved']['features']) and all(r['object_type'] and r['category_cr4'] for r in F7),
      str([(r['name'], r['object_type'], r['features']) for r in un]))


# ------------------------------------------------------------------------------------------------ T08 second genome: flags, registers that overlap, N in every table (2026-11-29)
LEN3 = {'chrA': 20000}
text(f'{TMP}/genome/syn3.fa.fai', ''.join(f'{c}\t{n}\t10\t80\t81\n' for c, n in LEN3.items())); text(f'{TMP}/genome/syn3.gaps.bed', 'chrA\t0\t0\nchrA\t5000\t5200\nchrA\t9000\t9000\n')
with open(f'{TMP}/config/genomes.toml', 'a', encoding='utf-8', newline='\n') as fh: fh.write(f'\n[genome.Syn3]\nuse = true\nspecies = "Synthetic three"\nprefix = "Syn3"\nfasta = "{TMP}/genome/syn3.fa"\ngaps = "{TMP}/genome/syn3.gaps.bed"\n')
RUNS3 = [('Q1', 1000, 2000, 50, 20, 'famS', 'satellite', '5S-derived'), ('Q2', 3000, 3400, 40, 8, 'famR', 'satellite', 'tRNA-derived'), ('Q3', 4900, 5400, 2, 10, 'famK', 'satellite', ''), ('Q4', 7000, 7100, 50, 2, 'famX', 'unresolved', ''),
         ('Q5', 8000, 8300, 25, 12, 'famY', 'unresolved', ''), ('Q6', 8950, 9050, 50, 3, 'famS', 'satellite', '')]
wr(f'{TMP}/run/cat59/59_catalogue_Syn3.tsv', CATC + ['sequence_origin', 'rdna5s_gene_call_span_bp', 'sine_context'], [dict(rdna5s_gene_call_span_bp=240 if i == 'Q1' else '', sine_context='SINE_carrying_5S_derived' if i == 'Q2' else '', run_id=i, subgenome='Syn3', chrom='chrA', start0=s, end=e, bp=e - s, source='existing', array_id='B' + i, unit_bp=u, n_conf=n, n_weak=0, n_junk=0, mean_identity_conf=95.0,
                                                                               reverse_fraction=0.0, dominant_class='C01', family=f, element_class=ec, name_v46='Disp_' + f, sequence_origin=o) for i, s, e, u, n, f, ec, o in RUNS3])
with open(f'{TMP}/satlib_labels/satDNA_library.tsv', 'a', encoding='utf-8', newline='\n') as fh:
    for f, u, lab in (('famS', 50, 'monomer_satellite'), ('famR', 40, 'monomer_satellite'), ('famK', 2, 'motif_tract')): fh.write(TAB.join(str(dict(library_id=f, entry_type='satDNA_family', genome='Syn3', sequence='ACGT', length_bp=u, copies=10, evidence_label=lab, family=f, evidence_label_state='uniform').get(c, '')) for c in LIBC) + '\n')
F3 = []
def feat3(layer, fid, s, e, **kw): F3.append(dict(dict(genome='Syn3', chrom='chrA', start0=s, end=e, layer=layer, feature_id=fid, bp=e - s, source=layer + '_src', source_row=len(F3) + 1), **kw))
for i, s, e, u, n, f, ec, o in RUNS3: feat3('monomer_run', i, s, e, array_id='B' + i, feature_class=ec, library='satDNA', library_id=f, unit_bp=u)
feat3('motif_tract', 'U1', 5300, 5450, strand='+', feature_class='exact_tract', library='E', library_id='Syn3_M_AC', motif='AC', unit_bp=2); feat3('motif_tract', 'U2', 5150, 5250, strand='+', feature_class='exact_tract', library='E', library_id='Syn3_M_AC', motif='AC', unit_bp=2)
feat3('compound_module', 'M3', 12000, 12300, feature_class='E_module_span', library='E', library_id='Syn3_CM_AC_1', status='test=no_module_support;reason=low_power'); feat3('compound_module', 'M4', 12200, 12400, feature_class='E_module_span', library='E', library_id='Syn3_CM_AC_1', status='test=no_module_support')
feat3('compound_module', 'M5', 13000, 13100, feature_class='E_module_span', library='E', library_id='Syn3_CM_AC_2', status='test=module_support')
for j, (s, e) in enumerate([(12050, 12070), (12060, 12090), (1100, 1120)], 3): feat3('E_element', f'E{j}', s, e, strand='+', library='E', library_id='Syn3_E_AC_1', status='scan=element')
feat3('gap', 'G0', 0, 0, feature_class='zero_length_row_at_chromosome_start'); feat3('gap', 'G1', 5000, 5200, feature_class='assembly_gap'); feat3('gap', 'G2', 9000, 9000, feature_class='contig_join_zero_length')
F3.sort(key=lambda r: (r['start0'], r['end'], r['layer'])); wr(f'{TMP}/rejoin/feature_layers_Syn3.tsv', FC, F3, ['synthetic rejoin table 3'])
wr(f'{TMP}/rdna5s/rdna5s_family_classes.tsv', ['genome', 'family', 'class_5S'], [dict(genome='Syn3', family='famS', class_5S='satellite_with_5S_fragment'), dict(genome='Syn', family='famA', class_5S='counted_only')])
O8 = f'{TMP}/report_syn3'; rc, log = run('satdna_report.py', ['--genomes', 'Syn3', '--out', O8, '--legacy-names']); S8, v8 = table(O8, 'Syn3')
check('T08 the report runs on Syn3 (5S class table found under the run root)', rc == 0, log[-600:] if rc else '')
if rc: print(log)
want8 = dict(gene_array=0, monomer_satellite=1500, compound_module=100, motif_tract=550, unresolved=400)
check('T08 union per kind = known answers; N row of the genome', {k: v8('union', k) for k in K} == want8 and v8('union', 'all_categories') == 2550 and v8('genome', 'assembly_without_N') == 19800 and v8('genome', 'assembly_N') == 200 and S8[('genome', 'assembly_N')]['features'] == '1',
      str({k: v8('union', k) for k in K}))
mt = S8[('union', 'motif_tract')]; al = S8[('union', 'all_categories')]
check('T08 CR3: an annotation crossing N in the composition table (POS- motif_tract 200 bp on N; NEG- monomer_satellite 0, the zero-length join gives no N base)', (mt['bp_overlapping_N'], mt['covered_nonN_bp'], mt['coverage_pct_nonN'], mt['bp_raw_summed']) == ('200', '350', '1.7677', '750')
      and (al['covered_nonN_bp'], al['coverage_pct_nonN'], al['pct_of_assembly'], al['headline_denominator']) == ('2350', '11.8687', '12.75', 'assembly_without_N') and S8[('union', 'monomer_satellite')]['bp_overlapping_N'] == '0'
      and S8[('union', 'monomer_satellite')]['covered_nonN_bp'] == '1500', str((mt['bp_overlapping_N'], mt['covered_nonN_bp'], mt['coverage_pct_nonN'], al['covered_nonN_bp'], al['coverage_pct_nonN'])))
FM8 = {(r['kind'], r['family']): r for r in rd(f'{O8}/Syn3.satDNA.families.tsv')}; BC8 = rd(f'{O8}/Syn3.satDNA.by_chrom.tsv')[0]; SB8 = [r for r in rd(f'{O8}/Syn3.satDNA.size_bins.tsv') if r['kind'] == 'motif_tract' and r['rule_set'] == 'design']
check('T08 CR3: the same annotation in the family, chromosome and size-bin tables', (FM8[('motif_tract', 'famK')]['bp_union'], FM8[('motif_tract', 'famK')]['bp_union_nonN']) == ('500', '300') and FM8[('motif_tract', '(AC)n')]['bp_union_nonN'] == '200'
      and (BC8['N_bp'], BC8['length_nonN_bp'], BC8['motif_tract_union_nonN_bp'], BC8['all_categories_nonN_bp'], BC8['coverage_pct_nonN'], BC8['headline_denominator']) == ('200', '19800', '350', '2350', '11.8687', 'length_nonN_bp')
      and {r['size_bin']: (r['bp_union'], r['bp_union_nonN']) for r in SB8} == {'micro': ('500', '300'), 'not_given': ('250', '200')}, str((FM8[('motif_tract', 'famK')]['bp_union_nonN'], BC8['length_nonN_bp'], BC8['coverage_pct_nonN'], [(r['size_bin'], r['bp_union_nonN']) for r in SB8])))
C8 = rd(f'{O8}/Syn3.satDNA.counts.tsv'); c8 = lambda t, k, n: next((r for r in C8 if (r['table'], r['kind'], r['name']) == (t, k, n)), None)
ra, rb_, rx = c8('register', 'motif_tract', 'monomer_run'), c8('register', 'motif_tract', 'motif_tract'), c8('register', 'motif_tract', 'in_two_or_more_registers')
check('T08 CR6: two registers of one kind that overlap (POS- 200 bp shared; NEG- a kind with one register has no shared row)', (ra['features'], ra['bp_union'], ra['covered_nonN_bp'], rb_['features'], rb_['bp_raw_summed'], rb_['bp_union'], rx['bp_union']) == ('1', '500', '300', '2', '250', '250', '200')
      and int(ra['bp_union']) + int(rb_['bp_union']) - int(rx['bp_union']) == 550 and c8('register', 'monomer_satellite', 'in_two_or_more_registers') is None and ra['counting_unit'] != rb_['counting_unit'], str((ra['bp_union'], rb_['bp_union'], rx['bp_union'])))
u4 = {(r['name'], r['object_type']): (r['features'], r['bp_union']) for r in C8 if r['table'] == 'category_cr4' and r['kind'] == 'unresolved'}
P8 = [dict(x.split('=', 1) for x in l.rstrip('\n').split(TAB)[8].split(';')) | dict(_s=l.split(TAB)[3], _e=l.split(TAB)[4]) for l in open(f'{O8}/Syn3.satDNA.features.gff3', encoding='utf-8') if not l.startswith('#')]; p8 = {x['feature_id']: x for x in P8}
check('T08 CR4: an unresolved run below TANDEM_MIN_CONF stays unresolved (NEG-), one above is an unclassified tandem repeat (POS-); the kind is unresolved for both', u4 == {('unclassified_tandem_repeat', 'tandem_repeat'): ('1', '300'), ('unresolved', 'tandem_repeat_not_established'): ('1', '100')}
      and (p8['Q4']['kind'], p8['Q4']['category_cr4'], p8['Q4']['object_type']) == ('unresolved', 'unresolved', 'tandem_repeat_not_established') and (p8['Q5']['kind'], p8['Q5']['category_cr4'], p8['Q5']['object_type']) == ('unresolved', 'unclassified_tandem_repeat', 'tandem_repeat')
      and v8('union', 'unresolved') == 400, str(u4))
o5 = c8('sequence_origin', 'monomer_satellite', '5S-derived'); ot_ = c8('sequence_origin', 'monomer_satellite', 'tRNA-derived'); k5 = c8('class_5S', 'monomer_satellite', 'satellite_with_5S_fragment')
check('T08 5S: a 5S-derived and a tRNA-derived run are reported with their flag and keep their kind; the 5S class table is a label (POS- famS; NEG- famR has none)', (o5['features'], o5['bp_union'], ot_['features'], ot_['bp_union']) == ('1', '1000', '1', '400')
      and (p8['Q1']['kind'], p8['Q1']['sequence_origin'], p8['Q1']['class_5S']) == ('monomer_satellite', '5S-derived', 'satellite_with_5S_fragment') and (p8['Q2']['kind'], p8['Q2']['sequence_origin']) == ('monomer_satellite', 'tRNA-derived') and 'class_5S' not in p8['Q2']
      and 'sequence_origin' not in p8['Q6'] and p8['Q6']['class_5S'] == 'satellite_with_5S_fragment' and (k5['features'], k5['bp_union']) == ('2', '1100') and (FM8[('monomer_satellite', 'famS')]['sequence_origin'], FM8[('monomer_satellite', 'famS')]['class_5S']) == ('5S-derived', 'satellite_with_5S_fragment')
      and FM8[('monomer_satellite', 'famR')]['class_5S'] == '' and not any(r['kind'] == 'gene_array' for r in FM8.values()), str((p8['Q1'].get('sequence_origin'), p8['Q1'].get('class_5S'), k5 and k5['features'])))
le, lc_, lb_ = c8('layer_register', '', 'E_element'), c8('layer_register', '', SR.NO_SUPPORT), c8('layer_register', '', 'compound_block')
check('T08 CR2 / CR7: E copies and candidate module spans in registers of their own (raw summed length beside union), never in a category', (le['features'], le['bp_raw_summed'], le['bp_union']) == ('3', '70', '60') and (lc_['features'], lc_['bp_raw_summed'], lc_['bp_union']) == ('2', '500', '400')
      and v8('union', 'compound_module') == 100 and S8[('union', 'compound_module')]['features'] == '1' and ('exclusive', 'E_element') not in S8 and not any(x['feature_id'] in ('M3', 'M4', 'E3') for x in P8), str((le['bp_raw_summed'], le['bp_union'], lc_['bp_raw_summed'], lc_['bp_union'])))
PB8 = [l.rstrip('\n').split(TAB) for l in open(f'{O8}/Syn3.satDNA.features.bed', encoding='utf-8')]; XB8 = [l.rstrip('\n').split(TAB) for l in open(f'{O8}/Syn3.satDNA.exclusive_view.bed', encoding='utf-8')]
check('T08 CR1: the primary annotation is non-exclusive (9 features whole, 2750 bp summed, overlap kept); the exclusive pieces are a derived view (2550 bp, each base once)', len(PB8) == 9 == len(P8) and sum(int(b[2]) - int(b[1]) for b in PB8) == 2750 == int(al['bp_raw_summed'])
      and sum(int(b[2]) - int(b[1]) for b in XB8) == 2550 and (p8['Q3']['_s'], p8['Q3']['_e'], p8['Q3']['bp_on_N'], p8['U2']['bp_in_derived_exclusive_view'], p8['U1']['bp_in_derived_exclusive_view']) == ('4901', '5400', '200', '0', '50')
      and all(x['view'] == 'primary_non_exclusive' for x in P8) and 'DERIVED EXCLUSIVE VIEW' in open(f'{O8}/Syn3.satDNA.exclusive_view.gff3', encoding='utf-8').read(2000), f'{len(PB8)} rows, {sum(int(b[2]) - int(b[1]) for b in PB8)} bp')
same = all(open(f'{O8}/Syn3.satDNA.exclusive_view{x}', 'rb').read() == open(f'{O8}/Syn3.satDNA{x}', 'rb').read() for x in ('.out', '.gff3', '.bed'))
check('T08 way back: --legacy-names writes the derived view under the old names too (same bytes); without it the old names are not written', same and not os.path.exists(f'{O2}/Syn.satDNA.out') and os.path.exists(f'{O2}/Syn.satDNA.exclusive_view.out'))
LG8 = [dict(x.split('=', 1) for x in l.rstrip('\n').split(TAB)[8].split(';')) | dict(_s=l.split(TAB)[3], _e=l.split(TAB)[4]) for l in open(f'{O8}/Syn3.satDNA.layers.gff3', encoding='utf-8') if not l.startswith('#')]; zl = [x for x in LG8 if x.get('zero_length') == 'yes']
L8 = {r['category']: r for r in rd(f'{O8}/Syn3.satDNA.sum.tsv') if r['table'] == 'layer'}
check('T08 gaps: a zero-length row of the gap layer carries no base (gap layer 200 bp in 3 rows) and is flagged in the layers GFF3', (L8['gap']['features'], L8['gap']['bp']) == ('3', '200') and sorted(x['feature_id'] for x in zl) == ['G0', 'G2'] and all(x['layer'] == 'gap' for x in zl), str((L8['gap']['features'], L8['gap']['bp'], len(zl))))

CL8 = {r['run_id']: r for r in rd(f'{O8}/Syn3.satDNA.catalogue_labels.tsv')}
check('T08 5S labels carried as they stand: a gene-call span keeps its own column and is not the run span (POS- Q1: 240 against 1000 bp); a SINE context from the catalogue is carried (Q2), otherwise NOT_TESTED; runs without a label have no row (NEG- Q3)',
      set(CL8) == {'Q1', 'Q2', 'Q6'} and (CL8['Q1']['run_span_bp'], CL8['Q1']['rdna5s_gene_call_span_bp'], CL8['Q1']['class_5S'], CL8['Q1']['sine_context'], CL8['Q1']['kind']) == ('1000', '240', 'satellite_with_5S_fragment', 'NOT_TESTED', 'monomer_satellite')
      and (CL8['Q2']['sine_context'], CL8['Q2']['sequence_origin'], CL8['Q2']['kind']) == ('SINE_carrying_5S_derived', 'tRNA-derived', 'monomer_satellite') and p8['Q1']['rdna5s_gene_call_span_bp'] == '240' and 'never used as the span' in CL8['Q1']['span_basis'], str(CL8.get('Q1')))

# ------------------------------------------------------------------------------------------------ T09 the gate on the new columns
import gates_report as GR
check('T09 the allowed names are the same in the stage and in the gate (kinds, category_cr4, object types, file names)', tuple(SR.ALLOWED) == GR.ALLOWED and tuple(SR.ALLOWED_CR4) == GR.ALLOWED_CR4 and tuple(SR.OBJECT_TYPES) == GR.OBJECT_TYPES and (SR.XV, SR.PRIMARY) == (GR.XV, GR.PRIMARY))
rc, lg = gate(O8, 'syn3'); p9 = [l.split()[1] for l in lg.split('\n') if l.startswith('PASS')]
check('T09 gate greport PASSES on Syn3 (16 items, four of them on the counts and the primary annotation)', rc == 0 and 'FAIL' not in lg and len(p9) == 16 and {'greport_counts_nonN_raw_Syn3', 'greport_counts_registers_Syn3', 'greport_counts_cr4_Syn3', 'greport_primary_Syn3'} <= set(p9), f'exit {rc}; {len(p9)} PASS')
if rc: print(lg)
def damaged8(tag, fn):
    d = f'{TMP}/damaged8_{tag}'; shutil.copytree(O8, d); fn(d); rc, lg = gate(d, 'dmg8_' + tag); return rc, [l.split()[1] for l in lg.split('\n') if l.startswith('FAIL')]
def cell(path, pick, col, val):
    L = open(path, encoding='utf-8').read().split('\n'); h = next(i for i, l in enumerate(L) if l and not l.startswith('#')); cols = L[h].split(TAB); n = 0
    for i in range(h + 1, len(L)):
        if not L[i]: continue
        f = L[i].split(TAB); r = dict(zip(cols, f))
        if pick(r): f[cols.index(col)] = str(val); L[i] = TAB.join(f); n += 1
    assert n == 1, (path, col, n)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write('\n'.join(L))
D8 = {t: damaged8(t, f) for t, f in (
    ('nonN', lambda d: cell(f'{d}/Syn3.satDNA.sum.tsv', lambda r: (r['table'], r['category']) == ('union', 'motif_tract'), 'covered_nonN_bp', 550)),
    ('raw', lambda d: cell(f'{d}/Syn3.satDNA.sum.tsv', lambda r: (r['table'], r['category']) == ('union', 'motif_tract'), 'bp_raw_summed', 500)),
    ('reg', lambda d: cell(f'{d}/Syn3.satDNA.counts.tsv', lambda r: (r['table'], r['kind'], r['name']) == ('register', 'motif_tract', 'in_two_or_more_registers'), 'bp_union', 0)),
    ('cr4', lambda d: edit(f'{d}/Syn3.satDNA.layers.gff3', lambda s: s.replace('category_cr4=unresolved;', 'category_cr4=unclassified_tandem_repeat;'))),
    ('cr4t', lambda d: cell(f'{d}/Syn3.satDNA.counts.tsv', lambda r: (r['table'], r['name']) == ('category_cr4', 'unclassified_tandem_repeat'), 'name', 'true_tandem_repeat')),
    ('prim', lambda d: edit(f'{d}/Syn3.satDNA.features.bed', lambda s: '\n'.join(l for l in s.split('\n') if '\tU2\t' not in l))))}
check('T09 gate FAILS when the non-N numerator still holds the bp on N', D8['nonN'][0] == 1 and 'greport_counts_nonN_raw_Syn3' in D8['nonN'][1], str(D8['nonN']))
check('T09 gate FAILS when the raw summed length is below the union', D8['raw'][0] == 1 and 'greport_counts_nonN_raw_Syn3' in D8['raw'][1], str(D8['raw']))
check('T09 gate FAILS when two registers no longer add up to their kind through the shared bp', D8['reg'][0] == 1 and 'greport_counts_registers_Syn3' in D8['reg'][1], str(D8['reg']))
check('T09 gate FAILS when an unresolved run without established tandem organisation is called an unclassified tandem repeat', D8['cr4'][0] == 1 and 'greport_counts_cr4_Syn3' in D8['cr4'][1], str(D8['cr4']))
check('T09 gate FAILS on a category_cr4 name outside the allowed set', D8['cr4t'][0] == 1 and 'greport_counts_cr4_Syn3' in D8['cr4t'][1], str(D8['cr4t']))
check('T09 gate FAILS when a feature is missing from the primary annotation', D8['prim'][0] == 1 and 'greport_primary_Syn3' in D8['prim'][1], str(D8['prim']))

nfail = sum(1 for _, ok in RES if not ok); print(f'\n{len(RES) - nfail} of {len(RES)} checks passed; {round(time.time() - T0, 1)} s; folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nfail else 0)
