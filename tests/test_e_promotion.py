#!/usr/bin/env python3
"""tests/test_e_promotion.py (SatChain v5.0, 2026-11-29): the PROMOTION GATE gpromote of gates_layers.py, on a hand-made fixture tree
(no genome, no scanner; seconds). Author rule: 'do not promote failed or unvalidated evidence into the authoritative catalogue'.
The promoted view and the promotion columns are made by the real functions (e_measures.promotion / promoted_rows, satlib_labels.py);
the gate recomputes every validation from the control cells of the fixture.

Fixture (genome Syn): E1 (motif AC) E-element recurrence and module recurrence SUPPORTED, periodicity SUPPORTED_PROVISIONAL; E2 (AC)
UNRESOLVED; E3 (AG) UNRESOLVED (its motif controls fail). Control tables: Syn_controls.tsv (AC passes, AG fails), E_modrec_controls.tsv
(E_MODREC_v1 passes every reference cell; E_MODPER_v1 fails NEG-scattered 3 of 10), fork cells: FE1_module_test FAILS at the tract 4-5 unit
cells of motifs 4 / 5 / 6 bp (10/13, 15/21, 10/16: the numbers of the fork controls of 2026-11-29), FE2_rescue_lane FAILS (POS- 0 of 100),
FE3 passes. Classes: c2 = compound_module label with module_support_status SUPPORTED_PROVISIONAL; c3 = rescue-lane class.

  P8a clean set: gate PASSES; E_promoted.tsv = the SUPPORTED + VALIDATED rows only; library promotion_state as expected; label of c2 not promoted
  P8b NEG- a SUPPORTED_PROVISIONAL row copied into the promoted table: FAILS
  P8c NEG- the same row with its status and stored validation rewritten to SUPPORTED / VALIDATED: still FAILS (source row + recomputed method)
  P8d NEG- a control cell of a cited method made to fail (E_REC_v1 of motif AC; then E_MODREC_v1): FAILS although no promoted row changed
  P8e NEG- FE1 lane: a class row promoted on the module test, every stored flag set to SUPPORTED / VALIDATED: FAILS; passes only when the
      control CELLS themselves pass (cells of tracts >= 6 units only: shows what the gate is keyed to, not a decision)
  P8f NEG- FE2 rescue lane: a rescue-lane class in a promoted table FAILS, also with passing FE2 cells (the lane is never promoted)
  P8g NEG- catalogue label compound_module written as promoted while FE1 fails: FAILS
  P8h NEG- library: an UNRESOLVED element marked PROMOTED; a junction-candidate entry; a status cell SUPPORTED without backing: each FAILS
  P8i 7-9 bp: an element of an 8-bp motif PROMOTED without extension cells FAILS; with validated E_EXT79_v1[8] cells it passes; with a failing cell FAILS
  P8j catalogue: promoted_class CONFIRMED with an axis that is not SUPPORTED FAILS
  P8k an empty promoted table and a library with nothing promoted PASS (nothing promoted is a valid state)
  P8l NEG- (round F1c) grid table absent: the writer rule (e_measures.validations_in_force) leaves the module method PROVISIONAL, the module is not promoted
      and the gate passes; the module forced to PROMOTED, or tables written as validated without the grid table, FAIL
  P8m NEG- (round F1c) stability_status / guided_status set to SUPPORTED by hand (the verifier's reproduction): FAILS; passes only with control cells of the two axes
  P8n (round F1c) readers: promoted catalogue columns of E_library.tsv / E_modules_tested.tsv and the promoted columns of the rejoin feature table are
      checked against the gated sources (hand-made tables with the columns the readers write)
  Every tree of the positive cases holds a validating grid table E_periodicity_validation.tsv (grid_cells()); without it no module can be promoted.
usage: python -B -P -X utf8 tests/test_e_promotion.py [--keep]"""
import csv, os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_promotion_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_ROOT'] = TMP
import layers_common as LC, e_measures as EMS, gates_layers as GL
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; G = 'Syn'


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def gate(tree, extra=()):
    p = subprocess.run(PY + [CODE + '/gates_layers.py', 'gpromote', '--tree', tree, '--genome', G] + list(extra), capture_output=True, text=True, encoding='utf-8', env=dict(os.environ))
    return p.returncode, p.stdout + p.stderr


def fails(out): return ' '.join(l.split()[1] for l in out.split('\n') if l.startswith('FAIL'))


# ------------------------------------------------------------------ the fixture tree
V, PV, FV = 'VALIDATED', 'PROVISIONAL', 'FAILED_VALIDATION'
def fam(e, motif, er, erv, mr, mp, copies=12):
    return dict(genome=G, motif=motif, element=e, library_id=f'{G}_E_{motif}_{e}', copies=copies, observed_e_recurrence='yes', e_recurrence_status=er, e_recurrence_reason='fixture', method_e_recurrence='E_REC_v1',
                method_validation_e_recurrence=erv, module_recurrence_status=mr, module_recurrence_reason='fixture', method_module_recurrence='E_MODREC_v1', method_validation_module_recurrence=V,
                module_periodicity_status=mp, module_periodicity_reason='fixture', method_module_periodicity='E_MODPER_v1', method_validation_module_periodicity=FV)
FAM = [fam('Syn_AC_E1', 'AC', 'SUPPORTED', V, 'SUPPORTED', 'SUPPORTED_PROVISIONAL'), fam('Syn_AC_E2', 'AC', 'UNRESOLVED', V, 'UNRESOLVED', 'NOT_TESTED'), fam('Syn_AG_E3', 'AG', 'UNRESOLVED', FV, 'UNRESOLVED', 'NOT_TESTED')]
BLK = [dict(genome=G, motif='AC', block='0', element='Syn_AC_E1', library_id='Syn_E_AC_Syn_AC_E1', copies_in_block=12, module_recurrence_status='SUPPORTED', method_validation_module_recurrence=V,
            module_periodicity_status='SUPPORTED_PROVISIONAL', method_validation_module_periodicity=FV, e_recurrence_status='SUPPORTED'),
       dict(genome=G, motif='AC', block='1', element='Syn_AC_E2', library_id='Syn_E_AC_Syn_AC_E2', copies_in_block=4, module_recurrence_status='UNRESOLVED', method_validation_module_recurrence=V,
            module_periodicity_status='NOT_TESTED', method_validation_module_periodicity=FV, e_recurrence_status='UNRESOLVED')]
FCOLS = list(FAM[0]); BCOLS = list(BLK[0])
LIBC = ['library_id', 'entry_type', 'genome', 'motif', 'scan_name', 'copies', 'e_recurrence_status', 'module_recurrence_status', 'module_periodicity_status', 'promotion_state', 'promotion_reason',
        'status_calibrated_promoted',      # round F1c: written by e_library.py (blank here: the fixture has no catalogue)
        'evidence_label', 'evidence_label_promoted']      # round F1e: the observed library label (e_library.py) and the promoted one (e_measures.promoted_library_label)
LIBLAB = {'primitive_motif': 'motif_tract', 'E_element': 'not_applicable', 'compound_module': 'compound_module'}      # the labels e_library.py writes (compound_module = raw module_support in >= 1 block)
def library(FAM_, extv=None):
    L = [dict(library_id=f'{G}_M_{m}', entry_type='primitive_motif', genome=G, motif=m, scan_name='') for m in sorted({f['motif'] for f in FAM_})]
    for f in FAM_:
        for t in ('E_element', 'compound_module'):
            L.append(dict(library_id=f['library_id'] if t == 'E_element' else f['library_id'].replace('_E_', '_CM_', 1), entry_type=t, genome=G, motif=f['motif'], scan_name=f['element'], copies=f['copies'],
                          e_recurrence_status=f['e_recurrence_status'], module_recurrence_status=f['module_recurrence_status'], module_periodicity_status=f['module_periodicity_status']))
    byel = {f['element']: f for f in FAM_}
    for r in L:
        r['promotion_state'], r['promotion_reason'] = EMS.promotion(r['entry_type'], byel.get(r['scan_name']), extv or {})
        r['evidence_label'] = LIBLAB[r['entry_type']]; r['evidence_label_promoted'] = EMS.promoted_library_label(r, byel.get(r['scan_name']), r['promotion_state'])
    return L
MODC = ['control', 'planted_copies', 'jitter_units', 'loss', 'elements_per_module', 'replicate', 'modrec_call', 'periodic_call']
def modrec_controls(neg_modrec_yes=0, neg_periodic_yes=3):
    R = [dict(control='POS', planted_copies=n, jitter_units=j, loss=l, elements_per_module=e, replicate=k, modrec_call='yes', periodic_call='yes' if j == 0 else 'no')
         for n in (3, 10, 20) for j in (0, 2, 5, 10) for l in (0.0, 0.25) for e in (1, 3) for k in range(5)]
    for c in ('NEG-scattered', 'NEG-inserts'):
        R += [dict(control=c, planted_copies=10, jitter_units='', loss='', elements_per_module='', replicate=k, modrec_call='yes' if c == 'NEG-scattered' and k < neg_modrec_yes else 'no',
                   periodic_call='yes' if c == 'NEG-scattered' and k < neg_periodic_yes else 'no') for k in range(10)]
    return R
VC = ['genome', 'micro_motif_range', 'check', 'decision', 'check_description', 'kind', 'cell', 'counted', 'called', 'n', 'rate', 'limit', 'within_limit', 'check_validation']
def fork_cells(fe1_from6_only=False, fe2_pass=False):
    """FE1: POS- cells by motif and tract class (numbers of the fork controls of 2026-11-29: tracts of 4-5 units fail for motifs of 4, 5, 6 bp)"""
    C = []
    def put(chk, kind, cell, k, n): C.append(dict(check=chk, kind=kind, cell=cell, called=k, n=n))
    for m, (k45, n45) in zip((1, 2, 3, 4, 5, 6), ((6, 6), (5, 5), (4, 4), (10, 13), (15, 21), (10, 16))):
        if not fe1_from6_only: put('FE1_module_test', 'POS', f'motif {m} bp | tract 4-5 units', k45, n45)
        put('FE1_module_test', 'POS', f'motif {m} bp | tract >= 6 units', 10, 10)
    put('FE1_module_test', 'NEG', 'NEG-synthetic-compound-scattered', 0, 100)
    put('FE2_rescue_lane', 'POS', 'low-share modules', 90 if fe2_pass else 0, 100); put('FE2_rescue_lane', 'NEG', 'NEG-monomer-with-tract', 0, 48)
    put('FE3_short_monomer_label', 'POS', 'unit 20 bp', 7, 8); put('FE3_short_monomer_label', 'NEG', 'NEG-motif-tracts', 0, 630)
    val = {}
    for c in C:
        r = c['called'] / c['n']; c['_ok'] = r >= 0.8 if c['kind'] == 'POS' else r <= 0.05; val[c['check']] = val.get(c['check'], True) and c['_ok']
    return [dict(c, genome=G, micro_motif_range='1-6', decision=c['check'][:3], check_description='fixture', counted='fixture', rate=f"{c['called'] / c['n']:.4f}", limit='>= 0.8' if c['kind'] == 'POS' else '<= 0.05',
                 within_limit='yes' if c['_ok'] else 'no', check_validation=V if val[c['check']] else FV) for c in C]
ECOLS = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'segment_id', 'unit_bp', 'primitive_period_bp', 'primitive_motif', 'size_bin_legacy_v49', 'size_bin_design', 'evidence_label', 'label_reason',
         'consensus_motif_1to6', 'module_support_status', 'compound_screen', 'compound_rescue_status']
CLS = [dict(array_id='Syn_A1', monomer_class='C01', unit_bp=180, primitive_period_bp=180, evidence_label='monomer_satellite', module_support_status='NOT_TESTED', compound_screen='not_a_candidate', compound_rescue_status='NOT_TESTED'),
       dict(array_id='Syn_A2', monomer_class='C01', unit_bp=33, primitive_period_bp=33, primitive_motif='AC', evidence_label='compound_module', module_support_status='SUPPORTED_PROVISIONAL', compound_screen='candidate_share_ge_0p50', compound_rescue_status='NOT_TESTED'),
       dict(array_id='Syn_A3', monomer_class='C01', unit_bp=60, primitive_period_bp=60, primitive_motif='AC', evidence_label='monomer_satellite', module_support_status='SUPPORTED_PROVISIONAL', compound_screen='rescue_lane_share_lt_0p50', compound_rescue_status='SUPPORTED_PROVISIONAL')]
for i, r in enumerate(CLS, 1): r.update(genome=G, set='existing', chrom='c1', start0=1000 * i, end=1000 * i + 600, segment_id=f'Syn_EVS{i:07d}', size_bin_legacy_v49='mini', size_bin_design='mini', label_reason='fixture', consensus_motif_1to6='')
CID = lambda r: f"{r['set']}|{r['array_id']}|{r['monomer_class']}"


def grid_cells(mrec_neg=0):
    """a statistic-level grid table (E_periodicity_validation.tsv, cell form) in which both module methods pass every counted cell (round F1c:
    without it the two methods are at most PROVISIONAL); mrec_neg = NEG-mingap arrays called by module recurrence, of 40"""
    # round F1e: the table is the WHOLE default grid design (e_measures.grid_design_cells: 448 cells per method, 20 arrays each); a smaller grid no longer validates
    R = []; D = EMS.grid_design_cells(EMS.GRID_DEFAULT)
    for meth in ('E_MODPER_v1', 'E_MODREC_v1'):
        cells = sorted(D[meth]); bad1 = next(c for k, c in cells if k == 'NEG' and c.startswith('NEG-mingap'))
        R += LC.cell_rows(meth, '', 'synthetic', [(k, c, 20 if k == 'POS' else 9 if k == 'REPORTED' else (mrec_neg if meth == 'E_MODREC_v1' and c == bad1 else 0), EMS.GRID_DEFAULT_REPS) for k, c in cells], counted='fixture')
    return R


def build(tree, FAM_=FAM, BLK_=BLK, cells=None, modc=None, pos_ac=55, classes=CLS, lib=None, promoted=None, grid='pass'):
    EL, C, FK = f'{tree}/epath/library', f'{tree}/epath/compounds', f'{tree}/fork/{G}'
    if grid is not None: LC.wr(f'{EL}/E_periodicity_validation.tsv', LC.CELL_COLS, grid_cells() if grid == 'pass' else grid)
    LC.wr(f'{EL}/E_measures_family.tsv', FCOLS, FAM_); LC.wr(f'{EL}/E_measures_block.tsv', BCOLS, BLK_)
    LC.wr(f'{EL}/E_library.tsv', LIBC, library(FAM_) if lib is None else lib)
    LC.wr(f'{EL}/E_promoted.tsv', EMS.PROMO_COLS, EMS.promoted_rows(FAM_, BLK_, {}) if promoted is None else promoted)
    LC.wr(f'{EL}/E_modrec_controls.tsv', MODC, modrec_controls() if modc is None else modc)
    LC.wr(f'{EL}/E_junction_candidates.tsv', ['junction_candidate_id', 'junction_homology_group', 'genome'], [dict(junction_candidate_id='Syn_JC_abc123', junction_homology_group='Syn_JG_1', genome=G)])
    LC.wr(f'{C}/{G}_controls.tsv', ['motif', 'POS_young_recovered_of_60', 'NEG_shuffled_above_chance', 'NEG_shuffled_clusters'],
          [dict(motif='AC', POS_young_recovered_of_60=pos_ac, NEG_shuffled_above_chance=0, NEG_shuffled_clusters=10), dict(motif='AG', POS_young_recovered_of_60=30, NEG_shuffled_above_chance=0, NEG_shuffled_clusters=4)])
    LC.wr(f'{FK}/evidence_validation_cells.tsv', VC, fork_cells() if cells is None else cells); LC.wr(f'{FK}/evidence_classes.tsv', ECOLS, classes); LC.wr(f'{FK}/evidence_segments.tsv', ECOLS, classes)
    return tree


# ------------------------------------------------------------------ P8a the clean set
A = build(TMP + '/clean')
PRO = rd(A + '/epath/library/E_promoted.tsv'); LIB = {r['library_id']: r for r in rd(A + '/epath/library/E_library.tsv')}
# catalogue labels by the real satlib_labels.py (families + classes of a tiny definitions folder)
DEFS = TMP + '/defs'
LC.wr(f'{DEFS}/{G}/families.tsv', ['family', 'status', 'rep_length_bp'], [dict(family='SynSat01', status='ok', rep_length_bp=180), dict(family='SynSat02', status='ok', rep_length_bp=33), dict(family='SynSat03', status='ok', rep_length_bp=60)])
LC.wr(f'{DEFS}/{G}/classes_families.tsv', ['family', 'subfamily', 'set', 'array_id', 'monomer_class', 'copies', 'length_bp'],
      [dict(family=f'SynSat0{i}', subfamily='', set='existing', array_id=r['array_id'], monomer_class='C01', copies=10, length_bp=r['unit_bp']) for i, r in enumerate(CLS, 1)])
p = subprocess.run(PY + [CODE + '/satlib_labels.py', '--genomes', G, '--defs', DEFS, '--fork-root', A + '/fork', '--out', A + '/satlib_labels'], capture_output=True, text=True, encoding='utf-8', env=dict(os.environ))
CLAB = {r['array_id']: r for r in rd(f'{A}/satlib_labels/{G}/class_labels.tsv')} if p.returncode == 0 else {}
rc, out = gate(A)
want = {('Syn_AC_E1', 'e_recurrence'), ('Syn_AC_E1', 'module_recurrence'), ('Syn_AC_E1|b0', 'module_recurrence')}
check('P8a clean set: gate gpromote PASSES; E_promoted.tsv holds only the SUPPORTED rows of VALIDATED methods (E1: E recurrence, module recurrence; not its PROVISIONAL periodicity); library of record = E1 element + module; '
      'label compound_module of class A2 is kept and NOT promoted (FE1 check fails its cells)',
      rc == 0 and 'gate gpromote: PASS' in out and {(r['object_id'], r['axis']) for r in PRO} == want
      and [LIB[k]['promotion_state'] for k in ('Syn_M_AC', 'Syn_E_AC_Syn_AC_E1', 'Syn_CM_AC_Syn_AC_E1', 'Syn_E_AC_Syn_AC_E2', 'Syn_E_AG_Syn_AG_E3')] == ['OBSERVATION_ONLY', 'PROMOTED', 'PROMOTED', 'NOT_PROMOTED', 'NOT_PROMOTED']
      and CLAB.get('Syn_A2', {}).get('evidence_label') == 'compound_module' and CLAB.get('Syn_A2', {}).get('evidence_label_promoted', '').startswith('not_promoted (compound_module: check FE1_module_test FAILED_VALIDATION')
      and CLAB.get('Syn_A1', {}).get('evidence_label_promoted') == 'monomer_satellite',
      (p.stderr[-300:] if p.returncode else '') + fails(out) + f' | promoted {sorted((r["object_id"], r["axis"]) for r in PRO)}')
LABDIR = A + '/satlib_labels'
def tree(name, **kw):
    t = build(f'{TMP}/NEG-{name}', **kw); shutil.copytree(LABDIR, t + '/satlib_labels'); return t
prov = dict(genome=G, object_type='E_family', object_id='Syn_AC_E1', library_id='Syn_E_AC_Syn_AC_E1', motif='AC', axis='module_periodicity', evidence_status='SUPPORTED_PROVISIONAL', method='E_MODPER_v1', method_key='',
            method_validation=FV, source_table='E_measures_family.tsv', source_status_column='module_periodicity_status')
# ------------------------------------------------------------------ P8b / P8c a provisional row in the promoted table
rc, out = gate(tree('provisional_row_copied', promoted=PRO + [prov]))
check('P8b NEG- a SUPPORTED_PROVISIONAL row copied into E_promoted.tsv: gate FAILS on the row', rc == 1 and 'gpromote_rows_Syn' in fails(out) and 'status SUPPORTED_PROVISIONAL' in out, fails(out))
rc, out = gate(tree('provisional_row_relabelled', promoted=PRO + [dict(prov, evidence_status='SUPPORTED', method_validation=V)]))
check('P8c NEG- the same row relabelled SUPPORTED / VALIDATED: gate still FAILS (method recomputed FAILED_VALIDATION on NEG-scattered 3/10; source row is SUPPORTED_PROVISIONAL; stored validation differs)',
      rc == 1 and {'gpromote_rows_Syn', 'gpromote_stored_validation_Syn'} <= set(fails(out).split()) and 'E_MODPER_v1 FAILED_VALIDATION' in out and 'module_periodicity_status = SUPPORTED_PROVISIONAL' in out, fails(out))
# ------------------------------------------------------------------ P8d a control cell of a cited method fails
rc, out = gate(tree('erec_control_fails', pos_ac=40))
check('P8d1 NEG- the POS- control of motif AC drops to 40/60 while promoted rows cite E_REC_v1[AC] (tables otherwise unchanged): gate FAILS (rows, stored validation, library)',
      rc == 1 and {'gpromote_rows_Syn', 'gpromote_stored_validation_Syn', 'gpromote_library_Syn'} <= set(fails(out).split()), fails(out))
rc, out = gate(tree('modrec_control_fails', modc=modrec_controls(neg_modrec_yes=2)))
check('P8d2 NEG- NEG-scattered arrays called by E_MODREC_v1 in 2 of 10 (one NEG- category alone above 0.05): gate FAILS for the module-recurrence rows', rc == 1 and 'gpromote_rows_Syn' in fails(out) and 'E_MODREC_v1 FAILED_VALIDATION' in out, fails(out))
# ------------------------------------------------------------------ P8e FE1 lane
fe1 = dict(genome=G, object_type='class', object_id=CID(CLS[1]), library_id='', motif='AC', axis='module_support', evidence_status='SUPPORTED', method='FE1_module_test', method_key='', method_validation=V,
           source_table='evidence_classes.tsv', source_status_column='module_support_status')
allsup = [dict(r, module_support_status='SUPPORTED') if r['array_id'] == 'Syn_A2' else r for r in CLS]
XT = TMP + '/extra_FE1.tsv'; LC.wr(XT, EMS.PROMO_COLS, [fe1])
rc, out = gate(tree('fe1_promoted'), ['--promoted', XT])
rc2, out2 = gate(tree('fe1_promoted_all_flags_set', classes=allsup), ['--promoted', XT])
rc3, out3 = gate(tree('fe1_cells_from_6_units', classes=allsup, cells=fork_cells(fe1_from6_only=True)), ['--promoted', XT])
check('P8e FE1 lane: a class promoted on the module test FAILS; with EVERY stored flag set to SUPPORTED / VALIDATED it still FAILS (cells of tracts 4-5 units: 10/13, 15/21, 10/16); it passes only when the control cells '
      'themselves pass (fixture with cells of tracts >= 6 units only: the gate is keyed to the cells, the range is the author\'s decision)',
      rc == 1 and 'gpromote_rows_Syn' in fails(out) and rc2 == 1 and {'gpromote_rows_Syn', 'gpromote_fork_status_Syn', 'gpromote_stored_validation_Syn'} <= set(fails(out2).split()) and 'FE1_module_test FAILED_VALIDATION' in out2
      and 'gpromote_rows_Syn' not in fails(out3) and 'gpromote_fork_status_Syn' not in fails(out3), f'{fails(out)} || {fails(out2)} || cells >= 6 units: {fails(out3) or "no FAIL on rows / fork status"}')
# ------------------------------------------------------------------ P8f FE2 rescue lane
fe2 = dict(fe1, object_id=CID(CLS[2]), axis='compound_rescue', method='FE2_rescue_lane', source_status_column='compound_rescue_status')
XT2 = TMP + '/extra_FE2.tsv'; LC.wr(XT2, EMS.PROMO_COLS, [fe2]); resc_sup = [dict(r, compound_rescue_status='SUPPORTED') if r['array_id'] == 'Syn_A3' else r for r in CLS]
rc, out = gate(tree('fe2_promoted', classes=resc_sup), ['--promoted', XT2])
rc2, out2 = gate(tree('fe2_promoted_cells_pass', classes=resc_sup, cells=fork_cells(fe2_pass=True)), ['--promoted', XT2])
check('P8f FE2 rescue lane: a rescue-lane class in a promoted table FAILS (check FAILED_VALIDATION: POS- 0/100), and still FAILS with passing FE2 cells (a class of the rescue lane is never promoted)',
      rc == 1 and {'gpromote_rows_Syn', 'gpromote_fork_status_Syn'} <= set(fails(out).split()) and rc2 == 1 and 'gpromote_rows_Syn' in fails(out2) and 'rescue lane (never promoted)' in out2, f'{fails(out)} || {fails(out2)}')
# ------------------------------------------------------------------ P8g catalogue label
t = tree('label_promoted'); pcl = f'{t}/satlib_labels/{G}/class_labels.tsv'; rows = rd(pcl)
for r in rows:
    if r['array_id'] == 'Syn_A2': r['evidence_label_promoted'] = 'compound_module'
LC.wr(pcl, list(rows[0]), rows); rc, out = gate(t)
check('P8g NEG- catalogue label compound_module written as promoted while FE1_module_test fails: gate FAILS on the labels', rc == 1 and fails(out).split() == ['gpromote_labels_Syn'], fails(out))
# ------------------------------------------------------------------ P8h library of record
L0 = library(FAM)
rc, out = gate(tree('library_unresolved_promoted', lib=[dict(r, promotion_state='PROMOTED') if r['library_id'] == 'Syn_E_AC_Syn_AC_E2' else r for r in L0]))
rc2, out2 = gate(tree('library_junction_entry', lib=L0 + [dict(library_id='Syn_JC_abc123', entry_type='junction_candidate', genome=G, motif='AC', scan_name='', promotion_state='PROMOTED')]))
rc3, out3 = gate(tree('library_status_unbacked', lib=[dict(r, module_periodicity_status='SUPPORTED') if r['library_id'] == 'Syn_CM_AC_Syn_AC_E1' else r for r in L0]))
check('P8h NEG- E library: an UNRESOLVED element marked PROMOTED; a junction-candidate entry; a status cell SUPPORTED that the measure table and the controls do not back: each FAILS on the library',
      (rc, rc2, rc3) == (1, 1, 1) and all(fails(o).split() == ['gpromote_library_Syn'] for o in (out, out2, out3)), f'{fails(out)} || {fails(out2)} || {fails(out3)}')
# ------------------------------------------------------------------ P8i 7-9 bp motif
F8 = FAM + [fam('Syn_AACCGGTT_E1', 'AACCGGTT', 'SUPPORTED', V, 'SUPPORTED', 'NOT_TESTED')]
def ext_tree(name, cells, lib_ext):
    t = build(f'{TMP}/EXT-{name}', FAM_=F8, lib=library(F8, lib_ext), promoted=EMS.promoted_rows(F8, BLK, {G: lib_ext})); shutil.copytree(LABDIR, t + '/satlib_labels')
    ctl = rd(f'{t}/epath/compounds/{G}_controls.tsv') + [dict(motif='AACCGGTT', POS_young_recovered_of_60=58, NEG_shuffled_above_chance=0, NEG_shuffled_clusters=3)]
    LC.wr(f'{t}/epath/compounds/{G}_controls.tsv', list(ctl[0]), ctl)
    if cells is not None: LC.wr(f'{t}/epath/compounds/ext79_validation.tsv', LC.CELL_COLS, cells)
    return t
okc = LC.cell_rows('E_EXT79_v1', '8', G, [('POS', 'motif 8 bp | tract 4 units', 19, 20), ('POS', 'motif 8 bp | tract 10 units', 20, 20), ('NEG', 'NEG-random', 0, 40), ('NEG', 'NEG-3bp-read-as-9', 0, 40)])
badc = LC.cell_rows('E_EXT79_v1', '8', G, [('POS', 'motif 8 bp | tract 4 units', 12, 20), ('POS', 'motif 8 bp | tract 10 units', 20, 20), ('NEG', 'NEG-random', 0, 40)])
lib_none = library(F8, {}); st_none = {r['library_id']: r['promotion_state'] for r in lib_none}
rc0, out0 = gate(ext_tree('not_validated_writer', None, {}))                                   # the writer does not promote it: clean
forced = [dict(r, promotion_state='PROMOTED') if 'AACCGGTT' in r['library_id'] and r['entry_type'] == 'E_element' else r for r in lib_none]
t1 = ext_tree('forced_without_cells', None, {}); LC.wr(f'{t1}/epath/library/E_library.tsv', LIBC, forced); rc1, out1 = gate(t1)
rc2, out2 = gate(ext_tree('validated', okc, {'8': V}))
t3 = ext_tree('cell_fails', badc, {'8': V}); rc3, out3 = gate(t3)                               # tables written as if validated, the cells say otherwise
check('P8i 7-9 bp: without extension cells the writer leaves the 8-bp element NOT_PROMOTED and the gate passes; the same element forced to PROMOTED FAILS; with E_EXT79_v1[8] cells that validate it is PROMOTED and passes; '
      'with a failing POS- cell (12/20) under tables written as validated the gate FAILS',
      rc0 == 0 and st_none['Syn_E_AACCGGTT_Syn_AACCGGTT_E1'] == 'NOT_PROMOTED' and rc1 == 1 and 'gpromote_library_Syn' in fails(out1) and rc2 == 0 and rc3 == 1 and {'gpromote_rows_Syn', 'gpromote_library_Syn'} <= set(fails(out3).split()),
      f'writer: {fails(out0) or "pass"} || forced: {fails(out1)} || validated: {fails(out2) or "pass"} || failing cell: {fails(out3)}')
# ------------------------------------------------------------------ P8j calibrated catalogue
CATC = ['genome', 'motif', 'block', 'class', 'order_status', 'variant_position_status', 'stability_status', 'guided_status', 'promoted_class']
def cat_tree(name, pc):
    t = tree(name); LC.wr(f'{t}/epath/compounds/catalogue/catalogue_all.tsv', CATC, [dict(genome=G, motif='AC', block='0', **{'class': 'CONFIRMED'}, order_status='SUPPORTED_PROVISIONAL', variant_position_status='SUPPORTED_PROVISIONAL',
                                                                                         stability_status='SUPPORTED_PROVISIONAL', guided_status='SUPPORTED_PROVISIONAL', promoted_class=pc)]); return t
rc, out = gate(cat_tree('catalogue_promoted', 'CONFIRMED')); rc2, out2 = gate(cat_tree('catalogue_not_promoted', 'NOT_PROMOTED'))
check('P8j catalogue: a block of class CONFIRMED (rule in force) whose axes are SUPPORTED_PROVISIONAL: promoted_class CONFIRMED FAILS, NOT_PROMOTED passes (the class column itself is untouched)',
      rc == 1 and 'gpromote_catalogue_Syn' in fails(out).split() and rc2 == 0, f'{fails(out)} || {fails(out2) or "pass"}')      # round F1d: a promoted block without a tests table also fails gpromote_catalogue_tail
# ------------------------------------------------------------------ P8k nothing promoted
FN = [dict(f, e_recurrence_status='UNRESOLVED', module_recurrence_status='UNRESOLVED', module_periodicity_status='NOT_TESTED') for f in FAM]
BN = [dict(b, module_recurrence_status='UNRESOLVED', module_periodicity_status='NOT_TESTED') for b in BLK]
t = tree('nothing_promoted', FAM_=FN, BLK_=BN); rc, out = gate(t)
check('P8k nothing promoted (empty E_promoted.tsv, no PROMOTED library row): gate PASSES', rc == 0 and not rd(t + '/epath/library/E_promoted.tsv') and 'PROMOTED' not in {r['promotion_state'] for r in rd(t + '/epath/library/E_library.tsv')}, fails(out))
# ------------------------------------------------------------------ P8l round F1c, bypass 1: the grid table is absent (e_measures --grid-reps 0)
import evidence_status as ES
vm, vp = EMS.validations_in_force(V, FV, None)                                  # the WRITER's rule without a grid: sequence-level cells VALIDATED / FAILED as in the fixture
st = ES.status(True, True, vm, None)                                            # what the writer gives a unit that passes the test under that validation
FG = [dict(f, method_validation_module_recurrence=vm, module_recurrence_status=st if f['element'] == 'Syn_AC_E1' else f['module_recurrence_status'], module_periodicity_status='SUPPORTED_PROVISIONAL' if f['element'] == 'Syn_AC_E1' else 'NOT_TESTED') for f in FAM]
BG = [dict(b, method_validation_module_recurrence=vm, module_recurrence_status=st if b['element'] == 'Syn_AC_E1' else b['module_recurrence_status']) for b in BLK]
LG = library(FG); stg = {r['library_id']: r['promotion_state'] for r in LG}
t = tree('grid_absent_writer', FAM_=FG, BLK_=BG, grid=None); rc, out = gate(t); prg = rd(t + '/epath/library/E_promoted.tsv')
t1 = tree('grid_absent_module_forced', FAM_=FG, BLK_=BG, grid=None, lib=[dict(r, promotion_state='PROMOTED') if r['library_id'] == 'Syn_CM_AC_Syn_AC_E1' else r for r in LG]); rc1, out1 = gate(t1)
rc2, out2 = gate(tree('grid_absent_tables_as_validated', grid=None))            # the tables of the clean set (stored VALIDATED, module promoted), only the grid table removed: the state the review reproduced
rc3, out3 = gate(tree('grid_cell_fails', grid=grid_cells(mrec_neg=4)))          # the grid is there and one NEG- category of module recurrence fails (4 of 40)
t4 = tree('grid_other_method_only', grid=[r for r in grid_cells() if r['method'] == 'E_MODPER_v1']); rc4, out4 = gate(t4)   # a grid table without cells of E_MODREC_v1 is no grid for it
check('P8l NEG- grid table absent (e_measures --grid-reps 0): the writer rule gives E_MODREC_v1 PROVISIONAL (unit SUPPORTED_PROVISIONAL), the module is NOT promoted (E element still PROMOTED on E_REC_v1 alone), E_promoted.tsv holds no '
      'module row and the gate PASSES; the module forced to PROMOTED FAILS on the library; tables written as VALIDATED / promoted with the grid table removed FAIL (rows, stored validation, library); a failing NEG- grid cell (4/20) FAILS; '
      'a grid table without cells of E_MODREC_v1 counts as absent for it',
      (vm, vp, st) == (PV, FV, 'SUPPORTED_PROVISIONAL') and stg['Syn_CM_AC_Syn_AC_E1'] == 'NOT_PROMOTED' and stg['Syn_E_AC_Syn_AC_E1'] == 'PROMOTED' and {r['axis'] for r in prg} == {'e_recurrence'} and rc == 0 and 'E_MODREC_v1: PROVISIONAL' in out
      and rc1 == 1 and fails(out1).split() == ['gpromote_library_Syn']
      and rc2 == 1 and {'gpromote_rows_Syn', 'gpromote_stored_validation_Syn', 'gpromote_library_Syn'} <= set(fails(out2).split()) and 'E_MODREC_v1 PROVISIONAL' in out2
      and rc3 == 1 and 'E_MODREC_v1 FAILED_VALIDATION' in out3 and rc4 == 1 and 'E_MODREC_v1 PROVISIONAL' in out4,
      f'writer {vm}/{vp}/{st}; library {stg.get("Syn_CM_AC_Syn_AC_E1")}; gate: {fails(out) or "pass"} || forced: {fails(out1)} || as validated: {fails(out2)} || failing cell: {fails(out3)} || other method only: {fails(out4)}')
# ------------------------------------------------------------------ P8m round F1c, bypass 2: stability_status / guided_status trusted as stored (the verifier's reproduction)
AXC = ['calibration_genome', 'axis', 'kind', 'cell', 'called', 'n', 'called_empirical_only']
TSTC = ['genome', 'motif', 'block', 'P_joint_order', 'P_joint_order_how', 'P_joint_order_empirical', 'P_joint_variant_order', 'P_joint_variant_order_how', 'P_joint_variant_order_empirical']
def axis_cells(axes, emp='same'):
    R = []
    for axis in axes:
        R += [dict(calibration_genome=G, axis=axis, kind='POS', cell=f'module copies {n}', called=10, n=10) for n in (3, 4, 6)] + [dict(calibration_genome=G, axis=axis, kind='NEG', cell='NEG-shuffled', called=0, n=100)]
    return [dict(r, called_empirical_only=r['called'] if emp == 'same' else emp) for r in R]      # round F1d: the cells counted on empirical P alone ('' = column blank)
NEGC = ['genome', 'motif', 'replicate', 'block', 'P_joint_order', 'P_joint_variant', 'P_joint_order_empirical', 'P_joint_variant_empirical']
def neg_table(emp6=0.021):
    """100 NEG- tests of the calibration: 5 at P 0.01, one at 0.021, the rest 0.5 -> cut of record 0.02 (largest P with <= 5 % of the NEG- tests positive);
    emp6 = the EMPIRICAL P of the sixth test: 0.021 -> empirical-only cut 0.02 too; 0.017 -> empirical-only cut 0.015"""
    P = [0.01] * 5 + [0.021] + [0.5] * 94; E = [0.01] * 5 + [emp6] + [0.5] * 94
    return [dict(genome=G, motif='AC', replicate=0, block=i, P_joint_order=a, P_joint_variant=a, P_joint_order_empirical=b, P_joint_variant_empirical=a) for i, (a, b) in enumerate(zip(P, E))]
def cat_tree2(name, axes, pc='CONFIRMED', st='SUPPORTED', sg='SUPPORTED', so='SUPPORTED', emp='same', test=(0.002, 'empirical', 0.002), tail='no', tests=True, neg='default'):
    """test = (P of record, kind, empirical P) of the order test of the block; the calibrated cut of record is 0.02 for both axes (recomputed by the gate from the NEG- table)"""
    t = tree(name); LC.wr(f'{t}/epath/compounds/calibration/axis_validation.tsv', AXC, axis_cells(axes, emp))
    if neg is not None:
        LC.wr(f'{t}/epath/compounds/calibration/neg_tests_{G}.tsv', NEGC, neg_table() if neg == 'default' else neg)
        LC.wr(f'{t}/epath/compounds/calibration/neg_files_used.tsv', ['genome', 'file', 'decision'], [dict(genome=G, file=f'neg_tests_{G}.tsv', decision='pooled')])
    LC.wr(f'{t}/epath/compounds/calibration/calibration.tsv', ['genome', 'test', 'calibrated_cut_rawP'], [dict(genome=G, test=x, calibrated_cut_rawP='0.02000') for x in ('order', 'variant')])
    if tests: LC.wr(f'{t}/epath/compounds/{G}_tests.tsv', TSTC, [dict(genome=G, motif='AC', block='0', P_joint_order=test[0], P_joint_order_how=test[1], P_joint_order_empirical=test[2], P_joint_variant_order=0.004, P_joint_variant_order_how='empirical', P_joint_variant_order_empirical=0.004)])
    LC.wr(f'{t}/epath/compounds/catalogue/catalogue_all.tsv', CATC + ['tail_P_decides'], [dict(genome=G, motif='AC', block='0', **{'class': 'CONFIRMED'}, order_status=so, variant_position_status='SUPPORTED', stability_status=st, guided_status=sg, promoted_class=pc, tail_P_decides=tail)]); return t
rc, out = gate(cat_tree2('reliability_set_by_hand', ('order', 'variant_position')))                                                   # the reproduction: exit 0 before round F1c
rc1, out1 = gate(cat_tree2('reliability_as_the_writer', ('order', 'variant_position'), pc='NOT_PROMOTED', st='SUPPORTED_PROVISIONAL', sg='SUPPORTED_PROVISIONAL'))   # what c4_catalogue.py writes
rc2, out2 = gate(cat_tree2('reliability_word_without_promotion', ('order', 'variant_position'), pc='NOT_PROMOTED'))                    # the word SUPPORTED alone, nothing promoted: still not backed
rc3, out3 = gate(cat_tree2('reliability_with_control_cells', ('order', 'variant_position', 'stability', 'guided')))                    # the gate is keyed to control cells, not to the axis name
check('P8m NEG- catalogue reliability axes (verifier reproduction): promoted_class CONFIRMED with stability_status / guided_status set to SUPPORTED by hand and passing order / variant cells FAILS (no control table validates the two axes: '
      'PROVISIONAL, reason printed); the state the writer makes (SUPPORTED_PROVISIONAL, NOT_PROMOTED) PASSES; SUPPORTED written without promotion FAILS (status cell without a validated control); it passes only when control cells of '
      'the two axes exist and validate (fixture cells: shows what the gate is keyed to, not that such a control exists)',
      rc == 1 and fails(out).split() == ['gpromote_catalogue_Syn'] and 'stability: PROVISIONAL' in out and 'guided: PROVISIONAL' in out and rc1 == 0 and rc2 == 1 and fails(out2).split() == ['gpromote_catalogue_Syn'] and rc3 == 0,
      f'by hand: {fails(out)} || writer: {fails(out1) or "pass"} || word only: {fails(out2)} || with cells: {fails(out3) or "pass"}')
# ------------------------------------------------------------------ P8n round F1c, readers: what the downstream tables carry as promoted is checked against the gated sources
MODC2 = ['genome', 'module_id', 'motif', 'block', 'E_scan_name', 'status_calibrated_block', 'status_calibrated_block_promoted']
FEAT = ['genome', 'layer', 'feature_id', 'library_id', 'evidence_label', 'evidence_label_promoted', 'promotion_state']
def reader_tree(name, mod_prom='NOT_PROMOTED', lib_prom='NOT_PROMOTED', seg_plab='not_promoted (compound_module: check FE1_module_test FAILED_VALIDATION)', e2_state='NOT_PROMOTED', blk_state='NOT_PROMOTED', feat=True):
    t = tree(name, lib=[dict(r, status_calibrated_promoted=lib_prom if r['library_id'] == 'Syn_E_AC_Syn_AC_E1' else 'NOT_PROMOTED') for r in L0])
    LC.wr(f'{t}/epath/library/E_modules_tested.tsv', MODC2, [dict(genome=G, module_id='Syn_E_AC_Syn_AC_E1|b0', motif='AC', block='0', E_scan_name='Syn_AC_E1', status_calibrated_block='CONFIRMED', status_calibrated_block_promoted=mod_prom)])
    if feat: LC.wr(f'{t}/rejoin/feature_layers_{G}.tsv', FEAT, [
        dict(genome=G, layer='class_segment', feature_id='Syn_EVS0000002', library_id='SynSat02', evidence_label='compound_module', evidence_label_promoted=seg_plab),
        dict(genome=G, layer='class_segment', feature_id='Syn_EVS0000001', library_id='SynSat01', evidence_label='monomer_satellite', evidence_label_promoted='monomer_satellite'),
        dict(genome=G, layer='E_element', feature_id='Syn_AC_E1|c1:10', library_id='Syn_E_AC_Syn_AC_E1', promotion_state='PROMOTED'),
        dict(genome=G, layer='E_element', feature_id='Syn_AC_E2|c1:90', library_id='Syn_E_AC_Syn_AC_E2', promotion_state=e2_state),
        dict(genome=G, layer='compound_block', feature_id='Syn_AC_b0', library_id='Syn_E_AC_Syn_AC_E1', promotion_state=blk_state)])
    return t
R6 = [gate(reader_tree('readers_as_written')), gate(reader_tree('readers_module_confirmed', mod_prom='CONFIRMED')), gate(reader_tree('readers_library_confirmed', lib_prom='CONFIRMED')),
      gate(reader_tree('readers_segment_label_promoted', seg_plab='compound_module')), gate(reader_tree('readers_element_promoted', e2_state='PROMOTED')), gate(reader_tree('readers_block_confirmed', blk_state='CONFIRMED'))]
t = reader_tree('readers_old_rejoin'); LC.wr(f'{t}/rejoin/feature_layers_{G}.tsv', FEAT[:5], [dict(genome=G, layer='class_segment', feature_id='x', library_id='', evidence_label='compound_module')]); rc7, out7 = gate(t)
check('P8n readers (round F1c): tables as the readers write them PASS (observed label compound_module kept, promoted label not_promoted; E1 PROMOTED as in the library); NEG- a tested module or a library row saying CONFIRMED in its '
      'promoted catalogue column without a catalogue block that passes: FAILS; NEG- rejoin: a class segment carrying compound_module as PROMOTED label while FE1 fails, an E copy PROMOTED whose library entry is not, a block CONFIRMED '
      'outside the catalogue: each FAILS on the rejoin readers; a feature table without the promoted columns FAILS',
      R6[0][0] == 0 and [fails(o).split() for _, o in R6[1:]] == [['gpromote_readers_library_Syn']] * 2 + [['gpromote_readers_rejoin_Syn']] * 3 and all(rc_ == 1 for rc_, _ in R6[1:]) and rc7 == 1 and 'gpromote_readers_rejoin_Syn' in fails(out7),
      ' || '.join(fails(o) or 'pass' for _, o in R6) + ' || old rejoin: ' + fails(out7))
# ------------------------------------------------------------------ P8o round F1d: a call that only the fitted tail P passes is capped and never promoted
ALL4 = ('order', 'variant_position', 'stability', 'guided'); TK = 'exp_tail(n_exc=50)'
pe1, d1 = LC.tail_decides(True, TK, 0.002, 0.02); s1, w1 = LC.cap_tail('SUPPORTED', d1)                  # POS-: read from the tail (P 0.0004), the empirical P 0.002 alone passes the cut 0.02
pe2, d2 = LC.tail_decides(True, TK, 0.022, 0.02); s2, w2 = LC.cap_tail('SUPPORTED', d2)                  # passes only through the tail: P 0.015 <= 0.02 < empirical 0.022
s3, w3 = LC.cap_tail('SUPPORTED', 'no', FV); pe4, d4 = LC.tail_decides(True, '', '', 0.02)                 # axis validated only through tail P; no kind / empirical P at all
rc, out = gate(cat_tree2('tail_empirical_alone_passes', ALL4, test=(0.0004, TK, 0.002)))                                                             # stays SUPPORTED and promoted
rc1, out1 = gate(cat_tree2('tail_only_as_the_writer', ALL4, pc='NOT_PROMOTED', so=s2, test=(0.015, TK, 0.022), tail='order'))                         # what the writer makes of it
rc2, out2 = gate(cat_tree2('tail_only_forced_promoted', ALL4, test=(0.015, TK, 0.022), tail='no'))                                                    # forced: SUPPORTED, PROMOTED, column says no
rc3, out3 = gate(cat_tree2('tail_only_status_supported', ALL4, pc='NOT_PROMOTED', test=(0.015, TK, 0.022), tail='order'))                             # not promoted, but the axis still says SUPPORTED
rc4, out4 = gate(cat_tree2('tail_cells_fail_on_empirical', ALL4, emp=0, test=(0.0004, TK, 0.002)))                                                    # the axis validates only through tail P (0 POS- called on empirical P)
rc5, out5 = gate(cat_tree2('tail_no_tests_table', ALL4, tests=False))                                                                                 # nothing to recompute from
rc6, out6 = gate(cat_tree2('tail_cells_without_empirical_counts', ALL4, emp=''))
check('P8o tail P (round F1d): POS- a call read from the tail whose EMPIRICAL P alone passes stays SUPPORTED and promoted (gate passes); a call that passes only through the tail P is capped by the writer rule '
      '(SUPPORTED_PROVISIONAL, NOT_PROMOTED: gate passes); the same block forced to SUPPORTED + PROMOTED with tail_P_decides = no FAILS (recomputed from the tests table); SUPPORTED without promotion FAILS; an axis whose cells '
      'validate only through tail P, a missing tests table, cells without empirical-only counts: each FAILS',
      (pe1, d1, s1) == ('yes', 'no', 'SUPPORTED') and (pe2, d2, s2) == ('no', 'yes', 'SUPPORTED_PROVISIONAL') and 'only through the fitted tail P' in w2 and s3 == 'SUPPORTED_PROVISIONAL' and d4 == 'unknown' and LC.cap_tail('SUPPORTED', d4)[0] == 'SUPPORTED_PROVISIONAL'
      and rc == 0 and rc1 == 0 and rc2 == 1 and 'gpromote_catalogue_tail_Syn' in fails(out2) and 'tail P decides (yes' in out2 and rc3 == 1 and 'gpromote_catalogue_tail_Syn' in fails(out3)
      and rc4 == 1 and 'gpromote_catalogue_Syn' in fails(out4) and 'on empirical P alone' in out4 and rc5 == 1 and 'gpromote_catalogue_tail_Syn' in fails(out5) and rc6 == 1 and 'gpromote_catalogue_Syn' in fails(out6),
      f'writer rule {(pe1, d1, s1)} / {(pe2, d2, s2)}; gate: {fails(out) or "pass"} || writer: {fails(out1) or "pass"} || forced: {fails(out2)} || status only: {fails(out3)} || cells: {fails(out4)} || no tests: {fails(out5)} || no counts: {fails(out6)}')
# ------------------------------------------------------------------ P8p round F1e: the four defeats of review round 2 (D1-D4, verifier scripts defeat_gpromote.py / defeat_d4.py) and the library label
rc, out = gate(cat_tree2('D1_kind_relabelled_empirical', ALL4, test=(0.015, 'empirical', 0.022), tail='no'))                              # D1: forced tail-only block, kind relabelled empirical, P 0.015 != empirical 0.022
rc1, out1 = gate(cat_tree2('D4_empirical_between_the_cuts', ALL4, test=(0.015, TK, 0.018), tail='no', neg=neg_table(0.017)))               # D4: cut of record 0.02, empirical-only cut 0.015, empirical P 0.018 between them
rc1b, out1b = gate(cat_tree2('D4_control_same_cuts', ALL4, test=(0.015, TK, 0.018), tail='no'))                                           # the same P with both cuts at 0.02: the empirical P alone passes -> the gate passes (keyed to the cut)
rc1c, out1c = gate(cat_tree2('D4_no_neg_table', ALL4, test=(0.015, TK, 0.018), tail='no', neg=None))                                      # no NEG- table: the empirical-only cut cannot be recomputed
t = tree('D4_stored_cut_changed'); t = cat_tree2('D4_stored_cut_changed2', ALL4); LC.wr(f'{t}/epath/compounds/calibration/calibration.tsv', ['genome', 'test', 'calibrated_cut_rawP'], [dict(genome=G, test=x, calibrated_cut_rawP='0.05000') for x in ('order', 'variant')]); rc1d, out1d = gate(t)
keyed = [dict(r, method_key='motif_2bp', called=(1 if r['kind'] == 'POS' else 15 if r['kind'] == 'NEG' else r['called'])) if r['method'] == 'E_MODREC_v1' else r for r in grid_cells()]
rc2, out2 = gate(tree('D2_grid_rows_keyed_and_failing', grid=keyed))                                                                       # D2: every E_MODREC_v1 grid row under method_key motif_2bp and failing
rc2b, out2b = gate(tree('D2_grid_rows_keyed_extra', grid=grid_cells() + [dict(r, method_key='motif_2bp', called=15) for r in grid_cells() if r['method'] == 'E_MODREC_v1' and r['kind'] == 'NEG'][:1]))   # key '' complete and passing, one failing row under another key
tiny = [r for m in ('E_MODPER_v1', 'E_MODREC_v1') for r in LC.cell_rows(m, '', 'synthetic', [('POS', 'motif 2 bp | tract 16 units (32 bp) | copies 10 | jitter +-0 | loss 0.0', 1, 1), ('NEG', 'NEG-uniform | motif 2 bp | tract 16 units (32 bp) | copies 10', 0, 1)])]
rc3, out3 = gate(tree('D3_grid_of_one_array', grid=tiny))                                                                                 # D3: 1 POS- array + 1 NEG- array per method
rc3b, out3b = gate(tree('D3_grid_19_arrays', grid=[dict(r, n=19, called=(19 if r['kind'] == 'POS' else r['called'] if r['kind'] == 'REPORTED' else 0)) for r in grid_cells()]))   # the whole design with 19 arrays per cell (--grid-reps 19)
rc3c, out3c = gate(tree('D3_one_cell_relabelled', grid=[dict(r, kind='REPORTED') if i == next(j for j, x in enumerate(grid_cells()) if x['method'] == 'E_MODREC_v1' and x['kind'] == 'POS') else r for i, r in enumerate(grid_cells())]))   # one POS- cell of the design filed as REPORTED
wq = (EMS.grid_design_ok('quick', 20)[0], EMS.grid_design_ok('sampled', 1)[0], EMS.grid_design_ok('sampled', 20)[0], EMS.grid_design_ok('full', 40)[0])
wv = (EMS.validations_in_force(V, V, {('E_MODREC_v1', ''): V, ('E_MODPER_v1', ''): V}, False), EMS.validations_in_force(V, V, {('E_MODREC_v1', ''): V, ('E_MODREC_v1', 'motif_2bp'): FV, ('E_MODPER_v1', ''): V}))
check('P8p NEG- review round 2 (round F1e). D1 forced tail-only block with the kind relabelled empirical while P 0.015 differs from the empirical P 0.022: FAILS; D4 empirical P 0.018 between the empirical-only cut 0.015 and the cut of record '
      '0.02, forced: FAILS (passes only when both cuts are 0.02; no NEG- table = FAILS; a stored cut that differs from the recomputed one = FAILS); D2 failing E_MODREC_v1 grid rows under another method_key: FAILS, also when key \'\' is complete '
      'and passing; D3 a grid of 1 + 1 array, the whole design with 19 arrays per cell, one POS- cell filed as REPORTED: each leaves E_MODREC_v1 PROVISIONAL and FAILS the promoted module; writer: --grid-quick and --grid-reps 1 are not '
      'validating designs, a failing key blocks the method',
      rc == 1 and 'gpromote_catalogue_tail_Syn' in fails(out) and 'differs from the empirical P' in out and rc1 == 1 and 'gpromote_catalogue_tail_Syn' in fails(out1) and 'give different calls' in out1 and rc1b == 0
      and rc1c == 1 and 'gpromote_catalogue_tail_Syn' in fails(out1c) and rc1d == 1 and 'gpromote_catalogue_tail_Syn' in fails(out1d)
      and rc2 == 1 and 'gpromote_rows_Syn' in fails(out2) and 'E_MODREC_v1 FAILED_VALIDATION' in out2 and rc2b == 1 and 'E_MODREC_v1 FAILED_VALIDATION' in out2b
      and all(r_ == 1 and 'E_MODREC_v1 PROVISIONAL' in o_ and 'not the default grid design' in o_ for r_, o_ in ((rc3, out3), (rc3b, out3b), (rc3c, out3c)))
      and wq == (False, False, True, True) and wv == ((PV, PV), (FV, V)),
      f'D1 {fails(out)} || D4 {fails(out1)} / same cuts {fails(out1b) or "pass"} / no NEG- {fails(out1c)} / stored cut {fails(out1d)} || D2 {fails(out2)} / {fails(out2b)} || D3 {fails(out3)} / {fails(out3b)} / {fails(out3c)} || writer {wq} {wv}')
# library label and FASTA header (e_library.py L256 / L277: the label compound_module and the FASTA entry rest on the raw module_support result)
FAL = ['>Syn_M_AC primitive_motif period=2 scan_state=scanned', 'AC', '>Syn_CM_AC_Syn_AC_E1 compound_module motif=AC test=module_support_in_1_of_1_tested_blocks', 'ACACGGTTAC', '>Syn_CM_AC_Syn_AC_E2 compound_module motif=AC test=no_module_support', 'ACACTTAC']
def fa_tree(name, lib_, edit=None, fa=True):
    t = tree(name, lib=lib_)
    if fa:
        open(f'{t}/epath/library/E_library.fa', 'w', encoding='utf-8', newline='\n').write('\n'.join(FAL) + '\n'); nfa = EMS.fasta_promotion(f'{t}/epath/library/E_library.fa', lib_); EMS.fasta_promotion(f'{t}/epath/library/E_library.fa', lib_)   # twice: tokens are replaced, not stacked
        if edit: x = open(f'{t}/epath/library/E_library.fa', encoding='utf-8').read(); open(f'{t}/epath/library/E_library.fa', 'w', encoding='utf-8', newline='\n').write(edit(x))
    return t
t0 = fa_tree('library_label_as_written', L0); rc, out = gate(t0); H = [l for l in open(t0 + '/epath/library/E_library.fa', encoding='utf-8') if l.startswith('>')]; LB = {r['library_id']: r for r in L0}
rc1, out1 = gate(fa_tree('library_label_forced', [dict(r, evidence_label_promoted='compound_module') if r['library_id'] == 'Syn_CM_AC_Syn_AC_E1' else r for r in L0], fa=False))
rc2, out2 = gate(fa_tree('library_fasta_header_changed', L0, edit=lambda x: x.replace('promotion_state=NOT_PROMOTED', 'promotion_state=PROMOTED', 1)))
rc3, out3 = gate(tree('library_without_promoted_label', lib=[{k: v for k, v in r.items() if k != 'evidence_label_promoted'} for r in L0]) if False else fa_tree('library_fasta_token_removed', L0, edit=lambda x: x.replace(' evidence_label_promoted=motif_tract', '', 1)))
check('P8q library label (round F1e): the module entry of E1 keeps its OBSERVED label compound_module (regular-spacing result of a method that fails its cells) and carries evidence_label_promoted = not_promoted (...), in the table and in '
      'the FASTA header (tokens promotion_state=, evidence_label_promoted=, written once); the gate PASSES; the promoted label forced to compound_module FAILS; a FASTA header that says PROMOTED for an entry the table does not promote, or '
      'that lost its token, FAILS',
      rc == 0 and LB['Syn_CM_AC_Syn_AC_E1']['evidence_label'] == 'compound_module' and LB['Syn_CM_AC_Syn_AC_E1']['evidence_label_promoted'].startswith('not_promoted (compound_module') and LB['Syn_CM_AC_Syn_AC_E1']['promotion_state'] == 'PROMOTED'
      and LB['Syn_M_AC']['evidence_label_promoted'] == 'motif_tract' and all(l.count('promotion_state=') == 1 and l.count('evidence_label_promoted=') == 1 for l in H) and 'evidence_label_promoted=not_promoted_(compound_module' in H[1]
      and rc1 == 1 and fails(out1).split() == ['gpromote_readers_library_Syn'] and rc2 == 1 and fails(out2).split() == ['gpromote_readers_library_Syn'] and rc3 == 1 and fails(out3).split() == ['gpromote_readers_library_Syn'],
      f"{fails(out) or 'pass'} || forced label: {fails(out1)} || header changed: {fails(out2)} || token removed: {fails(out3)} || header: {H[1].strip()[:200] if len(H) > 1 else H}")
# ------------------------------------------------------------------ P8r round F1f: review round 3 (verifier script defeat_round3.py): D2' dilution across keys, D3' duplicated rows, label variants
g0 = grid_cells(); cneg = next(r for r in g0 if r['method'] == 'E_MODREC_v1' and r['kind'] == 'NEG'); cpos = next(r for r in g0 if r['method'] == 'E_MODREC_v1' and r['kind'] == 'POS')
R7 = [gate(tree('D2v_failing_NEG_row_other_key_same_label', grid=g0 + [dict(cneg, method_key='x', called=2, n=20)])),          # alone 2/20 > 0.05; added to the key-'' row it was 2/40
      gate(tree('D2v_failing_POS_row_other_key_same_label', grid=g0 + [dict(cpos, method_key='x', called=15, n=20)])),         # alone 0.75 < 0.80; added it was 35/40
      gate(tree('D3v_10_arrays_rows_duplicated', grid=[dict(r, n=10, called=int(r['called']) // 2) for r in g0] * 2)),         # --grid-reps 10 with every row twice: 20 'arrays' per cell when rows were added
      gate(tree('D3v_one_row_duplicated', grid=g0 + [dict(cpos)]))]                                                            # the complete passing grid with one row twice: malformed
def lab_tree(name, val):
    return fa_tree(name, [dict(r, evidence_label_promoted=val) if r['library_id'] == 'Syn_CM_AC_Syn_AC_E1' else r for r in L0], fa=False)
R8 = [gate(lab_tree('LIBv_label_tie', 'tie:compound_module')), gate(lab_tree('LIBv_label_pipe', 'compound_module|motif_tract')), gate(lab_tree('LIBv_label_semicolon', 'motif_tract;compound_module'))]
check('P8r NEG- review round 3 (round F1f). D2\' a failing E_MODREC_v1 grid row under another method_key with the SAME cell label as a passing key-\'\' row (NEG- 2/20; POS- 15/20) FAILS: every row is judged alone, nothing is added '
      'across keys; D3\' the design written with 10 arrays per cell and every row duplicated, and a complete grid with one row twice, leave the method PROVISIONAL (malformed table, rows never added) and FAIL the promoted module; '
      'the promoted library label tie:compound_module, compound_module|motif_tract, motif_tract;compound_module each FAIL like the bare label',
      all(rc_ == 1 and 'E_MODREC_v1 FAILED_VALIDATION' in o_ and 'grid row alone' in o_ for rc_, o_ in R7[:2]) and all(rc_ == 1 and 'E_MODREC_v1 PROVISIONAL' in o_ and 'malformed' in o_ for rc_, o_ in R7[2:])
      and all(rc_ == 1 and fails(o_).split() == ['gpromote_readers_library_Syn'] for rc_, o_ in R8) and GL.label_parts('tie:compound_module|x; y') == ['compound_module', 'x', 'y'],
      ' || '.join(fails(o_) or 'pass' for _, o_ in R7 + R8))

bad = [n for n, ok in RES if not ok]
print(f'\n{len(RES) - len(bad)} of {len(RES)} tests passed in {time.time() - T0:.0f} s' + (f'; FAILED: {bad}' if bad else '') + (f'; folder kept: {TMP}' if KEEP else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
