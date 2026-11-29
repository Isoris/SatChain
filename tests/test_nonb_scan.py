#!/usr/bin/env python3
"""tests/test_nonb_scan.py (SatChain v5.0, lane F6, 2026-11-30): the FAST tier of the non-B lane (code/nonb_scan.py) on the synthetic
fixture of tests/test_nonb_fixture.py (nothing here is project data; fixture results are never results). The stage runs as its own
process, as the driver runs it.

  S1  the tables of spec section 4 exist; the contract columns come first and in the order of the spec; every header states its claim tier
  S2  representatives: per E element the library reference and its lowest-divergence instance; the promotion state of the library entry is
      on every row (an unpromoted element is scanned and visible as such)
  S3  a module is the ACTUAL sequence of an observed copy, validated against the genome (it holds the true tract between two E copies);
      a library module that differs from the genome, and one without coordinates, are NOT_TESTED with the reason (never scanned)
  S4  planted motifs are found at their coordinates: G-run motif in E1 (POS-), none in E3 (NEG-), telomeric flag on E4
  S5  three views; a motif crossing a feature boundary is junction_spanning = true and its bases split by feature add up to its length
  S6  junction windows: flanks 50 / 100 / 200; E-primitive tract, module-flank and E-E types; clipped at the contig start and at an
      assembly gap with the reason; the window sequence in both directions
  S7  mutated-junction control: the boundary-crossing inverted repeat of E2 disappears when the E side of the junction is mutated
  S8  coverage against untested: 0 candidates = UNRESOLVED coverage row; too short for G4Hunter = NOT_TESTED; not implemented tools =
      NOT_IMPLEMENTED rows; slipped-strand tracks NOT_TESTED on compounds (array scale)
  S9  dedup and links: every genomic copy is an occurrence with its hash; identical copies get the candidates of the one scan at their
      own coordinates; a copy on the - strand maps to the mirrored genome coordinates with the opposite strand
  S10 status ceiling and wording: no row above SUPPORTED_PROVISIONAL; caption and class caveat on every candidate; one parameter set
  S11 cache: a second run scans nothing new (cache misses 0) and writes the same bytes (a stopped run resumes from the cache)
  S12 absent E library: the stage stops with a message and writes no table
  S13 (round F6b) failing tracks do not read as findings: every candidate and coverage row of a track whose fixture control cells do not
      give VALIDATED is UNRESOLVED with the reason, its coordinates and score kept; SUPPORTED_PROVISIONAL only for tracks that pass
  S14 (round F6b) spec 2.1 keys: sequence_identity and phase on every scanned row; E-element instances are compared with the genome
      (NEG-: a copy whose scan sequence differs from the genome is NOT_TESTED and not usable); identical module copies keep junction_spanning
  S15 (round F6b) new columns: second score of G4Hunter, uncollapsed count and ranges of collapsed rows; unit features and manifest written
usage: python -B -P -X utf8 tests/test_nonb_scan.py [--keep]"""
import collections, hashlib, os, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_nonb_scan_').replace('\\', '/'); KEEP = '--keep' in sys.argv; RES = []
import nonb_common as NB, nonb_detect as D, test_nonb_fixture as FX


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def md5f(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()
def heads(p): return [l for l in open(p, encoding='utf-8') if l.startswith('#')]


f = FX.build(TMP); OUT = f['out']; t1 = time.time()
rc_, out = FX.run('nonb_scan.py', *FX.gargs(f), *FX.largs(f), '--control-n', 4); t_cold = time.time() - t1
print('      ' + out.strip().splitlines()[-1] if out.strip() else '', flush=True)
PR = FX.rd(f'{OUT}/E_module_nonB_representative_predictions.tsv'); JU = FX.rd(f'{OUT}/E_module_nonB_junction_candidates.tsv'); OC = FX.rd(f'{OUT}/nonB_occurrences.tsv'); GC = FX.rd(f'{OUT}/nonB_genomic_candidates.tsv')
AI = FX.rd(f'{OUT}/nonB_analysed_intervals.tsv'); TR = FX.rd(f'{OUT}/nonB_tracks.tsv'); ST = FX.rd(f'{OUT}/nonB_scan_stats.tsv'); MV = {t['track']: t['method_validation'] for t in TR if t['implementation_state'] == 'IMPLEMENTED'}
lid = {r['scan_name']: r['library_id'] for r in f['lib'] if r['entry_type'] == 'E_element'}; cand = [r for r in PR if r['row_type'] == 'candidate']; cov = [r for r in PR if r['row_type'] == 'coverage']

# ---- S1
SPEC_PRED = ['species', 'entity_type', 'entity_id', 'family_id', 'representative_id', 'sequence_hash', 'sequence_bp', 'source_locus', 'structure_class', 'tool', 'tool_version', 'parameter_set', 'candidate_start0', 'candidate_end0', 'strand',
             'candidate_score', 'score_definition', 'status', 'junction_spanning', 'prediction_basis']
SPEC_JUNC = ['junction_id', 'left_feature_id', 'right_feature_id', 'window_start0', 'window_end0', 'parent_array_id', 'parent_module_id', 'candidate_class', 'crosses_boundary', 'clipped_by_gap', 'left_flank_bp', 'right_flank_bp']
files = ['E_module_nonB_representative_predictions.tsv', 'E_module_nonB_junction_candidates.tsv', 'nonB_occurrences.tsv', 'nonB_genomic_candidates.tsv', 'nonB_analysed_intervals.tsv', 'nonB_tracks.tsv', 'nonB_validation_cells.tsv', 'nonB_scan_stats.tsv', 'nonB_unit_features.tsv', 'nonB_manifest.json']
ok = rc_ == 0 and all(os.path.exists(f'{OUT}/{x}') for x in files) and PR and list(PR[0])[:20] == SPEC_PRED and list(JU[0])[:12] == SPEC_JUNC and all(any('claim tier' in l for l in heads(f'{OUT}/{x}')) for x in files[:7])
check('S1 tables of spec section 4 with the contract columns first; claim tier in every header', ok, f'{len(PR)} prediction rows, {len(JU)} junction rows, {len(OC)} occurrences; cold run {t_cold:.0f} s')

# ---- S2
kinds = collections.defaultdict(set)
for r in cov:
    if r['entity_type'] == 'E_element': kinds[r['entity_id']].add(r['representative_kind'].split(':')[0].split(' (')[0])
prom = {r['entity_id']: r['promotion_state'] for r in PR if r['entity_type'] == 'E_element'}
check('S2 E elements: library reference + representative instance; promotion_state carried beside every entity', len(kinds) == 4 and all(len(v) == 2 for v in kinds.values()) and prom[lid['E1']] == 'PROMOTED' and prom[lid['E3']] == 'NOT_PROMOTED'
      and any(r['entity_id'] == lid['E3'] and r['row_type'] == 'coverage' and r['status'] != 'NOT_TESTED' for r in PR), f'{ {k[-8:]: sorted(v) for k, v in kinds.items()} }; E3 (NOT_PROMOTED) is scanned and labelled')

# ---- S3
mods = [r for r in cov if r['entity_type'] == 'module' and r['track'] in ('G4_Grun_rule', 'ALL')]; val = collections.Counter(r['sequence_validation'].split(' (')[0] for r in mods)
badm = [r for r in PR if r['entity_id'].endswith('badseq00')]; noc = [r for r in PR if r['entity_id'].endswith('nocoord0')]
lm = next(r for r in f['lib'] if r['entry_type'] == 'compound_module' and r['scan_name'] == 'E1'); c_, se = lm['instance'].split(':'); a_, b_ = map(int, se.split('-'))
check('S3 module = actual observed sequence, validated against the genome; mismatching / coordinate-less modules NOT_TESTED',
      val['identical_to_genome'] >= 4 and val['read_from_genome'] >= 3 and len(badm) == 1 and badm[0]['status'] == 'NOT_TESTED' and 'MISMATCH' in badm[0]['sequence_validation'] and len(noc) == 1 and noc[0]['status'] == 'NOT_TESTED'
      and f['chroms'][c_][a_:b_] == lm['sequence'] and 'AC' * 20 in lm['sequence'], f'{dict(val)}; bad module: {badm[0]["status_reason"][:70] if badm else None}')

# ---- S4
def cands(eid, track, kind_has=''): return [(int(r['candidate_start0']), int(r['candidate_end0']), r['strand']) for r in cand if r['entity_id'] == eid and r['track'] == track and kind_has in r['representative_kind']]
e1 = cands(lid['E1'], 'G4_Grun_rule', 'reference'); e3 = [r for r in cand if r['entity_id'] == lid['E3'] and r['structure_class'] in ('G_quadruplex', 'i_motif_compatible_C_rich')]
e4 = [r for r in cand if r['entity_id'] == lid['E4'] and r['track'] == 'G4_Grun_rule']
check('S4 POS- G-run motif of E1 at 0-20 (+); NEG- E3 has no G4 / C-rich candidate; E4 carries telomeric_repeat_overlap', e1 == [(0, 20, '+')] and not e3 and e4 and all(r['telomeric_repeat_overlap'] == 'true' for r in e4)
      and all(r['telomeric_repeat_overlap'] == 'false' for r in cand if r['entity_id'] == lid['E1'] and r['track'] == 'G4_Grun_rule'), f'E1 {e1}; E3 G4-class candidates {len(e3)}; E4 telomeric bp {[r["telomeric_repeat_overlap_bp"] for r in e4][:2]}')

# ---- S5
views = collections.Counter(r['view'] for r in cov); m2 = lid['E2'].replace('_E_', '_CM_')
sp = [r for r in cand if r['entity_id'] == m2 and r['track'] == 'IR_gfa' and r['junction_spanning'] == 'true']
addup = all(sum(int(x.rsplit(':', 1)[1]) for x in r['bp_by_feature'].split(';')) == int(r['candidate_bp']) for r in cand)
inner = [r for r in cand if r['entity_id'] == lid['E1'].replace('_E_', '_CM_') and r['track'] == 'G4_Grun_rule']
check('S5 three views; a boundary-crossing motif is junction_spanning with its bases split by feature (never counted twice)',
      {'element_only', 'whole_module', 'compound'} <= set(views) and any(r['row_type'] == 'window' for r in JU) and sp and all(int(r['spans_features']) >= 2 and 'E:E2@' in r['bp_by_feature'] and 'tract_or_other' in r['bp_by_feature'] for r in sp)
      and addup and inner and all(r['junction_spanning'] == 'false' and r['bp_by_feature'].startswith('E:E1@') for r in inner), f'views {dict(views)}; spanning IR of the E2 module: {sp[0]["bp_by_feature"] if sp else None}')

# ---- S6
win = [r for r in JU if r['row_type'] == 'window']; types = collections.Counter((r['junction_type'], r['requested_flank_bp']) for r in win)
cc, cb = f['truth']['contig_clip']; clipc = {r['requested_flank_bp']: (r['left_flank_bp'], r['clip_reason'], r['clipped_by_gap']) for r in win if r['chrom'] == cc and r['boundary0'] == str(cb) and r['junction_type'] == 'E_primitive_tract'}
gc_, gb, ge = f['truth']['gap_clip']; clipg = {r['requested_flank_bp']: (r['left_flank_bp'], r['clip_reason'], r['clipped_by_gap']) for r in win if r['chrom'] == gc_ and r['boundary0'] == str(gb) and r['junction_type'] == 'E_primitive_tract'}
ee = [r for r in win if r['junction_type'] == 'E_E']; w0 = win[0]
check('S6 junction windows: three flanks, three junction types, clipping at a contig start and at an assembly gap with the reason, both directions',
      all(types[(t, fl)] > 0 for t in ('E_primitive_tract', 'module_flank', 'E_E') for fl in ('50', '100', '200')) and clipc.get('50') == ('50', '', 'false') and clipc.get('100') == (str(cb), 'contig_start', 'false')
      and clipg.get('50') == ('50', '', 'false') and clipg.get('100') == (str(gb - ge), 'assembly_gap_left', 'true') and clipg.get('200') == (str(gb - ge), 'assembly_gap_left', 'true') and len(ee) == 3 and '-' in ee[0]['boundary0']
      and w0['window_sequence_reverse_complement'] == NB.rc(w0['window_sequence']) and f['chroms'][w0['chrom']][int(w0['window_start0']):int(w0['window_end0'])] == w0['window_sequence'] and not any('N' in r['window_sequence'] for r in win),
      f'contig start {clipc}; gap {clipg}; E-E boundary {ee[0]["boundary0"] if ee else None}')

# ---- S7 mutated junction
e2 = next(c for c in f['copies'] if c['element'] == 'E2'); wj = next(r for r in win if r['chrom'] == e2['chrom'] and r['boundary0'] == str(e2['start0']) and r['requested_flank_bp'] == '50')
cross = [r for r in JU if r['junction_id'] == wj['junction_id'] and r['row_type'] == 'candidate' and r['track'] == 'IR_gfa' and r['crosses_boundary'] == 'true']
seq = wj['window_sequence']; b0 = e2['start0'] - int(wj['window_start0']); mut = seq[:b0] + 'TTTTGAGCGAGCTACA'[:len(FX.E['E2'])] + seq[b0 + len(FX.E['E2']):]
after = [c for c in D.scan(mut)['cand'] if c['t'] == 'IR_gfa' and c['s'] < b0 < c['e']]
check('S7 mutated-junction control: the boundary-crossing inverted repeat is gone when the E side is mutated', len(cross) >= 1 and not after, f'{len(cross)} crossing IR candidates before, {len(after)} after the mutation')

# ---- S8
c0 = [r for r in cov if r['entity_id'] == lid['E3'] and r['track'] == 'G4_Grun_rule']; g4h = [r for r in cov if r['entity_id'] == lid['E3'] and r['track'] == 'G4H_w25_ge1.2']
ni = [r for r in PR if r['row_type'] == 'track_status']; csl = [r for r in cov if r['entity_type'] == 'compound' and r['structure_class'] == 'slipped_strand']
check('S8 zero candidates (UNRESOLVED) differs from untested (NOT_TESTED with the reason) and from not implemented (NOT_IMPLEMENTED rows)',
      c0 and all(r['n_candidates'] == '0' and r['status'] == 'UNRESOLVED' for r in c0) and g4h and all(r['status'] == 'NOT_TESTED' and 'shorter than the G4Hunter window' in r['status_reason'] and r['n_candidates'] == '' for r in g4h)
      and len(ni) == 8 and len(MV) == 20 and all(r['implementation_state'] == 'NOT_IMPLEMENTED' and r['status'] == 'NOT_TESTED' for r in ni) and csl and all(r['status'] == 'NOT_TESTED' and 'saturates' in r['status_reason'] for r in csl)
      and not any(r['entity_type'] == 'compound' and r['structure_class'] == 'slipped_strand' for r in cand), f'{len(ni)} NOT_IMPLEMENTED rows: {", ".join(r["track"] for r in ni)}')

# ---- S9
eo = [r for r in OC if r['entity_type'] == 'E_element']; e3c = [c for c in f['copies'] if c['element'] == 'E3']; refn = {r['n_genomic_occurrences_same_sequence'] for r in cov if r['entity_id'] == lid['E3'] and 'reference' in r['representative_kind']}
intact = [c for c in f['copies'] if c['element'] == 'E1' and c['sequence_motif_reading'] == FX.E['E1']]; broken = [c for c in f['copies'] if c['element'] == 'E1' and c['sequence_motif_reading'] != FX.E['E1']]
g = {(r['chrom'], int(r['start0']), int(r['end'])): r['strand'] for r in GC if r['track'] == 'G4_Grun_rule' and r['view'].startswith('element_only')}
an = {(r['chrom'], int(r['start0']), int(r['end'])) for r in AI if r['entity_type'] == 'E_element'}
mb = [c for c in intact if c['flank_strand'] == '-']
check('S9 every copy is a linked occurrence; identical copies carry the one scan at their own coordinates; - strand copies map mirrored',
      len(eo) == len(f['copies']) and refn == {str(len(e3c))} and all((c['chrom'], c['start0'], c['end']) in g for c in intact) and not any((c['chrom'], c['start0'], c['end']) in an for c in broken)
      and len(mb) == 6 and all(g[(c['chrom'], c['start0'], c['end'])] == '-' for c in mb) and all(g[(c['chrom'], c['start0'], c['end'])] == '+' for c in intact if c['flank_strand'] == '+')
      and all(f['chroms'][c['chrom']][c['start0']:c['end']] == NB.rc(FX.E['E1']) for c in mb),
      f'{len(eo)} E occurrences, {len({r["sequence_hash"] for r in eo})} distinct sequences; {len(intact)} intact E1 copies with the candidate, {len(broken)} variant copies left to the VARIANT tier; {len(mb)} copies on the - strand')

# ---- S10
st = collections.Counter(r['status'] for r in PR + JU); pss = {r['parameter_set'] for r in PR + JU if r.get('parameter_set')}
check('S10 no row above SUPPORTED_PROVISIONAL; caption, caveat and wording on every candidate; one parameter set',
      set(st) <= {'SUPPORTED_PROVISIONAL', 'UNRESOLVED', 'NOT_TESTED'} and all(r['caption'] == NB.CAPTION and r['class_caveat'] and r['wording'].startswith('sequence motif compatible with') and 'not yet checked against the reference' in r['status_reason'] for r in cand)
      and NB.COLLAPSE_NOTE[:40] in open(f'{OUT}/E_module_nonB_representative_predictions.tsv', encoding='utf-8').read(6000)
      and pss == {NB.parameter_set()} and all(t['reference_check'] == NB.REFERENCE_CHECK_OUTSTANDING for t in TR if t['implementation_state'] == 'IMPLEMENTED'), f'{dict(st)}; parameter set {sorted(pss)}')

# ---- S11
m1 = {x: md5f(f'{OUT}/{x}') for x in files[:5]}; t1 = time.time(); rc2, out2 = FX.run('nonb_scan.py', *FX.gargs(f), *FX.largs(f), '--control-n', 4); t_warm = time.time() - t1; ST2 = FX.rd(f'{OUT}/nonB_scan_stats.tsv')
check('S11 cache: the second run scans nothing new and writes the same bytes', rc2 == 0 and int(ST[0]['cache_misses']) > 0 and int(ST2[0]['cache_misses']) == 0 and int(ST[0]['cache_hits']) > 0 and m1 == {x: md5f(f'{OUT}/{x}') for x in files[:5]},
      f"cold: {ST[0]['sequences_scanned']} sequences through the cache, {ST[0]['cache_misses']} scanned, {t_cold:.0f} s; warm: {ST2[0]['cache_misses']} scanned, {t_warm:.0f} s")

# ---- S12
rc3, out3 = FX.run('nonb_scan.py', *FX.gargs(f), '--library', f'{TMP}/nowhere', '--compounds', f['compounds'], '--out', f'{TMP}/out_absent', expect=None)
check('S12 absent E library: the stage stops with a message and writes nothing', rc3 != 0 and 'E_library.tsv is absent' in out3 and not os.path.exists(f'{TMP}/out_absent/E_module_nonB_representative_predictions.tsv'), out3.strip()[:110])

# ---- S13 failing tracks never read as findings
allr = [r for r in PR + JU if r.get('track') in MV and r['row_type'] in ('candidate', 'coverage')]; sp = [r for r in allr if r['status'] == 'SUPPORTED_PROVISIONAL']; failing = sorted(t for t, v in MV.items() if v != 'VALIDATED')
fc = [r for r in allr if r['row_type'] == 'candidate' and MV[r['track']] == 'FAILED_VALIDATION']
check('S13 NEG- a track whose control cells fail is never SUPPORTED_PROVISIONAL: its candidates are UNRESOLVED with the reason and keep coordinates and score',
      sp and all(MV[r['track']] == 'VALIDATED' for r in sp) and fc and all(r['status'] == 'UNRESOLVED' and NB.FAILS_TEXT in r['status_reason'] and r['candidate_start0'] != '' and r['candidate_end0'] != '' for r in fc)
      and any(r['candidate_score'] != '' for r in fc) and all(('UNRESOLVED' in t['status_of_candidate_rows']) == (t['method_validation'] != 'VALIDATED') for t in TR if t['implementation_state'] == 'IMPLEMENTED'),
      f'{len(sp)} SUPPORTED_PROVISIONAL rows, all of tracks that pass their cells; {len(fc)} candidates of {len(failing)} failing tracks kept as UNRESOLVED (control n = 4 in this test)')

# ---- S14 identity, phase, genome check of E instances, identical module copies
import shutil as _sh
scanned = [r for r in cov if r['status'] != 'NOT_TESTED' or r['track'] != 'ALL']; inst = [r for r in cov if r['entity_type'] == 'E_element' and 'instance' in r['representative_kind']]
alt = f'{TMP}/compounds_alt'; _sh.copytree(f['compounds'], alt); cp = f'{alt}/Tst_element_copies.tsv'; L_ = open(cp, encoding='utf-8').read().split(chr(10)); hd = L_[0].split(chr(9)); k_ = 0
for i_, l_ in enumerate(L_[1:], 1):
    v_ = l_.split(chr(9))
    if len(v_) == len(hd) and v_[hd.index('element')] == 'E4' and not k_: v_[hd.index('sequence_motif_reading')] = 'TTAGGGTTAGGCTTAGGGTTAGGG'; L_[i_] = chr(9).join(v_); k_ = 1
open(cp, 'w', encoding='utf-8', newline=chr(10)).write(chr(10).join(L_))
rc4, out4 = FX.run('nonb_scan.py', *FX.gargs(f), '--library', f['library'], '--compounds', alt, '--modules', f['modules'], '--out', f'{TMP}/out_alt', '--no-controls'); P4 = FX.rd(f'{TMP}/out_alt/E_module_nonB_representative_predictions.tsv'); O4 = FX.rd(f'{TMP}/out_alt/nonB_occurrences.tsv')
bad4 = [r for r in P4 if r['entity_id'] == lid['E4'] and 'instance' in r['representative_kind']]; occ4 = [r for r in O4 if r['entity_id'] == lid['E4'] and r['usable'] == 'no']
mc = collections.defaultdict(set)
for r in GC:
    if r['entity_type'] == 'module' and r['track'] == 'IR_gfa' and r['family_id'] == 'module_homology_group:HG_E2' and r['junction_spanning'] == 'true': mc[r['occurrence_id']].add(r['start0'])
check('S14 sequence_identity and phase on every scanned row; E instances compared with the genome (NEG- a differing copy is NOT_TESTED, not usable); identical module copies keep junction_spanning',
      all(r['sequence_identity'] and r['phase'] for r in cov if r['track'] != 'ALL') and inst and all('identical_to_genome' in r['sequence_validation'] and '% to the library reference' in r['sequence_identity'] for r in inst)
      and all(r['sequence_identity'] and r['phase'] for r in OC if r['entity_type'] != 'compound') and len(bad4) == 1 and bad4[0]['status'] == 'NOT_TESTED' and 'differs from the genome' in bad4[0]['status_reason'] and len(occ4) == 1
      and 'differs from the genome' in occ4[0]['unusable_reason'] and len(mc) >= 3,
      f"instance: {inst[0]['sequence_identity'][:60]} | {inst[0]['phase']}; altered copy: {bad4[0]['status_reason'][:70] if bad4 else None}; {len(mc)} module copies of group HG_E2 with a junction-spanning inverted repeat (representative + identical copies)")

# ---- S15 new columns
import json as _json
g4 = [r for r in JU if r['row_type'] == 'candidate' and r['track'] == 'G4H_w25_ge1.2']; colr = [r for r in PR + JU if r['row_type'] == 'candidate' and r.get('n_maximal_pairs_collapsed') not in ('', '1', None)]
man = _json.load(open(f'{OUT}/nonB_manifest.json', encoding='utf-8')); FE = FX.rd(f'{OUT}/nonB_unit_features.tsv'); import nonb_controls as CT
check('S15 second score of G4Hunter; collapsed rows carry the uncollapsed count and ranges and no single arm / spacer; unit features and manifest (design hash regenerated from the code)',
      g4 and all(r['second_score'] != '' and float(r['second_score']) >= 1.2 for r in g4) and colr and all(r['arm_bp'] == '' and r['spacer_bp'] == '' and '-' in r['arm_bp_range'] and '-' in r['spacer_bp_range'] and r['candidate_score'] == '' for r in colr)
      and any(int(r['n_maximal_pairs']) > int(r['n_candidates']) for r in cov if r.get('n_maximal_pairs') not in ('', None) and r['n_candidates'] not in ('', '0'))
      and man['parameter_set'] == NB.parameter_set() and man['control_n'] == 4 and man['control_design_hash'] == CT.design_hash(n=4) and len(FE) > 20 and {'E_copy', 'primitive_tract_or_other'} <= {r['feature_type'] for r in FE},
      f"{len(g4)} G4Hunter junction candidates with the window maximum as second score; {len(colr)} collapsed rows, e.g. {colr[0]['n_maximal_pairs_collapsed']} pairs, arms {colr[0]['arm_bp_range']}, spacers {colr[0]['spacer_bp_range']}; manifest hash {man['control_design_hash']}")

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} checks passed; {time.time() - T0:.0f} s' + ('' if not nf else f'; FAILED: {[n for n, ok in RES if not ok]}'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
else: print('kept: ' + TMP)
sys.exit(1 if nf else 0)
