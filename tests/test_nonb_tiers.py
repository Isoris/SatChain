#!/usr/bin/env python3
"""tests/test_nonb_tiers.py (SatChain v5.0, lane F6, 2026-11-30; round F6b): the VARIANT tier (nonb_variants.py) and the composition
per locus / family (nonb_compose.py) of the non-B lane, on the synthetic fixture (tests/test_nonb_fixture.py; nothing here is project
data, and a fixture result is never a result). Every stage runs as its own process, as the driver runs it. Control cells at n = 4 per
cell (a test value; the stage default is 25), so some tracks pass and some fail their cells here.

  V1  VARIANT: share of sampled copies retaining the planted motifs = the planted share, by variant stratum; motif-level and class-level
      rows; the junction reading finds the boundary-crossing inverted repeat of E2 in every copy
  V2  several profile states of one family are kept as rows; module arrangements are strata; representative against copies is compared
  V3  the sample is reproducible (same bytes on a second run) and capped (--sample 5: every arrangement still present)
  V4  (F6b, NEG-) failing tracks do not read as findings: the inverted-repeat rule fails its chance control, so its variant rows are
      UNRESOLVED with the reason although every copy carries the motif (the counts stay); only tracks that pass are SUPPORTED_PROVISIONAL
  C1  composition per locus: one row per satellite run and track with the CR2 columns, raw counts, densities and overlaps in separate
      columns; denominator = analysed bp (<= run bp); slipped-strand tracks not aggregated; telomeric repeat separated; position metadata
  C2  composition per family: computed from the candidates (abundance-weighted density = union bp / analysed bp over its loci; equal-locus
      statistics beside it); without the CR2 table the stage says so and writes no locus
  C3  (F6b, NEG-) in both composition tables a row of a track that does not pass its cells is UNRESOLVED and keeps its counts
usage: python -B -P -X utf8 tests/test_nonb_tiers.py [--keep]"""
import collections, hashlib, os, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_nonb_tiers_').replace('\\', '/'); KEEP = '--keep' in sys.argv; RES = []
import nonb_common as NB, test_nonb_fixture as FX


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def md5f(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


f = FX.build(f'{TMP}/pos'); OUT = f['out']; G = FX.gargs(f); lid = {r['scan_name']: r['library_id'] for r in f['lib'] if r['entry_type'] == 'E_element'}
FX.run('nonb_scan.py', *G, *FX.largs(f), '--control-n', 4); MV = {t['track']: t['method_validation'] for t in FX.rd(f'{OUT}/nonB_tracks.tsv') if t['implementation_state'] == 'IMPLEMENTED'}
want = lambda t: 'SUPPORTED_PROVISIONAL' if MV[t] == 'VALIDATED' else 'UNRESOLVED'
# ------------------------------------------------------------------ VARIANT tier
rc_, out = FX.run('nonb_variants.py', *G, *FX.largs(f)); VS = FX.rd(f'{OUT}/E_module_nonB_variant_support.tsv'); SM = FX.rd(f'{OUT}/nonB_variant_sample.tsv')
e1 = [c for c in f['copies'] if c['element'] == 'E1']; intact = sum(1 for c in e1 if c['sequence_motif_reading'] == FX.E['E1'])
row = lambda et, fam, rt, tr: [r for r in VS if r['entity_type'] == et and r['family_id'] == fam and r['row_type'] == rt and r['track'] == tr]
cl = row('E_element', lid['E1'], 'class', 'G4_Grun_rule'); mo = row('E_element', lid['E1'], 'motif', 'G4_Grun_rule'); jn = row('E_element', lid['E2'], 'junction', 'IR_gfa'); e3 = row('E_element', lid['E3'], 'class', 'G4_Grun_rule')
mr = row('E_element', lid['E1'], 'class', 'MR_gfa'); mm = row('E_element', lid['E1'], 'motif', 'MR_gfa')
check('V1 share of sampled copies retaining the planted motifs = the planted share; class, motif and junction readings',
      rc_ == 0 and len(cl) == 1 and int(cl[0]['eligible_copies']) == len(e1) and int(cl[0]['sampled_copies']) == len(e1) and int(cl[0]['copies_with_motif']) == intact and f'div_gt10pct:0/{len(e1) - intact}' in cl[0]['variant_strata']
      and f'identical:{intact}/{intact}' in cl[0]['variant_strata'] and len(mo) == 1 and mo[0]['representative_candidate'] == '0-20+' and int(mo[0]['copies_with_motif']) == intact and jn and jn[0]['fraction_retaining'] == '1.0000'
      and e3 and e3[0]['copies_with_motif'] == '0' and e3[0]['status'] == 'UNRESOLVED' and cl[0]['status'] == want('G4_Grun_rule') and cl[0]['ci95_low'] != ''
      and len(mr) == 1 and int(mr[0]['copies_with_motif']) == intact and MV['MR_gfa'] == 'VALIDATED' and mr[0]['status'] == 'SUPPORTED_PROVISIONAL' and len(mm) == 1 and mm[0]['representative_candidate'] == '0-20.' and int(mm[0]['copies_with_motif']) == intact,
      f"E1 G-run: {cl[0]['copies_with_motif']} of {cl[0]['sampled_copies']} sampled copies ({cl[0]['fraction_retaining']}, 95 % interval {cl[0]['ci95_low']}-{cl[0]['ci95_high']}), planted {intact} of {len(e1)}; strata {cl[0]['variant_strata']}; mirror repeat: {mr[0]['copies_with_motif']} copies, status {mr[0]['status']}")
ps = [r for r in VS if r['family_id'] == lid['E1'] and r['row_type'] == 'profile_state']; mg = row('module', 'module_homology_group:HG_E1', 'class', 'G4_Grun_rule')
check('V2 several profile states kept; module arrangements as strata; representative compared with the copies', len(ps) >= 2 and sum(int(r['copies_with_motif']) for r in ps) == len(e1) and mg and 'E1:' in mg[0]['arrangement_strata'] and 'E1*:0/' in mg[0]['arrangement_strata']
      and mg[0]['representative_vs_copies'] != '' and all(r['representative_vs_copies'] for r in VS if r['row_type'] == 'class' and r['status'] != 'NOT_TESTED'),
      f"{len(ps)} profile states of E1: {[(r['profile_state'][:28], r['copies_with_motif']) for r in ps]}; module group HG_E1: {mg[0]['arrangement_strata'] if mg else None}; {mg[0]['representative_vs_copies'] if mg else None}")
m1 = md5f(f'{OUT}/nonB_variant_sample.tsv'); m1v = md5f(f'{OUT}/E_module_nonB_variant_support.tsv'); FX.run('nonb_variants.py', *G, *FX.largs(f)); same = m1 == md5f(f'{OUT}/nonB_variant_sample.tsv') and m1v == md5f(f'{OUT}/E_module_nonB_variant_support.tsv')
o5 = f'{TMP}/pos/nonb_sample5'; shutil.copytree(OUT, o5); FX.run('nonb_variants.py', *G, '--library', f['library'], '--compounds', f['compounds'], '--modules', f['modules'], '--out', o5, '--sample', 5); S5 = FX.rd(f'{o5}/nonB_variant_sample.tsv')
n5 = collections.Counter((r['entity_type'], r['family_id']) for r in S5); arr5 = {r['arrangement'] for r in S5 if r['family_id'] == 'module_homology_group:HG_E1'}; blocks5 = {r['block'] for r in S5 if r['family_id'] == lid['E1']}
check('V3 the sample is reproducible and capped; every module arrangement and several loci stay in a small sample', same and max(n5.values()) == 5 and arr5 == {'E1', 'E1*'} and len(blocks5) == 5, f'same bytes on a second run: {same}; --sample 5: {dict(collections.Counter(n5.values()))} families by size, arrangements {sorted(arr5)}, {len(blocks5)} loci')
trk = [r for r in VS if r['track'] in MV and r['status'] != 'NOT_TESTED']; spv = [r for r in trk if r['status'] == 'SUPPORTED_PROVISIONAL']
check('V4 NEG- failing tracks do not read as findings: the inverted-repeat junction row of E2 (every copy carries it) is UNRESOLVED with the reason and keeps its counts',
      MV['IR_gfa'] == 'FAILED_VALIDATION' and jn[0]['status'] == 'UNRESOLVED' and NB.FAILS_TEXT in jn[0]['status_reason'] and jn[0]['copies_with_motif'] == jn[0]['sampled_copies'] and spv and all(MV[r['track']] == 'VALIDATED' for r in spv)
      and all(r['status'] == 'UNRESOLVED' for r in trk if MV[r['track']] != 'VALIDATED'), f"IR_gfa: {jn[0]['copies_with_motif']} of {jn[0]['sampled_copies']} copies, status {jn[0]['status']}; {len(spv)} SUPPORTED_PROVISIONAL rows, all of tracks that pass: {sorted({r['track'] for r in spv})}")

# ------------------------------------------------------------------ composition
rc_, out = FX.run('nonb_compose.py', *G, '--nonb', OUT, '--cr2', f['cr2'], '--library', f['library'], '--telomeres', f['telomeres']); LO = FX.rd(f'{OUT}/satDNA_nonB_composition_by_locus.tsv'); FA = FX.rd(f'{OUT}/satDNA_nonB_composition_by_family.tsv')
itr = [t['track'] for t in FX.rd(f'{OUT}/nonB_tracks.tsv') if t['implementation_state'] == 'IMPLEMENTED' and t['kind'] == 'interval']
gr = [r for r in LO if r['track'] == 'G4_Grun_rule']; sl = [r for r in LO if r['structure_class'] == 'slipped_strand']; run4 = next(r for r in f['runs'] if r['E_family_composition'].startswith('E4:')); l4 = next(r for r in gr if r['run_id'] == run4['run_id'])
e1loc = [r for r in gr if r['E_family_composition'].startswith('E1:') and r['status'] != 'NOT_TESTED']
okc = (rc_ == 0 and len(LO) == len(f['runs']) * len(itr) and all(int(r['analysed_bp']) <= int(r['run_nonN_bp']) for r in LO) and all(r['status'] == 'NOT_TESTED' and r['n_candidates'] == '' and 'saturates' in r['status_reason'] for r in sl)
       and all(r['E_family_composition'] == next(x for x in f['runs'] if x['run_id'] == r['run_id'])['E_family_composition'] for r in gr) and e1loc and all(int(r['n_candidates']) >= 1 and int(r['candidate_union_bp']) <= int(r['analysed_bp']) for r in e1loc)
       and int(l4['candidate_union_bp']) > 0 and int(l4['candidate_union_bp_without_telomeric_repeat']) == 0 and int(l4['n_candidates_telomeric_repeat']) >= 1
       and all(k in LO[0] for k in ('n_candidates', 'candidate_union_bp', 'candidates_per_kb_analysed', 'candidate_bp_per_analysed_bp', 'overlap_bp_with_other_tracks', 'analysed_share_of_run', 'n_analysed_occurrences'))
       and any(r['distance_to_validated_telomere_boundary_bp'] != '' for r in LO) and any(r['nearest_end_status'] == 'unknown_end_assembly_gap' for r in LO) and any('IM_Ctract_rule' in r['overlap_bp_with_other_tracks'] for r in e1loc)
       and any(r['E_variant_support'].startswith('E1:') for r in e1loc))
check('C1 composition per locus: CR2 join, raw counts / densities / overlaps apart, analysed-bp denominator, slipped not aggregated, telomeric repeat apart, position metadata', okc,
      f"{len(LO)} rows = {len(f['runs'])} loci x {len(itr)} tracks; E4 locus: union {l4['candidate_union_bp']} bp, without telomeric repeat {l4['candidate_union_bp_without_telomeric_repeat']}; example E1 locus: {e1loc[0]['n_candidates']} candidates, {e1loc[0]['candidate_union_bp']} / {e1loc[0]['analysed_bp']} analysed bp, overlaps {e1loc[0]['overlap_bp_with_other_tracks'][:60]}, variant support {e1loc[0]['E_variant_support']}")
bad = []
for r in FA:
    if r['status'] == 'NOT_TESTED': continue
    loci = [x for x in LO if x['catalogue_family'] == r['catalogue_family'] and x['track'] == r['track'] and x['status'] != 'NOT_TESTED']; u = sum(int(x['candidate_union_bp']) for x in loci); ab = sum(int(x['analysed_bp']) for x in loci)
    if u != int(r['candidate_union_bp']) or ab != int(r['analysed_bp']) or abs(u / ab - float(r['abundance_weighted_bp_per_analysed_bp'])) > 1e-5 or int(r['n_loci_analysed']) != len(loci) or r['equal_locus_median_bp_per_analysed_bp'] == '': bad.append((r['catalogue_family'], r['track']))
o2 = f'{TMP}/pos/nonb_nocr2'; shutil.copytree(OUT, o2)
for x in ('satDNA_nonB_composition_by_locus.tsv', 'satDNA_nonB_composition_by_family.tsv'): os.remove(f'{o2}/{x}')
rc2, out2 = FX.run('nonb_compose.py', *G, '--nonb', o2, '--cr2', f'{TMP}/nowhere', '--library', f['library'])
check('C2 composition per family from the candidates themselves (equal-locus and abundance-weighted); CR2 table absent = said, no locus invented', not bad and len(FA) == 2 * len(itr) and 'is absent (stage run_family' in out2 and FX.rd(f'{o2}/satDNA_nonB_composition_by_locus.tsv') == [],
      f"{len(FA)} family rows; differing from the locus data: {bad}; without CR2: {out2.strip().splitlines()[0][:90]}")
comp = [r for r in LO + FA if r['status'] != 'NOT_TESTED' and r['n_candidates'] not in ('', '0')]; spc = [r for r in comp if r['status'] == 'SUPPORTED_PROVISIONAL']; unr = [r for r in comp if MV[r['track']] != 'VALIDATED']
check('C3 NEG- composition rows of a track that does not pass its cells are UNRESOLVED and keep their counts; SUPPORTED_PROVISIONAL only for tracks that pass', spc and all(MV[r['track']] == 'VALIDATED' for r in spc) and unr
      and all(r['status'] == 'UNRESOLVED' and int(r['candidate_union_bp']) > 0 and (NB.FAILS_TEXT in r['status_reason'] or 'not run' in r['status_reason']) for r in unr),
      f"{len(spc)} SUPPORTED_PROVISIONAL rows (tracks {sorted({r['track'] for r in spc})}); {len(unr)} rows with candidates of {len({r['track'] for r in unr})} failing tracks kept as UNRESOLVED")

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} checks passed; {time.time() - T0:.0f} s' + ('' if not nf else f'; FAILED: {[n for n, ok in RES if not ok]}'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
else: print('kept: ' + TMP)
sys.exit(1 if nf else 0)
