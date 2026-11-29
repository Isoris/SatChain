#!/usr/bin/env python3
"""tests/test_nonb_ends.py (SatChain v5.0, lane F6, 2026-11-30; round F6b): the chromosome-end comparison of the non-B lane
(nonb_ends.py) on the synthetic fixture with a PLANTED end-proximal excess (POS-; tests/test_nonb_fixture.py; nothing here is project
data, and a fixture result is never a result). The fixture without the excess (NEG-) is tests/test_nonb_ends_neg.py.
Control cells at n = 4 per cell (a test value): the mirror-repeat track passes its cells, the inverted-repeat and G4Hunter tracks fail.

  E1  POS-: resolution table written first; the association is called for the mirror-repeat track inside family E1 on the counted
      permutation P; unit = locus, not copy; excluded: unplaced scaffold, unknown end, and the end WITHOUT a validated telomere boundary
  E2  (F6b) the test family: only primary tracks that pass their cells; a track that fails its chance control, the duplicate C-rich
      reading, the nested G4Hunter threshold and the subset tracks are reported with their P and NEVER called (NEG-); family in the header
  E3  telomeric repeat masked (own tract and the arrays of a telomere array table); without a validated telomere table the primary
      comparison is NOT RUN (message, NOT_TESTED row, copies still positioned); the all-assembly-ends run is a labelled sensitivity, never a call
  E4  dinucleotide-shuffle statistic and matched windows written; matched windows are DESCRIPTIVE (no row above UNRESOLVED); no P below
      1 / (draws + 1); no status above SUPPORTED_PROVISIONAL; sensitivity rows never a call
usage: python -B -P -X utf8 tests/test_nonb_ends.py [--keep]"""
import collections, os, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_nonb_ends_').replace('\\', '/'); KEEP = '--keep' in sys.argv; RES = []
import nonb_common as NB, test_nonb_fixture as FX
TAB = chr(9); NL = chr(10)


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def fnum(x): return float(x) if x not in ('', None) else None


f = FX.build(f'{TMP}/pos'); OUT = f['out']; G = FX.gargs(f); lid = {r['scan_name']: r['library_id'] for r in f['lib'] if r['entry_type'] == 'E_element'}
FX.run('nonb_scan.py', *G, *FX.largs(f), '--control-n', 4, '--flanks', 50); FX.run('nonb_variants.py', *G, *FX.largs(f)); MV = {t['track']: t['method_validation'] for t in FX.rd(f'{OUT}/nonB_tracks.tsv') if t['implementation_state'] == 'IMPLEMENTED'}
t1 = time.time(); rc_, out = FX.run('nonb_ends.py', *G, '--nonb', OUT, '--telomeres', f['telomeres'], '--matched-windows', 30); t_ends = time.time() - t1
AS = FX.rd(f'{OUT}/nonB_chromosome_end_association.tsv'); PO = FX.rd(f'{OUT}/nonB_chromosome_position_copies.tsv'); RS = FX.rd(f'{OUT}/nonB_chromosome_end_resolution.tsv'); MW = FX.rd(f'{OUT}/nonB_chromosome_end_matched_windows.tsv')
PRIM = [r for r in AS if r['label_basis'].startswith('ends with a validated')]; SENS = [r for r in AS if r['label_basis'].startswith('SENSITIVITY')]
prim = lambda fam, tr, st='telomeric_repeat_masked_density', fr='0.1', rows=PRIM: [r for r in rows if r['family_id'] == fam and r['track'] == tr and r['statistic'] == st and r['end_fraction'] == fr and r['scope'] == 'within_E_family']
p1 = prim(lid['E1'], 'MR_gfa'); labs = collections.Counter(r['position_label'] for r in PO); FAMT = sorted({r['track'] for r in AS if r['bh_family']})
check('E1 POS- planted end-proximal excess: resolution table first; association called for the mirror-repeat track in family E1; unit = locus; exclusions made',
      rc_ == 0 and RS and int(RS[0]['tests_m']) > 0 and RS[0]['smallest_P'] == '0.0020' and MV['MR_gfa'] == 'VALIDATED' and len(p1) == 1 and p1[0]['call'] == 'association_called' and p1[0]['status'] == 'SUPPORTED_PROVISIONAL' and float(p1[0]['cliffs_delta']) == 1.0
      and float(p1[0]['q_BH']) <= 0.05 and int(p1[0]['n_units_end_proximal']) < int(p1[0]['n_copies_end_proximal']) / 3 and int(p1[0]['n_units_excluded']) >= 1 and labs['excluded_unplaced_scaffold'] == 2 and labs['excluded_unknown_end'] > 0
      and 'spatial association' in p1[0]['wording'] and 'locus' in p1[0]['unit'] and p1[0]['family_membership'] == 'in the family',
      f"E1 mirror repeat: {p1[0]['n_units_end_proximal']} end-proximal vs {p1[0]['n_units_internal']} internal loci ({p1[0]['n_copies_end_proximal']} / {p1[0]['n_copies_internal']} copies), means {p1[0]['mean_end_proximal']} vs {p1[0]['mean_internal']}, Cliff's delta {p1[0]['cliffs_delta']}, "
      f"P {p1[0]['P_empirical_two_sided']} ({p1[0]['permutations']} draws, strata {p1[0]['strata']}), q {p1[0]['q_BH']}; resolution: m = {RS[0]['tests_m']}, {RS[0]['what_BH_can_certify'][:70]}; labels {dict(labs)}; {t_ends:.0f} s")
prim_ok, left = NB.family_tracks(); ir = prim(lid['E2'], 'IR_gfa') + prim(lid['E1'], 'IR_gfa'); dupl = [r for r in PRIM if r['track'] == 'IM_G4H_w25_Crich_ge1.2']; nest = [r for r in PRIM if r['track'] == 'G4H_w25_ge1.5']; sub = [r for r in AS if r['track'] in ('IR_gfa_cruciform', 'MR_gfa_triplex', 'MR_gfa_triplex_arm', 'G4_Grun_rule_unsplit')]
out_rows = [r for r in AS if r['track'] in MV and not r['bh_family']]; hdr = open(f'{OUT}/nonB_chromosome_end_association.tsv', encoding='utf-8').read(30000)
check('E2 the test family holds only primary tracks that pass their cells; failing, duplicate, nested-threshold and subset tracks carry a P but no q and no call (NEG-); family written in the header',
      FAMT and set(FAMT) <= {t for t in prim_ok if MV[t] == 'VALIDATED'} and 'MR_gfa' in FAMT and MV['IR_gfa'] == 'FAILED_VALIDATION' and 'IR_gfa' not in FAMT and ir and all(r['call'] in ('no_call_(descriptive_row)', 'not_tested') for r in ir)
      and all(r['call'] != 'association_called' and r['q_BH'] == '' and r['status'] != 'SUPPORTED_PROVISIONAL' for r in out_rows) and dupl and all('duplicate_of' in r['family_membership'] for r in dupl if r['status'] != 'NOT_TESTED')
      and nest and all('nested_threshold_of' in r['family_membership'] or 'not in the family' in r['family_membership'] for r in nest if r['status'] != 'NOT_TESTED') and sub and all(not r['bh_family'] for r in sub)
      and any(r['P_empirical_two_sided'] for r in out_rows) and 'TEST FAMILY (BH per genome)' in hdr and NB.FAILS_TEXT in hdr and not any(r['track'].startswith(('DR_', 'STR_')) for r in AS),
      f"family tracks {FAMT}; {len(out_rows)} descriptive rows of {len({r['track'] for r in out_rows})} tracks outside it, e.g. IR_gfa: {ir[0]['family_membership'][:70]}")
# ---- telomeric masking with an array table; no validated table; sensitivity
e4g = [r for r in FX.rd(f'{OUT}/nonB_genomic_candidates.tsv') if r['family_id'] == lid['E4'] and r['track'] == 'G4_Grun_rule' and r['view'].startswith('element_only')]
b0 = f['truth']['blocks'][0]; arr = f'{TMP}/pos/telomere_arrays.tsv'; open(arr, 'w', encoding='utf-8', newline=NL).write(TAB.join(['genome', 'chrom', 'start0', 'end']) + NL + TAB.join(['Tst', b0['chrom'], str(b0['start0']), str(b0['end'])]) + NL)
o5 = f'{TMP}/pos/nonb_arrays'; shutil.copytree(OUT, o5, ignore=shutil.ignore_patterns('_cache')); FX.run('nonb_ends.py', *G, '--nonb', o5, '--telomeres', f['telomeres'], '--telomere-arrays', arr, '--no-shuffles', '--no-windows'); A5 = FX.rd(f'{o5}/nonB_chromosome_end_association.tsv')
m5 = prim(lid['E1'], 'MR_gfa', rows=[r for r in A5 if r['label_basis'].startswith('ends with a validated')])
o3 = f'{TMP}/pos/nonb_notelo'; shutil.copytree(OUT, o3, ignore=shutil.ignore_patterns('_cache')); rc3, out3 = FX.run('nonb_ends.py', *G, '--nonb', o3, '--no-shuffles', '--no-windows'); A3 = FX.rd(f'{o3}/nonB_chromosome_end_association.tsv'); P3 = FX.rd(f'{o3}/nonB_chromosome_position_copies.tsv')
rc4, out4 = FX.run('nonb_ends.py', *G, '--nonb', o3, '--no-shuffles', '--no-windows', '--allow-assembly-ends'); A4 = FX.rd(f'{o3}/nonB_chromosome_end_association.tsv')
s1 = prim(lid['E1'], 'MR_gfa', rows=SENS)
check('E3 telomeric repeat masked (own tract, array table); no validated telomere table = primary comparison NOT RUN with a message; all assembly ends = labelled sensitivity rows, never a call',
      e4g and all(int(r['telomeric_repeat_overlap_bp']) > 0 for r in e4g) and m5 and float(m5[0]['mean_end_proximal']) < float(p1[0]['mean_end_proximal']) and rc3 == 0 and 'comparison is NOT RUN' in out3 and len(A3) == 1 and A3[0]['status'] == 'NOT_TESTED' and len(P3) == len(PO)
      and all(r['distance_to_validated_telomere_boundary_bp'] == '' for r in P3) and not any(r['position_label'] == 'end_proximal' for r in P3) and any(r['position_label'] == 'end_proximal_end_not_validated' for r in P3)
      and len(A4) > 10 and all(r['label_basis'].startswith('SENSITIVITY: ALL ASSEMBLY ENDS') and r['call'] != 'association_called' and not r['bh_family'] for r in A4 if r['track'] != 'ALL')
      and SENS and s1 and int(s1[0]['n_units_end_proximal']) > int(p1[0]['n_units_end_proximal']) and all(r['call'] != 'association_called' and r['status'] != 'SUPPORTED_PROVISIONAL' for r in SENS),
      f"array table over one end locus: mean end-proximal density {p1[0]['mean_end_proximal']} -> {m5[0]['mean_end_proximal'] if m5 else None}; without the boundary table: {out3.strip().splitlines()[0][:100]}; "
      f"sensitivity on all assembly ends: {s1[0]['n_units_end_proximal'] if s1 else None} end-proximal loci against {p1[0]['n_units_end_proximal']} with a validated boundary, call {s1[0]['call'] if s1 else None}")
e4 = [r for r in PO if r['family_id'] == lid['E4'] and r['entity_type'] == 'E_element']; allp = [fnum(r['P_empirical_two_sided']) for r in AS if r['P_empirical_two_sided']]
sh = prim(lid['E1'], 'MR_gfa', 'excess_over_dinucleotide_shuffle'); al = prim(lid['E1'], 'MR_gfa', 'density_all_candidates'); mw = [r for r in MW if r['family_id'] == lid['E1'] and r['track'] == 'MR_gfa']
check('E4 controls written (dinucleotide-shuffle statistic, matched windows, balance); matched windows descriptive; P never below 1 / 500; nothing above SUPPORTED_PROVISIONAL; sensitivity rows never a call',
      sh and sh[0]['call'].startswith('no_call') and al and al[0]['call'].startswith('no_call') and mw and all(r['n_windows'] == '30' and r['window_density_q975'] != '' for r in mw) and min(allp) >= 1 / 500 - 1e-9
      and {r['status'] for r in AS} <= {'SUPPORTED_PROVISIONAL', 'UNRESOLVED', 'NOT_TESTED'} and {r['status'] for r in MW} <= {'UNRESOLVED', 'NOT_TESTED'} and all('DESCRIPTIVE' in r['status_reason'] for r in MW if r['status'] == 'UNRESOLVED')
      and p1[0]['balance_GC_end_vs_internal'] != '' and 'not matched' in p1[0]['matching_achieved'] and e4 and all(int(r['telomeric_repeat_candidate_bp']) > 0 for r in e4),
      f"shuffle-net statistic: means {sh[0]['mean_end_proximal']} vs {sh[0]['mean_internal']}, P {sh[0]['P_empirical_two_sided']}; matched windows of one unit: unit {mw[0]['unit_density']} against {mw[0]['window_density_q025']}-{mw[0]['window_density_q975']} ({mw[0]['unit_against_windows']}, status {mw[0]['status']}); smallest P {min(allp):.4f}")

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} checks passed; {time.time() - T0:.0f} s' + ('' if not nf else f'; FAILED: {[n for n, ok in RES if not ok]}'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
else: print('kept: ' + TMP)
sys.exit(1 if nf else 0)
