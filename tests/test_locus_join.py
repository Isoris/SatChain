#!/usr/bin/env python3
"""tests/test_locus_join.py (SatChain v5.0; 2026-11-30, lane WIRING): code/locus_join.py on hand-made tables with KNOWN ANSWERS.
Synthetic fixture only (no run tree, no genome): it shows the join does what it says, it validates nothing on real data.
Genome Syn. merge/locus_objects.tsv: runs R1, R2 -> Syn_LOC000001; R3 -> Syn_LOC000002; R5 listed twice with two loci (ambiguous);
  E copies E1 -> LOC1, E2 -> 'none', E3 -> LOC2; spans M1 -> LOC1, M2 -> 'none'. Run R4 and E copy E9 are NOT in the merge.
  POS- J01 every table written, rows in = rows out, source columns and order unchanged
  POS- J02 run rows carry the locus of the merge (R1, R2 -> LOC1; R3 -> LOC2)
  NEG- J03 a run that is not in the merge keeps a blank locus_id and says not_in_locus_objects (never a guessed locus)
  NEG- J04 an object with locus 'none' -> blank + object_has_no_locus; an id with two loci -> both listed + ambiguous
  POS- J05 View A by locus: famA in 2 distinct loci (3 runs + 1 run without locus), famB in 1
  POS- J06 per-locus E summary: E copies once, span classes kept apart
  NEG- J07 absent locus_objects.tsv -> exit 2 and no table; absent run-family table -> exit 2
  NEG- J08 tables of another run (no run id in the merge) -> exit 2, no final table
usage: python -B -P -X utf8 tests/test_locus_join.py [--keep]"""
import csv, os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code')
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_locjoin_').replace('\\', '/'); KEEP = '--keep' in sys.argv
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; TAB = '\t'


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def wr(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(x) for x in r) + '\n')


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def fixture(root, objects=True):
    L1, L2 = 'Syn_LOC000001', 'Syn_LOC000002'
    if objects:
        wr(f'{root}/merge/locus_objects.tsv', ['genome', 'locus_id', 'layer', 'object_id', 'chrom', 'start0', 'end'],
           [('Syn', L1, 'monomer_run', 'R1', 'c1', 100, 900), ('Syn', L1, 'monomer_run', 'R2', 'c1', 1500, 2500), ('Syn', L2, 'monomer_run', 'R3', 'c1', 90000, 91000),
            ('Syn', L1, 'monomer_run', 'R5', 'c1', 3000, 3100), ('Syn', L2, 'monomer_run', 'R5', 'c1', 3000, 3100), ('Syn', L1, 'class_segment', 'R4', 'c1', 1, 2),
            ('Syn', L1, 'E_element', 'E1', 'c1', 200, 230), ('Syn', 'none', 'E_element', 'E2', 'c1', 50000, 50030), ('Syn', L2, 'E_element', 'E3', 'c1', 90100, 90130),
            ('Syn', L1, 'compound_module', 'M1', 'c1', 150, 400), ('Syn', 'none', 'compound_module', 'M2', 'c1', 50000, 50200), ('Oth', 'Oth_LOC000009', 'monomer_run', 'R1', 'c1', 1, 2)])
    D = f'{root}/run_family/Syn'
    wr(f'{D}/run_satDNA_links.tsv', ['genome', 'chrom', 'run_id', 'family_id', 'within_run_family_union_bp'],
       [('Syn', 'c1', 'R1', 'famA', 800), ('Syn', 'c1', 'R2', 'famA', 600), ('Syn', 'c1', 'R2', 'famB', 400), ('Syn', 'c1', 'R3', 'famA', 1000), ('Syn', 'c1', 'R4', 'famA', 50)], ['Syn: links', 'second comment'])
    wr(f'{D}/run_composition_summary.tsv', ['genome', 'chrom', 'run_id', 'n_families'], [('Syn', 'c1', r, n) for r, n in (('R1', 1), ('R2', 2), ('R3', 1), ('R4', 1), ('R5', 0))])
    wr(f'{D}/run_feature_profiles.tsv', ['genome', 'chrom', 'run_id', 'feature'], [('Syn', 'c1', 'R1', 'motif_tract')])
    wr(f'{D}/satDNA_E_family_locus_counts.tsv', ['genome', 'chrom', 'run_id', 'E_library_id', 'n_copies'], [('Syn', 'c1', 'R1', 'Syn_E_x', 1)])
    wr(f'{D}/satDNA_E_composition_by_locus.tsv', ['genome', 'chrom', 'run_id', 'E_state'], [('Syn', 'c1', r, 'E_detected' if r in ('R1', 'R3') else 'no_E_detected') for r in ('R1', 'R2', 'R3', 'R4', 'R5')])
    wr(f'{D}/satDNA_E_order_profiles.tsv', ['genome', 'run_id', 'E_left', 'E_right'], [])
    wr(f'{D}/satDNA_E_instances.tsv', ['genome', 'E_copy_id', 'E_library_id', 'chrom', 'parent_run_ids'], [('Syn', 'E1', 'Syn_E_x', 'c1', 'R1'), ('Syn', 'E2', 'Syn_E_x', 'c1', ''), ('Syn', 'E3', 'Syn_E_y', 'c1', 'R3;R4'), ('Syn', 'E9', 'Syn_E_y', 'c1', 'R4')])
    wr(f'{D}/candidate_module_spans.tsv', ['genome', 'span_id', 'span_class', 'run_ids'], [('Syn', 'M1', 'supported_module_span', 'R1'), ('Syn', 'M2', 'candidate_module_span', '')])
    return D


def run(root, *extra):
    return subprocess.run(PY + [f'{CODE}/locus_join.py', '--genomes', 'Syn', '--run', root] + list(extra), capture_output=True, text=True)


A = f'{TMP}/A'; src = fixture(A); p = run(A); O = f'{A}/run_family_loci/Syn'
names = ['run_satDNA_links', 'run_composition_summary', 'run_feature_profiles', 'satDNA_E_family_locus_counts', 'satDNA_E_composition_by_locus', 'satDNA_E_order_profiles', 'satDNA_E_instances', 'candidate_module_spans']
ok = p.returncode == 0 and all(os.path.exists(f'{O}/{n}.locus.tsv') for n in names) and os.path.exists(f'{O}/DONE.json')
same = ok and all([{k: v for k, v in r.items() if k in s} for r, s in zip(rd(f'{O}/{n}.locus.tsv'), rd(f'{src}/{n}.tsv'))] == rd(f'{src}/{n}.tsv') for n in names)
aud = rd(f'{O}/locus_join_audit.tsv') if ok else []
check('POS- J01 tables written, rows and source columns unchanged', ok and same and all(a['rows_in'] == a['rows_out'] for a in aud) and len(aud) == 8, (p.stderr or p.stdout).strip()[-200:])
C = {r['run_id']: r for r in rd(f'{O}/run_composition_summary.locus.tsv')} if ok else {}
check('POS- J02 runs carry the locus of the merge', ok and [C[r]['locus_id'] for r in ('R1', 'R2', 'R3')] == ['Syn_LOC000001', 'Syn_LOC000001', 'Syn_LOC000002'] and all(C[r]['locus_join'] == 'joined' for r in ('R1', 'R2', 'R3')))
check('NEG- J03 run absent from the merge: blank locus, said (a class_segment or another genome with the same id is not used)', ok and C['R4']['locus_id'] == '' and C['R4']['locus_join'] == 'not_in_locus_objects')
E = {r['E_copy_id']: r for r in rd(f'{O}/satDNA_E_instances.locus.tsv')} if ok else {}
check('NEG- J04 locus none -> blank; two loci -> both listed, ambiguous; parent-run loci are a separate column', ok and E['E2']['locus_id'] == '' and E['E2']['locus_join'] == 'object_has_no_locus' and C['R5']['locus_join'] == 'ambiguous_in_locus_objects'
      and C['R5']['locus_id'] == 'Syn_LOC000001;Syn_LOC000002' and E['E9']['locus_id'] == '' and E['E9']['parent_run_locus_ids'] == 'NA' and E['E3']['parent_run_locus_ids'] == 'Syn_LOC000002;NA')
V = {r['family_id']: r for r in rd(f'{O}/satDNA_by_locus_summary.tsv')} if ok else {}
check('POS- J05 distinct loci per family', ok and (V['famA']['n_loci'], V['famA']['n_runs'], V['famA']['runs_without_locus']) == ('2', '4', '1') and (V['famB']['n_loci'], V['famB']['n_runs']) == ('1', '1'), str({k: (v['n_loci'], v['n_runs'], v['runs_without_locus']) for k, v in V.items()}))
S = {r['locus_id']: r for r in rd(f'{O}/locus_satDNA_E_summary.tsv')} if ok else {}
check('POS- J06 per-locus E copies once, span classes apart', ok and S['Syn_LOC000001']['n_E_copies'] == '1' and S['Syn_LOC000001']['n_runs'] == '2' and S['Syn_LOC000001']['n_supported_module_span'] == '1' and S['Syn_LOC000002']['n_E_copies'] == '1'
      and 'n_candidate_module_span' not in S['Syn_LOC000001'], str(S.get('Syn_LOC000001')))
B = f'{TMP}/B'; fixture(B, objects=False); p1 = run(B)
Cc = f'{TMP}/C'; d = fixture(Cc); os.remove(f'{d}/satDNA_E_instances.tsv'); p2 = run(Cc)
check('NEG- J07 absent input stops with a message and writes no table', p1.returncode == 2 and 'locus_objects.tsv is absent' in p1.stderr and not os.path.exists(f'{B}/run_family_loci') and p2.returncode == 2 and 'satDNA_E_instances.tsv is absent' in p2.stderr
      and not [f for f in os.listdir(f'{Cc}/run_family_loci/Syn') if f.endswith('.tsv')], (p1.stderr + p2.stderr).strip()[-300:])
Dd = f'{TMP}/D'; fixture(Dd)
wr(f'{Dd}/merge/locus_objects.tsv', ['genome', 'locus_id', 'layer', 'object_id'], [('Syn', 'Syn_LOC000001', 'monomer_run', 'OTHER_RUN_1')]); p3 = run(Dd)
check('NEG- J08 tables of another run: stop, no final table', p3.returncode == 2 and 'not of the same run' in p3.stderr and not [f for f in os.listdir(f'{Dd}/run_family_loci/Syn') if f.endswith('.tsv')], p3.stderr.strip()[-200:])

bad = [n for n, o in RES if not o]
print(f'\n{len(RES) - len(bad)} of {len(RES)} checks passed in {time.time() - T0:.1f} s' + (f'; FAILED: {bad}' if bad else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
