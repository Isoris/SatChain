#!/usr/bin/env python3
"""tests/test_nonb_gates.py (SatChain v5.0, lane F6, 2026-11-30; round F6b): the check gnonb of the non-B lane (nonb_gates.py) on a small
tree with every table of the lane (fixture with 2 chromosomes, junction flank 50 only, control cells at n = 4: test values, stated to
the gate with --control-n 4; nothing here is project data). The gate is a consistency check of the run's own tables against the
code and the settings, not a tamper-proof seal.

  G1  gnonb passes on the tree as the stages wrote it
  G2  the six damaged copies of round F6 each fail the right check: a status above the ceiling, missing coverage rows, a second parameter
      set on one row, a changed control cell, an inflated union (double count), a header without claim tier
  G3  (F6b) the defeats of the independent verifier now FAIL, each built as the verifier built it:
        A4  the failing NEG- rows of a failing track removed AND its validation set to VALIDATED everywhere      -> control_design
        A5  a failing NEG- category diluted by a same-label row 0 / 1000 AND VALIDATED everywhere                 -> control_design
        A6  every cell of a failing track removed AND PROVISIONAL everywhere (the failure erased)                 -> control_design
        A8d one consistent foreign parameter-set id on every row, cell and manifest                               -> parameter_set
        A1d a chromosome-end family row edited against its P (uncalled to called, or called to uncalled)          -> ends
        A9  a junction-spanning candidate relabelled single-feature with a consistent bp_by_feature               -> no_double_count
        A1c a matched-window row raised to SUPPORTED_PROVISIONAL                                                 -> ends
        F1  a candidate of a track that fails its chance control set to SUPPORTED_PROVISIONAL (failed evidence promoted) -> ceiling
        F2  a failing track put into the BH family of the chromosome-end table                                    -> ends
  G4  without --control-n the gate asks for the stage default (25 per cell): this test tree (n = 4) then fails control_design
usage: python -B -P -X utf8 tests/test_nonb_gates.py [--keep]"""
import json, os, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE); sys.path.insert(0, HERE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_nonb_gates_').replace('\\', '/'); KEEP = '--keep' in sys.argv; RES = []
import nonb_common as NB, test_nonb_fixture as FX
TAB = chr(9); NL = chr(10); CN = 4


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


f = FX.build(f'{TMP}/pos', chroms_n=2); OUT = f['out']; G = FX.gargs(f)
FX.run('nonb_scan.py', *G, *FX.largs(f), '--control-n', CN, '--flanks', 50); FX.run('nonb_variants.py', *G, *FX.largs(f), '--sample', 20)
FX.run('nonb_compose.py', *G, '--nonb', OUT, '--cr2', f['cr2'], '--library', f['library'], '--telomeres', f['telomeres']); FX.run('nonb_ends.py', *G, '--nonb', OUT, '--telomeres', f['telomeres'], '--no-shuffles', '--matched-windows', 20)
MV = {t['track']: t['method_validation'] for t in FX.rd(f'{OUT}/nonB_tracks.tsv') if t['implementation_state'] == 'IMPLEMENTED'}; BADT = 'IR_gfa'      # a track that fails its chance control at every n
t1 = time.time(); rc_, out = FX.run('nonb_gates.py', 'gnonb', '--tree', f['root'], '--nonb', OUT, '--control-n', CN, expect=None); tg = time.time() - t1
gj = json.load(open(f"{f['root']}/logs/gate_gnonb.json")) if os.path.exists(f"{f['root']}/logs/gate_gnonb.json") else {}
check('G1 gnonb passes on the fixture tree (all tables of the lane present)', rc_ == 0 and gj.get('result') == 'PASS' and out.count('PASS ') >= 10 and MV[BADT] == 'FAILED_VALIDATION' and 'not a tamper-proof seal' in gj.get('scope', ''),
      (' | '.join(l[:150] for l in out.splitlines() if l.startswith('FAIL'))[:400] or f"{out.count('PASS ')} checks PASS; one gate run {tg:.0f} s; {sum(1 for v in MV.values() if v == 'FAILED_VALIDATION')} tracks fail their cells (INFO)"))


def damaged(name, fn_, extra=()):
    d = f'{TMP}/pos/gate_{name}'; t = f'{d}/epath/nonb'; shutil.copytree(OUT, t, ignore=shutil.ignore_patterns('_cache', 'nonb_examples')); fn_(t)
    # the damaged trees are checked in this process (the same function the stage command calls; G1 above ran it as its own process): about ten process starts fewer keeps the file under its time budget
    import argparse, contextlib, io, nonb_gates
    buf = io.StringIO(); r = 0
    with contextlib.redirect_stdout(buf):
        try: nonb_gates.gnonb(argparse.Namespace(tree=d, nonb=t, control_n=(extra[1] if extra else CN)))
        except SystemExit as e: r = e.code or 0
    return r, [l.split()[1] for l in buf.getvalue().splitlines() if l.startswith('FAIL ')]


def edit(path, fn_):
    """fn_(row dict) -> row | None (drop) | [rows]"""
    L = open(path, encoding='utf-8').read().split(NL); hi = next(i for i, l in enumerate(L) if not l.startswith('#')); cols = L[hi].split(TAB); out = L[:hi + 1]
    for l in L[hi + 1:]:
        if not l: continue
        r2 = fn_(dict(zip(cols, l.split(TAB))))
        for r in ([] if r2 is None else r2 if isinstance(r2, list) else [r2]): out.append(TAB.join(r.get(c, '') for c in cols))
    open(path, 'w', encoding='utf-8', newline=NL).write(NL.join(out) + NL)


def first(pred, change):
    st = {}
    def fn_(r):
        if pred(r) and not st: st['done'] = 1; change(r)
        return r
    return fn_


PRF = 'E_module_nonB_representative_predictions.tsv'; CE = 'nonB_validation_cells.tsv'; EA = 'nonB_chromosome_end_association.tsv'; TABLES = [x for x in os.listdir(OUT) if x.endswith('.tsv')]
def set_mv(t, track, val):
    for x in TABLES: edit(f'{t}/{x}', lambda r: dict(r, method_validation=val) if (r.get('track') == track or r.get('method') == track) and 'method_validation' in r else r)
def strip_claim(t):
    p = f'{t}/E_module_nonB_junction_candidates.tsv'; L = [l for l in open(p, encoding='utf-8') if 'claim tier' not in l]; open(p, 'w', encoding='utf-8', newline=NL).writelines(L)


old = [('ceiling', 'gnonb_ceiling', lambda t: edit(f'{t}/{PRF}', first(lambda r: r['row_type'] == 'candidate', lambda r: r.update(status='SUPPORTED')))),
       ('coverage', 'gnonb_coverage', lambda t: edit(f'{t}/{PRF}', lambda r: None if r['row_type'] == 'coverage' and r['track'] == 'Z_APR_rule' and r['entity_type'] == 'E_element' else r)),
       ('paramset', 'gnonb_parameter_set', lambda t: edit(f'{t}/{PRF}', first(lambda r: r['row_type'] == 'candidate', lambda r: r.update(parameter_set='NONB_PS0.2_deadbeef')))),
       ('cells', 'gnonb_validation_recomputed', lambda t: edit(f'{t}/{CE}', first(lambda r: r['method'] == 'MR_gfa' and r['kind'] == 'POS', lambda r: r.update(called='0')))),
       ('double', 'gnonb_no_double_count', lambda t: edit(f'{t}/{PRF}', first(lambda r: r['row_type'] == 'coverage' and r['n_candidates'] not in ('', '0', '1'), lambda r: r.update(candidate_union_bp=str(int(r['candidate_union_bp']) + 7))))),
       ('claim', 'gnonb_schema', strip_claim)]
# five independent damages share one tree (each hits another check; one gate run instead of five keeps the test file under its time budget); the control-cell damage has its own tree
five = [x for x in old if x[0] != 'cells']; r5, f5 = damaged('five', lambda t: [fn_(t) for _, _, fn_ in five]); rc1, fc1 = damaged('cells', old[3][2])
check('G2 the six damages of round F6 each fail their check (status above the ceiling, missing coverage rows, second parameter set, inflated union, header without claim tier in one tree; changed control cell in another)',
      r5 != 0 and all(want in f5 for _, want, _ in five) and rc1 != 0 and 'gnonb_validation_recomputed' in fc1, f'five damages: FAIL {",".join(x.replace("gnonb_", "") for x in f5)}; changed cell of a passing track: FAIL {",".join(x.replace("gnonb_", "") for x in fc1)}')


def a4(t): edit(f'{t}/{CE}', lambda r: None if r['method'] == BADT and r['kind'] == 'NEG' and r['within_limit'] == 'no' else r); set_mv(t, BADT, 'VALIDATED')
def a5(t): edit(f'{t}/{CE}', lambda r: [r, dict(r, called='0', n='1000', rate='0.0000', within_limit='yes')] if r['method'] == BADT and r['kind'] == 'NEG' and r['within_limit'] == 'no' else r); set_mv(t, BADT, 'VALIDATED')
def a6(t): edit(f'{t}/{CE}', lambda r: None if r['method'] == BADT else r); set_mv(t, BADT, 'PROVISIONAL')
def a8d(t):
    for x in TABLES: edit(f'{t}/{x}', lambda r: dict(r, parameter_set='NONB_PS0.2_deadbeef') if 'parameter_set' in r else dict(r, method_key='NONB_PS0.2_deadbeef') if 'method_key' in r else r)
    m = json.load(open(f'{t}/nonB_manifest.json')); m['parameter_set'] = 'NONB_PS0.2_deadbeef'; json.dump(m, open(f'{t}/nonB_manifest.json', 'w'))
def a1d(t): edit(f'{t}/{EA}', first(lambda r: r.get('bh_family'), lambda r: r.update(q_BH='0.0010', call='association_called', status='SUPPORTED_PROVISIONAL') if r['call'] == 'not_called' else r.update(q_BH='0.9000', call='not_called', status='UNRESOLVED')))
def a9(t):
    def ch(r): fid = r['bp_by_feature'].split(';')[0].rsplit(':', 1)[0]; r.update(junction_spanning='false', spans_features='1', bp_by_feature=f"{fid}:{r['candidate_bp']}")
    edit(f'{t}/{PRF}', first(lambda r: r['row_type'] == 'candidate' and r['junction_spanning'] == 'true', ch))
def a1c(t): edit(f'{t}/nonB_chromosome_end_matched_windows.tsv', first(lambda r: r['status'] == 'UNRESOLVED', lambda r: r.update(status='SUPPORTED_PROVISIONAL')))
def f1(t): edit(f'{t}/{PRF}', first(lambda r: r['row_type'] == 'candidate' and r['track'] == BADT, lambda r: r.update(status='SUPPORTED_PROVISIONAL')))
def f2(t): edit(f'{t}/{EA}', first(lambda r: r['track'] == BADT and r.get('P_empirical_two_sided'), lambda r: r.update(bh_family='Tst | end fraction 0.1 | telomeric_repeat_masked_density', q_BH='0.0100', call='association_called', status='SUPPORTED_PROVISIONAL')))


new = [('A4 failing cells removed + VALIDATED', 'gnonb_control_design', a4), ('A5 diluted 0/1000 + VALIDATED', 'gnonb_control_design', a5), ('A6 all cells removed + PROVISIONAL', 'gnonb_control_design', a6), ('A8d foreign id everywhere', 'gnonb_parameter_set', a8d),
       ('A1d family row against its P', 'gnonb_ends', a1d), ('A9 spanning relabelled', 'gnonb_no_double_count', a9), ('A1c matched-window row promoted', 'gnonb_ends', a1c), ('F1 failing-track candidate promoted', 'gnonb_ceiling', f1), ('F2 failing track in the BH family', 'gnonb_ends', f2)]
has = dict(mw=bool(FX.rd(f'{OUT}/nonB_chromosome_end_matched_windows.tsv')), fam=any(r.get('bh_family') for r in FX.rd(f'{OUT}/{EA}')), badp=any(r['track'] == BADT and r.get('P_empirical_two_sided') for r in FX.rd(f'{OUT}/{EA}')))
# A1d (ends), A9 (no_double_count) and F1 (ceiling) hit three different checks and share one tree; every other defeat has its own tree
combo = [x for x in new if x[0].split()[0] in ('A1d', 'A9', 'F1')]; single = [x for x in new if x not in combo]
rc_, fc_ = damaged('combo', lambda t: [fn_(t) for _, _, fn_ in combo]); res2 = [(n, want, damaged(n.split()[0], fn_)) for n, want, fn_ in single] + [(n, want, (rc_, fc_)) for n, want, _ in combo]
check('G3 the verifier defeats (A4, A5, A6, A8d, A1d, A9, A1c) and two promotions of failed evidence now FAIL the right check', all(has.values()) and all(r != 0 and want in fails for _, want, (r, fails) in res2),
      f'tree holds the rows to damage: {has}; ' + '; '.join(f'{n}: {"FAIL " + ",".join(x.replace("gnonb_", "") for x in fails) if fails else "passed (WRONG)"}' for n, want, (r, fails) in res2))
r4, f4 = damaged('default_n', lambda t: None, extra=('--control-n', 0))
check('G4 without --control-n the gate asks for the stage default of 25 sequences per cell: the n = 4 tree fails control_design', r4 != 0 and f4 == ['gnonb_control_design'], f'FAIL {f4}')

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} checks passed; {time.time() - T0:.0f} s' + ('' if not nf else f'; FAILED: {[n for n, ok in RES if not ok]}'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
else: print('kept: ' + TMP)
sys.exit(1 if nf else 0)
