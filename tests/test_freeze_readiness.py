"""tests of the GO / NO-GO readiness manifest (tools/freeze_lib.py readiness, driver sub-commands readiness / run-tests / freeze), on
the SYNTHETIC toy tree of tests/test_freeze_manifest.py (no pipeline data, no git command that changes state, no WSL):
    python -B -P -X utf8 tests/test_freeze_readiness.py         (1 to 3 minutes, by machine load; TMP decides where the toy tree is built)
 R01 NEG- complete toy tree, frozen, tests run: one row per checklist line (11 + 19) + the AUTHOR_GO row; states only PASS / FAIL /
     NOT_TESTED / AUTHOR; the GO field is EMPTY and no text says GO; inputs line PASS; GO line AUTHOR; lines that need the run
     NOT_TESTED; the real check-config and dry-run outputs are saved and cited; the test status counts on this code digest
 R02 POS- code edited after the tests and the freeze: test status no longer counts, the freeze line FAILS and names the file;
     POS- fixture EMPTY pinned input: the inputs lines FAIL and name the file; `freeze` exits 9 (incomplete) and `run` refuses it
 R03 POS- MISSING pinned input: inputs line, check-config and dry-run FAIL; POS- missing inputs_excluding folder: FAIL, named;
     POS- a checklist file with another number of lines is reported as FAIL
 R04 (2026-12-01) the resources line is judged against 100 GB by default (PROPOSAL, printed); POS- an impossible requirement FAILS;
     NEG- a negative value judges nothing"""
import csv, importlib.util, json, os, re, shutil, subprocess, sys, tempfile, time

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
spec = importlib.util.spec_from_file_location('test_freeze_manifest', os.path.join(HERE, 'test_freeze_manifest.py')); M = importlib.util.module_from_spec(spec); spec.loader.exec_module(M)
ok, w, PY, RES = M.ok, M.w, M.PY, M.RES


def main():
    t_all = time.time()
    T = tempfile.mkdtemp(prefix='satchain_test_ready_'); M.build(T); RUN = os.path.join(T, 'run').replace('\\', '/'); fz = os.path.join(RUN, 'freeze')
    drv_py = os.path.join(T, 'code', 'satchain_v5.py'); deep = os.path.join(T, 'code', 'helper_deep.py'); pin1 = os.path.join(T, 'inputs', 'G1_in.txt')
    def drv(*a):
        r = subprocess.run(PY + [drv_py] + list(a) + ['--run-root', RUN], capture_output=True, text=True, encoding='utf-8', errors='replace')
        return r.returncode, (r.stdout or '') + (r.stderr or '')
    def read(p): return open(p, encoding='utf-8').read()
    CK = os.path.join(T, 'ck'); WC = os.path.join(T, 'wc'); n1 = 'RUN1_PRE_RUN_VALIDATION_CHECKLIST_2026-11-28.md'
    w(os.path.join(CK, n1), '# toy RUN1\n\n' + ''.join(f'- [ ] toy RUN1 requirement {i}\n' for i in range(1, 12)))
    w(os.path.join(CK, 'RUN2_PRODUCTION_READINESS_AND_RELEASE_CHECKLIST_2026-11-28.md'), '# toy RUN2\n' + ''.join(f'\n## {s}. section\n' + ''.join(f'- [ ] toy RUN2 requirement {s}{i}\n' for i in range(1, n + 1)) for s, n in (('A', 5), ('B', 4), ('C', 2), ('D', 8))))
    w(os.path.join(WC, 'AUTHOR_DECISIONS.tsv'), 'decision_id\tdecision_key\ttopic\tstatus\tproposed_choice\nAD102\tSAT_RUN2_GO\tSatChain\topen\t\nAD103\tSAT_CR1\tSatChain\topen\t\nAD117\tSAT_ONCE\tSatChain\tdecided\tonce, at the end\n')
    def ready(*extra):
        rc, out = drv('readiness', '--checklists', CK, '--work-control', WC, *extra); f =[x for x in sorted(os.listdir(fz)) if x.startswith('GO_NOGO_MANIFEST_') and x.endswith('.tsv')][-1]
        return rc, out, {r['line_id']: r for r in csv.DictReader(open(os.path.join(fz, f), encoding='utf-8'), delimiter='\t', quoting=csv.QUOTE_NONE)}, read(os.path.join(fz, f[:-4] + '.md'))

    print('R01 complete toy tree')
    rc, out = drv('run'); ok('setup: the 4 toy units run', rc == 0 and out.count('done in') == 4, out[-500:])
    rc, out = drv('freeze'); ok('setup: freeze, exit 0', rc == 0, out[-500:])
    rc, out = drv('run-tests'); ok('run-tests: the toy test passes, TEST_STATUS written', rc == 0 and any(x.startswith('TEST_STATUS_') for x in os.listdir(fz)), out[-400:])
    rc, out, rows, md = ready()
    ok('one row per checklist line (11 + 19) + the AUTHOR_GO row', rc == 0 and len(rows) == 31 and sum(k.startswith('RUN1.') for k in rows) == 11 and sum(k.startswith('RUN2.') for k in rows) == 19 and 'AUTHOR_GO' in rows, out[-500:] + str(sorted(rows)))
    ok('NEG- states are only PASS / FAIL / NOT_TESTED / AUTHOR; the GO field is empty; no row or text says GO', {r['status'] for r in rows.values()} <= {'PASS', 'FAIL', 'NOT_TESTED', 'AUTHOR'} and 'GO / NO-GO: ______' in md
       and not re.search(r'GO / NO-GO:\s*(GO|NO-GO)\b', md) and rows['AUTHOR_GO']['status'] == 'AUTHOR' and rows['AUTHOR_GO']['checks'] == '' and 'It gives no verdict' in md, md[-400:])
    ok('NEG- complete toy tree: inputs line (RUN2.B3) PASS, GO line (RUN2.C2) AUTHOR, run lines NOT_TESTED', rows['RUN2.B3']['status'] == 'PASS' and rows['RUN2.C2']['status'] == 'AUTHOR' and rows['RUN2.D1']['status'] == 'NOT_TESTED'
       and rows['RUN1.L11']['status'] == 'AUTHOR' and 'AD102 [open]' in rows['RUN2.C2']['decisions'] and 'AD117 [decided]' in rows['RUN2.B1']['decisions'], str({k: (v['status'], v['detail'][:80]) for k, v in rows.items() if k in ('RUN2.B3', 'RUN2.C2', 'RUN2.D1')}))
    ok('evidence files of the real check-config and dry-run calls are written and cited', all(any(x.startswith(p) for x in os.listdir(fz)) for p in ('CHECK_CONFIG_', 'DRY_RUN_', 'INPUTS_STATE_')) and 'CHECK_CONFIG_' in rows['RUN2.B4']['evidence']
       and '4 stage instances, 0 problems' in md, rows['RUN2.B4']['evidence'])
    ok('the test status counts on this code digest; a line with a part no tool checks stays NOT_TESTED', 'tests_all=PASS' in rows['RUN2.C1']['checks'] and rows['RUN2.C1']['status'] == 'NOT_TESTED' and 'benchmark' in rows['RUN2.C1']['detail'], rows['RUN2.C1']['checks'])
    # R04 (2026-12-01, lane DRIVERREQ; coordinator decision 25): the resources line is judged against a default of 100 GB (PROPOSAL, printed)
    print('R04 required free space: default 100 GB (PROPOSAL), override, way back')
    res0 = re.search(r'resources=(\w+)', rows['RUN2.B4']['checks']); free_gb = shutil.disk_usage(os.path.splitdrive(os.path.abspath(RUN))[0] + os.sep).free / 1e9
    ok('default: the line is JUDGED against 100 GB, the value and PROPOSAL are printed', 'required free space on the run-root drive = 100 GB (PROPOSAL default' in out and res0 is not None
       and res0.group(1) == ('PASS' if free_gb >= 100 else 'FAIL'), f'{res0.group(1) if res0 else None} free {free_gb:.0f} GB | {out[-300:]}')
    rc_b, out_b, rows_b, _ = ready('--min-free-gb', '99999999')
    ok('POS- a requirement the drive cannot meet: resources FAIL, the lines that carry it FAIL', 'resources=FAIL' in rows_b['RUN2.B4']['checks'] and rows_b['RUN2.B4']['status'] == 'FAIL' and 'given by the caller' in out_b, rows_b['RUN2.B4']['checks'])
    rc_n, out_n, rows_n, _ = ready('--min-free-gb', '-1')
    ok('NEG- a negative value judges nothing (the behaviour before 2026-12-01): resources NOT_TESTED', 'resources=NOT_TESTED' in rows_n['RUN2.B4']['checks'], rows_n['RUN2.B4']['checks'])

    print('R02 edited code + EMPTY pinned input')
    M_ = read(deep); w(deep, M_.replace('VALUE = 1', 'VALUE = 5')); orig = read(pin1); w(pin1, '')
    rc, out, rows, md = ready()
    ok('POS- code edited after the tests ran: the test status no longer counts (NOT_TESTED)', 'tests_all=NOT_TESTED' in rows['RUN2.C1']['checks'], rows['RUN2.C1']['checks'])
    ok('POS- code edited after the freeze: the freeze line FAILS and names the file', rows['RUN2.C1']['status'] == 'FAIL' and 'code/helper_deep.py' in rows['RUN2.C1']['detail'], rows['RUN2.C1']['detail'])
    ok('POS- fixture EMPTY pinned input: the inputs lines FAIL and name the file', rows['RUN2.B3']['status'] == 'FAIL' and 'G1_in.txt [EMPTY]' in rows['RUN2.B3']['detail'] and rows['RUN1.L07']['status'] == 'FAIL' and '**RUN2.B3**' in md, rows['RUN2.B3']['detail'])
    w(deep, M_); rc, out = drv('freeze'); m2 = json.load(open(os.path.join(fz, 'FREEZE_CURRENT.json'), encoding='utf-8'))
    ok('POS- freeze with an empty pinned input: exit 9, manifest marked incomplete, `run` refuses it (exit 8)', rc == 9 and m2['complete'] is False and drv('run')[0] == 8, out[-400:])

    print('R03 MISSING pinned input, missing inputs_excluding folder, changed checklist')
    os.remove(pin1); os.rmdir(os.path.join(T, 'inputs_excl')); w(os.path.join(CK, n1), '# toy RUN1\n\n' + ''.join(f'- [ ] toy RUN1 requirement {i}\n' for i in range(1, 13)))
    rc, out, rows, md = ready()
    ok('POS- MISSING pinned input: FAIL on the inputs line, check-config and dry-run', rows['RUN2.B3']['status'] == 'FAIL' and 'G1_in.txt [MISSING]' in rows['RUN2.B3']['detail'] and 'check_config=FAIL' in rows['RUN2.B4']['checks'] and 'dry_run=FAIL' in rows['RUN2.B4']['checks'], rows['RUN2.B4']['checks'])
    ok('POS- missing inputs_excluding folder: FAIL, named', 'inputs_excl [MISSING]' in rows['RUN2.B3']['detail'], rows['RUN2.B3']['detail'])
    ok('POS- a checklist file with another number of lines is reported as FAIL (the map must be updated)', rows.get('RUN1.FILE', {}).get('status') == 'FAIL', str(sorted(rows))[:200])
    ok('NEG- still no verdict written', 'GO / NO-GO: ______' in md and {r['status'] for r in rows.values()} <= {'PASS', 'FAIL', 'NOT_TESTED', 'AUTHOR'})

    n = len(RES); bad = n - sum(RES); sec = time.time() - t_all
    print(f'\n{"ALL PASS" if not bad else "FAILED"}: {n - bad} of {n} checks passed in {sec:.0f} s (toy tree {T})')
    if not bad: shutil.rmtree(T, ignore_errors=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
