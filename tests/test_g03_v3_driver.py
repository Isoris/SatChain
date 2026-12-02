#!/usr/bin/env python3
"""test_g03_v3_driver.py: how satchain_v5.py `run` reads gate exit codes, on the toy tree of test_driver_requests.py (temporary folder, no
freeze flag: the toy config is not of record). Gate exit 0 continues; 12 = REVIEW_REQUIRED: the other command and the other genome of
the gate still run, the stages after it do not, exit 12; a FAIL beside a review wins; 12 of a stage that is no gate is FAILED.
usage: python -B -P -X utf8 tests/test_g03_v3_driver.py"""
import os, sys, json, shutil, subprocess, tempfile
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import test_driver_requests as TD
F = []
def check(n, ok, t=''):
    print('PASS' if ok else 'FAIL', n, '' if ok else t, flush=True); ok or F.append(n)
T = tempfile.mkdtemp(prefix='g03drv_')
try:
    def go(name, rc1, rc2, gate=True):
        d = os.path.join(T, name); TD.build(d, '[]'); w = TD.w
        w(d + '/config/genomes.toml', ''.join(f'[genome.{g}]\nuse = true\nspecies = "toy"\nprefix = "toy_{g}"\n\n' for g in ('G1', 'G2')))
        w(d + '/code/toy_gate.py', "import sys\nopen(sys.argv[2], 'w').write('x')\nsys.exit(int(sys.argv[1]))\n")
        st = lambda **k: '[[stage]]\n' + ''.join(f'{a} = {json.dumps(v)}\n' for a, v in k.items()) + '\n'
        w(d + '/dag/stages.toml', st(id='toyg', title='gate', scope='genome', state='wired', gate=gate, outputs=['{run}/a_{g}'], cmds=[['{py}', '{code}/toy_gate.py', str(rc1), '{run}/a_{g}'], ['{py}', '{code}/toy_gate.py', str(rc2), '{run}/b_{g}']])
          + st(id='later', title='later', scope='global', state='wired', after=['toyg'], outputs=['{run}/later.txt'], cmds=[['{py}', '{code}/stage_ok.py', '{run}/later.txt']]))
        r = subprocess.run(TD.PY + [d + '/code/satchain_v5.py', 'run', '--run-root', d + '/run'], capture_output=True, text=True, encoding='utf-8', errors='replace')
        return r.returncode, {x for x in ('a_G1', 'b_G1', 'a_G2', 'b_G2', 'later.txt') if os.path.exists(f'{d}/run/{x}')}, r.stdout + r.stderr, [x for x in os.listdir(d + '/run/logs/done')]
    rc, f, t, dn = go('ok', 0, 0); check('POS-exit0_continues', rc == 0 and 'later.txt' in f and len(dn) == 3, t[-400:])
    rc, f, t, dn = go('rev', 12, 0); check('POS-review_stops_after_every_row_is_seen', rc == 12 and f == {'a_G1', 'b_G1', 'a_G2', 'b_G2'} and not dn and 'REVIEW_REQUIRED' in t, t[-600:])
    rc, f, t, dn = go('rev2', 0, 12); check('POS-review_of_the_second_command', rc == 12 and 'later.txt' not in f and not dn, t[-400:])
    rc, f, t, dn = go('both', 12, 1); check('NEG-fail_beside_a_review_is_a_fail', rc == 1 and 'later.txt' not in f and 'FAILED (exit 1)' in t, t[-400:])
    rc, f, t, dn = go('fail', 1, 12); check('NEG-fail_stops_at_once', rc == 1 and f == {'a_G1'}, t[-400:])
    rc, f, t, dn = go('nogate', 12, 0, False); check('NEG-12_of_a_stage_that_is_no_gate_is_FAILED', rc == 12 and 'FAILED (exit 12)' in t and 'b_G1' not in f, t[-400:])
finally: shutil.rmtree(T, ignore_errors=True)
print('ALL PASS' if not F else 'FAILED ' + ' '.join(F)); sys.exit(1 if F else 0)
