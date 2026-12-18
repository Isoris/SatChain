#!/usr/bin/env python3
"""test_proc_profile.py (2026-12-18): the measurement of CPU, memory and clock time per script, the function profile and the script pins.
Compares the measured CPU with the CPU the processes report about themselves; checks that a measured command gives the same exit code,
the same log and the same files. Toy scripts only; under one minute; needs about 200 MB for the memory check."""
import csv, json, os, re, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); sys.path[:0] = [os.path.join(ROOT, 'code'), HERE]
import proc_profile as PP
import test_freeze_manifest as TF
RES = []


def ok(name, cond, info=''): RES.append(bool(cond)); print(('PASS  ' if cond else 'FAIL  ') + name + ('' if cond else '   <<< ' + str(info)[-900:]), flush=True)
def w(p, t):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', encoding='utf-8', newline='\n') as fh: fh.write(t)
def rd(p):
    with open(p, encoding='utf-8', newline='') as fh: return list(csv.DictReader(fh, delimiter='\t'))


BURN = '''import sys, time
def burn(s):
    e = time.process_time() + s; x = 0
    while time.process_time() < e: x += 1
    return time.process_time()
'''


def main():
    T = tempfile.mkdtemp(prefix='satchain_test_profile_'); py = [sys.executable, '-B', '-X', 'utf8']
    w(f'{T}/one.py', BURN + "burn(1.5); print('cpu', time.process_time()); sys.exit(5)\n")
    w(f'{T}/pool.py', BURN + "from concurrent.futures import ProcessPoolExecutor\nif __name__ == '__main__':\n    with ProcessPoolExecutor(2) as ex: r = list(ex.map(burn, [1.5, 1.5]))\n    print('done')\n")
    w(f'{T}/short.py', "import subprocess, sys\nfor _ in range(6): subprocess.run([sys.executable, '-c', 'import time\\nwhile time.process_time() < .15: pass'])\n")
    w(f'{T}/mem.py', "import time\nb = bytearray(150 * 2 ** 20)\nfor i in range(0, len(b), 4096): b[i] = 1\ntime.sleep(1)\n")
    def run(f, pre=()):
        with open(f'{T}/log.txt', 'w+', encoding='utf-8') as fh: rc, rows = PP.call(py + list(pre) + [f'{T}/{f}'], stdout=fh, stderr=subprocess.STDOUT); fh.seek(0); return rc, rows, fh.read()
    total = lambda rows: next(r for r in rows if r['role'] == 'total'); of = lambda rows, s, role: [r for r in rows if r['script'] == s and r['role'] == role]
    print('P01 one process')
    rc, rows, log = run('one.py'); cpu = float(re.search(r'cpu ([\d.]+)', log).group(1)); t = total(rows)
    ok('exit code passed on', rc == 5 and t['exit_code'] == 5, rows); ok('CPU equals what the script reports about itself (within 0.3 s)', abs(t['cpu_seconds'] - cpu) < .3, (t, cpu))
    ok('the CPU is given to the script', sum(r['cpu_seconds'] for r in of(rows, 'one.py', 'main')) > 1, rows)
    ok('rows add up to the command', abs(sum(r['cpu_seconds'] for r in rows if r['role'] != 'total') - t['cpu_seconds']) < .1, rows)
    print('P02 pool workers')
    rc, rows, log = run('pool.py'); t = total(rows); wk = of(rows, 'pool.py', 'worker')
    ok('CPU of the workers counted (2 x 1.5 s)', rc == 0 and 2.9 <= t['cpu_seconds'] < 5, t); ok('worker CPU given to the parent script, as role worker', wk and wk[0]['cpu_seconds'] > 2, rows)
    print('P03 short children')
    rc, rows, log = run('short.py'); t = total(rows); ok('CPU of ended short children is in the total (6 x 0.15 s)', t['cpu_seconds'] >= .9, rows)
    ok('what sampling did not see is its own row', any(r['script'] == '(not seen by sampling)' for r in rows), rows)
    print('P04 memory and the memory guard')
    rc, rows, log = run('mem.py'); ok('peak memory of the tree: 150 MB block seen', 150 <= total(rows)['peak_rss_mb'] < 260, total(rows))
    with open(f'{T}/g.txt', 'w') as fh: rc, rows = PP.call(py + [os.path.join(ROOT, 'code', 'memguard.py'), '5000', 'x', '--'] + py + [f'{T}/one.py'], stdout=fh, stderr=subprocess.STDOUT)
    ok('under memguard: exit code, and the CPU goes to the script, not to the guard', rc == 5 and of(rows, 'one.py', 'main') and of(rows, 'one.py', 'main')[0]['cpu_seconds'] > 1 and of(rows, 'memguard.py', 'main'), rows)

    print('P05 the driver on a toy tree')
    toy = f'{T}/toy'; os.makedirs(toy); TF.build(toy)
    for f in ('proc_profile.py', 'func_profile.py'): shutil.copy(os.path.join(ROOT, 'code', f), f'{toy}/code/{f}')
    def drv(run_, *a):
        r = subprocess.run(TF.PY + [f'{toy}/code/satchain_v5.py', *a, '--run-root', run_], capture_output=True, text=True, encoding='utf-8', errors='replace'); return r.returncode, r.stdout + r.stderr
    rec = lambda run_, end: rd(sorted(os.path.join(run_, 'logs', 'receipts', x) for x in os.listdir(f'{run_}/logs/receipts') if re.fullmatch(r'RUN_RECEIPT_[\d_]+' + end, x))[-1])
    A, B, C = (f'{toy}/run_{x}' for x in 'abc'); rc, out = drv(A, 'run'); sc = rec(A, r'_scripts\.tsv'); un = rec(A, r'\.tsv')
    ok('every unit has CPU, cores used and peak memory in the receipt', rc == 0 and len(un) == 4 and all(float(r['cpu_seconds']) > 0 and r['cores_used'] and float(r['peak_rss_mb']) > 1 for r in un), (out, un))
    ok('script table: stage_a.py and stage_b.py with the hash of the file that ran', {'stage_a.py', 'stage_b.py'} <= {r['script'] for r in sc} and all(len(r['script_sha256']) == 64 for r in sc if r['script'].startswith('stage_')), sc)
    ok('stage table: CPU total', all(float(r['cpu_seconds_total']) > 0 for r in rec(A, r'_stages\.tsv')))
    with open(f'{A}/logs/done/a.G1.json') as fh: d = json.load(fh)
    ok('done file: seconds and the measured totals', d['seconds'] > 0 and d['measured']['cpu_seconds'] > 0, d)
    rc, out = drv(B, 'run', '--no-profile'); ok('--no-profile: runs, CPU blank and not 0', rc == 0 and all(r['cpu_seconds'] == '' for r in rec(B, r'\.tsv')), out)
    rc, out = drv(C, 'run', '--profile-functions'); fn = os.listdir(f'{C}/logs/functions') if os.path.isdir(f'{C}/logs/functions') else []
    ok('--profile-functions: one table per command, own time of each function', rc == 0 and len(fn) == 4 and all(len(rd(f'{C}/logs/functions/{x}')) > 0 for x in fn), (out, fn))
    def body(d_): return {f: open(os.path.join(d_, f), 'rb').read() for f in sorted(os.listdir(d_)) if f.endswith('.tsv')}
    ok('the outputs of the three runs are byte-identical', body(A) == body(B) == body(C) and len(body(A)) == 4)
    rc, out = drv(A, 'run', 'f'); ok('a failing stage: its exit code and its measurement', rc == 3 and rec(A, r'\.tsv')[-1]['exit_code'] == '3' and rec(A, r'\.tsv')[-1]['cpu_seconds'] != '', out)

    print('P06 script pins')
    pin = TF.PY + [f'{toy}/tools/pin_scripts.py']; shutil.copy(os.path.join(ROOT, 'tools', 'pin_scripts.py'), f'{toy}/tools/pin_scripts.py'); os.makedirs(f'{toy}/docs', exist_ok=True)
    rc, out = drv(A, 'run', '--require-pins'); ok('no pin file: --require-pins refuses (exit 8)', rc == 8 and 'NO_PIN_FILE' in out, out)
    ok('write, then verify: equal', subprocess.run(pin + ['write'], capture_output=True).returncode == 0 and subprocess.run(pin + ['verify'], capture_output=True).returncode == 0)
    rc, out = drv(A, 'run', '--require-pins'); ok('equal pins: the run goes on', rc == 0 and 'EQUAL' in out, out)
    f = f'{toy}/code/unrelated.py'
    with open(f, 'rb') as fh: b = fh.read()
    with open(f, 'wb') as fh: fh.write(b.replace(b'\n', b'\r\n'))
    ok('Windows line ends do not count', subprocess.run(pin + ['verify'], capture_output=True).returncode == 0)
    with open(f, 'wb') as fh: fh.write(b + b'Y = 1\n')
    rc, out = drv(A, 'run'); ok('a changed script is named; without --require-pins the run goes on', rc == 0 and 'CHANGED code/unrelated.py' in out, out)
    rc, out = drv(A, 'run', '--require-pins'); ok('a changed script with --require-pins: refused (exit 8)', rc == 8, out)
    bad = len(RES) - sum(RES); print(f'\n{"ALL PASS" if not bad else "FAILED"}: {sum(RES)} of {len(RES)} checks')
    if not bad: shutil.rmtree(T, ignore_errors=True)
    return int(bool(bad))


if __name__ == '__main__': sys.exit(main())
