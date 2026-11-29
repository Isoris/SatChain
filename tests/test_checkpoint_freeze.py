"""tests/test_checkpoint_freeze.py (SatChain v5.0; 2026-12-01, lane DRIVERREQ; request 4 of receipt FREEZE): code/checkpoint.py in and
outside a FROZEN run (the driver sets SATCHAIN_FREEZE_ID for the stages of a run held against a freeze manifest). Synthetic units only.
    python -B -P -X utf8 tests/test_checkpoint_freeze.py
 K01 NEG- outside a frozen run a checkpoint written with other params is moved aside (.stale_1) and the work starts again (unchanged)
 K02 POS- in a frozen run the same mismatch is REFUSED: exit 6, a message that names the checkpoint, the freeze and the differing
     keys; the checkpoint, its params file and its units are untouched; nothing is moved aside
 K03 NEG- in a frozen run a checkpoint with the SAME params resumes (a budget stop + resume inside one freeze works)
 K04 NEG- in a frozen run without any checkpoint the work starts; an explicit fresh=True still moves the old one aside
 K05 POS- a checkpoint without its params file is refused in a frozen run (it cannot be shown to be of this freeze)
 K06 the refusal through a real process: exit code 6 and the message on stderr (what the driver logs for the stage)"""
import hashlib, os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
import checkpoint as CK
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_cpfreeze_'); RES = []


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text and not ok else ''), flush=True)


def md5(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


def make(d, params):
    c = CK.Checkpoint(d, 't', params, quiet=True); c.save('a', [dict(x=1)]); c.save('b', [dict(x=2)]); c._fh.close(); return c


def frozen(fid='FZ_TEST_1'): os.environ['SATCHAIN_FREEZE_ID'] = fid
def unfrozen(): os.environ.pop('SATCHAIN_FREEZE_ID', None)


unfrozen(); os.environ.pop('SATCHAIN_FRESH', None)
d1 = os.path.join(TMP, 'k1'); c = make(d1, dict(code='v1', n=1)); c2 = CK.Checkpoint(d1, 't', dict(code='v2', n=1), quiet=True)
check('NEG- K01 outside a frozen run: mismatch moved aside, work starts again', len(c2) == 0 and os.path.exists(c.path + '.stale_1') and not os.path.exists(c.path))

d2 = os.path.join(TMP, 'k2'); c = make(d2, dict(code='v1', n=1)); before = (md5(c.path), md5(c.ppath), sorted(os.listdir(c.dir))); frozen(); code = None; msg = ''
import contextlib, io
buf = io.StringIO()
try:
    with contextlib.redirect_stderr(buf): CK.Checkpoint(d2, 't', dict(code='v2', n=1), quiet=True)
except SystemExit as e: code = e.code
msg = buf.getvalue(); after = (md5(c.path), md5(c.ppath), sorted(os.listdir(c.dir)))
check('POS- K02 frozen run: mismatch REFUSED with exit 6; message names checkpoint, freeze id and the differing key', code == 6 and 'REFUSED in the frozen run FZ_TEST_1' in msg and c.path in msg and 'differing keys of the fingerprint: code' in msg and 'NOT moved aside' in msg, f'{code} {msg}')
check('POS- K02 nothing changed on disk: units, params file, folder listing identical; no .stale file', before == after and not any('.stale' in x for x in after[2]), f'{before} {after}')

c3 = CK.Checkpoint(d2, 't', dict(code='v1', n=1), quiet=True); ok3 = c3.done('a') and c3.done('b') and len(c3) == 2; c3.save('c', [dict(x=3)]); c3.finish()
check('NEG- K03 frozen run, same params: resumes with its units and goes on', ok3 and [r['x'] for r in CK.Checkpoint(d2, 't', dict(code='v1', n=1), quiet=True).rows()] == [1, 2, 3])

d4 = os.path.join(TMP, 'k4'); c4 = CK.Checkpoint(d4, 't', dict(code='v2'), quiet=True); c4.save('a', 1); c4._fh.close()
c5 = CK.Checkpoint(d4, 't', dict(code='v3'), fresh=True, quiet=True)
check('NEG- K04 frozen run: no checkpoint = a normal start; explicit fresh=True moves the old one aside', len(c5) == 0 and os.path.exists(c4.path + '.stale_1'))

d5 = os.path.join(TMP, 'k5'); c = make(d5, dict(code='v1')); os.remove(c.ppath); code = None; buf = io.StringIO()
try:
    with contextlib.redirect_stderr(buf): CK.Checkpoint(d5, 't', dict(code='v1'), quiet=True)
except SystemExit as e: code = e.code
check('POS- K05 frozen run: units without their params file are refused (not provably of this freeze)', code == 6 and 'no stored fingerprint' in buf.getvalue() and os.path.exists(c.path), f'{code} {buf.getvalue()}')

d6 = os.path.join(TMP, 'k6'); unfrozen(); make(d6, dict(code='v1'))
src = f"import sys; sys.path.insert(0, {CODE!r}); import checkpoint as CK; CK.Checkpoint({d6!r}, 't', dict(code='v2'), quiet=True); print('STARTED')"
p_f = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', '-c', src], capture_output=True, text=True, env=dict(os.environ, SATCHAIN_FREEZE_ID='FZ_TEST_2'))
p_u = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', '-c', src], capture_output=True, text=True, env={k: v for k, v in os.environ.items() if k != 'SATCHAIN_FREEZE_ID'})
check('POS- K06 process in a frozen run: exit 6, message on stderr, work not started; NEG- the same process unfrozen starts (moved aside)', p_f.returncode == 6 and 'REFUSED in the frozen run FZ_TEST_2' in p_f.stderr and 'STARTED' not in p_f.stdout
      and p_u.returncode == 0 and 'STARTED' in p_u.stdout and os.path.exists(os.path.join(d6, '_checkpoint', 't.jsonl.stale_1')), f'{p_f.returncode} {p_f.stderr[-200:]} | {p_u.returncode} {p_u.stderr[-200:]}')

unfrozen(); bad = [n for n, o in RES if not o]
print(f'\n{len(RES) - len(bad)} of {len(RES)} checks passed in {time.time() - T0:.1f} s' + (f'; FAILED: {bad}' if bad else ''))
shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
