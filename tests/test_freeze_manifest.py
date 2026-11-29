"""tests of the freeze tooling (tools/freeze_lib.py, the fingerprint v2 / freeze guard / run receipt of code/satchain_v5.py), on a
SYNTHETIC miniature tree only (a copy of the driver + four toy stages; no pipeline data, no git command that changes state, no WSL):
    python -B -P -X utf8 tests/test_freeze_manifest.py          (1 to 4 minutes, by machine load; TMP decides where the toy tree is built)
 T01 NEG- an unchanged tree: every unit runs once, a second `run` skips all of them
 T02 POS- an edit to a module imported TRANSITIVELY by a stage script makes `run` refuse (exit 6) and names the module; NEG- restored: passes
 T03 POS- a changed config VALUE the stage reads is refused and named; NEG- a comment-only edit of settings.toml passes;
     NEG- a value no file of the stage names does not stale the stage (attribution), yet a FROZEN run refuses it (T06)
 T04 a done file with the old (v1) fingerprint is reported as PRE-FREEZE (not silently taken); a wrong v1 fingerprint is refused
 T05 freeze: manifest .tsv / .json / stage plan written, hashes present, freeze-verify passes; a frozen run refuses PRE-FREEZE done files
 T06 frozen run, POS- (each refused with exit 8 and named): edited imported module; changed config value; new file in code/; changed
     pinned input; an edit made DURING the run (stopped before the next unit). NEG- (each passes): unchanged; comment-only .toml edit;
     input touched (date only); edited test file
 T07 `run --wsl-go` without a freeze manifest is refused before anything is created; --no-freeze is the way back
 T08 run receipt: one row per unit with output hashes, wall seconds, exit state, evidence-status counts; FAILED unit recorded
 T09 (readiness manifest) is in tests/test_freeze_readiness.py (split: one test file stays under 5 minutes on a loaded machine)
 T10 closure: imports followed, a script named in a string constant or a shell line included, a name in a docstring / comment not
 T11 the library uses git only to read (rev-parse, status, diff)"""
import argparse, csv, importlib.util, json, os, re, shutil, subprocess, sys, tempfile, time

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
PY = [sys.executable, '-B', '-P', '-X', 'utf8']
RES = []


def ok(name, cond, detail=''):
    RES.append(bool(cond)); print(f'  {"PASS" if cond else "FAIL"}  {name}' + (f'   [{detail}]' if detail and not cond else ''), flush=True)


def w(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write(text)


def build(T):
    for sub, names in (('code', ['satchain_v5.py']), ('tools', ['freeze_lib.py', 'freeze_checklist.py', 'freeze_manifest.py'])):
        os.makedirs(os.path.join(T, sub), exist_ok=True)
        for n in names: shutil.copy2(os.path.join(ROOT, sub, n), os.path.join(T, sub, n))
    c = os.path.join(T, 'code')
    for n in ('sc5.py', 'satpaths.py', 'sizerule.py'): w(os.path.join(c, n), f'# stub of {n} for the freeze fixture\n')
    w(os.path.join(c, 'stage_a.py'), '"""toy stage a. This docstring names doc_only.py, which must NOT enter the closure"""\n'
      'import os, sys, tomllib\nHERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)\nimport helper_a\n'
      "CALLED = os.path.join(HERE, 'called.py')\nKEY = 'alpha'\n# a comment that names comment_only.py\n"
      "s = tomllib.load(open(os.environ['SATCHAIN_SETTINGS'], 'rb'))\n"
      "with open(sys.argv[2], 'w', newline='\\n') as fh:\n"
      "    fh.write('id\\tvalue\\tevidence_status\\n')\n"
      "    fh.write(f'1\\t{helper_a.value() + s[\"switches\"][KEY]}\\tSUPPORTED\\n2\\t0\\tNOT_TESTED\\n')\n")
    w(os.path.join(c, 'helper_a.py'), 'from helper_deep import VALUE\n\n\ndef value(): return VALUE\n')
    w(os.path.join(c, 'helper_deep.py'), 'VALUE = 1\n')
    for n in ('called.py', 'doc_only.py', 'comment_only.py', 'unrelated.py', 'callee_sh.py'): w(os.path.join(c, n), f'# {n}\nX = 0\n')
    w(os.path.join(c, 'wrap.sh'), '#!/bin/bash\n# names comment_only.py in a comment\npython "$CODE/callee_sh.py"\n')
    w(os.path.join(c, 'stage_b.py'), 'import shutil, sys\nshutil.copyfile(sys.argv[1], sys.argv[2])\n')
    w(os.path.join(c, 'stage_m.py'), "import sys\nopen(sys.argv[1], 'a').write('# edited during the run\\n')\n")
    w(os.path.join(c, 'stage_f.py'), 'import sys\nsys.exit(3)\n')
    w(os.path.join(T, 'tests', 'test_dummy.py'), "print('dummy ok')\n")
    for g in ('G1', 'G2'): w(os.path.join(T, 'inputs', f'{g}_in.txt'), f'pinned input of {g}\n' * 50)
    os.makedirs(os.path.join(T, 'inputs_excl'), exist_ok=True)
    t = T.replace('\\', '/'); py = sys.executable.replace('\\', '/') if ' ' not in sys.executable else 'python'
    w(os.path.join(T, 'config', 'settings.toml'), f'# toy settings\n[python]\ncmd = "{py} -B -P -X utf8"\nmemcap_mb = 0\n\n[paths]\nrun_root = "{t}/run"\n\n'
      f'[inputs_excluding]\nout = "{t}/inputs_excl"\n\n[switches]\nalpha = 1          # read by stage a\nbeta = 2           # read by no stage\n')
    w(os.path.join(T, 'config', 'genomes.toml'), ''.join(f'[genome.{g}]\nuse = true\nspecies = "toy"\nprefix = "toy_{g}"\nin_pinned = "{t}/inputs/{g}_in.txt"\n\n' for g in ('G1', 'G2')))
    st = lambda **k: '[[stage]]\n' + ''.join(f'{a} = {json.dumps(v)}\n' for a, v in k.items()) + '\n'
    w(os.path.join(T, 'dag', 'stages.toml'),
      st(id='a', title='toy a', scope='genome', state='wired', inputs=['{g.in_pinned}'], outputs=['{run}/a_{g}.tsv'], cmds=[['{py}', '{code}/stage_a.py', '{g.in_pinned}', '{run}/a_{g}.tsv']])
      + st(id='b', title='toy b', scope='genome', state='wired', after=['a'], inputs=['{run}/a_{g}.tsv'], outputs=['{run}/b_{g}.tsv'], cmds=[['{py}', '{code}/stage_b.py', '{run}/a_{g}.tsv', '{run}/b_{g}.tsv']])
      + st(id='m', title='toy m: edits the tree during the run', scope='global', state='optional', cmds=[['{py}', '{code}/stage_m.py', '{code}/unrelated.py']])
      + st(id='z', title='toy z', scope='global', state='optional', after=['m'], outputs=['{run}/z.txt'], cmds=[['{py}', '{code}/stage_b.py', '{root}/config/genomes.toml', '{run}/z.txt']])
      + st(id='f', title='toy f: fails', scope='global', state='optional', cmds=[['{py}', '{code}/stage_f.py']])
      + st(id='w', title='toy w: a WSL stage (never started by this test)', scope='global', state='optional', runner='wsl', cmds=[['true']]))


def main():
    t_all = time.time()
    T = tempfile.mkdtemp(prefix='satchain_test_freeze_'); build(T); RUN = os.path.join(T, 'run').replace('\\', '/')
    drv_py = os.path.join(T, 'code', 'satchain_v5.py'); code = os.path.join(T, 'code'); sett = os.path.join(T, 'config', 'settings.toml')
    def drv(*a, run=RUN):
        r = subprocess.run(PY + [drv_py] + list(a) + (['--run-root', run] if run else []), capture_output=True, text=True, encoding='utf-8', errors='replace')
        return r.returncode, (r.stdout or '') + (r.stderr or '')
    def read(p): return open(p, encoding='utf-8').read()
    def edit(p, old, new):
        t = read(p); assert old in t, (p, old); w(p, t.replace(old, new, 1))
    def receipts(): return sorted(x for x in os.listdir(os.path.join(RUN, 'logs', 'receipts')) if re.fullmatch(r'RUN_RECEIPT_[\d_]+\.tsv', x))
    def last_receipt(): return list(csv.DictReader(open(os.path.join(RUN, 'logs', 'receipts', receipts()[-1]), encoding='utf-8'), delimiter='\t'))
    deep = os.path.join(code, 'helper_deep.py')

    print('T01 unchanged tree')
    rc, out = drv('run'); ok('NEG- first run: 4 units done, exit 0', rc == 0 and out.count('done in') == 4 and 'NOT FROZEN' in out, out[-600:])
    rc, out = drv('run'); ok('NEG- second run of the unchanged tree: all 4 skipped, exit 0', rc == 0 and out.count('skipped') == 4 and 'done in' not in out, out[-600:])
    d = json.load(open(os.path.join(RUN, 'logs', 'done', 'a.G1.json')))
    ok('done file: fp_version 2 and parts for the imported modules and the config value', d.get('fp_version') == 2 and 'code:helper_deep.py' in d['fp_parts'] and 'code:helper_a.py' in d['fp_parts']
       and 'config:settings.switches.alpha' in d['fp_parts'] and 'config:genome.G1' in d['fp_parts'] and 'config:settings.switches.beta' not in d['fp_parts'], str(sorted(d.get('fp_parts', {}))))

    print('T02 edit of a transitively imported module')
    edit(deep, 'VALUE = 1', 'VALUE = 5'); rc, out = drv('run')
    ok('POS- edited helper_deep.py (imported by helper_a, imported by stage_a): refused, exit 6', rc == 6, out[-600:])
    ok('POS- the message names the module', 'changed: code:helper_deep.py' in out, out[-600:])
    edit(deep, 'VALUE = 5', 'VALUE = 1'); rc, out = drv('run'); ok('NEG- module restored: passes', rc == 0 and out.count('skipped') == 4, out[-600:])
    edit(os.path.join(code, 'unrelated.py'), 'X = 0', 'X = 9'); rc, out = drv('run')
    ok('NEG- edit of a file no stage loads: not stale without a freeze', rc == 0, out[-400:]); edit(os.path.join(code, 'unrelated.py'), 'X = 9', 'X = 0')

    print('T03 config values')
    edit(sett, 'alpha = 1', 'alpha = 3'); rc, out = drv('run')
    ok('POS- changed value of [switches] alpha (read by stage a): refused, exit 6, named', rc == 6 and 'changed: config:settings.switches.alpha' in out, out[-600:])
    edit(sett, 'alpha = 3', 'alpha = 1')
    edit(sett, '# read by stage a', '# read by stage a; this comment was edited'); edit(sett, '# toy settings', '# toy settings, another comment\n\n')
    rc, out = drv('run'); ok('NEG- comment-only and blank-line edit of settings.toml: passes', rc == 0 and out.count('skipped') == 4, out[-600:])
    edit(sett, 'beta = 2', 'beta = 7'); rc, out = drv('run')
    ok('NEG- value of a key no stage file names (beta): the stage fingerprint does not move', rc == 0 and out.count('skipped') == 4, out[-600:]); edit(sett, 'beta = 7', 'beta = 2')

    print('T04 pre-freeze (v1) done files')
    spec = importlib.util.spec_from_file_location('toy_driver', drv_py); D = importlib.util.module_from_spec(spec); spec.loader.exec_module(D)
    ctx, stages = D.load_all(argparse.Namespace(genomes_toml=None, run_root=RUN, genome=None, with_=None))
    row = [r for r in D.plan(ctx, stages) if r[0]['id'] == 'a' and r[1] == 'G1'][0]
    dp = os.path.join(RUN, 'logs', 'done', 'a.G1.json'); keep = read(dp)
    v1 = dict(stage='a', unit='G1', finished='2026-11-29 12:00:00', minutes=0.0, fingerprint=D.fingerprint(row[0], row[6], row[3], {}), env={}, cmds=row[6])
    w(dp, json.dumps(v1)); rc, out = drv('run')
    ok('old v1 done file: taken, but REPORTED as PRE-FREEZE', rc == 0 and 'PRE-FREEZE' in out and [r for r in last_receipt() if r['stage'] == 'a' and r['unit'] == 'G1'][0]['exit_state'] == 'SKIPPED_PREFREEZE', out[-600:])
    w(dp, json.dumps(dict(v1, fingerprint='0' * 32))); rc, out = drv('run'); ok('v1 done file with another fingerprint: refused, exit 6', rc == 6 and 'pre-freeze' in out, out[-600:])
    w(dp, json.dumps(v1))

    print('T05 freeze')
    rc, out = drv('freeze'); fz = os.path.join(RUN, 'freeze'); cur = os.path.join(fz, 'FREEZE_CURRENT.json')
    ok('freeze: exit 0, manifest files written', rc == 0 and os.path.isfile(cur) and any(x.endswith('.tsv') and x.startswith('FREEZE_MANIFEST_') for x in os.listdir(fz))
       and any(x.startswith('FREEZE_STAGE_PLAN_') for x in os.listdir(fz)), out[-800:])
    man = json.load(open(cur, encoding='utf-8')); by = {r['key']: r for r in man['files']}
    ok('manifest: sha256 of code, test, tool, config, dag files; parsed-values hash of toml', all(len(by[k]['sha256']) == 64 for k in ('code/helper_deep.py', 'tests/test_dummy.py', 'tools/freeze_lib.py', 'config/settings.toml', 'dag/stages.toml'))
       and len(by['config/settings.toml']['values_sha256']) == 64 and man['complete'] is True)
    pin = [r for r in man['files'] if r['class'] == 'input_pinned']
    ok('manifest: the pinned inputs are hashed and required; the stage outputs are PRODUCED_BY_STAGE', len([r for r in pin if r['state'] == 'OK' and len(r['sha256']) == 64 and r['required'] == 'yes']) == 2
       and any(r['state'] == 'DIRECTORY_NOT_HASHED' for r in pin), str([(r['key'], r['state']) for r in pin]))
    ok('manifest: stage plan has the 4 units with commands; git state recorded as read', man['counts']['stage_instances'] == 4 and 'available' in man['git'] and all(p['commands'] for p in man['plan']))
    rc, out = drv('freeze-verify'); ok('NEG- freeze-verify on the unchanged tree: exit 0', rc == 0 and 'equal the freeze' in out, out[-400:])
    rc, out = drv('run'); ok('frozen run + PRE-FREEZE done file: refused, exit 6 (not silently accepted)', rc == 6 and 'frozen run' in out and 'PRE-FREEZE' in out, out[-700:])
    rc, out = drv('run', '--accept-prefreeze'); ok('frozen run + --accept-prefreeze: the way back', rc == 0 and 'PRE-FREEZE' in out, out[-500:])
    w(dp, keep); rc, out = drv('run'); ok('NEG- frozen run of the unchanged tree: verified, all skipped, exit 0', rc == 0 and 'verified' in out and out.count('skipped') == 4, out[-600:])

    print('T06 frozen run: what is refused, what passes')
    edit(deep, 'VALUE = 1', 'VALUE = 5'); rc, out = drv('run')
    ok('POS- edited imported module after the freeze: refused before any unit, exit 8, named', rc == 8 and 'FROZEN RUN REFUSED' in out and 'code/helper_deep.py' in out and 'skipped' not in out, out[-600:])
    rc2, out2 = drv('freeze-verify'); ok('POS- freeze-verify reports the same difference, exit 8', rc2 == 8 and 'CHANGED' in out2 and 'code/helper_deep.py' in out2, out2[-400:])
    edit(deep, 'VALUE = 5', 'VALUE = 1')
    edit(sett, 'beta = 2', 'beta = 7'); rc, out = drv('run')
    ok('POS- changed config value (even one no stage file names): refused, exit 8', rc == 8 and 'config/settings.toml' in out and 'VALUE' in out, out[-600:]); edit(sett, 'beta = 7', 'beta = 2')
    edit(sett, 'this comment was edited', 'this comment was edited twice'); rc, out = drv('run')
    ok('NEG- comment-only edit of settings.toml after the freeze: passes, noted', rc == 0 and 'COMMENT_ONLY' in out, out[-600:])
    w(os.path.join(code, 'new_module.py'), 'X = 1\n'); rc, out = drv('run')
    ok('POS- new file in code/ after the freeze: refused, exit 8', rc == 8 and 'ADDED' in out and 'code/new_module.py' in out, out[-600:]); os.remove(os.path.join(code, 'new_module.py'))
    pin1 = os.path.join(T, 'inputs', 'G1_in.txt'); orig = read(pin1); st0 = os.stat(pin1)
    w(pin1, orig.replace('pinned', 'PINNED', 1)); rc, out = drv('run')
    ok('POS- changed content of a pinned input (same size): refused, exit 8', rc == 8 and 'G1_in.txt' in out and 'CHANGED' in out, out[-600:])
    w(pin1, orig); os.utime(pin1, ns=(st0.st_atime_ns, st0.st_mtime_ns + 5_000_000_000)); rc, out = drv('run', '--rerun-stale')
    ok('NEG- input touched (date only, same content): passes with a note', rc == 0 and 'TOUCHED' in out, out[-600:])
    edit(os.path.join(T, 'tests', 'test_dummy.py'), 'dummy ok', 'dummy ok, edited'); rc, out = drv('run')
    ok('NEG- edited test file after the freeze: the run passes (recorded, not enforced)', rc == 0, out[-500:]); edit(os.path.join(T, 'tests', 'test_dummy.py'), 'dummy ok, edited', 'dummy ok')
    unrel = os.path.join(code, 'unrelated.py'); keep_u = read(unrel); rc, out = drv('run', 'm', 'z')
    ok('POS- code edited DURING the frozen run (by unit m): stopped before the next unit, exit 8', rc == 8 and 'FROZEN RUN STOPPED before z' in out and 'code/unrelated.py' in out and not os.path.exists(os.path.join(RUN, 'z.txt')), out[-700:])
    ok('     receipt row of the stopped unit: FREEZE_REFUSED', [r['exit_state'] for r in last_receipt()] == ['DONE', 'FREEZE_REFUSED'], str(last_receipt()))
    w(unrel, keep_u)

    print('T07 the launch gate')
    RUN2 = os.path.join(T, 'run_other').replace('\\', '/')
    rc, out = drv('run', '--wsl-go', run=RUN2); ok('POS- run --wsl-go without a freeze manifest: refused (exit 8), nothing created', rc == 8 and 'needs a freeze manifest' in out and not os.path.exists(RUN2), out[-500:])
    rc, out = drv('run', 'a', '--wsl-go', '--no-freeze', run=RUN2); ok('NEG- --no-freeze is the way back for a test tree', rc == 0 and out.count('done in') == 2, out[-500:])
    rc, out = drv('run', '--freeze', cur, run=RUN2); ok('POS- a freeze made for another run root is refused, exit 8', rc == 8 and 'OTHER_RUN_ROOT' in out, out[-500:])

    print('T08 run receipt')
    rdir = os.path.join(RUN, 'logs', 'receipts'); first = list(csv.DictReader(open(os.path.join(rdir, receipts()[0]), encoding='utf-8'), delimiter='\t'))
    ok('first run: 4 rows DONE with wall seconds, input and output hashes', len(first) == 4 and all(r['exit_state'] == 'DONE' and len(r['outputs_sha256']) == 64 and len(r['inputs_sha256']) == 64 and float(r['wall_seconds']) > 0 for r in first), str(first[:1]))
    ok('evidence-status counts read from the stage output', all(r['evidence_status_counts'] == 'SUPPORTED=1;NOT_TESTED=1' for r in first if r['stage'] == 'a') and all(r['evidence_status_counts'] == 'SUPPORTED=1;NOT_TESTED=1' for r in first if r['stage'] == 'b'), str([r['evidence_status_counts'] for r in first]))
    base = os.path.join(rdir, receipts()[0][:-4]); files = list(csv.DictReader(open(base + '_files.tsv', encoding='utf-8'), delimiter='\t')); stg = list(csv.DictReader(open(base + '_stages.tsv', encoding='utf-8'), delimiter='\t'))
    meta = json.load(open(base + '.json', encoding='utf-8'))
    ok('files table: every input and output with sha256; stage table: seconds per unit; summary json', len(files) == 8 and all(len(f['sha256']) == 64 for f in files) and len(stg) == 2 and all(float(s['seconds_per_unit_mean']) > 0 and s['n_units'] == '2' for s in stg)
       and meta['exit_states'] == {'DONE': 4} and meta['freeze_id'] == 'NOT_FROZEN' and meta['exit_code'] == 0, str(meta))
    rc, out = drv('run', 'f'); lr = last_receipt()
    ok('a failing unit: exit code passed on, receipt row FAILED with the code', rc == 3 and len(lr) == 1 and lr[0]['exit_state'] == 'FAILED' and lr[0]['exit_code'] == '3' and lr[0]['freeze_id'] == man['freeze_id'], str(lr))

    print('T10 closure of a script')
    spec = importlib.util.spec_from_file_location('freeze_lib_t', os.path.join(ROOT, 'tools', 'freeze_lib.py')); F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
    cl = {os.path.basename(p) for p in F.closure([os.path.join(code, 'stage_a.py')], code)}
    ok('POS- imports followed transitively; a script named in a string constant included', {'stage_a.py', 'helper_a.py', 'helper_deep.py', 'called.py'} <= cl, str(cl))
    ok('NEG- a script named only in a docstring or a comment, and an unrelated file, are not included', not cl & {'doc_only.py', 'comment_only.py', 'unrelated.py'}, str(cl))
    cl = {os.path.basename(p) for p in F.closure([os.path.join(code, 'wrap.sh')], code)}
    ok('shell script: the python script it calls is included, a name in a comment is not', cl == {'wrap.sh', 'callee_sh.py'}, str(cl))
    a = os.path.join(T, 'x1.toml'); b = os.path.join(T, 'x2.toml'); w(a, '[s]\nk = 1\nq = "v"\n'); w(b, '# c\n[s]\nq = "v"   # c\n\nk = 1\n')
    ok('NEG- parsed-values hash ignores comments, blank lines and key order; POS- it sees a value', F.toml_values_sha(a) == F.toml_values_sha(b) and (w(b, '[s]\nk = 2\nq = "v"\n') or F.toml_values_sha(a) != F.toml_values_sha(b)))

    print('T11 git is only read')
    src = read(os.path.join(ROOT, 'tools', 'freeze_lib.py')) + read(os.path.join(ROOT, 'tools', 'freeze_manifest.py'))
    verbs = set(re.findall(r"g\('([a-z\-]+)'", src)) | set(re.findall(r"'-C', root, '([a-z\-]+)'", src))
    ok('git sub-commands used: rev-parse, status, diff only', verbs and verbs <= {'rev-parse', 'status', 'diff'} and not re.search(r"['\"](commit|stash|checkout|reset|add|push|merge|rebase|clean|restore|switch|tag|pull|fetch|apply|am|rm|mv)['\"]", src), str(verbs))

    n = len(RES); bad = n - sum(RES); sec = time.time() - t_all
    print(f'\n{"ALL PASS" if not bad else "FAILED"}: {n - bad} of {n} checks passed in {sec:.0f} s (toy tree {T})')
    if not bad: shutil.rmtree(T, ignore_errors=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
