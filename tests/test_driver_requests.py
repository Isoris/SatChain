"""tests/test_driver_requests.py (SatChain v5.0; 2026-12-01, lane DRIVERREQ): the driver changes asked by receipts WIRING (requests 1, 2)
and FREEZE, and by coordinator decision 25, on a SYNTHETIC toy tree only (a copy of the driver and of the freeze tools + toy stages;
no pipeline data, no git command, no WSL):
    python -B -P -X utf8 tests/test_driver_requests.py          (TMP decides where the toy tree is built)
 D01 POS- a stage env that names keys the driver sets too (PYTHONHASHSEED, SATCHAIN_GENOMES) starts, the stage value is used and said;
     NEG- a stage without env gets the driver's values; stage_environment() never raises on a shared key
 D02 POS- settings [stages] enable switches an optional stage on; NEG- an optional stage not listed stays off;
     NEG- an unknown or a retired id in the list stops the driver (exit 2, named)
 D03 gate stop: POS- the stage with acceptance_exit = 4 is NOT STARTED, its DOWNSTREAM stages are not run and listed with the reason;
     the stages that only FOLLOW it in the file (no `after` edge) still run; exit code 4; receipt + _not_run.tsv hold every stage not run
     NEG- with the acceptance present everything runs, exit 0, nothing listed as not run
 D04 NEG- exit 4 without the stage key, exit 4 of a SECOND command, and a failing stage are hard stops as before: the run ends there
     and the summary lists what was not reached
 D05 config of record: POS- `run` without a freeze is refused (exit 8) before anything is created; NEG- --no-freeze is the way back;
     NEG- a config that is not of record runs unfrozen; POS- with a freeze the run is verified; fallback to freeze_checklist.CONFIG_OF_RECORD
 D06 SATCHAIN_FREEZE_ID reaches the stage in a frozen run and is empty in an unfrozen run"""
import argparse, csv, importlib.util, json, os, shutil, subprocess, sys, tempfile, time

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
PY = [sys.executable, '-B', '-P', '-X', 'utf8']
RES = []


def ok(name, cond, detail=''):
    RES.append(bool(cond)); print(f'  {"PASS" if cond else "FAIL"}  {name}' + (f'   [{detail}]' if detail and not cond else ''), flush=True)


def w(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write(text)


def build(T, enable='["opt_on"]'):
    for sub, names in (('code', ['satchain_v5.py']), ('tools', ['freeze_lib.py', 'freeze_checklist.py', 'freeze_manifest.py'])):
        os.makedirs(os.path.join(T, sub), exist_ok=True)
        for n in names: shutil.copy2(os.path.join(ROOT, sub, n), os.path.join(T, sub, n))
    c = os.path.join(T, 'code')
    for n in ('sc5.py', 'satpaths.py', 'sizerule.py'): w(os.path.join(c, n), f'# stub of {n} for the driver fixture\n')
    w(os.path.join(c, 'stage_env.py'), "import json, os, sys\nK = ('PYTHONHASHSEED', 'SATCHAIN_GENOMES', 'SATCHAIN_ROOT', 'SATCHAIN_FREEZE_ID', 'MYVAR', 'PYTHONIOENCODING')\n"
      "json.dump({k: os.environ.get(k) for k in K}, open(sys.argv[1], 'w'))\n")
    w(os.path.join(c, 'stage_gate.py'), "import os, sys\nif not os.path.isfile(sys.argv[1]):\n    print('NOT STARTED: the acceptance file is absent: ' + sys.argv[1]); sys.exit(4)\nprint('accepted')\n")
    w(os.path.join(c, 'stage_ok.py'), "import sys\nopen(sys.argv[1], 'w').write('ok\\n')\n")
    w(os.path.join(c, 'stage_fail.py'), 'import sys\nsys.exit(3)\n')
    w(os.path.join(T, 'tests', 'test_dummy.py'), "print('dummy ok')\n")
    os.makedirs(os.path.join(T, 'inputs_excl'), exist_ok=True)
    t = T.replace('\\', '/'); py = sys.executable.replace('\\', '/') if ' ' not in sys.executable else 'python'
    w(os.path.join(T, 'config', 'settings.toml'), f'# toy settings\n[python]\ncmd = "{py} -B -P -X utf8"\nmemcap_mb = 0\n\n[paths]\nrun_root = "{t}/run"\n\n[inputs_excluding]\nout = "{t}/inputs_excl"\n\n'
      f'[switches]\nalpha = 1\n\n[stages]\nenable = {enable}\n\n[freeze]\nconfigs_of_record = ["config/genomes_rec.toml"]\n')
    for n in ('genomes.toml', 'genomes_rec.toml'): w(os.path.join(T, 'config', n), '[genome.G1]\nuse = true\nspecies = "toy"\nprefix = "toy_G1"\n\n')
    st = lambda **k: '[[stage]]\n' + ''.join(f'{a} = {json.dumps(v)}\n' for a, v in k.items()) + '\n'
    ok_ = lambda name: [['{py}', '{code}/stage_ok.py', '{run}/' + name + '.txt']]
    # FILE ORDER is deliberate: the stages downstream of the gate come first, the independent ones AFTER them
    w(os.path.join(T, 'dag', 'stages.toml'),
      '[[stage]]\nid = "envs"\ntitle = "toy env"\nscope = "global"\nstate = "wired"\noutputs = ["{run}/envs.json"]\ncmds = [["{py}", "{code}/stage_env.py", "{run}/envs.json"]]\n'
      'env = { PYTHONHASHSEED = "0", SATCHAIN_GENOMES = "X", MYVAR = "v" }\n\n'
      + st(id='envn', title='toy env, no stage env', scope='global', state='wired', outputs=['{run}/envn.json'], cmds=[['{py}', '{code}/stage_env.py', '{run}/envn.json']])
      + st(id='gate', title='toy gated stage', scope='global', state='wired', acceptance_exit=4, outputs=['{run}/gate.txt'], cmds=[['{py}', '{code}/stage_gate.py', '{run}/accept.txt']] + ok_('gate'))
      + st(id='down1', title='toy downstream 1', scope='global', state='wired', after=['gate'], inputs=['{run}/gate.txt'], outputs=['{run}/down1.txt'], cmds=ok_('down1'))
      + st(id='down2', title='toy downstream 2', scope='global', state='wired', after=['down1'], outputs=['{run}/down2.txt'], cmds=ok_('down2'))
      + st(id='indep', title='toy independent stage, after the gate in the FILE only', scope='global', state='wired', outputs=['{run}/indep.txt'], cmds=ok_('indep'))
      + st(id='indep2', title='toy independent 2', scope='global', state='wired', after=['indep'], outputs=['{run}/indep2.txt'], cmds=ok_('indep2'))
      + st(id='opt_on', title='toy optional, on by settings', scope='global', state='optional', outputs=['{run}/opt_on.txt'], cmds=ok_('opt_on'), reason='optional toy')
      + st(id='opt_off', title='toy optional, off', scope='global', state='optional', outputs=['{run}/opt_off.txt'], cmds=ok_('opt_off'), reason='optional toy, not listed')
      + st(id='boom', title='toy failing stage', scope='global', state='optional', cmds=[['{py}', '{code}/stage_fail.py']])
      + st(id='plain4', title='toy stage that exits 4 WITHOUT the key', scope='global', state='optional', cmds=[['{py}', '{code}/stage_gate.py', '{run}/never.txt']])
      + st(id='gate2nd', title='toy stage whose SECOND command exits 4', scope='global', state='optional', acceptance_exit=4, cmds=ok_('gate2nd_first') + [['{py}', '{code}/stage_gate.py', '{run}/never.txt']])
      + st(id='tail', title='toy stage after the failing ones in the file', scope='global', state='optional', outputs=['{run}/tail.txt'], cmds=ok_('tail'))
      + st(id='old', title='toy retired', scope='global', state='retired', reason='retired toy'))


def main():
    t_all = time.time()
    T = tempfile.mkdtemp(prefix='satchain_test_driverreq_'); build(T); RUN = os.path.join(T, 'run').replace('\\', '/')
    drv_py = os.path.join(T, 'code', 'satchain_v5.py'); sett = os.path.join(T, 'config', 'settings.toml')
    def drv(*a, run=RUN):
        r = subprocess.run(PY + [drv_py] + list(a) + (['--run-root', run] if run else []), capture_output=True, text=True, encoding='utf-8', errors='replace')
        return r.returncode, (r.stdout or '') + (r.stderr or '')
    def read(p): return open(p, encoding='utf-8').read()
    def tsv(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t'))
    def receipts(run=RUN):
        d = os.path.join(run, 'logs', 'receipts'); return sorted(os.path.join(d, x) for x in os.listdir(d) if x.startswith('RUN_RECEIPT_') and x.endswith('.json'))
    ex = lambda n, run=RUN: os.path.exists(os.path.join(run, n))

    print('D01 / D02 / D03 default run without the acceptance')
    rc, out = drv('run'); E = json.load(open(os.path.join(RUN, 'envs.json'))) if ex('envs.json') else {}; N = json.load(open(os.path.join(RUN, 'envn.json'))) if ex('envn.json') else {}
    ok('POS- D01 a stage env naming PYTHONHASHSEED and SATCHAIN_GENOMES starts; the stage values are used; the driver says so', E.get('PYTHONHASHSEED') == '0' and E.get('SATCHAIN_GENOMES') == 'X' and E.get('MYVAR') == 'v'
       and E.get('SATCHAIN_ROOT') == RUN and 'the stage env sets PYTHONHASHSEED, SATCHAIN_GENOMES' in out and 'TypeError' not in out, f'{E} | {out[-500:]}')
    ok('NEG- D01 a stage without env gets the driver values (hash seed 0, the genomes of the call) and no stage key', N.get('PYTHONHASHSEED') == '0' and N.get('SATCHAIN_GENOMES') == 'G1' and N.get('MYVAR') is None and N.get('PYTHONIOENCODING') == 'utf-8', str(N))
    spec = importlib.util.spec_from_file_location('toy_driver_req', drv_py); D = importlib.util.module_from_spec(spec); spec.loader.exec_module(D)
    e, both = D.stage_environment({'PATH': 'p', 'PYTHONPATH': 'x'}, {'PYTHONHASHSEED': '0', 'SATCHAIN_ROOT': 'r'}, {'PYTHONHASHSEED': '7', 'A': 'b'})
    ok('POS- D01 stage_environment: shared key never raises, stage value last, PYTHONPATH kept out; NEG- no shared key = none reported', e == {'PATH': 'p', 'PYTHONHASHSEED': '7', 'SATCHAIN_ROOT': 'r', 'A': 'b'} and both == ['PYTHONHASHSEED']
       and D.stage_environment({}, {'K': '1'}, {'A': 'b'}) == ({'K': '1', 'A': 'b'}, []), f'{e} {both}')
    ok('POS- D02 settings [stages] enable = ["opt_on"]: the optional stage ran; NEG- opt_off (not listed) did not', ex('opt_on.txt') and not ex('opt_off.txt'), out[-400:])
    ok('POS- D03 the gated stage is NOT STARTED (exit 4 of its first command); its second command never ran; the call exits 4', rc == 4 and 'gate [all] NOT STARTED (exit 4' in out and not ex('gate.txt') and not ex('logs/done/gate.all.json'), f'rc {rc} | {out[-700:]}')
    ok('POS- D03 stages that only FOLLOW the gate in the file still ran (DAG, not file order)', ex('indep.txt') and ex('indep2.txt') and ex('opt_on.txt') and ex('logs/done/indep2.all.json'), out[-700:])
    ok('POS- D03 the downstream stages were not run and the summary names them with the reason', not ex('down1.txt') and not ex('down2.txt') and 'NOT RUN (NOT_RUN_UPSTREAM): down1 [all], down2 [all]' in out
       and 'upstream stage gate (NOT_STARTED_ACCEPTANCE, exit 4) did not finish in this call' in out and '== run summary: exit 4; 8 planned unit(s)' in out, out[-900:])
    meta = json.load(open(receipts()[-1])); rr = {r['stage']: r for r in tsv(meta['receipt_tsv'])}; nr = {r['stage']: r for r in tsv(meta['not_run_tsv'])}
    ok('POS- D03 receipt: one row per planned unit with its state; _not_run.tsv: downstream + every stage outside the plan, each with a reason',
       {k: v['exit_state'] for k, v in rr.items()} == dict(envs='DONE', envn='DONE', gate='NOT_STARTED_ACCEPTANCE', down1='NOT_RUN_UPSTREAM', down2='NOT_RUN_UPSTREAM', indep='DONE', indep2='DONE', opt_on='DONE')
       and {k: v['state'] for k, v in nr.items()} == dict(down1='NOT_RUN_UPSTREAM', down2='NOT_RUN_UPSTREAM', opt_off='NOT_ENABLED', boom='NOT_ENABLED', plain4='NOT_ENABLED', gate2nd='NOT_ENABLED', tail='NOT_ENABLED', old='NOT_ENABLED')
       and all(v['reason'] for v in nr.values()) and 'optional toy, not listed' in nr['opt_off']['reason'] and 'gate (NOT_STARTED_ACCEPTANCE, exit 4)' in nr['down2']['reason'] and meta['exit_code'] == 4,
       f'{ {k: v["exit_state"] for k, v in rr.items()} } | { {k: v["state"] for k, v in nr.items()} }')
    w(os.path.join(RUN, 'accept.txt'), 'accepted\n'); rc, out = drv('run'); meta = json.load(open(receipts()[-1]))
    ok('NEG- D03 with the acceptance present: gate and its downstream run, the others are skipped as done, exit 0, nothing listed as not run', rc == 0 and ex('gate.txt') and ex('down1.txt') and ex('down2.txt') and out.count('done in') == 3
       and out.count('skipped') == 5 and 'every planned unit was run or was already done' in out and 'NOT RUN (' not in out and meta['exit_states'] == {'SKIPPED_DONE': 5, 'DONE': 3}, f'rc {rc} | {out[-700:]}')

    print('D04 hard stops stay hard stops')
    rc, out = drv('run', 'boom', 'tail')
    ok('NEG- D04 a failing stage ends the run (exit 3); the stage after it in the file is NOT_REACHED and listed', rc == 3 and 'boom [all] FAILED (exit 3)' in out and not ex('tail.txt') and 'NOT RUN (NOT_REACHED): tail [all]' in out
       and 'the run stopped at boom [all] (FAILED, exit 3)' in out, f'rc {rc} | {out[-600:]}')
    nr = {r['stage']: r['state'] for r in tsv(json.load(open(receipts()[-1]))['not_run_tsv'])}
    ok('     _not_run.tsv: tail NOT_REACHED; enabled stages not named are NOT_SELECTED', nr.get('tail') == 'NOT_REACHED' and nr.get('indep') == 'NOT_SELECTED' and nr.get('opt_off') == 'NOT_ENABLED', str(nr))
    rc, out = drv('run', 'plain4', 'tail')
    ok('NEG- D04 exit 4 of a stage WITHOUT acceptance_exit is a failure: the run ends there', rc == 4 and 'plain4 [all] FAILED (exit 4)' in out and 'NOT STARTED (exit 4' not in out and not ex('tail.txt') and 'NOT RUN (NOT_REACHED): tail [all]' in out, f'rc {rc} | {out[-500:]}')
    rc, out = drv('run', 'gate2nd', 'tail')
    ok('NEG- D04 exit 4 of the SECOND command of a gated stage is a failure, not a gate stop', rc == 4 and 'gate2nd [all] FAILED (exit 4)' in out and ex('gate2nd_first.txt') and not ex('tail.txt'), f'rc {rc} | {out[-500:]}')
    rc, out = drv('run', 'tail'); ok('NEG- D04 the same stage runs when nothing stops before it', rc == 0 and ex('tail.txt'), out[-300:])

    print('D02 settings switch: wrong ids')
    keep = read(sett)
    w(sett, keep.replace('enable = ["opt_on"]', 'enable = ["opt_on", "nope"]')); rc1, out1 = drv('list')
    w(sett, keep.replace('enable = ["opt_on"]', 'enable = ["old"]')); rc2, out2 = drv('list')
    w(sett, keep.replace('enable = ["opt_on"]', 'enable = []')); rc3, out3 = drv('list'); w(sett, keep); rc4, out4 = drv('list')
    on = lambda o, sid: [l for l in o.splitlines() if l.startswith(sid + ' ')][0].split()[2]
    ok('NEG- D02 an unknown id and a retired id in [stages] enable stop the driver (exit 2), named', rc1 == 2 and '"nope": no such stage' in out1 and rc2 == 2 and '"old": the stage is retired' in out2, out1[-200:] + out2[-200:])
    ok('NEG- D02 enable = [] leaves the optional stage off; POS- listed: on', rc3 == 0 and on(out3, 'opt_on') == 'no' and rc4 == 0 and on(out4, 'opt_on') == 'yes' and on(out4, 'opt_off') == 'no', out3[-300:])

    print('D05 / D06 config of record')
    REC = os.path.join(T, 'config', 'genomes_rec.toml'); RUNR = os.path.join(T, 'run_rec').replace('\\', '/')
    rc, out = drv('run', 'indep', '--genomes-toml', REC, run=RUNR)
    ok('POS- D05 `run` on a config of record without a freeze: refused (exit 8) before anything is created', rc == 8 and 'is a config of record' in out and 'needs a freeze manifest' in out and not os.path.exists(RUNR), f'rc {rc} | {out[-400:]}')
    rc, out = drv('run', 'indep', 'envn', '--genomes-toml', REC, '--no-freeze', run=RUNR); U = json.load(open(os.path.join(RUNR, 'envn.json'))) if ex('envn.json', RUNR) else {}
    ok('NEG- D05 --no-freeze is the way back; NEG- D06 SATCHAIN_FREEZE_ID is empty in an unfrozen run', rc == 0 and 'NOT FROZEN' in out and ex('indep.txt', RUNR) and U.get('SATCHAIN_FREEZE_ID') == '', f'rc {rc} {U} | {out[-400:]}')
    ok('NEG- D05 a config that is not of record ran unfrozen without --no-freeze (the calls above)', ex('indep.txt') and D.config_of_record({'freeze': {'configs_of_record': ['config/genomes_rec.toml']}}) is False)
    D.GENOMES_TOML = REC; a_ = D.config_of_record({'freeze': {'configs_of_record': ['config/genomes_rec.toml']}}); b_ = D.config_of_record({})
    D.GENOMES_TOML = os.path.join(T, 'config', 'genomes_v102.toml'); c_ = D.config_of_record({}); d_ = D.config_of_record({'freeze': {'configs_of_record': []}})
    ok('POS- D05 config_of_record: the listed config; fallback (key absent) = freeze_checklist.CONFIG_OF_RECORD; NEG- an empty list = none', a_ is True and b_ is False and c_ is True and d_ is False, f'{a_} {b_} {c_} {d_}')
    RUNF = os.path.join(T, 'run_frozen').replace('\\', '/'); rc0, out0 = drv('freeze', '--genomes-toml', REC, run=RUNF)
    fid = json.load(open(os.path.join(RUNF, 'freeze', 'FREEZE_CURRENT.json'), encoding='utf-8')).get('freeze_id') if rc0 == 0 else None
    rc, out = drv('run', 'indep', 'envn', '--genomes-toml', REC, run=RUNF); U = json.load(open(os.path.join(RUNF, 'envn.json'))) if ex('envn.json', RUNF) else {}
    ok('POS- D05 with a freeze manifest the run on the config of record is verified and runs', rc0 == 0 and rc == 0 and 'frozen run: freeze' in out and 'verified' in out and ex('indep.txt', RUNF), f'freeze {rc0} run {rc} | {out0[-300:]} | {out[-400:]}')
    ok('POS- D06 SATCHAIN_FREEZE_ID of the stage = the freeze id of the run', bool(fid) and U.get('SATCHAIN_FREEZE_ID') == fid, f'{fid} {U}')
    w(os.path.join(T, 'code', 'stage_ok.py'), read(os.path.join(T, 'code', 'stage_ok.py')) + '# edited after the freeze\n'); rc, out = drv('run', 'indep2', '--genomes-toml', REC, run=RUNF)
    ok('POS- D05 "valid" freeze: a tree that differs from the freeze is refused (exit 8)', rc == 8 and 'FROZEN RUN REFUSED' in out and 'code/stage_ok.py' in out, f'rc {rc} | {out[-400:]}')

    n = len(RES); bad = n - sum(RES); sec = time.time() - t_all
    print(f'\n{"ALL PASS" if not bad else "FAILED"}: {n - bad} of {n} checks passed in {sec:.0f} s (toy tree {T})')
    if not bad: shutil.rmtree(T, ignore_errors=True)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
