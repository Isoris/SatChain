#!/usr/bin/env python3
"""test_step03_config.py (2026-12-03, lane L25): the selected configuration of step 03 is enforced, and `adopt` reuses only equal units.
A small tree (driver, freeze library, the step-03 files of this tree, two toy stages) in a temporary folder; nothing of a real run is touched.
C01 POS- matching record: the run starts; NEG- a stage that does not need it on a config that is not of record is not asked
C02 NEG- another default value      C03 NEG- another switch in the environment / in a stage env      C04 NEG- an altered code file
C05 NEG- no record / no approval / approval of another fingerprint / a value of the record edited / an added option
C06 development run root: only a new folder with DEV in its name; never without --development afterwards; cannot be frozen
C07 launcher lines (step03_config.py env): POS- / NEG- / development marker replaces a switch and changes name and fingerprint
C08 NEG- config of record: every run is asked, also for another stage, also with --no-freeze
C09 adopt: POS- REUSE of an equal unit, done file accepted by `run`; NEG- changed code, changed output, changed input, no freeze, missing done file
C10 defaults of step 03: set when absent, a set value is kept; same values in the record   C11 freeze manifest and receipt carry the record"""
import json, os, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code')
sys.dont_write_bytecode = True; sys.path.insert(0, CODE)
import step03_config as C
T0 = tempfile.mkdtemp(prefix='s03cfg_'); T = os.path.join(T0, 'tree'); n = bad = 0


def ok(what, cond, extra=''):
    global n, bad
    n += 1; bad += not cond; print(('PASS ' if cond else 'FAIL ') + what + ('' if cond else '  | ' + str(extra)[-600:]), flush=True)


def wr(rel, s):
    p = os.path.join(T, rel); os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', encoding='utf-8', newline='\n') as fh: fh.write(s)


def rd(rel): return open(os.path.join(T, rel), encoding='utf-8').read()


def record(approved=True, fp2=None, edit=None, opts=None):
    d = C.code_defaults(os.path.join(T, 'code')); codes = C.code_md5(os.path.join(T, 'code')); fp = C.fingerprint(d['SWITCHES'], d['OPTIONS'], codes); val = dict(d['SWITCHES'], **(edit or {})); o = dict(d['OPTIONS'], **(opts or {}))
    L = [f'name = "L"', f'fingerprint = "{fp}"', '[values]'] + [f'{k} = "{v}"' for k, v in val.items()] + ['[options]'] + [f'{k} = {json.dumps(v)}' for k, v in o.items()]
    L += ['[code_md5]'] + [f'"{k}" = "{v}"' for k, v in codes.items()] + ['[limitations]', 'S6_unresolved = "x"', '[approval]']
    if approved: L += ['approved_by = "author"', 'date = "2026-12-03"', 'source = "test"', f'approved_fingerprint = "{fp2 or fp}"']
    wr('config/selected_configuration.toml', '\n'.join(L) + '\n'); return fp


for f in C.code_defaults(CODE)['FILES'] + C.EXTRA_FILES + ('satchain_v5.py', 'adopt_units.py', 'sc5.py', 'satpaths.py', 'sizerule.py'):
    os.makedirs(os.path.join(T, 'code'), exist_ok=True); shutil.copyfile(os.path.join(CODE, f), os.path.join(T, 'code', f))
for f in ('freeze_lib.py', 'freeze_checklist.py'):
    os.makedirs(os.path.join(T, 'tools'), exist_ok=True); shutil.copyfile(os.path.join(ROOT, 'tools', f), os.path.join(T, 'tools', f))
wr('tests/test_none.py', 'print(1)\n')
wr('code/toy.py', "import os, sys\nfor p in sys.argv[2:]:\n    os.makedirs(os.path.dirname(p), exist_ok=True); open(p, 'w').write(sys.argv[1] + os.environ.get('SATCHAIN_GENOMES', ''))\n    open(p + '.side', 'w').write('side')\n")
wr('config/settings.toml', '[python]\ncmd = "python -B -P -X utf8"\n[paths]\nrun_root = ""\nrelease = "t"\n[freeze]\nconfigs_of_record = ["config/genomes_rec.toml"]\n')
for x in ('genomes.toml', 'genomes_rec.toml'): wr('config/' + x, '[genome.Gar]\nprefix = "x"\n')
STG = ('[[stage]]\nid = "a"\ntitle = "a"\nscope = "genome"\nstate = "wired"\ninputs = ["{root}/in.txt"]\noutputs = ["{run}/a/{g}/a.txt"]\ncmds = [["{py}", "{code}/toy.py", "A", "{run}/a/{g}/a.txt"]]\n\n'
       '[[stage]]\nid = "s3"\ntitle = "s3"\nscope = "genome"\nstate = "wired"\nafter = ["a"]\nselected_configuration = true\ninputs = ["{run}/a/{g}/a.txt"]\noutputs = ["{run}/s3/{g}/s.txt"]\ncmds = [["{py}", "{code}/toy.py", "S", "{run}/s3/{g}/s.txt"]]\n')
wr('dag/stages.toml', STG); wr('in.txt', 'input\n'); fp0 = record()
REC = os.path.join(T, 'config', 'genomes_rec.toml'); k_ = [0]


def drv(*a, run=None, env=None):
    k_[0] += 1; run = run or os.path.join(T0, f'r{k_[0]}')
    e = {k: v for k, v in os.environ.items() if not k.startswith('SATCHAIN_')}; e.update(env or {}); e['PYTHONDONTWRITEBYTECODE'] = '1'
    r = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(T, 'code', 'satchain_v5.py'), *a, '--run-root', run], capture_output=True, text=True, encoding='utf-8', errors='replace', env=e, timeout=120)
    return r.returncode, r.stdout + r.stderr, run


try:
    rc, out, r = drv('run'); ok('POS- C01 matching record: the run starts and runs both stages', rc == 0 and 'selected configuration L' in out and os.path.isfile(os.path.join(r, 's3/Gar/s.txt')), out)
    J = json.load(open([os.path.join(r, 'logs/receipts', f) for f in os.listdir(os.path.join(r, 'logs/receipts')) if f.endswith('.json') and f.startswith('RUN')][0]))
    ok('POS- C11 the run receipt names the configuration and its fingerprint', J['selected_configuration']['fingerprint'] == fp0, J)
    ok('POS- C01 record check of this tree copy passes', not C.check(os.path.join(T, 'code'))[0], C.check(os.path.join(T, 'code'))[0])

    def refused(what, word, *a, env=None):
        rc, out, r = drv(*(a or ('run',)), env=env); ok(what, rc == 11 and word in out and not os.path.exists(r), (rc, out))
    keep = rd('code/step03_defaults.py'); wr('code/step03_defaults.py', keep.replace("'SATCHAIN_TRACT_MISM': '-2'", "'SATCHAIN_TRACT_MISM': '-3'")); assert keep != rd('code/step03_defaults.py')
    refused('NEG- C02 another default value is refused and named, nothing is created', 'switch SATCHAIN_TRACT_MISM: the code would use -3, the approved record says -2')
    wr('code/step03_defaults.py', keep.replace("'sd-big-threads': 1", "'sd-big-threads': 2")); refused('NEG- C02 another default option is refused', 'option sd-big-threads'); wr('code/step03_defaults.py', keep)
    refused('NEG- C03 another switch in the environment is refused', 'the environment of the driver sets SATCHAIN_SEED_ADMIT=direct', env={'SATCHAIN_SEED_ADMIT': 'direct'})
    refused('NEG- C03 a cache of decomposition rows is refused', 'SATCHAIN_SD_CACHE', env={'SATCHAIN_SD_CACHE': 'x'})
    rc, out, r = drv('run', env={'SATCHAIN_SEED_ADMIT': 'tested'}); ok('POS- C03 the approved value in the environment is accepted', rc == 0, out)
    wr('dag/stages.toml', STG + 'env = { SATCHAIN_TRACTS = "0" }\n'); refused('NEG- C03 another switch in a stage env is refused', 'stage s3 env sets SATCHAIN_TRACTS=0'); wr('dag/stages.toml', STG)
    for f in ('seedfix.py', 'sd_fast.py', 'wsl_03_v50.sh', 'step03_config.py'):
        s = rd('code/' + f); wr('code/' + f, s + '\n# altered\n'); refused(f'NEG- C04 altered code file {f} is refused', f'code file {f}'); wr('code/' + f, s)
    s = rd('code/faidx_lite.py'); os.remove(os.path.join(T, 'code/faidx_lite.py')); refused('NEG- C04 a missing code file is refused', 'code file faidx_lite.py: md5 MISSING'); wr('code/faidx_lite.py', s)
    good = rd('config/selected_configuration.toml')
    os.remove(os.path.join(T, 'config/selected_configuration.toml')); refused('NEG- C05 no record is refused', 'no selected-configuration record')
    record(approved=False); refused('NEG- C05 a record without approval is refused', 'no complete approval')
    record(fp2='0' * 64); refused('NEG- C05 an approval of another fingerprint is refused', 'the approval is for fingerprint 0000')
    record(edit={'SATCHAIN_TRACT_XDROP': '12'}); refused('NEG- C05 an edited value of the record is refused', 'the record was edited')
    record(opts={'seed-multiples': True}); refused('NEG- C05 an added option of the record is refused', 'option seed-multiples')
    wr('config/selected_configuration.toml', 'name = \n'); refused('NEG- C05 a record that does not parse is refused', 'does not parse')
    record(approved=False); rc, out, r = drv('run', 'a'); ok('NEG- C01 a stage that does not need it, config not of record: not asked', rc == 0, out)
    refused('NEG- C08 config of record: another stage is asked too', 'no complete approval', 'run', 'a', '--genomes-toml', REC)
    refused('NEG- C08 config of record with --no-freeze is asked too', 'no complete approval', 'run', 'a', '--genomes-toml', REC, '--no-freeze')
    # C06 development
    rc, out, r = drv('run', '--development'); ok('NEG- C06 --development on a folder without DEV in its name is refused', rc == 11 and not os.path.exists(r), out)
    D = os.path.join(T0, 'run_DEV_1'); rc, out, r = drv('run', '--development', run=D); ok('POS- C06 a new DEV root runs with an unapproved record', rc == 0 and os.path.isfile(os.path.join(D, C.MARKER)) and 'NOT enforced' in out, out)
    wr('config/selected_configuration.toml', good); rc, out, r = drv('run', run=D); ok('NEG- C06 the DEV root is refused without --development, also with a good record', rc == 11 and 'can never be a run of record' in out, out)
    rc, out, r = drv('freeze', run=D); ok('NEG- C06 the DEV root cannot be frozen', rc == 11 and 'cannot be frozen' in out and not os.path.exists(os.path.join(D, 'freeze')), out)
    D2 = os.path.join(T0, 'run_DEV_2'); os.makedirs(D2); open(os.path.join(D2, 'x'), 'w').close(); rc, out, r = drv('run', '--development', run=D2); ok('NEG- C06 a DEV folder that holds files and no marker is refused', rc == 11, out)
    # C07 launcher lines
    def env_(*a): p = subprocess.run([sys.executable, '-B', os.path.join(T, 'code', 'step03_config.py'), 'env', *a], capture_output=True, text=True); return p.returncode, p.stdout, p.stderr
    rc, o, e = env_('--run-root', T0); ok('POS- C07 launcher lines: every switch, the options in the order of the gate, name, fingerprint',
        rc == 0 and 'export SATCHAIN_TRACT_ACCEPT="v4"' in o and f'CONFIG_FP="{fp0}"' in o and '--min-array-bp 500 --pool-low --kmer-rescue all --sd-big-threads 1 --edge-fix --split-multiples clear' in o and 'CONFIG_NAME="L"' in o, o + e)
    open(os.path.join(D, C.MARKER), 'a').write('SATCHAIN_TRACTS=0\n'); rc, o, e = env_('--run-root', D); ok('POS- C07 development marker: the switch is replaced, name DEVELOPMENT, another fingerprint', rc == 0 and 'export SATCHAIN_TRACTS="0"' in o and 'CONFIG_NAME="DEVELOPMENT"' in o and fp0 not in o, o + e)
    record(approved=False); rc, o, e = env_('--run-root', T0); ok('NEG- C07 launcher lines are refused without approval (exit 11, no export)', rc == 11 and 'export' not in o, o + e); wr('config/selected_configuration.toml', good)
    # C10 defaults
    p = subprocess.run([sys.executable, '-B', '-c', 'import os,step03_defaults as d;print(os.environ["SATCHAIN_TRACTS"],os.environ["SATCHAIN_SEED_ADMIT"])'], cwd=os.path.join(T, 'code'), capture_output=True, text=True, env={**{k: v for k, v in os.environ.items() if not k.startswith('SATCHAIN_')}, 'SATCHAIN_TRACTS': '0'})
    ok('POS- C10 a set switch is kept, an absent one gets the value of L', p.stdout.split() == ['0', 'tested'], p.stdout + p.stderr)
    s03 = open(os.path.join(CODE, '03_monomer_copies.py'), encoding='utf-8').read(); imp = [l for l in s03.split('\n') if l.startswith(('import ', 'from '))]
    ok('POS- C10 step 03 imports the defaults before every other module', imp[0].startswith('import step03_defaults'), imp[:2])
    if os.path.isfile(os.path.join(ROOT, 'config', 'selected_configuration.toml')):
        pr, R = C.check(CODE); ok('POS- C10 the record of the real tree is complete, approved and equal to its code', not pr, pr)
        ok('POS- C10 the real record names the calibration set, the missing thresholds and S6', R and {'tuned_on_calibration_set', 'no_numeric_thresholds', 'S6_unresolved'} <= set(R['limitations']) and len(R['evidence']) >= 10, R and R.get('limitations'))
    # C09 adopt, C11 freeze
    OLD = os.path.join(T0, 'old'); rc, out, r = drv('freeze', '--genomes-toml', REC, run=OLD); M = json.load(open(os.path.join(OLD, 'freeze', 'FREEZE_CURRENT.json'), encoding='utf-8'))
    ok('POS- C11 the freeze manifest carries the record (name, fingerprint, approval, limitations, check PASS)', rc == 0 and M['selected_configuration']['fingerprint'] == fp0 and M['selected_configuration']['check'] == 'PASS' and M['selected_configuration']['approval']['approved_by'] == 'author' and M['selected_configuration']['limitations'], out)
    rc, out, r = drv('run', 'a', '--genomes-toml', REC, run=OLD); ok('POS- C09 the unit runs in the frozen old root', rc == 0, out)
    NEW = os.path.join(T0, 'new'); A = ('adopt', '--from-run', OLD, '--genomes-toml', REC, '--out-dir', os.path.join(T0, 'ad'))
    rc, out, r = drv(*A, run=NEW); ok('POS- C09 list: REUSE for the equal unit, NOT_DONE for the other, nothing created', rc == 0 and 'REUSE 1' in out and 'NOT_DONE 1' in out and not os.path.exists(NEW), out)
    rc, out, r = drv(*A, '--apply', run=NEW); ok('NEG- C09 --apply without a freeze of the new root is refused', rc == 8 and not os.path.exists(os.path.join(NEW, 'a')), out)
    s = rd('code/toy.py'); wr('code/toy.py', s + '\n#x\n'); rc, out, r = drv(*A, run=NEW); ok('NEG- C09 changed stage code: INVALID', 'INVALID 1' in out and 'changed: code:toy.py' in out, out); wr('code/toy.py', s)
    wr('in.txt', 'inputX'); rc, out, r = drv(*A, run=NEW); ok('NEG- C09 changed input: INVALID', 'INVALID 1' in out and 'changed since the unit ran' in out, out); wr('in.txt', 'input\n')
    of = os.path.join(OLD, 'a/Gar/a.txt'); s = open(of).read(); open(of, 'w').write('tampered'); rc, out, r = drv(*A, run=NEW); ok('NEG- C09 changed output: INVALID', 'INVALID 1' in out and 'output' in out, out); open(of, 'w').write(s)
    rc, out, r = drv('freeze', '--genomes-toml', REC, run=NEW); rc, out, r = drv(*A, '--apply', run=NEW)
    J = json.load(open(os.path.join(NEW, 'logs/done/a.Gar.json'))) if os.path.isfile(os.path.join(NEW, 'logs/done/a.Gar.json')) else {}
    ok('POS- C09 --apply copies output + side file and writes a done file with its origin', rc == 0 and open(os.path.join(NEW, 'a/Gar/a.txt')).read() == s and os.path.isfile(os.path.join(NEW, 'a/Gar/a.txt.side')) and J.get('adopted_from', {}).get('run_root', '').endswith('/old'), out)
    rc, out, r = drv('run', '--genomes-toml', REC, run=NEW); ok('POS- C09 `run` accepts the adopted unit without any option and runs the rest', rc == 0 and 'SKIPPED_DONE 1' in out and 'DONE 1' in out, out)
    s2 = rd('code/toy.py'); wr('code/toy.py', s2 + '\n#x\n'); rc, out, r = drv('run', '--genomes-toml', REC, run=NEW); ok('NEG- C09 the adopted unit is under the freeze like any other', rc == 8, out); wr('code/toy.py', s2)
finally: shutil.rmtree(T0, ignore_errors=True)
print(f'{n - bad} of {n} checks pass'); sys.exit(1 if bad else 0)
