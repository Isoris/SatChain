#!/usr/bin/env python3
"""satchain_v5.py -- the one SatChain v5.0 driver (2026-11-25).

The execution DAG is DATA: dag/stages.toml (stages, their inputs, outputs, commands, scope) and config/genomes.toml +
config/settings.toml (genomes and every path). This file only reads them; it holds no species name and no data path.

usage (Windows, Git Bash or PowerShell):   python -B -P -X utf8 code/satchain_v5.py <command> [options]
  list                      every stage: state (wired / optional / decision / retired / external), scope, done or pending per genome
  dry-run [stages...]       per genome: every input exists on disk or is produced by an earlier enabled stage; prints the commands
  run [stages...]           run the stages (default: every enabled stage) in DAG order; resumable (logs/done/<stage>.<unit>.json)
  dag                       write docs/DAG.mmd, docs/DAG.tsv, docs/DAG_edges.tsv and docs/DAG.html from the same data
  check-config              genomes, missing input files per genome, settings
  freeze                    write FREEZE_MANIFEST_<date>.tsv / .json (sha256 of code, tests, tools, config, dag, every input of record;
                            git state, read only) + the frozen stage plan, into --out-dir (default <run root>/freeze). Never commits
  freeze-verify             compare the tree and the inputs with the freeze manifest (exit 8 on a difference)
  readiness                 real check-config + dry-run + input / freeze / git / test-status checks -> GO_NOGO_MANIFEST_<date>.md / .tsv:
                            one row per RUN1 / RUN2 checklist line (PASS / FAIL / NOT_TESTED / AUTHOR). It lists; the GO is the author's
  adopt                     units finished in another run root (--from-run): verdict per unit (REUSE only when code, config values, commands,
                            environment and the sha256 of every input and output are those of this tree and run root); --apply copies them
  run-tests [patterns...]   run tests/test_*.py one by one (5 minutes each at most) -> TEST_STATUS_<date>.tsv tied to the code digest
options:
  --genome G [G ...]        only these genomes. Joint stages are then SKIPPED (their table holds all genomes) unless named on the command line
  --run-root PATH           overrides settings.run_root
  --with ID [ID ...]        also enable these optional stages for this call
  --force                   rerun stages that are done
  --rerun-stale             rerun a done stage whose fingerprint (scripts, commands, switches, inputs) changed; default is to stop
  --wsl-go                  the author's go for stages that run in WSL (never retried after an error)
  --allow-missing-upstream  run named stages although an upstream stage has no done file in this run root (test trees)
  --jobs N                  run the per-genome units of one stage side by side (python stages only; WSL stages always one at a time)
  --keep-going              dry-run only: do not stop at the first genome with missing inputs (default for dry-run)
  --freeze FILE             the freeze manifest (.json) of this run; default <run root>/freeze/FREEZE_CURRENT.json when it exists.
                            With a freeze, `run` refuses (exit 8) when a file of code/ config/ dag/ (parsed values for .toml: comments
                            do not count), or a frozen input, differs from it; checked at the start and before every unit
  --freeze-deep             re-read every frozen input (default: an input with unchanged size and date is accepted)
  --no-freeze               `run` without a freeze manifest. A freeze is REQUIRED for `run --wsl-go` and (2026-12-01) for every `run` on a
                            config of record (settings.toml [freeze] configs_of_record); this is the way back for test trees
  --accept-prefreeze        in a frozen run, accept done files written before the fingerprint covered imported modules and config values
  --development             run something else than the selected configuration of step 03, ONLY in a development run root (its folder name
                            holds DEV and it is new / empty, or it already holds DEVELOPMENT_RUN_ROOT.txt). A development root can never
                            become the run of record: every run in it without this option is refused, and it cannot be frozen
  --from-run PATH           adopt: the run root whose finished units are examined (it is only read)
  --apply                   adopt: copy the outputs and write the done files (default: list the verdict per unit, write nothing)
  --no-receipt-hash         run receipt without sha256 of inputs / outputs (sizes only)
  --out-dir DIR             freeze / readiness / run-tests: where the manifests are written (default <run root>/freeze)
  --min-free-gb N           readiness: free space the run-root drive must have (default: settings.toml [freeze] min_free_gb = 100,
                            a PROPOSAL, printed with the line; a negative value = nothing is judged)
  --benchmark FILE [...]    readiness: benchmark files to list as evidence of the projected wall time

Template variables in stages.toml: {code} {root} {run} {py} {g} (genome id) {g.<key>} (a key of that genome in genomes.toml)
{out} = <run>/out/<g.prefix>_satellites   {new} = <run>/new03_<g>   {s.<key>} (settings.toml [paths] or [switches])
{nout} = where the N-series stages write: settings.toml [paths] n_out_root when set (an overlay), else <run>
{a} {b} {a.<key>} {b.<key>} in pair stages.  An argument "@each:<text>" in a joint stage expands to one argument per genome.
An input that starts with "?" is optional (reported, never blocking).

Stops of `run` (2026-12-01). A stage with the key `acceptance_exit = N` whose FIRST command exits N is NOT STARTED (the acceptance it
waits for is absent): only its downstream stages (DAG `after`, transitively) are held back, every other stage still runs, and the
call ends with exit N unless another stage fails. A stage with soft_fail = true (the
cross-species layer) that FAILS holds back its downstream stages only (exit code kept). Any other stop ends the run at that stage, as before. In both cases the summary
and <run root>/logs/receipts/RUN_RECEIPT_<id>_not_run.tsv list EVERY stage that was not run with its reason: NOT_RUN_UPSTREAM,
NOT_RUN_STAGE_STOPPED, NOT_REACHED (planned units), NOT_ENABLED, NOT_SELECTED, NO_UNIT (stages outside the plan).
settings.toml [stages] enable = ["id", ...] switches optional stages on for every call (the recorded form of --with).
A stage env key that the driver also sets (PYTHONHASHSEED, SATCHAIN_ROOT, ...) no longer stops the driver: the stage value is used."""
import argparse, datetime, hashlib, json, os, re, shutil, subprocess, sys, time, tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
PATCH_SECTION = 's03_patch'           # settings.toml section of the step-03 patch (2026-12-04, WL45 L13)
STATES =('wired', 'optional', 'decision', 'retired', 'external', 'specified')      # specified (2026-12-17, N-series): registered with its contract, no command yet; never enabled
SCOPES = ('genome', 'joint', 'pair', 'global')


def die(msg, code=2):
    print('!! ' + msg, file=sys.stderr); sys.exit(code)


def load_toml(p):
    with open(p, 'rb') as fh: return tomllib.load(fh)


def step03_config():
    """code/step03_config.py (selected configuration of step 03, 2026-12-03), loaded on first use"""
    import importlib.util
    if 'step03_config' not in sys.modules:
        spec = importlib.util.spec_from_file_location('step03_config', os.path.join(HERE, 'step03_config.py')); m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m); sys.modules['step03_config'] = m
    return sys.modules['step03_config']


def selected_configuration(ctx, stages, only, args):
    """[2026-12-03, author decision: configuration L] the run start check -> summary dict of the record, or None when no stage of this
    tree needs it. Asked for by every run on a config of record and by every run whose plan holds a stage with the key
    selected_configuration = true. Stops with exit 11 (nothing is created) when the record, its approval, the code md5 or a switch differ."""
    need = [s for s in stages if s.get('selected_configuration')]
    if not need: return None
    C = step03_config(); dev = C.is_development(ctx.run); want = getattr(args, 'development', False)
    if want and not dev:
        if 'DEV' not in os.path.basename(os.path.normpath(ctx.run)) or (os.path.isdir(ctx.run) and os.listdir(ctx.run)):
            die(f'--development: {ctx.run} is not a development run root (a NEW or empty folder with DEV in its name, or one that holds {C.MARKER}). Nothing was created.', 11)
        os.makedirs(ctx.run, exist_ok=True)
        with open(os.path.join(ctx.run, C.MARKER), 'w', encoding='utf-8') as fh:
            fh.write(f'# development run root, made {datetime.datetime.now():%F %T}: never a run of record. Lines SATCHAIN_X=value replace switches of step 03.\n')
    if dev and not want: die(f'{ctx.run} is a DEVELOPMENT run root ({C.MARKER}): it can never be a run of record. Give --development, or another run root. Nothing was run.', 11)
    if want:
        print(f'== DEVELOPMENT run root {ctx.run}: the selected configuration is NOT enforced; nothing of it is of record', flush=True); return dict(name='DEVELOPMENT', check='NOT_ENFORCED')
    plan_ids = {r[0]['id'] for r in plan(ctx, stages, only)}
    if not config_of_record(ctx.settings) and not any(s['id'] in plan_ids for s in need): return None
    envs = [('the environment of the driver', dict(os.environ))] + [(f'stage {s["id"]} env', {k: str(v) for k, v in s['env'].items()}) for s in need]
    sm = C.summary(HERE, None, envs)
    if sm['problems']:
        print('!! RUN REFUSED: what step 03 would use is not the approved selected configuration (config/selected_configuration.toml):\n' + '\n'.join('   ' + p for p in sm['problems'])
              + '\n   Nothing was run. Another configuration runs only in a development run root (--development).'); sys.exit(11)
    print(f'== selected configuration {sm["name"]}, fingerprint {sm["fingerprint"][:16]}, approved by {sm["approval"]["approved_by"]} {sm["approval"]["date"]}: verified', flush=True)
    return sm


class Genome:
    def __init__(self, gid, d): self.id = gid; self.d = dict(d); self.d.setdefault('prefix', 'fClaHyb_' + gid)
    def __str__(self): return self.id
    def get(self, k, default=None): return self.d.get(k, default)


class Ctx:
    """everything a template can name"""
    def __init__(self, cfg, settings, run_root):
        self.settings = settings
        self.paths = dict(settings.get('paths', {})); self.switches = dict(settings.get('switches', {}))
        self.run = (run_root or self.paths.get('run_root') or '').replace('\\', '/')
        self.genomes = {k: Genome(k, v) for k, v in cfg.get('genome', {}).items()}
        self.pairs = {k: [tuple(p) for p in v] for k, v in cfg.get('pairs', {}).items()}
        self.py = settings.get('python', {}).get('cmd', 'python -B -E -P -X utf8')
        # [2026-12-04, lane WL45 L13; author decision WL45.RESTART.SCOPE] the step-03 patch is ON for a run root that settings.toml
        # [s03_patch] run_roots names. It is a property of the RUN ROOT, not of a genome: no [genome.<G>] table is edited for it.
        pr = settings.get(PATCH_SECTION, {}).get('run_roots', []) or []
        self.patch_on = bool(self.run) and norm(self.run) in {norm(str(x).replace('\\', '/')) for x in pr}

    def flag(self, name):
        """a run-level switch a stage can wait for (stage key `when`): only the step-03 patch so far"""
        if name == PATCH_SECTION: return self.patch_on
        raise KeyError(f'unknown stage switch "{name}" (stage key when)')

    def lookup(self, key, g=None, a=None, b=None, default=None):
        if default is not None:   # {g.key|default}: the default (may be empty) when the key is not set
            try: v = self.lookup(key, g, a, b)
            except KeyError: return default
            return v if v != '' else default        # an empty value in the config means 'not set' (patch review no. 14)
        if key == 'G': return '{G}'   # a literal {G} that a stage script fills itself
        if key == 'code': return HERE.replace('\\', '/')
        if key == 'root': return ROOT.replace('\\', '/')
        if key == 'run': return self.run
        if key == 'py': return self.py
        if key == 'genomes': return ','.join(self.active)
        for name, obj in (('g', g), ('a', a), ('b', b)):
            if key == name:
                if obj is None: raise KeyError(f'{{{name}}} used outside a {name} context')
                return obj.id
            if key.startswith(name + '.'):
                if obj is None: raise KeyError(f'{{{key}}} used outside a genome context')
                v = obj.get(key[len(name) + 1:])
                if v is None: raise KeyError(f'genome {obj.id} has no "{key[len(name) + 1:]}" in config/genomes.toml')
                return str(v).replace('\\', '/')
        # [2026-12-04, WL45 L13] {s03dir} = the folder of the step-03 tables every later stage reads: <run>/s03_patched when the patch is ON
        # for this run root, else <run>/s03_pristine (written by s03_sat / s03_new and never rewritten). {s03seeds} = the seed table those
        # tables stand for: the fresh table of the patch when it is ON, else '' (the reader then takes the genome key seeds).
        if key == 's03dir': return f'{self.run}/{"s03_patched" if self.patch_on else "s03_pristine"}'
        if key == 's03seeds': return f'{self.run}/s03_patch/{g.id}/seeds_fresh.tsv' if self.patch_on and g is not None else ''
        if key == 'out': return f'{self.run}/out/{g.get("prefix")}_satellites'
        if key == 'new': return f'{self.run}/new03_{g.id}'
        # [2026-12-17, N-series] {nout} = the root the N-series stages WRITE under: settings.toml [paths] n_out_root when set (an overlay beside a
        # read-only run of record; code/n_series/run_overlay.py sets it for one call), else the run root itself.
        if key == 'nout': return str(self.paths.get('n_out_root') or '').replace('\\', '/').rstrip('/') or self.run
        if key.startswith('s.'):
            k = key[2:]
            if k in self.paths: return str(self.paths[k]).replace('\\', '/')
            if k in self.switches: return str(self.switches[k])
            raise KeyError(f'settings.toml has no [paths] or [switches] key "{k}"')
        raise KeyError(f'unknown template variable {{{key}}}')

    def expand(self, text, g=None, a=None, b=None):
        prev = None
        while prev != text:   # values may hold templates themselves ({run} inside a path)
            prev = text
            text = re.sub(r'\{([A-Za-z_][\w.]*)(?:\|([^{}]*))?\}', lambda m: self.lookup(m.group(1), g, a, b, m.group(2)), text)
        return text


GENOMES_TOML = os.path.join(ROOT, 'config', 'genomes.toml')      # --genomes-toml replaces it for one call (2026-11-29: a second genome set, e.g. a corrected assembly, without editing the config of record)


def load_all(args):
    global GENOMES_TOML
    if getattr(args, 'genomes_toml', None):
        GENOMES_TOML = os.path.abspath(args.genomes_toml)
        if not os.path.exists(GENOMES_TOML): die(f'--genomes-toml {GENOMES_TOML} does not exist')
    cfg = load_toml(GENOMES_TOML)
    settings = load_toml(os.path.join(ROOT, 'config', 'settings.toml'))
    dag = load_toml(os.path.join(ROOT, 'dag', 'stages.toml'))
    ctx = Ctx(cfg, settings, getattr(args, 'run_root', None))
    stages = dag.get('stage', [])
    seen = set()
    for s in stages:
        for k in ('id', 'title', 'scope', 'state'):
            if k not in s: die(f'stage {s.get("id", "?")} lacks "{k}" in dag/stages.toml')
        if s['id'] in seen: die(f'duplicate stage id {s["id"]}')
        seen.add(s['id'])
        if s['state'] not in STATES: die(f'stage {s["id"]}: state {s["state"]} not in {STATES}')
        if s['scope'] not in SCOPES: die(f'stage {s["id"]}: scope {s["scope"]} not in {SCOPES}')
        s.setdefault('after', []); s.setdefault('inputs', []); s.setdefault('outputs', []); s.setdefault('updates', [])
        s.setdefault('cmds', []); s.setdefault('env', {}); s.setdefault('enabled', s['state'] == 'wired')
        s.setdefault('runner', 'python'); s.setdefault('group', ''); s.setdefault('reason', ''); s.setdefault('gate', False)
    for s in stages:
        for d in s['after']:
            if d not in seen: die(f'stage {s["id"]}: "after" names unknown stage {d}')
    want = getattr(args, 'genome', None)
    ready = [k for k, g in ctx.genomes.items() if g.get('use', True)]
    ctx.active = list(want) if want else ready   # --genome names a genome explicitly, also one with use = false (to see what it lacks)
    ctx.subset = bool(want) and set(want) != set(ready)
    if want:
        for g in want:
            if g not in ctx.genomes: die(f'genome {g} is not in config/genomes.toml ({", ".join(ctx.genomes)})')
    for sid in getattr(args, 'with_', None) or []:
        hit = [s for s in stages if s['id'] == sid]
        if not hit: die(f'--with {sid}: no such stage')
        if hit[0]['state'] == 'retired': die(f'--with {sid}: the stage is retired ({hit[0]["reason"]})')
        if hit[0]['state'] == 'specified': die(f'--with {sid}: the stage is specified, not implemented ({hit[0]["reason"]})')
        hit[0]['enabled'] = True
    # [2026-12-01, request 2 of receipt WIRING] settings.toml [stages] enable = ["id", ...]: optional / decision stages switched on for
    # every call on this tree (the recorded form of --with; same checks). An empty or absent list changes nothing.
    for sid in settings.get('stages', {}).get('enable', []) or []:
        hit = [s for s in stages if s['id'] == sid]
        if not hit: die(f'config/settings.toml [stages] enable names "{sid}": no such stage in dag/stages.toml')
        if hit[0]['state'] == 'retired': die(f'config/settings.toml [stages] enable names "{sid}": the stage is retired ({hit[0]["reason"]})')
        if hit[0]['state'] == 'specified': die(f'config/settings.toml [stages] enable names "{sid}": the stage is specified, not implemented')
        hit[0]['enabled'] = True; hit[0]['_by_settings'] = True
    return ctx, stages


DRIVER_ENV = ('PYTHONHASHSEED', 'PYTHONIOENCODING', 'PYTHONDONTWRITEBYTECODE', 'SATCHAIN_ROOT', 'SATCHAIN_CONFIG', 'SATCHAIN_SETTINGS', 'SATCHAIN_GENOMES', 'SATCHAIN_FREEZE_ID')


def stage_environment(base, driver, env):
    """[2026-12-01, request 1 of receipt WIRING] the environment of a stage command -> (dict, keys of the stage env that the driver
    also sets). The stage env is merged LAST with update(), so a key named on both sides can never raise (dict(..., **env) raised a
    TypeError before the stage started: found for PYTHONHASHSEED on 2026-11-30). The stage value wins, as written in stages.toml."""
    e = {k: v for k, v in base.items() if k not in ('PYTHONPATH', 'PYTHONHOME', 'PYTHONSTARTUP', 'PYTHONUSERBASE')}   # what -E kept out
    e.update(driver); both = sorted(k for k in env if k in driver)
    e.update(env)
    return e, both


def config_of_record(settings):
    """[2026-12-01, coordinator decision 25] is the genome config of this call a config of record? The list is settings.toml [freeze]
    configs_of_record (paths relative to the tree); when the key is absent: tools/freeze_checklist.py CONFIG_OF_RECORD."""
    lst = settings.get('freeze', {}).get('configs_of_record')
    if lst is None:
        p = os.path.join(ROOT, 'tools', 'freeze_checklist.py'); lst = []
        if os.path.isfile(p):
            m = re.search(r'^CONFIG_OF_RECORD\s*=\s*[\'"]([^\'"]+)[\'"]', open(p, encoding='utf-8').read(), re.M)
            if m: lst = [m.group(1)]
    here = os.path.normcase(os.path.abspath(GENOMES_TOML))
    return any(os.path.normcase(os.path.abspath(os.path.join(ROOT, x))) == here for x in lst)


def pool_of(ctx, s):
    """the genomes of a stage: 'all', a list, 'with:<key>' or 'without:<key>' (genomes that have / lack that key in genomes.toml)"""
    sel = s.get('genomes', 'all')
    if sel == 'all': return list(ctx.active)
    if isinstance(sel, str) and sel.startswith('with:'): return [g for g in ctx.active if ctx.genomes[g].get(sel[5:]) not in (None, '')]
    if isinstance(sel, str) and sel.startswith('without:'): return [g for g in ctx.active if ctx.genomes[g].get(sel[8:]) in (None, '')]
    return [g for g in sel if g in ctx.active]


def units(ctx, s):
    """the instances of a stage: [(unit name, template context)]"""
    if s.get('when') and not ctx.flag(s['when']): return []      # [2026-12-04, WL45 L13] a stage that exists only when a run-level switch is ON (the step-03 patch)
    pool = pool_of(ctx, s)
    if s['scope'] == 'genome': return [(g, dict(g=ctx.genomes[g])) for g in pool]
    if s['scope'] == 'pair':
        return [(f'{a}-{b}', dict(a=ctx.genomes[a], b=ctx.genomes[b])) for a, b in ctx.pairs.get(s.get('pairs', 'rearrangement'), []) if a in ctx.active and b in ctx.active]
    if s['scope'] == 'joint' and ctx.subset and not s.get('_named'):   # a joint table over a subset of the genomes would overwrite the table of all genomes
        return []
    return [('all', {})] if pool or s['scope'] == 'global' else []


def expand_list(ctx, s, items, kw):
    """templates -> strings; '@each:' items repeat over the genomes of a joint stage"""
    out = []
    pool = pool_of(ctx, s)
    for it in items:
        if it.startswith('@each:'):
            out += [ctx.expand(it[6:], g=ctx.genomes[g]) for g in pool]
        elif it.startswith('?@each:'):
            out += ['?' + ctx.expand(it[7:], g=ctx.genomes[g]) for g in pool]
        else:
            out.append(ctx.expand(it, **kw))
    return [x for x in out if x not in ('', '?') and not x.endswith('=')]   # '--flag={g.key|}' with no value is dropped


def topo(stages):
    """order: declared 'after' edges; the file order of stages.toml breaks ties, so the file reads top to bottom as it runs"""
    idx = {s['id']: i for i, s in enumerate(stages)}
    done, order, temp = set(), [], set()
    def visit(s):
        if s['id'] in done: return
        if s['id'] in temp: die(f'cycle in the DAG at stage {s["id"]}')
        temp.add(s['id'])
        for d in sorted(s['after'], key=lambda x: idx[x]): visit(stages[idx[d]])
        temp.discard(s['id']); done.add(s['id']); order.append(s)
    for s in stages: visit(s)
    return order


def ancestors(stages):
    by = {s['id']: s for s in stages}; memo = {}
    def anc(i):
        if i not in memo:
            memo[i] = set()
            for d in by[i]['after']: memo[i] |= {d} | anc(d)
        return memo[i]
    return {s['id']: anc(s['id']) for s in stages}


def norm(p): return os.path.normcase(os.path.normpath(p.lstrip('?')))


def plan(ctx, stages, only=None):
    """[(stage, unit, kw, inputs, outputs, updates, cmds)] for enabled stages, in order"""
    rows = []
    for s in topo(stages):
        if not s['enabled']: continue
        if only and s['id'] not in only: continue
        for u, kw in units(ctx, s):
            try:
                rows.append((s, u, kw, expand_list(ctx, s, s['inputs'], kw), expand_list(ctx, s, s['outputs'], kw),
                             expand_list(ctx, s, s['updates'], kw), [expand_list(ctx, s, c, kw) for c in s['cmds']]))
            except KeyError as e:
                rows.append((s, u, kw, None, [], [], str(e).strip('"\'')))
    return rows


def check(ctx, stages, only=None):
    """the dry-run test: every input exists or is produced by an enabled stage that runs earlier (an ancestor in the DAG)"""
    sub = getattr(ctx, 'subset', False); ctx.subset = False      # producers are looked up over ALL stages, also the joint ones a subset run skips
    full = plan(ctx, stages); ctx.subset = sub
    skipped_joint = {s_['id'] for s_ in stages if s_['scope'] == 'joint' and sub and not s_.get('_named')}
    anc = ancestors(stages)
    producers = {}   # path -> [(stage id, kind)]
    for s, u, kw, ins, outs, ups, cmds in full:
        for p in outs: producers.setdefault(norm(p), []).append((s['id'], 'writes'))
        for p in ups: producers.setdefault(norm(p), []).append((s['id'], 'updates'))
    problems, report = [], []
    for s, u, kw, ins, outs, ups, cmds in full:
        if only and s['id'] not in only: continue
        if s['id'] in skipped_joint: continue
        if ins is None:
            problems.append((s['id'], u, 'CONFIG', cmds)); report.append((s, u, [('CONFIG', cmds, '')], [])); continue
        lines = []
        for p in ins:
            opt = p.startswith('?'); q = norm(p); prods = producers.get(q, [])
            early = [x for x in prods if x[0] in anc[s['id']]]
            late = [x for x in prods if x[0] != s['id'] and x[0] not in anc[s['id']]]
            if early:
                st = 'produced by ' + ', '.join(f'{i} ({k})' for i, k in early)
                if any(i in skipped_joint for i, _ in early) and not os.path.exists(p.lstrip('?')): st += '; NOTE that stage is joint and is skipped with --genome: run it over all genomes first'
                if any(k == 'updates' for _, k in late):   # a later stage rewrites this file: the reader gets the earlier state
                    st += '; NOTE rewritten later by ' + ', '.join(i for i, k in late if k == 'updates')
                lines.append(('ok', p, st))
            elif os.path.exists(p.lstrip('?')):
                lines.append(('ok', p, 'on disk' + (' (input of record)' if not prods else '')))
            elif late:
                lines.append(('ORDER', p, 'produced only by a stage that is not upstream: ' + ', '.join(i for i, _ in late)))
                problems.append((s['id'], u, 'ORDER', p))
            elif opt:
                lines.append(('optional', p, 'absent (optional)'))
            else:
                lines.append(('MISSING', p, 'not on disk and no enabled stage produces it'))
                problems.append((s['id'], u, 'MISSING', p))
        for c in cmds:   # every script the commands name must be in the tree
            for tok in c:
                if tok.replace('\\', '/').startswith(HERE.replace('\\', '/') + '/') and not os.path.exists(tok):
                    lines.append(('NOSCRIPT', tok, 'script not in the v5.0 tree')); problems.append((s['id'], u, 'NOSCRIPT', tok))
        report.append((s, u, lines, cmds))
    return report, problems


UPDATED = {}      # path -> ids of the stages that rewrite it in place (declared 'updates'); filled by cmd_run
ANC = {}          # stage id -> ids of its upstream stages


_FREEZE = []


def proc_profile():
    """code/proc_profile.py, or None when the tree has none (a toy tree of a test): the stage then runs unmeasured"""
    if not os.path.isfile(os.path.join(HERE, 'proc_profile.py')): return None
    if HERE not in sys.path: sys.path.insert(0, HERE)
    import proc_profile as PP
    return PP


def freeze_lib():
    """tools/freeze_lib.py (fingerprint v2, freeze manifest, guard, run receipt, readiness), loaded on first use without touching sys.path"""
    if not _FREEZE:
        p = os.path.join(ROOT, 'tools', 'freeze_lib.py')
        if not os.path.isfile(p): die(f'{p} is missing: the stage fingerprint, the freeze and the run receipt need it')
        import importlib.util
        spec = importlib.util.spec_from_file_location('freeze_lib', p); m = importlib.util.module_from_spec(spec); sys.modules['freeze_lib'] = m
        spec.loader.exec_module(m); _FREEZE.append(m)
    return _FREEZE[0]


def fingerprint2(ctx, s, kw, cmds, ins, env):
    """FINGERPRINT v2 (2026-11-30) of a unit -> (hash, parts). parts = {name: hash}, kept in the done file so that a mismatch names
    what changed. Covered: the commands and the environment; every script of code/ the commands name AND everything of code/ those
    scripts load, transitively (imports, scripts named in string constants; sc5 / satpaths / sizerule always); the config VALUES
    attributed to the stage (tools/freeze_lib.py config_parts: parsed toml, comments never count; the [genome.<G>] tables of the
    unit); the inputs by size and date, with the 'updates' rule of the v1 fingerprint below. NOT covered here: a config key read
    under a computed name, folders, input content (the freeze guard covers the whole config; the run receipt hashes the content)."""
    F = freeze_lib(); here = HERE.replace('\\', '/')
    parts = {'cmd': F.h16(json.dumps(cmds)), 'env': F.h16(json.dumps(env, sort_keys=True))}
    scripts = {tok for c in cmds for tok in c if os.path.isfile(tok) and tok.replace('\\', '/').startswith(here)}
    scripts |= {os.path.join(HERE, core) for core in ('sc5.py', 'satpaths.py', 'sizerule.py')}
    files = F.closure(sorted(scripts), HERE)
    for p in files: parts['code:' + os.path.relpath(p, HERE).replace('\\', '/')] = F.file_info(p, HERE)['sha'][:16]
    gids = [kw[k].id for k in ('g', 'a', 'b') if k in kw] or pool_of(ctx, s)
    parts.update(F.config_parts(ctx.settings, {k: g.d for k, g in ctx.genomes.items()}, ctx.pairs, gids, files, HERE))
    for p in sorted(x.lstrip('?') for x in ins):
        ups = UPDATED.get(norm(p), ())
        if os.path.isfile(p) and not any(u == s['id'] or u not in ANC.get(s['id'], ()) for u in ups):
            st = os.stat(p); parts['input:' + p] = f'{st.st_size}|{int(st.st_mtime)}'
    return 'v2:' + hashlib.sha256(F.canon(parts).encode()).hexdigest()[:32], parts


def fingerprint(s, cmds, ins, env):
    """FINGERPRINT v1 (until 2026-11-29), kept to RECOGNISE old done files: they are reported as PRE-FREEZE, never taken as v2.
    scripts, commands, switches and inputs of a unit. A file that a later stage REWRITES IN PLACE (declared 'updates') is left out
    of the size / date part ONLY for the stage that rewrites it and for stages that are not downstream of that stage (they read the
    state before the rewrite). A stage downstream of the rewriting stage reads the rewritten file, so it stays in its fingerprint:
    when the definitions or the catalogue are rebuilt, their readers are stale (patch review no. 2).
    Also covered: the modules every stage imports (sc5.py, satpaths.py, sizerule.py). NOT covered: other imported modules, values
    a script reads through sc5 from the config (gate baselines, [xsp], centromere BED), folders, and content beyond size and date."""
    h = hashlib.md5()
    for c in cmds:
        h.update(('\x00'.join(c)).encode())
        for tok in c:
            if os.path.isfile(tok) and tok.replace('\\', '/').startswith(HERE.replace('\\', '/')):
                h.update(hashlib.md5(open(tok, 'rb').read()).digest())
    h.update(json.dumps(env, sort_keys=True).encode())
    for core in ('sc5.py', 'satpaths.py', 'sizerule.py'): h.update(hashlib.md5(open(os.path.join(HERE, core), 'rb').read()).digest())
    for p in sorted(x.lstrip('?') for x in ins):
        ups = UPDATED.get(norm(p), ())
        if os.path.isfile(p) and not any(u == s['id'] or u not in ANC.get(s['id'], ()) for u in ups):
            st = os.stat(p); h.update(f'{p}|{st.st_size}|{int(st.st_mtime)}'.encode())
    return h.hexdigest()


def done_path(ctx, s, u): return os.path.join(ctx.run, 'logs', 'done', f'{s["id"]}.{u}.json')


def wslpath(p):
    p = p.replace('\\', '/')
    m = re.match(r'^([A-Za-z]):/(.*)$', p)
    return f'/mnt/{m.group(1).lower()}/{m.group(2)}' if m else p


def cmd_list(ctx, stages, args):
    print(f'run root: {ctx.run or "(not set)"} | genomes: {", ".join(ctx.active)}')
    print(f'{"stage":<22}{"state":<10}{"on":<4}{"scope":<8}{"runner":<8}status / title')
    for s in topo(stages):
        us = units(ctx, s) if s['state'] != 'retired' else []
        st = ' '.join(f'{u}:{"done" if os.path.exists(done_path(ctx, s, u)) else "pending"}' for u, _ in us) if s['enabled'] else ''
        print(f'{s["id"]:<22}{s["state"]:<10}{"yes" if s["enabled"] else "no":<4}{s["scope"]:<8}{s["runner"]:<8}{st}  | {s["title"]}'
              + (f'  [{s["reason"]}]' if s['reason'] and not s['enabled'] else ''))


def cmd_dry(ctx, stages, args):
    only = set(args.stages) or None
    report, problems = check(ctx, stages, only)
    for s, u, lines, cmds in report:
        bad = [l for l in lines if l[0] not in ('ok', 'optional')]
        print(f'\n== {s["id"]} [{u}] {s["title"]}  ({s["scope"]}, {s["runner"]}){"  GATE" if s["gate"] else ""}  -> {"OK" if not bad else "PROBLEM"}')
        for k, p, why in lines:
            if k != 'ok' or args.verbose: print(f'   {k:<9}{p}  ({why})')
        if args.verbose and isinstance(cmds, list):
            for c in cmds: print('   $ ' + ' '.join(c))
    ref = config_refusals(ctx, ctx.active)      # [2026-12-04, WL45 L13, condition C3] `run` would refuse this configuration
    for t in ref: print(f'\n!! CONFIGURATION REFUSED: {t}'); problems.append(('config', 'all', 'REFUSED', t))
    print(f'\n== dry-run: {len(report)} stage instances, {len(problems)} problems')
    by = {}
    for sid, u, k, p in problems: by.setdefault((k, u), []).append((sid, p))
    for (k, u), v in sorted(by.items()):
        print(f'-- {k} [{u}]: {len(v)}')
        for sid, p in v: print(f'     {sid}: {p}')
    return 1 if problems else 0


def cmd_run(ctx, stages, args):
    if not ctx.run: die('settings.paths.run_root is empty: give --run-root')
    only = set(args.stages) or None
    ref = config_refusals(ctx, ctx.active)      # [2026-12-04, WL45 L13, condition C3] refused before anything is created
    if ref: die('configuration REFUSED (nothing was run):\n   ' + '\n   '.join(ref))
    report, problems = check(ctx, stages, only)
    hard = [p for p in problems if p[2] in ('CONFIG', 'NOSCRIPT', 'ORDER')]
    if hard: die(f'{len(hard)} configuration / order problems: run dry-run first')
    sel = selected_configuration(ctx, stages, only, args)      # [2026-12-03] refuses before anything is created
    # [freeze, 2026-11-30] a frozen run is held against its freeze manifest: at the start (all) and before every unit (code / config / dag)
    F = freeze_lib(); fz = F.find_freeze(ctx.run, getattr(args, 'freeze', None)); guard = None
    if fz:
        if not os.path.isfile(fz): die(f'--freeze {fz} does not exist', 8)
        guard = F.Guard(fz, ROOT, GENOMES_TOML, ctx.run)
        pr, notes = guard.check(deep=getattr(args, 'freeze_deep', False))
        for k_, w_, d_ in notes[:20]: print(f'-- freeze note: {k_} {w_} ({d_})')
        if pr:
            print(f'!! FROZEN RUN REFUSED: the tree or the inputs differ from the freeze {guard.id} ({fz}):\n' + guard.text(pr)
                  + '\n   A change after the freeze starts a new validation and freeze cycle (satchain_v5.py freeze). Nothing was run.')
            return 8
        print(f'== frozen run: freeze {guard.id} verified ({fz})', flush=True)
    elif args.wsl_go and not getattr(args, 'no_freeze', False):
        die('--wsl-go is the production launch and needs a freeze manifest: run `satchain_v5.py freeze` with this config and run root '
            '(it writes <run root>/freeze/FREEZE_CURRENT.json), or give --freeze FILE. For a test tree: --no-freeze.', 8)
    elif config_of_record(ctx.settings) and not getattr(args, 'no_freeze', False) and not getattr(args, 'development', False):      # [2026-12-01, decision 25] every run on a config of record, not only --wsl-go
        die(f'{GENOMES_TOML} is a config of record: every `run` on it needs a freeze manifest (run `satchain_v5.py freeze` with this config and '
            'run root: it writes <run root>/freeze/FREEZE_CURRENT.json; or give --freeze FILE). Nothing was created. For a test tree or a temporary run root: --no-freeze.', 8)
    else:
        print('-- NOT FROZEN: no freeze manifest for this run root; code and config are not held against a freeze', flush=True)
    pins = F.pins_check(ROOT); dif = pins['differences']      # [2026-12-18] every script against docs/SCRIPT_PINS.tsv
    print(f'== script pins: {pins["state"]}, {pins["n"]} pinned, {len(dif)} differences' + (': ' + ', '.join(f'{k} {f}' for k, f in dif[:8]) + (' ...' if len(dif) > 8 else '') if dif else ''), flush=True)
    if getattr(args, 'require_pins', False) and pins['state'] != 'EQUAL': die('--require-pins: the scripts are not those of docs/SCRIPT_PINS.tsv. Look at the changes, then write new pins with tools/pin_scripts.py write. Nothing was run.', 8)
    os.makedirs(os.path.join(ctx.run, 'logs', 'done'), exist_ok=True)
    ANC.update(ancestors(stages))
    for s_, u_, kw_, ins_, outs_, ups_, cmds_ in plan(ctx, stages):
        for x in ups_: UPDATED.setdefault(norm(x), set()).add(s_['id'])
    # [4] a named stage does not run on the partial output of an upstream stage that never finished
    if only and not args.allow_missing_upstream:
        byid = {s_['id']: s_ for s_ in stages}; miss = []
        for s_, u_, kw_, ins_, outs_, ups_, cmds_ in plan(ctx, stages, only):
            for a_ in sorted(ANC[s_['id']]):
                sa = byid[a_]
                if not sa['enabled'] or a_ in only or not sa['cmds']: continue
                for ua, _ in units(ctx, sa):
                    if (sa['scope'] != 'genome' or s_['scope'] != 'genome' or ua == u_) and not os.path.exists(done_path(ctx, sa, ua)): miss.append(f'{a_} [{ua}]')
        if miss: die('upstream stages of the stages you named have not finished in this run root: ' + ', '.join(sorted(set(miss))[:20])
                     + '. Run them first, or give --allow-missing-upstream if the files come from elsewhere (a test tree).', 5)

    rec = F.Receipt(ctx.run, sys.argv, guard.id if guard else '', hash_files=not getattr(args, 'no_receipt_hash', False), root=ROOT, genomes_toml=GENOMES_TOML)
    rec.meta['selected_configuration'] = {k: sel[k] for k in ('name', 'fingerprint', 'check') if k in sel} if sel else {}
    rec.meta['script_pins'] = dict(pins, differences=pins['differences'][:200], n_differences=len(pins['differences'])); rec.meta['packages'] = F.package_versions()
    print(f'== run receipt: {rec.path}', flush=True)

    MEASURED = {}                                 # (stage id, unit) -> rows of code/proc_profile.py: CPU, memory and clock time per command and script
    def start(c2, k, s, u, lf, e):
        """one command of a stage, measured; the command, its log and its exit code are the same as with subprocess.call"""
        PP = proc_profile() if not getattr(args, 'no_profile', False) else None
        if PP is None: return subprocess.call(c2, stdout=lf, stderr=subprocess.STDOUT, env=e, cwd=ctx.run)
        inside = ''
        if s['runner'] == 'wsl' and c2[:2] == ['wsl.exe', '-e']:
            inside = os.path.abspath(os.path.join(ctx.run, 'logs', 'receipts', f'WSL_PROFILE_{rec.run_id}_{s["id"]}.{u}.{k}.json'))      # one file per run and command, never reused
            c2 = c2[:2] + PP.wsl_command(c2[2:], wslpath(os.path.join(HERE, 'proc_profile.py')), wslpath(inside))
        rc, rows_ = PP.call(c2, command_no=k, stdout=lf, stderr=subprocess.STDOUT, env=e, cwd=ctx.run)
        if inside:      # the Windows side sees only wsl.exe: take the rows written inside WSL, or say that there are none
            try:
                with open(inside, encoding='utf-8') as fh: rows_ = [dict(r, command_no=k, cpu_source='wsl_' + r['cpu_source']) for r in json.load(fh)]
            except (OSError, ValueError): rows_ = [dict(r, cpu_seconds='', cpu_user_seconds='', cpu_system_seconds='', cores_used='', peak_rss_mb='', read_mb='', write_mb='', cpu_source='NOT_MEASURED_IN_WSL') for r in rows_[:1]]
        MEASURED.setdefault((s['id'], u), []).extend(rows_); return rc

    def run_unit(row):
        t_unit = time.time(); rc, state, fp, note = run_core(row)
        rec.unit(row[0], row[1], state, rc, t_unit, row[3], row[4], fp, note, scripts=MEASURED.get((row[0]['id'], row[1]), []))      # one receipt row per unit, written at once
        return rc, state

    def run_core(row):
        """-> (exit code, exit state of the receipt, fingerprint, note)"""
        s, u, kw, ins, outs, ups, cmds = row
        dp = done_path(ctx, s, u); env = {k: ctx.expand(str(v), **kw) for k, v in s['env'].items()}
        fp, parts = fingerprint2(ctx, s, kw, cmds, ins, env)
        if os.path.exists(dp) and not args.force:
            old = json.load(open(dp))
            if s.get('no_fingerprint'): print(f'-- {s["id"]} [{u}] done before ({old.get("finished")}), skipped'); return 0, 'SKIPPED_DONE', fp, ''
            if old.get('fp_version') == 2:
                if old.get('fingerprint') == fp: print(f'-- {s["id"]} [{u}] done before ({old.get("finished")}), skipped'); return 0, 'SKIPPED_DONE', fp, ''
                why = F.diff_parts(old.get('fp_parts', {}), parts)
            elif old.get('fingerprint') == fingerprint(s, cmds, ins, env):       # a done file of before 2026-11-30: v1 fingerprint
                if guard is None or getattr(args, 'accept_prefreeze', False):
                    print(f'-- {s["id"]} [{u}] done before ({old.get("finished")}) with a PRE-FREEZE fingerprint (v1: imported modules and config values '
                          f'were not covered), skipped'); return 0, 'SKIPPED_PREFREEZE', fp, 'done file has a v1 (pre-freeze) fingerprint'
                why = ['the done file has a PRE-FREEZE (v1) fingerprint: it cannot show that imported modules and config values are those of the freeze (--accept-prefreeze takes it as it is)']
            else:
                why = ['the v1 (pre-freeze) fingerprint of the done file differs: stage script, commands, switches, inputs or sc5 / satpaths / sizerule changed']
            if not args.rerun_stale:
                print(f'!! {s["id"]} [{u}] is done ({old.get("finished")}) but what it depends on changed since:\n' + '\n'.join('     ' + w for w in why)
                      + '\n   Rerun it and everything downstream with --rerun-stale, or check what changed.'); return 6, 'STALE_REFUSED', fp, '; '.join(why[:4])
        miss = [p for p in ins if not p.startswith('?') and not os.path.exists(p)]
        if miss: print(f'!! {s["id"]} [{u}]: missing input(s): ' + '; '.join(miss)); return 3, 'MISSING_INPUT', fp, '; '.join(miss[:4])
        if s['runner'] == 'wsl' and not args.wsl_go:
            print(f'== STOP before {s["id"]} [{u}]: this stage runs in WSL and needs the author\'s go (--wsl-go). Commands:')
            for c in cmds: print('   MSYS_NO_PATHCONV=1 wsl.exe -e ' + ' '.join(wslpath(t) for t in c))
            return 10, 'WSL_STOP', fp, ''
        if guard:                                # the tree must still equal the freeze when this unit starts (an edit during a long run)
            pr, _ = guard.check(quick=True)
            if pr:
                print(f'!! FROZEN RUN STOPPED before {s["id"]} [{u}]: code or config changed after the freeze {guard.id}:\n' + guard.text(pr)
                      + '\n   A change after the freeze starts a new validation and freeze cycle.'); return 8, 'FREEZE_REFUSED', fp, '; '.join(f'{k} {w}' for k, w, _ in pr[:4])
        log = os.path.join(ctx.run, 'logs', f'{s["id"]}.{u}.log'); t0 = time.time()
        print(f'== {s["id"]} [{u}] start {datetime.datetime.now():%F %T} -> {log}', flush=True)
        e, both = stage_environment(os.environ, dict(
                 PYTHONHASHSEED='0', PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1', SATCHAIN_ROOT=ctx.run,   # one hash seed for every stage: set / dict order cannot differ between runs
                 SATCHAIN_CONFIG=GENOMES_TOML, SATCHAIN_SETTINGS=os.path.join(ROOT, 'config', 'settings.toml'),
                 SATCHAIN_GENOMES=(kw['g'].id if 'g' in kw else f"{kw['a'].id},{kw['b'].id}" if 'a' in kw else ','.join(pool_of(ctx, s))),
                 SATCHAIN_FREEZE_ID=guard.id if guard else ''), env)      # SATCHAIN_FREEZE_ID: code/checkpoint.py refuses a mismatching checkpoint in a frozen run
        if both: print(f'-- {s["id"]} [{u}]: the stage env sets {", ".join(both)}, which the driver sets too: the stage value is used', flush=True)
        for d in {os.path.dirname(p) for p in outs if p}: os.makedirs(d, exist_ok=True)
        if os.path.exists(log): os.replace(log, log + '.prev')     # the log holds THIS attempt only (gates read it); the attempt before is kept as .prev
        review = False
        with open(log, 'w', encoding='utf-8') as lf:
            for k_, c in enumerate(cmds, 1):
                c2 = c
                if s['runner'] == 'wsl': c2 = ['wsl.exe', '-e'] + [wslpath(t) for t in c]; e['MSYS_NO_PATHCONV'] = '1'
                elif c[0] == ctx.py:
                    c2 = ctx.py.split() + c[1:]
                    if getattr(args, 'profile_functions', False) and len(c) > 1 and c[1].endswith('.py'):
                        fd = os.path.join(ctx.run, 'logs', 'functions'); os.makedirs(fd, exist_ok=True)
                        c2 = ctx.py.split() + [os.path.join(HERE, 'func_profile.py'), os.path.join(fd, f'{s["id"]}.{u}.{k_}.{os.path.basename(c[1])[:-3]}.tsv')] + c[1:]
                cap = s.get('memcap', ctx.settings.get('python', {}).get('memcap_mb', 0))
                if cap and s['runner'] == 'python' and c[0] == ctx.py:
                    c2 = ctx.py.split() + [os.path.join(HERE, 'memguard.py'), str(cap), f'{s["id"]}_{u}', '--'] + c2
                lf.write(f'\n$ {" ".join(c2)}   ({datetime.datetime.now():%F %T})\n'); lf.flush()
                rc = start(c2, k_, s, u, lf, e)
                if rc != 0 and rc == s.get('acceptance_exit') and c is cmds[0]:      # [2026-12-01] the FIRST command (the start gate) says: not started, the acceptance this stage waits for is absent (stage key acceptance_exit)
                    print(f'== {s["id"]} [{u}] NOT STARTED (exit {rc}: the acceptance this stage waits for is absent; reason in {log}). '
                          'Stages that do not depend on it still run; its downstream stages are listed in the summary.', flush=True)
                    return rc, 'NOT_STARTED_ACCEPTANCE', fp, f'log {log}'
                if rc == 12 and s['gate']: review = True; continue      # [2026-12-02, g03 v3] REVIEW_REQUIRED: the other commands of the gate still run, so the author sees every row at once; a FAIL below wins
                if rc != 0:
                    print(f'!! {s["id"]} [{u}] FAILED (exit {rc}) after {(time.time() - t0) / 60:.0f} min; log {log}'
                          + ('  (GATE: a failed check is reported, not loosened; see the gate file)' if s['gate'] else ''))
                    return rc, 'FAILED', fp, f'log {log}'
        if review:
            print(f'!! {s["id"]} [{u}] REVIEW_REQUIRED (exit 12): nothing structural failed; the rows and their digest are in the gate files and {log}. '
                  'The author accepts exactly these rows in config/gate_review_accept.toml, or not; then freeze and run again.')
            return 12, 'REVIEW_REQUIRED', fp, f'log {log}'
        absent = [p for p in outs if not os.path.exists(p)]
        if absent: print(f'!! {s["id"]} [{u}] ended without error but declared outputs are absent: ' + '; '.join(absent)); return 7, 'OUTPUT_ABSENT', fp, '; '.join(absent[:4])
        with open(dp, 'w') as fh:
            json.dump(dict(stage=s['id'], unit=u, finished=f'{datetime.datetime.now():%F %T}', minutes=round((time.time() - t0) / 60, 1), seconds=round(time.time() - t0, 2), measured=F.unit_totals(MEASURED.get((s['id'], u), [])),
                           functions_profiled=bool(getattr(args, 'profile_functions', False)),
                           fingerprint=fp, fp_version=2, freeze_id=guard.id if guard else '', run_id=rec.run_id, env=env, cmds=cmds, fp_parts=parts), fh, indent=1)
        print(f'== {s["id"]} [{u}] done in {(time.time() - t0) / 60:.0f} min', flush=True)
        return 0, 'DONE', fp, ''

    # [2026-12-01, task 2] A stage that says NOT STARTED (its acceptance is absent: stage key acceptance_exit) blocks only the stages
    # DOWNSTREAM of it in the DAG (`after`, transitively), never the stages that merely follow it in the file; every other stop
    # (FAILED, MISSING_INPUT, STALE_REFUSED, WSL_STOP, FREEZE_REFUSED, OUTPUT_ABSENT) ends the run as before. Every planned unit that
    # did not run is written in the receipt with its reason and printed in the summary; so is every stage that was not planned.
    rows = plan(ctx, stages, only); i = 0; final = 0; soft = 0; hard = None
    stopped = {}                                  # stage id -> (exit state, exit code) of a stage that did not finish in this call
    outcome = {}                                  # (stage id, unit) -> exit state
    notrun = []                                   # (stage, unit, state, reason) of planned units that were not run
    def skip(r, state, why):
        outcome[(r[0]['id'], r[1])] = state; notrun.append((r[0], r[1], state, why)); rec.unit(r[0], r[1], state, '', time.time(), note=why)
    try:
        while i < len(rows):                      # the units of one stage (one per genome) are independent of each other
            j = i
            while j < len(rows) and rows[j][0]['id'] == rows[i][0]['id']: j += 1
            group = rows[i:j]; s0 = group[0][0]; i = j
            up = [x for x in topo(stages) if x['id'] in ANC[s0['id']] and x['id'] in stopped and stopped[x['id']][0] != 'NOT_RUN_UPSTREAM']      # the stage(s) where the hold-back starts (ANC is transitive)
            if up:
                why = 'upstream stage ' + ', '.join(f'{x["id"]} ({stopped[x["id"]][0]}' + (f', exit {stopped[x["id"]][1]}' if stopped[x['id']][1] != '' else '') + ')' for x in up) + ' did not finish in this call'
                for r in group: skip(r, 'NOT_RUN_UPSTREAM', why)
                stopped[s0['id']] = ('NOT_RUN_UPSTREAM', ''); continue
            par = min(getattr(args, 'jobs', 1) or 1, len(group)) if s0['scope'] in ('genome', 'pair') and s0['runner'] == 'python' and not s0.get('serial') else 1
            if par > 1:
                import concurrent.futures as cf
                with cf.ThreadPoolExecutor(par) as ex: res = list(ex.map(run_unit, group))
            else:
                res = []
                for r in group:
                    res.append(run_unit(r))
                    if res[-1][0] and res[-1][1] != 'REVIEW_REQUIRED': break      # a review of one genome does not hide the rows of the next
            for r, (rc_, st_) in zip(group, res): outcome[(r[0]['id'], r[1])] = st_
            bad = [(r, rc_, st_) for r, (rc_, st_) in zip(group, res) if rc_]
            if bad:
                r_, rc_, st_ = bad[0]; stopped[s0['id']] = (st_, rc_)
                for r in group[len(res):]: skip(r, 'NOT_RUN_STAGE_STOPPED', f'unit {r_[1]} of this stage stopped first ({st_}, exit {rc_})')
                # [2026-12-02, lane L23] stage key soft_fail = true (a stage of the cross-species layer): its failure holds back its downstream stages only; the call still ends with its exit code
                if all(x[2] == 'NOT_STARTED_ACCEPTANCE' or (s0.get('soft_fail') and x[2] in ('FAILED', 'OUTPUT_ABSENT', 'MISSING_INPUT')) for x in bad): soft = soft or rc_; continue
                r_, rc_, st_ = sorted([x for x in bad if x[2] != 'NOT_STARTED_ACCEPTANCE'], key=lambda x: x[2] == 'REVIEW_REQUIRED')[0]      # a FAIL is named before a review
                hard = (s0['id'], r_[1], st_, rc_); final = rc_; break
        final = final or soft
        return final
    except BaseException:
        final = final or 1; raise
    finally:                                      # the receipt of this call: per-stage table and summary, also after a stop
        why = f'the run stopped at {hard[0]} [{hard[1]}] ({hard[2]}, exit {hard[3]})' if hard else 'the run was interrupted before this unit'
        for r in rows:
            if (r[0]['id'], r[1]) not in outcome: skip(r, 'NOT_REACHED', why)
        planned = {r[0]['id'] for r in rows}; off = []
        for s in topo(stages):                    # stages that were never in the plan of this call, with the reason
            if s['id'] in planned: continue
            if not s['enabled']: off.append((s['id'], '', 'NOT_ENABLED', f'state {s["state"]}, off' + (f': {s["reason"]}' if s['reason'] else '')))
            elif only and s['id'] not in only: off.append((s['id'], '', 'NOT_SELECTED', 'enabled, but not named in this call (stages were named on the command line)'))
            else: off.append((s['id'], '', 'NO_UNIT', 'no unit for the genomes of this call (a joint stage is skipped with --genome; or no genome has the key the stage needs)'))
        nr_path = rec.not_run([(s_['id'], u_, st_, w_) for s_, u_, st_, w_ in notrun] + off)
        cnt = {}
        for v in outcome.values(): cnt[v] = cnt.get(v, 0) + 1
        print(f'== run summary: exit {final}; {len(rows)} planned unit(s): ' + (', '.join(f'{k} {v}' for k, v in sorted(cnt.items())) or 'none'), flush=True)
        by = {}
        for s_, u_, st_, w_ in notrun: by.setdefault((st_, w_), []).append(f'{s_["id"]} [{u_}]')
        for (st_, w_), v in by.items(): print(f'   NOT RUN ({st_}): {", ".join(v)}\n      reason: {w_}', flush=True)
        if not notrun: print('   every planned unit was run or was already done', flush=True)
        oc = {}
        for x in off: oc[x[2]] = oc.get(x[2], 0) + 1
        print(f'   stages outside the plan of this call: ' + (', '.join(f'{k} {v}' for k, v in sorted(oc.items())) or 'none') + f'; every stage not run is listed with its reason in {nr_path}', flush=True)
        print(f'== run receipt written: {rec.close(final)} (+ _files.tsv, _stages.tsv, _not_run.tsv, .json)', flush=True)


def _out_dir(ctx, args):
    d = getattr(args, 'out_dir', None) or (os.path.join(ctx.run, 'freeze') if ctx.run else None)
    if not d: die('give --out-dir or --run-root (the manifests go to <run root>/freeze)')
    return d


def cmd_freeze(ctx, stages, args):
    """the freeze manifest of this tree + config + run root. Reads files to hash them and reads git state; changes nothing else"""
    if os.path.isfile(os.path.join(HERE, 'step03_config.py')) and step03_config().is_development(ctx.run): die(f'{ctx.run} is a DEVELOPMENT run root: it cannot be frozen', 11)
    F = freeze_lib(); out = _out_dir(ctx, args); os.makedirs(out, exist_ok=True)
    cache = F.HashCache(os.path.join(out, 'FREEZE_HASH_CACHE.json')); t0 = time.time()
    man = F.build_manifest(sys.modules[__name__], ctx, stages, ROOT, GENOMES_TOML, cache); cache.save()
    base = F.write_manifest(man, out); c = man['counts']; g = man['git']
    print(f'freeze {man["freeze_id"]}  ({time.time() - t0:.0f} s)\n   tree: {c["tree_files"]} files, {c["tree_bytes"] / 1e6:.1f} MB, {man["seconds"]["tree"]} s '
          f'({man["seconds"]["per_tree_file"]} s per file); code digest {man["code_digest"][:16]} over {man["n_enforced_files"]} enforced files\n'
          f'   inputs: {c["inputs"]} listed, {c["inputs_hashed"]} hashed ({c["inputs_bytes_hashed"] / 1e9:.2f} GB; read now: {cache.bytes / 1e9:.2f} GB in {cache.seconds:.0f} s'
          + (f', {cache.bytes / 1e6 / cache.seconds:.0f} MB/s' if cache.seconds > 0.5 else '') + ')\n'
          f'   plan: {c["stage_instances"]} stage instances, {c["wsl_instances"]} in WSL\n'
          f'   git (read only): ' + (f'HEAD {g["head"][:10]} on {g["branch"]}, {g["n_uncommitted"]} uncommitted path(s)' if g['available'] else 'not a git working tree') + '\n'
          f'   wrote {base}.tsv, .json, FREEZE_CURRENT.json and the stage plan in {out}')
    sc_ = man.get('selected_configuration', {})
    if sc_: print(f'   selected configuration {sc_["name"] or "(no record)"} fingerprint {sc_["fingerprint"][:16]}: {sc_["check"]}' + ''.join('\n      ' + p for p in sc_['problems']))
    if not man['complete']:
        print(f'!! INCOMPLETE FREEZE: {len(man["required_missing_or_empty"])} required input(s) missing or empty; `run` refuses this manifest:')
        for p in man['required_missing_or_empty'][:30]: print('     ' + p)
        return 9
    return 0


def cmd_freeze_verify(ctx, stages, args):
    F = freeze_lib(); fz = getattr(args, 'freeze', None) or (os.path.join(args.out_dir, 'FREEZE_CURRENT.json') if getattr(args, 'out_dir', None) else F.find_freeze(ctx.run))
    if not fz or not os.path.isfile(fz): die('no freeze manifest: give --freeze FILE, or --out-dir / --run-root that holds FREEZE_CURRENT.json', 8)
    g = F.Guard(fz, ROOT, GENOMES_TOML, ctx.run); pr, notes = g.check(deep=getattr(args, 'freeze_deep', False))
    for k, w, d in notes: print(f'-- note: {k} {w} ({d})')
    if pr: print(f'!! {len(pr)} difference(s) from the freeze {g.id} ({fz}):\n' + g.text(pr, 200)); return 8
    print(f'== the tree and the inputs equal the freeze {g.id} ({fz}); {len(notes)} note(s)')
    return 0


def cmd_adopt(ctx, stages, args):
    """units finished in another run root (code/adopt_units.py, 2026-12-03): verdict per unit; --apply copies and writes done files"""
    import importlib.util
    spec = importlib.util.spec_from_file_location('adopt_units', os.path.join(HERE, 'adopt_units.py')); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m.main(sys.modules[__name__], ctx, stages, args)


def cmd_readiness(ctx, stages, args):
    F = freeze_lib(); out = _out_dir(ctx, args)
    base, rows, cnt, res = F.readiness(sys.modules[__name__], ctx, stages, ROOT, GENOMES_TOML, out, args)
    print(f'readiness manifest (a LIST, not a verdict; the GO is the author\'s field): {base}.md and .tsv')
    print(f'   lines: {len(rows)}   PASS {cnt["PASS"]}   FAIL {cnt["FAIL"]}   NOT_TESTED {cnt["NOT_TESTED"]}   AUTHOR {cnt["AUTHOR"]}')
    for r in rows:
        if r['status'] == 'FAIL': print(f'   FAIL  {r["line_id"]:<9}{r["detail"][:300]}')
    return 0


def cmd_run_tests(ctx, stages, args):
    F = freeze_lib(); out = _out_dir(ctx, args)
    path, rows = F.run_tests(ROOT, out, tmp=os.environ.get('SATCHAIN_TEST_TMP') or os.environ.get('TMP'), only=args.stages or None)
    bad = [k for k, r in rows.items() if r['state'] != 'PASS']
    print(f'{len(rows)} test file(s) on record for this code digest, {len(bad)} not passing -> {path}')
    return 1 if bad else 0


def config_refusals(ctx, genomes=None):
    """[2026-12-04, lane WL45 L13; condition C3 of the verifier of stage seeds_build] configurations that are REFUSED -> [text].
    (1) a genome that sets BOTH seeds_source and seeds_detector: seeds_rekey and seeds_build would both run and step 03 would read
    whichever table the key seeds names; (2) a [seed_build] table that code/seed_build.py refuses (missing / unknown key, text, nan,
    inf, value outside its range); (3) a [s03_patch] table that code/s03_patch.py refuses. genomes = ids to look at (default: all)."""
    import importlib.util
    out = []
    for gid in (genomes if genomes is not None else list(ctx.genomes)):
        g = ctx.genomes[gid]
        if g.get('seeds_source') not in (None, '') and g.get('seeds_detector') not in (None, ''):
            out.append(f'genome {gid}: seeds_source AND seeds_detector are both set. One seed origin per genome: seeds_source (stage seeds_rekey, an older table re-keyed) '
                       f'or seeds_detector (stage seeds_build, built from the detector scan of the run). Remove one of them from {GENOMES_TOML}.')
    def mod(name):
        spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py')); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m
    if 'seed_build' in ctx.settings or any(ctx.genomes[g].get('seeds_detector') not in (None, '') for g in ctx.genomes):
        try: mod('seed_build').params_from(ctx.settings.get('seed_build'))
        except (KeyError, ValueError, OverflowError) as e: out.append('config/settings.toml: ' + str(e).strip('"\''))
    if PATCH_SECTION in ctx.settings and os.path.isfile(os.path.join(HERE, PATCH_SECTION + '.py')):
        try: mod(PATCH_SECTION).params_from(ctx.settings.get(PATCH_SECTION))
        except (KeyError, ValueError, OverflowError) as e: out.append('config/settings.toml: ' + str(e).strip('"\''))
    return out


def cmd_check_config(ctx, stages, args):
    print(f'tree {ROOT}\nrun root {ctx.run or "(not set)"}')
    ref = config_refusals(ctx)
    for t in ref: print(f'!! REFUSED  {t}')
    if not ref: print(f'seed origin per genome, [seed_build] and [{PATCH_SECTION}]: no refusal' + (f'; step-03 patch ON for this run root ({{s03dir}} = {ctx.lookup("s03dir")})' if ctx.patch_on else '; step-03 patch off for this run root'))
    keys = sorted({m for s in stages for t in s['inputs'] + [x for c in s['cmds'] for x in c] for m in re.findall(r'\{g\.(\w+)(?:\|[^{}]*)?\}', t)})   # 2026-11-30: also keys used with a default ({g.key|}), e.g. intervals36_pinned, library04_pinned
    rc = 1 if ref else 0
    for gid, g in ctx.genomes.items():
        print(f'\n[{gid}] {g.get("species", "")}  assembly {g.get("assembly", "?")}  use={g.get("use", True)}  {g.get("note", "")}')
        for k in keys:
            v = g.get(k)
            if v is None: print(f'   {"NOT SET":<9}{k}'); continue
            p = ctx.expand(str(v), g=g)
            if k == 'prefix' or not re.search(r'[\\/]', p): continue
            ok = os.path.exists(p)
            print(f'   {"ok" if ok else "MISSING":<9}{k} = {p}')
            if not ok and g.get('use', True): rc = 1
    print('\n[paths]')
    for k, v in ctx.paths.items():
        p = ctx.expand(str(v))
        print(f'   {"ok" if os.path.exists(p) else "absent":<9}{k} = {p}')
    return rc


COL = dict(wired='#2f6f4f', optional='#8a6d1f', decision='#8a3b2f', retired='#777777', external='#3b5b8a', specified='#5b3b8a')


def cmd_dag(ctx, stages, args):
    d = os.path.join(ROOT, 'docs'); os.makedirs(d, exist_ok=True)
    order = topo(stages)
    with open(os.path.join(d, 'DAG.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('order\tid\tgroup\tstate\tenabled\tscope\trunner\tgate\ttitle\tscripts\tinputs\toutputs\tupdates\tafter\tsource\treason\n')
        for i, s in enumerate(order, 1):
            scr = sorted({os.path.basename(t) for c in s['cmds'] for t in c if re.search(r'\.(py|sh)$', t)})
            fh.write('\t'.join([str(i), s['id'], s['group'], s['state'], 'yes' if s['enabled'] else 'no', s['scope'], s['runner'],
                                'yes' if s['gate'] else '', s['title'], ' ; '.join(scr), ' ; '.join(s['inputs']), ' ; '.join(s['outputs']),
                                ' ; '.join(s['updates']), ' ; '.join(s['after']), s.get('source', ''), s['reason']]) + '\n')
    with open(os.path.join(d, 'DAG_edges.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('from\tto\n')
        for s in order:
            for a in s['after']: fh.write(f'{a}\t{s["id"]}\n')
    shape = dict(genome=('[', ']'), joint=('[[', ']]'), pair=('[/', '/]'), **{'global': ('(', ')')})
    L = ['%% generated by code/satchain_v5.py dag from dag/stages.toml: do not edit', 'flowchart TD']
    groups = []
    for s in order:
        if s['group'] not in groups: groups.append(s['group'])
    for gi, gname in enumerate(groups):
        L.append(f'  subgraph G{gi}["{gname or "other"}"]')
        for s in order:
            if s['group'] != gname: continue
            a, b = shape[s['scope']]
            lab = s['id'] + '<br/>' + s['title'].replace('"', "'")[:60] + ('' if s['enabled'] else f'<br/>({s["state"]}, off)')
            L.append(f'    {s["id"]}{a}"{lab}"{b}:::{s["state"]}')
        L.append('  end')
    for s in order:
        for a in s['after']: L.append(f'  {a} --> {s["id"]}')
    for k, c in COL.items(): L.append(f'  classDef {k} fill:{c},color:#fff,stroke:#222' + (',stroke-dasharray: 4 3' if k != 'wired' else ''))
    mmd = '\n'.join(L) + '\n'
    open(os.path.join(d, 'DAG.mmd'), 'w', encoding='utf-8', newline='\n').write(mmd)
    # layered SVG, no external tool: column = longest path from a root, rows in file order
    by = {s['id']: s for s in order}; depth = {}
    for s in order: depth[s['id']] = 1 + max([depth[a] for a in s['after']], default=-1)
    cols = {}
    for s in order: cols.setdefault(depth[s['id']], []).append(s)
    W, H, GX, GY = 190, 46, 46, 14
    pos = {}
    for c, lst in cols.items():
        for r, s in enumerate(lst): pos[s['id']] = (20 + c * (W + GX), 60 + r * (H + GY))
    width = 40 + (max(cols) + 1) * (W + GX); height = 90 + max(len(v) for v in cols.values()) * (H + GY)
    S = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" width="{width}" height="{height}" font-family="Segoe UI, Arial, sans-serif">',
         '<defs><marker id="ar" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 z" fill="#888"/></marker></defs>',
         f'<text x="20" y="24" font-size="16" font-weight="600" fill="currentColor">SatChain v5.0 execution DAG ({len(order)} stages; generated from dag/stages.toml)</text>']
    x = 20
    for k, c in COL.items():
        S.append(f'<rect x="{x}" y="34" width="12" height="12" fill="{c}"/><text x="{x + 16}" y="45" font-size="12" fill="currentColor">{k}</text>'); x += 95
    S.append(f'<text x="{x}" y="45" font-size="12" fill="currentColor">solid border = on by default; dashed = off; double border = joint (all genomes); G = gate</text>')
    for s in order:
        x2, y2 = pos[s['id']]
        for a in s['after']:
            x1, y1 = pos[a]
            S.append(f'<path d="M{x1 + W},{y1 + H / 2} C{x1 + W + GX / 2},{y1 + H / 2} {x2 - GX / 2},{y2 + H / 2} {x2},{y2 + H / 2}" fill="none" stroke="#888" stroke-width="1" marker-end="url(#ar)"/>')
    for s in order:
        x1, y1 = pos[s['id']]; dash = '' if s['enabled'] else ' stroke-dasharray="5 3"'
        t = s['title'].replace('&', '&amp;').replace('<', '&lt;')
        S.append(f'<g><title>{s["id"]}: {t} | {s["state"]} | {s["scope"]} | {s["reason"]}</title>'
                 f'<rect x="{x1}" y="{y1}" width="{W}" height="{H}" rx="5" fill="{COL[s["state"]]}" stroke="#111" stroke-width="{3 if s["scope"] in ("joint", "pair") else 1}"{dash}/>'
                 f'<text x="{x1 + 8}" y="{y1 + 18}" font-size="12" font-weight="600" fill="#fff">{s["id"]}{"  G" if s["gate"] else ""}</text>'
                 f'<text x="{x1 + 8}" y="{y1 + 35}" font-size="10" fill="#fff">{t[:34]}</text></g>')
    S.append('</svg>')
    svg = '\n'.join(S)
    open(os.path.join(d, 'DAG.svg'), 'w', encoding='utf-8', newline='\n').write(svg)
    html = ('<!doctype html><meta charset="utf-8"><title>SatChain v5.0 DAG</title>'
            '<style>body{margin:16px;background:#fbfbf9;color:#1b1b1b;font-family:Segoe UI,Arial,sans-serif}'
            '@media (prefers-color-scheme: dark){body{background:#161616;color:#e8e8e8}}div{overflow:auto}</style>'
            f'<div>{svg}</div>')
    open(os.path.join(d, 'DAG.html'), 'w', encoding='utf-8', newline='\n').write(html)
    print(f'wrote docs/DAG.tsv, DAG_edges.tsv, DAG.mmd, DAG.svg, DAG.html ({len(order)} stages, {sum(len(s["after"]) for s in order)} edges)')
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('command', choices=['list', 'dry-run', 'run', 'dag', 'check-config', 'freeze', 'freeze-verify', 'readiness', 'run-tests', 'adopt'])
    ap.add_argument('stages', nargs='*')
    ap.add_argument('--genome', nargs='+'); ap.add_argument('--run-root'); ap.add_argument('--with', dest='with_', nargs='+')
    ap.add_argument('--force', action='store_true'); ap.add_argument('--rerun-stale', action='store_true')
    ap.add_argument('--genomes-toml', help='a genome config other than config/genomes.toml (same format); every stage of this call reads it. Use it with its own --run-root')
    ap.add_argument('--wsl-go', action='store_true'); ap.add_argument('--verbose', '-v', action='store_true')
    ap.add_argument('--keep-going', action='store_true'); ap.add_argument('--allow-missing-upstream', action='store_true')
    ap.add_argument('--jobs', type=int, default=1, help='per-genome units of one stage run side by side (python stages only; each unit keeps its own memory cap)')
    ap.add_argument('--freeze', help='freeze manifest (.json) of this run; default <run root>/freeze/FREEZE_CURRENT.json when it exists')
    ap.add_argument('--freeze-deep', action='store_true'); ap.add_argument('--no-freeze', action='store_true'); ap.add_argument('--accept-prefreeze', action='store_true')
    ap.add_argument('--development', action='store_true', help='development run root only: the selected configuration of step 03 is not enforced')
    ap.add_argument('--from-run', help='adopt: the run root whose finished units are examined (read only)'); ap.add_argument('--apply', action='store_true', help='adopt: copy and write done files')
    ap.add_argument('--no-profile', action='store_true', help='run: do not measure CPU and memory per script (they are measured by default; results are the same)')
    ap.add_argument('--profile-functions', action='store_true', help='run: also write the time of every function of each python stage script (logs/functions/); SLOWER, for tests, not for a run of record')
    ap.add_argument('--require-pins', action='store_true', help='run: refuse when a script differs from docs/SCRIPT_PINS.tsv (default: say it and write it in the receipt)')
    ap.add_argument('--no-receipt-hash', action='store_true'); ap.add_argument('--out-dir'); ap.add_argument('--min-free-gb', type=float)
    ap.add_argument('--benchmark', nargs='+'); ap.add_argument('--checklists', help='readiness: folder of the RUN1 / RUN2 checklist files')
    ap.add_argument('--work-control', help='readiness: folder with AUTHOR_DECISIONS.tsv and ITEMS.tsv (read only)')
    args = ap.parse_args()
    patterns = args.stages if args.command == 'run-tests' else None       # run-tests: the positional words are test-name patterns
    if patterns is not None: args.stages = []
    ctx, stages = load_all(args)
    ids = {s['id'] for s in stages}
    for x in args.stages:
        if x not in ids: die(f'unknown stage {x}')
    for x in args.stages:   # naming a stage on the command line enables it for this call (not a retired one)
        s = next(s for s in stages if s['id'] == x)
        if s['state'] == 'retired': die(f'stage {x} is retired: {s["reason"]}')
        if s['state'] == 'specified': die(f'stage {x} is specified, not implemented: {s["reason"]}')
        s['enabled'] = True; s['_named'] = True
    if patterns is not None: args.stages = patterns
    fn = {'list': cmd_list, 'dry-run': cmd_dry, 'run': cmd_run, 'dag': cmd_dag, 'check-config': cmd_check_config, 'freeze': cmd_freeze,
          'freeze-verify': cmd_freeze_verify, 'readiness': cmd_readiness, 'run-tests': cmd_run_tests, 'adopt': cmd_adopt}[args.command]
    sys.exit(fn(ctx, stages, args) or 0)


if __name__ == '__main__':
    main()
