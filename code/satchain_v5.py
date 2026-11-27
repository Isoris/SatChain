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

Template variables in stages.toml: {code} {root} {run} {py} {g} (genome id) {g.<key>} (a key of that genome in genomes.toml)
{out} = <run>/out/<g.prefix>_satellites   {new} = <run>/new03_<g>   {s.<key>} (settings.toml [paths] or [switches])
{a} {b} {a.<key>} {b.<key>} in pair stages.  An argument "@each:<text>" in a joint stage expands to one argument per genome.
An input that starts with "?" is optional (reported, never blocking)."""
import argparse, datetime, hashlib, json, os, re, shutil, subprocess, sys, time, tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
STATES = ('wired', 'optional', 'decision', 'retired', 'external')
SCOPES = ('genome', 'joint', 'pair', 'global')


def die(msg, code=2):
    print('!! ' + msg, file=sys.stderr); sys.exit(code)


def load_toml(p):
    with open(p, 'rb') as fh: return tomllib.load(fh)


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
        if key == 'out': return f'{self.run}/out/{g.get("prefix")}_satellites'
        if key == 'new': return f'{self.run}/new03_{g.id}'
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


def load_all(args):
    cfg = load_toml(os.path.join(ROOT, 'config', 'genomes.toml'))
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
        hit[0]['enabled'] = True
    return ctx, stages


def pool_of(ctx, s):
    """the genomes of a stage: 'all', a list, 'with:<key>' or 'without:<key>' (genomes that have / lack that key in genomes.toml)"""
    sel = s.get('genomes', 'all')
    if sel == 'all': return list(ctx.active)
    if isinstance(sel, str) and sel.startswith('with:'): return [g for g in ctx.active if ctx.genomes[g].get(sel[5:]) not in (None, '')]
    if isinstance(sel, str) and sel.startswith('without:'): return [g for g in ctx.active if ctx.genomes[g].get(sel[8:]) in (None, '')]
    return [g for g in sel if g in ctx.active]


def units(ctx, s):
    """the instances of a stage: [(unit name, template context)]"""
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


def fingerprint(s, cmds, ins, env):
    """scripts, commands, switches and inputs of a unit. A file that a later stage REWRITES IN PLACE (declared 'updates') is left out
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
    report, problems = check(ctx, stages, only)
    hard = [p for p in problems if p[2] in ('CONFIG', 'NOSCRIPT', 'ORDER')]
    if hard: die(f'{len(hard)} configuration / order problems: run dry-run first')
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

    def run_unit(row):
        s, u, kw, ins, outs, ups, cmds = row
        dp = done_path(ctx, s, u); env = {k: ctx.expand(str(v), **kw) for k, v in s['env'].items()}
        fp = fingerprint(s, cmds, ins, env)
        if os.path.exists(dp) and not args.force:
            old = json.load(open(dp))
            if old.get('fingerprint') == fp or s.get('no_fingerprint'): print(f'-- {s["id"]} [{u}] done before ({old.get("finished")}), skipped'); return 0
            if not args.rerun_stale:
                print(f'!! {s["id"]} [{u}] is done but its scripts, commands, switches or inputs changed since ({old.get("finished")}). '
                      f'Rerun it and everything downstream with --rerun-stale, or check what changed.'); return 6
        miss = [p for p in ins if not p.startswith('?') and not os.path.exists(p)]
        if miss: print(f'!! {s["id"]} [{u}]: missing input(s): ' + '; '.join(miss)); return 3
        if s['runner'] == 'wsl' and not args.wsl_go:
            print(f'== STOP before {s["id"]} [{u}]: this stage runs in WSL and needs the author\'s go (--wsl-go). Commands:')
            for c in cmds: print('   MSYS_NO_PATHCONV=1 wsl.exe -e ' + ' '.join(wslpath(t) for t in c))
            return 10
        log = os.path.join(ctx.run, 'logs', f'{s["id"]}.{u}.log'); t0 = time.time()
        print(f'== {s["id"]} [{u}] start {datetime.datetime.now():%F %T} -> {log}', flush=True)
        e = dict({k: v for k, v in os.environ.items() if k not in ('PYTHONPATH', 'PYTHONHOME', 'PYTHONSTARTUP', 'PYTHONUSERBASE')},   # what -E kept out
                 PYTHONHASHSEED='0', PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1', SATCHAIN_ROOT=ctx.run,   # one hash seed for every stage: set / dict order cannot differ between runs
                 SATCHAIN_CONFIG=os.path.join(ROOT, 'config', 'genomes.toml'), SATCHAIN_SETTINGS=os.path.join(ROOT, 'config', 'settings.toml'),
                 SATCHAIN_GENOMES=(kw['g'].id if 'g' in kw else f"{kw['a'].id},{kw['b'].id}" if 'a' in kw else ','.join(pool_of(ctx, s))), **env)
        for d in {os.path.dirname(p) for p in outs if p}: os.makedirs(d, exist_ok=True)
        if os.path.exists(log): os.replace(log, log + '.prev')     # the log holds THIS attempt only (gates read it); the attempt before is kept as .prev
        with open(log, 'w', encoding='utf-8') as lf:
            for c in cmds:
                c2 = c
                if s['runner'] == 'wsl': c2 = ['wsl.exe', '-e'] + [wslpath(t) for t in c]; e['MSYS_NO_PATHCONV'] = '1'
                elif c[0] == ctx.py: c2 = ctx.py.split() + c[1:]
                cap = s.get('memcap', ctx.settings.get('python', {}).get('memcap_mb', 0))
                if cap and s['runner'] == 'python' and c[0] == ctx.py:
                    c2 = ctx.py.split() + [os.path.join(HERE, 'memguard.py'), str(cap), f'{s["id"]}_{u}', '--'] + c2
                lf.write(f'\n$ {" ".join(c2)}   ({datetime.datetime.now():%F %T})\n'); lf.flush()
                rc = subprocess.call(c2, stdout=lf, stderr=subprocess.STDOUT, env=e, cwd=ctx.run)
                if rc != 0:
                    print(f'!! {s["id"]} [{u}] FAILED (exit {rc}) after {(time.time() - t0) / 60:.0f} min; log {log}'
                          + ('  (GATE: a failed check is reported, not loosened; see the gate file)' if s['gate'] else ''))
                    return rc
        absent = [p for p in outs if not os.path.exists(p)]
        if absent: print(f'!! {s["id"]} [{u}] ended without error but declared outputs are absent: ' + '; '.join(absent)); return 7
        json.dump(dict(stage=s['id'], unit=u, finished=f'{datetime.datetime.now():%F %T}', minutes=round((time.time() - t0) / 60, 1),
                       fingerprint=fp, env=env, cmds=cmds), open(dp, 'w'), indent=1)
        print(f'== {s["id"]} [{u}] done in {(time.time() - t0) / 60:.0f} min', flush=True)
        return 0

    rows = plan(ctx, stages, only); i = 0
    while i < len(rows):                      # the units of one stage (one per genome) are independent of each other
        j = i
        while j < len(rows) and rows[j][0]['id'] == rows[i][0]['id']: j += 1
        group = rows[i:j]; s0 = group[0][0]; i = j
        par = min(getattr(args, 'jobs', 1) or 1, len(group)) if s0['scope'] in ('genome', 'pair') and s0['runner'] == 'python' and not s0.get('serial') else 1
        if par > 1:
            import concurrent.futures as cf
            with cf.ThreadPoolExecutor(par) as ex: rcs = list(ex.map(run_unit, group))
        else:
            rcs = []
            for r in group:
                rcs.append(run_unit(r))
                if rcs[-1]: break
        bad = [r for r in rcs if r]
        if bad: return bad[0]
    return 0


def cmd_check_config(ctx, stages, args):
    print(f'tree {ROOT}\nrun root {ctx.run or "(not set)"}')
    keys = sorted({m for s in stages for t in s['inputs'] + [x for c in s['cmds'] for x in c] for m in re.findall(r'\{g\.(\w+)\}', t)})
    rc = 0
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


COL = dict(wired='#2f6f4f', optional='#8a6d1f', decision='#8a3b2f', retired='#777777', external='#3b5b8a')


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
    ap.add_argument('command', choices=['list', 'dry-run', 'run', 'dag', 'check-config'])
    ap.add_argument('stages', nargs='*')
    ap.add_argument('--genome', nargs='+'); ap.add_argument('--run-root'); ap.add_argument('--with', dest='with_', nargs='+')
    ap.add_argument('--force', action='store_true'); ap.add_argument('--rerun-stale', action='store_true')
    ap.add_argument('--wsl-go', action='store_true'); ap.add_argument('--verbose', '-v', action='store_true')
    ap.add_argument('--keep-going', action='store_true'); ap.add_argument('--allow-missing-upstream', action='store_true')
    ap.add_argument('--jobs', type=int, default=1, help='per-genome units of one stage run side by side (python stages only; each unit keeps its own memory cap)')
    args = ap.parse_args()
    ctx, stages = load_all(args)
    ids = {s['id'] for s in stages}
    for x in args.stages:
        if x not in ids: die(f'unknown stage {x}')
    for x in args.stages:   # naming a stage on the command line enables it for this call (not a retired one)
        s = next(s for s in stages if s['id'] == x)
        if s['state'] == 'retired': die(f'stage {x} is retired: {s["reason"]}')
        s['enabled'] = True; s['_named'] = True
    fn = {'list': cmd_list, 'dry-run': cmd_dry, 'run': cmd_run, 'dag': cmd_dag, 'check-config': cmd_check_config}[args.command]
    sys.exit(fn(ctx, stages, args) or 0)


if __name__ == '__main__':
    main()
