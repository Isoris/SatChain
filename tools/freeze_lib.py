#!/usr/bin/env python3
"""tools/freeze_lib.py -- freeze manifest, freeze guard, run receipt and GO / NO-GO readiness manifest of SatChain v5.0 (2026-11-30).

Loaded by code/satchain_v5.py (sub-commands freeze, freeze-verify, readiness, run-tests; the stage fingerprint v2; the guard and the
receipt of `run`). Importing this file does nothing. Nothing here runs a stage, and nothing here changes git state: git is only READ
(`git --no-optional-locks status --porcelain`, `rev-parse`, `diff --stat`). Committing is the author's decision.

What each part does
  closure()          the files a stage script loads from code/: imports found in the syntax tree (import, from-import, import_module,
                     __import__), followed transitively, plus every script of code/ that is NAMED in a string constant of the file
                     (os.path.join(HERE, 'x.py'), a shell line `python $CODE/x.py`). Docstrings and comments are not read for names.
  config_parts()     the config VALUES attributed to a stage: settings.toml is parsed, so comments and layout never count.
                     [paths] / [switches]: a key counts when its name (or its SATCHAIN_<KEY> form) is a word of a closure file;
                     any other section counts as a whole when its name is a word of a closure file; [python] always; the whole
                     [genome.<G>] table of the unit's genomes; [pairs]. LIMIT: a key read under a computed name is not attributed
                     to the stage; the freeze guard below compares the WHOLE parsed config, so such an edit is still refused.
  build_manifest()   sha256 of every file of code/ tests/ tools/ config/ dag/ (+ parsed-values hash of each .toml), of every input
                     of record (stage inputs no enabled stage produces), of every pinned input and config path; git state.
  Guard / verify()   compares the tree with a freeze manifest: a changed / added / removed file of code/ config/ dag/ (values, for
                     .toml) or a changed input makes `run` refuse (exit 8) with the list. Tests and other tools: reported only.
  Receipt            RUN_RECEIPT_<run_id>.tsv (one row per stage unit), _files.tsv (every input / output with sha256), _stages.tsv
                     (seconds per unit per stage), .json (command, freeze id, counts by exit state).
  readiness()        GO_NOGO_MANIFEST_<date>.md + .tsv: one row per line of the RUN1 / RUN2 checklists, PASS / FAIL / NOT_TESTED /
                     AUTHOR with the evidence path. It LISTS. It never writes GO: that field is left empty for the author."""
import ast, csv, datetime, fnmatch, glob, hashlib, json, os, platform, re, shutil, subprocess, sys, threading, time, tomllib

FP_VERSION = 2
TREE_CLASSES = (('code', 'code'), ('test', 'tests'), ('tool', 'tools'), ('config', 'config'), ('dag', 'dag'))
RUN_CLASSES = ('code', 'config', 'dag')                       # a change here changes what a run does: `run` refuses
RUN_FILES = ('tools/freeze_lib.py', 'tools/freeze_checklist.py')   # the fingerprint and the guard themselves
SKIP_DIRS = {'__pycache__', '.git'}
SKIP_EXT = {'.pyc', '.pyo'}
SCRIPT_RE = re.compile(r'(?<![\w.\-])([A-Za-z_][\w\-]*\.(?:py|sh|bash|R|pl|awk))(?!\w)')
STATUSES = ('PASS', 'FAIL', 'NOT_TESTED', 'AUTHOR')
EVIDENCE_VOCAB = ('SUPPORTED', 'SUPPORTED_PROVISIONAL', 'NOT_DETECTED_WITH_VALIDATED_POWER', 'UNRESOLVED', 'NOT_TESTED')
MIN_FREE_GB_DEFAULT = 100.0                                   # PROPOSAL (coordinator decision 25, 2026-12-01): free space the run-root drive must have for the readiness line; settings.toml [freeze] min_free_gb overrides, --min-free-gb overrides both
TEST_SECONDS_MAX = 300                                       # author rule 2026-11-29: one test file takes 5 minutes at most
MANIFEST_COLS = ['class', 'key', 'path', 'required', 'state', 'size', 'mtime', 'sha256', 'values_sha256', 'git', 'used_by']


# ------------------------------------------------------------------------------------------------------------------ hashing
def sha256_file(p):
    h = hashlib.sha256()
    with open(p, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''): h.update(b)      # 1 MB: an 8 MB buffer cost 0.1-0.2 s per small file when memory was short (measured 2026-11-30)
    return h.hexdigest()


def canon(o): return json.dumps(o, sort_keys=True, ensure_ascii=False, default=str, separators=(',', ':'))
def h16(text): return hashlib.sha256(text.encode('utf-8')).hexdigest()[:16]
def npath(p): return os.path.normcase(os.path.normpath(os.path.abspath(p)))
def today(): return datetime.date.today().isoformat()
def now(): return datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')


def toml_values_sha(p):
    """hash of the PARSED content of a toml file: comments, blank lines, key order and quoting style do not count"""
    try:
        with open(p, 'rb') as fh: return hashlib.sha256(canon(tomllib.load(fh)).encode('utf-8')).hexdigest()
    except (tomllib.TOMLDecodeError, OSError) as e:
        return 'PARSE_ERROR:' + type(e).__name__


class HashCache:
    """sha256 per file, kept by (size, mtime_ns): a large file is read once"""
    def __init__(self, path=None):
        self.path = path; self.d = {}; self.lock = threading.Lock(); self.n = 0; self.bytes = 0; self.seconds = 0.0
        if path and os.path.exists(path):
            try: self.d = json.load(open(path, encoding='utf-8'))
            except (ValueError, OSError): self.d = {}

    def sha(self, p):
        st = os.stat(p); k = npath(p)
        with self.lock: e = self.d.get(k)
        if e and e[0] == st.st_size and e[1] == st.st_mtime_ns: return e[2]
        t = time.time(); s = sha256_file(p)
        with self.lock:
            self.d[k] = [st.st_size, st.st_mtime_ns, s]; self.n += 1; self.bytes += st.st_size; self.seconds += time.time() - t
        return s

    def save(self):
        if not self.path: return
        with self.lock:
            os.makedirs(os.path.dirname(self.path), exist_ok=True)
            tmp = self.path + '.tmp'
            with open(tmp, 'w', encoding='utf-8') as fh: json.dump(self.d, fh)
            os.replace(tmp, self.path)


# ------------------------------------------------------------------------------------------------------ import closure of a script
_INFO = {}     # path -> dict(key, sha, deps, words)
_INDEX = {}    # code dir -> {basename: [paths]}


def code_index(code_dir):
    k = npath(code_dir)
    if k not in _INDEX:
        idx = {}
        for dp, dns, fns in os.walk(code_dir):
            dns[:] = [d for d in dns if d not in SKIP_DIRS]
            for fn in fns: idx.setdefault(fn, []).append(os.path.join(dp, fn))
        _INDEX[k] = idx
    return _INDEX[k]


def _resolve(name, importer, code_dir, level=0):
    """module name -> files of code/ (the package __init__ files on the way included); nothing for a module outside code/"""
    parts = [x for x in name.split('.') if x]; out = set()
    if level:
        base = os.path.dirname(importer)
        for _ in range(level - 1): base = os.path.dirname(base)
        bases = [base]
    else:
        bases = [os.path.dirname(importer), code_dir]
    for base in bases:
        for k in range(1, len(parts) + 1):
            p = os.path.join(base, *parts[:k])
            if os.path.isfile(os.path.join(p, '__init__.py')): out.add(os.path.join(p, '__init__.py'))
            if os.path.isfile(p + '.py'): out.add(p + '.py')
    if not out and parts and not level:        # a script that puts a sub-folder of code/ on sys.path: every file of that name
        out.update(code_index(code_dir).get(parts[0] + '.py', []))
    return out


def file_info(path, code_dir):
    st = os.stat(path); key = (st.st_size, st.st_mtime_ns); e = _INFO.get(path)
    if e and e['key'] == key: return e
    raw = open(path, 'rb').read(); text = raw.decode('utf-8', 'replace'); deps = set(); strings = []
    if path.endswith('.py'):
        try: tree = ast.parse(text)
        except (SyntaxError, ValueError): tree = None
        if tree is None: strings = [text]                       # not parsable: every name in the text counts
        else:
            doc = set()
            for n in ast.walk(tree):
                if isinstance(n, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and n.body and isinstance(n.body[0], ast.Expr) \
                        and isinstance(n.body[0].value, ast.Constant) and isinstance(n.body[0].value.value, str): doc.add(id(n.body[0].value))
            for n in ast.walk(tree):
                if isinstance(n, ast.Import):
                    for a in n.names: deps |= _resolve(a.name, path, code_dir)
                elif isinstance(n, ast.ImportFrom):
                    base = n.module or ''
                    if base: deps |= _resolve(base, path, code_dir, n.level)
                    for a in n.names: deps |= _resolve((base + '.' if base else '') + a.name, path, code_dir, n.level)
                elif isinstance(n, ast.Call) and getattr(n.func, 'attr', getattr(n.func, 'id', '')) in ('import_module', '__import__') \
                        and n.args and isinstance(n.args[0], ast.Constant) and isinstance(n.args[0].value, str):
                    deps |= _resolve(n.args[0].value, path, code_dir)
                elif isinstance(n, ast.Constant) and isinstance(n.value, str) and id(n) not in doc: strings.append(n.value)
    else:
        strings = [l for l in text.splitlines() if not l.lstrip().startswith('#')]
    idx = code_index(code_dir)
    for s in strings:
        for m in SCRIPT_RE.finditer(s): deps.update(idx.get(m.group(1), []))
    deps.discard(path)
    e = dict(key=key, sha=hashlib.sha256(raw).hexdigest(), deps=sorted(deps), words=set(re.findall(r'[A-Za-z_]\w*', text)))
    _INFO[path] = e
    return e


def closure(paths, code_dir):
    """the scripts given and everything of code/ they load, transitively (sorted paths)"""
    seen = set(); todo = [os.path.normpath(p) for p in paths if os.path.isfile(p)]
    while todo:
        p = todo.pop()
        if p in seen: continue
        seen.add(p)
        for d in file_info(p, code_dir)['deps']:
            d = os.path.normpath(d)
            if d not in seen and os.path.isfile(d): todo.append(d)
    return sorted(seen)


def config_parts(settings, genomes, pairs, gids, files, code_dir):
    """{name: hash} of the config values attributed to a unit (see the module docstring for the rule and its limit)"""
    words = set()
    for f in files: words |= file_info(f, code_dir)['words']
    parts = {}
    for sec, val in settings.items():
        if sec in ('paths', 'switches') and isinstance(val, dict):
            for k, v in val.items():
                if k in words or k.upper() in words or 'SATCHAIN_' + k.upper() in words: parts[f'config:settings.{sec}.{k}'] = h16(canon(v))
        elif sec == 'python' or sec in words:
            parts[f'config:settings.{sec}'] = h16(canon(val))
    for g in gids:
        if g in genomes: parts[f'config:genome.{g}'] = h16(canon(genomes[g]))
    parts['config:pairs'] = h16(canon(pairs))
    return parts


def diff_parts(old, new, limit=12):
    """what differs between two fingerprint part tables, as readable lines"""
    out = []
    for k in sorted(set(old) | set(new)):
        if k not in new: out.append(f'no longer part of the stage: {k}')
        elif k not in old: out.append(f'new part of the stage: {k}')
        elif old[k] != new[k]: out.append(f'changed: {k}')
    return out[:limit] + ([f'... and {len(out) - limit} more'] if len(out) > limit else [])


# ------------------------------------------------------------------------------------------------------------------ tree and git
def tree_files(root, classes=None):
    for cls, sub in TREE_CLASSES:
        if classes and cls not in classes: continue
        base = os.path.join(root, sub)
        for dp, dns, fns in os.walk(base):
            dns[:] = sorted(d for d in dns if d not in SKIP_DIRS)
            for fn in sorted(fns):
                if os.path.splitext(fn)[1] in SKIP_EXT: continue
                p = os.path.join(dp, fn)
                yield cls, os.path.relpath(p, root).replace('\\', '/'), p
    if not classes or 'env' in classes:
        p = os.path.join(root, 'environment.yml')
        if os.path.isfile(p): yield 'env', 'environment.yml', p


def enforced(cls, rel): return cls in RUN_CLASSES or rel in RUN_FILES


def git_state(root):
    """READ-ONLY git state of the tree; available = False when the tree is not a git working tree"""
    def g(*a):
        try:
            r = subprocess.run(['git', '--no-optional-locks', '-C', root, *a], capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=180)
            return r.returncode, r.stdout
        except (OSError, subprocess.TimeoutExpired):
            return 1, ''
    rc, head = g('rev-parse', 'HEAD')
    if rc: return dict(available=False, head='', branch='', uncommitted=[], n_uncommitted=0, diff_stat='', prefix='')
    top = g('rev-parse', '--show-toplevel')[1].strip()
    pre = os.path.relpath(root, top).replace('\\', '/') if top else '.'
    pre = '' if pre == '.' else pre + '/'
    unc = []
    for line in g('status', '--porcelain', '--', '.')[1].splitlines():
        if len(line) < 4: continue
        p = line[3:].split(' -> ')[-1].strip().strip('"')
        if pre and p.startswith(pre): p = p[len(pre):]
        unc.append([line[:2].strip(), p])
    stat = g('diff', '--stat', '--', '.')[1].strip().splitlines()
    return dict(available=True, head=head.strip(), branch=g('rev-parse', '--abbrev-ref', 'HEAD')[1].strip(), uncommitted=unc,
                n_uncommitted=len(unc), diff_stat=stat[-1].strip() if stat else '', prefix=pre)


def git_head(root):
    try:
        r = subprocess.run(['git', '--no-optional-locks', '-C', root, 'rev-parse', 'HEAD'], capture_output=True, text=True, timeout=60)
        return r.stdout.strip() if r.returncode == 0 else ''
    except (OSError, subprocess.TimeoutExpired):
        return ''


def git_flag(git, rel):
    for st, p in git.get('uncommitted', []):
        if p == rel or (p.endswith('/') and rel.startswith(p)): return st
    return ''


def tree_digest(root, memo=None, shas=None):
    """one hash over the files a run depends on (code/ config/ dag/ + the freeze library): values for .toml, bytes for the rest.
    shas = {rel: sha256} already computed (the manifest); memo = shared read cache of one call (every file is read once)"""
    rows = []
    for cls, rel, p in tree_files(root):
        if not enforced(cls, rel): continue
        rows.append([rel, toml_values_sha(p) if rel.endswith('.toml') else (shas[rel] if shas and rel in shas else _stat_sha(p, memo))])
    return hashlib.sha256(canon(sorted(rows)).encode()).hexdigest(), len(rows)


def _stat_sha(p, memo=None):
    if memo is None: return sha256_file(p)
    p = os.path.normpath(p); st = os.stat(p); e = memo.get(p)
    if e and e[0] == (st.st_size, st.st_mtime_ns): return e[1]
    s = sha256_file(p); memo[p] = ((st.st_size, st.st_mtime_ns), s)
    return s


# ------------------------------------------------------------------------------------------------------------------ inputs
def external_inputs(drv, ctx, stages):
    """stage inputs that no enabled stage produces (the inputs of record of this plan), and the paths the stages produce"""
    sub = getattr(ctx, 'subset', False); ctx.subset = False
    full = drv.plan(ctx, stages); ctx.subset = sub
    produced = set()
    for s, u, kw, ins, outs, ups, cmds in full:
        for p in list(outs) + list(ups): produced.add(drv.norm(p))
    ext = {}
    for s, u, kw, ins, outs, ups, cmds in full:
        if ins is None: continue
        for p in ins:
            q = drv.norm(p)
            if q in produced: continue
            e = ext.setdefault(q, dict(path=p.lstrip('?'), optional=True, stages=[]))
            e['optional'] = e['optional'] and p.startswith('?'); e['stages'].append(f'{s["id"]}[{u}]')
    return ext, produced, full


def _flat(d, pre=''):
    for k, v in d.items():
        if isinstance(v, dict): yield from _flat(v, pre + k + '.')
        elif isinstance(v, list):
            for i, x in enumerate(v):
                if isinstance(x, str): yield f'{pre}{k}[{i}]', x
        elif isinstance(v, str): yield pre + k, v


def config_paths(ctx):
    """[(key, path, pinned)] every path the config names for the genomes in use, the settings [paths] and [inputs_excluding]"""
    rows = []; used = [g for g in ctx.genomes.values() if g.get('use', True)]
    def add(key, v, pinned, g=None):
        if not re.search(r'[\\/]', v): return
        try: p = ctx.expand(v, g=g)
        except KeyError: return
        if '{G}' in p:
            for gg in used: rows.append((f'{key}[{gg.id}]', p.replace('{G}', gg.id), pinned))
        else: rows.append((key, p, pinned))
    for g in used:
        for k, v in _flat(g.d):
            if k == 'prefix': continue
            add(f'genome.{g.id}.{k}', v, k.endswith('_pinned') or k in ('source_fasta', 'seeds_source'), g)
    for k, v in _flat(ctx.paths):
        if k not in ('run_root',): add(f'settings.paths.{k}', v, False)
    for k, v in _flat(ctx.settings.get('inputs_excluding', {})):
        add(f'settings.inputs_excluding.{k}', v, k == 'out' or k.startswith('exclude'))
    return rows


def input_rows(drv, ctx, stages, cache=None, hash_files=True):
    """manifest rows of every input: state OK / EMPTY / MISSING / ABSENT / ABSENT_OPTIONAL / DIRECTORY_NOT_HASHED / PRODUCED_BY_STAGE"""
    ext, produced, full = external_inputs(drv, ctx, stages)
    run = npath(ctx.run) if ctx.run else None
    rows = {}
    def row(cls, key, path, required, used_by=''):
        q = drv.norm(path); r = rows.get(q)
        if r:
            if key and key not in r['key'].split(' ; '): r['key'] = (r['key'] + ' ; ' + key).strip(' ;')
            if required: r['required'] = 'yes'
            if cls == 'input_pinned': r['class'] = cls
            if used_by and not r['used_by']: r['used_by'] = used_by
            return
        r = dict.fromkeys(MANIFEST_COLS, ''); r.update({'class': cls, 'key': key, 'path': path.replace('\\', '/'), 'required': 'yes' if required else 'no', 'used_by': used_by})
        rows[q] = r
    for key, p, pinned in config_paths(ctx):
        row('input_pinned' if pinned else 'input_config', key, p, pinned)
    for q, e in ext.items():
        row('input_record', '', e['path'], not e['optional'], ', '.join(sorted(set(e['stages']))[:6]) + (f' (+{len(set(e["stages"])) - 6})' if len(set(e['stages'])) > 6 else ''))
    for q, r in rows.items():
        p = r['path']
        if q in produced or (run and (q == run or q.startswith(run + os.sep))):
            r['state'] = 'PRODUCED_BY_STAGE'; r['required'] = 'no'; continue
        if os.path.isdir(p): r['state'] = 'DIRECTORY_NOT_HASHED'; continue
        if not os.path.exists(p):
            opt = q in ext and ext[q]['optional'] and r['required'] == 'no'
            r['state'] = 'MISSING' if r['required'] == 'yes' else ('ABSENT_OPTIONAL' if opt else 'ABSENT'); continue
        st = os.stat(p); r['size'] = st.st_size; r['mtime'] = datetime.datetime.fromtimestamp(st.st_mtime).strftime('%Y-%m-%d %H:%M:%S'); r['mtime_ns'] = st.st_mtime_ns
        if st.st_size == 0: r['state'] = 'EMPTY'; continue
        r['state'] = 'OK'
        if hash_files: r['sha256'] = cache.sha(p) if cache else sha256_file(p)
    return sorted(rows.values(), key=lambda r: (r['class'], r['path'])), full


def required_problems(rows):
    return [r for r in rows if r['required'] == 'yes' and r['state'] in ('MISSING', 'EMPTY')]


# ------------------------------------------------------------------------------------------------------------------ manifest
def build_manifest(drv, ctx, stages, root, genomes_toml, cache=None, hash_inputs=True):
    t0 = time.time(); git = git_state(root); files = []; nbytes = 0
    for cls, rel, p in tree_files(root):
        st = os.stat(p); nbytes += st.st_size
        files.append({'class': cls, 'key': rel, 'path': p.replace('\\', '/'), 'required': 'yes' if enforced(cls, rel) else 'no', 'state': 'OK', 'size': st.st_size,
                      'mtime': datetime.datetime.fromtimestamp(st.st_mtime).strftime('%Y-%m-%d %H:%M:%S'), 'mtime_ns': st.st_mtime_ns, 'sha256': sha256_file(p),
                      'values_sha256': toml_values_sha(p) if rel.endswith('.toml') else '', 'git': git_flag(git, rel), 'used_by': ''})
    t_tree = time.time() - t0
    digest, n_enf = tree_digest(root, shas={r['key']: r['sha256'] for r in files})
    t1 = time.time(); ins, full = input_rows(drv, ctx, stages, cache, hash_inputs); t_in = time.time() - t1
    bad = required_problems(ins)
    plan = []
    for i, (s, u, kw, i_, outs, ups, cmds) in enumerate(full, 1):
        plan.append(dict(order=i, stage=s['id'], unit=u, scope=s['scope'], runner=s['runner'], gate='yes' if s['gate'] else '', n_inputs=len(i_ or []),
                         outputs=' ; '.join(outs), commands=' && '.join(' '.join(c) for c in cmds) if isinstance(cmds, list) else 'CONFIG PROBLEM: ' + str(cmds)))
    versions = {}
    for m in ('numpy', 'scipy', 'pandas', 'edlib'):
        try:
            import importlib.metadata as md
            versions[m] = md.version(m)
        except Exception: versions[m] = 'not found'
    return dict(freeze_id=f'FZ_{today()}_{digest[:12]}', created=now(), fp_version=FP_VERSION, root=root.replace('\\', '/'),
                genomes_toml=npath(genomes_toml).replace('\\', '/'), run_root=(ctx.run or ''), genomes=list(ctx.active),
                selected_configuration=(drv.step03_config().summary(drv.HERE) if hasattr(drv, 'step03_config') and os.path.isfile(os.path.join(drv.HERE, 'step03_config.py')) else {}),      # [2026-12-03] the record, its fingerprint, evidence, limitations and approval
                code_digest=digest, n_enforced_files=n_enf, complete=not bad, required_missing_or_empty=[r['path'] for r in bad],
                git=git, python=sys.version.split()[0], platform=platform.platform(), packages=versions,
                counts=dict(tree_files=len(files), tree_bytes=nbytes, inputs=len(ins), inputs_hashed=sum(1 for r in ins if r['sha256']),
                            inputs_bytes_hashed=sum(int(r['size'] or 0) for r in ins if r['sha256']), stage_instances=len(plan),
                            wsl_instances=sum(1 for p in plan if p['runner'] == 'wsl')),
                seconds=dict(tree=round(t_tree, 2), inputs=round(t_in, 2), per_tree_file=round(t_tree / max(1, len(files)), 4)),
                rule='comments and layout of .toml files do not count (parsed values are compared); code/ config/ dag/ and tools/freeze_lib.py are enforced by run; '
                     'tests/ and other tools/ are recorded; directories are listed, not hashed; an unchanged size + date of an input is accepted without re-reading unless --freeze-deep',
                files=files + ins, plan=plan)


def write_manifest(man, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    base = os.path.join(out_dir, f'FREEZE_MANIFEST_{today()}'); k = 1
    while os.path.exists(base + '.json'): k += 1; base = os.path.join(out_dir, f'FREEZE_MANIFEST_{today()}_r{k}')
    with open(base + '.tsv', 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\t'.join(MANIFEST_COLS) + '\n')
        for r in man['files']: fh.write('\t'.join(str(r.get(c, '')) for c in MANIFEST_COLS) + '\n')
    plan = base.replace('FREEZE_MANIFEST_', 'FREEZE_STAGE_PLAN_') + '.tsv'
    with open(plan, 'w', encoding='utf-8', newline='\n') as fh:
        cols = ['order', 'stage', 'unit', 'scope', 'runner', 'gate', 'n_inputs', 'outputs', 'commands']
        fh.write('\t'.join(cols) + '\n')
        for r in man['plan']: fh.write('\t'.join(str(r[c]) for c in cols) + '\n')
    man = dict(man, manifest_tsv=(base + '.tsv').replace('\\', '/'), stage_plan_tsv=plan.replace('\\', '/'))
    for p in (base + '.json', os.path.join(out_dir, 'FREEZE_CURRENT.json')):
        with open(p, 'w', encoding='utf-8', newline='\n') as fh: json.dump(man, fh, indent=1, ensure_ascii=False)
    return base


def verify(man, root, genomes_toml=None, run_root=None, deep=False, quick=False, cache=None, memo=None):
    """(problems, notes): each (kind, what, detail). problems make `run` refuse. quick = code / config / dag only (before every unit)"""
    problems, notes = [], []
    if not quick:
        if genomes_toml and npath(genomes_toml).replace('\\', '/') != man.get('genomes_toml'):
            problems.append(('OTHER_CONFIG', str(genomes_toml), f'the freeze was made for {man.get("genomes_toml")}'))
        if run_root is not None and npath(run_root or '.') != npath(man.get('run_root') or '.'):
            problems.append(('OTHER_RUN_ROOT', str(run_root), f'the freeze was made for run root {man.get("run_root")}'))
        if not man.get('complete'):
            miss = man.get('required_missing_or_empty', [])
            problems.append(('INCOMPLETE_FREEZE', f'{len(miss)} required input(s) missing or empty when the freeze was made', '; '.join(miss[:5])))
    known = set()
    for r in man['files']:
        cls = r['class']
        if cls in ('code', 'test', 'tool', 'config', 'dag', 'env'):
            rel = r['key']; known.add(rel); enf = enforced(cls, rel)
            if quick and not enf: continue
            p = os.path.join(root, rel); sink = problems if enf else notes
            if not os.path.isfile(p): sink.append(('REMOVED', rel, 'file of the frozen tree is gone')); continue
            s = _stat_sha(p, memo)
            if s != r['sha256']:
                if rel.endswith('.toml') and r.get('values_sha256') and toml_values_sha(p) == r['values_sha256']:
                    notes.append(('COMMENT_ONLY', rel, 'bytes changed, parsed values identical (comments / layout do not count)'))
                else: sink.append(('CHANGED', rel, f'sha256 {r["sha256"][:12]} -> {s[:12]}' + (' (a VALUE changed)' if rel.endswith('.toml') else '')))
        elif not quick and r.get('sha256'):
            p = r['path']
            if not os.path.isfile(p): problems.append(('REMOVED', p, 'frozen input is gone')); continue
            st = os.stat(p); same = st.st_size == r['size'] and st.st_mtime_ns == r.get('mtime_ns')
            if deep or not same:
                s = cache.sha(p) if cache else sha256_file(p)
                if s != r['sha256']: problems.append(('CHANGED', p, f'input sha256 {r["sha256"][:12]} -> {s[:12]}'))
                elif not same: notes.append(('TOUCHED', p, 'date changed, content identical'))
    for cls, rel, p in tree_files(root, classes=RUN_CLASSES if quick else None):
        if rel not in known: (problems if enforced(cls, rel) else notes).append(('ADDED', rel, 'file is not in the freeze manifest'))
    return problems, notes


class Guard:
    """the freeze of a run: check() at the start (all), check(quick=True) before every unit (code / config / dag; stat first)"""
    def __init__(self, manifest_path, root, genomes_toml, run_root):
        self.path = manifest_path; self.root = root; self.cfg = genomes_toml; self.run = run_root; self.memo = {}
        self.man = json.load(open(manifest_path, encoding='utf-8')); self.id = self.man.get('freeze_id', '?'); self.lock = threading.Lock()

    def check(self, quick=False, deep=False):
        with self.lock: return verify(self.man, self.root, self.cfg, self.run, deep=deep, quick=quick, memo=self.memo)

    @staticmethod
    def text(problems, limit=25):
        L = [f'   {k:<18}{w}  ({d})' for k, w, d in problems[:limit]]
        if len(problems) > limit: L.append(f'   ... and {len(problems) - limit} more')
        return '\n'.join(L)


def find_freeze(run_root, explicit=None):
    if explicit: return explicit
    p = os.path.join(run_root or '', 'freeze', 'FREEZE_CURRENT.json')
    return p if run_root and os.path.isfile(p) else None


# ------------------------------------------------------------------------------------------------------------------ run receipt
RECEIPT_COLS = ['run_id', 'stage', 'unit', 'runner', 'gate', 'exit_state', 'exit_code', 'started', 'wall_seconds', 'n_inputs', 'inputs_bytes', 'inputs_sha256',
                'n_outputs', 'outputs_bytes', 'outputs_sha256', 'seconds_per_input_mb', 'evidence_status_counts', 'fingerprint', 'freeze_id', 'note', 'command_seconds', 'cpu_seconds', 'cores_used', 'peak_rss_mb']
SCRIPTS_COLS = ['run_id', 'stage', 'unit', 'command_no', 'script', 'role', 'processes', 'wall_seconds', 'cpu_seconds', 'cpu_user_seconds', 'cpu_system_seconds', 'cores_used', 'peak_rss_mb', 'read_mb', 'write_mb',
                'exit_code', 'samples', 'cpu_source', 'script_path', 'script_sha256']      # rows of code/proc_profile.py
PIN_COLS = ['path', 'sha256_lf', 'lines', 'kind']
PIN_DIRS = ('code', 'tools', 'tests', 'benchmarks', 'dag', 'docs', 'figures'); PIN_EXT = {'.py': 'python', '.sh': 'shell', '.bash': 'shell', '.ps1': 'shell', '.r': 'R', '.pl': 'perl', '.awk': 'awk', '.toml': 'stage list'}
FILES_COLS = ['run_id', 'stage', 'unit', 'role', 'path', 'state', 'size', 'sha256']
HASHED_STATES = ('DONE', 'FAILED', 'OUTPUT_ABSENT')


def evidence_counts(paths, max_bytes=50 << 20):
    """counts of the evidence vocabulary in the status columns of the .tsv outputs of a unit (files over 50 MB are not read)"""
    c = {}
    for p in paths:
        if not p.lower().endswith('.tsv') or not os.path.isfile(p) or os.path.getsize(p) > max_bytes: continue
        try:
            with open(p, encoding='utf-8', errors='replace', newline='') as fh:
                rd = csv.reader(fh, delimiter='\t', quoting=csv.QUOTE_NONE); head = next(rd, [])
                idx = [i for i, h in enumerate(head) if 'status' in h.lower()]
                if not idx: continue
                for row in rd:
                    for i in idx:
                        if i < len(row) and row[i] in EVIDENCE_VOCAB: c[row[i]] = c.get(row[i], 0) + 1
        except OSError: continue
    return ';'.join(f'{k}={c[k]}' for k in EVIDENCE_VOCAB if k in c)


def unit_totals(rows):
    """totals of the commands of one unit (rows of code/proc_profile.py); a value that was not measured for every command is blank"""
    c = [r for r in rows if r['role'] == 'total']
    if not c: return {}
    add = lambda k: round(sum(float(r[k]) for r in c), 2) if all(r[k] != '' for r in c) else ''
    w, u = add('wall_seconds'), add('cpu_seconds'); m = [r['peak_rss_mb'] for r in c]
    return dict(command_seconds=w, cpu_seconds=u, cores_used=round(u / w, 2) if u != '' and w else '', peak_rss_mb=max(map(float, m)) if '' not in m else '')


def package_versions(names=('numpy', 'pandas', 'scipy', 'edlib', 'psutil', 'matplotlib', 'networkx', 'scikit-learn')):
    from importlib import metadata
    out = dict(python=platform.python_version())
    for n in names:
        try: out[n] = metadata.version(n)
        except metadata.PackageNotFoundError: out[n] = 'absent'
    return out


# ------------------------------------------------------------------------------------------------------------------ script pins
def sha_lf(p):
    """(sha256, lines) of a text file with LF line ends: the same for a Windows and a Linux checkout"""
    with open(p, 'rb') as fh: b = fh.read().replace(b'\r\n', b'\n')
    return hashlib.sha256(b).hexdigest(), b.count(b'\n')


def pin_rows(root):
    """path -> (sha256, lines, kind) of every script of the tree"""
    out = {}
    for d in PIN_DIRS:
        for dp, dn, fn in os.walk(os.path.join(root, d)):
            dn[:] = sorted(x for x in dn if x not in SKIP_DIRS)
            for f in fn:
                k = PIN_EXT.get(os.path.splitext(f)[1].lower())
                if k: p = os.path.join(dp, f); out[os.path.relpath(p, root).replace('\\', '/')] = (*sha_lf(p), k)
    return out


def pins_path(root): return os.path.join(root, 'docs', 'SCRIPT_PINS.tsv')


def pins_write(root):
    r = pin_rows(root)
    with open(pins_path(root), 'w', encoding='utf-8', newline='\n') as fh: fh.write('\t'.join(PIN_COLS) + '\n' + ''.join(f'{k}\t{h}\t{n}\t{c}\n' for k, (h, n, c) in sorted(r.items())))
    return len(r)


def pins_check(root):
    """-> dict(state EQUAL | DIFFERENT | NO_PIN_FILE, n, sha256 of the pin file, differences [(CHANGED | ADDED | REMOVED, path)])"""
    p = pins_path(root)
    if not os.path.isfile(p): return dict(state='NO_PIN_FILE', n=0, pin_file_sha256='', differences=[])
    with open(p, encoding='utf-8', newline='') as fh: old = {r['path']: r['sha256_lf'] for r in csv.DictReader(fh, delimiter='\t')}
    new = {k: v[0] for k, v in pin_rows(root).items()}
    d = [('CHANGED', k) for k in sorted(old) if k in new and old[k] != new[k]] + [('ADDED', k) for k in sorted(new) if k not in old] + [('REMOVED', k) for k in sorted(old) if k not in new]
    return dict(state='DIFFERENT' if d else 'EQUAL', n=len(old), pin_file_sha256=sha_lf(p)[0], differences=d)


class Receipt:
    """the receipt of one `run` call, written as the run goes (a stopped run keeps its rows)"""
    def __init__(self, run_root, argv, freeze_id='', hash_files=True, root=None, genomes_toml=''):
        self.dir = os.path.join(run_root, 'logs', 'receipts'); os.makedirs(self.dir, exist_ok=True)
        rid = datetime.datetime.now().strftime('%Y%m%d_%H%M%S'); k = 1; self.run_id = rid
        while os.path.exists(os.path.join(self.dir, f'RUN_RECEIPT_{self.run_id}.tsv')): k += 1; self.run_id = f'{rid}_{k}'
        self.path = os.path.join(self.dir, f'RUN_RECEIPT_{self.run_id}.tsv'); self.files = self.path[:-4] + '_files.tsv'; self.scripts = self.path[:-4] + '_scripts.tsv'
        self.freeze_id = freeze_id; self.hash = hash_files; self.rows = []; self.lock = threading.Lock(); self.t0 = time.time()
        self.cache = HashCache(os.path.join(self.dir, 'hash_cache.json'))
        self.meta = dict(run_id=self.run_id, started=now(), command=' '.join(argv), run_root=run_root.replace('\\', '/'), genomes_toml=str(genomes_toml).replace('\\', '/'),
                         freeze_id=freeze_id or 'NOT_FROZEN', files_hashed=bool(hash_files), git_head=git_head(root) if root else '')
        for p, cols in ((self.path, RECEIPT_COLS), (self.files, FILES_COLS), (self.scripts, SCRIPTS_COLS)):
            with open(p, 'w', encoding='utf-8', newline='\n') as fh: fh.write('\t'.join(cols) + '\n')

    def _entry(self, p):
        p = p.lstrip('?')
        if os.path.isdir(p): return 'DIRECTORY', '', ''
        if not os.path.isfile(p): return 'ABSENT', '', ''
        return 'OK', os.path.getsize(p), (self.cache.sha(p) if self.hash else '')

    def _side(self, paths):
        ent = [(p.lstrip('?'),) + self._entry(p) for p in sorted(set(paths))]
        nb = sum(e[2] for e in ent if e[1] == 'OK')
        dig = hashlib.sha256(canon([[e[0], e[1], e[3] or e[2]] for e in ent]).encode()).hexdigest() if ent else ''
        return ent, nb, dig

    def unit(self, s, u, state, rc, t0, ins=(), outs=(), fp='', note='', scripts=()):
        wall = time.time() - t0; r = dict.fromkeys(RECEIPT_COLS, '')
        r.update(run_id=self.run_id, stage=s['id'], unit=u, runner=s['runner'], gate='yes' if s['gate'] else '', exit_state=state, exit_code=rc,
                 started=datetime.datetime.fromtimestamp(t0).strftime('%Y-%m-%d %H:%M:%S'), wall_seconds=round(wall, 2), fingerprint=fp, freeze_id=self.freeze_id or 'NOT_FROZEN', note=note)
        r.update(unit_totals(scripts)); srows = []
        for x in scripts:      # one row per command and per script of it, with the hash of the script that ran
            p = x['script_path']; m = re.match(r'^/mnt/([a-z])/(.*)$', p); p = f'{m.group(1)}:/{m.group(2)}' if m else p
            y = dict(x, run_id=self.run_id, stage=s['id'], unit=u, script_sha256=sha_lf(p)[0] if p and os.path.isfile(p) else ''); srows.append([y[c] for c in SCRIPTS_COLS])
        lines = []
        if state in HASHED_STATES:
            ei, bi, di = self._side(ins); eo, bo, do = self._side(outs)
            r.update(n_inputs=len(ei), inputs_bytes=bi, inputs_sha256=di, n_outputs=len(eo), outputs_bytes=bo, outputs_sha256=do,
                     seconds_per_input_mb=round(wall / (bi / 1e6), 4) if bi else '', evidence_status_counts=evidence_counts([e[0] for e in eo]))
            lines = [[self.run_id, s['id'], u, role, e[0], e[1], e[2], e[3]] for role, ent in (('input', ei), ('output', eo)) for e in ent]
        with self.lock:
            self.rows.append(r)
            with open(self.path, 'a', encoding='utf-8', newline='\n') as fh: fh.write('\t'.join(str(r[c]) for c in RECEIPT_COLS) + '\n')
            if srows:
                with open(self.scripts, 'a', encoding='utf-8', newline='\n') as fh:
                    for l in srows: fh.write('\t'.join(str(v) for v in l) + '\n')
            if lines:
                with open(self.files, 'a', encoding='utf-8', newline='\n') as fh:
                    for l in lines: fh.write('\t'.join(str(x) for x in l) + '\n')
        return r

    def not_run(self, rows):
        """[2026-12-01] <receipt>_not_run.tsv: every stage (unit) that was NOT run in this call, with its reason: planned units
        (NOT_RUN_UPSTREAM, NOT_RUN_STAGE_STOPPED, NOT_REACHED) and stages outside the plan (NOT_ENABLED, NOT_SELECTED, NO_UNIT)"""
        p = self.path[:-4] + '_not_run.tsv'
        with open(p, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write('run_id\tstage\tunit\tstate\treason\n')
            for sid, u, st, why in rows: fh.write('\t'.join([self.run_id, sid, u, st, str(why).replace('\t', ' ').replace('\n', ' ')]) + '\n')
        self.meta['not_run_tsv'] = p.replace('\\', '/'); self.meta['not_run'] = len(rows)
        return p

    def _cpu(self, rs):
        """CPU seconds, cores used and peak memory of a stage; CPU is blank when one of its units was not measured"""
        m = [r for r in rs if r['exit_state'] in HASHED_STATES]; pk = [r['peak_rss_mb'] for r in m if r['peak_rss_mb'] != '']
        if not m or any(r['cpu_seconds'] == '' for r in m): return '', '', max(pk, default='')
        c, w = sum(r['cpu_seconds'] for r in m), sum(r['command_seconds'] for r in m); return round(c, 2), round(c / w, 2) if w else '', max(pk, default='')

    def close(self, rc):
        by = {}
        for r in self.rows: by.setdefault(r['stage'], []).append(r)
        with open(self.path[:-4] + '_stages.tsv', 'w', encoding='utf-8', newline='\n') as fh:
            fh.write('run_id\tstage\tn_units\texit_states\twall_seconds_total\tseconds_per_unit_mean\tseconds_per_unit_min\tseconds_per_unit_max\tevidence_status_counts\tcpu_seconds_total\tcores_used\tpeak_rss_mb\n')
            for sid, rs in by.items():
                done = [float(r['wall_seconds']) for r in rs if r['exit_state'] == 'DONE']
                st = {}
                for r in rs: st[r['exit_state']] = st.get(r['exit_state'], 0) + 1
                ev = {}
                for r in rs:
                    for kv in filter(None, r['evidence_status_counts'].split(';')):
                        k, v = kv.split('='); ev[k] = ev.get(k, 0) + int(v)
                fh.write('\t'.join(map(str, [self.run_id, sid, len(rs), ';'.join(f'{k}={v}' for k, v in sorted(st.items())), round(sum(float(r['wall_seconds']) for r in rs), 2),
                                             round(sum(done) / len(done), 2) if done else '', round(min(done), 2) if done else '', round(max(done), 2) if done else '',
                                             ';'.join(f'{k}={ev[k]}' for k in EVIDENCE_VOCAB if k in ev), *self._cpu(rs)])) + '\n')
        st = {}
        for r in self.rows: st[r['exit_state']] = st.get(r['exit_state'], 0) + 1
        self.meta.update(finished=now(), exit_code=rc, wall_seconds=round(time.time() - self.t0, 1), units=len(self.rows), exit_states=st,
                         hash_seconds=round(self.cache.seconds, 1), hash_bytes=self.cache.bytes, receipt_tsv=self.path.replace('\\', '/'))
        with open(self.path[:-4] + '.json', 'w', encoding='utf-8', newline='\n') as fh: json.dump(self.meta, fh, indent=1, ensure_ascii=False)
        self.cache.save()
        return self.path


# ------------------------------------------------------------------------------------------------------------------ tests status
def run_tests(root, out_dir, tmp=None, only=None, timeout=TEST_SECONDS_MAX):
    """run tests/test_*.py one by one (each at most 5 minutes) and write TEST_STATUS_<date>.tsv tied to the code digest.
    A later call with --only keeps the rows of the other tests when they were measured on the same code digest."""
    os.makedirs(os.path.join(out_dir, 'test_logs'), exist_ok=True)
    digest, _ = tree_digest(root); path = os.path.join(out_dir, f'TEST_STATUS_{today()}.tsv'); old = {}
    if os.path.exists(path):
        for r in csv.DictReader(open(path, encoding='utf-8'), delimiter='\t'):
            if r.get('code_digest') == digest: old[r['test']] = r
    tests = sorted(glob.glob(os.path.join(root, 'tests', 'test_*.py')))
    if only: tests = [t for t in tests if any(o in os.path.basename(t) for o in only)]
    env = dict(os.environ, PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1')
    if tmp:
        os.makedirs(tmp, exist_ok=True); env.update(TMP=tmp, TEMP=tmp, TMPDIR=tmp)
    for t in tests:
        name = os.path.basename(t); log = os.path.join(out_dir, 'test_logs', name + '.log'); t0 = time.time()
        try:
            r = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', t], cwd=root, env=env, capture_output=True, text=True, encoding='utf-8', errors='replace', timeout=timeout)
            rc = r.returncode; out = (r.stdout or '') + (r.stderr or ''); state = 'PASS' if rc == 0 else 'FAIL'
        except subprocess.TimeoutExpired as e:
            rc = ''; out = str(e.stdout or '') + str(e.stderr or ''); state = 'TIMEOUT'
        sec = round(time.time() - t0, 1)
        open(log, 'w', encoding='utf-8', newline='\n').write(out)
        old[name] = dict(test=name, state=state, exit_code=rc, seconds=sec, code_digest=digest, date=now(), log=log.replace('\\', '/'))
        print(f'   {state:<8}{sec:>7.1f} s  {name}', flush=True)
    cols = ['test', 'state', 'exit_code', 'seconds', 'code_digest', 'date', 'log']
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\t'.join(cols) + '\n')
        for k in sorted(old): fh.write('\t'.join(str(old[k][c]) for c in cols) + '\n')
    return path, old


def read_tests(root, out_dir, digest):
    """(path, {test: row} measured on THIS code digest, all test names of the tree, n rows measured on another digest)"""
    names = sorted(os.path.basename(t) for t in glob.glob(os.path.join(root, 'tests', 'test_*.py')))
    files = sorted(glob.glob(os.path.join(out_dir, 'TEST_STATUS_*.tsv')))
    if not files: return None, {}, names, 0
    rows = list(csv.DictReader(open(files[-1], encoding='utf-8'), delimiter='\t'))
    return files[-1], {r['test']: r for r in rows if r.get('code_digest') == digest}, names, sum(1 for r in rows if r.get('code_digest') != digest)


# ------------------------------------------------------------------------------------------------------------------ readiness
def _resources(paths):
    out = []
    for label, p in paths:
        d = os.path.splitdrive(os.path.abspath(p or '.'))[0] + os.sep
        try: u = shutil.disk_usage(d); out.append(f'{label}: drive {d} free {u.free / 1e9:.1f} GB of {u.total / 1e9:.0f} GB')
        except OSError: out.append(f'{label}: drive {d} not readable')
    try:
        import ctypes
        class MS(ctypes.Structure):
            _fields_ = [('dwLength', ctypes.c_ulong), ('dwMemoryLoad', ctypes.c_ulong)] + [(n, ctypes.c_ulonglong) for n in
                        ('ullTotalPhys', 'ullAvailPhys', 'ullTotalPageFile', 'ullAvailPageFile', 'ullTotalVirtual', 'ullAvailVirtual', 'ullAvailExtendedVirtual')]
        m = MS(); m.dwLength = ctypes.sizeof(MS); ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
        out.append(f'RAM: free {m.ullAvailPhys / 1e9:.1f} GB of {m.ullTotalPhys / 1e9:.1f} GB (at {now()})')
    except Exception: out.append('RAM: not measured on this platform')
    out.append(f'CPU: {os.cpu_count()} logical')
    return out


def read_decisions(path, ids):
    d = {}
    if path and os.path.isfile(path):
        for r in csv.DictReader(open(path, encoding='utf-8', errors='replace'), delimiter='\t', quoting=csv.QUOTE_NONE):
            if r.get('decision_id') in ids: d[r['decision_id']] = r
    return d


def read_checklist(path):
    """[(file line number, ticked, text)] of the `- [ ]` lines of a checklist, with the section letter of RUN2 (## A. ...)"""
    out = []; sec = ''
    for i, line in enumerate(open(path, encoding='utf-8').read().splitlines(), 1):
        m = re.match(r'^##\s+([A-Z])\.', line)
        if m: sec = m.group(1)
        m = re.match(r'^\s*-\s*\[( |x|X)\]\s*(.*)$', line)
        if m: out.append((i, m.group(1) != ' ', m.group(2).strip(), sec))
    return out


def item_ids(items_tsv, checklist_name):
    d = {}
    if items_tsv and os.path.isfile(items_tsv):
        for r in csv.DictReader(open(items_tsv, encoding='utf-8', errors='replace'), delimiter='\t', quoting=csv.QUOTE_NONE):
            for part in (r.get('source_spec') or '').split(';'):       # an item may cite several sources: only the part that names this checklist
                m = re.search(r'\(L(\d+)\)\s*$', part) if checklist_name in part else None
                if m: d.setdefault(int(m.group(1)), r['item_id'])
    return d


def _sub(drv_path, cmd, genomes_toml, run_root, out_file):
    c = [sys.executable, '-B', '-P', '-X', 'utf8', drv_path, cmd, '--genomes-toml', genomes_toml] + (['--run-root', run_root] if run_root else [])
    t0 = time.time(); r = subprocess.run(c, capture_output=True, text=True, encoding='utf-8', errors='replace')
    with open(out_file, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(f'$ {" ".join(c)}\n# {now()}  exit code {r.returncode}  {time.time() - t0:.1f} s\n\n' + (r.stdout or '') + (('\n[stderr]\n' + r.stderr) if r.stderr else ''))
    return r.returncode, r.stdout or '', ' '.join(c), round(time.time() - t0, 1)


def readiness(drv, ctx, stages, root, genomes_toml, out_dir, args):
    import importlib.util
    spec = importlib.util.spec_from_file_location('freeze_checklist', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'freeze_checklist.py'))
    CL = importlib.util.module_from_spec(spec); spec.loader.exec_module(CL)
    os.makedirs(out_dir, exist_ok=True); d = today(); ev = lambda p: p.replace('\\', '/')
    checklists = getattr(args, 'checklists', None) or CL.CHECKLIST_DIR
    wc = getattr(args, 'work_control', None) or CL.WORK_CONTROL
    res = {}      # check name -> (status, text, evidence path)
    drv_path = os.path.join(drv.HERE, 'satchain_v5.py')
    # 1 check-config and 2 dry-run: real calls of the driver, output kept
    ins, full = input_rows(drv, ctx, stages, hash_files=False); bad = required_problems(ins); state_of = {drv.norm(r['path']): r['state'] for r in ins}
    f = os.path.join(out_dir, f'CHECK_CONFIG_{d}.txt'); rc, out, cmd_cc, sec = _sub(drv_path, 'check-config', genomes_toml, ctx.run, f)
    # check-config prints MISSING for every absent path of every genome. Three kinds: genome not in use (use = false), a path a stage of
    # the run writes (expected before the run: prep_genome, seeds_rekey), and the rest, which is what fails this check
    gen = ''; used = True; unused = []; by_stage = []; real = []
    for l in out.splitlines():
        m = re.match(r'^\[(\w+)\].*\buse=(True|False)\b', l)
        if m: gen, used = m.group(1), m.group(2) == 'True'; continue
        if l.startswith('[paths]'): gen = ''; continue
        m = re.match(r'^\s+MISSING\s+(\w+) = (.*)$', l)
        if not m or not gen: continue
        item = f'{gen}.{m.group(1)} = {m.group(2).strip()}'
        (unused if not used else by_stage if state_of.get(drv.norm(m.group(2).strip())) == 'PRODUCED_BY_STAGE' else real).append(item)
    res['check_config'] = ('FAIL' if real else 'PASS', f'exit {rc}; MISSING lines: {len(real)} of genomes in use that no stage writes' + (' (' + '; '.join(real[:6]) + ')' if real else '')
                           + f', {len(by_stage)} written by a stage of the run (expected before the run), {len(unused)} of genomes with use = false', ev(f))
    f = os.path.join(out_dir, f'DRY_RUN_{d}.txt'); rc, out, cmd_dr, sec_dr = _sub(drv_path, 'dry-run', genomes_toml, ctx.run, f)
    m = re.search(r'== dry-run: (\d+) stage instances, (\d+) problems', out)
    res['dry_run'] = ('PASS' if rc == 0 and m and m.group(2) == '0' else 'FAIL', (f'{m.group(1)} stage instances, {m.group(2)} problems' if m else f'exit {rc}, no summary line') + f' ({sec_dr} s)', ev(f))
    # 3 inputs: existence and size (no hashing here; the freeze manifest holds the hashes)
    f = os.path.join(out_dir, f'INPUTS_STATE_{d}.tsv')
    with open(f, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('class\tkey\tpath\trequired\tstate\tsize\tused_by\n')
        for r in ins: fh.write('\t'.join(str(r[c]) for c in ('class', 'key', 'path', 'required', 'state', 'size', 'used_by')) + '\n')
    res['pinned_inputs'] = ('FAIL' if bad else 'PASS', f'{len(bad)} required input(s) missing or empty of {sum(1 for r in ins if r["required"] == "yes")}' +
                            (': ' + '; '.join(f'{r["path"]} [{r["state"]}]' for r in bad[:8]) if bad else ''), ev(f))
    # 4 freeze manifest
    fz = getattr(args, 'freeze', None) or (os.path.join(out_dir, 'FREEZE_CURRENT.json') if os.path.isfile(os.path.join(out_dir, 'FREEZE_CURRENT.json')) else find_freeze(ctx.run))
    man = None; memo = {}; digest, n_enf = tree_digest(root, memo)
    if fz and os.path.isfile(fz):
        man = json.load(open(fz, encoding='utf-8')); pr, no = verify(man, root, genomes_toml, ctx.run, memo=memo)
        res['freeze_manifest'] = ('FAIL' if pr else 'PASS', f'{man["freeze_id"]} of {man["created"]}: ' + (f'{len(pr)} difference(s) between the tree / inputs and the freeze: ' + '; '.join(f'{k} {w}' for k, w, _ in pr[:6]) if pr else
                                  f'tree and inputs equal the freeze ({man["counts"]["tree_files"]} tree files, {man["counts"]["inputs_hashed"]} inputs hashed)'), ev(man.get('manifest_tsv', fz)))
        res['stage_plan'] = ('PASS' if os.path.isfile(man.get('stage_plan_tsv', '')) else 'FAIL', f'{man["counts"]["stage_instances"]} stage instances ({man["counts"]["wsl_instances"]} in WSL) with commands and target outputs', ev(man.get('stage_plan_tsv', '')))
    else:
        res['freeze_manifest'] = ('FAIL', 'no freeze manifest found (run: satchain_v5.py freeze)', '')
        res['stage_plan'] = ('FAIL', 'no freeze manifest, so no frozen stage plan', '')
    # 5 git
    git = git_state(root)
    if not git['available']: res['git_committed'] = ('NOT_TESTED', 'the tree is not a git working tree (or git is not on the path)', '')
    else:
        f = os.path.join(out_dir, f'GIT_STATE_{d}.txt')
        open(f, 'w', encoding='utf-8', newline='\n').write(f'# read-only: git --no-optional-locks status --porcelain / rev-parse / diff --stat   ({now()})\nHEAD {git["head"]}\nbranch {git["branch"]}\n'
                                                           f'diff --stat: {git["diff_stat"]}\nuncommitted paths: {git["n_uncommitted"]}\n' + ''.join(f'{a}\t{b}\n' for a, b in git['uncommitted']))
        res['git_committed'] = ('PASS' if git['n_uncommitted'] == 0 else 'FAIL', f'HEAD {git["head"][:10]} ({git["branch"]}); {git["n_uncommitted"]} uncommitted path(s)' +
                                (' (changed or untracked: the code that would run is not a recorded revision; committing is the author\'s decision)' if git['n_uncommitted'] else ''), ev(f))
    # 6 tests
    tf, trows, tnames, tother = read_tests(root, out_dir, digest)
    def tests_check(names, label):
        if not names: return ('NOT_TESTED', f'{label}: no such test file in tests/', '')
        if tf is None: return ('NOT_TESTED', f'{label}: no TEST_STATUS file (run: satchain_v5.py run-tests)', '')
        notrun = [n for n in names if n not in trows]; failed = [n for n in names if n in trows and trows[n]['state'] != 'PASS']
        if failed: return ('FAIL', f'{label}: {len(failed)} of {len(names)} not passing on this code: ' + ', '.join(f'{n} [{trows[n]["state"]}]' for n in failed[:8]), ev(tf))
        if notrun: return ('NOT_TESTED', f'{label}: {len(notrun)} of {len(names)} test files have no result on this code digest' + (f' ({tother} rows of the status file are from another code state)' if tother else '') + ': ' + ', '.join(notrun[:5]) + (' ...' if len(notrun) > 5 else ''), ev(tf))
        return ('PASS', f'{label}: {len(names)} test file(s) pass on code digest {digest[:12]}', ev(tf))
    res['tests_all'] = tests_check(tnames, 'all tests')
    slow = [n for n in tnames if n in trows and float(trows[n]['seconds'] or 0) > TEST_SECONDS_MAX or (n in trows and trows[n]['state'] == 'TIMEOUT')]
    res['tests_budget'] = (('FAIL', f'{len(slow)} test file(s) over {TEST_SECONDS_MAX} s: ' + ', '.join(slow[:8]), ev(tf)) if slow else
                           ('NOT_TESTED', f'{sum(1 for n in tnames if n not in trows)} of {len(tnames)} test files not timed on this code', ev(tf or '')) if any(n not in trows for n in tnames) else
                           ('PASS', f'every test file at most {TEST_SECONDS_MAX} s (slowest {max((float(trows[n]["seconds"]) for n in tnames), default=0):.0f} s)', ev(tf)))
    # 7 resources, benchmarks, receipts
    resl = _resources([('run root', ctx.run), ('code tree', root)])
    f = os.path.join(out_dir, f'RESOURCES_{d}.txt'); open(f, 'w', encoding='utf-8', newline='\n').write('\n'.join(resl) + '\n')
    # [2026-12-01, coordinator decision 25] the required free space has a default: settings.toml [freeze] min_free_gb, else MIN_FREE_GB_DEFAULT
    # (100 GB, a PROPOSAL); --min-free-gb N overrides it; a negative value = judge nothing (the behaviour before 2026-12-01)
    minfree = getattr(args, 'min_free_gb', None); src = 'given by the caller (--min-free-gb)'
    if minfree is None:
        sv = getattr(ctx, 'settings', {}).get('freeze', {}).get('min_free_gb')
        minfree, src = (float(sv), 'PROPOSAL default: settings.toml [freeze] min_free_gb') if sv is not None else (MIN_FREE_GB_DEFAULT, 'PROPOSAL default of tools/freeze_lib.py MIN_FREE_GB_DEFAULT; settings.toml [freeze] min_free_gb is not set')
    if minfree < 0: res['resources'] = ('NOT_TESTED', '; '.join(resl) + f'. The required amount is negative ({src}), so nothing is judged', ev(f))
    else:
        free = shutil.disk_usage(os.path.splitdrive(os.path.abspath(ctx.run or '.'))[0] + os.sep).free / 1e9
        res['resources'] = ('PASS' if free >= minfree else 'FAIL', f'run-root drive free {free:.1f} GB, required {minfree:g} GB ({src}); ' + '; '.join(resl[1:]), ev(f))
    print(f'readiness, resources line: required free space on the run-root drive = {minfree:g} GB ({src}) -> {res["resources"][0]}', flush=True)
    bench = sorted(x for g_ in (getattr(args, 'benchmark', None) or [os.path.join(out_dir, 'BENCHMARK_*')]) for x in glob.glob(g_))
    res['benchmark'] = ('NOT_TESTED', 'benchmark file(s) present, read by the author, not judged by this tool: ' + '; '.join(ev(b) for b in bench[:6]), ev(bench[0])) if bench else \
                       ('NOT_TESTED', 'no benchmark file given (--benchmark FILE ...): no projected wall time of the run is on record here', '')
    recs = sorted(glob.glob(os.path.join(ctx.run or '', 'logs', 'receipts', 'RUN_RECEIPT_*.json'))) if ctx.run else []
    res['run_receipt'] = ('NOT_TESTED', (f'{len(recs)} run receipt(s) in the run root; the latest is listed, its content is for the review' if recs else 'the run has not started: no receipt in the run root'), ev(recs[-1]) if recs else '')
    res['needs_run'] = ('NOT_TESTED', 'can only be checked on the outputs of the production run, which has not started', '')
    res['wsl'] = ('NOT_TESTED', f'wsl.exe {"is" if shutil.which("wsl.exe") else "is NOT"} on the path; WSL was not started (worker rule: no WSL), so the WSL stages are not probed', '')
    ads = read_decisions(os.path.join(wc, 'AUTHOR_DECISIONS.tsv'), {a for l in CL.LINES for a in l.get('ad', [])})
    def one(name):
        if name in res: return res[name]
        if name.startswith('test:'):
            names = [n for n in tnames if any(fnmatch.fnmatch(n, pat) for pat in name[5:].split(','))]
            res[name] = tests_check(names, name[5:]); return res[name]
        if name.startswith('src:'):          # src:<file under the tree>:<word,word>  -> is the feature wired in the code at all
            _, rel, words = name.split(':', 2); p = os.path.join(root, rel)
            txt = open(p, encoding='utf-8', errors='replace').read() if os.path.isfile(p) else ''
            hit = [w for w in words.split(',') if w in txt]
            res[name] = ('PASS' if hit else 'FAIL', f'{rel} {"mentions " + ", ".join(hit) if hit else "has no mention of " + " / ".join(words.split(",")) + " (not wired)"}', ev(p)); return res[name]
        if name.startswith('note:'): return ('NOT_TESTED', name[5:], '')
        return ('NOT_TESTED', f'unknown check {name}', '')
    # the lines
    rows = []
    for key, fname in CL.FILES.items():
        path = os.path.join(checklists, fname); lines = read_checklist(path) if os.path.isfile(path) else []
        want = [l for l in CL.LINES if l['checklist'] == key]; ids = item_ids(os.path.join(wc, 'ITEMS.tsv'), fname)
        if len(lines) != len(want):
            rows.append(dict(line_id=f'{key}.FILE', checklist=key, file_line='', ticked='', item_id='', status='FAIL', requirement=f'{fname}: {len(lines)} checklist lines found, the tool knows {len(want)}',
                             checks='', detail='the checklist file changed or is absent: update tools/freeze_checklist.py', decisions='', evidence=ev(path)))
        for i, l in enumerate(want):
            ln, ticked, text, sec = lines[i] if i < len(lines) else ('', False, l.get('short', ''), '')
            cs = [(c,) + tuple(one(c)) for c in l.get('checks', [])]
            adt = []; open_ad = False
            for a in l.get('ad', []):
                r = ads.get(a)
                if r is None: adt.append(f'{a} not found in AUTHOR_DECISIONS.tsv'); open_ad = True
                else:
                    st = (r.get('status') or '').strip(); open_ad = open_ad or st != 'decided'
                    adt.append(f'{a} [{st}] {r.get("decision_key", "")}' + (f': {(r.get("proposed_choice") or "")[:140]}' if st == 'decided' else ''))
            sts = [c[1] for c in cs]
            status = 'AUTHOR' if l.get('author_only') else 'FAIL' if 'FAIL' in sts else 'NOT_TESTED' if ('NOT_TESTED' in sts or not sts) else 'AUTHOR' if open_ad else 'PASS'
            detail = ' | '.join(f'{c[0].split(":")[0] if c[0].startswith("note:") else c[0]}: {c[2]}' for c in cs if c[1] != 'PASS')
            if l.get('author_only'): detail = 'the author\'s line: this tool gives no verdict on it' + (' | ' + detail if detail else '')
            rows.append(dict(line_id=l['id'], checklist=key, file_line=ln, ticked='yes' if ticked else 'no', item_id=ids.get(ln, l.get('item', '')), status=status, requirement=text,
                             checks='; '.join(f'{c[0].split(":")[0] if c[0].startswith("note:") else c[0]}={c[1]}' for c in cs), detail=detail, decisions='; '.join(adt),
                             evidence='; '.join(dict.fromkeys(c[3] for c in cs if c[3]))))
    cnt = {s: sum(1 for r in rows if r['status'] == s) for s in STATUSES}
    base = os.path.join(out_dir, f'GO_NOGO_MANIFEST_{d}')
    cols = ['line_id', 'checklist', 'file_line', 'ticked', 'item_id', 'status', 'requirement', 'checks', 'detail', 'decisions', 'evidence']
    with open(base + '.tsv', 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows: fh.write('\t'.join(str(r[c]).replace('\t', ' ').replace('\n', ' ') for c in cols) + '\n')
        fh.write('\t'.join(['AUTHOR_GO', 'RUN2', '', '', 'SAT.RUN2.I007', 'AUTHOR', 'GO or NO-GO for the launch: written by the author only; this tool never fills it', '', '', '', '']) + '\n')
    wsl_st = sorted({s['id'] for s, u, *_ in full if s['runner'] == 'wsl'})
    L = [f'# GO / NO-GO readiness manifest of the SatChain v5.0 de novo rerun ({now()})', '',
         'This file LISTS the state of every line of the RUN1 and RUN2 checklists. It gives no verdict. The GO is the last block, and only the author fills it.',
         'PASS = the automatic checks of the line passed and cover the line. FAIL = a check failed (see detail). NOT_TESTED = no check of this tool covers the line, or the check was not run. AUTHOR = the line waits for the author.', '',
         '## What would run (not started by this tool)',
         f'- tree: `{ev(root)}`   config: `{ev(genomes_toml)}`   run root: `{ctx.run}`',
         f'- command: `python -B -P -X utf8 code/satchain_v5.py run --genomes-toml {ev(os.path.relpath(genomes_toml, root))} --run-root {ctx.run} --wsl-go` (with a freeze manifest in `<run root>/freeze`)',
         f'- scope: genomes {", ".join(ctx.active)}; {len(full)} stage instances, {len(wsl_st)} stages in WSL ({", ".join(wsl_st[:12])}{" ..." if len(wsl_st) > 12 else ""})',
         f'- code digest now: `{digest}` over {n_enf} files (code/ config/ dag/ + freeze library); freeze: {res["freeze_manifest"][1]}',
         f'- git (read only): {res["git_committed"][1]}', f'- resources: {"; ".join(resl)}', '',
         f'## Counts: PASS {cnt["PASS"]}, FAIL {cnt["FAIL"]}, NOT_TESTED {cnt["NOT_TESTED"]}, AUTHOR {cnt["AUTHOR"]} (of {len(rows)} lines)', '',
         '## What fails now']
    L += [f'- **{r["line_id"]}** ({r["item_id"]}): {r["detail"]}' for r in rows if r['status'] == 'FAIL'] or ['- nothing']
    L += ['', '## Automatic checks of today', '', '| check | result | what | evidence |', '|---|---|---|---|']
    L += [f'| {k} | {v[0]} | {v[1].replace("|", "/")} | {v[2]} |' for k, v in res.items() if not k.startswith('note:')]
    for key in CL.FILES:
        L += ['', f'## {key} checklist ({CL.FILES[key]})', '', '| line | item | state | requirement | what fails or is missing | author decisions | evidence |', '|---|---|---|---|---|---|---|']
        L += [f'| {r["line_id"]} | {r["item_id"]} | **{r["status"]}** | {r["requirement"].replace("|", "/")} | {r["detail"].replace("|", "/")} | {r["decisions"].replace("|", "/")} | {r["evidence"]} |' for r in rows if r['checklist'] == key]
    L += ['', '## Author decision (filled by the author only; no tool writes below this line)', '', 'GO / NO-GO: ______', '', 'Date: ______', '',
          f'Freeze id the decision applies to: ______ (today: {man["freeze_id"] if man else "no freeze manifest"})', '', 'Conditions / comments: ______', '']
    open(base + '.md', 'w', encoding='utf-8', newline='\n').write('\n'.join(L))
    return base, rows, cnt, res
