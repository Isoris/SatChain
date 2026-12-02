#!/usr/bin/env python3
"""adopt_units.py (SatChain v5.0, 2026-12-03, lane L25): units finished in ANOTHER run root, used in a new run root without running them
again. Called by the driver (`satchain_v5.py adopt --from-run OLD --run-root NEW [--apply]`). OLD is only read.

A unit has the verdict REUSE only when ALL of this holds (nothing is taken on trust, there is no override option):
  1 OLD has a done file with a v2 fingerprint made in a frozen run, and the receipt of that run lists its files with sha256
  2 commands and environment = those of this tree, after the run root and the tree path are replaced by placeholders
  3 every `code:` and `config:` part of the fingerprint = the part computed now (scripts + everything they load + attributed config values)
  4 every declared input has NOW the sha256 the receipt recorded when the unit ran (inputs inside OLD and inputs elsewhere)
  5 every declared output has NOW the sha256 the receipt recorded
  6 every enabled upstream unit that OLD finished is REUSE, and none is missing
Otherwise INVALID (the reasons are listed) or NOT_DONE. --apply needs a freeze manifest of NEW that verifies and the selected-configuration
check; it copies the outputs (dates kept, sha256 compared after the copy), the undeclared files written next to them while the unit ran
(role SIDE), writes the done file with the fingerprint of NEW, `adopted_from` (old root, freeze, run id, fingerprint, sha256 of the done
file) and a receipt row ADOPTED. Existing files of NEW are never overwritten. The table ADOPTION_<run id>.tsv lists every file."""
import csv, datetime, glob, hashlib, json, os, shutil, sys, time

PROBLEM_LIMIT = 6


def rel(path, subs):
    q = path.replace('\\', '/')
    for a, b in subs:
        if a and (q.lower() == a.lower() or q.lower().startswith(a.lower() + '/')): return b + q[len(a):]
    return q


def norm_text(t, subs):
    for a, b in subs:
        for x in {a, a[:1].lower() + a[1:], a[:1].upper() + a[1:]} - {''}: t = t.replace(x, b)      # f:/ and F:/ are the same drive
    return t


def main(drv, ctx, stages, args):
    F = drv.freeze_lib(); old = (args.from_run or '').replace('\\', '/').rstrip('/'); new = (ctx.run or '').replace('\\', '/').rstrip('/')
    if not old or not os.path.isdir(old): drv.die('adopt needs --from-run <finished run root>')
    if not new: drv.die('adopt needs --run-root <new run root>')
    if drv.norm(old) == drv.norm(new): drv.die('--from-run and --run-root are the same folder')
    sel = drv.selected_configuration(ctx, stages, None, args) if args.apply else None
    guard = None
    if args.apply:
        fz = F.find_freeze(ctx.run, getattr(args, 'freeze', None))
        if not fz or not os.path.isfile(fz): drv.die('adopt --apply needs the freeze manifest of the new run root (satchain_v5.py freeze). Nothing was copied.', 8)
        guard = F.Guard(fz, drv.ROOT, drv.GENOMES_TOML, ctx.run); pr, _ = guard.check()
        if pr: print(f'!! REFUSED: tree or inputs differ from the freeze {guard.id}:\n' + guard.text(pr)); return 8
    cfg = drv.load_toml(drv.GENOMES_TOML); octx = drv.Ctx(cfg, ctx.settings, old); octx.active = list(ctx.active); octx.subset = ctx.subset
    ofz = os.path.join(old, 'freeze', 'FREEZE_CURRENT.json'); oroot = ''
    if os.path.isfile(ofz):
        with open(ofz, encoding='utf-8') as fh: oroot = json.load(fh).get('root', '')
    root = drv.ROOT.replace('\\', '/')
    O = [(old, '{run}'), (oroot, '{tree}')]; N = [(new, '{run}'), (root, '{tree}')]; OM = [(old, '{run}'), (root, '{tree}'), (oroot, '{tree}')]
    drv.ANC.update(drv.ancestors(stages))
    rows = drv.plan(ctx, stages); orows = {(r[0]['id'], r[1]): r for r in drv.plan(octx, stages)}
    for r in rows:
        for x in r[5]: drv.UPDATED.setdefault(drv.norm(x), set()).add(r[0]['id'])
    want = set(args.stages) or None
    cache = F.HashCache(os.path.join(args.out_dir, 'adopt_hash_cache.json') if args.out_dir else None)
    rec_cache = {}

    def receipt(run_id):
        """{(stage, unit, role, normalised path): (state, sha256)} of one run call"""
        if run_id not in rec_cache:
            d = {}; p = os.path.join(old, 'logs', 'receipts', f'RUN_RECEIPT_{run_id}_files.tsv')
            if os.path.isfile(p):
                with open(p, encoding='utf-8') as fh:
                    for r in csv.DictReader(fh, delimiter='\t'): d[(r['stage'], r['unit'], r['role'], drv.norm(r['path']))] = (r['state'], r['sha256'])
            rec_cache[run_id] = d
        return rec_cache[run_id]

    verdict = {}; info = {}; reasons = {}
    for s, u, kw, ins, outs, ups, cmds in rows:
        k = (s['id'], u); why = []; dp = os.path.join(old, 'logs', 'done', f'{s["id"]}.{u}.json')
        if not os.path.isfile(dp): verdict[k] = 'NOT_DONE'; reasons[k] = ['no done file in the old run root']; continue
        with open(dp, encoding='utf-8') as fh: d = json.load(fh)
        _, _, _, oins, oouts, oups, ocmds = orows[k]; env = {a: ctx.expand(str(b), **kw) for a, b in s['env'].items()}
        if d.get('fp_version') != 2: why.append('the done file has no v2 fingerprint')
        if not d.get('freeze_id'): why.append('the unit was not run in a frozen run')
        R = receipt(d.get('run_id', ''))
        if not R: why.append(f'receipt of run {d.get("run_id")} not found')
        if norm_text(json.dumps(d.get('cmds')), O) != norm_text(json.dumps(cmds), N): why.append('commands differ')
        if norm_text(json.dumps(d.get('env'), sort_keys=True), O) != norm_text(json.dumps(env, sort_keys=True), N): why.append('stage environment differs')
        fp, parts = drv.fingerprint2(ctx, s, kw, cmds, ins, env)
        a = {x: v for x, v in d.get('fp_parts', {}).items() if x.startswith(('code:', 'config:'))}; b = {x: v for x, v in parts.items() if x.startswith(('code:', 'config:'))}
        why += F.diff_parts(a, b, PROBLEM_LIMIT)
        files = []
        for role, lst in (('input', oins or []), ('output', oouts)):
            for p0 in lst:
                opt = p0.startswith('?'); p = p0.lstrip('?'); e = R.get((s['id'], u, role, drv.norm(p)))
                here = p
                if role == 'input' and rel(p, OM) != p.replace('\\', '/') and rel(p, OM).startswith('{tree}'): here = root + rel(p, OM)[6:]      # a script named as an input: the file of THIS tree
                if e is None and oroot: e = R.get((s['id'], u, role, drv.norm(oroot + rel(p, OM)[6:]))) if rel(p, OM).startswith('{tree}') else None
                if not os.path.exists(here):
                    if opt and (e is None or e[0] == 'ABSENT'): continue
                    why.append(f'{role} {p} is not on disk'); continue
                if e is None: why.append(f'{role} {p} is not in the receipt of the unit'); continue
                if os.path.isdir(here) or not e[1]: why.append(f'{role} {p} has no sha256 in the receipt ({e[0]})'); continue
                h = cache.sha(here)
                if h != e[1]: why.append(f'{role} {p} changed since the unit ran (sha256 {e[1][:12]} -> {h[:12]})')
                files.append((role, p, e[1]))
        for a_ in sorted(drv.ANC[s['id']]):
            for (sid2, u2), v in verdict.items():
                if sid2 != a_: continue
                sa = next(x for x in stages if x['id'] == a_)
                if not sa['cmds'] or (sa['scope'] == 'genome' and s['scope'] == 'genome' and u2 != u): continue
                if v != 'REUSE': why.append(f'upstream {sid2} [{u2}] is {v}')
        verdict[k] = 'INVALID' if why else 'REUSE'; reasons[k] = why or ['code, config values, commands, environment, sha256 of every input and output equal']; info[k] = (d, dp, files, env)
    cache.save()

    cnt = {}
    for v in verdict.values(): cnt[v] = cnt.get(v, 0) + 1
    print(f'adopt: {len(verdict)} planned units: ' + ', '.join(f'{k} {v}' for k, v in sorted(cnt.items())))
    tab = [[s['id'], u, verdict[(s['id'], u)], str(info.get((s['id'], u), ({},))[0].get('minutes', '')), '; '.join(reasons[(s['id'], u)][:PROBLEM_LIMIT])] for s, u, *_ in rows if verdict[(s['id'], u)] != 'NOT_DONE']
    for t in tab: print('  '.join(t))
    if args.out_dir:
        os.makedirs(args.out_dir, exist_ok=True)
        with open(os.path.join(args.out_dir, 'ADOPT_VERDICTS.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
            fh.write('stage\tunit\tverdict\tminutes_when_run\treasons\n'); fh.writelines('\t'.join(t) + '\n' for t in tab)
    # files next to the outputs that no stage declares (the scripts' own side files), by the time window of the unit
    declared = {drv.norm(p.lstrip('?')) for r in orows.values() for p in list(r[4]) + list(r[5])}; side = {}
    for s, u, *_ in rows:
        k = (s['id'], u)
        if verdict[k] != 'REUSE' or (want and s['id'] not in want): continue
        d = info[k][0]; t1 = time.mktime(time.strptime(d['finished'], '%Y-%m-%d %H:%M:%S')); t0 = t1 - 60 * float(d['minutes']) - 90
        for dd in sorted({os.path.dirname(p) for r, p, h in info[k][2] if r == 'output' and drv.norm(p).startswith(drv.norm(old) + os.sep)}):
            for dpth, dns, fns in os.walk(dd):
                for fn in fns:
                    p = os.path.join(dpth, fn).replace('\\', '/'); m = os.path.getmtime(p)
                    if drv.norm(p) not in declared and t0 <= m <= t1 + 90: side.setdefault(k, []).append(p)
    nside = sum(len(v) for v in side.values()); print(f'undeclared files next to the outputs of REUSE units: {nside}')
    if args.out_dir:
        with open(os.path.join(args.out_dir, 'ADOPT_SIDE_FILES.tsv'), 'w', encoding='utf-8', newline='\n') as fh:
            fh.write('stage\tunit\tpath\tsize\n')
            for (a, b), v in side.items(): fh.writelines(f'{a}\t{b}\t{p}\t{os.path.getsize(p)}\n' for p in v)
    if not args.apply: print('listed only: nothing was copied (--apply)'); return 0
    os.makedirs(os.path.join(new, 'logs', 'done'), exist_ok=True)
    rec = F.Receipt(ctx.run, sys.argv, guard.id, hash_files=True, root=drv.ROOT, genomes_toml=drv.GENOMES_TOML)
    rec.meta['selected_configuration'] = {k: sel[k] for k in ('name', 'fingerprint', 'check') if k in sel} if sel else {}; rec.meta['adopted_from'] = old
    log = open(os.path.join(new, 'logs', f'ADOPTION_{rec.run_id}.tsv'), 'w', encoding='utf-8', newline='\n'); log.write('stage\tunit\trole\tsource\tdestination\tsha256\n'); n = 0; rc = 0

    def copy(src, sha):
        dst = new + src.replace('\\', '/')[len(old):]
        if os.path.exists(dst):
            if F.sha256_file(dst) != sha: raise RuntimeError(f'{dst} exists with other content: not overwritten')
            return dst
        os.makedirs(os.path.dirname(dst), exist_ok=True); shutil.copy2(src, dst)
        if F.sha256_file(dst) != sha: raise RuntimeError(f'{dst}: sha256 of the copy differs')
        return dst

    try:
        for s, u, kw, ins, outs, ups, cmds in rows:
            k = (s['id'], u); dpn = drv.done_path(ctx, s, u)
            if verdict[k] != 'REUSE' or (want and s['id'] not in want) or os.path.exists(dpn): continue
            d, dp, files, env = info[k]
            for role, p, h in files:
                if role == 'output' and drv.norm(p).startswith(drv.norm(old) + os.sep): log.write('\t'.join([s['id'], u, 'output', p, copy(p, h), h]) + '\n')
                elif role == 'output': log.write('\t'.join([s['id'], u, 'output_shared', p, p, h]) + '\n')
            for p in side.get(k, []): h = cache.sha(p); log.write('\t'.join([s['id'], u, 'side', p, copy(p, h), h]) + '\n')
            for p in (os.path.join(old, 'logs', f'{s["id"]}.{u}.log'),):
                if os.path.isfile(p): h = F.sha256_file(p); log.write('\t'.join([s['id'], u, 'log', p, copy(p.replace('\\', '/'), h), h]) + '\n')
            fp, parts = drv.fingerprint2(ctx, s, kw, cmds, ins, env)
            with open(dpn, 'w') as fh:
                json.dump(dict(stage=s['id'], unit=u, finished=d['finished'], minutes=d['minutes'], fingerprint=fp, fp_version=2, freeze_id=guard.id, run_id=rec.run_id, env=env, cmds=cmds, fp_parts=parts,
                               adopted=datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S'),
                               adopted_from=dict(run_root=old, freeze_id=d['freeze_id'], run_id=d['run_id'], fingerprint=d['fingerprint'], done_file_sha256=F.sha256_file(dp))), fh, indent=1)
            rec.unit(s, u, 'ADOPTED', 0, time.time(), ins, outs, fp, f'adopted from {old} (freeze {d["freeze_id"]}, run {d["run_id"]})'); n += 1
    except (RuntimeError, OSError) as e: print(f'!! adopt stopped: {e}'); rc = 7
    finally: log.close(); rec.close(rc)
    print(f'adopted {n} units into {new}; receipt {rec.path}'); return rc
