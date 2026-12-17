"""run_overlay.py (2026-12-17, lane WL139): run N-series stages of dag/stages.toml on a READ-ONLY run root, every output under an OVERLAY root.
Why: the driver (code/satchain_v5.py run) writes its done files, logs and receipts into the run root; a frozen run of record must not be
written. This runner takes the SAME stage definitions (commands, inputs, outputs, `after`), expands them with {run} = the run root that is
read and {nout} = the overlay, refuses any stage whose command or declared output would land under the run root, and runs the stages in
DAG order. Nothing is written under --run.
  <overlay>/logs/n_series/<stage>.log            stdout + stderr of the stage
  <overlay>/logs/n_series/RECEIPT_<stage>.json   command, exit code, seconds, peak memory unknown, inputs (size, mtime), outputs (size, md5), commit
  <overlay>/logs/n_series/OVERLAY_RUN.tsv        one row per stage of this call
Only stages of the N-series group with state "optional" run; a "specified" stage is listed as SPECIFIED (not implemented), never run.
A stage that fails stops its downstream stages (they are listed NOT_RUN_UPSTREAM); the exit code is 1.
usage: python -B -P -X utf8 code/n_series/run_overlay.py --run <read-only run root> --overlay <root> [--genomes-toml config/genomes_v102.toml]
           [--stages n00_inventory e_joint_library n06a n03] [--set n00_expected_copies=99872] [--plan]
--plan prints the expanded commands and checks the inputs; nothing runs."""
import argparse, datetime, json, os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); sys.path.insert(0, CODE)
import satchain_v5 as D
from n_series.common import md5, write_tsv, git_commit

GROUP = '7 N-SERIES'


def under(path, root):
    a = os.path.normcase(os.path.abspath(path)); b = os.path.normcase(os.path.abspath(root)); return a == b or a.startswith(b.rstrip('\\/') + os.sep)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True); ap.add_argument('--overlay', required=True); ap.add_argument('--genomes-toml', default=''); ap.add_argument('--genome', nargs='+')
    ap.add_argument('--stages', nargs='*'); ap.add_argument('--set', nargs='*', default=[], help='switch=value for this call (settings.toml is not edited)'); ap.add_argument('--plan', action='store_true')
    a = ap.parse_args(argv); run = a.run.replace('\\', '/').rstrip('/'); ov = a.overlay.replace('\\', '/').rstrip('/')
    if under(ov, run): sys.exit(f'!! the overlay {ov} lies inside the run root {run}: nothing was run')
    ns = argparse.Namespace(genomes_toml=a.genomes_toml or None, run_root=run, genome=a.genome, with_=None)
    ctx, stages = D.load_all(ns); ctx.paths['n_out_root'] = ov
    for kv in a.set: k, v = kv.split('=', 1); ctx.switches[k] = v
    mine = [s for s in D.topo(stages) if s['group'].startswith(GROUP)]; want = set(a.stages or [s['id'] for s in mine if s['state'] == 'optional'])
    unknown = want - {s['id'] for s in mine}
    if unknown: sys.exit(f'!! not stages of the N-series group: {sorted(unknown)}')
    logd = f'{ov}/logs/n_series'; rows = []; failed = set(); t_all = time.time(); commit = git_commit()
    if not a.plan: os.makedirs(logd, exist_ok=True)
    env = {k: v for k, v in os.environ.items() if k not in ('PYTHONPATH', 'PYTHONHOME', 'PYTHONSTARTUP', 'PYTHONUSERBASE')}
    env.update(PYTHONHASHSEED='0', PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1', SATCHAIN_ROOT=D.ROOT.replace('\\', '/'), SATCHAIN_GENOMES=','.join(ctx.active))
    if a.genomes_toml: env['SATCHAIN_CONFIG'] = os.path.abspath(a.genomes_toml)
    for s in mine:
        sid = s['id']
        if sid not in want: continue
        if s['state'] == 'specified': rows.append(dict(stage=sid, n_line=s.get('n_line', ''), state=s['state'], result='SPECIFIED (not implemented)', seconds='', detail=s['reason'])); continue
        up = [d for d in s['after'] if d in failed]
        if up: failed.add(sid); rows.append(dict(stage=sid, n_line=s.get('n_line', ''), state=s['state'], result='NOT_RUN_UPSTREAM', seconds='', detail='failed upstream: ' + ', '.join(up))); continue
        ins = D.expand_list(ctx, s, s['inputs'], {}); outs = D.expand_list(ctx, s, s['outputs'], {}); cmds = [D.expand_list(ctx, s, c, {}) for c in s['cmds']]
        bad = [o for o in outs if under(o, run)] + [t for c in cmds for i, t in enumerate(c) if i and c[i - 1] in ('--out', '--out-dir') and under(t, run)]
        if bad: sys.exit(f'!! stage {sid} would write under the run root: {bad[:3]}: nothing more was run')
        miss = [i for i in ins if not i.startswith('?') and not os.path.exists(i)]; opt = [i[1:] for i in ins if i.startswith('?') and not os.path.exists(i[1:])]
        if a.plan:
            print(f'== {sid} ({s.get("n_line", "")}): {len(ins)} inputs, missing {miss or "none"}; optional absent {opt or "none"}')
            for c in cmds: print('   ' + ' '.join(c))
            continue
        if miss: failed.add(sid); rows.append(dict(stage=sid, n_line=s.get('n_line', ''), state=s['state'], result='NOT_RUN_MISSING_INPUT', seconds='', detail='; '.join(miss[:5]))); print(f'!! {sid}: missing inputs {miss[:3]}', flush=True); continue
        t0 = time.time(); rc_ = 0; log = f'{logd}/{sid}.log'
        with open(log, 'w', encoding='utf-8', newline='\n') as fh:
            for c in cmds:
                c = ctx.py.split() + c[1:] if c[0] == ctx.py else c
                fh.write('$ ' + ' '.join(c) + '\n'); fh.flush(); rc_ = subprocess.run(c, stdout=fh, stderr=subprocess.STDOUT, env=env).returncode
                if rc_: break
        dt = round(time.time() - t0, 1); omiss = [o for o in outs if not os.path.exists(o)]; ok = rc_ == 0 and not omiss
        rec = dict(stage=sid, n_line=s.get('n_line', ''), run_root_read_only=run, overlay=ov, commands=cmds, exit_code=rc_, seconds=dt, commit=commit, finished=datetime.datetime.now().isoformat(timespec='seconds'),
                   switches_set=a.set, inputs=[dict(path=i.lstrip('?'), bytes=os.path.getsize(i.lstrip('?')), mtime=int(os.path.getmtime(i.lstrip('?')))) for i in ins if os.path.isfile(i.lstrip('?'))],
                   outputs=[dict(path=o, bytes=os.path.getsize(o), md5=md5(o)) for o in outs if os.path.isfile(o)], outputs_missing=omiss)
        with open(f'{logd}/RECEIPT_{sid}.json', 'w', encoding='utf-8', newline='\n') as fh: json.dump(rec, fh, indent=1)
        if not ok: failed.add(sid)
        rows.append(dict(stage=sid, n_line=s.get('n_line', ''), state=s['state'], result='DONE' if ok else f'FAILED (exit {rc_})' if rc_ else 'FAILED (declared outputs missing)', seconds=dt, detail=('missing: ' + '; '.join(omiss[:4])) if omiss else log))
        print(f'{"ok  " if ok else "FAIL"} {sid:<18}{dt:>8.1f} s  {log}', flush=True)
    if a.plan: return 0
    write_tsv(f'{logd}/OVERLAY_RUN.tsv', rows, ['stage', 'n_line', 'state', 'result', 'seconds', 'detail'], comments=[f'run_overlay.py {datetime.date.today()}: run root (read only) {run}; overlay {ov}; commit {commit}; total {time.time() - t_all:.0f} s'])
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
