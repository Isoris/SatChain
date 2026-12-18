#!/usr/bin/env python3
"""timing_report.py (NEW 2026-12-18): where the time of a run went, per step and per script, from the records of the run itself.
Reads <run>/logs/done/*.json (clock time of the finished run of every stage unit) and logs/receipts/RUN_RECEIPT_*_scripts.tsv (CPU, memory
and clock time per command and script; written since 2026-12-18). Writes to --out (default <run>/timing):
  TIME_BY_STEP.tsv     one row per stage unit: minutes, share of the run, CPU minutes, cores used, peak memory
  TIME_BY_SCRIPT.tsv   one row per stage, unit, command and script
  TIME_SUMMARY.md      the slowest steps, and the long steps that keep only one core busy
Only the finished run of a unit counts: failed and repeated attempts are not in these sums. CPU of a run made before 2026-12-18 was not
recorded: the cells are blank, never 0.
usage: timing_report.py --run RUN_ROOT [--out DIR]"""
import argparse, csv, glob, json, os

H1 = ['stage', 'unit', 'finished', 'minutes', 'share_of_run', 'cpu_minutes', 'cores_used', 'peak_rss_mb', 'run_id']
H2 = ['stage', 'unit', 'command_no', 'script', 'role', 'processes', 'wall_minutes', 'cpu_minutes', 'cores_used', 'peak_rss_mb', 'read_mb', 'write_mb', 'cpu_source', 'script_sha256', 'run_id']


def load(run):
    done = []
    for p in sorted(glob.glob(os.path.join(run, 'logs', 'done', '*.json'))):
        with open(p, encoding='utf-8') as fh: d = json.load(fh)
        d['min'] = d['seconds'] / 60 if 'seconds' in d else float(d['minutes']); done.append(d)
    sc = {}
    for p in sorted(glob.glob(os.path.join(run, 'logs', 'receipts', 'RUN_RECEIPT_*_scripts.tsv'))):
        with open(p, encoding='utf-8', newline='') as fh:
            for r in csv.DictReader(fh, delimiter='\t'): sc.setdefault((r['run_id'], r['stage'], r['unit']), []).append(r)
    return sorted(done, key=lambda d: -d['min']), sc


def write(run, out):
    done, sc = load(run); tot = sum(d['min'] for d in done); os.makedirs(out, exist_ok=True); r1, r2 = [], []; m60 = lambda x: '' if x in ('', None) else round(float(x) / 60, 3)
    for d in done:
        m = d.get('measured') or {}
        r1.append([d['stage'], d['unit'], d['finished'], round(d['min'], 2), round(d['min'] / tot, 4) if tot else '', m60(m.get('cpu_seconds', '')), m.get('cores_used', ''), m.get('peak_rss_mb', ''), d.get('run_id', '')])
        r2 += [[r['stage'], r['unit'], r['command_no'], r['script'], r['role'], r['processes'], m60(r['wall_seconds']), m60(r['cpu_seconds']), r['cores_used'], r['peak_rss_mb'], r['read_mb'], r['write_mb'], r['cpu_source'], r['script_sha256'], r['run_id']]
               for r in sc.get((d.get('run_id', ''), d['stage'], d['unit']), [])]
    for f, h, rows in (('TIME_BY_STEP.tsv', H1, r1), ('TIME_BY_SCRIPT.tsv', H2, r2)):
        with open(os.path.join(out, f), 'w', encoding='utf-8', newline='\n') as fh: fh.write('\t'.join(h) + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
    by = {}
    for d, r in zip(done, r1):
        b = by.setdefault(d['stage'], dict(m=0., c=0., full=True, pk=0., n=0)); b['m'] += d['min']; b['n'] += 1; b['full'] &= r[5] != ''; b['c'] += r[5] or 0; b['pk'] = max(b['pk'], float(r[7] or 0))
    top = sorted(by.items(), key=lambda x: -x[1]['m']); meas = sum(r[5] != '' for r in r1); cum = 0
    L = ['# Time of the run, per step', '', f'{len(by)} steps, {len(done)} units, {tot / 60:.1f} hours of clock time in all (the times of the units added up). Only the finished run of each unit counts.',
         f'CPU and memory were recorded for {meas} of {len(done)} units.' + (' A unit without them was run before 18 Dec 2026, when this measurement was added, or with --no-profile; its cells are blank.' if meas < len(done) else ''), '',
         '| step | units | hours | running total | CPU hours | cores used | peak memory, MB |', '|---|---|---|---|---|---|---|']
    for s, b in top[:30]:
        cum += b['m']; cpu = f'{b["c"] / 60:.2f}' if b['full'] else ''; co = f'{b["c"] / b["m"]:.1f}' if b['full'] and b['m'] else ''; pk = f'{b["pk"]:.0f}' if b['pk'] else ''
        L.append(f'| {s} | {b["n"]} | {b["m"] / 60:.2f} | {cum / tot if tot else 0:.0%} | {cpu} | {co} | {pk} |')
    one = [(s, b) for s, b in top if b['full'] and b['m'] >= 5 and b['c'] / b['m'] < 1.5]
    if meas: L += ['', '## Steps of 5 minutes or more that keep about one core busy', ''] + ([f'- {s}: {b["m"]:.0f} min, {b["c"] / b["m"]:.1f} cores' for s, b in one] or ['none'])
    with open(os.path.join(out, 'TIME_SUMMARY.md'), 'w', encoding='utf-8', newline='\n') as fh: fh.write('\n'.join(L) + '\n')
    return len(by), len(done), tot, meas


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--run', required=True); ap.add_argument('--out'); a = ap.parse_args()
    s, u, t, m = write(a.run, a.out or os.path.join(a.run, 'timing')); print(f'{s} steps, {u} units, {t / 60:.1f} h clock time; CPU recorded for {m} units')
