#!/usr/bin/env python3
"""hor02_lag_mine.py (2026-11-25): HOR stage, steps 2 and 3. Runs the UNCHANGED repo scripts 62_hor_detect.py (lag identity on the
copy chain; decides) and 65_hor_mining.py (monomer-pattern mining; cross-check) on the batches written by hor01.

lag   62 per batch with its defaults; Benjamini-Hochberg is then recomputed over ALL tested arrays of the genome (62 corrects within one
      call only), same rule: HOR when 62's lag criterion gives an order n AND genome-wide q <= 0.05.
mine  65 per run, on every run with a 62 call, every tested run with a 53b topology hit or a step-03 higher-order split, and
      --controls runs with none of these (seeded sample) so that 65's behaviour without any other evidence is visible (decision 2026-11-09: 2-3-mers also
      appeared on controls).
Both steps resume: a batch / array whose output exists is skipped.
usage: hor02_lag_mine.py lag|mine --genome Gar|Mac --dest <dir> --fasta <genome fa> [--repo <satchain dir>] [--workers 2]
       [--controls 20] [--seed 25]
"""
import argparse, csv, glob, importlib.util, os, random, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
csv.field_size_limit(1 << 30)


def tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def write(p, rows):
    with open(p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)


def call(args, log):
    r = subprocess.run([sys.executable, '-B', '-P'] + args, capture_output=True, text=True)
    open(log, 'w').write(r.stdout + '\n--- stderr ---\n' + r.stderr)
    return r.returncode


def lag(a, D):
    out = f'{D}/o62'; os.makedirs(out, exist_ok=True)

    def one(cat):
        tag = os.path.basename(cat).split('_')[0]
        if os.path.exists(f'{out}/{tag}.done'):
            return 0
        rc = call([f'{a.repo}/62_hor_detect.py', '--catalogue', cat, '--copies', cat.replace('_catalogue', '_copies'), '--genome', a.fasta,
                   '--dest', out, '--tag', tag], f'{out}/{tag}.log')
        if rc == 0:
            open(f'{out}/{tag}.done', 'w').write('ok\n')
        print(tag, 'rc', rc, flush=True)
        return rc

    cats = sorted(glob.glob(f'{D}/work/b*_catalogue.tsv'))
    with ThreadPoolExecutor(a.workers) as ex:
        bad = sum(1 for rc in ex.map(one, cats) if rc)
    if bad:
        sys.exit(f'62 failed on {bad} batches (see {out}/*.log); rerun resumes')
    spec = importlib.util.spec_from_file_location('s62', f'{a.repo}/62_hor_detect.py'); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    rows = [r for p in sorted(glob.glob(f'{out}/62_hor_calls_b*.tsv')) for r in tsv(p)]
    q = m.bh([float(r['p_max']) for r in rows])
    for r, qv in zip(rows, q):
        r['q_max_batch'] = r['q_max']; r['q_max'] = round(float(qv), 4)
        ok = r['hor_candidate'] != '' and qv <= 0.05
        r['hor_monomers'] = r['hor_candidate'] if ok else ''
        r['hor_bp_estimate'] = int(r['hor_candidate']) * int(r['unit_bp']) if ok else ''
    write(f'{D}/hor_lag_calls.tsv', rows)
    print(f'62: arrays tested {len(rows)}, HOR calls (genome-wide q <= 0.05) {sum(1 for r in rows if r["hor_monomers"])}')


def mine(a, D):
    out = f'{D}/o65'; os.makedirs(out, exist_ok=True)
    arrays = {r['run_id']: r for r in tsv(f'{D}/hor_arrays.tsv') if r['status'] == 'tested'}
    calls = {r['run_id']: r for r in tsv(f'{D}/hor_lag_calls.tsv')}
    batch = {r['run_id']: c for c in glob.glob(f'{D}/work/b*_catalogue.tsv') for r in tsv(c)}
    called = [i for i in calls if calls[i]['hor_monomers']]
    s03 = [i for i in arrays if (arrays[i]['step03_hor_order'] or arrays[i].get('topology_hit')) and i not in called]
    rest = sorted(i for i in calls if i not in called and i not in s03)
    ctrl = random.Random(a.seed).sample(rest, min(a.controls, len(rest)))
    todo = [(i, 'lag_call') for i in sorted(called)] + [(i, 'other_signal') for i in sorted(s03)] + [(i, 'control') for i in sorted(ctrl)]
    write(f'{D}/hor_mine_selection.tsv', [dict(run_id=i, why=w) for i, w in todo])
    print(f'65 on {len(todo)} arrays: {len(called)} with a 62 call, {len(s03)} with only a topology hit or step-03 split, {len(ctrl)} controls', flush=True)

    def one(item):
        rid, why = item
        if os.path.exists(f'{out}/{rid}_thresholds.tsv') and os.path.exists(f'{out}/{rid}.done'):
            return 0
        rc = call([f'{a.repo}/65_hor_mining.py', '--catalogue', batch[rid], '--copies', batch[rid].replace('_catalogue', '_copies'), '--runs', rid,
                   '--dest', out, '--name', rid], f'{out}/{rid}.log')
        if rc == 0:
            open(f'{out}/{rid}.done', 'w').write('ok\n')
        print(rid, why, 'rc', rc, flush=True)
        return rc

    with ThreadPoolExecutor(a.workers) as ex:
        bad = sum(1 for rc in ex.map(one, todo) if rc)
    if bad:
        sys.exit(f'65 failed on {bad} arrays (see {out}/*.log); rerun resumes')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('step', choices=['lag', 'mine']); ap.add_argument('--genome', required=True); ap.add_argument('--dest', required=True)
    ap.add_argument('--fasta', required=True); ap.add_argument('--repo', default='F:/data/SatChain_classify/satchain')
    ap.add_argument('--workers', type=int, default=2); ap.add_argument('--controls', type=int, default=20); ap.add_argument('--seed', type=int, default=25)
    a = ap.parse_args(); D = f'{a.dest}/{a.genome}'
    (lag if a.step == 'lag' else mine)(a, D)


if __name__ == '__main__':
    main()
