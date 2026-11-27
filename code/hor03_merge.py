#!/usr/bin/env python3
"""hor03_merge.py (2026-11-25): HOR stage, last step. One table per genome, one row per catalogue run, joining the 62 call (decides),
the 65 pattern (cross-check), the 53b second-order topology result and the step-03 higher-order split of the run's array.

verdict (never 'absent'; absence of a call is 'not_detected'):
  lag_and_pattern        62 call AND 65 reports a pattern above its shuffled null whose length agrees (equal, or one is a multiple)
  lag_only               62 call; 65 reports no pattern or another length (or was not run)
  topology_signal_only   no 62 call; 53b second-order hit (variant blocks; not by itself a higher-order repeat) or a step-03 split
  not_detected           tested by 62, no call, no other signal
  not_tested_not_satellite / _unit_below_min / _too_few_copies
lag_max_testable_order: 62 can only call orders up to min(40, copies // 3) // 3 (40 copies -> 4), so 'not_detected' says nothing
about longer units.
Output: <dest>/hor_calls_<G>.tsv, <dest>/hor_summary_<G>.tsv
usage: hor03_merge.py --genome Gar|Mac --dest <dir>
"""
import argparse, collections, csv, os
csv.field_size_limit(1 << 30)


def tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t')) if os.path.exists(p) else []


def write(p, rows):
    with open(p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)


def agrees(n, m):
    return n > 1 and m > 1 and (n % m == 0 or m % n == 0)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--genome', required=True); ap.add_argument('--dest', required=True)
    a = ap.parse_args(); G = a.genome; D = f'{a.dest}/{G}'
    arrays = tsv(f'{D}/hor_arrays.tsv'); lag = {r['run_id']: r for r in tsv(f'{D}/hor_lag_calls.tsv')}
    why = {r['run_id']: r['why'] for r in tsv(f'{D}/hor_mine_selection.tsv')}
    out = []
    for r in arrays:
        i = r['run_id']; L = lag.get(i, {}); n = int(L.get('hor_monomers') or 0)
        top = tsv(f'{D}/o65/{i}_hors.tsv'); m = int(top[0]['length']) if top else 0
        ran65 = os.path.exists(f'{D}/o65/{i}.done')
        other = r['topology_hit'] == 'yes' or bool(r['step03_hor_order'])
        nmax = min(40, int(r['n_conf']) // 3) // 3                  # 62: max_lag = min(40, copies // 3), orders up to max_lag // 3
        if r['status'] != 'tested':
            v = 'not_tested_' + r['status']
        elif n:
            v = 'lag_and_pattern' if agrees(n, m) else 'lag_only'
        elif other:
            v = 'topology_signal_only'
        else:
            v = 'not_detected'
        out.append(dict(run_id=i, array_id=r['array_id'], source=r['source'], chrom=r['chrom'], start0=r['start0'], end=r['end'], family=r['family'], catalogue_class=r['catalogue_class'],
                        unit_bp=r['unit_bp'], n_conf_copies=r['n_conf'], verdict=v, lag_max_testable_order=nmax if r['status'] == 'tested' else '',
                        lag_hor_monomers=n or '', lag_hor_bp=L.get('hor_bp_estimate', ''), lag_id_1=L.get('id_lag1', ''), lag_best=L.get('best_lag', ''),
                        lag_id_best=L.get('id_best', ''), lag_best_excess=L.get('best_excess', ''), lag_q=L.get('q_max', ''), lag_strand_flag=L.get('strand_flag', ''),
                        mine_run=why.get(i, '') if ran65 else '', mine_top_length=m or '', mine_top_coverage=top[0]['coverage'] if top else '',
                        mine_top_pattern=top[0]['pattern'][:80] if top else '', topology_tested=r['topology_tested'], topology_hit=r['topology_hit'],
                        topology_q=r['topology_q'], topology_excess_bits=r['topology_excess_bits'], topology_top_context=r['topology_top_context'],
                        step03_hor_order=r['step03_hor_order'], step03_n_subunits=r['step03_n_subunits'], step03_subunit_bp=r['step03_subunit_bp']))
    write(f'{a.dest}/hor_calls_{G}.tsv', out)
    S = collections.Counter(r['verdict'] for r in out)
    summ = [dict(genome=G, set='runs', verdict=v, runs=k) for v, k in sorted(S.items())]
    ctrl = [r for r in out if r['mine_run'] == 'control']
    summ.append(dict(genome=G, set='control', verdict='65 pattern on control runs (no 62 call, no other signal)', runs=f"{sum(1 for r in ctrl if r['mine_top_length'])} of {len(ctrl)}"))
    write(f'{a.dest}/hor_summary_{G}.tsv', summ)
    for x in summ:
        print(x['set'], x['verdict'], x['runs'])


if __name__ == '__main__':
    main()
