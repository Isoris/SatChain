#!/usr/bin/env python3
"""hor_check_known.py (2026-11-25, second pass): the new HOR table (v4.9 catalogue runs, stage after 53 / 53b) against the 2026-11-09 narrow test
(v4.7 catalogue runs; 62 calls on hand-picked HOR-like arrays and plateau controls). Matched by coordinates (any overlap). Read only.
Writes ../RESULTS/KNOWN_CASES_hor_2026-11-25.tsv.
usage: python hor_check_known.py        (no arguments)"""
import csv, os, collections
csv.field_size_limit(1 << 30)
OLD = 'F:/data/satellite_FISH/satchain_v4.7_2026-11-01/final/hor_narrow_2026-11-09'
HERE = os.path.dirname(os.path.abspath(__file__))
NEW = f'{HERE}/../RESULTS/v49'


def tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t'))


def main():
    arrays = tsv(f'{OLD}/arrays.tsv')
    out = []
    for G in ('Gar', 'Mac'):
        old = {r['run_id']: r for r in tsv(f'{OLD}/o62/62_hor_calls_{G}.tsv')}
        new = [r for r in tsv(f'{NEW}/hor_calls_{G}.tsv')]
        for a in arrays:
            if a['genome'] != G:
                continue
            runs = [old[i] for i in a['run_ids'].split(',') if i in old]
            chrom = a['array'].rsplit('_', 1)[0]
            hit = {}
            for o in runs or [None]:
                if o is None:
                    continue
                for n in new:
                    if n['chrom'] == o['chrom'] and int(n['start0']) < int(o['end']) and int(n['end']) > int(o['start0']):
                        hit[n['run_id']] = n
            calls_old = collections.Counter(o['hor_monomers'] or '-' for o in runs)
            calls_new = collections.Counter(n['lag_hor_monomers'] or '-' for n in hit.values() if not n['verdict'].startswith('not_tested'))
            out.append(dict(genome=G, case=a['array'], role=a['role'], chrom=chrom, v47_runs_tested=len(runs),
                            v47_62_orders=';'.join(f'{k}x{v}' for k, v in sorted(calls_old.items())),
                            new_runs_overlapping=len(hit), new_tested=sum(calls_new.values()),
                            new_62_orders=';'.join(f'{k}x{v}' for k, v in sorted(calls_new.items())),
                            new_verdicts=';'.join(f'{k}x{v}' for k, v in sorted(collections.Counter(n['verdict'] for n in hit.values()).items())),
                            new_called=';'.join(f"{n['run_id']}:n={n['lag_hor_monomers']}:{n['lag_hor_bp']}bp:lag1={n['lag_id_1']}:best={n['lag_id_best']}:65len={n['mine_top_length']}"
                                                for n in hit.values() if n['lag_hor_monomers'])))
    os.makedirs(f'{HERE}/../RESULTS', exist_ok=True)
    with open(f'{HERE}/../RESULTS/KNOWN_CASES_hor_2026-11-25.tsv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(out)
    for r in out:
        print(f"{r['case']:<26}{r['role']:<16}v4.7 {r['v47_62_orders']:<14}new {r['new_62_orders'] or '(none tested)':<16}{r['new_called'][:150]}")


if __name__ == '__main__':
    main()
