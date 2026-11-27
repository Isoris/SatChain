#!/usr/bin/env python3
"""hor01_runs.py (2026-11-25): HOR stage, step 1. The stage sits where v4.6 put the higher-order reading: after the copy-chain runs
(56), the catalogue (59) and segmentation / topology (53, 53b). Units of analysis = catalogue RUNS.

Eligible run (tested by 62): element_class satellite, unit_bp >= --min-unit (100; satDNA path) and >= --min-copies (40) confident copies
(n_conf). Every other run is listed with the reason, never silently dropped. Runs the catalogue calls gene array / unresolved are not
satellite and are listed as such.
Evidence attached from earlier stages (not recomputed):
  53b second-order test (cat53/o2/53b_o2_runs.tsv): topology_hit when q_bh_min50 <= 0.05 and order2_excess_bits >= 0.05 (the v4.6
  reporting rule). It signals memory beyond the first-order chain (variant blocks), not by itself a higher-order repeat. 53b runs on
  'existing'-source runs only in stage F; other runs have no topology.
  step 03 higher-order split of the run's array (03_unit_reduction.tsv, decision 'applied').
Outputs: <dest>/<G>/hor_arrays.tsv (all runs); <dest>/<G>/work/b<NN>_catalogue.tsv + b<NN>_copies.tsv (one batch per chromosome and
overlap layer, because 62 / 65 assign copies to runs by coordinates).
usage: hor01_runs.py --run <run dir> --tree <tree holding the step-03 tables> --genome Gar|Mac --dest <dir> [--min-copies 40] [--min-unit 100]
"""
import argparse, collections, csv, os
csv.field_size_limit(1 << 30)
COPY_COLS = ['chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'best_alignment_identity', 'complete_or_truncated', 'sequence']


def tsv(p):
    return list(csv.DictReader(open(p), delimiter='\t')) if os.path.exists(p) else []


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', required=True); ap.add_argument('--tree', required=True); ap.add_argument('--genome', required=True, choices=['Gar', 'Mac'])
    ap.add_argument('--dest', required=True); ap.add_argument('--min-copies', type=int, default=40); ap.add_argument('--min-unit', type=int, default=100)
    a = ap.parse_args(); G = a.genome; D = f'{a.dest}/{G}'; W = f'{D}/work'; os.makedirs(W, exist_ok=True)
    for f in os.listdir(W):
        if f.startswith('b') and f.endswith(('_catalogue.tsv', '_copies.tsv')):
            os.remove(f'{W}/{f}')                                   # this step's own intermediates of a previous run
    cat_p = f'{a.run}/cat59/59_catalogue_{G}.tsv'
    if not os.path.exists(cat_p):
        raise SystemExit(f'{cat_p} missing: the HOR stage runs after the catalogue and 53 / 53b (stage F)')
    topo_p = f'{a.run}/cat53/o2/53b_o2_runs.tsv'
    if not os.path.exists(topo_p):
        raise SystemExit(f'{topo_p} missing: run stage F (53 / 53b / o2) first')
    topo = {r['run_id']: r for r in tsv(topo_p) if r.get('unit', 'array') == 'array'}
    sources = [f'{a.tree}/out/fClaHyb_{G}_satellites', f'{a.tree}/new03_{G}']
    s03 = collections.defaultdict(list)
    for d in sources:
        for r in tsv(f'{d}/03_unit_reduction.tsv'):
            if r['decision'] == 'applied' and 'higher-order' in r['unit_label']:
                s03[r['array_id']].append(r)
    rows = []
    for c in tsv(cat_p):
        n = int(c['n_conf']); u = int(c['unit_bp'])
        status = ('not_satellite' if c['element_class'] != 'satellite' else 'unit_below_min' if u < a.min_unit
                  else 'too_few_copies' if n < a.min_copies else 'tested')
        aid = c.get('array_id_v46') or c['array_id'].split('~g')[0]
        t = topo.get(c['run_id'])
        q, ex = (t or {}).get('q_bh_min50', ''), (t or {}).get('order2_excess_bits', '')
        hit = bool(q and ex and float(q) <= 0.05 and float(ex) >= 0.05)
        h = s03.get(aid, [])
        rows.append(dict(run_id=c['run_id'], source=c.get('source', ''), array_id=aid, chrom=c['chrom'], start0=int(c['start0']), end=int(c['end']),
                         element_class='satellite', catalogue_class=c['element_class'], n_conf=n, unit_bp=u, family=c.get('name_v46') or c.get('family', ''),
                         reverse_fraction=c.get('reverse_fraction', ''), G3=c.get('G3', ''), status=status,
                         topology_tested='yes' if t else 'no', topology_q=q, topology_excess_bits=ex, topology_top_context=(t or {}).get('order2_top_context', ''),
                         topology_hit='yes' if hit else '', step03_hor_order=';'.join(sorted({r['hor_order'] for r in h})),
                         step03_n_subunits=';'.join(sorted({r['n_subunits'] for r in h})), step03_subunit_bp=';'.join(sorted({r['subunit_bp'] for r in h}))))
    with open(f'{D}/hor_arrays.tsv', 'w', newline='') as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); wr.writeheader(); wr.writerows(rows)
    tested = sorted((r for r in rows if r['status'] == 'tested'), key=lambda r: (r['chrom'], r['start0']))
    layers = collections.defaultdict(list)                      # chrom -> list of [last_end, [rows]]
    for r in tested:
        for lay in layers[r['chrom']]:
            if r['start0'] >= lay[0]:
                lay[0] = r['end']; lay[1].append(r); break
        else:
            layers[r['chrom']].append([r['end'], [r]])
    batches = [lay[1] for c in sorted(layers) for lay in layers[c]]
    spans = collections.defaultdict(list)                       # chrom -> [(start, end, batch)]
    for i, b in enumerate(batches):
        with open(f'{W}/b{i:03d}_catalogue.tsv', 'w', newline='') as fh:
            wr = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); wr.writeheader(); wr.writerows(b)
        for r in b:
            spans[r['chrom']].append((r['start0'], r['end'], i))
    handles, done = {}, set()
    for d in sources:
        with open(f'{d}/03_monomer_copies.tsv', newline='') as fh:
            rd = csv.reader(fh, delimiter='\t'); h = next(rd); ix = {k: j for j, k in enumerate(h)}
            for row in rd:
                c = row[ix['chrom']]
                if c not in spans:
                    continue
                s, e = int(row[ix['genomic_start_0based']]), int(row[ix['genomic_end']])
                for rs, re_, i in spans[c]:
                    if s >= rs and e <= re_ and (i, c, s, e, row[ix['strand']]) not in done:      # exact duplicate tiles dropped
                        done.add((i, c, s, e, row[ix['strand']]))
                        if i not in handles:
                            handles[i] = open(f'{W}/b{i:03d}_copies.tsv', 'w', newline=''); handles[i].write('\t'.join(COPY_COLS) + '\n')
                        handles[i].write('\t'.join(row[ix[k]] for k in COPY_COLS) + '\n')
        print(f'{G}: copies read from {d}', flush=True)
    for h in handles.values():
        h.close()
    C = collections.Counter(r['status'] for r in rows)
    print(f"{G}: runs {len(rows)} | {dict(C)} | batches {len(batches)} | of the tested runs: topology tested {sum(r['topology_tested'] == 'yes' for r in tested)}, "
          f"topology hit {sum(r['topology_hit'] == 'yes' for r in tested)}, step-03 higher-order split {sum(bool(r['step03_hor_order']) for r in tested)}")


if __name__ == '__main__':
    main()
