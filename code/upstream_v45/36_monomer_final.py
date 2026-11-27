#!/usr/bin/env python3
"""
36_monomer_final.py  (v4.5.1; the promoted monomer product)

Why: on the Gar run the array-level gates mark 1,539/1,594 arrays REVIEW, but
the failures have two very different causes that a per-array verdict hides:
  (a) diverged tandem domains (adjacent units ~35 % identical): no decomposer
      can resolve copies there; and
  (b) mixed intervals: a genuine satellite block plus adjacent sequence that
      the 10 kb window merge swallowed and the decomposer force-tiled.
Copies must therefore be promoted individually and the characterised extent of
an array is the span of its promoted copies, not the scan interval.

Rules (all thresholds are CLI options):
  copy promoted  <=> complete_or_truncated == complete
                     AND best_alignment_identity >= id_sat (unit > 60 bp) / id_mini (unit <= 60 bp)
  run            = consecutive promoted copies (<= --max-gap-copies demoted copies
                   tolerated inside), >= --min-run-copies copies
  run checks     composition: |mean copy GC - class consensus GC| <= --gc-tol
                 orientation: reverse fraction <= 0.10 or >= 0.90 (coherent)
  unit agreement = SD median copy length vs step-02 period within 10 %
  array status   CHARACTERIZED  runs cover >= 50 % of the scan interval
                 PARTIAL        runs cover 10-50 %
                 DIVERGED_UNRESOLVED  < 10 % (or no run)
                 SHORT_UNIT_UNRESOLVED  unit disagreement + no run (SD fragmentation)
Method C (03d) copies, when present, are reported as the alternative set for
arrays whose SD unit disagrees with the independent period.

Outputs
  36_monomers_final.tsv          every step-03 copy + promoted / reason / run_id
  36_arrays_characterized.tsv    per array: status, unit agreement, runs, promoted stats
  36_characterized_intervals.bed BED6 of runs (name = array|run|family|n_copies)
  36_summary.tsv                 counts and Mb by status
"""
import argparse, collections, csv, os
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True); ap.add_argument('--tag', required=True)
    ap.add_argument('--id-sat', type=float, default=75.0); ap.add_argument('--id-mini', type=float, default=85.0)
    ap.add_argument('--min-run-copies', type=int, default=10); ap.add_argument('--max-gap-copies', type=int, default=1)
    ap.add_argument('--gc-tol', type=float, default=5.0); ap.add_argument('--unit-tol', type=float, default=0.10)
    a = ap.parse_args()
    P = lambda f: os.path.join(a.out, f)
    run_id = os.environ.get('RUN_ID', 'na')

    arrays = {r['array_id']: r for r in csv.DictReader(open(P('02_satellite_arrays.tsv')), delimiter='\t')}
    cons = collections.defaultdict(dict)
    for r in csv.DictReader(open(P('03_array_consensus.tsv')), delimiter='\t'):
        cons[r['array_id']][r['monomer_class']] = r
    g5 = {}
    if os.path.exists(P('03c_decomposer_concordance.tsv')):
        for r in csv.DictReader(open(P('03c_decomposer_concordance.tsv')), delimiter='\t'):
            g5[r['array_id']] = (r['G5_decomposer_concordance'], r.get('SD_vs_02', 'NA'), r.get('methodB_vs_02', 'NA'))
    mc = collections.defaultdict(lambda: [0, 0.0])
    if os.path.exists(P('03d_monomer_copies_pc.tsv')):
        for r in csv.DictReader(open(P('03d_monomer_copies_pc.tsv')), delimiter='\t'):
            mc[r['array_id']][0] += 1; mc[r['array_id']][1] += float(r['identity'])
    dom = {r['array_id']: r['dominant_family_id'] for r in csv.DictReader(open(P('04_array_dominant_family.tsv')), delimiter='\t')} if os.path.exists(P('04_array_dominant_family.tsv')) else {}

    hdr_out = ['assembly_id', 'array_id', 'monomer_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'observed_length_bp', 'strand',
               'monomer_class', 'family_id', 'subfamily_id', 'best_alignment_identity', 'GC_percent', 'complete_or_truncated',
               'promoted', 'promotion_reason', 'run_id_36', 'source_tool', 'run_id']
    out_f = open(P('36_monomers_final.tsv'), 'w', newline=''); ow = csv.writer(out_f, delimiter='\t', lineterminator='\n'); ow.writerow(hdr_out)
    bed = open(P('36_characterized_intervals.bed'), 'w')
    arr_rows = []; status_count = collections.Counter(); status_bp = collections.Counter(); n_prom = n_all = 0

    def flush(aid, rows):
        nonlocal n_prom, n_all
        if not rows: return
        A = arrays[aid]; per = int(A['period_mode_bp']); thr = a.id_mini if per <= 60 else a.id_sat
        rows.sort(key=lambda r: int(r['genomic_start_0based']))
        L = np.array([int(r['observed_length_bp']) for r in rows]); med = float(np.median(L))
        dev = (med - per) / max(1, per)
        unit = 'agree' if abs(dev) <= a.unit_tol else ('SD_shorter' if dev < 0 else 'SD_longer')
        prom = []
        for r in rows:
            nfrac = r['sequence'].count('N') / max(1, len(r['sequence'])) if 'sequence' in r else 0.0
            ok = (r['complete_or_truncated'] == 'complete' and float(r['best_alignment_identity']) >= thr
                  and nfrac <= 0.05 and r['family_id'] != 'N_MASKED')
            reason = ('PASS' if ok else 'contains_N' if (nfrac > 0.05 or r['family_id'] == 'N_MASKED') else
                      'truncated' if r['complete_or_truncated'] != 'complete' else f'identity<{thr:g}')
            prom.append((ok, reason))
        # runs of promoted copies
        runs = []; i = 0; n = len(rows)
        while i < n:
            if not prom[i][0]: i += 1; continue
            j = i; gap = 0; last_ok = i
            while j + 1 < n:
                if prom[j + 1][0]: gap = 0; last_ok = j + 1
                else:
                    gap += 1
                    if gap > a.max_gap_copies: break
                j += 1
            seg = list(range(i, last_ok + 1))
            if sum(1 for k in seg if prom[k][0]) >= a.min_run_copies: runs.append(seg)
            i = last_ok + 1
        run_of = {}
        run_rows = []
        for ri, seg in enumerate(runs, 1):
            pk = [k for k in seg if prom[k][0]]
            for k in seg: run_of[k] = ri
            cls = collections.Counter(rows[k]['monomer_class'] for k in pk).most_common(1)[0][0]
            cgc = float(cons[aid].get(cls, {}).get('consensus_GC_percent', 'nan') or 'nan')
            gc = float(np.mean([float(rows[k]['GC_percent']) for k in pk]))
            rev = sum(1 for k in pk if rows[k]['strand'] == '-') / len(pk)
            s, e = int(rows[seg[0]]['genomic_start_0based']), int(rows[seg[-1]]['genomic_end'])
            comp = 'PASS' if cgc == cgc and abs(gc - cgc) <= a.gc_tol else ('NA' if cgc != cgc else f'dGC={gc - cgc:+.1f}')
            orient = 'coherent' if (rev <= 0.10 or rev >= 0.90) else 'mixed_orientation'
            fam = collections.Counter(rows[k]['family_id'] for k in pk).most_common(1)[0][0]
            run_rows.append((ri, s, e, len(pk), round(float(np.mean([float(rows[k]['best_alignment_identity']) for k in pk])), 2), cls, fam, comp, orient, round(rev, 3)))
            bed.write(f"{A['chrom']}\t{s}\t{e}\t{aid}|run{ri}|{fam}|{len(pk)}copies|{comp}|{orient}\t{min(1000, int(run_rows[-1][4] * 10))}\t{'-' if rev >= 0.9 else '+'}\n")
        cov = sum(e - s for _, s, e, *_ in run_rows) / max(1, int(A['end']) - int(A['start_0based']))
        if runs and cov >= 0.5: status = 'CHARACTERIZED'
        elif runs and cov >= 0.10: status = 'PARTIAL'
        elif not runs and unit != 'agree': status = 'SHORT_UNIT_UNRESOLVED' if per <= 100 else 'UNIT_DISAGREEMENT_UNRESOLVED'
        else: status = 'DIVERGED_UNRESOLVED'
        for k, r in enumerate(rows):
            ow.writerow([a.tag, aid, r['monomer_id'], r['chrom'], r['genomic_start_0based'], r['genomic_end'], r['observed_length_bp'], r['strand'],
                         r['monomer_class'], r['family_id'], r['subfamily_id'], r['best_alignment_identity'], r['GC_percent'], r['complete_or_truncated'],
                         int(prom[k][0] and k in run_of), prom[k][1] if not prom[k][0] else ('PASS' if k in run_of else 'isolated_not_in_run'),
                         run_of.get(k, 'NA'), 'stringdecomposer', run_id])
        n_all += len(rows); n_prom += sum(1 for k in range(n) if prom[k][0] and k in run_of)
        c5 = g5.get(aid, ('NOT_EVALUATED', 'NA', 'NA'))
        arr_rows.append([aid, A['chrom'], A['start_0based'], A['end'], per, dom.get(aid, 'unassigned'), len(rows), sum(1 for p_ in prom if p_[0]),
                         len(runs), sum(r[3] for r in run_rows), round(cov, 4), status, unit, round(med, 1), c5[0], c5[1], c5[2],
                         ';'.join(f'run{r[0]}:{r[1]}-{r[2]}:{r[3]}cp:{r[4]}%:{r[6]}:{r[7]}:{r[8]}' for r in run_rows) or 'NA',
                         (mc[aid][0] if aid in mc else 'NA'), (round(mc[aid][1] / mc[aid][0], 2) if aid in mc and mc[aid][0] else 'NA'), run_id])
        status_count[status] += 1; status_bp[status] += int(A['end']) - int(A['start_0based'])

    cur, buf = None, []
    with open(P('03_monomer_copies.tsv'), newline='') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['array_id'] != cur:
                flush(cur, buf); cur, buf = r['array_id'], []
            buf.append(r)
        flush(cur, buf)
    out_f.close(); bed.close()
    # arrays with no copies at all
    seen = {r[0] for r in arr_rows}
    for aid, A in arrays.items():
        if aid in seen: continue
        arr_rows.append([aid, A['chrom'], A['start_0based'], A['end'], A['period_mode_bp'], dom.get(aid, 'unassigned'), 0, 0, 0, 0, 0.0,
                         'NOT_DECOMPOSED', 'NA', 'NA', 'NOT_EVALUATED', 'NA', 'NA', 'NA', 'NA', 'NA', run_id])
        status_count['NOT_DECOMPOSED'] += 1
    with open(P('36_arrays_characterized.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['array_id', 'chrom', 'start_0based', 'end', 'period_mode_bp', 'dominant_family', 'n_copies', 'n_copies_promotable',
                    'n_runs', 'n_copies_in_runs', 'run_coverage_of_interval', 'status', 'unit_agreement_SD_vs_02', 'SD_median_copy_bp',
                    'G5_decomposer_concordance', 'SD_vs_02', 'methodB_vs_02', 'runs', 'methodC_n_copies', 'methodC_mean_identity', 'run_id'])
        w.writerows(sorted(arr_rows, key=lambda r: (r[1], int(r[2]))))
    with open(P('36_summary.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['status', 'n_arrays', 'Mb_scan_interval'])
        for k, v in status_count.most_common(): w.writerow([k, v, round(status_bp[k] / 1e6, 2)])
        w.writerow(['copies_total', n_all, '']); w.writerow(['copies_promoted_in_runs', n_prom, ''])
    print(f'    final monomers: {n_prom:,}/{n_all:,} copies promoted; arrays by status: {dict(status_count)}')


if __name__ == '__main__':
    main()
