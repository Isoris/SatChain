#!/usr/bin/env python3
"""multi_family_units.py (2026-11-17, round 2): what the runs of a higher-order unit are made of.

ANNOTATION LAYER (measured). A catalogue run is a 'tandem run of a higher-order unit' when its adjacent confident copies rarely repeat
the same family on the same strand (tandem share <= 0.34) but the run holds each family several times (copies / families >= 1.5):
the repeated unit is a string of copies of DIFFERENT families (array_levels.py, level 1). For every such run this script reads its
confident copies (identity >= 80 %) in order and reports: the families in it with their share of the copies and their strand relative
to the dominant family of the run, the period of the motif in copies (the lag k in 2..MAX_LAG with the highest share of copies whose
family and strand equal those k copies further; no period when that share is < MIN_LAG_MATCH), the motif as a string, and the most
frequent ordered pairs with their strand relation (same strand / opposite strand).
Outputs in <dir>: multi_family_units.tsv (one row per run), detector_multi_family_units.tsv (one row per run x family).
usage: python -E -P multi_family_units.py <dir> [--root V] [--defs V/denovo_final_2026-11-17]
"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import random
import module_order as MO      # decision AR6: the shared ordered-token engine
import sys, os, csv, argparse, collections, bisect
csv.field_size_limit(1 << 30)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import array_architecture as AA
TH = dict(COPY_MIN_ID=80.0, MAX_LAG=12, MIN_LAG_MATCH=0.6, MAX_GAP=10)
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('dir'); here = os.path.dirname(os.path.abspath(__file__)); V = os.path.dirname(here)
    ap.add_argument('--root', default=V); ap.add_argument('--defs', default=sc5.path('defs_final', '')); a = ap.parse_args(); D = a.dir
    runs = [r for r in rd(os.path.join(D, 'level1_runs.tsv')) if 'higher-order' in r['level1_call']]; OUT = []; DET = []
    for G in sorted({r['genome'] for r in runs}):
        rs = [r for r in runs if r['genome'] == G]; by = collections.defaultdict(list)
        for r in rs: r['_c'] = []; by[r['chrom']].append(r)
        for v in by.values(): v.sort(key=lambda r: int(r['start0']))
        idx = {c: [int(r['start0']) for r in v] for c, v in by.items()}; ORI = AA.class_orientation(G, a)
        for p in (os.path.join(a.root, 'out', f'fClaHyb_{G}_satellites', '03_monomer_copies.tsv'), os.path.join(a.root, f'new03_{G}', '03_monomer_copies.tsv')):
            if not os.path.exists(p): continue
            with open(p, newline='') as fh:
                h = fh.readline().rstrip('\n').split('\t'); ix = {k: i for i, k in enumerate(h)}; iA, iC, iS, iE, iT, iM, iI = (ix[k] for k in ('array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'strand', 'monomer_class', 'best_alignment_identity')); mx = max(iA, iC, iS, iE, iT, iM, iI) + 1
                for l in fh:
                    f = l.split('\t', mx); c = f[iC]
                    if c not in idx: continue
                    try: idt = float(f[iI])
                    except ValueError: continue
                    if idt < TH['COPY_MIN_ID']: continue
                    s, e = int(f[iS]), int(f[iE]); mid = (s + e) // 2; i = bisect.bisect_right(idx[c], mid) - 1
                    if i < 0: continue
                    r = by[c][i]
                    if mid >= int(r['end']): continue
                    o = ORI.get((f[iA], f[iM])); fam = o['family'] if (o and not o['family'].startswith('new:') and o['family'] not in ('unsupported', 'unassigned')) else 'class:' + f[iA] + '|' + f[iM]
                    st = AA.mul(f[iT], o['orient']) if (o and o['orient'] != '.') else f[iT]; r['_c'].append((s, e, fam, st, (o or {}).get('letter', '')))
        for r in rs:
            cp = sorted(set(r['_c']))
            if len(cp) < 4: continue
            fam = collections.Counter(c[2] for c in cp); dom = fam.most_common(1)[0][0]; ds = collections.Counter(c[3] for c in cp if c[2] == dom).most_common(1)[0][0]
            rel = lambda s: 'same strand' if s == ds else 'opposite strand'; seq = [(c[2], c[3]) for c in cp]; best = (0.0, 0)
            for k in range(2, min(TH['MAX_LAG'], len(seq) // 2) + 1):
                m = sum(seq[i] == seq[i + k] for i in range(len(seq) - k)) / (len(seq) - k)
                if m > best[0] + 1e-9: best = (m, k)
            per = best[1] if best[0] >= TH['MIN_LAG_MATCH'] else ''; motif = ''
            if per:
                mc = collections.Counter(tuple(seq[i:i + per]) for i in range(len(seq) - per + 1)); mot = min((m for m, n in mc.items() if n == mc.most_common(1)[0][1]), key=str); motif = ' '.join(f"{x}{'+' if s == ds else '-'}" for x, s in mot)
            pairs = collections.Counter()
            for x, y in zip(cp, cp[1:]):
                if 0 <= y[0] - x[1] <= TH['MAX_GAP'] and x[2] != y[2]: pairs[(x[2], y[2], 'same strand' if x[3] == y[3] else 'opposite strand')] += 1
            fs = collections.defaultdict(collections.Counter)
            for c in cp: fs[c[2]][rel(c[3])] += 1
            # decision AR6 (2026-11-29): order-aware score of the run beside the lag motif: the family string of the run (consecutive copies of one
            # family and strand collapsed) aligned to itself against orders of the same composition (module_order.py, the shared engine)
            orr = MO.order_recurrence([MO.label(t_) for t_ in MO.tokens_from_copies(cp)], random.Random(f"mfu|{G}|{r['chrom']}|{r['start0']}"))
            OUT.append(dict(order_tokens=orr['n_tokens'], order_labels=orr['n_labels'], order_tested='yes' if orr['tested'] else 'no', order_passed=('yes' if orr['passed'] else 'no') if orr['tested'] else '', order_score=orr['score'],
                            order_null_median=orr['null_median'], order_p=orr['p'], order_null=orr['null'], order_aligned_pairs=orr['n_pairs'], order_pair_labels=orr['n_pair_labels'], order_reason=orr['reason'],
                            genome=G, chrom=r['chrom'], locus_id=r['locus_id'], arch_class=r['arch_class'], run_start0=r['start0'], run_end=r['end'], run_bp=r['bp'], catalogue_family=r['family'], confident_copies=len(cp), n_families=len(fam),
                            families=';'.join(f"{x}:{n / len(cp):.2f}:{fs[x].most_common(1)[0][0]}" for x, n in fam.most_common(8)), motif_period_copies=per, motif_lag_match=round(best[0], 3), motif=motif,
                            motif_bp=(round(per * (int(cp[-1][1]) - int(cp[0][0])) / len(cp)) if per else ''), families_on_opposite_strand=sum(1 for x in fam if fs[x].most_common(1)[0][0] == 'opposite strand'),
                            top_pairs=';'.join(f'{x}>{y}:{s}:{n}' for (x, y, s), n in pairs.most_common(4))))
            for x, n in fam.most_common():
                DET.append(dict(detector='multi_family_units', genome=G, locus=r['locus_id'], chrom=r['chrom'], start0=r['start0'], end=r['end'], item=x, count=n, frequency=round(n / len(cp), 3), confidence='clear' if per else 'weak',
                                evidence=f"strand_relation={fs[x].most_common(1)[0][0]};strand_consistency={fs[x].most_common(1)[0][1] / n:.2f};motif_period_copies={per};motif_lag_match={best[0]:.2f};run_families={len(fam)}", motif=motif, catalogue_family=r['family']))
    for name, rows in (('multi_family_units.tsv', OUT), ('detector_multi_family_units.tsv', DET)):
        with open(os.path.join(D, name), 'w', newline='') as fh:
            cols = list(rows[0].keys()) if rows else ['empty']; w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
            for r in rows: w.writerow([r.get(c, '') for c in cols])
    print('higher-order runs', len(runs), 'described', len(OUT), 'with a motif period', sum(1 for r in OUT if r['motif_period_copies'] != ''), 'with a family on the opposite strand', sum(1 for r in OUT if r['families_on_opposite_strand']))


if __name__ == '__main__':
    main()
