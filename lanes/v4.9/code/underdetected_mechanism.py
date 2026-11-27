#!/usr/bin/env python3
"""underdetected_mechanism.py (2026-11-20, diagnostic) groups the missed stretches of underdetected_analyse.py by MECHANISM (the step
and threshold that lost them; code references in REPORT.md), and writes missed_mechanisms.tsv (haplotype x unit class x mechanism:
stretches, Mb, and the same for stretches >= 1 kb) plus a 'mechanism' column appended to missed_stretches.tsv (rewritten in place).
  M1_no_02_array_long_unit     outside arrays, primitive > 1,000 bp (02 lags 40-1,000; scan-57 large-scale null p99.9 = 0.80)
  M2_no_02_array               outside arrays, other units (02: 10-kb windows, lag identity >= 0.34; 58b: scan-57 p99.9 tier, 58c route)
  M3_period_outside_band       in an array; the stretch unit is outside [0.70, 1.30] x the seed period (only a 2-4 x multiple at most):
                               its copies are 'length_out_of_band' at the class rebuild, k-mer rescue blind below 30 bp / beyond 3 peaks
  M4_unit_class_lost           in an array, unit within the band, but the tiles score < 65 % to every class (the class of this unit
                               never formed or did not survive the rebuild: < 8 copies, pooled junk classes replace the seed)
  M5_near_threshold_identity   in an array, a class of this length exists and tiles score 65-80 % (median): weak copies, < 4 confident
  M6_hmm_or_filter             >= 4 confident tiles but no HMM run, or a run dropped by val56 / 59
  M7_other                     no tiles, array not decomposed
usage: python -E -P underdetected_mechanism.py <out dir>
"""
import sys, os, csv, collections
csv.field_size_limit(1 << 30)


def mech(r):
    c = r['cause']; P = int(r['primitive_bp'])
    if c.startswith('outside_arrays'): return 'M1_no_02_array_long_unit' if P > 1000 else 'M2_no_02_array'
    if c in ('hmm_no_run', 'val56_dropped', 'catalogue_dropped'): return 'M6_hmm_or_filter'
    if c in ('no_tiles', 'array_not_decomposed'): return 'M7_other'
    if r['band_03'] in ('out', 'multiple_in'): return 'M3_period_outside_band'
    try: tid = float(r['tile_id_median'])
    except ValueError: tid = 0.0
    if c.startswith('class_low_identity') and tid >= 65: return 'M5_near_threshold_identity'
    return 'M4_unit_class_lost'


def main():
    od = sys.argv[1]; p = os.path.join(od, 'missed_stretches.tsv')
    R = list(csv.DictReader(open(p), delimiter='\t')); cols = [c for c in R[0].keys() if c != 'mechanism'] + ['mechanism']
    agg = collections.Counter()
    for r in R:
        r['mechanism'] = mech(r); L = int(r['length']); k = (r['haplotype'], r['unit_class'], r['mechanism'])
        agg[k + ('n',)] += 1; agg[k + ('bp',)] += L
        if L >= 1000: agg[k + ('n1k',)] += 1; agg[k + ('bp1k',)] += L
    with open(p + '.tmp', 'w', newline='\n') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in R: fh.write('\t'.join(r[c] for c in cols) + '\n')
    os.replace(p + '.tmp', p)
    with open(os.path.join(od, 'missed_mechanisms.tsv'), 'w', newline='\n') as fh:
        fh.write('haplotype\tunit_class\tmechanism\tstretches\tMb\tstretches_ge_1kb\tMb_ge_1kb\n')
        for k in sorted({k[:3] for k in agg}):
            fh.write('\t'.join(k) + f"\t{agg[k + ('n',)]}\t{agg[k + ('bp',)] / 1e6:.3f}\t{agg[k + ('n1k',)]}\t{agg[k + ('bp1k',)] / 1e6:.3f}\n")
    print(open(os.path.join(od, 'missed_mechanisms.tsv')).read())


if __name__ == '__main__':
    main()
