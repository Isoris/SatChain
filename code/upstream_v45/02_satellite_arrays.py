#!/usr/bin/env python3
"""
02_satellite_arrays.py

Calls satellite arrays from an ANNOTATION-FREE periodicity scan of the assembly,
then reconciles with TRF. This is the gate that catches the v1 failure mode:
an interval that the annotation calls a satellite array but that carries no
tandem periodicity in the raw sequence.

Scan: 10 kb windows, base identity at lag k for k in [40, maxperiod]. A genuine
tandem array gives a sharp peak at the monomer period with harmonics; background
sits at ~0.26.

Output 02_satellite_arrays.tsv columns:
  array_id chrom start_0based end array_length_bp
  period_mode_bp period_median_bp period_min_bp period_max_bp
  lag_identity_max lag_identity_median n_windows harmonic_support
  copy_number_est repeat_class
  supporting_repeat_ids merged_call_count
  trf_period_mode trf_percent_identity_median trf_AT_percent_median
  periodicity_verified terminal_status distance_from_chrom_end_bp
  strand strand_status
  source_tool run_id coordinate_system qc_flag
"""
import argparse, csv, os, collections
import numpy as np

WIN = 10000
STEP = 5000
LAG_MIN, LAG_MAX = 40, 1000
ID_THRESH = 0.34
MERGE_GAP = 20000
TERMINAL_BP = 500000


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Preserve assembly streaming; optionally use indexed slices for region-scale strategy fan-out.
def read_fasta(path):
    name, seq = None, []
    with open(path) as fasta_handle:
        for line in fasta_handle:
            line = line.rstrip()
            if line.startswith('>'):
                if name: yield name, ''.join(seq).upper()
                name = line[1:].split()[0]; seq = []
            else: seq.append(line)
    if name: yield name, ''.join(seq).upper()


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: CURRENT independent 10-kb lag identity scanner, NOT TRF density. Compare TRF union-density clusters and primitive-period/FFT/autocorrelation strategies; mask N, test boundary/window sensitivity.
def scan_reference(seq):
    """v4.4 per-lag loop, kept verbatim as the test oracle for scan()."""
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    lags = np.arange(LAG_MIN, LAG_MAX + 1)
    rows = []
    for st in range(0, len(a) - WIN + 1, STEP):
        w = a[st:st + WIN]
        # Ambiguous bases must NOT match each other as repeat evidence.
        valid = (w == ord('A')) | (w == ord('C')) | (w == ord('G')) | (w == ord('T'))
        if valid.mean() < 0.80:
            rows.append((st, -1, np.nan, np.nan, 0, -1, -1, ())); continue
        v = np.array([((w[:-k] == w[k:]) & (valid[:-k] & valid[k:])).sum()
                      / max(1, (valid[:-k] & valid[k:]).sum()) for k in lags])
        rows.append(_window_call(st, v, lags))
    return rows


def _window_call(st, v, lags):
    j = int(np.argmax(v)); per = int(lags[j]); top = float(v[j])
    med = float(np.median(v))
    # harmonic support: is 2*period also elevated?
    h = 0
    for mlt in (2, 3):
        kk = per * mlt
        if kk <= LAG_MAX:
            if v[kk - LAG_MIN] > med + 0.4 * (top - med): h += 1
    # v4.5.1 additive period evidence (A02/A08 alternates S-A10, S-S09); the
    # winning lag `per` above is untouched and still defines the array call.
    #  primitive: smallest per/m (m=2..8) whose identity is >= 80% of the peak
    #             excess, i.e. `per` is a harmonic of a shorter unit
    #  fft:       fundamental period of the lag-identity profile itself (the
    #             spacing of its harmonic peaks), an independent estimator
    #  top3:      three best non-adjacent lags, for candidate-period sweeps
    prim = per
    for m in range(8, 1, -1):
        if per % m == 0 and per // m >= LAG_MIN:
            if v[per // m - LAG_MIN] >= med + 0.8 * (top - med):
                prim = per // m; break
    # FIX v4.5.1 (audit #4): the lag profile of a tandem array is a comb whose
    # spectrum has power at every multiple of the fundamental frequency; the
    # strongest bin is often a harmonic. Take the LOWEST frequency bin with
    # >= 50% of the maximum power after linear detrending; bins < 2 (period
    # > half the lag range) are unresolvable and give -1.
    t = np.arange(len(v)); x = v - np.polyval(np.polyfit(t, v, 1), t)
    sp = np.abs(np.fft.rfft(x)); sp[:2] = 0.0
    if sp.max() > 0:
        f = int(np.flatnonzero(sp >= 0.5 * sp.max())[0])
        fft_per = int(round(len(x) / f))
    else:
        fft_per = -1
    order = np.argsort(v)[::-1]
    top3 = []
    for q in order:
        q = int(lags[q])
        if all(abs(q - t) > 2 for t in top3):
            top3.append(q)
        if len(top3) == 3: break
    return (st, per, top, med, h, prim, fft_per, tuple(top3))


# FIX v4.5.1: identical statistic, computed with FFT autocorrelation.
# For every lag k, matches(k) = sum over bases b of sum_i I_b[i]*I_b[i+k] (same
# base => both valid), pairs(k) = sum_i V[i]*V[i+k]. Zero padding to NFFT >=
# WIN + LAG_MAX makes the circular correlation linear for all lags used. Counts
# are rounded back to exact integers, so v[k] is bit-identical to the per-lag
# loop (scan_reference), at ~1/30 of the cost on a 1 Gb genome.
NFFT = 16384
BATCH = 128
EXCESS = 0.05


def _acf_counts(x):
    F = np.fft.rfft(x, n=NFFT, axis=1)
    return np.rint(np.fft.irfft(F * np.conj(F), n=NFFT, axis=1)[:, LAG_MIN:LAG_MAX + 1])


def scan(seq):
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    lags = np.arange(LAG_MIN, LAG_MAX + 1)
    starts = list(range(0, len(a) - WIN + 1, STEP))
    rows = []
    for b0 in range(0, len(starts), BATCH):
        bst = starts[b0:b0 + BATCH]
        W = np.stack([a[s:s + WIN] for s in bst])
        valid = np.zeros(W.shape, dtype=bool)
        match = np.zeros((len(bst), lags.size))
        for base in b'ACGT':
            I = (W == base)
            valid |= I
            match += _acf_counts(I.astype(np.float64))
        pairs = _acf_counts(valid.astype(np.float64))
        vfrac = valid.mean(axis=1)
        for r, st in enumerate(bst):
            if vfrac[r] < 0.80:
                rows.append((st, -1, np.nan, np.nan, 0, -1, -1, ())); continue
            v = match[r] / np.maximum(1.0, pairs[r])
            rows.append(_window_call(st, v, lags))
    return rows


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: CURRENT arrays originate from periodicity windows merged <=20kb then TRF reconciled. Fan out candidate interval strategies and compare reciprocal overlap, periods, split/merge, and evidence; never silently drop TRF-only candidates.
def main():
    global WIN, STEP, LAG_MIN, LAG_MAX, ID_THRESH, MERGE_GAP, NFFT, EXCESS
    ap = argparse.ArgumentParser()
    ap.add_argument('--genome', required=True)
    ap.add_argument('--trf', required=True)
    ap.add_argument('--tag', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--threads', type=int, default=4)
    # v4.5.1 (SRC-03/05/06 sweeps): scanner parameters, baseline values as defaults
    ap.add_argument('--win', type=int, default=WIN); ap.add_argument('--step', type=int, default=STEP)
    ap.add_argument('--lag-min', type=int, default=LAG_MIN); ap.add_argument('--lag-max', type=int, default=LAG_MAX)
    ap.add_argument('--id-thresh', type=float, default=ID_THRESH); ap.add_argument('--excess', type=float, default=0.05)
    ap.add_argument('--merge-gap', type=int, default=MERGE_GAP)
    a = ap.parse_args()
    run_id = os.environ.get('RUN_ID', 'na')
    WIN, STEP, LAG_MIN, LAG_MAX, ID_THRESH, MERGE_GAP = a.win, a.step, a.lag_min, a.lag_max, a.id_thresh, a.merge_gap
    EXCESS = a.excess
    NFFT = 1 << (WIN + LAG_MAX + 1).bit_length()      # linear correlation for every lag used
    os.makedirs(a.out, exist_ok=True)

    # SATELLITE v4.2 CLARIFICATION: incoming TRF records are supporting
    # evidence in the current default method; the primary arrays arise from
    # periodicity-scanner windows, NOT from a TRF-call density threshold.
    # COMPARISON RECOMMENDATION [DESIGN_ONLY]: run TRF density as a separate
    # candidate method and compare interval identities before reconciliation.
    trf = collections.defaultdict(list)
    chrlen = {}
    # FIX v4.5.1: every use below filters repeat_class == 'satellite', so only
    # those rows (and only the fields used) are held. Loading the full TRF table
    # (~0.5-1 M rows x 27 fields as dicts) needs several GB of RAM.
    keep_f = ('repeat_id', 'chrom', 'start_0based', 'end', 'array_length_bp',
              'period_bp', 'percent_identity', 'AT_percent', 'repeat_class')
    with open(a.trf) as trf_handle:
        for r in csv.DictReader(trf_handle, delimiter='\t'):
            if r['repeat_class'] != 'satellite': continue
            trf[r['chrom']].append({k: r[k] for k in keep_f})

    arrays = []
    n = 0
    # v4.5.1: per-window scan sidecar (SRC-03/05/06 sweeps, S-A10 tracks) so
    # thresholds and merge gaps can be re-evaluated without rescanning.
    import gzip as _gz
    wfh = _gz.open(os.path.join(a.out, '02_scan_windows.tsv.gz'), 'wt')
    wfh.write('chrom\tstart\tend\tperiod\tlag_identity_max\tlag_identity_median\tharmonic_support\tprimitive_period\tfft_period\tpositive\n')
    for chrom, seq in read_fasta(a.genome):
        chrlen[chrom] = len(seq)
        rows = scan(seq)
        for st, per, top, med, h, prim, fftp, top3 in rows:
            posf = int(per > 0 and top >= ID_THRESH and (top - med) >= EXCESS)
            wfh.write(f'{chrom}\t{st}\t{st + WIN}\t{per}\t{top:.4f}\t{med:.4f}\t{h}\t{prim}\t{fftp}\t{posf}\n'
                      if per > 0 else f'{chrom}\t{st}\t{st + WIN}\t-1\tNA\tNA\t0\t-1\t-1\t0\n')
        pos = [r for r in rows if r[1] > 0 and r[2] >= ID_THRESH and (r[2] - r[3]) >= EXCESS]
        merged = []
        for st, per, top, med, h, prim, fftp, top3 in pos:
            en = st + WIN
            if merged and st - merged[-1]['end'] <= MERGE_GAP:
                m = merged[-1]; m['end'] = en; m['per'].append(per)
                m['top'].append(top); m['h'].append(h)
                m['prim'].append(prim); m['fft'].append(fftp); m['cand'].extend(top3)
            else:
                merged.append({'start': st, 'end': en, 'per': [per], 'top': [top], 'h': [h],
                               'prim': [prim], 'fft': [fftp], 'cand': list(top3)})
        for m in merged:
            n += 1
            aid = f'{a.tag}_SAT{n:05d}'
            pmode = collections.Counter(m['per']).most_common(1)[0][0]
            L = m['end'] - m['start']
            sup = [r for r in trf[chrom]
                   if int(r['end']) > m['start'] and int(r['start_0based']) < m['end']
                   and r['repeat_class'] == 'satellite']
            tp = [int(r['period_bp']) for r in sup]
            # COMPARISON RECOMMENDATION [DESIGN_ONLY]: Retain safe numeric parser; record invalid and missing source values instead of coercing to meaningful zeros.
            def _num(v):
                try: return float(v)
                except (TypeError, ValueError): return None
            tid = [y for y in (_num(r['percent_identity']) for r in sup) if y is not None]
            tat = [y for y in (_num(r['AT_percent']) for r in sup) if y is not None]
            d_end = min(m['start'], chrlen[chrom] - m['end'])
            # v4.5.1 (A05 alternate: TRF union edge). The scan boundaries sit on
            # the 5 kb window grid; the outermost same-period TRF satellite calls
            # give a bp-resolution boundary estimate. Additive columns only; the
            # array interval itself (and its ID) stays on the grid.
            same_per = [r for r in sup if abs(int(r['period_bp']) - pmode) <= max(5, 0.15 * pmode)]
            if same_per:
                # outward at most one step (grid resolution); inward at most one
                # window (the first/last positive window contains the true edge)
                rs = max(m['start'] - STEP, min(int(r['start_0based']) for r in same_per))
                re_ = min(m['end'] + STEP, max(int(r['end']) for r in same_per))
                bev = 'trf_same_period_union'
                if rs > m['start'] + WIN: rs = m['start'] + WIN; bev += '_clipped_inward'
                if re_ < m['end'] - WIN: re_ = m['end'] - WIN; bev += '_clipped_inward'
            else:
                rs, re_, bev = m['start'], m['end'], 'window_grid_only'
            arrays.append([
                aid, chrom, m['start'], m['end'], L,
                pmode, int(np.median(m['per'])), min(m['per']), max(m['per']),
                round(max(m['top']), 4), round(float(np.median(m['top'])), 4),
                len(m['per']), int(np.median(m['h'])),
                round(L / pmode, 1),
                ('microsatellite' if pmode <= 6 else
                 'minisatellite'  if pmode <= 60 else
                 'satellite'),
                ','.join(r['repeat_id'] for r in sup[:50]) or 'none', len(sup),
                (collections.Counter(tp).most_common(1)[0][0] if tp else 'NA'),
                (round(float(np.median(tid)), 1) if tid else 'NA'),
                (round(float(np.median(tat)), 1) if tat else 'NA'),
                'yes',
                'terminal' if d_end <= TERMINAL_BP else 'internal', d_end,
                '.', 'not_tested',
                'periodicity_scan+trf', run_id, 'BED 0-based half-open',
                ';'.join(warn) if (warn :=
                    (['WARN_no_TRF_support'] if not sup else []) +
                    (['WARN_heterogeneous_period_windows']
                     if max(m['per']) - min(m['per']) > max(10, 0.10 * pmode) else []))
                else 'PASS',
                # v4.5.1 additive period evidence columns
                collections.Counter(m['prim']).most_common(1)[0][0],
                collections.Counter(x for x in m['fft'] if x > 0).most_common(1)[0][0]
                    if any(x > 0 for x in m['fft']) else 'NA',
                ','.join(f'{k}:{c}' for k, c in collections.Counter(m['cand']).most_common(3)),
                'harmonic_of_shorter_unit' if collections.Counter(m['prim']).most_common(1)[0][0] != pmode
                    else 'primitive',
                rs, re_, bev, (rs - m['start']), (re_ - m['end'])])
        print(f'    {chrom}: {len(merged)} arrays from {len(rows)} windows', flush=True)
    wfh.close()

    # TRF satellite calls with NO periodicity support -> flagged, kept for audit
    orphan = []
    for chrom, rs in trf.items():
        for r in rs:
            if r['repeat_class'] != 'satellite': continue
            if int(r['array_length_bp']) < 3000: continue
            s, e = int(r['start_0based']), int(r['end'])
            if not any(x[1] == chrom and x[3] > s and x[2] < e for x in arrays):
                orphan.append([r['repeat_id'], chrom, s, e, e - s, r['period_bp'],
                               r['percent_identity'], r['AT_percent']])

    hdr = ['array_id','chrom','start_0based','end','array_length_bp',
           'period_mode_bp','period_median_bp','period_min_bp','period_max_bp',
           'lag_identity_max','lag_identity_median','n_windows','harmonic_support',
           'copy_number_est','repeat_class','supporting_repeat_ids','merged_call_count',
           'trf_period_mode','trf_percent_identity_median','trf_AT_percent_median',
           'periodicity_verified','terminal_status','distance_from_chrom_end_bp',
           'strand','strand_status','source_tool','run_id','coordinate_system','qc_flag',
           'primitive_period_bp','fft_period_bp','period_candidates_top3','period_mode_status',
           'refined_start_0based','refined_end','boundary_evidence',
           'refined_start_shift_bp','refined_end_shift_bp']
    with open(os.path.join(a.out, '02_satellite_arrays.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(hdr); w.writerows(arrays)
    with open(os.path.join(a.out, '02_trf_satellite_no_periodicity.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['repeat_id','chrom','start_0based','end','array_length_bp',
                    'trf_period_bp','trf_percent_identity','AT_percent'])
        w.writerows(orphan)
    # Sidecar inventory: no TRF-only >=3 kb candidate disappears merely because
    # it failed the periodicity screen. Do not feed this union directly to step 03.
    with open(os.path.join(a.out, '02_array_inventory.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['candidate_id','array_id','chrom','start_0based','end',
                    'period_bp','source_class','periodicity_status','qc_flag'])
        for row in arrays:
            w.writerow([row[0], row[0], row[1], row[2], row[3], row[5],
                        'scan_array', 'PERIOD_SUPPORTED', row[hdr.index('qc_flag')]])
        for row in orphan:
            w.writerow([f'{a.tag}_TRF_ONLY_{row[0]}', 'NA', row[1], row[2], row[3], row[5],
                        'TRF_satellite_ge3kb', 'NO_SCAN_PERIODICITY_SUPPORT', 'REVIEW'])
    print(f'    {len(arrays)} periodicity-verified arrays')
    print(f'    {len(orphan)} TRF satellite calls >=3 kb with NO periodicity support (flagged, see 02_trf_satellite_no_periodicity.tsv)')


if __name__ == '__main__':
    main()
