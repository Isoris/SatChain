#!/usr/bin/env python3
"""
03b_builtin_decomposer.py

Method B, library-free, pure Python + numpy. No external tool, no R, no install.

Why this is a genuine second method and not a re-run of Method A: StringDecomposer
places boundaries by global dynamic programming against a *consensus monomer*, so
every boundary depends on that consensus. This method never builds a consensus at
all. It places each boundary by aligning a copy to the *next copy in the array*,
which is a purely local, self-referential criterion. The two methods therefore fail
in different ways, which is the point of running both.

Algorithm, per array:
  1. period p from autocorrelation of the whole array (no prior expectation used)
  2. walk from the array start; at each cut point i, choose the step d in
     [0.85p, 1.15p] that maximises the ungapped match between S[i:i+w] and
     S[i+d:i+d+w] over a probe window w
  3. the chosen d is the observed monomer length; i += d and repeat
  4. per-copy identity = match fraction to the following copy (self-referential,
     so it is directly comparable to SD's identity only in distribution, not in
     absolute value; the concordance test in 03c uses boundaries, not identity)

Emits the fixed adapter contract shared by every Method B tool:
  array_id monomer_index chrom genomic_start_0based genomic_end
  observed_length_bp strand identity source_tool tool_version
"""
import argparse, csv, os, sys
import numpy as np

PROBE = 80          # bp probe window for the next-copy match
SLACK = 0.15        # allowed deviation from the period
LAG_LO, LAG_HI = 40, 1000
COMP = str.maketrans('ACGTN', 'TGCAN')


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep strand handling; test reverse-complement/circular phase cases.
def rc(s): return s.translate(COMP)[::-1]


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Keep direct sequence source; verify the same assembly coordinate frame as 02/03.
def read_fasta(path):
    n, s = None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith('>'):
            if n: yield n, ''.join(s).upper()
            n = line[1:].split()[0]; s = []
        else: s.append(line)
    if n: yield n, ''.join(s).upper()


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Compare against primitive-period decomposition, TRF and Fourier/FFT to reject harmonic maxima.
def autocorr_period(a, lo=LAG_LO, hi=LAG_HI):
    hi = min(hi, len(a) // 3)
    if hi <= lo: return None
    best, bv = None, -1.0
    for k in range(lo, hi + 1):
        v = float((a[:-k] == a[k:]).mean())
        if v > bv: bv, best = v, k
    return best, bv


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Compare greedy next-copy matching with StringDecomposer global alignment; flag its 400kb truncation and errors.
def decompose(a, p):
    """walk the array, choosing each step by best next-copy match"""
    n = len(a)
    lo = max(20, int(p * (1 - SLACK)))
    hi = min(n - 1, int(p * (1 + SLACK)))
    ds = np.arange(lo, hi + 1)
    cuts = []
    i = 0
    while i + hi + PROBE < n:
        w = min(PROBE, p)
        probe = a[i:i + w]
        # vectorised: score every candidate step
        best_d, best_s = p, -1.0
        for d in ds:
            s = float((probe == a[i + d:i + d + w]).mean())
            if s > best_s:
                best_s, best_d = s, int(d)
        cuts.append((i, i + best_d, best_s))
        i += best_d
    if i < n:
        cuts.append((i, n, np.nan))
    return cuts


_W = {'fai': None, 'chrom': None, 'seq': None, 'max_bp': 400000}


def _init(genome, max_bp):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from faidx_lite import Fai
    _W['fai'] = Fai(genome); _W['max_bp'] = max_bp


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Cache indexed reference slices and assert interval bounds.
def _chromseq(c):
    if _W['chrom'] != c:
        _W['seq'] = None; _W['chrom'] = c; _W['seq'] = _W['fai'].get(c)
    return _W['seq']


def _one(r):
    chrom = r['chrom']; st = int(r['start_0based']); en = int(r['end'])
    sub = _chromseq(chrom)[st:en][:_W['max_bp']]
    arr = np.frombuffer(sub.encode(), dtype=np.uint8)
    got = autocorr_period(arr)
    if got is None:
        return []
    p, _ = got
    return [[r['array_id'], mi, chrom, st + s0, st + e0, e0 - s0,
             '.', ('NA' if np.isnan(sc) else round(100 * sc, 2)),
             'builtin_nextcopy', '1.0'] for mi, (s0, e0, sc) in enumerate(decompose(arr, p), 1)]


# COMPARISON RECOMMENDATION [DESIGN_ONLY]: Emit method-specific calls with distinct IDs and clear bounded support; do not overwrite StringDecomposer copies.
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genome', required=True)
    ap.add_argument('--arrays', required=True)
    ap.add_argument('--tag', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-array-bp', type=int, default=5000)
    ap.add_argument('--max-bp', type=int, default=400000,
                    help='cap per array; boundaries beyond this are not emitted')
    ap.add_argument('--threads', type=int, default=1)
    a = ap.parse_args()
    run_id = os.environ.get('RUN_ID', 'na')

    arrays = [r for r in csv.DictReader(open(a.arrays), delimiter='\t')
              if int(r['array_length_bp']) >= a.min_array_bp]
    arrays.sort(key=lambda r: (r['chrom'], int(r['start_0based'])))
    # FIX v4.5.1: arrays are independent -> process pool (--threads workers)
    import contextlib
    from concurrent.futures import ProcessPoolExecutor   # fails loudly if a worker dies
    rows = []
    if a.threads <= 1:
        _init(a.genome, a.max_bp); pool_cm = contextlib.nullcontext(None); it = map(_one, arrays)
    else:
        pool_cm = ProcessPoolExecutor(a.threads, initializer=_init, initargs=(a.genome, a.max_bp)); it = pool_cm.map(_one, arrays, chunksize=2)
    with pool_cm:
        for k, got in enumerate(it, 1):
            rows.extend(got)
            if k % 10 == 0 or k == len(arrays):
                print(f'    {k}/{len(arrays)} arrays, {len(rows):,} copies', flush=True)

    p = os.path.join(a.out, '03b_monomer_copies_alt.tsv')
    with open(p, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['array_id', 'monomer_index', 'chrom', 'genomic_start_0based',
                    'genomic_end', 'observed_length_bp', 'strand', 'identity',
                    'source_tool', 'tool_version'])
        w.writerows(rows)
    print(f'    Method B (builtin, library-free): {len(rows):,} monomer copies -> {p}')


if __name__ == '__main__':
    main()
