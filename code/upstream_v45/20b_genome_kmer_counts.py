#!/usr/bin/env python3
"""
20b_genome_kmer_counts.py  (v4.5.1; A22 whole-reference marker specificity
without Jellyfish)

Exact genome-wide occurrence counts of the canonical query k-mers written by
`20_array_kmer_mappability.py prepare` (one array, one k), in the format that
`20_array_kmer_mappability.py score --query-counts` reads ("<kmer> <count>").

Method: every chromosome is 2-bit encoded; a 64-bit polynomial rolling hash of
each k-window (forward and reverse complement) is computed with prefix sums,
so the cost is O(genome) per k regardless of k (k=100 costs the same as k=24).
Canonical hash = min(forward, reverse) on both the query and the genome side,
so the canonicalisation is identical by construction. Windows containing a
non-ACGT base are excluded, as in `prepare`. A query absent from the genome
scan gets count 0 (a true scan result, not a missing value); `score` flags any
count below the array-local count as a reference mismatch.

Hash collisions: 64-bit modular hash; with <=1e6 queries against ~1e9 windows
the expected number of false matches is ~5e-5, i.e. none. The run reports the
number of query k-mers whose two hashes collide (always 0 in practice).
"""
import argparse, csv, gzip, os, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from faidx_lite import Fai

B = np.uint64(0x9E3779B97F4A7C15 | 1)          # odd multiplier (mod 2^64 arithmetic)
MASK = np.uint64(0xFFFFFFFFFFFFFFFF)


def modinv64(b):
    """inverse of an odd b modulo 2^64 (Newton iteration)"""
    b = int(b); x = b
    for _ in range(6): x = (x * (2 - b * x)) % (1 << 64)
    return np.uint64(x)


BINV = modinv64(B)
COMP = np.full(256, 255, dtype=np.uint8)
for ch, v in zip(b'ACGT', range(4)): COMP[ch] = v
for ch, v in zip(b'acgt', range(4)): COMP[ch] = v


def pow_table(n, base):
    """base^0 .. base^(n-1) mod 2^64 (uint64 cumprod wraps, which is what we want)"""
    out = np.empty(n, dtype=np.uint64); out[0] = np.uint64(1)
    if n > 1:
        with np.errstate(over='ignore'):
            out[1:] = np.cumprod(np.full(n - 1, base, dtype=np.uint64))
    return out


def window_hashes(codes, k):
    """canonical 64-bit hashes of all k-windows of a 0..3 code array (255 = invalid);
    returns (hashes, valid_mask) of length n-k+1"""
    n = len(codes)
    m = n - k + 1
    if m <= 0: return np.empty(0, dtype=np.uint64), np.empty(0, dtype=bool)
    c = codes.astype(np.uint64); bad = codes == 255
    c[bad] = 0
    with np.errstate(over='ignore'):
        Bp = pow_table(n + 1, B); Bi = pow_table(n + 1, BINV)
        # forward: H(i) = sum_{j=i}^{i+k-1} c[j] * B^(i+k-1-j) = B^(i+k-1) * (P[i+k]-P[i]),  P = cumsum(c * Binv^j)
        P = np.cumsum(c * Bi[:n], dtype=np.uint64); P = np.concatenate(([np.uint64(0)], P))
        hf = (P[k:k + m] - P[0:m]) * Bp[k - 1:k - 1 + m]
        # reverse complement: Hrc(i) = sum_{j} (3-c[i+k-1-j]) * B^(k-1-j) = Binv^i * (Q[i+k]-Q[i]), Q = cumsum((3-c) * B^j)
        Q = np.cumsum((np.uint64(3) - c) * Bp[:n], dtype=np.uint64); Q = np.concatenate(([np.uint64(0)], Q))
        hr = (Q[k:k + m] - Q[0:m]) * Bi[0:m]
    h = np.minimum(hf, hr)
    # a window is valid when it contains no invalid base
    badc = np.concatenate(([0], np.cumsum(bad.astype(np.int64))))
    valid = (badc[k:k + m] - badc[0:m]) == 0
    return h, valid


def hash_string(s):
    codes = np.frombuffer(s.encode(), dtype=np.uint8)
    h, v = window_hashes(COMP[codes], len(s))
    return int(h[0]) if v[0] else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genome', required=True)
    ap.add_argument('--local', required=True, help='20_<array>_k<k>.local.tsv.gz from prepare')
    ap.add_argument('--k', type=int, required=True)
    ap.add_argument('--out', required=True, help='query counts file for `score --query-counts`')
    a = ap.parse_args()
    with gzip.open(a.local, 'rt') as fh:
        queries = [r['kmer'] for r in csv.DictReader(fh, delimiter='\t')]
    if any(len(q) != a.k for q in queries): raise SystemExit('query k-mer length does not match --k')
    qh = {}
    collide = 0
    for q in queries:
        h = hash_string(q)
        if h is None: continue
        if h in qh and qh[h] != q: collide += 1
        qh[h] = q
    qarr = np.array(sorted(qh), dtype=np.uint64)
    counts = np.zeros(len(qarr), dtype=np.int64)
    if len(qarr) == 0:
        open(a.out, 'w').close(); print('    no valid (ACGT-only) query k-mers; empty counts file written'); return
    fai = Fai(a.genome)
    t0 = time.time()
    CHUNK = 8_000_000                     # audit #9: ~56 B/base live -> bounded at ~0.5 GB per chunk
    for chrom in fai.names():
        seq = fai.get(chrom)
        codes_all = COMP[np.frombuffer(seq.encode(), dtype=np.uint8)]
        del seq
        nhit = 0
        for c0 in range(0, len(codes_all), CHUNK):
            codes = codes_all[c0:c0 + CHUNK + a.k - 1]      # overlap k-1 so no window is lost or doubled
            if len(codes) < a.k: break
            h, valid = window_hashes(codes, a.k)
            h = h[valid]
            idx = np.searchsorted(qarr, h)
            idx[idx >= len(qarr)] = 0
            hit = qarr[idx] == h
            if hit.any():
                np.add.at(counts, idx[hit], 1); nhit += int(hit.sum())
            del codes, h, valid, idx, hit
        print(f'    {chrom}: {nhit:,} query-window hits ({time.time() - t0:.0f}s)', flush=True)
        del codes_all
    with open(a.out, 'w') as fh:
        for h, n in zip(qarr.tolist(), counts.tolist()):
            fh.write(f'{qh[h]} {n}\n')
    print(f'    k={a.k}: {len(qarr):,} query k-mers, {int((counts > 0).sum()):,} found, '
          f'{collide} hash collisions among queries -> {a.out}')


if __name__ == '__main__':
    main()
