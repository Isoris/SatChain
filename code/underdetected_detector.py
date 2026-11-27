#!/usr/bin/env python3
"""underdetected_detector.py (2026-11-20, diagnostic; reads only, changes nothing in the pipeline)

Pipeline-independent tandem-repeat detector, used to find tandem stretches that SatChain v4.8 / v4.9 left without a run
(report: extras/underdetected_2026-11-20/REPORT.md).

Method (k-mer lag recurrence, forward strand):
  1. every position i gets d_i = distance to the previous occurrence of the same 10-mer (0 when none within MAXD = 3,000 bp or N).
  2. per 100-bp bin, the d values are binned on a log scale (3 % steps); a candidate period P scores the positions whose d is
     P, 2P or 3P (+-3 %; a copy that differs at P is often found again at 2P). The best P of a bin needs >= 30 % of its score at P
     itself. A bin is tandem when score / valid positions >= BIN_FRAC (0.30) and >= 10 positions sit at P.
  3. consecutive tandem bins with a compatible period (+-2 log steps = ~6 %) are merged (gaps of <= 2 bins allowed); the stretch
     starts one period before its first tandem bin (copy 1 has no earlier copy).
  4. per stretch: period refined by ungapped lag identity (best lag within +-5 % of the bin period), primitive period = smallest
     divisor P/k whose lag identity is within 0.05 of the best; copies = length / primitive period; adjacent-copy identity = median
     edlib (infix) identity of up to 40 consecutive copy pairs; unit = medoid copy of up to 25 copies; 100-bp dinucleotide entropy
     (bits, max 4; descriptor only) mean and min.
  5. kept: length >= 300 bp, copies >= 5, adjacent-copy identity >= 60 % (thresholds calibrated with the controls of
     underdetected_controls.py).
Classes (author definitions): micro 1-9 bp, mini 10-99 bp, satellite >= 100 bp (primitive unit).

usage (scan): python -E -P underdetected_detector.py <G> <out tsv> [chrom,chrom,...]   whole genome by default, 1-Mb chunks
"""
import sys, os, math, time
import numpy as np
import edlib

K = 8; MAXD = 3000; BIN = 100; LQ = math.log(1.03); NQ = int(math.log(MAXD / 2) / LQ) + 4
BIN_FRAC = 0.15; MIN_AT_P = 6; MERGE_Q = 2; MAX_GAP_BINS = 2
MIN_LEN = 300; MIN_COPIES = 5; MIN_ADJ_ID = 60.0
CHUNK = 1_000_000; OVERLAP = 12_000
CODE = np.full(256, 4, np.uint8)
for _i, _c in enumerate(b'ACGT'): CODE[_c] = _i; CODE[_c + 32] = _i
Q2 = math.log(2) / LQ; Q3 = math.log(3) / LQ; Q4 = math.log(4) / LQ; SMOOTH = True
FASTA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'


def unit_class(p):
    return 'micro_1-9' if p < 10 else 'mini_10-99' if p < 100 else 'satellite_100plus'


def prev_dist(c):
    """c: uint8 codes (0-3, 4 = N) -> int32 distance to the previous identical K-mer (0 = none / > MAXD)"""
    n = len(c) - K + 1; D = np.zeros(len(c), np.int32)
    if n <= 1: return D
    h = np.zeros(n, np.int64); bad = np.zeros(n, bool)
    for j in range(K): h = h * 4 + np.minimum(c[j:j + n], 3).astype(np.int64); bad |= c[j:j + n] >= 4
    pos = np.flatnonzero(~bad)
    if len(pos) < 2: return D
    hv = h[pos]; o = np.lexsort((pos, hv)); hs, ps = hv[o], pos[o]
    same = hs[1:] == hs[:-1]; d = (ps[1:] - ps[:-1])[same]; at = ps[1:][same]
    d[d > MAXD] = 0; D[at] = d
    return D


def qof(d):
    return np.rint(np.log(np.maximum(d, 2) / 2.0) / LQ).astype(np.int64)


def bin_calls(D, valid):
    """per 100-bp bin: (q*, frac, n_at_P) ; q* = -1 when not tandem"""
    nb = len(D) // BIN; out_q = np.full(nb, -1, np.int64); out_f = np.zeros(nb); out_n = np.zeros(nb, np.int64)
    if nb == 0: return out_q, out_f, out_n
    D = D[:nb * BIN]; valid = valid[:nb * BIN]
    idx = np.flatnonzero(D >= 2)
    b = idx // BIN; q = qof(D[idx])
    C = np.bincount(b * NQ + q, minlength=nb * NQ).reshape(nb, NQ).astype(np.float32)
    V = valid.reshape(nb, BIN).sum(1).astype(np.float32)
    if SMOOTH:                                                                 # 3-bin (300-bp) sliding sums: more positions per decision
        C = C + np.vstack([C[1:], C[:1] * 0]) + np.vstack([C[:1] * 0, C[:-1]]); V = V + np.r_[V[1:], 0] + np.r_[0, V[:-1]]
    pad = np.zeros((nb, NQ + 52), np.float32); pad[:, 1:NQ + 1] = C          # pad[:, q+1] = C[:, q]
    def band(center, half):                                                    # sum of C[:, q+o] for o in center +- half
        return sum(pad[:, 1 + o: 1 + o + NQ] for o in range(int(round(center - half)), int(round(center + half)) + 1))
    c1 = band(0, 1); c2 = band(Q2, 1.5); c3 = band(Q3, 1.2); c4 = band(Q4, 1.2)    # P, 2P, 3P, 4P (+- ~3-4 %)
    S = c1 + c2 + c3 + c4
    S = np.where(c1 >= 0.3 * S, S, 0)
    qs = S.argmax(1); best = S[np.arange(nb), qs]; nat = c1[np.arange(nb), qs]
    frac = best / np.maximum(V, 1)
    ok = (frac >= BIN_FRAC) & (nat >= MIN_AT_P)
    out_q[ok] = qs[ok]; out_f[:] = frac; out_n[:] = nat
    return out_q, out_f, out_n


def merge_bins(qb):
    """-> list of (bin_first, bin_last, q_mode)"""
    res = []; i = 0; nb = len(qb)
    while i < nb:
        if qb[i] < 0: i += 1; continue
        cnt = {qb[i]: 1}; first = last = i; j = i + 1; gap = 0
        while j < nb:
            qm = max(cnt, key=cnt.get)
            if qb[j] >= 0 and abs(qb[j] - qm) <= MERGE_Q:
                cnt[qb[j]] = cnt.get(qb[j], 0) + 1; last = j; gap = 0
            else:
                gap += 1
                if gap > MAX_GAP_BINS: break
            j += 1
        res.append((first, last, max(cnt, key=cnt.get), sum(cnt.values())))
        i = last + 1
    return res


def lag_id(a, P, valid=None):
    if P <= 0 or P >= len(a): return 0.0
    x, y = a[:-P], a[P:]; m = (x < 4) & (y < 4)
    return float(((x == y) & m).sum() / max(1, m.sum()))


def dinuc_entropy(a):
    """100-bp windows, overlapping dinucleotides; returns (mean, min) in bits"""
    ents = []
    for s in range(0, max(1, len(a) - 99), 100):
        w = a[s:s + 100]; m = (w[:-1] < 4) & (w[1:] < 4)
        if m.sum() < 50: continue
        k = (w[:-1].astype(np.int64) * 4 + w[1:])[m]; p = np.bincount(k, minlength=16) / m.sum(); p = p[p > 0]
        ents.append(float(-(p * np.log2(p)).sum()))
    return (round(float(np.mean(ents)), 3), round(float(np.min(ents)), 3)) if ents else ('NA', 'NA')


def describe(a, P0):
    """a: codes of the stretch; P0: bin period -> dict of stretch statistics"""
    lo, hi = max(2, int(math.floor(P0 * 0.95))), max(2, int(math.ceil(P0 * 1.05)))
    best = max(range(lo, hi + 1), key=lambda p: lag_id(a, p)); mb = lag_id(a, best)
    prim = best
    for k in range(min(best // 2, 12), 1, -1):
        p = int(round(best / k))
        if p >= 2 and lag_id(a, p) >= mb - 0.05 and abs(p * k - best) <= max(1, 0.03 * best): prim = p; break
    s = ''.join('ACGTN'[x] for x in a)
    L = len(a); nc = L // prim
    ids = []
    step = max(1, (nc - 1) // 40)
    for j in range(0, nc - 1, step):
        u = s[j * prim:(j + 1) * prim]; dlt = max(2, int(0.15 * prim))
        t = s[max(0, (j + 1) * prim - dlt):(j + 2) * prim + dlt]
        if len(u) < prim or len(t) < prim: continue
        r = edlib.align(u, t, mode='HW'); ids.append(100.0 * (1 - r['editDistance'] / prim))
        if len(ids) >= 40: break
    adj = float(np.median(ids)) if ids else 0.0
    # medoid unit among up to 25 copies from the middle
    mid = nc // 2; cps = [s[j * prim:(j + 1) * prim] for j in range(max(0, mid - 12), min(nc, mid + 13))]
    cps = [c for c in cps if 'N' not in c] or cps
    if len(cps) > 2 and prim <= 1200:
        tot = [sum(edlib.align(x, y + y, mode='HW')['editDistance'] for y in cps if y is not x) for x in cps]
        unit = cps[int(np.argmin(tot))]
    else:
        unit = cps[0] if cps else ''
    em, en = dinuc_entropy(a)
    return dict(period_bp=best, primitive_bp=prim, lag_identity=round(mb, 3), copies=round(L / prim, 1), adj_copy_identity=round(adj, 1),
                entropy_mean=em, entropy_min=en, unit=unit, unit_class=unit_class(prim))


def detect(codes, offset=0, region_lo=None, region_hi=None):
    """codes: uint8 array (0-3, 4 = N) of one sequence slice starting at genome coordinate offset. Returns list of dicts
    (start, end absolute). region_lo/hi: only stretches whose midpoint falls in [lo, hi) are returned (chunk ownership)."""
    D = prev_dist(codes); valid = codes < 4
    qb, fr, na = bin_calls(D, valid)
    out = []
    for b0, b1, q, nbins in merge_bins(qb):
        P0 = 2.0 * math.exp(q * LQ)
        s = max(0, b0 * BIN - int(round(P0))); e = (b1 + 1) * BIN
        if e - s < MIN_LEN or (e - s) / P0 < MIN_COPIES - 0.5: continue
        a = codes[s:e]
        if (a >= 4).mean() > 0.2: continue
        st = describe(a, P0)
        st['bin_frac_mean'] = round(float(fr[b0:b1 + 1][qb[b0:b1 + 1] >= 0].mean()), 3)
        st['tandem_bins'] = nbins
        mid = offset + (s + e) // 2
        if region_lo is not None and not (region_lo <= mid < region_hi): continue
        if (e - s) < MIN_LEN or st['copies'] < MIN_COPIES or st['adj_copy_identity'] < MIN_ADJ_ID: continue
        out.append(dict(start=offset + s, end=offset + e, length=e - s, **st))
    return out


def to_codes(seq):
    return CODE[np.frombuffer(seq.encode(), np.uint8)]


COLS = ['chrom', 'start', 'end', 'length', 'period_bp', 'primitive_bp', 'unit_class', 'copies', 'lag_identity', 'adj_copy_identity',
        'bin_frac_mean', 'tandem_bins', 'entropy_mean', 'entropy_min', 'unit']


def scan_chrom(fa, chrom, ln, fh):
    n = 0
    for lo in range(0, ln, CHUNK):
        hi = min(ln, lo + CHUNK); a0 = max(0, lo - OVERLAP); a1 = min(ln, hi + OVERLAP)
        codes = to_codes(fa.get(chrom, a0, a1))
        for r in detect(codes, a0, lo, hi):
            r['chrom'] = chrom; fh.write('\t'.join(str(r[c]) for c in COLS) + '\n'); n += 1
    return n


def main():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from satutils import io; import sc5, gzip
    G, out = sys.argv[1], sys.argv[2]; want = sys.argv[3].split(',') if len(sys.argv) > 3 else None
    fa = io.Fasta(sc5.fasta(G)); t0 = time.time()
    os.makedirs(os.path.dirname(out) or '.', exist_ok=True)
    with (gzip.open(out, 'wt', newline='\n') if out.endswith('.gz') else open(out, 'w', newline='\n')) as fh:
        fh.write('\t'.join(COLS) + '\n')
        for chrom, (ln, *_x) in fa.idx.items():
            if want and chrom not in want: continue
            n = scan_chrom(fa, chrom, ln, fh); fh.flush()
            print(f'{G} {chrom} {ln:,} bp: {n} stretches ({time.time() - t0:.0f} s)', flush=True)


if __name__ == '__main__':
    main()
