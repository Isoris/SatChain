#!/usr/bin/env python
"""mp01_recurrence.py - per-locus multiscale recurrence profile (Part I), with NEG- and POS- controls.

Run with no arguments: python code/mp01_recurrence.py        (pandas/numpy/scipy from the user site; no WSL)

Recurrence is searched BEFORE periodicity is required, on sequence only (the P/C/I/S labels are not used to find anything):
 (1) LOCAL periodicity: 600-bp windows (step 300); identity at lags 2..300 by FFT autocorrelation; excess = best-lag identity - sum(p_b^2);
     a window is periodic when its excess exceeds the 99th percentile of the same statistic on window-shuffled copies (NEG, pooled per species).
     Periodic windows merge (gap <= 1 window) into subregions (start, end, modal period).
 (2) DISPERSED recurrence / repeated-block homology: canonical 16-mers (1/4 hash-sampled, occurrence 2..20), anchor pairs at distance >= 1000 bp
     (closer pairs belong to local periodicity), chained on diagonals (direct) or antidiagonals (inverted) with band buckets; a block = >= 6 sampled
     anchors and >= 300 bp.  Identity estimate q = (anchors*4/length)^(1/16).  Block families = union-find of overlapping intervals.
 (3) order conservation = share of consecutive block pairs (sorted by first copy) whose second copies keep the order (direct: increasing,
     inverted: decreasing); spacing regularity = median CV of consecutive occurrence starts in families with >= 3 occurrences;
     orientation conservation = share of block pairs in the direct orientation (inverted share = 1 - that).
 (4) recurrence_coverage = union of periodic subregions and recurrent block intervals / callable bp; unexplained = 1 - coverage.
Significance: NEG- copies (window-shuffled, composition-preserving) of every locus, 2 draws; empirical P = (1 + #NEG >= obs) / (1 + N) against the
 same-species NEG pool with the nearest spans (100 nearest in log span); BH q within species.  Unit of replication = locus (copies in one array are not
 independent replicates).  POS- controls: planted local arrays and dispersed blocks (direct / inverted) at 5 / 10 / 20 / 30 % divergence in NEG backgrounds.
"""
import os, sys, time, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mp_common import *

W = 600; STEP = 300; LMAX = 300; K = 16; MAXOCC = 20; DMIN = 1000; MINANCH = 6; MINBLOCK = 300
MASK = (1 << (2 * K)) - 1


# ---------------------------------------------------------------- local periodicity
def window_scores(codes):
    """per window: callable share, best lag, best-lag identity, excess"""
    n = len(codes)
    starts = np.arange(0, max(1, n - W + 1), STEP)
    out = np.full((len(starts), 4), np.nan)
    for r, s in enumerate(starts):
        x = codes[s:s + W]
        call = (x < 4)
        if call.mean() < 0.8:
            continue
        L = len(x)
        corr = np.zeros(L)
        f = np.fft.rfft
        for b in range(4):
            v = (x == b).astype(float)
            fv = f(v, 2 * L)
            corr += np.fft.irfft(fv * np.conj(fv), 2 * L)[:L]
        lags = np.arange(2, LMAX + 1)
        # callable pair count at each lag (N positions excluded)
        cv = call.astype(float); fc = f(cv, 2 * L)
        cnt = np.fft.irfft(fc * np.conj(fc), 2 * L)[:L]
        ident = corr[lags] / np.maximum(cnt[lags], 1)
        j = int(np.argmax(ident))
        p = np.array([(x == b).sum() for b in range(4)], float); p /= max(1, p.sum())
        out[r] = (call.mean(), lags[j], ident[j], ident[j] - float((p ** 2).sum()))
    return starts, out


# ---------------------------------------------------------------- k-mer anchors and blocks
def kmer_codes(codes):
    n = len(codes)
    if n < K: return np.array([], dtype=np.int64), np.array([], dtype=np.int64), np.array([], dtype=np.int8)
    c = codes.astype(np.int64)
    valid = (c < 4).astype(np.int64)
    c0 = np.where(c < 4, c, 0)
    fwd = np.zeros(n - K + 1, dtype=np.int64); rev = np.zeros(n - K + 1, dtype=np.int64); ok = np.ones(n - K + 1, dtype=bool)
    for t in range(K):
        fwd = (fwd << 2) | c0[t:n - K + 1 + t]
        rev = rev | ((3 - c0[t:n - K + 1 + t]) << (2 * t))
        ok &= valid[t:n - K + 1 + t].astype(bool)
    canon = np.minimum(fwd, rev); sign = np.where(fwd <= rev, 1, -1).astype(np.int8)
    pos = np.nonzero(ok)[0]
    return canon[pos], pos.astype(np.int64), sign[pos]


def anchors(codes):
    can, pos, sg = kmer_codes(codes)
    if len(can) == 0: return None
    h = (can * np.int64(0x9E3779B1)) >> 7
    keep = (h % 4) == 0
    can, pos, sg = can[keep], pos[keep], sg[keep]
    o = np.argsort(can, kind='stable'); can, pos, sg = can[o], pos[o], sg[o]
    if len(can) == 0: return None
    brk = np.r_[True, can[1:] != can[:-1]]
    gid = np.cumsum(brk) - 1
    gstart = np.nonzero(brk)[0]; gcount = np.diff(np.r_[gstart, len(can)])
    I, J, O = [], [], []
    for c in range(2, MAXOCC + 1):
        gs = gstart[gcount == c]
        if len(gs) == 0: continue
        idx = gs[:, None] + np.arange(c)[None, :]
        a, b = np.triu_indices(c, 1)
        pi = pos[idx][:, a].ravel(); pj = pos[idx][:, b].ravel()
        si = sg[idx][:, a].ravel(); sj = sg[idx][:, b].ravel()
        lo = np.minimum(pi, pj); hi = np.maximum(pi, pj)
        m = (hi - lo) >= DMIN
        if m.any():
            I.append(lo[m]); J.append(hi[m]); O.append((si[m] == sj[m]))
    if not I: return None
    I = np.concatenate(I); J = np.concatenate(J); O = np.concatenate(O)
    if len(I) > 3_000_000:
        sel = np.random.default_rng(1).choice(len(I), 3_000_000, replace=False); I, J, O = I[sel], J[sel], O[sel]
    return I, J, O


def chain_blocks(I, J, O):
    blocks = []
    for orient in (True, False):
        m = O == orient
        if not m.any(): continue
        i = I[m]; j = J[m]
        diag = (j - i) if orient else (i + j)
        for shift in (0, 24):
            bucket = (diag + shift) // 48
            o = np.lexsort((i, bucket)); b = bucket[o]; ii = i[o]; jj = j[o]
            brk = np.r_[True, (b[1:] != b[:-1]) | ((ii[1:] - ii[:-1]) > 200)]
            gid = np.cumsum(brk) - 1
            n = gid[-1] + 1
            cnt = np.bincount(gid, minlength=n)
            imin = np.full(n, 1 << 60, dtype=np.int64); imax = np.zeros(n, dtype=np.int64)
            jmin = np.full(n, 1 << 60, dtype=np.int64); jmax = np.zeros(n, dtype=np.int64)
            np.minimum.at(imin, gid, ii); np.maximum.at(imax, gid, ii)
            np.minimum.at(jmin, gid, jj); np.maximum.at(jmax, gid, jj)
            ln = imax - imin + K
            good = (cnt >= MINANCH) & (ln >= MINBLOCK)
            for g in np.nonzero(good)[0]:
                q = min(1.0, (cnt[g] * 4 / ln[g]) ** (1 / K))
                blocks.append((int(imin[g]), int(imax[g] + K), int(jmin[g]), int(jmax[g] + K), orient, float(q), int(cnt[g])))
    return blocks


def union_len(iv):
    if not iv: return 0
    iv = sorted(iv); tot = 0; cs, ce = iv[0]
    for s, e in iv[1:]:
        if s > ce: tot += ce - cs; cs, ce = s, e
        else: ce = max(ce, e)
    return tot + ce - cs


def merge_iv(iv):
    iv = sorted(iv); out = []
    for s, e in iv:
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out


def block_metrics(blocks, callable_bp):
    if not blocks:
        return dict(n_block_pairs=0, n_block_families=0, block_cov_bp=0, block_cov=0.0, block_identity_median=np.nan, block_len_median=np.nan,
                    order_conservation=np.nan, spacing_regularity_cv=np.nan, orientation_direct_share=np.nan, n_regular_families=0, max_family_occurrences=0, distance_median=np.nan), []
    iv = []
    for a0, a1, b0, b1, o, q, c in blocks:
        iv += [(a0, a1), (b0, b1)]
    merged = merge_iv(iv)
    # families: union-find over merged intervals
    parent = list(range(len(merged)))
    def find(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    starts = np.array([m[0] for m in merged])
    def which(p):
        return int(np.searchsorted(starts, p, side='right') - 1)
    for a0, a1, b0, b1, o, q, c in blocks:
        ra, rb = find(which(a0)), find(which(b0))
        if ra != rb: parent[ra] = rb
    fam = {}
    for k, m in enumerate(merged): fam.setdefault(find(k), []).append(m)
    cvs = []; reg = 0; maxocc = 0
    for f in fam.values():
        maxocc = max(maxocc, len(f))
        if len(f) >= 3:
            st = np.sort([x[0] for x in f]); d = np.diff(st)
            if d.mean() > 0:
                cv = d.std() / d.mean(); cvs.append(cv); reg += cv <= 0.2
    B = sorted(blocks, key=lambda x: x[0])
    cons = []
    for x, y in zip(B[:-1], B[1:]):
        if x[4] and y[4]: cons.append(y[2] >= x[2])
        elif (not x[4]) and (not y[4]): cons.append(y[2] <= x[2])
    ln = [b[1] - b[0] for b in blocks]
    return dict(n_block_pairs=len(blocks), n_block_families=len(fam), block_cov_bp=union_len(iv), block_cov=union_len(iv) / max(1, callable_bp),
                block_identity_median=float(np.median([b[5] for b in blocks])), block_len_median=float(np.median(ln)),
                order_conservation=float(np.mean(cons)) if len(cons) >= 2 else np.nan,
                spacing_regularity_cv=float(np.median(cvs)) if cvs else np.nan, orientation_direct_share=float(np.mean([b[4] for b in blocks])),
                n_regular_families=int(reg), max_family_occurrences=int(maxocc), distance_median=float(np.median([abs(b[2] - b[0]) for b in blocks]))), merged


def profile(codes, thr_excess):
    """recurrence profile of one sequence (observed or NEG- / POS-)"""
    n = len(codes); callable_bp = int((codes < 4).sum())
    starts, ws = window_scores(codes)
    ex = ws[:, 3]
    per = (ex >= thr_excess) if thr_excess is not None else np.zeros(len(ex), bool)
    per &= ~np.isnan(ex)
    subs = []; k = 0
    idx = np.nonzero(per)[0]
    if len(idx):
        cur = [idx[0], idx[0]]
        for t in idx[1:]:
            if t - cur[1] <= 2: cur[1] = t
            else: subs.append(tuple(cur)); cur = [t, t]
        subs.append(tuple(cur))
    sub_iv = [(int(starts[a]), int(starts[b] + W)) for a, b in subs]
    local_bp = union_len(sub_iv)
    periods = [int(np.bincount(ws[a:b + 1, 1][~np.isnan(ws[a:b + 1, 1])].astype(int)).argmax()) for a, b in subs if (~np.isnan(ws[a:b + 1, 1])).any()]
    an = anchors(codes)
    blocks = chain_blocks(*an) if an is not None else []
    bm, merged = block_metrics(blocks, callable_bp)
    all_iv = sub_iv + [tuple(m) for m in merged]
    cov = union_len(all_iv)
    rec = dict(span_bp=n, callable_bp=callable_bp, n_windows=len(starts), n_periodic_windows=int(per.sum()),
               local_cov_bp=local_bp, local_cov=local_bp / max(1, callable_bp), n_local_subregions=len(sub_iv),
               local_period_median=float(np.median(periods)) if periods else np.nan,
               recurrence_coverage=cov / max(1, callable_bp), unexplained_sequence_fraction=1 - cov / max(1, callable_bp),
               window_excess_median=float(np.nanmedian(ex)) if np.isfinite(ex).any() else np.nan)
    rec.update(bm)
    return rec, sub_iv, merged, blocks, ex


def calibrate(fas, loci, rng):
    """99th percentile of window excess on window-shuffled loci, pooled per species"""
    thr = {}
    for sp in ('Gar', 'Mac'):
        vals = []
        for _, r in loci[loci.species == sp].sample(60, random_state=1).iterrows():
            c = fas[sp].codes(r.chrom, int(r.start0), int(r.end))
            _, ws = window_scores(window_shuffle(c, rng))
            vals.append(ws[:, 3][~np.isnan(ws[:, 3])])
        v = np.concatenate(vals); thr[sp] = float(np.quantile(v, 0.99))
        print(f'{sp}: NEG window-excess q99 = {thr[sp]:.4f} from {len(v)} NEG windows', flush=True)
    return thr


_W = {}


def _winit(thr):
    _W['fas'] = {s: Fasta(p) for s, p in FA.items()}; _W['thr'] = thr


def _locus(args):
    r, seed = args
    rng = np.random.default_rng(seed)
    c = _W['fas'][r['species']].codes(r['chrom'], int(r['start0']), int(r['end']))
    thr = _W['thr'][r['species']]
    rec, subs, merged, blocks, ex = profile(c, thr)
    rec.update(locus_id=r['locus_id'], species=r['species'], arch_class=r['arch_class'], chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']), dominant_family=r['dominant_family'])
    store = dict(subregions=[(int(a), int(b)) for a, b in subs], blocks=[(int(b[0]), int(b[1]), int(b[2]), int(b[3]), bool(b[4]), round(b[5], 3)) for b in blocks[:2000]])
    negs = []
    for kind in ('windowshuffle', 'markov2'):
        for d in range(2):
            cn = window_shuffle(c, rng) if kind == 'windowshuffle' else markov_null(c, rng)
            nrec, *_ = profile(cn, thr)
            nrec.update(locus_id=r['locus_id'], species=r['species'], draw=d, null=kind); negs.append(nrec)
    return rec, store, negs


def main():
    from multiprocessing import Pool
    t0 = time.time(); os.makedirs(RES, exist_ok=True)
    loci = load_loci()
    fas = {s: Fasta(p) for s, p in FA.items()}
    rng = np.random.default_rng(20261123)
    thr = calibrate(fas, loci, rng)
    json.dump(thr, open(os.path.join(RES, 'CALIBRATION_window_excess_threshold_2026-11-23.json'), 'w'))
    jobs = [(r, 20261123 + i) for i, r in enumerate(loci.to_dict('records'))]
    jobs.sort(key=lambda j: -(j[0]['end'] - j[0]['start0']))
    obs_rows, neg_rows, store = [], [], {}
    with Pool(8, initializer=_winit, initargs=(thr,)) as pool:
        for k, (rec, st, negs) in enumerate(pool.imap_unordered(_locus, jobs)):
            obs_rows.append(rec); neg_rows += negs; store[rec['locus_id']] = st
            if k % 25 == 0: print(k, rec['locus_id'], f"{time.time()-t0:.0f}s", flush=True)
    O = pd.DataFrame(obs_rows); N = pd.DataFrame(neg_rows)
    N.to_csv(os.path.join(RES, 'RECURRENCE_NEG_2026-11-23.tsv'), sep='	', index=False)
    json.dump(store, open(os.path.join(RES, '_recurrence_subregions_blocks.json'), 'w'))
    O.to_pickle(os.path.join(RES, '_obs.pkl')); N.to_pickle(os.path.join(RES, '_neg.pkl'))
    print('observed + NEG done', f'{time.time()-t0:.0f}s')


if __name__ == '__main__':
    main()
