#!/usr/bin/env python
"""mp04_sequence_indices.py - sequence-level MSSP indices: SSI, BSI (between loci), BSI / SSI / LSI within loci.

Run with no arguments: python code/mp04_sequence_indices.py     (10 worker processes; no WSL)
BETWEEN loci (inside a genome; cross-genome same-tier pairs are NOT scored here: names differ and the tier is coarse):
  stage 1 (all pairs): canonical 16-mers hash-sampled 1/16 per locus; k-mers present in > 60 loci are dropped (stated: removes simple-repeat / ubiquitous k-mers);
          SSI = shared sampled k-mers / union (Jaccard) and containment = shared / min(size).  Candidate pairs = >= 8 shared sampled k-mers.
  stage 2 (candidate pairs): 1/4-sampled 16-mers, occurrence <= 20 per locus, anchors chained as in mp01 (direct diagonals / inverted antidiagonals, bucket 48 bp,
          block = >= 6 anchors and >= 300 bp).  BSI = (bp of A in blocks + bp of B in blocks) / (callable A + callable B); covA, covB reported separately;
          block identity estimate q = (anchors*4/length)^(1/16); n_blocks; n_occ_A / n_occ_B = distinct merged block intervals (independent occurrences);
          order_conservation and orientation_direct_share as in mp01.  SSI_blk = length-weighted mean block identity.
  null (sequence-composition matched): the SHORTER locus replaced by an order-2 Markov realisation trained on itself (30 draws per pair); empirical
          P = (1 + #null >= obs) / (1 + 30) for BSI and for SSI_blk; BH q.  Unit of replication = locus pair.
WITHIN loci (subregion pairs, subregions as in mp02): BSI from the mp01 blocks (blocks joining two subregions: covered bp of both / callable bp of both);
  LSI = 1 - min(1, d / d95) with d = Euclidean distance of the mean standardized window features (GC, CpG o/e, GC skew, AT skew, entropy3, simple share,
  period strength, k-mer PC1-4) of the two subregions; null for the locus-level mean LSI = windows permuted among subregions (100 draws).
Writes RESULTS/MSSP_BETWEEN_SEQ_<G>_2026-11-23.tsv.gz, MSSP_WITHIN_SEQ_2026-11-23.tsv.gz, MSSP_WITHIN_LSI_LOCUS_2026-11-23.tsv
"""
import os, sys, time, itertools, numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mp_common import *
import mp01_recurrence as R
import mp02_token_indices as T

K = R.K; NNULL = 30; MAXLOCI = 60; CAND = 8
Gl = {}


def sampled_kmers(codes, mod, occ=None):
    can, pos, sg = R.kmer_codes(codes)
    if len(can) == 0: return can, pos, sg
    h = (can * np.int64(0x9E3779B1)) >> 7
    keep = (h % mod) == 0
    return can[keep], pos[keep], sg[keep]


def pair_blocks(cA, pA, sA, cB, pB, sB, ncallA, ncallB):
    if len(cA) == 0 or len(cB) == 0: return None
    oA = np.argsort(cA, kind='stable'); cA, pA, sA = cA[oA], pA[oA], sA[oA]
    oB = np.argsort(cB, kind='stable'); cB, pB, sB = cB[oB], pB[oB], sB[oB]
    uA, iA, nA = np.unique(cA, return_index=True, return_counts=True)
    uB, iB, nB = np.unique(cB, return_index=True, return_counts=True)
    ka = nA <= R.MAXOCC; kb = nB <= R.MAXOCC
    common = np.intersect1d(uA[ka], uB[kb], assume_unique=True)
    if len(common) == 0: return None
    ia = np.searchsorted(uA, common); ib = np.searchsorted(uB, common)
    sa, ca = iA[ia], nA[ia]; sb, cb = iB[ib], nB[ib]
    tot = ca * cb
    if tot.sum() > 4_000_000:
        keep = np.cumsum(tot) <= 4_000_000
        sa, ca, sb, cb, tot = sa[keep], ca[keep], sb[keep], cb[keep], tot[keep]
    rep = np.repeat(np.arange(len(common)), tot)
    off = np.arange(tot.sum()) - np.repeat(np.cumsum(tot) - tot, tot)
    a_idx = sa[rep] + off // cb[rep]; b_idx = sb[rep] + off % cb[rep]
    I = pA[a_idx]; J = pB[b_idx]; O = sA[a_idx] == sB[b_idx]
    blocks = R.chain_blocks(I, J, O)
    return blocks


def bsi_from_blocks(blocks, callA, callB):
    if not blocks:
        return dict(BSI=0.0, covA=0.0, covB=0.0, n_blocks=0, n_occ_A=0, n_occ_B=0, block_identity=np.nan, order_conservation=np.nan, orientation_direct_share=np.nan, SSI_blk=np.nan)
    ia = [(b[0], b[1]) for b in blocks]; ib = [(b[2], b[3]) for b in blocks]
    ua, ub = R.union_len(ia), R.union_len(ib)
    ln = np.array([b[1] - b[0] for b in blocks], float); q = np.array([b[5] for b in blocks])
    B = sorted(blocks, key=lambda x: x[0]); cons = []
    for x, y in zip(B[:-1], B[1:]):
        if x[4] and y[4]: cons.append(y[2] >= x[2])
        elif (not x[4]) and (not y[4]): cons.append(y[2] <= x[2])
    return dict(BSI=(ua + ub) / max(1, callA + callB), covA=ua / max(1, callA), covB=ub / max(1, callB), n_blocks=len(blocks), n_occ_A=len(R.merge_iv(ia)), n_occ_B=len(R.merge_iv(ib)),
                block_identity=float(np.median(q)), order_conservation=float(np.mean(cons)) if len(cons) >= 2 else np.nan,
                orientation_direct_share=float(np.mean([b[4] for b in blocks])), SSI_blk=float((q * ln).sum() / ln.sum()))


def _init():
    Gl['fas'] = {s: Fasta(p) for s, p in FA.items()}
    Gl['cache'] = {}


def seq(lid, sp, chrom, s, e):
    c = Gl['cache'].get(lid)
    if c is None:
        c = Gl['fas'][sp].codes(chrom, s, e)
        if len(Gl['cache']) > 40: Gl['cache'].clear()
        Gl['cache'][lid] = c
    return c


def _pair(args):
    a, b, sp, ra, rb, seed = args
    rng = np.random.default_rng(seed)
    ca = seq(a, sp, ra[0], ra[1], ra[2]); cb = seq(b, sp, rb[0], rb[1], rb[2])
    callA = int((ca < 4).sum()); callB = int((cb < 4).sum())
    kA = sampled_kmers(ca, 4); kB = sampled_kmers(cb, 4)
    obs = bsi_from_blocks(pair_blocks(*kA, *kB, callA, callB) or [], callA, callB)
    short_is_B = len(cb) <= len(ca)
    nb = []; ns = []
    for _ in range(NNULL):
        if short_is_B:
            kN = sampled_kmers(markov_null(cb, rng), 4); r = bsi_from_blocks(pair_blocks(*kA, *kN, callA, callB) or [], callA, callB)
        else:
            kN = sampled_kmers(markov_null(ca, rng), 4); r = bsi_from_blocks(pair_blocks(*kN, *kB, callA, callB) or [], callA, callB)
        nb.append(r['BSI']); ns.append(r['SSI_blk'] if r['n_blocks'] else 0.0)
    nb = np.array(nb); ns = np.array(ns)
    out = dict(A=a, B=b, species=sp); out.update(obs)
    out['BSI_null_median'] = float(np.median(nb)); out['BSI_excess'] = obs['BSI'] - float(np.median(nb)); out['BSI_P'] = (1 + int((nb >= obs['BSI'] - 1e-12).sum())) / (1 + NNULL)
    so = obs['SSI_blk'] if obs['n_blocks'] else 0.0
    out['SSI_blk_null_median'] = float(np.median(ns)); out['SSI_blk_P'] = (1 + int((ns >= so - 1e-12).sum())) / (1 + NNULL)
    return out


def stage1(loci, sp):
    fas = Fasta(FA[sp]); rows = []; sets = {}
    sub = loci[loci.species == sp]
    ids = list(sub.index)
    allc = []; allid = []
    for k, l in enumerate(ids):
        r = sub.loc[l]
        c = fas.codes(r.chrom, int(r.start0), int(r.end))
        can, pos, sg = sampled_kmers(c, 16)
        u = np.unique(can); sets[l] = len(u); allc.append(u); allid.append(np.full(len(u), k, dtype=np.int32))
    allc = np.concatenate(allc); allid = np.concatenate(allid)
    o = np.argsort(allc, kind='stable'); allc = allc[o]; allid = allid[o]
    brk = np.r_[True, allc[1:] != allc[:-1]]; gs = np.nonzero(brk)[0]; gc = np.diff(np.r_[gs, len(allc)])
    n = len(ids); shared = {}
    for c in range(2, MAXLOCI + 1):
        g = gs[gc == c]
        if len(g) == 0: continue
        idx = g[:, None] + np.arange(c)[None, :]
        a, b = np.triu_indices(c, 1)
        pa = allid[idx][:, a].ravel().astype(np.int64); pb = allid[idx][:, b].ravel().astype(np.int64)
        key = pa * n + pb
        u, cnt = np.unique(key, return_counts=True)
        for kk, cc in zip(u.tolist(), cnt.tolist()): shared[kk] = shared.get(kk, 0) + cc
    out = []
    for kk, cc in shared.items():
        i, j = divmod(kk, n); a, b = ids[i], ids[j]
        sa, sb = sets[a], sets[b]
        out.append(dict(A=a, B=b, species=sp, shared_sampled_kmers=cc, SSI_jaccard=cc / (sa + sb - cc), SSI_containment=cc / max(1, min(sa, sb))))
    return pd.DataFrame(out)


def main():
    t0 = time.time()
    loci = load_loci().set_index('locus_id')
    jobs = []; S1 = {}
    for sp in ('Gar', 'Mac'):
        s1 = stage1(loci, sp); S1[sp] = s1
        print(sp, 'stage 1: pairs sharing >= 1 sampled k-mer', len(s1), '; candidates (>= %d)' % CAND, int((s1.shared_sampled_kmers >= CAND).sum()), f'{time.time()-t0:.0f}s', flush=True)
        for _, r in s1[s1.shared_sampled_kmers >= CAND].iterrows():
            la, lb = loci.loc[r.A], loci.loc[r.B]
            jobs.append((r.A, r.B, sp, (la.chrom, int(la.start0), int(la.end)), (lb.chrom, int(lb.start0), int(lb.end)), 20261123 + len(jobs)))
    jobs.sort(key=lambda j: -(j[3][2] - j[3][1] + j[4][2] - j[4][1]))
    res = []
    with Pool(10, initializer=_init) as pool:
        for k, r in enumerate(pool.imap_unordered(_pair, jobs, chunksize=2)):
            res.append(r)
            if k % 200 == 0: print('pair', k, '/', len(jobs), f'{time.time()-t0:.0f}s', flush=True)
    R2 = pd.DataFrame(res)
    for sp in ('Gar', 'Mac'):
        s1 = S1[sp]; d = s1.merge(R2[R2.species == sp], on=['A', 'B', 'species'], how='left')
        for col in ('BSI_P', 'SSI_blk_P'):
            m = d[col].notna(); d.loc[m, col.replace('_P', '_q')] = bh(d.loc[m, col].values)
        d.to_csv(os.path.join(RES, f'MSSP_BETWEEN_SEQ_{sp}_2026-11-23.tsv.gz'), sep='\t', index=False, compression='gzip')
    print('between seq done', f'{time.time()-t0:.0f}s', flush=True)
    # ------------------------------ within loci: BSI from mp01 blocks + LSI
    import json
    st = json.load(open(os.path.join(RES, '_recurrence_subregions_blocks.json')))
    tk = pd.read_pickle(os.path.join(RES, '_tokens.pkl'))['tok']
    rows = []
    for l in loci.index:
        L = loci.loc[l]; segs = T.subregions(tk[l], int(L.start0), int(L.end))
        if len(segs) < 2: continue
        bounds = [(s[0][3] - int(L.start0), s[-1][4] - int(L.start0)) for s in segs]
        bl = st[l]['blocks']
        def which(p):
            for i, (a, b) in enumerate(bounds):
                if a <= p < b: return i
            return -1
        acc = {}
        for (a0, a1, b0, b1, o, q) in bl:
            ia, ib = which((a0 + a1) // 2), which((b0 + b1) // 2)
            if ia < 0 or ib < 0 or ia == ib: continue
            key = (min(ia, ib), max(ia, ib)); acc.setdefault(key, []).append((a0, a1, b0, b1, o, q))
        for (i, j), bs in acc.items():
            ua = R.union_len([(x[0], x[1]) for x in bs] if which((bs[0][0] + bs[0][1]) // 2) == i else [(x[2], x[3]) for x in bs])
            ub = R.union_len([(x[2], x[3]) for x in bs] if which((bs[0][0] + bs[0][1]) // 2) == i else [(x[0], x[1]) for x in bs])
            la = bounds[i][1] - bounds[i][0]; lb = bounds[j][1] - bounds[j][0]
            rows.append(dict(locus_id=l, species=L.species, arch_class=L.arch_class, sub_i=i + 1, sub_j=j + 1, BSI=(ua + ub) / max(1, la + lb), covA=ua / max(1, la), covB=ub / max(1, lb),
                             n_blocks=len(bs), block_identity=float(np.median([x[5] for x in bs])), orientation_direct_share=float(np.mean([x[4] for x in bs]))))
    pd.DataFrame(rows).to_csv(os.path.join(RES, 'MSSP_WITHIN_SEQ_2026-11-23.tsv.gz'), sep='\t', index=False, compression='gzip')
    print('within BSI pairs', len(rows), f'{time.time()-t0:.0f}s', flush=True)
    # LSI
    pw = pd.read_csv(os.path.join(ARCH, 'profile_windows.tsv.gz'), sep='\t')
    feats = ['GC', 'CpG_oe', 'GC_skew', 'AT_skew', 'entropy3', 'simple_share', 'period_strength', 'kmerPC1', 'kmerPC2', 'kmerPC3', 'kmerPC4']
    pw = pw[pw.context_kind != 'flank'].dropna(subset=feats)
    Z = (pw[feats] - pw[feats].mean()) / pw[feats].std()
    pw = pw.assign(**{f: Z[f] for f in feats})
    rng = np.random.default_rng(31)
    lsi_rows = []; dall = []
    by = {l: g for l, g in pw.groupby('locus_id')}
    per = {}
    for l, g in by.items():
        L = loci.loc[l]; segs = T.subregions(tk[l], int(L.start0), int(L.end))
        if len(segs) < 2: continue
        bounds = [(s[0][3], s[-1][4]) for s in segs]
        ws = g.window_start0.to_numpy(); X = g[feats].to_numpy()
        lab = np.full(len(ws), -1)
        for i, (a, b) in enumerate(bounds): lab[(ws >= a) & (ws < b)] = i
        per[l] = (lab, X)
        mean = np.array([X[lab == i].mean(axis=0) if (lab == i).any() else np.full(len(feats), np.nan) for i in range(len(bounds))])
        for i, j in itertools.combinations(range(len(bounds)), 2):
            if np.isnan(mean[i, 0]) or np.isnan(mean[j, 0]): continue
            dall.append(np.linalg.norm(mean[i] - mean[j]))
    d95 = float(np.quantile(dall, 0.95))
    for l, (lab, X) in per.items():
        def mean_lsi(labs):
            ids = [i for i in np.unique(labs) if i >= 0]
            mm = {i: X[labs == i].mean(axis=0) for i in ids}
            v = [1 - min(1, np.linalg.norm(mm[i] - mm[j]) / d95) for i, j in itertools.combinations(ids, 2)]
            return float(np.mean(v)) if v else np.nan, len(ids)
        o, ns = mean_lsi(lab)
        if np.isnan(o): continue
        valid = lab >= 0; nulls = []
        for _ in range(100):
            lp = lab.copy(); lp[valid] = rng.permutation(lab[valid]); nulls.append(mean_lsi(lp)[0])
        nulls = np.array(nulls)
        lsi_rows.append(dict(locus_id=l, species=loci.loc[l, 'species'], arch_class=loci.loc[l, 'arch_class'], n_subregions_with_windows=ns, LSI_mean_over_pairs=o, LSI_null_median=float(np.nanmedian(nulls)),
                             LSI_excess=o - float(np.nanmedian(nulls)), LSI_P=(1 + int((nulls >= o - 1e-12).sum())) / 101))
    W = pd.DataFrame(lsi_rows); W['LSI_q'] = bh(W.LSI_P.values)
    W.to_csv(os.path.join(RES, 'MSSP_WITHIN_LSI_LOCUS_2026-11-23.tsv'), sep='\t', index=False)
    print('LSI loci', len(W), f'd95={d95:.2f}', f'{time.time()-t0:.0f}s')


if __name__ == '__main__':
    main()
