#!/usr/bin/env python
"""mp03_token_nulls.py - null models for the token-level indices (between-locus pairs) and a locus-level within-locus test.

Run with no arguments: python code/mp03_token_nulls.py      (8 worker processes; no WSL)
BETWEEN loci (pairs inside a genome and cross-genome same-tier pairs).  Screen (stated): both loci have >= 3 collapsed components, presence Jaccard >= 0.2 and
 (ROI_g >= 0.2 or ASI >= 0.1); pairs below the screen are reported as 'below screen (not tested)'.  For each screened pair, N = 100 draws per null:
  CN composition-preserving: B's (label, strand, bp) tuples permuted over B's own position slots (feature counts, orientation totals, length classes kept)
     -> ROI_g, ROI_l, ASI, DSI, OSI under the null
  SN spatially constrained: tuples permuted only inside blocks of 5 consecutive slots (local density and broad order kept) -> ROI_g, ROI_l, ASI
  PN genome-pool resampling: B's labels redrawn from the genome-wide label frequencies (weights, strands, positions kept) -> FCS_w, FCS_p
  reported: observed, null median, excess (obs - median), empirical P = (1 + #null >= obs) / (1 + N), BH q within scope x index.
  Unit of replication = locus pair (components of one locus come from one array / one locus and are not independent replicates).
WITHIN loci: locus-level test.  Statistic = mean over subregion pairs of FCS_p, ROI_g, ASI; null = the locus's collapsed component order permuted (N = 40) and
 re-cut with the same subregion rule.  One P per locus (unit of replication = locus).
Writes RESULTS/MSSP_BETWEEN_NULLS_2026-11-23.tsv.gz and RESULTS/MSSP_WITHIN_LOCUS_TEST_2026-11-23.tsv
"""
import os, sys, time, itertools, numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mp_common import *
import mp02_token_indices as T

N_BETWEEN = 100; N_WITHIN = 40
G = {}


def mkP(labs, sg, w, st, en, span):
    return dict(labs=list(labs), sg=np.array(sg), w=np.array(w, float), st=st, en=en, span=span)


def shuffled(P, rng, mode, pool=None):
    n = len(P['labs'])
    if mode == 'CN': perm = rng.permutation(n)
    elif mode == 'SN':
        perm = np.arange(n)
        for s in range(0, n, 5):
            perm[s:s + 5] = rng.permutation(perm[s:s + 5])
    else: perm = np.arange(n)
    labs = [P['labs'][i] for i in perm]; sg = P['sg'][perm]; w = P['w'][perm]
    if mode == 'PN':
        labs = list(rng.choice(pool[0], size=n, p=pool[1])); sg = P['sg']; w = P['w']
    return mkP(labs, sg, w, P['st'], P['en'], P['span'])


def _init(prep_by_id, pools):
    G['P'] = prep_by_id; G['pools'] = pools


def _pair(args):
    a, b, species, seed = args
    rng = np.random.default_rng(seed)
    PA, PB = G['P'][a], G['P'][b]
    obs = T.pair_indices(PA, PB)
    pool = G['pools'][species]
    nulls = {k: {'ROI_g': [], 'ROI_l': [], 'ASI': [], 'DSI': [], 'OSI': []} for k in ('CN', 'SN')}
    pn = {'FCS_w': [], 'FCS_p': []}
    for _ in range(N_BETWEEN):
        for mode in ('CN', 'SN'):
            r = T.pair_indices(PA, shuffled(PB, rng, mode))
            for k in nulls[mode]: nulls[mode][k].append(r[k])
        Q = shuffled(PB, rng, 'PN', pool)
        fw, fp = T.fcs(PA, Q); pn['FCS_w'].append(fw); pn['FCS_p'].append(fp)
    out = dict(A=a, B=b)
    def stat(name, o, arr):
        arr = np.array(arr, float); ok = ~np.isnan(arr)
        if o is None or (isinstance(o, float) and np.isnan(o)): return
        out[f'{name}_null_median'] = float(np.median(arr[ok])) if ok.any() else np.nan
        out[f'{name}_excess'] = o - out[f'{name}_null_median'] if ok.any() else np.nan
        out[f'{name}_P'] = (1 + int((arr[ok] >= o - 1e-12).sum())) / (1 + int(ok.sum()))
    for k in ('ROI_g', 'ROI_l', 'ASI'):
        stat(k + '_CN', obs[k], nulls['CN'][k]); stat(k + '_SN', obs[k], nulls['SN'][k])
    stat('DSI_CN', obs['DSI'], nulls['CN']['DSI']); stat('OSI_CN', obs['OSI'], nulls['CN']['OSI'])
    stat('FCS_w_PN', obs['FCS_w'], pn['FCS_w']); stat('FCS_p_PN', obs['FCS_p'], pn['FCS_p'])
    return out


def _within(args):
    lid, toks, span_start, span_end, seed = args
    rng = np.random.default_rng(seed)
    def stat(tk):
        segs = T.subregions(tk, span_start, span_end)
        if len(segs) < 2: return None
        Ps = [T.prep(s) for s in segs]
        v = []
        for i, j in itertools.combinations(range(len(Ps)), 2):
            a, b = Ps[i], Ps[j]
            fw, fp = T.fcs(a, b)
            tot, brun, bend, pairs = T.align(a, b)
            v.append((fp, tot / (a['w'].sum() + b['w'].sum()), T.asi(a, b)))
        v = np.array(v, float)
        return np.nanmean(v, axis=0)
    obs = stat(toks)
    if obs is None: return dict(locus_id=lid, n_subregions=1)
    nulls = []
    for _ in range(N_WITHIN):
        perm = rng.permutation(len(toks))
        sh = [list(toks[i]) for i in perm]
        # positions follow the shuffled order (cumulative bp); keeps lengths
        pos = span_start
        for t in sh:
            ln = t[4] - t[3]; t[3] = pos; t[4] = pos + ln; pos += ln
        nulls.append(stat(sh))
    nulls = np.array([x for x in nulls if x is not None], float)
    out = dict(locus_id=lid, n_subregions=len(T.subregions(toks, span_start, span_end)), n_components=len(toks))
    for k, name in enumerate(('FCS_p', 'ROI_g', 'ASI')):
        o = obs[k]; arr = nulls[:, k] if len(nulls) else np.array([])
        out[f'{name}_mean_over_pairs'] = o
        if len(arr) and not np.isnan(o):
            out[f'{name}_null_median'] = float(np.nanmedian(arr)); out[f'{name}_excess'] = o - float(np.nanmedian(arr))
            out[f'{name}_P'] = (1 + int((arr >= o - 1e-12).sum())) / (1 + len(arr))
    return out


def main():
    t0 = time.time()
    loci = load_loci().set_index('locus_id')
    tk = pd.read_pickle(os.path.join(RES, '_tokens.pkl'))['tok']
    P = {l: T.prep(t[:T.CAP]) for l, t in tk.items()}
    pools = {}
    for sp in ('Gar', 'Mac'):
        cnt = {}
        for l in loci.index[loci.species == sp]:
            for t in tk[l]: cnt[t[0]] = cnt.get(t[0], 0) + 1
        labs = list(cnt); p = np.array([cnt[x] for x in labs], float); pools[sp] = (labs, p / p.sum())
    pools['cross'] = pools['Mac']
    # ---- between: screened pairs
    jobs = []; allobs = []
    for sp, f in (('Gar', 'MSSP_BETWEEN_TOKENS_Gar'), ('Mac', 'MSSP_BETWEEN_TOKENS_Mac'), ('cross', 'MSSP_BETWEEN_TOKENS_cross')):
        d = pd.read_csv(os.path.join(RES, f + '_2026-11-23.tsv.gz'), sep='\t'); d['scope_file'] = sp
        s = (d.nA >= 3) & (d.nB >= 3) & (d.FCS_p >= 0.2) & ((d.ROI_g >= 0.2) | (d.ASI >= 0.1))
        d['screen'] = np.where(s, 'screened', 'below screen (not tested)')
        allobs.append(d)
        for k, (_, r) in enumerate(d[s].iterrows()):
            jobs.append((r.A, r.B, sp, 20261123 + len(jobs)))
    print('between pairs screened', len(jobs), flush=True)
    with Pool(8, initializer=_init, initargs=(P, pools)) as pool:
        res = []
        for k, r in enumerate(pool.imap_unordered(_pair, jobs, chunksize=8)):
            res.append(r)
            if k % 500 == 0: print('pair', k, f'{time.time()-t0:.0f}s', flush=True)
    R = pd.DataFrame(res)
    O = pd.concat(allobs, ignore_index=True).merge(R, on=['A', 'B'], how='left')
    for col in [c for c in O.columns if c.endswith('_P')]:
        m = O[col].notna()
        O.loc[m, col.replace('_P', '_q')] = 0.0
        for sc, ix in O[m].groupby('scope_file').groups.items():
            O.loc[ix, col.replace('_P', '_q')] = bh(O.loc[ix, col].values)
    O.to_csv(os.path.join(RES, 'MSSP_BETWEEN_NULLS_2026-11-23.tsv.gz'), sep='\t', index=False, compression='gzip')
    print('between done', f'{time.time()-t0:.0f}s', flush=True)
    # ---- within: locus-level
    wj = []
    for k, l in enumerate(loci.index):
        wj.append((l, tk[l][:T.CAP], int(loci.loc[l, 'start0']), int(loci.loc[l, 'end']), 777 + k))
    with Pool(8) as pool:
        wr = list(pool.imap_unordered(_within, wj, chunksize=4))
    W = pd.DataFrame(wr).merge(loci[['species', 'arch_class']].reset_index(), on='locus_id')
    for col in [c for c in W.columns if c.endswith('_P')]:
        m = W[col].notna(); W.loc[m, col.replace('_P', '_q')] = bh(W.loc[m, col].values)
    W.to_csv(os.path.join(RES, 'MSSP_WITHIN_LOCUS_TEST_2026-11-23.tsv'), sep='\t', index=False)
    print('within done', f'{time.time()-t0:.0f}s')


if __name__ == '__main__':
    main()
