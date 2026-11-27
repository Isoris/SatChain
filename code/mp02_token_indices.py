#!/usr/bin/env python
"""mp02_token_indices.py - MSSP token-level indices (FCS, ROI, ASI, DSI, OSI) within and between loci.

Run with no arguments: python code/mp02_token_indices.py     (uses 8 worker processes; no WSL)

Components (tokens) of a locus = architecture_v49/features.tsv rows ordered by start0: RUN_SAT -> family (sublabel), RUN_GENE / INT / TE / RTE / INS / NCRNA / GAP -> label
(TE = repeat class, INT = interruption class).  Consecutive identical tokens are collapsed (weight = summed bp, count kept).  Strand = strand on the chromosome.
Indices for a pair of component sequences A, B (B is also tried reversed with strands flipped; the better orientation is kept and recorded):
  FCS_w  weighted Jaccard of token weights (bp share)         FCS_p  presence/absence Jaccard (kept separate, as specified)
  ASI    multiset Jaccard of directed transitions token_i -> token_i+1 (collapsed sequences)
  ROI_g  global ordering: weighted LCS, matched weight (A side + B side) / (total A + total B); covA_g / covB_g = matched share of A / B
  ROI_l  local ordering: heaviest contiguous shared token run / min(total A, total B); covA_l / covB_l reported separately
  DSI    spacing: mean over consecutive aligned pairs of min/max of gaps relative to locus span (needs >= 2 aligned tokens)
  OSI    orientation: share of consecutive aligned pairs with the same relative orientation (strand_i * strand_i+1 agrees)
Comparison sets: WITHIN loci = pairs of subregions (greedy segments >= max(5 kb, span/40)); BETWEEN loci = all pairs inside a genome; cross-genome pairs only when both
loci share a defined seq_cluster tier (not 'none').
Writes RESULTS/_tokens.pkl, MSSP_WITHIN_TOKENS_<G>_2026-11-23.tsv.gz, MSSP_BETWEEN_TOKENS_<G>_2026-11-23.tsv.gz  (observed values; nulls are mp03).
"""
import os, sys, time, itertools, numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mp_common import *

CAP = 600  # collapsed tokens per sequence kept in pair DP (longer loci are summarised by their first CAP tokens only if > CAP; flagged)


def build_tokens():
    f = arch_table('features.tsv', usecols=['genome', 'locus_id', 'level', 'kind', 'start0', 'end', 'bp', 'label', 'sublabel', 'strand'])
    f['tok'] = np.where(f.kind == 'RUN_SAT', f.sublabel.fillna(f.label), f.label)
    f['sg'] = f.strand.map({'+': 1, '-': -1}).fillna(0).astype(int)
    f = f.sort_values(['locus_id', 'start0', 'end'])
    out = {}
    for lid, g in f.groupby('locus_id'):
        t = g.tok.to_numpy(); s = g.sg.to_numpy(); st = g.start0.to_numpy(); en = g.end.to_numpy()
        toks = []
        for i in range(len(t)):
            if toks and toks[-1][0] == t[i] and toks[-1][1] == s[i]:
                toks[-1][2] += int(en[i] - st[i]); toks[-1][4] = int(en[i]); toks[-1][5] += 1
            else:
                toks.append([t[i], int(s[i]), int(en[i] - st[i]), int(st[i]), int(en[i]), 1])
        out[lid] = toks
    return out


def subregions(toks, span_start, span_end):
    seg_min = max(5000, (span_end - span_start) / 40)
    segs = []; cur = []; cs = None
    for tk in toks:
        if not cur: cs = tk[3]
        cur.append(tk)
        if tk[4] - cs >= seg_min:
            segs.append(cur); cur = []
    if cur:
        if segs and (cur[-1][4] - cur[0][3]) < seg_min / 2: segs[-1] += cur
        else: segs.append(cur)
    return segs


def prep(toks):
    labs = [t[0] for t in toks]; sg = np.array([t[1] for t in toks]); w = np.array([max(1, t[2]) for t in toks], float)
    st = np.array([t[3] for t in toks]); en = np.array([t[4] for t in toks])
    return dict(labs=labs, sg=sg, w=w, st=st, en=en, span=max(1, (en.max() - st.min()) if len(st) else 1))


def revflip(P):
    return dict(labs=P['labs'][::-1], sg=-P['sg'][::-1], w=P['w'][::-1], st=(P['en'].max() - P['en'])[::-1] if len(P['en']) else P['st'],
                en=(P['en'].max() - P['st'])[::-1] if len(P['en']) else P['en'], span=P['span'])


def fcs(PA, PB):
    wa = {}; wb = {}
    ta = PA['w'].sum(); tb = PB['w'].sum()
    for l, w in zip(PA['labs'], PA['w']): wa[l] = wa.get(l, 0) + w / ta
    for l, w in zip(PB['labs'], PB['w']): wb[l] = wb.get(l, 0) + w / tb
    ks = set(wa) | set(wb)
    num = sum(min(wa.get(k, 0), wb.get(k, 0)) for k in ks); den = sum(max(wa.get(k, 0), wb.get(k, 0)) for k in ks)
    return (num / den if den else 0.0), (len(set(wa) & set(wb)) / len(ks) if ks else 0.0)


def asi(PA, PB):
    ca = {}; cb = {}
    for x, y in zip(PA['labs'][:-1], PA['labs'][1:]): ca[(x, y)] = ca.get((x, y), 0) + 1
    for x, y in zip(PB['labs'][:-1], PB['labs'][1:]): cb[(x, y)] = cb.get((x, y), 0) + 1
    ks = set(ca) | set(cb)
    if not ks: return np.nan
    return sum(min(ca.get(k, 0), cb.get(k, 0)) for k in ks) / sum(max(ca.get(k, 0), cb.get(k, 0)) for k in ks)


def align(PA, PB):
    """weighted LCS (score = wA + wB at matched tokens) and heaviest common contiguous run; returns dict"""
    la, lb = PA['labs'], PB['labs']; n, m = len(la), len(lb)
    wa, wb = PA['w'], PB['w']
    dp = [[0.0] * (m + 1) for _ in range(n + 1)]
    run = [[0.0] * (m + 1) for _ in range(n + 1)]
    best_run = 0.0; best_end = (0, 0)
    for i in range(1, n + 1):
        ai = la[i - 1]; dpi = dp[i]; dpp = dp[i - 1]; ri = run[i]; rp = run[i - 1]
        for j in range(1, m + 1):
            if ai == lb[j - 1]:
                sc = wa[i - 1] + wb[j - 1]
                v = dpp[j - 1] + sc
                if v < dpp[j]: v = dpp[j]
                if v < dpi[j - 1]: v = dpi[j - 1]
                dpi[j] = v
                r = rp[j - 1] + sc; ri[j] = r
                if r > best_run: best_run = r; best_end = (i, j)
            else:
                dpi[j] = dpp[j] if dpp[j] > dpi[j - 1] else dpi[j - 1]
    # traceback of matched pairs
    i, j = n, m; pairs = []
    while i > 0 and j > 0:
        if la[i - 1] == lb[j - 1] and abs(dp[i][j] - (dp[i - 1][j - 1] + wa[i - 1] + wb[j - 1])) < 1e-9:
            pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif dp[i - 1][j] >= dp[i][j - 1]: i -= 1
        else: j -= 1
    pairs.reverse()
    return dp[n][m], best_run, best_end, pairs


def run_local_coverage(PA, PB, best_end, best_run):
    i, j = best_end; wa = PA['w']; wb = PB['w']
    # reconstruct contiguous run backwards
    acc = 0.0; a_w = 0.0; b_w = 0.0
    while i > 0 and j > 0 and PA['labs'][i - 1] == PB['labs'][j - 1] and acc < best_run - 1e-9:
        acc += wa[i - 1] + wb[j - 1]; a_w += wa[i - 1]; b_w += wb[j - 1]; i -= 1; j -= 1
    return a_w, b_w


def order_stats(PA, PB, pairs, orientation_aware=True):
    """DSI and OSI from aligned pairs"""
    if len(pairs) < 3:
        return np.nan, np.nan
    ia = np.array([p[0] for p in pairs]); ib = np.array([p[1] for p in pairs])
    ga = np.diff(PA['st'][ia]) / PA['span']; gb = np.diff(PB['st'][ib]) / PB['span']
    ga = np.abs(ga) + 1e-6; gb = np.abs(gb) + 1e-6
    dsi = float(np.mean(np.minimum(ga, gb) / np.maximum(ga, gb)))
    sa = PA['sg'][ia]; sb = PB['sg'][ib]
    ra = sa[:-1] * sa[1:]; rb = sb[:-1] * sb[1:]
    ok = (ra != 0) & (rb != 0)
    osi = float(np.mean(ra[ok] == rb[ok])) if ok.any() else np.nan
    return dsi, osi


def pair_indices(PA, PB):
    if len(PA['labs']) == 0 or len(PB['labs']) == 0:
        return None
    fw, fp = fcs(PA, PB)
    best = None
    for flip in (False, True):
        Q = revflip(PB) if flip else PB
        tot, brun, bend, pairs = align(PA, Q)
        rg = tot / (PA['w'].sum() + Q['w'].sum())
        if best is None or rg > best[0]:
            best = (rg, tot, brun, bend, pairs, flip, Q)
    rg, tot, brun, bend, pairs, flip, Q = best
    a_g = sum(PA['w'][p[0]] for p in pairs) / PA['w'].sum(); b_g = sum(Q['w'][p[1]] for p in pairs) / Q['w'].sum()
    aw, bw = run_local_coverage(PA, Q, bend, brun)
    rl = brun / (PA['w'].sum() + Q['w'].sum())
    dsi, osi = order_stats(PA, Q, pairs)
    return dict(FCS_w=fw, FCS_p=fp, ASI=asi(PA, Q), ROI_g=rg, covA_g=a_g, covB_g=b_g, ROI_l=rl, covA_l=aw / PA['w'].sum(), covB_l=bw / Q['w'].sum(),
                DSI=dsi, OSI=osi, n_aligned=len(pairs), B_flipped=int(flip), nA=len(PA['labs']), nB=len(PB['labs']))


# ---------------- workers
G = {}


def _init(prep_by_id):
    G['P'] = prep_by_id


def _work(chunk):
    out = []
    for a, b, meta in chunk:
        r = pair_indices(G['P'][a], G['P'][b])
        if r is None: continue
        r.update(meta); r['A'] = a; r['B'] = b
        out.append(r)
    return out


def chunks(lst, n):
    for i in range(0, len(lst), n): yield lst[i:i + n]


def main():
    t0 = time.time(); os.makedirs(RES, exist_ok=True)
    loci = load_loci().set_index('locus_id')
    tok = build_tokens()
    prepd = {}; sub_meta = {}
    over = 0
    for lid, toks in tok.items():
        if len(toks) > CAP: over += 1; toks = toks[:CAP]
        prepd[lid] = prep(toks)
        L = loci.loc[lid]
        segs = subregions(toks, int(L.start0), int(L.end))
        for k, sg in enumerate(segs):
            sid = f'{lid}#s{k+1}'; prepd[sid] = prep(sg)
            sub_meta.setdefault(lid, []).append(sid)
    print('tokens built', len(tok), 'loci;', over, 'loci truncated to', CAP, 'tokens', f'{time.time()-t0:.0f}s', flush=True)
    pd.to_pickle(dict(tok=tok, subs=sub_meta), os.path.join(RES, '_tokens.pkl'))
    with Pool(8, initializer=_init, initargs=(prepd,)) as pool:
        # WITHIN loci: subregion pairs (<= 40 subregions per locus -> <= 780 pairs)
        for sp in ('Gar', 'Mac'):
            jobs = []
            for lid in loci.index[loci.species == sp]:
                ss = sub_meta.get(lid, [])
                for a, b in itertools.combinations(ss, 2):
                    jobs.append((a, b, dict(locus_id=lid, species=sp, arch_class=loci.loc[lid, 'arch_class'])))
            res = [r for part in pool.imap_unordered(_work, list(chunks(jobs, 200))) for r in part]
            df = pd.DataFrame(res); df.to_csv(os.path.join(RES, f'MSSP_WITHIN_TOKENS_{sp}_2026-11-23.tsv.gz'), sep='\t', index=False)
            print(sp, 'within pairs', len(df), f'{time.time()-t0:.0f}s', flush=True)
        # BETWEEN loci (all pairs inside a genome) + cross-genome same seq_cluster tier
        for sp in ('Gar', 'Mac'):
            ids = list(loci.index[loci.species == sp])
            jobs = [(a, b, dict(species=sp, class_A=loci.loc[a, 'arch_class'], class_B=loci.loc[b, 'arch_class'], scope='within_genome')) for a, b in itertools.combinations(ids, 2)]
            res = [r for part in pool.imap_unordered(_work, list(chunks(jobs, 300))) for r in part]
            df = pd.DataFrame(res); df.to_csv(os.path.join(RES, f'MSSP_BETWEEN_TOKENS_{sp}_2026-11-23.tsv.gz'), sep='\t', index=False)
            print(sp, 'between pairs', len(df), f'{time.time()-t0:.0f}s', flush=True)
        gi = loci.index[(loci.species == 'Gar') & (loci.seq_cluster != 'none')]; mi = loci.index[(loci.species == 'Mac') & (loci.seq_cluster != 'none')]
        jobs = [(a, b, dict(species='cross', class_A=loci.loc[a, 'arch_class'], class_B=loci.loc[b, 'arch_class'], scope='cross_genome_same_tier'))
                for a in gi for b in mi if loci.loc[a, 'seq_cluster'] == loci.loc[b, 'seq_cluster']]
        res = [r for part in pool.imap_unordered(_work, list(chunks(jobs, 300))) for r in part]
        pd.DataFrame(res).to_csv(os.path.join(RES, 'MSSP_BETWEEN_TOKENS_cross_2026-11-23.tsv.gz'), sep='\t', index=False)
        print('cross pairs', len(res), f'{time.time()-t0:.0f}s', flush=True)
    print('done')


if __name__ == '__main__':
    main()
