#!/usr/bin/env python
"""mp05_profile_calls_controls.py - recurrence profile calls (observed vs NEG-) and POS-/NEG- control experiments.

Run with no arguments: python code/mp05_profile_calls_controls.py     (after mp01; 8 worker processes)
Calls: for every locus, metric (local_cov, block_cov, recurrence_coverage) vs the same-species NEG- pool (order-2 Markov copies trained on each locus, 2 draws per locus,
 the 100 NEG- copies nearest in log span): empirical P = (1 + #NEG >= obs) / (1 + 100); BH q within species.  Unit of replication = locus.
 level calls: LOCAL recurrence = q_local <= 0.05 and local_cov >= 0.05; DISPERSED recurrence = q_block <= 0.05 and >= 1 block pair; GLOBAL = class P (global periodicity by
 definition of the existing class, not re-tested here).  Absence is worded 'not distinguishable from the tested null models'.
Controls (same pipeline, same thresholds): backgrounds = fresh Markov realisations of 60 random loci (span 20-250 kb), 2 species mixed.
  NEG-unplanted: false-positive rate (share of backgrounds with P <= 0.05 for local / dispersed).
  POS-planted-local: 6-kb array of a random 40-80 bp monomer, copies diverged by 5 / 10 / 20 / 30 % (substitutions + 1 indel per 50 bp).
  POS-planted-dispersed-direct / -inverted: one 600-bp segment copied to 4 irregular positions (>= 3 kb apart), diverged by 5 / 10 / 20 / 30 %.
Writes RESULTS/RECURRENCE_PROFILE_2026-11-23.tsv, CONTROLS_POS_NEG_recurrence_2026-11-23.tsv
"""
import os, sys, json, time, numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mp_common import *
import mp01_recurrence as R

DIV = [0.05, 0.10, 0.20, 0.30]
NPOOL = 100


def pool_p(obs_val, span, species, negpool, col):
    pool = negpool[negpool.species == species]
    d = np.abs(np.log(pool.span_bp.to_numpy()) - np.log(span))
    near = pool.iloc[np.argsort(d)[:NPOOL]][col].to_numpy()
    return (1 + int((near >= obs_val - 1e-12).sum())) / (1 + len(near))


def mutate(seq, d, rng):
    s = seq.copy()
    m = rng.random(len(s)) < d
    s[m] = (s[m] + rng.integers(1, 4, size=int(m.sum()))) % 4
    # one indel per 50 bp at rate d (deletions/insertions of 1-3 bp)
    out = []; i = 0
    while i < len(s):
        if rng.random() < d / 50:
            if rng.random() < 0.5: i += int(rng.integers(1, 4)); continue
            out.extend(rng.integers(0, 4, size=int(rng.integers(1, 4))).tolist())
        out.append(int(s[i])); i += 1
    return np.array(out, dtype=np.int8)


def plant_local(bg, d, rng):
    mono = rng.integers(0, 4, size=int(rng.integers(40, 81))).astype(np.int8)
    arr = np.concatenate([mutate(mono, d, rng) for _ in range(6000 // len(mono))])
    p = int(rng.integers(0, max(1, len(bg) - len(arr))))
    return np.concatenate([bg[:p], arr, bg[p + len(arr):]])[:len(bg)]


def plant_dispersed(bg, d, rng, inverted):
    L = 600
    src = int(rng.integers(0, len(bg) - L)); seg = bg[src:src + L].copy()
    out = bg.copy(); used = [(src, src + L)]
    placed = 0; tries = 0
    while placed < 4 and tries < 200:
        tries += 1
        p = int(rng.integers(0, len(bg) - L - 50))
        if any(abs(p - a) < 3000 for a, _ in used): continue
        cp = mutate(seg, d, rng)
        if inverted: cp = (3 - cp[::-1]).astype(np.int8)
        cp = cp[:L]
        out[p:p + len(cp)] = cp; used.append((p, p + len(cp))); placed += 1
    return out


_W = {}


def _init(thr):
    _W['fas'] = {s: Fasta(p) for s, p in FA.items()}; _W['thr'] = thr


def _control(args):
    rec, seed = args
    rng = np.random.default_rng(seed)
    c = _W['fas'][rec['species']].codes(rec['chrom'], int(rec['start0']), int(rec['end']))
    bg = markov_null(c, rng)
    bg = np.where(bg < 4, bg, rng.integers(0, 4, size=len(bg))).astype(np.int8)
    thr = _W['thr'][rec['species']]
    out = []
    p0, *_ = R.profile(bg, thr)
    out.append(dict(control='NEG-unplanted', divergence=0.0, species=rec['species'], span_bp=len(bg), local_cov=p0['local_cov'], block_cov=p0['block_cov'], n_block_pairs=p0['n_block_pairs']))
    for d in DIV:
        p1, *_ = R.profile(plant_local(bg, d, rng), thr)
        out.append(dict(control='POS-planted-local', divergence=d, species=rec['species'], span_bp=len(bg), local_cov=p1['local_cov'], block_cov=p1['block_cov'], n_block_pairs=p1['n_block_pairs']))
        for inv in (False, True):
            p2, *_ = R.profile(plant_dispersed(bg, d, rng, inv), thr)
            out.append(dict(control='POS-planted-dispersed-' + ('inverted' if inv else 'direct'), divergence=d, species=rec['species'], span_bp=len(bg), local_cov=p2['local_cov'], block_cov=p2['block_cov'], n_block_pairs=p2['n_block_pairs']))
    return out


def main():
    t0 = time.time()
    O = pd.read_pickle(os.path.join(RES, '_obs.pkl')); N = pd.read_pickle(os.path.join(RES, '_neg.pkl'))
    loci = load_loci().set_index('locus_id')
    O['arch_class_v49'] = O.locus_id.map(loci.arch_class_v49); O['arch_class'] = O.locus_id.map(loci.arch_class)
    mk = N[N.null == 'markov2']; ws = N[N.null == 'windowshuffle']
    for col in ('local_cov', 'block_cov', 'recurrence_coverage'):
        O[f'P_{col}'] = [pool_p(r[col], r.span_bp, r.species, mk, col) for _, r in O.iterrows()]
        O[f'Pws_{col}'] = [pool_p(r[col], r.span_bp, r.species, ws, col) for _, r in O.iterrows()]
        for sp in ('Gar', 'Mac'):
            m = O.species == sp
            O.loc[m, f'q_{col}'] = bh(O.loc[m, f'P_{col}'].values)
    O['local_recurrence'] = (O.q_local_cov <= 0.05) & (O.local_cov >= 0.05)
    O['dispersed_recurrence'] = (O.q_block_cov <= 0.05) & (O.n_block_pairs >= 1)
    O['global_periodicity_class'] = O.arch_class.eq('P')
    O['recurrence_levels'] = [('local+' if a else '') + ('dispersed+' if b else '') + ('global' if c else '') or 'none distinguishable from the tested null models'
                             for a, b, c in zip(O.local_recurrence, O.dispersed_recurrence, O.global_periodicity_class)]
    O['recurrence_levels'] = O.recurrence_levels.str.rstrip('+')
    O['null_pool'] = 'order-2 Markov NEG- (2 per locus), 100 nearest in log span, same species'
    O['unit_of_replication'] = 'locus'
    O.to_csv(os.path.join(RES, 'RECURRENCE_PROFILE_2026-11-23.tsv'), sep='\t', index=False)
    print(O.groupby('arch_class')[['local_recurrence', 'dispersed_recurrence']].mean().round(2))
    print(O.recurrence_levels.value_counts())
    # ---- controls
    thr = json.load(open(os.path.join(RES, 'CALIBRATION_window_excess_threshold_2026-11-23.json')))
    rng = np.random.default_rng(99)
    pick = loci[(loci.span_bp >= 20000) & (loci.span_bp <= 250000)].sample(60, random_state=5).reset_index()
    jobs = [(r, 5000 + i) for i, r in enumerate(pick.to_dict('records'))]
    with Pool(8, initializer=_init, initargs=(thr,)) as pool:
        rows = [x for part in pool.imap_unordered(_control, jobs) for x in part]
    C = pd.DataFrame(rows)
    C['P_local'] = [pool_p(r.local_cov, r.span_bp, r.species, mk, 'local_cov') for r in C.itertuples()]
    C['P_block'] = [pool_p(r.block_cov, r.span_bp, r.species, mk, 'block_cov') for r in C.itertuples()]
    C['called_local'] = (C.P_local <= 0.05) & (C.local_cov >= 0.05)
    C['called_dispersed'] = (C.P_block <= 0.05) & (C.n_block_pairs >= 1)
    C.to_csv(os.path.join(RES, 'CONTROLS_RAW_recurrence_2026-11-23.tsv'), sep='\t', index=False)
    S = C.groupby(['control', 'divergence']).agg(n=('span_bp', 'size'), local_called=('called_local', 'mean'), dispersed_called=('called_dispersed', 'mean'),
                                                 median_local_cov=('local_cov', 'median'), median_block_cov=('block_cov', 'median')).reset_index()
    S['reading'] = np.where(S.control.str.startswith('NEG'), 'false-positive rate', 'sensitivity')
    S.to_csv(os.path.join(RES, 'CONTROLS_POS_NEG_recurrence_2026-11-23.tsv'), sep='\t', index=False)
    print(S.round(2).to_string()); print(f'{time.time()-t0:.0f}s')


if __name__ == '__main__':
    main()
