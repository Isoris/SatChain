"""kmer_rescue.py (SatChain v4.8, 2026-11-15): ADDITIVE k-mer unit rescue for step 03 (--kmer-rescue all | poor).
Ported unchanged in logic from the pilot kadd03q.py (node_profiles_pilot_2026-11-10/code; spec SatChain03_Additive_Kmer_Consensus_Rescue
v01, 2026-11-11; supp tables S15 / S16 of the pilot, whole-genome run S18-S22). Called by 03_monomer_copies.py after its library loop,
with that module passed as M (constants and helpers: MIN_CLASS, CLUSTER_SAMPLE, LEN_TOL, LIB_MIN_ID, rc, consensus_of, circ_match, run_sd,
ordered_valid_calls).

  LIBRARY  the step-03 library A (C01.., P01..) and its final decomposition = loop 1. Kept as the immutable baseline.
  DISCOVER independent of A: canonical 15-mer recurrence in the array sequence. Distance between consecutive occurrences of the same k-mer
           (same strand), counted for k-mers starting in poorly explained bases (no tile or tile identity < 80) [poor] or in all bases
           [all]. Histogram peaks = candidate unit lengths. Per peak: the anchor k-mer with most pairs at that spacing; the windows
           between consecutive anchor occurrences -> medoid -> consensus -> candidate K01.. (phase = anchor).
  SCREEN   candidate ~ an A class (circular, both strands, >= 90 % identity, length within 15 %) -> duplicate_of_Cxx, never sent to SD.
           A classes contained in a candidate (>= 85 % over the A class) are recorded (composite / higher-order note).
  LOOP 2   StringDecomposer over the array with A + K. A is FROZEN; only K consensuses are rebuilt from the copies assigned to them
           (identity >= LIB_MIN_ID, <= 5 % N, no length band); a K with < MIN_CLASS such copies leaves (no_support). Up to MAX_ITER2 rounds.
  DECIDE   per K: support = copies >= 80 %; novel_bp = bases explained (>= 80 %) by K that loop 1 left unexplained; margin = median(best -
           second-best identity) over its supported copies; lost_under_K = loop-1-explained bases its tiles took over and left < 80 %.
           accepted only if support >= MIN_CLASS, novel_bp >= max(3 x len K, NOVEL_FRAC x array), margin >= MARGIN_MIN,
           novel_bp >= NET_MIN x lost_under_K, and the candidate is not a harmonic (one A class at a whole multiple of its length).
           Accepted set == loop-2 set -> loop-2 decomposition; a different non-empty set -> one more SD with A + accepted; none -> loop 1.
Returns dict(library, dec, stats (None = loop 1 kept), cand_rows, lib_rows, n_candidates, accepted, explained_library, explained_final)."""
import os, collections
import numpy as np
import edlib

KMER, SPMIN, SPMAX = 15, 30, 3000
NPEAK, PEAK_MIN = 3, 10          # candidate lengths per array; minimum pair count of a peak
# 2026-11-21 F1 (SATCHAIN_F1=1, default OFF): spacings from 10 bp (units of 10-29 bp were invisible), 6 peaks per array, and an absolute
# novel-bp floor (>= 5 copies of the candidate and >= 300 bp) instead of NOVEL_FRAC x array length (3,200 bp in a 160-kb array)
F1 = os.environ.get('SATCHAIN_F1', '0') == '1'
if F1: SPMIN, NPEAK = 10, 6
GOOD_ID = 80.0
MAX_ITER2 = 3
NOVEL_FRAC, MARGIN_MIN, NET_MIN = 0.02, 2.0, 3
DUP_ID, CONTAIN_ID = 90.0, 85.0
CAND_COLS = ['candidate', 'peak_bp', 'peak_pairs', 'anchor_pairs', 'windows', 'win_len_median', 'length', 'dup_of', 'contains',
             'support', 'novel_bp', 'lost_under_K', 'margin', 'decision', 'reasons', 'gain_pts', 'deviation_copies', 'deviation_bp']
SEED_DEVREC = os.environ.get('SATCHAIN_SEED_DEVREC', '0')    # 0 off | 1 deviation copies anywhere | 2 deviation copies in tandem (runs of >= 3 consecutive)
LIB_COLS = ['versioned_id', 'source', 'length', 'copies_library', 'copies_loop2', 'copies_final', 'sequence']


def tiles_of(dec):
    T = []
    for f in dec:
        m = f[1]; sb = float(f[6]) if len(f) > 6 and f[6] not in ('None', '') else -1.0
        T.append((int(f[2]), int(f[3]) + 1, m.rstrip("'"), '-' if m.endswith("'") else '+', float(f[4]), sb))
    return T


def explained(T, n):
    x = np.zeros(n, bool)
    for s, e, c, st, i, sb in T:
        if i >= GOOD_ID: x[s:e] = True
    return x


def kmer_codes(seq):
    b = np.frombuffer(seq.upper().encode(), dtype=np.uint8); m = np.full(256, -1, np.int64)
    for ch, v in zip(b'ACGT', range(4)): m[ch] = v
    v = m[b]
    if len(v) < KMER: return None
    W = np.lib.stride_tricks.sliding_window_view(v, KMER); bad = (W < 0).any(1)
    p = 4 ** np.arange(KMER - 1, -1, -1, dtype=np.int64)
    fw = (np.where(W < 0, 0, W) * p).sum(1); rv = ((3 - np.where(W < 0, 0, W))[:, ::-1] * p).sum(1)
    can = np.minimum(fw, rv); return can, fw == can, bad


def discover(M, full, poor):
    """k-mer recurrence spacing -> list of candidate dicts + histogram"""
    r = kmer_codes(full)
    if r is None: return [], np.zeros(SPMAX + 1, int)
    can, fwd, bad = r; pos = np.nonzero(~bad)[0]
    o = np.argsort(can[pos], kind='stable'); pos = pos[o]; c = can[pos]
    same = c[1:] == c[:-1]; a, b = pos[:-1][same], pos[1:][same]
    d = b - a; ok = (d >= SPMIN) & (d <= SPMAX) & poor[a] & (fwd[a] == fwd[b])
    a, b, d, code = a[ok], b[ok], d[ok], c[:-1][same][ok]
    hist = np.bincount(d, minlength=SPMAX + 1)[:SPMAX + 1]
    sm = np.convolve(hist, np.ones(5), 'same'); work = sm.astype(float).copy(); cands = []
    bg = np.median(sm[SPMIN:][sm[SPMIN:] > 0]) if (sm[SPMIN:] > 0).any() else 0
    for _ in range(NPEAK):
        P = int(work.argmax())
        if work[P] < max(PEAK_MIN, 3 * bg): break
        w = max(5, int(0.03 * P)); work[max(0, P - w):P + w + 1] = 0
        sel = np.abs(d - P) <= max(3, 0.05 * P)
        cnt = collections.Counter(code[sel].tolist())
        for anc, n in cnt.most_common(5):
            if n < M.MIN_CLASS: break
            k = sel & (code == anc)
            wins = []
            for x, y in zip(a[k], b[k]):
                wins.append(full[x:y] if fwd[x] else M.rc(full[x + KMER:y + KMER]))
            wins = [s for s in wins if s.count('N') <= 0.05 * len(s)]
            if len(wins) < M.MIN_CLASS: continue
            samp = wins if len(wins) <= 30 else [wins[i] for i in np.linspace(0, len(wins) - 1, 30).astype(int)]
            D = [sum(edlib.align(x, y, mode='NW')['editDistance'] for y in samp) for x in samp]
            med = samp[int(np.argmin(D))]
            big = wins if len(wins) <= M.CLUSTER_SAMPLE else [wins[i] for i in np.linspace(0, len(wins) - 1, M.CLUSTER_SAMPLE).astype(int)]
            cons = M.consensus_of(big, med); cons = M.consensus_of(big, cons)
            cands.append(dict(peak_bp=P, peak_pairs=int(sm[P]), anchor_pairs=int(n), windows=len(wins),
                              win_len_median=int(np.median([len(x) for x in wins])), seq=cons))
            break
    return cands, hist


def sd_dec(M, fa, n, lib, tmp, tag):
    """StringDecomposer with library lib -> (cleaned SD rows, clean-up stats)"""
    mf = os.path.join(tmp, f'klib_{tag}.fa')
    with open(mf, 'w') as fh:
        for nm, s in lib: fh.write(f'>{nm}\n{s}\n')
    st = {}
    dec = M.ordered_valid_calls(M.run_sd(fa, mf, os.path.join(tmp, f'ksd_{tag}'), second_best=True), n, st)
    if getattr(M, 'EDGE_FIX', False):                       # v4.9 (2026-11-17): batch-edge tiles replaced (v49_fixes.edge_fix); off = v4.8
        import v49_fixes
        dec = v49_fixes.edge_fix(M, fa, lib, tmp, f'k{tag}', dec, st)
    return dec, st


def rescue(M, aid, full, fa, tmp, library, dec1, mode='all', cands=None, prefix='K', need_abs=False, gain_min=None, rebuild=True):
    # PILOT 2026-12-01: cands = external candidates (detector seeds, prefix 'D') judged by the same loop; need_abs = the F1 absolute
    # novel-bp floor; gain_min = mean identity gain of the placed copies over the tandem of the best 1-6 bp motif (v49_fixes evidence rule)
    n = len(full); A = list(library); L1 = tiles_of(dec1); x1 = explained(L1, n)
    poor = ~x1 if mode == 'poor' else np.ones(n, bool)
    if cands is None: cands, hist = discover(M, full, poor)
    else: hist = None
    keep = []
    for k, c in enumerate(cands, 1):
        c['id'] = f'{prefix}{k:02d}'; c['length'] = len(c['seq']); c['dup_of'] = ''; c['contains'] = []
        for nm, s in A:
            pid, cov, _ = M.circ_match(c['seq'], s)
            if pid >= DUP_ID and abs(len(c['seq']) - len(s)) <= M.LEN_TOL * max(len(c['seq']), len(s)): c['dup_of'] = nm
            for ss in (s, M.rc(s)):
                if len(ss) < len(c['seq']):
                    rr = edlib.align(ss, c['seq'] + c['seq'], mode='HW')
                    if rr['editDistance'] >= 0 and 100 * (1 - rr['editDistance'] / len(ss)) >= CONTAIN_ID:
                        c['contains'].append(nm); break
        for o in keep:                                          # candidate-candidate duplicates: the first (larger peak) wins
            pid, cov, _ = M.circ_match(c['seq'], o['seq'])
            if pid >= DUP_ID and abs(len(c['seq']) - len(o['seq'])) <= M.LEN_TOL * len(o['seq']): c['dup_of'] = o['id']
        if not c['dup_of']: keep.append(c)
    # ---- LOOP 2: A frozen + K rebuilt
    K = {c['id']: c['seq'] for c in keep}; fate = {c['id']: '' for c in keep}
    dec2, st2 = dec1, None; L2 = L1
    for it in range(MAX_ITER2 + 1):
        if not K: break
        dec2, st2 = sd_dec(M, fa, n, A + list(K.items()), tmp, f'L2_{it}'); L2 = tiles_of(dec2)
        if it == MAX_ITER2: break
        newK, moved = {}, False
        for kid, s in K.items():
            cp = [(full[a:b] if st == '+' else M.rc(full[a:b])) for a, b, c, st, i, sb in L2 if c == kid and i >= M.LIB_MIN_ID]
            cp = [x for x in cp if x.count('N') <= 0.05 * len(x)]
            if len(cp) < M.MIN_CLASS: fate[kid] = f'no_support_iter{it}'; moved = True; continue
            big = cp if len(cp) <= M.CLUSTER_SAMPLE else [cp[i] for i in np.linspace(0, len(cp) - 1, M.CLUSTER_SAMPLE).astype(int)]
            ref = min(big, key=lambda x: abs(len(x) - np.median([len(y) for y in big])))
            ns = M.consensus_of(big, ref) if rebuild else s; newK[kid] = ns      # PILOT: a detector seed keeps its unit (rebuild shrank 10-15 bp units to 7-10 bp)
            if M.circ_match(ns, s)[0] < 99.5: moved = True
        K = newK
        if not moved: break
    if not K: dec2, st2, L2 = dec1, None, L1                # every candidate dropped: the challenger is the baseline
    x2 = explained(L2, n)
    # ---- DECIDE
    accepted = []
    for c in cands:
        kid = c['id']; ev = dict(support=0, novel_bp=0, lost_under_K=0, margin='NA', reasons=[])
        if c['dup_of']: ev['reasons'].append(f'duplicate_of_{c["dup_of"]}')
        elif fate.get(kid): ev['reasons'].append(fate[kid])
        elif kid not in K: ev['reasons'].append('dropped_in_loop2')
        else:
            kt = [t for t in L2 if t[2] == kid]; sup = [t for t in kt if t[4] >= GOOD_ID]
            kx = np.zeros(n, bool); ku = np.zeros(n, bool)
            for t in sup: kx[t[0]:t[1]] = True
            for t in kt: ku[t[0]:t[1]] = True
            ev['support'] = len(sup); ev['novel_bp'] = int((kx & ~x1).sum()); ev['lost_under_K'] = int((x1 & ~x2 & ku).sum())
            mg = [t[4] - t[5] for t in sup if t[5] >= 0]
            ev['margin'] = round(float(np.median(mg)), 2) if mg else 'NA'
            need = max(5 * len(K[kid]), 300) if (F1 or need_abs) else max(3 * len(K[kid]), NOVEL_FRAC * n)
            if ev['support'] < M.MIN_CLASS: ev['reasons'].append('support_below_MIN_CLASS')
            if ev['novel_bp'] < need: ev['reasons'].append(f'novel_bp_below_{int(need)}')
            if mg and ev['margin'] < MARGIN_MIN: ev['reasons'].append('margin_below_2')
            if ev['novel_bp'] < NET_MIN * ev['lost_under_K']: ev['reasons'].append(f'novel_below_{NET_MIN}x_lost')
            cs = [x for x in c['contains'] if x]
            if len(cs) == 1:                                    # harmonic: one loop-1 class at a whole multiple of its length
                la = len(dict(A)[cs[0]]); r_ = len(K[kid]) / la
                if round(r_) >= 2 and abs(r_ - round(r_)) <= 0.05 * round(r_): ev['reasons'].append(f'harmonic_{round(r_)}x_{cs[0]}')
            if gain_min is not None and sup:
                import v49_fixes as V
                mo = V.prim_share(K[kid])[1]; samp = sup if len(sup) <= 100 else [sup[i] for i in np.linspace(0, len(sup) - 1, 100).astype(int)]
                g = [100 * ((1 - V._ed(q, K[kid]) / max(len(q), len(K[kid]))) - V._prim_id(q, mo))
                     for q in ((full[t[0]:t[1]] if t[3] == '+' else M.rc(full[t[0]:t[1]])) for t in samp)]
                ev['gain_pts'] = round(float(np.mean(g)), 1); scale = len(sup) / max(1, len(samp))
                ev['deviation_copies'] = int(round(scale * sum(1 for x in g if x > 0.01)))
                ev['deviation_bp'] = int(round(scale * sum(t[1] - t[0] for t, x in zip(samp, g) if x > 0.01)))
                devrec = SEED_DEVREC == '1' and ev['deviation_copies'] >= M.MIN_CLASS and ev['deviation_bp'] >= max(5 * len(K[kid]), 300)
                if SEED_DEVREC == '2':                              # the deviation-carrying copies must stand in tandem: runs of >= 3 consecutive copies
                    ss = sorted(sup, key=lambda t: t[0]); dv = [100 * ((1 - V._ed(q, K[kid]) / max(len(q), len(K[kid]))) - V._prim_id(q, mo)) > 0.01
                                                                for q in ((full[t[0]:t[1]] if t[3] == '+' else M.rc(full[t[0]:t[1]])) for t in ss)]
                    runs = []; cur = []
                    for t, d in zip(ss, dv):
                        if d and cur and t[0] - cur[-1][1] <= 2: cur.append(t)
                        else:
                            if len(cur) >= 3: runs.append(cur)
                            cur = [t] if d else []
                    if len(cur) >= 3: runs.append(cur)
                    ev['deviation_copies'] = sum(len(r) for r in runs); ev['deviation_bp'] = sum(t[1] - t[0] for r in runs for t in r)
                    devrec = ev['deviation_copies'] >= M.MIN_CLASS and ev['deviation_bp'] >= max(5 * len(K[kid]), 300)
                if ev['gain_pts'] < gain_min and not devrec: ev['reasons'].append(f'gain_over_motif_below_{int(gain_min)}')
            c['seq_final'] = K[kid]
        c.update(ev); c['decision'] = 'rejected' if ev['reasons'] else 'accepted'
        if c['decision'] == 'accepted': accepted.append(kid)
    if not accepted: decF, stF = dec1, None
    elif set(accepted) == set(K): decF, stF = dec2, st2
    else: decF, stF = sd_dec(M, fa, n, A + [(k, K[k]) for k in accepted], tmp, 'ACC')
    LF = tiles_of(decF); xf = explained(LF, n)
    libF = A + [(k, K[k]) for k in accepted]
    cnt = {k: collections.Counter(t[2] for t in T) for k, T in (('L1', L1), ('L2', L2), ('F', LF))}
    lib_rows = [[f'{nm}@library', 'library', len(s), cnt['L1'][nm], cnt['L2'][nm], cnt['F'][nm], s] for nm, s in A]
    for c in cands:
        lib_rows.append([f'{c["id"]}@candidate', 'kmer_spacing', c['length'], '', '', '', c['seq']])
        if 'seq_final' in c: lib_rows.append([f'{c["id"]}@{c["decision"]}', 'loop2_rebuilt', len(c['seq_final']), '', cnt['L2'][c['id']], cnt['F'][c['id']], c['seq_final']])
    cand_rows = [[c.get('id')] + [','.join(c[k]) if k in ('contains', 'reasons') else c.get(k, '') for k in CAND_COLS[1:]] for c in cands]
    return dict(library=libF, dec=decF, stats=stF, cand_rows=cand_rows, lib_rows=lib_rows, n_candidates=len(cands), accepted=accepted,
                explained_library=int(x1.sum()), explained_final=int(xf.sum()), spacing_hist=hist)
