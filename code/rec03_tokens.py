#!/usr/bin/env python
"""rec03_tokens.py (SatChain v5.0, 2026-11-26): token-level indices between loci (FCS, ASI, ROI, DSI, OSI) with repaired nulls, and
POS- / NEG- controls for every index.  Replaces mp02 + mp03 in the chain; both stay in the folder unchanged as the baseline.

Imported unchanged: mp02_token_indices (fcs, asi, align, run_local_coverage, order_stats, pair_indices, prep, revflip, subregions, CAP),
 mp03_token_nulls.shuffled (the CN / SN / PN draws).  Copied with one change: build_tokens (reads the feature table through rec_common,
 because mp_common builds its paths from the folder it sits in).  New: align_fast (the mp02 weighted LCS, one numpy row at a time; the same
 floating-point operations in the same order; used when locus B has >= 64 components; equality is tested on every pilot pair and in the tests).
What was wrong in v1 and what is done here
 1 q names   mp03 made q columns with str.replace('_P', '_q'): FCS_w_PN_P became FCS_w_qN_q and mp06 never found it. Here: <stat>_<null>_q.
 2 P floor   100 draws gave P >= 0.0099; BH over 9,128 pairs then needed P <= about 0.005, so ROI / DSI / OSI could not pass at all.
             Here: sequential draws. A pair stops when 10 null values reach the observed one (P resolved). Pairs whose P is still at the
             floor, not yet rejected by BH and still able to be rejected get the next round (99 -> 999 -> 9,999 draws = cap, P floor
             1e-4; cost rule: a pair whose alignment has more than 40,000 cells stops at 999 draws, P floor 0.001).  In the null draws
             the traceback of the alignment is made only while DSI / OSI still need draws (null_indices: the same values).
 3 screen    v1 tested only pairs with FCS_p >= 0.2 and (ROI_g >= 0.2 or ASI >= 0.1): the screen used the tested statistics, so the
             family of tests was selected on its own outcome.  Here a pair is tested when the null can say something, by quantities the
             null does not change: both loci >= 3 components (all indices); for the order indices also >= 2 shared labels and >= 2
             distinct labels in B (CN and SN permute B's components, so these counts are fixed under the null).  The v1 screen is kept
             as column screen_v1.  A null whose draws all equal the observed value is flagged null_degenerate (uninformative, not H0).
 4 controls  none existed.  Here: planted pairs sharing composition only / order / a block / spacing / orientation, and unrelated pairs.
Unit of replication = locus pair.  BH family = one index x null x scope (genome).
Outputs: TOKENS.pkl (+ md5 in TOKENS_md5.txt), MSSP_BETWEEN_TOKENS_v2_<scope>.tsv.gz, CONTROLS_RAW_tokens / CONTROLS_POWER_tokens, timing."""
import os, sys, time, argparse, itertools
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rec_common as C
import mp02_token_indices as T
import mp03_token_nulls as N3
from rec_common import ES

STATS = {'CN': ('ROI_g', 'ROI_l', 'ASI', 'DSI', 'OSI'), 'SN': ('ROI_g', 'ROI_l', 'ASI'), 'PN': ('FCS_w', 'FCS_p')}
NULL_NAME = {'CN': 'composition-preserving (B components permuted)', 'SN': 'spatially constrained (permuted inside blocks of 5)', 'PN': 'genome-pool label resampling'}
TESTS = [(s, m) for m in ('CN', 'SN', 'PN') for s in STATS[m]]
FAST_MIN_ROW = 64        # the numpy row costs about 20 microseconds whatever its length; below this row length (components of B) the mp02 loop is faster
BIG_CELLS, BIG_CAP = 40000, 999     # cost rule: a pair whose alignment has more than BIG_CELLS cells (e.g. 200 x 200 components) gets at most BIG_CAP null draws (P floor 0.001)


# ------------------------------------------------------------------------------------------------ tokens
def build_tokens():
    """mp02.build_tokens, with the feature table read through rec_common (same rows, same rule)"""
    f = C.load_features(usecols=['genome', 'locus_id', 'level', 'kind', 'start0', 'end', 'bp', 'label', 'sublabel', 'strand'])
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


def write_tokens(out):
    """token table of this run + its md5 (the chain driver refuses a token table whose md5 is not the one of this run)"""
    tok = build_tokens(); p = os.path.join(out, 'TOKENS.pkl'); pd.to_pickle(dict(tok=tok, source=dict(C.PATHS), version=C.VERSION), p)
    rows = [dict(locus_id=l, n_components=len(t), labels=';'.join(x[0] for x in t[:2000])) for l, t in sorted(tok.items())]
    C.write_tsv(pd.DataFrame(rows), os.path.join(out, 'TOKENS_per_locus.tsv.gz'))
    m = C.md5(p); open(os.path.join(out, 'TOKENS_md5.txt'), 'w').write(f'{m}  TOKENS.pkl\n')
    return tok, m


# ------------------------------------------------------------------------------------------------ fast exact alignment
def align_fast(PA, PB):
    """mp02.align with each DP row computed in numpy. dp[i][j] = max(dp[i-1][j], dp[i][j-1], dp[i-1][j-1] + wA + wB if labels match): the
    row is the running maximum of max(dp[i-1][j], match term), which is the same recurrence. Returns what mp02.align returns."""
    la, lb = PA['labs'], PB['labs']; n, m = len(la), len(lb)
    if m < FAST_MIN_ROW: return T.align(PA, PB)
    code = {}
    ia = np.fromiter((code.setdefault(x, len(code)) for x in la), dtype=np.int64, count=n)
    ib = np.fromiter((code.setdefault(x, len(code)) for x in lb), dtype=np.int64, count=m)
    wa, wb = PA['w'], PB['w']
    dp = np.zeros((n + 1, m + 1)); rp = np.zeros(m + 1)
    best_run = 0.0; best_end = (0, 0)
    for i in range(1, n + 1):
        match = ib == ia[i - 1]
        if not match.any():
            dp[i, 1:] = dp[i - 1, 1:]; rp = np.zeros(m + 1); continue      # running maximum of a non-decreasing row = the row
        sc = wa[i - 1] + wb
        prev = dp[i - 1]
        cand = np.where(match, np.maximum(prev[:-1] + sc, prev[1:]), prev[1:])
        dp[i, 1:] = np.maximum.accumulate(cand)
        r = np.where(match, rp[:-1] + sc, 0.0)
        j = int(r.argmax())
        if r[j] > best_run: best_run = float(r[j]); best_end = (i, j + 1)
        rp = np.concatenate(([0.0], r))
    D = dp.tolist(); i, j = n, m; pairs = []
    while i > 0 and j > 0:
        if la[i - 1] == lb[j - 1] and abs(D[i][j] - (D[i - 1][j - 1] + wa[i - 1] + wb[j - 1])) < 1e-9:
            pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif D[i - 1][j] >= D[i][j - 1]: i -= 1
        else: j -= 1
    pairs.reverse()
    return D[n][m], best_run, best_end, pairs


def align_score(PA, PB):
    """the two numbers of mp02.align that the order indices need (weighted LCS score, heaviest contiguous run), without the DP matrix
    and without the traceback: two rows are kept. The same recurrence and the same additions as align_fast, hence the same floats."""
    la, lb = PA['labs'], PB['labs']; n, m = len(la), len(lb)
    if m < FAST_MIN_ROW:
        r = T.align(PA, PB); return r[0], r[1]
    code = {}
    ia = np.fromiter((code.setdefault(x, len(code)) for x in la), dtype=np.int64, count=n)
    ib = np.fromiter((code.setdefault(x, len(code)) for x in lb), dtype=np.int64, count=m)
    wa, wb = PA['w'], PB['w']
    prev = np.zeros(m + 1); rp = np.zeros(m + 1); best_run = 0.0; zero = np.zeros(m + 1)
    for i in range(n):
        match = ib == ia[i]
        if not match.any(): rp = zero; continue
        sc = wa[i] + wb
        cur = np.empty(m + 1); cur[0] = 0.0
        np.maximum.accumulate(np.where(match, np.maximum(prev[:-1] + sc, prev[1:]), prev[1:]), out=cur[1:])
        r = np.where(match, rp[:-1] + sc, 0.0)
        mx = float(r.max())
        if mx > best_run: best_run = mx
        rp = np.concatenate(([0.0], r)); prev = cur
    return float(prev[m]), best_run


def null_indices(PA, PB, need_pairs=True):
    """the order indices of one null draw: ROI_g, ROI_l, ASI always; DSI and OSI (which need the aligned pairs, i.e. the traceback) only
    when asked. Orientation of B chosen as in mp02.pair_indices (the one with the larger ROI_g; the first on a tie). The values equal
    those of pair_indices (tests/test_rec_v50.py T09)."""
    best = None
    for flip in (False, True):
        Q = T.revflip(PB) if flip else PB
        tot, brun = align_score(PA, Q); rg = tot / (PA['w'].sum() + Q['w'].sum())
        if best is None or rg > best[0]: best = (rg, brun, Q)
    rg, brun, Q = best
    out = dict(ROI_g=rg, ROI_l=brun / (PA['w'].sum() + Q['w'].sum()), ASI=T.asi(PA, Q), DSI=None, OSI=None)
    if need_pairs:
        out['DSI'], out['OSI'] = T.order_stats(PA, Q, align_fast(PA, Q)[3])
    return out


def pair_indices(PA, PB, align=align_fast):
    """mp02.pair_indices (copied) with the alignment function as a parameter; align=T.align gives the baseline path"""
    if len(PA['labs']) == 0 or len(PB['labs']) == 0: return None
    fw, fp = T.fcs(PA, PB)
    best = None
    for flip in (False, True):
        Q = T.revflip(PB) if flip else PB
        tot, brun, bend, pairs = align(PA, Q)
        rg = tot / (PA['w'].sum() + Q['w'].sum())
        if best is None or rg > best[0]: best = (rg, tot, brun, bend, pairs, flip, Q)
    rg, tot, brun, bend, pairs, flip, Q = best
    a_g = sum(PA['w'][p[0]] for p in pairs) / PA['w'].sum(); b_g = sum(Q['w'][p[1]] for p in pairs) / Q['w'].sum()
    aw, bw = T.run_local_coverage(PA, Q, bend, brun)
    rl = brun / (PA['w'].sum() + Q['w'].sum())
    dsi, osi = T.order_stats(PA, Q, pairs)
    return dict(FCS_w=fw, FCS_p=fp, ASI=T.asi(PA, Q), ROI_g=rg, covA_g=a_g, covB_g=b_g, ROI_l=rl, covA_l=aw / PA['w'].sum(), covB_l=bw / Q['w'].sum(),
                DSI=dsi, OSI=osi, n_aligned=len(pairs), B_flipped=int(flip), nA=len(PA['labs']), nB=len(PB['labs']))


def applicability(PA, PB):
    """(order indices testable, composition index testable, reason). Uses only quantities the nulls keep fixed."""
    nA, nB = len(PA['labs']), len(PB['labs'])
    if nA < 3 or nB < 3: return False, False, 'fewer than 3 components in a locus'
    shared = len(set(PA['labs']) & set(PB['labs']))
    if shared < 2: return False, True, 'fewer than 2 shared labels: order indices not defined'
    if len(set(PB['labs'])) < 2: return False, True, 'B has one label: permutation null degenerate'
    return True, True, ''


# ------------------------------------------------------------------------------------------------ sequential nulls of one pair
def new_state(obs, order_ok, comp_ok):
    st = {'_draws': {}}
    for s, m in TESTS:
        if (m == 'PN' and not comp_ok) or (m != 'PN' and not order_ok): continue
        o = obs[s]
        if o is None or (isinstance(o, float) and np.isnan(o)): continue
        st[f'{s}_{m}'] = [float(o), 0, 0, 0.0, 0.0, 0]          # obs, h, n, sum, sum of squares, n equal to obs
    return st


def advance(PA, PB, st, key, r_index, cap, pool, need=None, modes=('CN', 'SN', 'PN')):
    """one round of null draws for one pair. A null model (mode) draws until every statistic that needs draws (need = None: all) has
    H_STOP null values >= observed, or the mode has `cap` draws. All statistics of the mode count every draw in which they are defined
    (a draw in which DSI / OSI is not defined is left out for that index, as in mp03: the P is conditional on the index being defined).
    The random numbers of a round depend only on (pair, mode, round): not on the worker, the job order or other pairs."""
    for mode in modes:
        names = [f'{s}_{mode}' for s in STATS[mode] if f'{s}_{mode}' in st]
        want = [k for k in names if need is None or k in need]
        nd = st['_draws'].get(mode, 0)
        if not want or nd >= cap: continue
        rng = C.rng_for(*key, mode, r_index)
        tb = [k for k in want if k[:3] in ('DSI', 'OSI')]          # the indices that need the traceback; it is skipped once they are resolved
        while nd < cap and any(st[k][1] < C.H_STOP for k in want):
            Q = N3.shuffled(PB, rng, mode, pool)
            if mode == 'PN':
                fw, fp = T.fcs(PA, Q); r = dict(FCS_w=fw, FCS_p=fp)
            else:
                r = null_indices(PA, Q, need_pairs=any(st[k][1] < C.H_STOP for k in tb))
            nd += 1
            for k in names:
                v = r[k[:-3]]
                if v is None or (isinstance(v, float) and np.isnan(v)): continue
                s = st[k]; s[2] += 1; s[3] += v; s[4] += v * v
                if v >= s[0] - 1e-12: s[1] += 1
                if abs(v - s[0]) < 1e-12: s[5] += 1
        st['_draws'][mode] = nd
    return st


def state_row(st):
    out = {}
    for k, val in st.items():
        if k.startswith('_'): continue
        o, h, n, sm, sq, ne = val
        if n == 0: continue
        mean = sm / n; sd = max(0.0, sq / n - mean * mean) ** 0.5
        out[k + '_null_mean'] = mean; out[k + '_null_sd'] = sd; out[k + '_excess'] = o - mean
        out[k + '_P'] = (1 + h) / (1 + n); out[k + '_n_draws'] = n; out[k + '_null_degenerate'] = bool(ne == n)
    return out


_G = {}


def _init(prepd, pools):
    _G['P'] = prepd; _G['pools'] = pools


def _advance_job(job):
    a, b, sp, st, ri, cap, need = job
    return a, b, advance(_G['P'][a], _G['P'][b], st, (a, b), ri, cap, _G['pools'][sp], need)


def pair_round_key(ri, a, b):
    """checkpoint unit of the token nulls: one pair in one round of draws (its state after that round)"""
    return f'r{ri}|{a}|{b}'


def run_adaptive(states, prepd, pools, scope_of, workers=1, rounds=C.ROUNDS, log=print, cp=None):
    """states: {(a, b): state}. Round r: draw to rounds[r] for the pairs that still need draws; between rounds BH per family decides who continues.
    With a checkpoint cp, the state of a pair is saved as soon as its round is done (parent process); a resumed run takes the saved states
    of every round, so it resumes INSIDE the round where it stopped. The draws of a pair in a round depend only on (pair, null, round)
    and on its state after the previous round, so the order of work does not change any value."""
    if cp is None:
        import rec01_profile as _P1
        cp = _P1._NoCheckpoint()
    t0 = time.time(); todo = {k: None for k in states}
    cells = {k: len(prepd[k[0]]['labs']) * len(prepd[k[1]]['labs']) for k in states}
    own_cap = {k: (rounds[-1] if cells[k] <= BIG_CELLS else min(rounds[-1], BIG_CAP)) for k in states}         # stated cap per pair (cost rule)
    for ri, cap in enumerate(rounds):
        jobs = [(a, b, scope_of[(a, b)], states[(a, b)], ri, min(cap, own_cap[(a, b)]), need) for (a, b), need in todo.items()]
        jobs.sort(key=lambda j: -cells[(j[0], j[1])])
        log(f'token nulls round {ri + 1}: {len(jobs)} pairs to {cap} draws ({sum(cells[(j[0], j[1])] > BIG_CELLS for j in jobs)} of them above {BIG_CELLS} DP cells: cap {BIG_CAP}) ...')
        saved = [j for j in jobs if cp.done(pair_round_key(ri, j[0], j[1]))]
        for j in saved: states[(j[0], j[1])] = cp.get(pair_round_key(ri, j[0], j[1]))
        jobs = [j for j in jobs if not cp.done(pair_round_key(ri, j[0], j[1]))]
        if saved: log(f'checkpoint: round {ri + 1}: {len(saved)} pairs already saved, {len(jobs)} to draw')
        if workers <= 1 or len(jobs) <= 1:
            if jobs: _init(prepd, pools)
            for j in jobs:
                a, b, st = _advance_job(j); st = C.cp_value(st); cp.save(pair_round_key(ri, a, b), st); states[(a, b)] = st
        else:
            from multiprocessing import Pool
            with Pool(workers, initializer=_init, initargs=(prepd, pools)) as pool:
                for a, b, st in pool.imap_unordered(_advance_job, jobs, chunksize=1):
                    st = C.cp_value(st); cp.save(pair_round_key(ri, a, b), st); states[(a, b)] = st
        log(f'token nulls round {ri + 1} done, {time.time() - t0:.0f}s')
        if ri + 1 == len(rounds): break
        # who continues: per family (scope x statistic): not rejected, not resolved, below its cap, and able to be rejected at its cap
        more = {}
        fam = {}
        for key, st in states.items():
            for k, s in st.items():
                if not k.startswith('_'): fam.setdefault((scope_of[key], k), []).append((key, s))
        for (sc, k), lst in fam.items():
            P = [(1 + s[1]) / (1 + s[2]) if s[2] else np.nan for _, s in lst]
            caps = np.array([own_cap[key] for key, _ in lst])
            nm = C.needs_more(P, [s[1] >= C.H_STOP for _, s in lst], [states[key]['_draws'].get(k[-2:], 0) for key, _ in lst], np.minimum(caps, rounds[ri + 1]), final_floor=1.0 / (1 + caps))
            for (key, _), f in zip(lst, nm):
                if f: more.setdefault(key, set()).add(k)
        todo = dict(sorted(more.items()))
        if not todo: break
    return states


def finish_table(O, by='scope'):
    """BH q per family with the right names; evidence columns are added by rec05"""
    for s, m in TESTS:
        pc = f'{s}_{m}_P'
        if pc in O.columns: O[C.qname(pc)] = C.bh_by(O, pc, by)
    return O


def genome_pools(tok, loci):
    pools = {}
    for sp in sorted(set(loci.species)):
        cnt = {}
        for l in loci.index[loci.species == sp]:
            for t in tok.get(l, []): cnt[t[0]] = cnt.get(t[0], 0) + 1
        labs = list(cnt); p = np.array([cnt[x] for x in labs], float); pools[sp] = (labs, p / p.sum())
    return pools


def between(tok, loci, ids, workers=1, rounds=C.ROUNDS, check_fast=True, log=print, cp=None):
    """all pairs of the given loci inside each genome"""
    t0 = time.time(); prepd = {l: T.prep(tok[l][:T.CAP]) for l in ids if l in tok}
    pools = genome_pools(tok, loci)
    rows = []; states = {}; scope_of = {}; mism = 0; tfast = tbase = 0.0
    for sp in sorted(set(loci.loc[ids, 'species'])):
        sid = [l for l in ids if loci.loc[l, 'species'] == sp and l in prepd]
        for a, b in itertools.combinations(sid, 2):
            t = time.perf_counter(); obs = pair_indices(prepd[a], prepd[b]); tfast += time.perf_counter() - t
            if obs is None: continue
            if check_fast:
                t = time.perf_counter(); ref = T.pair_indices(prepd[a], prepd[b]); tbase += time.perf_counter() - t
                mism += any(not (ref[k] == obs[k] or (isinstance(ref[k], float) and np.isnan(ref[k]) and np.isnan(obs[k]))) for k in ref)
            o_ok, c_ok, why = applicability(prepd[a], prepd[b])
            r = dict(A=a, B=b, scope=sp, class_A=loci.loc[a, 'arch_class'], class_B=loci.loc[b, 'arch_class'], **obs)
            r['screen_v1'] = bool(obs['nA'] >= 3 and obs['nB'] >= 3 and obs['FCS_p'] >= 0.2 and (obs['ROI_g'] >= 0.2 or obs['ASI'] >= 0.1))
            r['order_indices_tested'] = o_ok; r['composition_index_tested'] = c_ok; r['not_tested_reason'] = why
            rows.append(r)
            if o_ok or c_ok: states[(a, b)] = new_state(obs, o_ok, c_ok); scope_of[(a, b)] = sp
    log(f'observed token indices: {len(rows)} pairs, {len(states)} with a test; numpy path {tfast:.1f}s, mp02 path {tbase:.1f}s, pairs that differ {mism}')
    t1 = time.time(); states = run_adaptive(states, prepd, pools, scope_of, workers=workers, rounds=rounds, log=log, cp=cp)
    O = pd.DataFrame(rows)
    N = pd.DataFrame([dict(A=a, B=b, **state_row(st)) for (a, b), st in states.items()])
    O = finish_table(O.merge(N, on=['A', 'B'], how='left') if len(N) else O)
    timing = dict(pairs=len(rows), pairs_tested=len(states), seconds_observed_fast=round(tfast, 2), seconds_observed_mp02=round(tbase, 2), fast_vs_mp02_mismatch=int(mism),
                  seconds_nulls=round(time.time() - t1, 1), draws_total=int(sum(sum(st['_draws'].values()) for st in states.values())), seconds_total=round(time.time() - t0, 1))
    return O, timing


# ------------------------------------------------------------------------------------------------ planted pairs (controls)
CTRL = {  # truth per index: FCS_w ROI_g ROI_l ASI DSI OSI      ('.' = not defined, not scored)
    'NEG-unrelated-pair':              dict(FCS_w='-', ROI_g='-', ROI_l='-', ASI='-', DSI='-', OSI='-'),
    'POS-composition-only':            dict(FCS_w='+', ROI_g='-', ROI_l='-', ASI='-', DSI='-', OSI='-'),
    'POS-order-same-spacing':          dict(FCS_w='+', ROI_g='+', ROI_l='+', ASI='+', DSI='+', OSI='+'),
    'POS-order-new-spacing-and-strand': dict(FCS_w='.', ROI_g='+', ROI_l='+', ASI='+', DSI='.', OSI='-'),
    'POS-shared-block':                dict(FCS_w='.', ROI_g='.', ROI_l='+', ASI='+', DSI='.', OSI='.'),
}


def _tok_list(labels, strands, bps):
    out = []; pos = 0
    for l, s, w in zip(labels, strands, bps):
        if out and out[-1][0] == l and out[-1][1] == s: out[-1][2] += int(w); out[-1][4] = pos + int(w); out[-1][5] += 1
        else: out.append([l, int(s), int(w), pos, pos + int(w), 1])
        pos += int(w)
    return out


def _random_locus(n, pool, rng, vocab=4):
    labs = list(rng.choice(pool[0], size=min(vocab, len(pool[0])), replace=False, p=pool[1]))
    seq = [labs[int(rng.integers(0, len(labs)))]]
    while len(seq) < n:
        x = labs[int(rng.integers(0, len(labs)))]
        if x != seq[-1]: seq.append(x)
    return seq, list(rng.choice([1, -1], size=n, p=[0.7, 0.3])), list(np.exp(rng.normal(6.5, 1.0, size=n)).astype(int) + 20)


def planted_pair(kind, n, noise, pool, rng):
    la, sa, wa = _random_locus(n, pool, rng)
    if kind == 'NEG-unrelated-pair':
        lb, sb, wb = _random_locus(n, pool, rng)
    elif kind == 'POS-composition-only':
        o = rng.permutation(n); lb = [la[i] for i in o]; sb = [sa[i] for i in o]; wb = [wa[i] for i in o]
    else:
        lb, sb, wb = list(la), list(sa), list(wa)
        for i in range(n):                                   # noise: a share of B's components replaced by pool labels
            if rng.random() < noise: lb[i] = str(rng.choice(pool[0], p=pool[1]))
        if kind == 'POS-order-new-spacing-and-strand':
            wb = list(np.exp(rng.normal(6.5, 1.0, size=n)).astype(int) + 20); sb = list(rng.choice([1, -1], size=n))
        if kind == 'POS-shared-block':
            k = max(3, int(round(0.4 * n))); s0 = int(rng.integers(0, n - k + 1))
            ub, us, uw = _random_locus(n, pool, rng); p0 = int(rng.integers(0, n - k + 1))
            ub[p0:p0 + k] = lb[s0:s0 + k]; us[p0:p0 + k] = sb[s0:s0 + k]; uw[p0:p0 + k] = wb[s0:s0 + k]; lb, sb, wb = ub, us, uw
    return T.prep(_tok_list(la, sa, wa)), T.prep(_tok_list(lb, sb, wb))


def _ctl_job(job):
    kind, n, noise, rep, cap = job
    pool = _G['pools']['ctl']; key = ('tokctl', kind, n, noise, rep); rng = C.rng_for(*key)
    PA, PB = planted_pair(kind, n, noise, pool, rng)
    obs = pair_indices(PA, PB); o_ok, c_ok, why = applicability(PA, PB)
    st = new_state(obs, o_ok, c_ok) if (o_ok or c_ok) else {}
    for ri, c in enumerate(C.ROUNDS):                         # a control has no BH family: every unresolved P is refined up to the cap
        if not st or c > cap: break
        need = None if ri == 0 else {k for k, s in st.items() if not k.startswith('_') and s[1] < C.H_STOP and k in CTRL_TEST.values()}
        if ri and not need: break
        st = advance(PA, PB, st, key, ri, c, pool, need, modes=('CN', 'PN'))       # the controls score the CN and PN tests (CTRL_TEST); SN is not drawn
    r = dict(control=kind, n_components=n, noise=noise, rep=rep, order_indices_tested=o_ok, composition_index_tested=c_ok, **{k: obs[k] for k in ('FCS_w', 'FCS_p', 'ROI_g', 'ROI_l', 'ASI', 'DSI', 'OSI', 'nA', 'nB')})
    r.update(state_row(st)); return r


def ctl_key(job): return '|'.join(map(str, job))          # (kind, n, noise, rep, cap): the planted pair and its cap


def _ctl_keyed(job): return ctl_key(job), _ctl_job(job)


def controls(pool, n_cell=16, cap=999, workers=1, sizes=(6, 12, 30), log=print, cp=None):
    """planted pairs; with a checkpoint cp each finished pair is saved at once (parent process) and saved pairs are not drawn again"""
    if cp is None:
        import rec01_profile as _P1
        cp = _P1._NoCheckpoint()
    alljobs = [(kind, n, noise, rep, cap) for kind in CTRL for n in sizes for noise in ((0.0,) if kind in ('NEG-unrelated-pair', 'POS-composition-only') else (0.0, 0.3)) for rep in range(n_cell)]
    jobs = [j for j in alljobs if not cp.done(ctl_key(j))]
    if len(jobs) < len(alljobs): log(f'checkpoint: {len(alljobs) - len(jobs)} of {len(alljobs)} planted pairs already saved, {len(jobs)} to draw')
    t0 = time.time()
    if workers <= 1 or len(jobs) <= 1:
        if jobs: _init({}, {'ctl': pool})
        for j in jobs: cp.save(ctl_key(j), C.cp_value(_ctl_job(j)))
    else:
        from multiprocessing import Pool
        with Pool(workers, initializer=_init, initargs=({}, {'ctl': pool})) as p:
            for k, r in p.imap_unordered(_ctl_keyed, jobs, chunksize=4): cp.save(k, C.cp_value(r))
    rows = [cp.get(ctl_key(j)) for j in alljobs]
    log(f'token controls: {len(rows)} planted pairs, {time.time() - t0:.0f}s')
    return pd.DataFrame(rows).sort_values(['control', 'n_components', 'noise', 'rep']).reset_index(drop=True)


CTRL_TEST = {'FCS_w': 'FCS_w_PN', 'ROI_g': 'ROI_g_CN', 'ROI_l': 'ROI_l_CN', 'ASI': 'ASI_CN', 'DSI': 'DSI_CN', 'OSI': 'OSI_CN'}


def control_power(D, p_thr):
    """power / false-positive rate per cell and index at the per-test P threshold the run applied (p_thr: {test: P}; default 0.05).
    A control whose index could not be tested counts as not called (it is in the denominator)."""
    rows = []
    for (kind, n, noise), g in D.groupby(['control', 'n_components', 'noise']):
        for ix, test in CTRL_TEST.items():
            t = CTRL[kind][ix]; thr = min(C.ALPHA, p_thr.get(test, C.ALPHA))
            pc = g[test + '_P'] if test + '_P' in g else pd.Series(np.nan, index=g.index)
            ex = g[test + '_excess'] if test + '_excess' in g else pd.Series(np.nan, index=g.index)
            called = (pc <= thr) & (ex > 0)
            rows.append(dict(control=kind, n_components=n, noise=noise, index=ix, test=test, truth={'+': 'POS', '-': 'NEG', '.': 'not defined'}[t], n=len(g), n_testable=int(pc.notna().sum()),
                             p_threshold=thr, called=int(called.sum()), rate=round(float(called.mean()), 3), rate_at_0p05=round(float(((pc <= 0.05) & (ex > 0)).mean()), 3),
                             reading={'+': 'sensitivity (power)', '-': 'false-positive rate', '.': 'characterisation only'}[t]))
    return pd.DataFrame(rows)


def control_validation(PW):
    rows = []
    for ix, test in CTRL_TEST.items():
        d = PW[PW['index'] == ix]; pos = d[d.truth == 'POS']; neg = d[d.truth == 'NEG']
        mv = ES.method_validation(pos.called.sum(), int(pos.n.sum()), neg.called.sum(), int(neg.n.sum()))
        w = pos.assign(r=pos.called / pos.n).sort_values('r').head(1)
        rows.append(dict(index=ix, test=test, null=NULL_NAME[test[-2:]], pos_n=int(pos.n.sum()), pos_called=int(pos.called.sum()), neg_n=int(neg.n.sum()), neg_called=int(neg.called.sum()),
                         sensitivity=round(pos.called.sum() / max(1, pos.n.sum()), 3), false_positive_rate=round(neg.called.sum() / max(1, neg.n.sum()), 3),
                         weakest_pos_cell='' if not len(w) else f'{w.control.iloc[0]} n={w.n_components.iloc[0]} noise={w.noise.iloc[0]}: {w.r.iloc[0]:.2f}', method_validation=mv))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--loci', help='TSV with a locus_id column (default: all loci)'); ap.add_argument('--out', default=C.OUT)
    ap.add_argument('--workers', type=int, default=1); ap.add_argument('--n-cell', type=int, default=8); ap.add_argument('--tag', default='')
    ap.add_argument('--controls-only', action='store_true', help='keep the token tables of this folder (their md5 is checked) and redo only the planted pairs')
    import checkpoint as CK
    CK.add_args(ap)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    loci = C.load_loci().set_index('locus_id')
    code = C.code_md5('rec03_tokens', 'mp02_token_indices', 'mp03_token_nulls')
    if a.controls_only:
        import glob
        tok = pd.read_pickle(os.path.join(a.out, 'TOKENS.pkl'))['tok']; m = C.md5(os.path.join(a.out, 'TOKENS.pkl'))
        O = pd.concat([pd.read_csv(f, sep='\t') for f in sorted(glob.glob(os.path.join(a.out, f'MSSP_BETWEEN_TOKENS_v2{a.tag}_*.tsv.gz')))], ignore_index=True)
        if set(O.tokens_md5) != {m}: raise SystemExit('the token tables of this folder were not made from its TOKENS.pkl')
        timing = None
    else:
        tok, m = write_tokens(a.out); print('token table md5', m, flush=True)
        ids = list(pd.read_csv(a.loci, sep='\t').locus_id) if a.loci else list(loci.index)
        # progressive saving (2026-11-27): unit = pair x round of null draws; BH and the table after loading. The token table is rebuilt
        # every time (never reused); its md5 is in the fingerprint, so a changed token table never resumes from old draws
        cpn = CK.Checkpoint(a.out, f'rec03_token_nulls{a.tag}', fresh=a.fresh or None,
                            params=dict(settings=C.settings_fingerprint(), code=code, tokens_md5=m, inputs=C.input_fingerprint(fasta=False), loci=sorted(ids)))
        O, timing = between(tok, loci, ids, workers=a.workers, cp=cpn); cpn.finish()
        timing.update(units_saved=len(cpn), units_new_in_this_call=cpn.new)
        O['tokens_md5'] = m; O['rec_version'] = C.VERSION
        for sp, d in O.groupby('scope'): C.write_tsv(d, os.path.join(a.out, f'MSSP_BETWEEN_TOKENS_v2{a.tag}_{sp}_{C.DATE}.tsv.gz'))
    # the P a planted pair needs to be rejected by BH if it joined a family of this run: the strictest family (scope) of each test
    p_thr = {f'{s}_{mo}': min(C.p_threshold_new_test(d[f'{s}_{mo}_P']) for _, d in O.groupby('scope')) for s, mo in TESTS if f'{s}_{mo}_P' in O}
    need = min([p_thr[t] for t in CTRL_TEST.values() if t in p_thr] + [C.ALPHA])
    cap = next((c for c in C.ROUNDS if 1.0 / (1 + c) <= need), C.ROUNDS[-1])
    print(f'control thresholds {p_thr}; smallest {need:.2g} -> planted pairs drawn up to {cap}', flush=True)
    pools = genome_pools(tok, loci); big = max(pools, key=lambda k: len(pools[k][0]))
    cpc = CK.Checkpoint(a.out, 'rec03_token_controls', fresh=a.fresh or None,
                        params=dict(settings=C.settings_fingerprint(), code=code, n_cell=a.n_cell, cap=cap, pool=[list(pools[big][0]), [float(x) for x in pools[big][1]]]))
    D = controls(pools[big], n_cell=a.n_cell, cap=cap, workers=a.workers, cp=cpc); cpc.finish(); C.write_tsv(D, os.path.join(a.out, f'CONTROLS_RAW_tokens_{C.DATE}.tsv'))
    PW = control_power(D, p_thr); C.write_tsv(PW, os.path.join(a.out, f'CONTROLS_POWER_tokens_{C.DATE}.tsv'))
    V = control_validation(PW); C.write_tsv(V, os.path.join(a.out, f'METHOD_VALIDATION_tokens_{C.DATE}.tsv'))
    if timing is not None: C.write_tsv(pd.DataFrame([dict(timing, p_thresholds=str(p_thr))]), os.path.join(a.out, f'TIMING_tokens{a.tag}_{C.DATE}.tsv'))
    print(V.to_string()); print(timing)


if __name__ == '__main__':
    main()
