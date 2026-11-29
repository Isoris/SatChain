#!/usr/bin/env python
"""rec04_sequence.py (SatChain v5.0, 2026-11-26): sequence-level indices between loci (SSI, BSI), the mp04 measures with the per-pair
recomputation removed, sequential null draws, a before / after benchmark and POS- / NEG- controls.  mp04 stays unchanged as the baseline.

Imported unchanged from mp04_sequence_indices: stage1 (SSI on 1/16-sampled 16-mers; candidate pairs), sampled_kmers, pair_blocks,
 bsi_from_blocks, and _pair itself for the 'before' timing.  The measures are the same functions on the same inputs; what changes is WHEN
 the work is done (spec section 6):
   v1, per PAIR   : fetch both sequences, sample the k-mers of both, and for each of 30 null draws regenerate an order-2 Markov copy of the
                    shorter locus (a Python loop over every base) and sample its k-mers.  A locus in 24 candidate pairs was Markov-copied
                    720 times.  Pairs with observed BSI = 0 (about half of the candidates) also got their 30 draws, although their P is 1.
   v2, per LOCUS  : the sampled k-mers of a locus are computed once.  Null copy number d of a locus is generated once (seed = locus name
                    and d) and compared with every partner that still needs draws.  A pair with BSI = 0 gets P = 1 without a draw (the
                    same value: every null BSI is >= 0).  A pair stops when 10 null values reach the observed one; the round cap is 99
                    draws (P floor 0.01, was 0.032), more only for pairs that BH has not rejected and whose P is unresolved (rec_common).
 The null is the one of v1 (the shorter locus of the pair replaced by an order-2 Markov copy of itself).  Sharing null copies of a locus
 between its pairs makes the P of those pairs dependent (each P stays valid); written in the table (null_copies = 'shared per locus').
 The question this null answers: 'do A and B share >= 300-bp chains of 16-mers beyond what the <= 3-mer composition of the shorter locus
 produces?'  Tandem arrays of one family in both loci answer yes: BSI between loci is a measure of shared sequence, tandem included.
Outputs: MSSP_BETWEEN_SEQ_v2_<G>.tsv.gz, BENCHMARK_mp04_before_after.tsv (+ per-phase timing), AGREEMENT_mp04_v1_v2.tsv,
 CONTROLS_RAW_seq / CONTROLS_POWER_seq / METHOD_VALIDATION_seq."""
import os, sys, time, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rec_common as C
import mp04_sequence_indices as M4
import mp05_profile_calls_controls as C5
from rec_common import R1, ES

M4.FA = C.FA               # mp04.stage1 opens the FASTA named in ITS module table: point it at the genomes of this run (the file is not edited)
CAND = M4.CAND
OBS_COLS = ('BSI', 'covA', 'covB', 'n_blocks', 'n_occ_A', 'n_occ_B', 'block_identity', 'order_conservation', 'orientation_direct_share', 'SSI_blk')


# ------------------------------------------------------------------------------------------------ per-sequence preparation (cached)
def prep_seq(codes):
    """everything mp04.pair_blocks derives from ONE sequence: 1/4-sampled 16-mers sorted by code (stable), unique codes with first index
    and count, and the callable bp.  Computed once per sequence instead of once per pair and null draw."""
    c, p, s = M4.sampled_kmers(codes, 4)
    o = np.argsort(c, kind='stable'); c, p, s = c[o], p[o], s[o]
    u, i, n = np.unique(c, return_index=True, return_counts=True)
    k = n <= R1.MAXOCC
    return dict(p=p, s=s, u=u[k], i=i[k], n=n[k], callable=int((codes < 4).sum()), length=len(codes))


def pair_blocks_prepared(A, B):
    """mp04.pair_blocks from two prepared sequences: the same anchors in the same order, hence the same blocks"""
    if len(A['u']) == 0 or len(B['u']) == 0: return []
    common, ia, ib = np.intersect1d(A['u'], B['u'], assume_unique=True, return_indices=True)
    if len(common) == 0: return []
    sa, ca = A['i'][ia], A['n'][ia]; sb, cb = B['i'][ib], B['n'][ib]
    tot = ca * cb
    if tot.sum() > 4_000_000:
        keep = np.cumsum(tot) <= 4_000_000
        sa, ca, sb, cb, tot = sa[keep], ca[keep], sb[keep], cb[keep], tot[keep]
    rep = np.repeat(np.arange(len(tot)), tot)
    off = np.arange(tot.sum()) - np.repeat(np.cumsum(tot) - tot, tot)
    a_idx = sa[rep] + off // cb[rep]; b_idx = sb[rep] + off % cb[rep]
    I = A['p'][a_idx]; J = B['p'][b_idx]; O = A['s'][a_idx] == B['s'][b_idx]
    return R1.chain_blocks(I, J, O)


def observed(A, B):
    return M4.bsi_from_blocks(pair_blocks_prepared(A, B), A['callable'], B['callable'])


def null_copy(codes, name, d):
    """null copy number d of a sequence: the same copy whatever pair, worker or run asks for it"""
    return prep_seq(C.markov_null(codes, C.rng_for(name, 'bsi-null', d)))


# ------------------------------------------------------------------------------------------------ sequential nulls, grouped by the null locus
def pair_round_key(ri, a, b):
    """checkpoint unit of rec04: one pair in one round of null draws (its exceedance counters after that round)"""
    return f'r{ri}|{a}|{b}'


def _cp_save(cp, ri, a, b, r):
    cp.save(pair_round_key(ri, a, b), C.cp_value(dict(bsi=[r['_bsi'].h, r['_bsi'].n, list(r['_bsi'].nulls)], ssi=[r['_ssi'].h, r['_ssi'].n, list(r['_ssi'].nulls)])))


def _cp_load(cp, ri, a, b, r):
    v = cp.get(pair_round_key(ri, a, b))
    for nm in ('bsi', 'ssi'):
        s = r['_' + nm]; s.h, s.n, s.nulls = v[nm][0], v[nm][1], list(v[nm][2])


def run_pairs(pairs, get_codes, rounds=C.ROUNDS, family=None, timing=None, log=print, cp=None):
    """pairs: list of (A, B) names. get_codes(name) -> codes. family: {pair: BH family} (None = one family).
    Returns DataFrame with the mp04 columns + P, draws; timing dict is filled with seconds per phase.
    Progressive saving (2026-11-27): with a checkpoint cp, a pair is saved as soon as its round is done (resolved or at the cap). A resumed
    run restores the saved pairs of each round and draws only for the others; null copy d of a locus is regenerated from its own seed
    (locus name, d), so the per-locus cache is rebuilt and every pair gets exactly the null values it would have had."""
    if cp is None:
        import rec01_profile as _P1
        cp = _P1._NoCheckpoint()
    T = timing if timing is not None else {}
    for k in ('fetch_encode', 'kmer_prepare', 'observed_blocks', 'null_markov_generation', 'null_kmer_prepare', 'null_blocks'): T.setdefault(k, 0.0)
    T.setdefault('n_null_copies', 0); T.setdefault('n_pair_draws', 0); T.setdefault('n_unique_sequences', 0)
    names = sorted({x for p in pairs for x in p}); prep = {}; codes = {}
    for nm in names:
        t = time.perf_counter(); c = get_codes(nm); T['fetch_encode'] += time.perf_counter() - t
        t = time.perf_counter(); prep[nm] = prep_seq(c); T['kmer_prepare'] += time.perf_counter() - t
        codes[nm] = c
    T['n_unique_sequences'] += len(names)
    rows = {}; byB = {}
    t = time.perf_counter()
    for a, b in pairs:
        obs = observed(prep[a], prep[b])
        short = b if prep[b]['length'] <= prep[a]['length'] else a               # mp04 rule: the shorter locus is the null locus (ties: B)
        so = obs['SSI_blk'] if obs['n_blocks'] else 0.0
        rows[(a, b)] = dict(A=a, B=b, **obs, null_locus=short, _bsi=C.SeqP(obs['BSI']), _ssi=C.SeqP(so))
        if obs['n_blocks'] > 0: byB.setdefault(short, []).append((a, b))
    T['observed_blocks'] += time.perf_counter() - t
    active = {k: list(v) for k, v in byB.items()}
    for ri, cap in enumerate(rounds):
        nsaved = 0
        for nl in list(active):
            rest = []
            for a, b in active[nl]:
                if cp.done(pair_round_key(ri, a, b)): _cp_load(cp, ri, a, b, rows[(a, b)]); nsaved += 1
                else: rest.append((a, b))
            active[nl] = rest
        if nsaved: log(f'checkpoint: round {ri + 1}: {nsaved} pairs already saved, {sum(len(v) for v in active.values())} to draw')
        for nl in sorted(active, key=lambda k: -prep[k]['length']):
            todo = active[nl]
            d = min([rows[p]['_bsi'].n for p in todo], default=cap)     # the pairs of a round all start where the previous round left them
            while todo and d < cap:
                t = time.perf_counter(); x = C.markov_null(codes[nl], C.rng_for(nl, 'bsi-null', d)); T['null_markov_generation'] += time.perf_counter() - t
                t = time.perf_counter(); N = prep_seq(x); T['null_kmer_prepare'] += time.perf_counter() - t
                t = time.perf_counter(); nxt = []
                for a, b in todo:
                    r = rows[(a, b)]
                    if r['_bsi'].n > d: nxt.append((a, b)); continue                 # this pair already has draw d (it stopped earlier in this round)
                    st = observed(prep[a], N) if nl == b else observed(N, prep[b])
                    r['_bsi'].add(st['BSI']); r['_ssi'].add(st['SSI_blk'] if st['n_blocks'] else 0.0); T['n_pair_draws'] += 1
                    if not (r['_bsi'].resolved and r['_ssi'].resolved): nxt.append((a, b))
                    else: _cp_save(cp, ri, a, b, r)                                    # resolved: its round is done
                T['null_blocks'] += time.perf_counter() - t; T['n_null_copies'] += 1
                todo = nxt; d += 1
            for a, b in todo: _cp_save(cp, ri, a, b, rows[(a, b)])                   # at the cap of the round
            active[nl] = todo
        if ri + 1 == len(rounds): break
        keys = list(rows); fam = [family.get(k, '') if family else '' for k in keys]
        more = set()
        for f in set(fam):
            ix = [i for i, x in enumerate(fam) if x == f]
            for stat in ('_bsi', '_ssi'):
                P = [rows[keys[i]][stat].p if rows[keys[i]][stat].n else 1.0 for i in ix]
                nm = C.needs_more(P, [rows[keys[i]][stat].resolved or rows[keys[i]]['n_blocks'] == 0 for i in ix], [rows[keys[i]][stat].n for i in ix], rounds[ri + 1])
                more.update(keys[i] for i, m in zip(ix, nm) if m)
        active = {}
        for a, b in more: active.setdefault(rows[(a, b)]['null_locus'], []).append((a, b))
        if not active: break
        log(f'sequence nulls: {len(more)} pairs go to {rounds[ri + 1]} draws')
    out = []
    for (a, b), r in rows.items():
        bs, ss = r.pop('_bsi'), r.pop('_ssi')
        if r['n_blocks'] == 0:
            r.update(BSI_null_median=np.nan, BSI_excess=np.nan, BSI_P=1.0, SSI_blk_null_median=np.nan, SSI_blk_P=1.0, n_draws=0, P_resolved=True, null_all_zero=np.nan)
        else:
            r.update(BSI_null_median=float(np.median(bs.nulls)), BSI_excess=r['BSI'] - float(np.median(bs.nulls)), BSI_P=bs.p, SSI_blk_null_median=float(np.median(ss.nulls)), SSI_blk_P=ss.p,
                     n_draws=bs.n, P_resolved=bool(bs.resolved), null_all_zero=bool(max(bs.nulls) == 0))
        out.append(r)
    return pd.DataFrame(out)


# ------------------------------------------------------------------------------------------------ tandem-conditioned sharing (RC6, 2026-11-29)
# BSI stays what it is: shared sequence, a shared tandem family included. BSI_tc is a SECOND, separately named measure: the sharing
# that is left when the blocks explained by a tandem array present in both loci are set aside, tested against a null that KEEPS the
# tandem arrays of the null locus in place (so the shared-family signal survives in every null copy) and regenerates the rest.
TC_DOMAIN_SHARE = float(C.setting('bsi_tc_domain_share', 0.5))    # PROPOSAL: a block is 'explained by shared tandem sequence' when at least this share of BOTH its sides lies in local tandem domains
TC_NULL = 'null locus with its local tandem domains (k-mers recurring at < 1 kb, rec01.local_unit_domains) kept in place, the rest an order-2 Markov copy of the rest'


def tandem_domains(codes):
    """mask (length n + 1) of the local tandem domains of one sequence (rec01: >= 3 sampled 16-mers recurring at < 1 kb within 200 bp)"""
    import rec01_profile as P1
    return P1.local_unit_domains(P1.anchors_v2(codes)[4], len(codes))


def tc_blocks(blocks, domA, domB):
    """the blocks NOT explained by tandem sequence present in both loci"""
    return [b for b in blocks if not (domA[b[0]:max(b[1], b[0] + 1)].mean() >= TC_DOMAIN_SHARE and domB[b[2]:max(b[3], b[2] + 1)].mean() >= TC_DOMAIN_SHARE)]


def conditioned(pairs, get_codes, rounds=C.ROUNDS, family=None, log=print, cp=None):
    """BSI_tc of the given pairs. A pair with no block inside tandem domains of both loci has BSI_tc = BSI and no second test (stratum
    'no_shared_tandem_block': the caller copies the BSI P). Else (stratum 'shared_tandem_block'): P from null copies of the null locus
    (the shorter one, as for BSI) made by rec01.tandem_preserving_null; copy d of a locus is shared by its pairs (seed = locus, d).
    Checkpoint unit = pair x round. Returns a DataFrame (A, B, BSI_tc, BSI_tc_n_blocks, n_blocks_tandem_explained, tc_stratum, BSI_tc_P, ...)."""
    import rec01_profile as P1
    if cp is None: cp = P1._NoCheckpoint()
    names = sorted({x for p in pairs for x in p}); codes = {n: get_codes(n) for n in names}; prep = {n: prep_seq(codes[n]) for n in names}; dom = {n: tandem_domains(codes[n]) for n in names}
    rows = {}; byN = {}
    for a, b in pairs:
        bl = pair_blocks_prepared(prep[a], prep[b]); kept = tc_blocks(bl, dom[a], dom[b]); nt = len(bl) - len(kept)
        v = M4.bsi_from_blocks(kept, prep[a]['callable'], prep[b]['callable'])['BSI']
        short = b if prep[b]['length'] <= prep[a]['length'] else a
        rows[(a, b)] = dict(A=a, B=b, BSI_tc=v, BSI_tc_n_blocks=len(kept), n_blocks_tandem_explained=nt, tc_stratum='shared_tandem_block' if nt else 'no_shared_tandem_block',
                            tandem_domain_share_A=float(dom[a][:-1].mean()), tandem_domain_share_B=float(dom[b][:-1].mean()), _p=C.SeqP(v), _nl=short)
        if nt and kept: byN.setdefault(short, []).append((a, b))
    active = {k: list(v) for k, v in byN.items()}
    for ri, cap in enumerate(rounds):
        for nl in sorted(active):
            todo = []
            for a, b in active[nl]:
                k = f'tc|r{ri}|{a}|{b}'
                if cp.done(k): v = cp.get(k); r = rows[(a, b)]['_p']; r.h, r.n, r.nulls = v[0], v[1], list(v[2])
                else: todo.append((a, b))
            d = min([rows[p]['_p'].n for p in todo], default=cap)
            while todo and d < cap:
                N = prep_seq(P1.tandem_preserving_null(codes[nl], dom[nl], C.rng_for(nl, 'bsi-tc-null', d))); nxt = []
                for a, b in todo:
                    r = rows[(a, b)]['_p']
                    if r.n > d: nxt.append((a, b)); continue
                    bl = pair_blocks_prepared(prep[a], N) if nl == b else pair_blocks_prepared(N, prep[b])
                    r.add(M4.bsi_from_blocks(tc_blocks(bl, dom[a], dom[b]), prep[a]['callable'], prep[b]['callable'])['BSI'])
                    if r.resolved: cp.save(f'tc|r{ri}|{a}|{b}', C.cp_value([r.h, r.n, list(r.nulls)]))
                    else: nxt.append((a, b))
                todo = nxt; d += 1
            for a, b in todo: r = rows[(a, b)]['_p']; cp.save(f'tc|r{ri}|{a}|{b}', C.cp_value([r.h, r.n, list(r.nulls)]))
        if ri + 1 == len(rounds): break
        keys = [k for v in byN.values() for k in v]; more = set()
        for f in set(family.get(k, '') if family else '' for k in keys):
            ks = [k for k in keys if (family.get(k, '') if family else '') == f]
            nm = C.needs_more([rows[k]['_p'].p for k in ks], [rows[k]['_p'].resolved for k in ks], [rows[k]['_p'].n for k in ks], rounds[ri + 1])
            more.update(k for k, m in zip(ks, nm) if m)
        active = {}
        for a, b in more: active.setdefault(rows[(a, b)]['_nl'], []).append((a, b))
        if not active: break
        log(f'tandem-conditioned nulls: {len(more)} pairs go to {rounds[ri + 1]} draws')
    out = []
    for r in rows.values():
        sp = r.pop('_p'); r.pop('_nl')
        if r['tc_stratum'] == 'no_shared_tandem_block': r.update(BSI_tc_P=np.nan, BSI_tc_n_draws=0, BSI_tc_null_median=np.nan, BSI_tc_excess=np.nan, BSI_tc_P_source='BSI_P (no block lies in tandem domains of both loci: conditioned = unconditioned)')
        elif sp.n == 0: r.update(BSI_tc_P=1.0, BSI_tc_n_draws=0, BSI_tc_null_median=np.nan, BSI_tc_excess=np.nan, BSI_tc_P_source='no block left outside the shared tandem domains: P = 1 without a draw')
        else: r.update(BSI_tc_P=sp.p, BSI_tc_n_draws=sp.n, BSI_tc_null_median=float(np.median(sp.nulls)), BSI_tc_excess=r['BSI_tc'] - float(np.median(sp.nulls)), BSI_tc_P_source='tandem-preserving null')
        r['tc_null'] = TC_NULL; out.append(r)
    return pd.DataFrame(out)


def add_conditioned(D, TC, by='species'):
    """BSI_tc columns beside the BSI columns of a pair table; the P of the 'no shared tandem block' stratum is the BSI P; own q per family"""
    D = D.merge(TC, on=['A', 'B'], how='left') if len(TC) else D.assign(BSI_tc=np.nan, BSI_tc_P=np.nan, tc_stratum='')
    m = D.tc_stratum == 'no_shared_tandem_block'
    D.loc[m, 'BSI_tc_P'] = D.loc[m, 'BSI_P']; D.loc[m, 'BSI_tc_excess'] = D.loc[m, 'BSI_excess']
    D['BSI_tc_q'] = C.bh_by(D, 'BSI_tc_P', by) if by in D.columns else C.bh_by(D, 'BSI_tc_P')
    return D


# ------------------------------------------------------------------------------------------------ v1 path with phase timers (benchmark only)
def v1_pair_timed(a, b, ca, cb, seed, T):
    """the statements of mp04._pair in the same order, with a timer around each phase (sequences are passed in; mp04 fetches them)"""
    rng = np.random.default_rng(seed)
    callA = int((ca < 4).sum()); callB = int((cb < 4).sum())
    t = time.perf_counter(); kA = M4.sampled_kmers(ca, 4); kB = M4.sampled_kmers(cb, 4); T['kmer_prepare'] += time.perf_counter() - t
    t = time.perf_counter(); obs = M4.bsi_from_blocks(M4.pair_blocks(*kA, *kB, callA, callB) or [], callA, callB); T['observed_blocks'] += time.perf_counter() - t
    short_is_B = len(cb) <= len(ca); nb = []
    for _ in range(M4.NNULL):
        t = time.perf_counter(); x = C.markov_null(cb if short_is_B else ca, rng); T['null_markov_generation'] += time.perf_counter() - t
        t = time.perf_counter(); kN = M4.sampled_kmers(x, 4); T['null_kmer_prepare'] += time.perf_counter() - t
        t = time.perf_counter()
        r = M4.bsi_from_blocks((M4.pair_blocks(*kA, *kN, callA, callB) if short_is_B else M4.pair_blocks(*kN, *kB, callA, callB)) or [], callA, callB)
        T['null_blocks'] += time.perf_counter() - t; nb.append(r['BSI'])
    nb = np.array(nb)
    return dict(A=a, B=b, **obs, BSI_P=(1 + int((nb >= obs['BSI'] - 1e-12).sum())) / (1 + M4.NNULL))


def benchmark(pairs, get_codes, log=print):
    """before / after on the same pairs: wall time, phase times, unique computations, peak RSS, agreement of every observed value"""
    import tracemalloc
    T1 = dict(fetch_encode=0.0, kmer_prepare=0.0, observed_blocks=0.0, null_markov_generation=0.0, null_kmer_prepare=0.0, null_blocks=0.0)
    t0 = time.time(); rss0 = C.rss_mb(); v1 = []; codes = {}
    for k, (a, b) in enumerate(pairs):
        t = time.perf_counter()
        for nm in (a, b):
            if nm not in codes: codes[nm] = get_codes(nm)
        T1['fetch_encode'] += time.perf_counter() - t
        v1.append(v1_pair_timed(a, b, codes[a], codes[b], 20261123 + k, T1))
    w1 = time.time() - t0; rss1 = C.rss_mb(); V1 = pd.DataFrame(v1)
    T2 = {}; t0 = time.time()
    V2 = run_pairs(pairs, lambda nm: codes[nm], rounds=(C.ROUNDS[0],), timing=T2, log=log)
    w2 = time.time() - t0; rss2 = C.rss_mb()
    m = V1.merge(V2, on=['A', 'B'], suffixes=('_v1', '_v2'))
    agree = []
    for c in OBS_COLS:
        x, y = m[c + '_v1'].astype(float), m[c + '_v2'].astype(float); both_nan = x.isna() & y.isna()
        agree.append(dict(measure=c, pairs=len(m), identical=int(((x == y) | both_nan).sum()), max_abs_difference=float(np.nanmax(np.abs(x - y))) if (~both_nan).any() else 0.0,
                          missing_v1=int(x.isna().sum()), missing_v2=int(y.isna().sum())))
    agree.append(dict(measure='BSI_P <= 0.05 (per-pair call; draws differ by design: 30 vs up to 99)', pairs=len(m), identical=int(((m.BSI_P_v1 <= 0.05) == (m.BSI_P_v2 <= 0.05)).sum()),
                      max_abs_difference=float(np.abs(m.BSI_P_v1 - m.BSI_P_v2).max()), missing_v1=0, missing_v2=0))
    phases = [dict(phase=k, seconds_v1=round(T1.get(k, 0.0), 2), seconds_v2=round(T2.get(k, 0.0), 2)) for k in T1]
    phases.append(dict(phase='TOTAL wall', seconds_v1=round(w1, 1), seconds_v2=round(w2, 1)))
    bench = dict(pairs=len(pairs), unique_sequences=len(codes), wall_s_v1=round(w1, 1), wall_s_v2=round(w2, 1), speedup=round(w1 / max(w2, 1e-9), 1), null_markov_copies_v1=len(pairs) * M4.NNULL,
                 null_markov_copies_v2=T2['n_null_copies'], pair_draws_v1=len(pairs) * M4.NNULL, pair_draws_v2=T2['n_pair_draws'], kmer_preparations_v1=2 * len(pairs) + len(pairs) * M4.NNULL,
                 kmer_preparations_v2=len(codes) + T2['n_null_copies'], draws_per_tested_pair_v1=M4.NNULL, draw_cap_v2=C.ROUNDS[0], rss_mb_before=round(rss0), rss_mb_after_v1=round(rss1), rss_mb_after_v2=round(rss2),
                 pairs_with_blocks=int((V2.n_blocks > 0).sum()), processes=1, python=sys.version.split()[0], numpy=np.__version__)
    return pd.DataFrame([bench]), pd.DataFrame(phases), pd.DataFrame(agree), V1, V2


# ------------------------------------------------------------------------------------------------ loci
def locus_pairs(loci, ids):
    """stage 1 (mp04.stage1, unchanged) on the given loci; returns SSI table with candidate flag"""
    out = []
    for sp in sorted(set(loci.loc[ids, 'species'])):
        sub = loci.loc[[l for l in ids if loci.loc[l, 'species'] == sp]]
        if len(sub) < 2: continue
        s1 = M4.stage1(sub, sp); s1['candidate'] = s1.shared_sampled_kmers >= CAND; out.append(s1)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def between(loci, ids, log=print, cp=None):
    fas = {s: C.Fasta(p) for s, p in C.FA.items()}
    def get(nm):
        r = loci.loc[nm]; return fas[r.species].codes(r.chrom, int(r.start0), int(r.end))
    t0 = time.time(); S1 = locus_pairs(loci, ids); t1 = time.time() - t0
    cand = [(r.A, r.B) for r in S1[S1.candidate].itertuples()]
    fam = {(r.A, r.B): r.species for r in S1.itertuples()}
    T = {}; t0 = time.time(); R2 = run_pairs(cand, get, family=fam, timing=T, log=log, cp=cp); t2 = time.time() - t0
    D = S1.merge(R2, on=['A', 'B'], how='left')
    for pc in ('BSI_P', 'SSI_blk_P'): D[C.qname(pc)] = C.bh_by(D, pc, 'species')
    t0 = time.time(); wb = [(r.A, r.B) for r in R2.itertuples() if r.n_blocks > 0] if len(R2) else []
    D = add_conditioned(D, conditioned(wb, get, family=fam, log=log, cp=cp) if wb else pd.DataFrame()); T['seconds_tandem_conditioned'] = round(time.time() - t0, 1)
    if 'dominant_family' in loci.columns: D['same_dominant_family'] = [bool(x and x == y) for x, y in zip(D.A.map(loci.dominant_family).fillna(''), D.B.map(loci.dominant_family).fillna(''))]
    D['null_copies'] = 'shared per locus'; D['rec_version'] = C.VERSION
    T.update(seconds_stage1=round(t1, 1), seconds_stage2=round(t2, 1), pairs_stage1=len(S1), candidate_pairs=len(cand), rss_mb=round(C.rss_mb()))
    return D, T


# ------------------------------------------------------------------------------------------------ controls
SEQ_CTRL = {'NEG-unrelated-sequences': '-', 'NEG-same-composition-only': '-', 'POS-shared-block': '+', 'POS-shared-tandem-family': '+', 'POS-shared-junction': '+'}
# RC6: truth for the tandem-conditioned measure. The shared tandem family alone is a POSITIVE of BSI (kept) and the NEGATIVE of BSI_tc;
# POS-shared-junction = the same tandem family in both loci AND the same non-tandem segment next to the array (shared beyond the family).
SEQ_CTRL_TC = {'NEG-unrelated-sequences': '-', 'NEG-same-composition-only': '-', 'POS-shared-block': '+', 'POS-shared-tandem-family': '-', 'POS-shared-junction': '+'}


def planted_seq_pair(kind, span, seg_bp, d, rng, real=None):
    import rec02_controls as C2
    A = C2.bg_iid(span, rng); B = C2.bg_iid(span, rng)
    if kind == 'NEG-same-composition-only':
        src = real if real is not None else np.concatenate([C2.array_of(C2.monomer(4, rng), span // 2, 0.3, rng)[:span // 2], C2.bg_iid(span - span // 2, rng)])
        A = C.markov_null(src, rng); B = C.markov_null(src, rng)       # two order-2 Markov copies of one sequence: same composition, no shared block
    elif kind == 'POS-shared-block':
        seg = C2.bg_iid(seg_bp, rng)
        A = C2.put(A, seg, int(rng.integers(0, span - seg_bp))); B = C2.put(B, C5.mutate(seg, d, rng), int(rng.integers(0, span - seg_bp - 30)))
    elif kind == 'POS-shared-tandem-family':
        m = C2.monomer(150, rng)
        A = C2.put(A, C2.array_of(m, 6000, d, rng)[:6000], int(rng.integers(0, span - 6200))); B = C2.put(B, C2.array_of(m, 6000, d, rng)[:6000], int(rng.integers(0, span - 6200)))
    elif kind == 'POS-shared-junction':
        m = C2.monomer(150, rng); seg = C2.bg_iid(seg_bp, rng)
        ja = np.concatenate([C2.array_of(m, 6000, d, rng)[:6000], seg]); jb = np.concatenate([C2.array_of(m, 6000, d, rng)[:6000], C5.mutate(seg, d, rng)])
        A = C2.put(A, ja, int(rng.integers(0, span - len(ja) - 60))); B = C2.put(B, jb, int(rng.integers(0, span - len(jb) - 60)))
    return A, B


def controls(n_cell=10, span=20000, loci=None, log=print, quick=False, cp=None):
    """planted sequence pairs; with a checkpoint cp each finished case is saved at once and saved cases are not drawn again"""
    if cp is None:
        import rec01_profile as _P1
        cp = _P1._NoCheckpoint()
    cells = [('NEG-unrelated-sequences', 0, 0.0), ('NEG-same-composition-only', 0, 0.0)]
    cells += [('POS-shared-block', s, d) for s in (600, 1500, 3000) for d in (0.05, 0.10, 0.20)] + [('POS-shared-tandem-family', 0, d) for d in (0.05, 0.10, 0.20)]
    cells += [('POS-shared-junction', 1500, d) for d in (0.05, 0.10, 0.20)]
    if quick: cells = [('NEG-unrelated-sequences', 0, 0.0), ('POS-shared-block', 1500, 0.05), ('POS-shared-tandem-family', 0, 0.05), ('POS-shared-junction', 1500, 0.05)]
    fas = {s: C.Fasta(p) for s, p in C.FA.items()} if loci is not None else None
    rows = []; t0 = time.time(); nsaved = 0
    for kind, seg, d in cells:
        for rep in range(n_cell * (3 if kind.startswith('NEG') else 1)):
            key = ('seqctl', kind, seg, d, rep); ck = '|'.join(map(str, key))
            if cp.done(ck): rows.append(cp.get(ck)); nsaved += 1; continue
            rng = C.rng_for(*key); real = None
            if kind == 'NEG-same-composition-only' and loci is not None:
                ok = loci[loci.span_bp >= span]; r = ok.iloc[int(rng.integers(0, len(ok)))]
                real = fas[r.species].codes(r.chrom, int(r.start0), int(r.start0) + span); real = np.where(real < 4, real, rng.integers(0, 4, size=len(real))).astype(np.int8)
            A, B = planted_seq_pair(kind, span, seg, d, rng, real)
            na, nb = 'A|' + '|'.join(map(str, key)), 'B|' + '|'.join(map(str, key))
            sa = np.unique(M4.sampled_kmers(A, 16)[0]); sb = np.unique(M4.sampled_kmers(B, 16)[0]); shared = len(np.intersect1d(sa, sb))
            rec = dict(control=kind, seg_bp=seg, divergence=d, rep=rep, span=span, shared_sampled_kmers=shared, candidate=shared >= CAND, SSI_jaccard=shared / max(1, len(sa) + len(sb) - shared))
            if shared >= CAND:
                r2 = run_pairs([(na, nb)], {na: A, nb: B}.get, rounds=(C.ROUNDS[0],), log=log).iloc[0].to_dict(); rec.update({k: r2[k] for k in ('BSI', 'n_blocks', 'SSI_blk', 'BSI_P', 'SSI_blk_P', 'n_draws', 'null_all_zero')})
                if r2['n_blocks'] > 0:
                    tc = conditioned([(na, nb)], {na: A, nb: B}.get, rounds=(C.ROUNDS[0],), log=log).iloc[0].to_dict()
                    rec.update({k: tc[k] for k in ('BSI_tc', 'BSI_tc_n_blocks', 'n_blocks_tandem_explained', 'tc_stratum', 'BSI_tc_n_draws')}); rec['BSI_tc_P'] = r2['BSI_P'] if tc['tc_stratum'] == 'no_shared_tandem_block' else tc['BSI_tc_P']
                else: rec.update(BSI_tc=0.0, BSI_tc_n_blocks=0, BSI_tc_P=1.0, tc_stratum='no_shared_tandem_block')
            else:
                rec.update(BSI=0.0, n_blocks=0, BSI_P=np.nan, SSI_blk_P=np.nan, n_draws=0, BSI_tc=0.0, BSI_tc_n_blocks=0, BSI_tc_P=np.nan, tc_stratum='')
            rec = C.cp_value(rec); cp.save(ck, rec); rows.append(rec)
    log(f'sequence controls: {len(rows)} planted pairs ({nsaved} from the checkpoint), {time.time() - t0:.0f}s')
    return pd.DataFrame(rows)


def control_power(D, p_thr=C.ALPHA):
    thr = min(C.ALPHA, p_thr) if p_thr > 0 else C.ALPHA
    D = D.assign(called_BSI=(D.BSI_P <= thr) & (D.n_blocks > 0), called_candidate=D.candidate)
    rows = []
    for (kind, seg, d), g in D.groupby(['control', 'seg_bp', 'divergence']):
        t = SEQ_CTRL[kind]
        rows.append(dict(control=kind, seg_bp=seg, divergence=d, index='BSI', truth={'+': 'POS', '-': 'NEG'}[t], n=len(g), p_threshold=thr, candidates=int(g.candidate.sum()), called=int(g.called_BSI.sum()),
                         rate=round(float(g.called_BSI.mean()), 3), median_BSI=round(float(g.BSI.median()), 4), reading='sensitivity (power)' if t == '+' else 'false-positive rate'))
    if 'BSI_tc_P' in D.columns:          # RC6: the tandem-conditioned measure, scored against its own truth
        D = D.assign(called_tc=(D.BSI_tc_P <= thr) & (D.BSI_tc_n_blocks > 0))
        for (kind, seg, d), g in D.groupby(['control', 'seg_bp', 'divergence']):
            t = SEQ_CTRL_TC[kind]
            rows.append(dict(control=kind, seg_bp=seg, divergence=d, index='BSI_tc', truth={'+': 'POS', '-': 'NEG'}[t], n=len(g), p_threshold=thr, candidates=int(g.candidate.sum()), called=int(g.called_tc.sum()),
                             rate=round(float(g.called_tc.mean()), 3), median_BSI=round(float(g.BSI_tc.median()), 4), reading='sensitivity (power)' if t == '+' else 'false-positive rate'))
    return pd.DataFrame(rows)


def control_validation(PW):
    rows = []; tcw = PW[PW['index'] == 'BSI_tc'] if 'index' in PW.columns else PW.iloc[0:0]; PW = PW[PW['index'] == 'BSI']
    for name, sel in (('BSI (all planted cells)', PW.truth == 'POS'), ('BSI (shared block >= 1.5 kb or shared tandem family, divergence <= 10 %)', (PW.truth == 'POS') & (PW.divergence <= 0.10) & (PW.seg_bp != 600))):
        pos = PW[sel]; neg = PW[PW.truth == 'NEG']
        rows.append(dict(index=name, pos_n=int(pos.n.sum()), pos_called=int(pos.called.sum()), neg_n=int(neg.n.sum()), neg_called=int(neg.called.sum()), sensitivity=round(pos.called.sum() / max(1, pos.n.sum()), 3),
                         false_positive_rate=round(neg.called.sum() / max(1, neg.n.sum()), 3), method_validation=ES.validate_frame(pos, neg, 'called', ('control', 'seg_bp', 'divergence'))['validation']))    # per-cell rule (author, 2026-11-29)
    if len(tcw):
        pos = tcw[(tcw.truth == 'POS') & (tcw.divergence <= 0.10) & (tcw.seg_bp != 600)]; neg = tcw[tcw.truth == 'NEG']; V = ES.validate_frame(pos, neg, 'called', ('control', 'seg_bp', 'divergence'))
        rows.append(dict(index='BSI_tc (shared block or shared junction >= 1.5 kb beyond a shared tandem family, divergence <= 10 %)', pos_n=int(pos.n.sum()), pos_called=int(pos.called.sum()), neg_n=int(neg.n.sum()), neg_called=int(neg.called.sum()),
                         sensitivity=round(pos.called.sum() / max(1, pos.n.sum()), 3), false_positive_rate=round(neg.called.sum() / max(1, neg.n.sum()), 3), method_validation=V['validation'], failing_cells='; '.join(V['failing'])))
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--loci', help='TSV with a locus_id column (default: all loci)'); ap.add_argument('--out', default=C.OUT); ap.add_argument('--tag', default='')
    ap.add_argument('--benchmark-pairs', type=int, default=0, help='run the before / after benchmark on this many candidate pairs (stratified by length)')
    ap.add_argument('--n-cell', type=int, default=10)
    import checkpoint as CK
    CK.add_args(ap)
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    loci = C.load_loci().set_index('locus_id')
    ids = list(pd.read_csv(a.loci, sep='\t').locus_id) if a.loci else list(loci.index)
    # progressive saving (2026-11-27): unit = pair x round of null draws (stage 1 and the per-locus k-mer cache are rebuilt on a resume:
    # seconds); BH after loading. The before / after benchmark is a timing measurement and is simply rerun.
    code = C.code_md5('rec04_sequence', 'mp04_sequence_indices', 'mp01_recurrence', 'mp_common', 'mp05_profile_calls_controls', 'rec02_controls')
    cp = CK.Checkpoint(a.out, f'rec04_sequence_nulls{a.tag}', fresh=a.fresh or None,
                       params=dict(settings=C.settings_fingerprint(), code=code, inputs=C.input_fingerprint(), loci=sorted(ids)))
    D, T = between(loci, ids, cp=cp); cp.finish(); T.update(units_saved=len(cp), units_new_in_this_call=cp.new)
    for sp, d in D.groupby('species'): C.write_tsv(d, os.path.join(a.out, C.fname(f'MSSP_BETWEEN_SEQ_v2{a.tag}_{sp}', '.tsv.gz')))
    C.write_tsv(pd.DataFrame([T]), os.path.join(a.out, C.fname(f'TIMING_sequence{a.tag}'))); print(T); C.run_info(a.out, 'sequence' + a.tag)
    if a.benchmark_pairs:
        cand = D[D.candidate].copy(); cand['len'] = cand.A.map(loci.span_bp) + cand.B.map(loci.span_bp)
        cand = cand.sort_values('len'); pick = cand.iloc[np.unique(np.linspace(0, len(cand) - 1, min(a.benchmark_pairs, len(cand))).astype(int))]
        fas = {s: C.Fasta(p) for s, p in C.FA.items()}
        get = lambda nm: fas[loci.loc[nm, 'species']].codes(loci.loc[nm, 'chrom'], int(loci.loc[nm, 'start0']), int(loci.loc[nm, 'end']))
        B, PH, AG, V1, V2 = benchmark([(r.A, r.B) for r in pick.itertuples()], get)
        C.write_tsv(B, os.path.join(a.out, C.fname('BENCHMARK_mp04_before_after'))); C.write_tsv(PH, os.path.join(a.out, C.fname('BENCHMARK_mp04_phases')))
        C.write_tsv(AG, os.path.join(a.out, C.fname('AGREEMENT_mp04_v1_v2'))); print(B.T.to_string()); print(PH.to_string()); print(AG.to_string())
    cpc = CK.Checkpoint(a.out, 'rec04_sequence_controls', fresh=a.fresh or None, params=dict(settings=C.settings_fingerprint(), code=code, inputs=C.input_fingerprint(), n_cell=a.n_cell))
    Ct = controls(n_cell=a.n_cell, loci=loci.reset_index(), cp=cpc); cpc.finish(); C.write_tsv(Ct, os.path.join(a.out, C.fname('CONTROLS_RAW_seq')))
    PW = control_power(Ct, max([C.p_threshold_bh(d.BSI_P) for _, d in D.groupby('species')] + [0.0]) or C.ALPHA); C.write_tsv(PW, os.path.join(a.out, C.fname('CONTROLS_POWER_seq')))
    V = control_validation(PW); C.write_tsv(V, os.path.join(a.out, C.fname('METHOD_VALIDATION_seq'))); print(PW.to_string()); print(V.to_string())


if __name__ == '__main__':
    main()
