"""n01_core.py (2026-12-17, N01 of the N series): the objects and the null generators of stages n01_descriptors and n01_inference.
Pure functions: rows in, rows / arrays out; no path, no global state. Tested by tests/test_n_net.py on planted truth.

OBJECTS
  stratum            haplotype x host motif (an E entry exists in one stratum only: entries are clustered per haplotype and per motif)
  unit               block (= compound block, run_id; the unit of record), locus (sensitivity grain) or chain
  incidence          unit x entry, binary (occupancy); the copy count of the entry in the unit is the MULTIPLICITY, kept apart
  oriented segment   a maximal run of consecutive copies of one chain on ONE known strand, in reading order (the - strand reversed).
                     A copy of mixed orientation ends the segment and is in no transition; a + copy next to a - copy is a strand switch,
                     also no transition (decision Q06: mixed-orientation copies leave the transition layer only)

NULLS (id: what is preserved / destroyed; exchangeability unit)
  N01A_CURVEBALL_v1        fixed-margin swap on the unit x entry incidence (curveball trades, Strona et al. 2014): preserves the number of
                           distinct entries of every unit and the occupancy of every entry; destroys which entries meet. Samples are taken
                           by the SERIAL method of Besag & Clifford (1989): the observed table sits at a uniform random place of one chain,
                           so the rank P is valid whatever the mixing time (a slow chain costs power, not validity).
  N01B_SEGMENT_MULTISET_PERM_v1  uniform permutation of the tokens inside every oriented segment: preserves the multiset (composition with
                           multiplicity) and the length of every segment; destroys adjacency and order. Exact uniform draws.
  N01C_EULER_FIRST_ORDER_v1  uniform draw among the token orders of a segment with the SAME directed transition counts (Altschul &
                           Erickson 1985): preserves the multiset, the first and last token and every first-order transition count of
                           the segment; destroys the order beyond first order (triplets).
  N01B_DIRECTION_SIGN_LOCUS_v1  exact sign test over loci: preserves the unordered adjacency of the two entries in every locus; destroys
                           the direction. Analytic (binomial), no draw.
The whole-token shuffle of e_compound_scan (order test of the blocks) is NOT used here: it mixes tokens across the module copies of a
block, which breaks their composition (WL139 WL04, U-N08-06: 0.58-0.67 of 8-copy instances with destroyed order were called)."""
import collections, itertools, math, random
import numpy as np


# ---------------------------------------------------------------------------------------------------------------- objects
def stratum_key(c): return (c['haplotype'], c['host_motif'])


def unit_incidence(copies, grain='block'):
    """{stratum: {unit: Counter(entry -> copies)}}; grain block (run_id) | locus (locus_id) | chain (chain_id)"""
    col = {'block': 'run_id', 'locus': 'locus_id', 'chain': 'chain_id'}[grain]
    out = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    for c in copies: out[stratum_key(c)][c[col]][c['entry_id']] += 1
    return out


def oriented_segments(copies):
    """(segments, links): segments = list of dicts (stratum, chain_id, run_id, locus_id, chrom, strand, toks, copies) in READING order;
    links = one row per pair of consecutive copies of a chain with its class: oriented | excluded_mixed_orientation | excluded_strand_switch"""
    by_chain = collections.defaultdict(list)
    for c in copies: by_chain[c['chain_id']].append(c)
    segs, links = [], []
    for ch in sorted(by_chain):
        cs = sorted(by_chain[ch], key=lambda c: c['chain_pos']); cur = []

        def flush():
            if cur:
                rd = cur if cur[0]['strand'] == '+' else cur[::-1]
                segs.append(dict(stratum=stratum_key(cur[0]), chain_id=ch, run_id=cur[0]['run_id'], locus_id=cur[0]['locus_id'], chrom=cur[0]['chrom'],
                                 strand=cur[0]['strand'], toks=[c['entry_id'] for c in rd], copies=list(rd), seg_id=f'{ch}#{len(segs)}'))
        for k, c in enumerate(cs):
            if k:
                p = cs[k - 1]
                cls = ('excluded_mixed_orientation' if 'mixed' in (p['strand'], c['strand']) else
                       'oriented' if p['strand'] == c['strand'] else 'excluded_strand_switch')
                a, b = (p, c) if (cls != 'oriented' or c['strand'] == '+') else (c, p)          # reading order of an oriented link
                links.append(dict(chain_id=ch, haplotype=c['haplotype'], host_motif=c['host_motif'], run_id=c['run_id'], locus_id=c['locus_id'],
                                  from_copy=a['copy_id'], to_copy=b['copy_id'], from_entry=a['entry_id'], to_entry=b['entry_id'],
                                  gap_bp=c['start0'] - p['end'], strand_pair=p['strand'] + c['strand'], link_class=cls,
                                  order_basis='reading order (host strand)' if cls == 'oriented' else 'genome order (not oriented)'))
            if c['strand'] == 'mixed': flush(); cur = []; continue
            if cur and cur[-1]['strand'] != c['strand']: flush(); cur = []
            cur.append(c)
        flush()
    return segs, links


def multiset_signature(counter): return ';'.join(f'{e}x{n}' for e, n in sorted(counter.items()))
def set_signature(counter): return ';'.join(sorted(counter))


# ---------------------------------------------------------------------------------------------------------------- curveball
def curveball_trades(rows, n, rng):
    """n curveball trades in place on rows (a list of sets of integers): two units pool the entries only one of them has and
    redistribute them at random, each keeping its size. Row sizes and column sums are invariant by construction"""
    R = len(rows)
    for _ in range(n):
        i = rng.randrange(R); j = rng.randrange(R)
        if i == j: continue
        a, b = rows[i], rows[j]
        ua = a - b
        if not ua: continue
        ub = b - a
        if not ub: continue
        pool = sorted(ua | ub); rng.shuffle(pool); k = len(ua); common = a & b
        rows[i] = common | set(pool[:k]); rows[j] = common | set(pool[k:])


def curveball_serial(rows, B, thin, rng):
    """yields B null tables (the SAME list object, changed in place: read it before the next one). Serial Besag-Clifford: the observed
    table is at position m (uniform in 0..B) of a chain of B + 1 tables; the chain is reversible (symmetric trades), so m steps 'back'
    and B - m steps forward are two runs of the same kernel from the observed table"""
    m = rng.randrange(B + 1)
    for n_steps in (m, B - m):
        cur = [set(r) for r in rows]
        for _ in range(n_steps):
            curveball_trades(cur, thin, rng); yield cur


def cooc_matrix(rows, n_ent):
    """entry x entry counts of units holding both (diagonal = occupancy), dense int32"""
    from scipy import sparse
    ind = np.fromiter(itertools.chain.from_iterable(rows), dtype=np.int64); ptr = np.cumsum([0] + [len(r) for r in rows])
    X = sparse.csr_matrix((np.ones(len(ind), dtype=np.int32), ind, ptr), shape=(len(rows), n_ent))
    return np.asarray((X.T @ X).todense(), dtype=np.int32)


def hg_T(c, N, ni, nj):
    """reference scale of one pair count: -log10 of the hypergeometric upper tail P(X >= c); 0 where c = 0"""
    from scipy.stats import hypergeom
    c = np.asarray(c); t = np.zeros(c.shape, dtype=float); nz = c > 0
    if nz.any():
        with np.errstate(divide='ignore'):
            t[nz] = -hypergeom.logsf(c[nz] - 1, N, np.broadcast_to(ni, c.shape)[nz], np.broadcast_to(nj, c.shape)[nz]) / math.log(10)
    return t


def pair_association(rows, n_ent, elig, B=1999, thin=None, seed=1, state_stat=None):
    """fixed-margin test of every pair of the eligible entries (elig = sorted integer ids). Returns a dict:
      pairs (k x 2 ids), obs, null_mean, null_sd, p_upper, p_lower ((b+1)/(B+1), ties counted against the claim),
      p_maxT (search replay: the largest reference score of each null table over ALL eligible pairs against the observed score of the pair),
      hg_T (the reference score), occ (occupancy of every entry), N (units), B, thin, state_obs / state_null (optional extra statistic)
    state_stat(rows) -> 1-D array of extra statistics of the table (composition recurrence), evaluated on the observed and null tables"""
    rng = random.Random(seed); N = len(rows); el = np.asarray(elig, dtype=np.int64)
    if thin is None: thin = max(200, 2 * N)
    C = cooc_matrix(rows, n_ent); occ = np.diag(C).copy(); iu = np.triu_indices(len(el), 1)
    ni, nj = occ[el][iu[0]], occ[el][iu[1]]
    obs = C[np.ix_(el, el)][iu]; Tobs = hg_T(obs, N, ni, nj)
    # the reference score takes values at counts 0..min(ni, nj) only (margins are fixed): one table, looked up in every null table
    cap = np.minimum(ni, nj).astype(np.int64); off = np.concatenate([[0], np.cumsum(cap + 1)])[:-1]
    flat_c = np.concatenate([np.arange(k + 1) for k in cap]) if len(cap) else np.zeros(0, dtype=np.int64)
    flat_T = hg_T(flat_c, N, np.repeat(ni, cap + 1), np.repeat(nj, cap + 1)) if len(cap) else np.zeros(0)
    flat_L = hg_Tlow(flat_c, N, np.repeat(ni, cap + 1), np.repeat(nj, cap + 1)) if len(cap) else np.zeros(0)
    s = np.zeros(len(obs)); ss = np.zeros(len(obs)); ge = np.zeros(len(obs), dtype=np.int64); le = np.zeros(len(obs), dtype=np.int64)
    maxT = np.zeros(B); maxL = np.zeros(B); st_obs = state_stat(rows) if state_stat else None; st_null = []
    for b, tab in enumerate(curveball_serial(rows, B, thin, rng)):
        x = cooc_matrix(tab, n_ent)[np.ix_(el, el)][iu]
        s += x; ss += x.astype(float) ** 2; ge += x >= obs; le += x <= obs
        if len(x): maxT[b] = flat_T[off + x].max(); maxL[b] = flat_L[off + x].max()
        if state_stat: st_null.append(state_stat(tab))
    mean = s / B; sd = np.sqrt(np.maximum(ss / B - mean ** 2, 0.0))
    Lobs = flat_L[off + obs] if len(obs) else np.zeros(0)
    crit = float(np.quantile(maxT, 0.95, method='higher')) if B else np.inf     # max-T critical score at FWER 0.05
    mdc = np.full(len(obs), -1, dtype=np.int64)                                # smallest count whose score reaches the critical score
    for k in range(len(obs)):
        hit = np.nonzero(flat_T[off[k]:off[k] + cap[k] + 1] > crit)[0]
        if len(hit): mdc[k] = int(hit[0])
    return dict(pairs=np.column_stack([el[iu[0]], el[iu[1]]]), obs=obs, null_mean=mean, null_sd=sd, p_upper=(ge + 1) / (B + 1),
                p_lower=(le + 1) / (B + 1), p_maxT=maxT_p(Tobs, maxT[:, None]), p_maxT_lower=maxT_p(Lobs, maxL[:, None]), hg_T=Tobs, maxT_crit=crit, mdc_maxT=mdc,
                occ=occ, N=N, B=B, thin=thin, state_obs=st_obs, state_null=np.array(st_null) if st_null else None)


def hg_Tlow(c, N, ni, nj):
    """reference scale of a LOW pair count: -log10 of the hypergeometric lower tail P(X <= c)"""
    from scipy.stats import hypergeom
    c = np.asarray(c)
    return -hypergeom.logcdf(c, N, np.broadcast_to(ni, c.shape), np.broadcast_to(nj, c.shape)) / math.log(10)


def recurrence_stat(rows):
    """composition recurrence of one table: [units with >= 2 entries whose entry set is also the set of another unit,
    the same for sets of exactly 2, exactly 3, >= 4 entries, number of distinct sets among the units with >= 2 entries]"""
    cnt = collections.Counter(frozenset(r) for r in rows if len(r) >= 2)
    rec = [0, 0, 0, 0]
    for s, n in cnt.items():
        if n >= 2:
            rec[0] += n; rec[1 if len(s) == 2 else 2 if len(s) == 3 else 3] += n
    return np.array(rec + [len(cnt)], dtype=float)


RECURRENCE_NAMES = ['units_in_recurrent_set_all', 'units_in_recurrent_set_k2', 'units_in_recurrent_set_k3', 'units_in_recurrent_set_k4plus', 'distinct_sets']


# ---------------------------------------------------------------------------------------------------------------- transitions
def transition_counts(tok, seg, n_ent):
    """counts of directed adjacent pairs inside segments: array of length n_ent^2, code = from * n_ent + to"""
    if len(tok) < 2: return np.zeros(n_ent * n_ent, dtype=np.int64)
    ok = seg[:-1] == seg[1:]
    return np.bincount(tok[:-1][ok] * n_ent + tok[1:][ok], minlength=n_ent * n_ent)


def expected_transitions(seg_tokens, n_ent):
    """analytic expectation of every directed adjacent pair under N01B (uniform permutation inside each segment):
    sum over segments of n_a * n_b / n (a != b) and n_a * (n_a - 1) / n (a == b); dense n_ent x n_ent float"""
    E = np.zeros((n_ent, n_ent))
    for t in seg_tokens:
        n = len(t)
        if n < 2: continue
        ids, cnt = np.unique(t, return_counts=True); cnt = cnt.astype(float)
        add = np.outer(cnt, cnt) / n; add[np.diag_indices(len(ids))] = cnt * (cnt - 1) / n
        E[np.ix_(ids, ids)] += add
    return E


def segment_perm_null(seg_tokens, n_ent, codes, B=1999, seed=1):
    """null counts of the directed pairs `codes` (from * n_ent + to) under N01B. Returns (obs, null B x len(codes) as int32).
    Segments are permuted independently and uniformly; a segment of one distinct entry is invariant and enters as a constant"""
    rng = np.random.default_rng(seed); codes = np.asarray(codes, dtype=np.int64)
    tok = np.concatenate(seg_tokens) if seg_tokens else np.zeros(0, dtype=np.int64)
    seg = np.concatenate([np.full(len(t), i, dtype=np.int64) for i, t in enumerate(seg_tokens)]) if seg_tokens else np.zeros(0, dtype=np.int64)
    obs = transition_counts(tok, seg, n_ent)[codes]; null = np.zeros((B, len(codes)), dtype=np.int32)
    for b in range(B):
        order = np.lexsort((rng.random(len(tok)), seg))
        null[b] = transition_counts(tok[order], seg, n_ent)[codes]
    return obs, null


def euler_shuffle(seq, rng):
    """a uniform random order of seq with the same directed transition counts (so the same multiset, first and last token).
    Altschul & Erickson 1985 / Kandel et al. 1996: the final exits of all tokens but the last one form a uniform random arborescence
    towards the last token (edges weighted by their multiplicity); the other exits are shuffled; the walk then reads the sequence.
    The arborescence is drawn with Wilson's loop-erased random walk (2026-12-18): the same distribution as drawing every final exit
    uniformly and rejecting the draws with a cycle (the first version), without its run time, which grows without bound when a token
    has many self-exits"""
    n = len(seq)
    if n <= 3: return list(seq)
    last = seq[-1]; exits = collections.defaultdict(list)
    for a, b in zip(seq, seq[1:]): exits[a].append(b)
    verts = [v for v in exits if v != last]
    in_tree = {last}; final = {}
    for v in verts:                                   # Wilson: loop-erased walk from v until the tree is hit
        u = v; nxt = {}
        while u not in in_tree:
            nxt[u] = rng.choice(exits[u]); u = nxt[u]   # overwriting nxt[u] erases the loop through u
        u = v
        while u not in in_tree:
            final[u] = nxt[u]; in_tree.add(u); u = nxt[u]
    ex = {}
    for v, lst in exits.items():                     # every token but the last one has a final exit (Wilson covers all verts)
        l = list(lst)
        if v in final: l.remove(final[v]); rng.shuffle(l); l.append(final[v])
        else: rng.shuffle(l)
        ex[v] = l[::-1]                      # pop() from the end = first exit first
    out = [seq[0]]
    for _ in range(n - 1): out.append(ex[out[-1]].pop())
    return out


def triplet_counts(seqs):
    c = collections.Counter()
    for s in seqs:
        for i in range(len(s) - 2): c[(s[i], s[i + 1], s[i + 2])] += 1
    return c


def euler_null(seqs, family, B=999, seed=1):
    """null counts of the ordered consecutive triplets `family` under N01C. Returns (obs, null B x len(family), n_free) where n_free =
    segments that have more than one order under the null in at least one of the first 20 draws (the others are constants)"""
    rng = random.Random(seed); idx = {t: i for i, t in enumerate(family)}
    obs = np.zeros(len(family), dtype=np.int64); const = np.zeros(len(family), dtype=np.int64); free = []
    for s in seqs:
        for t, n in triplet_counts([s]).items():
            if t in idx: obs[idx[t]] += n
        varies = len(s) > 3 and len(set(s)) < len(s) and any(euler_shuffle(s, rng) != list(s) for _ in range(20))
        if varies: free.append(s)
        else:
            for t, n in triplet_counts([s]).items():
                if t in idx: const[idx[t]] += n
    null = np.tile(const.astype(np.int32), (B, 1))
    for b in range(B):
        for s in free:
            z = euler_shuffle(s, rng)
            for i in range(len(z) - 2):
                k = idx.get((z[i], z[i + 1], z[i + 2]))
                if k is not None: null[b, k] += 1
    return obs, null, len(free)


# ---------------------------------------------------------------------------------------------------------------- P values, power
def mc_p(obs, null, tail='upper'):
    """(b + 1) / (B + 1) per column; ties count against the claim"""
    B = null.shape[0]
    b = (null >= obs).sum(axis=0) if tail == 'upper' else (null <= obs).sum(axis=0)
    return (b + 1) / (B + 1)


def poisson_T(c, lam):
    """reference scale of a count against a fixed expectation: -log10 Poisson upper tail P(X >= c); 0 where c = 0"""
    from scipy.stats import poisson
    c = np.asarray(c); t = np.zeros(c.shape, dtype=float); nz = c > 0
    if nz.any(): t[nz] = -poisson.logsf(c[nz] - 1, np.maximum(np.broadcast_to(lam, c.shape)[nz], 1e-9)) / math.log(10)
    return t


def poisson_Tlow(c, lam):
    """reference scale of a LOW count: -log10 Poisson lower tail P(X <= c)"""
    from scipy.stats import poisson
    c = np.asarray(c)
    return -poisson.logcdf(c, np.maximum(np.broadcast_to(lam, c.shape), 1e-9)) / math.log(10)


def null_max(null, lam, score, chunk=100):
    """largest score of every null table over its tests, as a (B, 1) array for maxT_p / maxT_crit; by chunks of tables (RAM: the full
    B x family score matrix of the largest strata is several hundred MB per copy). The values equal score(null, lam).max(axis=1)"""
    if not null.shape[1]: return np.zeros((null.shape[0], 0))
    return np.concatenate([score(null[i:i + chunk], lam[None, :]).max(axis=1) for i in range(0, null.shape[0], chunk)])[:, None]


def maxT_crit(Tnull, alpha=0.05):
    """critical score of the single-step max-T rule: the (1 - alpha) quantile of the largest null score per table"""
    return float(np.quantile(Tnull.max(axis=1), 1 - alpha, method='higher')) if Tnull.size else np.inf


def mdc_poisson(lam, crit, cmax):
    """smallest count c <= cmax whose Poisson reference score at the null mean lam exceeds the max-T critical score (None = not attainable)"""
    if int(cmax) < 1: return None
    cs = np.arange(1, int(cmax) + 1); hit = np.nonzero(poisson_T(cs, np.full(len(cs), lam)) > crit)[0]
    return int(cs[hit[0]]) if len(hit) else None


def maxT_p(Tobs, Tnull):
    """single-step max-T P of every test of a family: (1 + null tables whose LARGEST score reaches the observed score) / (B + 1)"""
    B = Tnull.shape[0]
    if not Tnull.shape[1]: return np.zeros(0)
    srt = np.sort(Tnull.max(axis=1))
    return (1 + (B - np.searchsorted(srt, np.asarray(Tobs) - 1e-12, side='left'))) / (B + 1)


def operating_cut(p, q, m, alpha=0.05):
    """the P cut at which a test of this family is called: the largest called P when BH called something, else the first BH step alpha / m"""
    called = [x for x, y in zip(p, q) if y <= alpha]
    return max(called) if called else (alpha / m if m else alpha)


def min_detectable_count(mu, cut, cmax):
    """smallest count c <= cmax with Poisson upper tail P(X >= c | mu) <= cut (analytic approximation of the null tail at the
    estimated null mean); None when no count up to cmax reaches the cut"""
    from scipy.stats import poisson
    c = max(1, int(poisson.isf(cut, max(mu, 1e-9))) + 1)        # isf = smallest k with P(X > k) <= cut, so P(X >= k + 1) <= cut
    return c if c <= int(cmax) else None


def power_shared_fraction(n_small, mdc, f=0.5):
    """probability that two entries sharing each unit of the rarer one with probability f reach the minimum detectable count"""
    from scipy.stats import binom
    if mdc is None: return 0.0
    return float(binom.sf(mdc - 1, int(n_small), f))


def sign_test(n_pos, n_neg):
    """exact two-sided binomial P of n_pos against n_neg at 0.5, and the smallest P attainable with this many informative units"""
    from scipy.stats import binomtest
    n = n_pos + n_neg
    if n == 0: return 1.0, 1.0
    return float(binomtest(n_pos, n, 0.5).pvalue), min(1.0, 2 * 0.5 ** n)


def sign_test_power(n, cut, share=0.9):
    """power of the exact two-sided sign test with n informative units at P cut `cut` when the true direction share is `share`"""
    from scipy.stats import binom, binomtest
    if n == 0: return 0.0
    return float(sum(binom.pmf(k, n, share) for k in range(n + 1) if binomtest(k, n, 0.5).pvalue <= cut))


def power_state(called, power, min_p=None, cut=None):
    """the wording of a result: a test that is not called is 'insufficient power' unless its power is at least 0.8; never 'negative'"""
    if called: return 'called'
    if min_p is not None and cut is not None and min_p > cut: return 'insufficient power (the smallest attainable P is above the cut)'
    return 'not called, power >= 0.8 for the declared effect' if power is not None and power >= 0.8 else 'insufficient power'
