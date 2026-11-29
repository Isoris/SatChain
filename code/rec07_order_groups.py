#!/usr/bin/env python
"""rec07_order_groups.py (SatChain v5.0, 2026-11-29; decision RC5, author revision "pooled / grouped statistical evidence"):
group-aware pooled order-recurrence test for SHORT structures (3 to GROUP_MAX_COMPONENTS components).

It stands BESIDE the locus-pair tests of rec03_tokens.py: it replaces none of them and it never upgrades a member locus (a supported
group says that the group as a whole shares order; each locus keeps its own locus-pair evidence).

Structure   an ordered list of typed tokens [label, strand, bp, start0, end, n] with a cluster id (its locus) and a group id.
Two strata  (separate rows, separate BH families)
  across_locus  whole short loci, one structure per locus. Groups are defined WITHOUT looking at order: genome x dominant_family of
                the loci table (column group_definition). A group needs >= GROUP_MIN_LOCI loci. Pairs of structures of the same locus
                are never formed.
  within_locus  several structures (unit copies / modules) of ONE locus, cut from its token path with a units table (--units:
                locus_id, unit_id, start0, end; 0-based half-open; a token belongs to the unit that holds its midpoint). The group
                is the locus: n_independent_loci = 1 whatever the number of copies (n_structures).
Statistic   mean over the pairs of structures of the group of ROI_g (weighted common-subsequence order index, the better of the two
            orientations: the ROI_g of rec03.pair_indices; equality is asserted in tests/test_rec_order_groups.py).
Null        composition-preserving and cluster-aware. In one null replicate EVERY structure gets ONE random permutation of its own
            components (label, strand and weight move together), and the group statistic is recomputed over all pairs with those
            permuted structures. Pairs that share a structure share its permutation, so the group gives ONE number per replicate and
            the dependence between the pairs of a group is inside the null (column null_definition).
            NULL_MODE (PROPOSAL, written in column null_mode):
              'adjacency' (default)  the permutation is drawn uniformly among the orders of the SAME ADJACENCY CLASS as the observed
                          order (class 0: no two equal labels side by side, which is what a collapsed token path is; 1: equal labels
                          side by side on opposite strands only; 2: an equal label and strand side by side). Reason, measured on the
                          planted groups of this file: with every permutation allowed, unrelated token paths over a shared small
                          vocabulary, and paths in which one dominant label alternates with others, were called (a free permutation
                          puts equal labels side by side, which no token path does, so every observed group looks ordered).
              'free'      every permutation of the components (the null as first specified); kept for comparison.
            Draws: sequential (rec_common.ROUNDS = 99 then 499), stopped at the draw where H_STOP null values reach the observed one;
            the P of a group is the EMPIRICAL P of these draws (floor 1 / (1 + draws)); the fitted exponential tail P is only
            reported inside P_how. order_groups_tail_decides = true is a named NON-DEFAULT mode in which a P the draws do not
            resolve is read from the tail (an extrapolation, anti-conservative on skewed nulls: mc_tail.py); a stratum x scope
            family holding such a P is labelled decision_basis = bh_q_tail_mode and is never above SUPPORTED_PROVISIONAL (F8c).
            When the number of joint orders
            (product over the structures of the number of orders of each; n_i! under 'free') is <= EXACT_MAX_JOINT every joint order
            is evaluated once: P = count / orders, floor 1 / orders (p_floor), and the smallest P that the ties allow
            (p_attainable_min). A null whose every draw equals the observed value is degenerate: NOT_TESTED, never a positive.
Not in the test  a structure with fewer than MIN_DISTINCT_LABELS[null] distinct labels. Under 'free' a two-label path (which can
            only alternate) would be called, so it is kept out; under 'adjacency' its null is degenerate and the group is NOT_TESTED.
            Such a structure stays in the members table with the reason.
Controls    synthetic planted groups, components x structures per group x noise: POS-group-shared-order (+ a missing-component
            variant), NEG-group-composition-only, NEG-group-unrelated, NEG-group-one-label-pair, and two harder negatives added here
            (HARD_NEGATIVES: NEG-group-same-vocabulary, NEG-group-alternating-dominant). For every planted group the UNGROUPED
            reading is computed too (each pair alone, B's components permuted, Bonferroni over the pairs of the group), so the power
            table shows grouped versus ungrouped recovery per cell. Validation per cell (evidence_status.validate_frame).
Outputs     EVIDENCE_order_groups{tag}, ORDER_GROUP_MEMBERS{tag}, CONTROLS_RAW_order_groups, CONTROLS_POWER_order_groups,
            METHOD_VALIDATION_order_groups, TIMING_order_groups{tag} (the only table with seconds).
Seeds       rec_common.rng_for(names) only: a structure's permutations depend on (group key, structure id, round), never on the order
            of the structures or of the work."""
import os, sys, time, math, argparse, itertools
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rec_common as C
import mp02_token_indices as T
import rec03_tokens as T3
from rec_common import ES

# ------------------------------------------------------------------------------------------------ settings (ONE block)
# PROPOSAL = not fixed by decision RC5; open for the author (listed in the receipt). config/settings.toml [recurrence] or
# SATCHAIN_REC_<KEY> overrides each of them.
GROUP_MAX_COMPONENTS = int(C.setting('order_groups_max_components', 12))    # PROPOSAL: a "short" structure has at most this many components
GROUP_MIN_COMPONENTS = 3                                                    # RC5 text: a 3-component structure is tested ("3, 4, 5, 6, 8, 10 and 12")
GROUP_MIN_LOCI = int(C.setting('order_groups_min_loci', 3))                 # PROPOSAL: loci an across_locus group needs
GROUP_MIN_UNITS = int(C.setting('order_groups_min_units', 2))               # PROPOSAL: structures (copies) a within_locus group needs
GROUP_MAX_STRUCTURES = int(C.setting('order_groups_max_structures', 60))    # PROPOSAL (cost): a larger group is tested on a seeded subset of this size; both counts are written
NULL_MODE = str(C.setting('order_groups_null', 'adjacency'))                # PROPOSAL: 'adjacency' = permutations of the structure's own adjacency class (see Null); 'free' = every permutation
MIN_DISTINCT_LABELS = dict(adjacency=2, free=3)  # PROPOSAL: distinct labels a structure needs to enter the test, per null (under 'free' a two-label
                                                 # path, which can only alternate, would be called: it is kept out; under 'adjacency' its null is degenerate: NOT_TESTED)
CTRL_MIN_LABELS = 3                              # PROPOSAL: distinct labels of the planted base order (so that a planted group can be tested under either null)
CTRL_MIN_LABEL_ORDERS = 3                        # PROPOSAL: label sequences the null of a planted base order must hold (3 = at least two that are not mirror images)
TABLE_MAX_N = 7                                  # up to this many components the orders of a structure are listed (7! = 5040) and drawn from the list; above: _Class0 / rejection sampling
REJ_MAX_TRIES = 400_000                          # permutations tried per structure and round by the rejection sampler before it gives up (written in null_note)
EXACT_MAX_JOINT = int(C.setting('order_groups_exact_max_joint', 5040))      # PROPOSAL: exact enumeration when the product of n_i! is <= this
EXACT_ON = bool(C.setting('order_groups_exact', True))
TAIL_DECIDES = bool(C.setting('order_groups_tail_decides', False))            # False since 2026-11-29 night: the tail P of a group test is reported, never the P of the call
HARD_NEGATIVES = bool(C.setting('order_groups_hard_negatives', True))       # PROPOSAL: the two negatives added beyond the brief enter the validation
CTRL_COMPONENTS = (3, 4, 5, 6, 8, 10, 12)        # RC5 author revision: "include 3, 4, 5, 6, 8, 10 and 12 components"
CTRL_GROUP_SIZES = (3, 6, 12)                    # PROPOSAL: structures per planted group
CTRL_NOISE = (0.0, 0.2)                          # PROPOSAL: share of components replaced by pool labels in a POS copy
CTRL_COMPONENTS_QUICK, CTRL_GROUP_SIZES_QUICK = (3, 5, 8), (3, 6)           # --quick
ROWS_MAX = 60_000                              # rows of one alignment batch (memory / speed, no effect on a value)
MC_CHUNK = (33, 66, 100)                         # null replicates evaluated together (no effect on a value: the draws of a round are made first)
TIE = 1e-12
# ------------------------------------------------------------------------------------------------

METHOD = 'rec07.group_order_v1 (mean pairwise ROI_g, per-structure permutation null)'
METHOD_ID = 'rec07.group_order_v1'          # the id of this evidence layer: its own controls, validation table and gate checks (grec_order_groups_*); never a pair method
EVIDENCE_LAYER = 'order_group (collective recurrence of short structures; separate from the locus-pair layer rec03.*)'
MEMBER_STATUS = 'not upgraded by the group result (RC5): see the locus-pair evidence'
GROUP_DEFINITION = {
    'across_locus': 'genome x dominant_family of the loci table (independent of the tested order pattern); whole loci of '
                    f'{GROUP_MIN_COMPONENTS}-{GROUP_MAX_COMPONENTS} components, one structure per locus, >= {GROUP_MIN_LOCI} loci',
    'within_locus': 'one locus; structures = the unit copies / modules of the units table (token midpoint inside the unit), '
                    f'{GROUP_MIN_COMPONENTS}-{GROUP_MAX_COMPONENTS} components, >= {GROUP_MIN_UNITS} structures; copies are not independent loci'}
NULL_DEFINITION = {
    'adjacency': ('per-structure permutation: in each replicate every structure gets one random permutation of its own components, drawn '
                  'uniformly among the orders of its own adjacency class; held fixed: the components of each structure (labels with their '
                  'strands and weights, hence composition and length), its adjacency class (0 no two equal labels side by side / 1 equal labels '
                  'side by side on opposite strands only / 2 equal label and strand side by side), the number of structures, group and locus '
                  'membership, the set of pairs; pairs sharing a structure share its permutation'),
    'free': ('per-structure permutation: in each replicate every structure gets one random permutation of its own components; held fixed: '
             'the components of each structure (labels with their strands and weights, hence composition and length), the number of '
             'structures, group and locus membership, the set of pairs; pairs sharing a structure share its permutation; not held fixed: '
             'adjacency (a permuted structure may put two equal labels side by side)')}
CTRL = {'POS-group-shared-order': 'POS', 'POS-group-shared-order-missing-component': 'POS', 'NEG-group-composition-only': 'NEG',
        'NEG-group-unrelated': 'NEG', 'NEG-group-one-label-pair': 'NEG',
        'NEG-group-same-vocabulary': 'NEG', 'NEG-group-alternating-dominant': 'NEG'}
CTRL_ADDED = ('NEG-group-same-vocabulary', 'NEG-group-alternating-dominant')     # not in the brief (HARD_NEGATIVES)
UNGROUPED_RULE = ('ungrouped = each pair alone (the orders of B as in the group null, A fixed; exact when B has <= EXACT_MAX_JOINT orders); '
                  'group called when min pair P x pairs <= threshold (Bonferroni inside the group); pair_share_called_bh = share of the pairs with BH q inside the group <= threshold')


# ------------------------------------------------------------------------------------------------ batched alignment
def _lcs_rows(IA, WA, IB, WB):
    """weighted common-subsequence score of sequence r of A against sequence r of B, all at once (IA, WA: components of A x rows;
    IB, WB: components of B x rows). The recurrence and the additions of rec03.dp_batch (match term prev[j-1] + (wA_i + wB_j), running
    maximum along j), with A varying per row as well."""
    n, R = IA.shape; m = IB.shape[0]                           # arrays are components x rows: the inner loops of numpy run over the rows
    prev = np.zeros((m + 1, R)); cur = np.zeros((m + 1, R)); t = np.empty((m, R))
    for i in range(n):
        match = IB == IA[i]
        if not match.any(): continue
        np.add(WA[i], WB, out=t); np.add(prev[:-1], t, out=t); np.maximum(t, prev[1:], out=t)
        np.copyto(t, prev[1:], where=~match)
        for j in range(m): np.maximum(cur[j], t[j], out=cur[j + 1])        # running maximum along j (cur[0] stays 0)
        prev, cur = cur, prev
    return prev[m].copy()


def _roi_rows(IA, WA, IB, WB, den):
    """ROI_g of (pairs x replicates): arrays pairs x D x n (A padded with -1, B with -2: a pad never matches). Both orientations of B."""
    P, D, n = IA.shape; out = np.empty((P, D)); step = max(1, ROWS_MAX // (2 * P))
    for c0 in range(0, D, step):
        ia = IA[:, c0:c0 + step].reshape(-1, n); wa = WA[:, c0:c0 + step].reshape(-1, n)
        ib = IB[:, c0:c0 + step].reshape(-1, n); wb = WB[:, c0:c0 + step].reshape(-1, n); r = len(ia)
        tot = _lcs_rows(np.concatenate([ia.T, ia.T], axis=1), np.concatenate([wa.T, wa.T], axis=1),
                        np.concatenate([ib.T, ib[:, ::-1].T], axis=1), np.concatenate([wb.T, wb[:, ::-1].T], axis=1))
        out[:, c0:c0 + r // P] = np.maximum(tot[:r], tot[r:]).reshape(P, r // P) / den[:, None]
    return out


class _Group:
    """the prepared structures of one group and its pairs: label codes, weights, padded to the longest structure"""
    def __init__(self, S, pairs):
        code = {}; self.S = S; self.K = len(S); self.n = [len(s['labs']) for s in S]; self.nmax = max(self.n) if S else 0
        self.codes = [np.array([code.setdefault(x, len(code)) for x in s['labs']], dtype=np.int64) for s in S]
        self.w = [s['w'] for s in S]
        self.pi = np.array([p[0] for p in pairs], dtype=np.int64); self.pj = np.array([p[1] for p in pairs], dtype=np.int64)
        ws = np.array([float(w.sum()) for w in self.w]) if S else np.zeros(0)
        self.den = ws[self.pi] + ws[self.pj] if len(pairs) else np.zeros(0)

    def padded(self, perms):
        D = perms[0].shape[0]; LA = np.full((self.K, D, self.nmax), -1, np.int64); WA = np.zeros((self.K, D, self.nmax))
        for k in range(self.K):
            LA[k, :, :self.n[k]] = self.codes[k][perms[k]]; WA[k, :, :self.n[k]] = self.w[k][perms[k]]
        return LA, WA

    def roi(self, perms):
        """ROI_g of every pair in every replicate (pairs x D). perms: per structure, D permutations of its components (D x n_k)"""
        LA, WA = self.padded(perms); D = LA.shape[1]; P = len(self.pi); out = np.empty((P, D)); step = max(1, ROWS_MAX // (2 * max(1, P)))
        for c0 in range(0, D, step):
            ib = LA[self.pj, c0:c0 + step]; ib[ib == -1] = -2
            out[:, c0:c0 + step] = _roi_rows(LA[self.pi, c0:c0 + step], WA[self.pi, c0:c0 + step], ib, WA[self.pj, c0:c0 + step], self.den)
        return out

    def identity(self): return [np.arange(n, dtype=np.int64)[None, :] for n in self.n]


def _prep(s, cluster=None):
    toks = s['tokens']; sid = str(s['structure_id']); loc = str(s.get('locus_id', sid))
    return dict(id=sid, locus=loc, cluster=loc if cluster is None else str(cluster), labs=[str(t[0]) for t in toks],
                sg=np.array([int(t[1]) for t in toks], dtype=np.int64), w=np.array([max(1, t[2]) for t in toks], float), tokens=toks)


def min_labels(null_mode=None): return MIN_DISTINCT_LABELS.get(null_mode or NULL_MODE, 3)


_TABS = {}


def _perm_table(n):
    if n not in _TABS: _TABS[n] = np.array(list(itertools.permutations(range(n))), dtype=np.int64).reshape(-1, n)
    return _TABS[n]


def _adj_class(codes, sg, perms):
    """adjacency class of each order (rows of perms) of one structure: 0 = no two equal labels side by side (what a collapsed token
    path looks like); 1 = equal labels side by side, but only on opposite strands; 2 = an equal label AND strand side by side"""
    L = codes[perms]; eq = L[:, 1:] == L[:, :-1]
    if not eq.any(): return np.zeros(len(perms), np.int8)
    S = sg[perms]; es = eq & (S[:, 1:] == S[:, :-1])
    return np.where(es.any(axis=1), 2, np.where(eq.any(axis=1), 1, 0)).astype(np.int8)


class _Class0:
    """uniform draws among the orders of a multiset of labels with NO two equal neighbours (adjacency class 0), for a structure too
    long to list its orders. W[state, l] = number of such label sequences that use exactly the labels left in `state` (counts per
    label, mixed-radix code) and start with l; a sequence is drawn label by label with probability W / sum of W over the labels other
    than the previous one, then the tokens of each label are put on its positions in random order (every order of the class has the
    same probability). The counts are whole numbers below 2**53 for the sizes used here, exact in float64."""
    def __init__(self, codes):
        self.codes = codes; self.n = n = len(codes); L = int(codes.max()) + 1; c = np.bincount(codes, minlength=L); radix = c + 1
        self.stride = np.concatenate(([1], np.cumprod(radix[:-1]))).astype(np.int64); M = int(np.prod(radix)); a = np.arange(M)
        cv = np.stack([(a // self.stride[l]) % radix[l] for l in range(L)], axis=1); tot = cv.sum(axis=1)
        W = np.zeros((M, L)); S = np.zeros(M); S[0] = 1.0
        for t in range(1, n + 1):
            st = np.nonzero(tot == t)[0]
            for l in range(L):
                x = st[cv[st, l] > 0]; W[x, l] = S[x - self.stride[l]] - W[x - self.stride[l], l]
            S[st] = W[st].sum(axis=1)
        self.W = W; self.L = L; self.full = M - 1; self.tok = [np.nonzero(codes == l)[0] for l in range(L)]
        self.n_seq = int(round(S[M - 1])); self.count = self.n_seq * int(np.prod([math.factorial(int(x)) for x in c]))

    def table(self):
        """every order of the class (rows = permutations of the components); only called when their number is small (count <= EXACT_MAX_JOINT)"""
        n, L = self.n, self.L; seqs = []

        def rec(s, prev, pre):
            if len(pre) == n: seqs.append(pre); return
            for l in range(L):
                if l != prev and self.W[s, l] > 0: rec(s - int(self.stride[l]), l, pre + (l,))
        rec(self.full, -1, ()); seqs = np.array(seqs, dtype=np.int64).reshape(-1, n); out = []
        for combo in itertools.product(*[list(itertools.permutations(t.tolist())) for t in self.tok]):
            P = np.empty_like(seqs)
            for l in range(L):
                rows, cols = np.nonzero(seqs == l); P[rows, cols] = np.tile(np.array(combo[l], dtype=np.int64), len(seqs))
            out.append(P)
        return np.concatenate(out)

    def draw(self, rng, D):
        n, L = self.n, self.L; U = 1.0 - rng.random((D, n)); K = rng.random((D, n)); s = np.full(D, self.full, np.int64); ar = np.arange(D)
        seq = np.empty((D, n), np.int64); prev = None
        for pos in range(n):
            w = self.W[s]
            if prev is not None: w[ar, prev] = 0.0
            cum = w.cumsum(axis=1); l = (cum < (U[:, pos] * cum[:, -1])[:, None]).sum(axis=1)
            seq[:, pos] = l; s = s - self.stride[l]; prev = l
        perm = np.empty((D, n), np.int64)
        for l in range(L):
            tl = self.tok[l]; rows, cols = np.nonzero(seq == l)
            perm[rows, cols] = tl[K[:, tl].argsort(axis=1)].ravel() if len(tl) > 1 else tl[0]
        return perm


class _Orders:
    """the orders one structure can take in the null. NULL_MODE 'free': every permutation of its components. 'adjacency': the
    permutations of the adjacency class of the observed order (_adj_class), uniformly: a token path with no two equal neighbours is
    compared with orders that have none either. n <= TABLE_MAX_N: the orders are listed; above: rejection sampling."""
    def __init__(self, s, mode=None):
        mode = mode or NULL_MODE; self.n = n = len(s['labs']); code = {}
        self.codes = np.array([code.setdefault(x, len(code)) for x in s['labs']], dtype=np.int64); self.sg = s['sg']
        self.free = mode == 'free' or len(code) == n; self.tab = None; self.note = ''; self.c0 = None
        self.target = 0 if self.free else int(_adj_class(self.codes, self.sg, np.arange(n)[None, :])[0])
        same = int(np.prod([math.factorial(int(x)) for x in np.bincount(self.codes)]))      # orders that give the same sequence of labels
        if self.free: self.count = math.factorial(n)
        elif n <= TABLE_MAX_N:
            t = _perm_table(n); self.tab = t[_adj_class(self.codes, self.sg, t) == self.target]; self.count = len(self.tab)
        elif self.target == 0: self.c0 = _Class0(self.codes); self.count = self.c0.count
        else: self.count = None                                # classes 1 and 2 of a long structure: rejection sampling, not counted
        # distinct label sequences among the orders (classes 1 and 2 depend on the strands as well: counted from the list)
        self.n_label_orders = (None if self.count is None else self.count // same if (self.free or self.target == 0)
                               else len(np.unique(self.codes[self.tab], axis=0)))

    def table(self):
        if self.free: return _perm_table(self.n)
        if self.tab is None and self.c0 is not None: self.tab = self.c0.table()
        return self.tab

    def draw(self, rng, D):
        n = self.n
        if self.free: return rng.random((D, n)).argsort(axis=1)
        if self.tab is not None: return self.tab[rng.integers(0, len(self.tab), size=D)]
        if self.c0 is not None: return self.c0.draw(rng, D)
        self.note = ''                                         # the note belongs to THIS call (the object is shared between groups)
        out = []; got = 0; tries = 0; batch = max(256, 4 * D)
        while got < D and tries < REJ_MAX_TRIES:
            p = rng.random((batch, n)).argsort(axis=1); k = p[_adj_class(self.codes, self.sg, p) == self.target]
            out.append(k); got += len(k); tries += batch
            batch = int(min(100_000, max(256, 1.5 * (D - got) * tries / max(got, 0.5))))
        P = np.concatenate(out)[:D] if got else np.zeros((0, n), np.int64)
        if len(P) < D:                                         # too few orders of the class found: the observed order and the found ones, drawn again
            self.note = f'rejection sampler found {len(P)} of {D} orders of the adjacency class in {tries} permutations: drawn with repeats (observed order included)'
            pool = np.concatenate([np.arange(n)[None, :], P]); P = np.concatenate([P, pool[rng.integers(0, len(pool), size=D - len(P))]])
        return P


_ORD = {}


def _orders(s, mode=None):
    """_Orders of a structure, kept for structures with the same labels and strands in the same order (copies of one order share it)"""
    k = (tuple(s['labs']), tuple(s['sg'].tolist()), mode or NULL_MODE)
    if k not in _ORD:
        if len(_ORD) > 512: _ORD.clear()
        _ORD[k] = _Orders(s, mode)
    return _ORD[k]


def _pairs(S, same_cluster_excluded):
    return [(i, j) for i, j in itertools.combinations(range(len(S)), 2) if not (same_cluster_excluded and S[i]['cluster'] == S[j]['cluster'])]


def group_statistic(structures, pair_filter=None):
    """observed group statistic. structures: [dict(structure_id, locus_id, tokens)]; pair_filter(a, b) -> bool chooses the pairs
    (None: every pair). Returns dict(statistic = mean ROI_g over the pairs (NaN without a pair), n_pairs, pairs [(id a, id b)],
    values (ROI_g per pair), per_structure {id: (mean, min, max, partners)})."""
    S = sorted((_prep(s) for s in structures), key=lambda x: x['id'])
    by = {str(s['structure_id']): s for s in structures}
    pairs = [(i, j) for i, j in itertools.combinations(range(len(S)), 2) if pair_filter is None or pair_filter(by[S[i]['id']], by[S[j]['id']])]
    return _observed(S, pairs)[1]


def _observed(S, pairs):
    G = _Group(S, pairs)
    if not pairs: return G, dict(statistic=float('nan'), n_pairs=0, pairs=[], values=np.zeros(0), per_structure={})
    v = G.roi(G.identity())[:, 0]; per = {}
    for k, s in enumerate(S):
        x = v[(G.pi == k) | (G.pj == k)]
        if len(x): per[s['id']] = (float(x.mean()), float(x.min()), float(x.max()), int(len(x)))
    return G, dict(statistic=float(v.mean()), n_pairs=len(pairs), pairs=[(S[i]['id'], S[j]['id']) for i, j in pairs], values=v, per_structure=per)


def _joint_orders(counts, limit):
    """product of the numbers of orders of the structures; None when above the limit or when a count is not known"""
    t = 1
    for c in counts:
        if c is None: return None
        t *= int(c)
        if t > limit: return None
    return t


def _p_from_draws(obs, vals, h):
    """P, empirical P, how, floor of a Monte-Carlo test (the rule of rec03.state_row)"""
    n = len(vals); pe = (1 + h) / (1 + n); p, how, fl = pe, 'empirical', 1.0 / (1 + n)
    if C.TAIL_ON and h < C.H_STOP:
        tp = C.tail_p(obs, np.sort(np.asarray(vals))[::-1][:C.TAIL_KEEP], n)
        # author decision 2.2 (2026-11-29 evening): no call on an extrapolated tail alone. The group P is the empirical value (valid, floor
        # 1 / (1 + draws)); the fitted tail P is REPORTED inside P_how. order_groups_tail_decides = true restores the reading of the day.
        if tp is not None and TAIL_DECIDES: p, how, fl = tp[0], f'exp_tail(n_exc={tp[1]})', C.TAIL_FLOOR_FACTOR / (1 + n)
        elif tp is not None: how = f'empirical_at_floor(tail P {tp[0]:.3g} reported, not used)'
        else: how = 'empirical_unresolved'
    return p, pe, how, fl


def group_test(structures, key, cluster_ids=None, rounds=C.ROUNDS, exact=None, h_stop=None, max_structures=None, null_mode=None):
    """the group-level order test of one group.
    structures  [dict(structure_id, locus_id, tokens)]; key = the name of the group (seeds); cluster_ids (one per structure, optional):
                pairs of structures with the same cluster id are not formed (across_locus: the locus). None: every pair (within_locus).
    exact       None = the EXACT_ON setting; False forces Monte-Carlo.  h_stop: exceedances that stop the draws (default C.H_STOP).
    Returns a dict of plain values: statistic, null_mean, null_sd, excess, P, P_emp, P_how, p_floor, p_attainable_min, n_draws,
    n_joint_orders, null_degenerate, tested, not_tested_reason, observed, n_structures, n_structures_total, n_independent_loci, n_pairs,
    components_min / median / max, members [one dict per structure]. The result does not depend on the order of the structures."""
    key = str(key); h_stop = C.H_STOP if h_stop is None else h_stop; exact = EXACT_ON if exact is None else exact
    max_structures = GROUP_MAX_STRUCTURES if max_structures is None else max_structures
    A = sorted((_prep(s, None if cluster_ids is None else cluster_ids[i]) for i, s in enumerate(structures)), key=lambda x: x['id'])
    why = {}; ML = min_labels(null_mode)
    for s in A:
        if len(s['labs']) < 2: why[s['id']] = 'fewer than 2 components'
        elif len(set(s['labs'])) < ML: why[s['id']] = f'fewer than {ML} distinct labels: its order cannot be permuted meaningfully'
    ok = [s for s in A if s['id'] not in why]; n_total = len(ok)
    if len(ok) > max_structures:
        keep = set(C.rng_for('rec07subset', key).choice(len(ok), size=max_structures, replace=False).tolist())
        for k, s in enumerate(ok):
            if k not in keep: why[s['id']] = f'not in the seeded subset of {max_structures} structures (cost cap GROUP_MAX_STRUCTURES)'
        ok = [s for k, s in enumerate(ok) if k in keep]
    S = ok; pairs = _pairs(S, cluster_ids is not None); G, O = _observed(S, pairs); nc = [len(s['labs']) for s in S]
    out = dict(key=key, n_structures=len(S), n_structures_total=n_total, n_structures_listed=len(A), n_independent_loci=len(set(s['locus'] for s in S)), n_pairs=len(pairs),
               components_min=min(nc) if nc else None, components_median=float(np.median(nc)) if nc else None, components_max=max(nc) if nc else None,
               statistic=None, null_mean=None, null_sd=None, excess=None, P=None, P_emp=None, P_how='', p_floor=None, p_attainable_min=None, n_draws=0, n_joint_orders='',
               null_degenerate=False, tested=False, not_tested_reason='', observed='no', null_mode=null_mode or NULL_MODE, null_note='')
    members = []
    for s in A:
        m, lo, hi, k = O['per_structure'].get(s['id'], (None, None, None, 0))
        members.append(dict(locus_id=s['locus'], structure_id=s['id'], n_components=len(s['labs']), labels=';'.join(s['labs']), in_test='no' if s['id'] in why else 'yes',
                            not_in_test_reason=why.get(s['id'], ''), n_partners=k, mean_ROI_g_to_members=m, min_ROI_g_to_members=lo, max_ROI_g_to_members=hi))
    out['members'] = members
    if not pairs:
        out['not_tested_reason'] = (f'{len(S)} structure(s) can enter the test ({len(A) - n_total} of {len(A)} with fewer than {ML} distinct labels): no pair'
                                    if len(S) < 2 else 'no pair of structures from different loci')
        return C.cp_value(out)
    obs = O['statistic']; out['statistic'] = obs
    prep = {s['id']: T.prep(s['tokens']) for s in S}
    for i, j in pairs:                                       # observed (a count, no test): a pair with at least 2 aligned components
        r = T3.pair_indices(prep[S[i]['id']], prep[S[j]['id']])
        if r is not None and r['n_aligned'] >= 2: out['observed'] = 'yes'; break
    OR = [_orders(s, null_mode) for s in S]; cnt = [o.count for o in OR]; notes = set()
    orders = _joint_orders(cnt, EXACT_MAX_JOINT) if exact else None
    if orders is not None:
        tabs = [o.table() for o in OR]
        ix = np.unravel_index(np.arange(orders), [len(t) for t in tabs])
        vals = G.roi([t[i] for t, i in zip(tabs, ix)]).mean(axis=0)
        h = int((vals >= obs - TIE).sum()); p = pe = h / orders; how = f'exact(n_joint_orders={orders})'; fl = 1.0 / orders
        out['p_attainable_min'] = float((vals >= vals.max() - TIE).sum() / orders); out['n_joint_orders'] = str(orders)
    else:
        vals = []; h = 0; done = 0; stop = False
        for ri, cap in enumerate(rounds):
            D = cap - done
            if D <= 0: continue
            perms = []
            for s, o in zip(S, OR):
                perms.append(o.draw(C.rng_for('rec07', key, s['id'], ri), D))
                if o.note: notes.add(o.note)
            c0 = 0; ci = 0
            while c0 < D:
                c1 = min(D, c0 + MC_CHUNK[min(ci, len(MC_CHUNK) - 1)]); ci += 1
                v = G.roi([p_[c0:c1] for p_ in perms]).mean(axis=0); cs = h + np.cumsum(v >= obs - TIE); hit = np.nonzero(cs >= h_stop)[0]
                if len(hit): vals.extend(v[:hit[0] + 1].tolist()); h = int(cs[hit[0]]); stop = True; break
                vals.extend(v.tolist()); h = int(cs[-1]); c0 = c1
            done = cap
            if stop: break
        vals = np.asarray(vals); p, pe, how, fl = _p_from_draws(obs, vals, h)
        t = _joint_orders(cnt, 10 ** 15); out['n_joint_orders'] = 'not counted' if any(c is None for c in cnt) else (str(t) if t is not None else '>1e15')
    out['null_note'] = '; '.join(sorted(notes))
    deg = bool((np.abs(vals - obs) < TIE).all())
    out.update(null_mean=float(vals.mean()), null_sd=float(vals.std()), excess=float(obs - vals.mean()), P=float(p), P_emp=float(pe), P_how=how, p_floor=float(fl),
               n_draws=int(len(vals)), null_degenerate=deg, tested=not deg)
    if deg: out['not_tested_reason'] = 'null degenerate: every permuted replicate gives the observed value (order cannot be distinguished from composition)'
    return C.cp_value(out)


def pairwise_tests(structures, key, cluster_ids=None, rounds=C.ROUNDS, null_mode=None):
    """the UNGROUPED reading of the same structures: each pair alone, null = the components of B permuted (the same orders as in the
    group test: _Orders), A fixed; exact when B has <= EXACT_MAX_JOINT orders, else rounds[0] draws and rounds[-1] for the pairs not
    resolved, tail P as in the group test. Seeds by (key, pair, round).
    Returns [dict(a, b, ROI_g, P, P_how, p_floor, n_draws)] in sorted pair order."""
    A = sorted((_prep(s, None if cluster_ids is None else cluster_ids[i]) for i, s in enumerate(structures)), key=lambda x: x['id'])
    S = [s for s in A if len(s['labs']) >= 2 and len(set(s['labs'])) >= min_labels(null_mode)]
    pairs = _pairs(S, cluster_ids is not None)
    if not pairs: return []
    G = _Group(S, pairs); obs = G.roi(G.identity())[:, 0]; nm = G.nmax; res = [None] * len(pairs)
    LA, WA = G.padded(G.identity()); LA = LA[:, 0]; WA = WA[:, 0]

    def values(idx, perms):
        """ROI_g of the pairs idx (A fixed) against the permutations of their B (len(idx) x D x n_B)"""
        D = perms.shape[1]; pi = G.pi[idx]; pj = G.pj[idx]; nB = perms.shape[2]
        IB = np.full((len(idx), D, nm), -2, np.int64); WB = np.zeros((len(idx), D, nm))
        for r, j in enumerate(pj): IB[r, :, :nB] = G.codes[j][perms[r]]; WB[r, :, :nB] = G.w[j][perms[r]]
        IA = np.broadcast_to(LA[pi][:, None, :], (len(idx), D, nm)); WA_ = np.broadcast_to(WA[pi][:, None, :], (len(idx), D, nm))
        return _roi_rows(IA, WA_, IB, WB, G.den[idx])

    for jB in sorted(set(G.pj.tolist())):                       # the pairs that have the same B share its list of orders
        idx = np.array([k for k in range(len(pairs)) if G.pj[k] == jB]); o = _orders(S[jB], null_mode)
        if EXACT_ON and o.count is not None and o.count <= EXACT_MAX_JOINT and (o.free or o.n <= TABLE_MAX_N):
            tab = o.table(); v = values(idx, np.broadcast_to(tab[None], (len(idx),) + tab.shape))
            h = (v >= obs[idx, None] - TIE).sum(axis=1)
            for r, k in enumerate(idx): res[k] = dict(P=float(h[r] / len(tab)), P_how=f'exact(n_orders={len(tab)})', p_floor=1.0 / len(tab), n_draws=len(tab))
            continue
        act = idx; H = {int(k): 0 for k in idx}; V = {int(k): [] for k in idx}; done = 0
        for ri, cap in enumerate(rounds):
            D = cap - done
            if D <= 0 or not len(act): continue
            # one generator per (group key, B, round): the pairs still open take consecutive blocks of its draws, in sorted order of A
            perms = o.draw(C.rng_for('rec07pair', key, S[jB]['id'], ri), D * len(act)).reshape(len(act), D, -1)
            v = values(act, perms)
            for r, k in enumerate(act): V[int(k)].extend(v[r].tolist()); H[int(k)] += int((v[r] >= obs[k] - TIE).sum())
            act = np.array([k for k in act if H[int(k)] < C.H_STOP], dtype=np.int64); done = cap
        for k in idx:
            p, pe, how, fl = _p_from_draws(float(obs[k]), np.asarray(V[int(k)]), H[int(k)])
            res[k] = dict(P=float(p), P_how=how, p_floor=float(fl), n_draws=len(V[int(k)]))
    return [dict(a=S[i]['id'], b=S[j]['id'], ROI_g=float(obs[k]), **res[k]) for k, (i, j) in enumerate(pairs)]


# ------------------------------------------------------------------------------------------------ groups from the run
def across_locus_groups(tok, loci):
    """{group_id: [structure dicts]}: whole loci of GROUP_MIN_COMPONENTS .. GROUP_MAX_COMPONENTS components, grouped by genome x
    dominant_family of the loci table (never by the order pattern). Loci without a dominant family are in no group. Groups with fewer
    than GROUP_MIN_LOCI loci are not returned."""
    L = loci.set_index('locus_id') if 'locus_id' in loci.columns else loci
    sp = (L['species'] if 'species' in L.columns else L['genome']).to_dict(); fam = L['dominant_family'].to_dict() if 'dominant_family' in L.columns else {}
    G = {}
    for lid in sorted(tok, key=str):
        t = tok[lid]; f = fam.get(lid)
        if lid not in sp or not (GROUP_MIN_COMPONENTS <= len(t) <= GROUP_MAX_COMPONENTS) or f is None or f != f or str(f).strip() == '': continue
        G.setdefault(f'{sp[lid]}|{f}', []).append(dict(structure_id=str(lid), locus_id=str(lid), scope=str(sp[lid]), tokens=t))
    return {g: s for g, s in sorted(G.items()) if len(s) >= GROUP_MIN_LOCI}


def within_locus_groups(tok, units_table, loci=None):
    """{locus_id: [structure dicts]}: the token path of each locus cut into one structure per unit of the units table (locus_id,
    unit_id, start0, end; 0-based half-open; a token goes to the unit that holds its midpoint). Structures outside
    GROUP_MIN_COMPONENTS .. GROUP_MAX_COMPONENTS components are left out; a locus needs >= GROUP_MIN_UNITS structures."""
    sp = {}
    if loci is not None:
        L = loci.set_index('locus_id') if 'locus_id' in loci.columns else loci
        sp = (L['species'] if 'species' in L.columns else L['genome']).to_dict()
    G = {}
    for lid, u in units_table.sort_values(['locus_id', 'start0', 'end']).groupby('locus_id', sort=True):
        if lid not in tok: continue
        toks = tok[lid]; mid = np.array([(t[3] + t[4]) / 2.0 for t in toks]); out = []
        for r in u.itertuples():
            t = [toks[i] for i in np.nonzero((mid >= r.start0) & (mid < r.end))[0]]
            if GROUP_MIN_COMPONENTS <= len(t) <= GROUP_MAX_COMPONENTS:
                out.append(dict(structure_id=f'{lid}#{r.unit_id}', locus_id=str(lid), scope=str(sp.get(lid, getattr(r, 'genome', ''))), tokens=t))
        if len(out) >= GROUP_MIN_UNITS: G[str(lid)] = out
    return G


def _group_job(job):
    stratum, gid, structs = job
    r = group_test(structs, f'{stratum}|{gid}', cluster_ids=[s['locus_id'] for s in structs] if stratum == 'across_locus' else None)
    r.update(group_id=gid, stratum=stratum, scope=structs[0].get('scope', ''), group_definition=GROUP_DEFINITION[stratum], null_definition=NULL_DEFINITION[r['null_mode']])
    return f'{stratum}|{gid}', r


def _no_cp():
    import rec01_profile as _P1
    return _P1._NoCheckpoint()


def _run_units(jobs, keyf, fn, workers, cp, log, what):
    """every job through fn (-> (key, value)); each finished unit saved at once by the parent; saved units are not run again"""
    todo = [j for j in jobs if not cp.done(keyf(j))]; t0 = time.time()
    if len(todo) < len(jobs): log(f'checkpoint: {len(jobs) - len(todo)} of {len(jobs)} {what} already saved, {len(todo)} to run')
    if workers <= 1 or len(todo) <= 1:
        for j in todo:
            k, v = fn(j); cp.save(k, C.cp_value(v))
    else:
        from multiprocessing import Pool
        with Pool(min(workers, len(todo))) as p:
            for k, v in p.imap_unordered(fn, todo, chunksize=1): cp.save(k, C.cp_value(v))
    return [cp.get(keyf(j)) for j in jobs], len(todo), time.time() - t0


def run_groups(groups, workers=1, cp=None, log=print, timing=None):
    """groups: [(stratum, group_id, [structures])]. Checkpoint unit = one group. Returns the list of result dicts (sorted by key)."""
    cp = cp if cp is not None else _no_cp()
    jobs = sorted(groups, key=lambda j: (j[0], str(j[1])))
    res, new, sec = _run_units(jobs, lambda j: f'{j[0]}|{j[1]}', _group_job, workers, cp, log, 'groups')
    if timing is not None: timing.update(groups=len(jobs), groups_new_in_this_call=new, seconds_groups=round(sec, 2))
    return res


# ------------------------------------------------------------------------------------------------ planted groups (controls)
def default_pool(n_labels=120):
    """synthetic label pool of the controls when the run gives none (Zipf-like label frequencies)"""
    p = 1.0 / np.arange(1, n_labels + 1); return [f'CtlF{i:03d}' for i in range(n_labels)], p / p.sum()


def _tokens(labels, strands, bps):
    """tokens WITHOUT collapsing equal neighbours (a planted permutation keeps its multiset of components)"""
    out = []; pos = 0
    for l, s, w in zip(labels, strands, bps): out.append([str(l), int(s), int(w), pos, pos + int(w), 1]); pos += int(w)
    return out


def _bps(n, rng): return list(np.exp(rng.normal(6.5, 1.0, size=n)).astype(int) + 20)


def _base(n, pool, rng):
    """a random locus (rec03._random_locus: 4 labels of the pool, no equal neighbours) with at least CTRL_MIN_LABELS labels and at
    least CTRL_MIN_LABEL_ORDERS label sequences in its null (a base whose order is forced by its composition, e.g. A B A C A, plants
    nothing that an order test could find)"""
    for _ in range(200):
        la, sa, wa = T3._random_locus(n, pool, rng)
        if len(set(la)) < min(CTRL_MIN_LABELS, n): continue
        o = _Orders(dict(labs=[str(x) for x in la], sg=np.array([int(x) for x in sa], dtype=np.int64)))
        if o.n_label_orders is None or o.n_label_orders >= CTRL_MIN_LABEL_ORDERS: break
    return [str(x) for x in la], [int(x) for x in sa], [int(x) for x in wa]


def planted_group(kind, n, n_structures, noise, pool, rng):
    """the structures of one planted group ([dict(structure_id, locus_id, tokens)], each structure its own locus)"""
    out = []
    def add(la, sa, wa): out.append(dict(structure_id=f's{len(out):02d}', locus_id=f's{len(out):02d}', tokens=_tokens(la, sa, wa)))
    if kind in ('POS-group-shared-order', 'POS-group-shared-order-missing-component'):
        la, sa, _ = _base(n, pool, rng)                        # every structure = a copy of one order; own component lengths; noise = labels replaced
        for _ in range(n_structures):
            lb = list(la); sb = list(sa); wb = _bps(n, rng)
            for i in range(n):
                if rng.random() < noise: lb[i] = str(rng.choice(pool[0], p=pool[1]))
            if kind.endswith('missing-component'):
                d = int(rng.integers(0, n)); lb.pop(d); sb.pop(d); wb.pop(d)
            add(lb, sb, wb)
    elif kind == 'NEG-group-composition-only':                 # every structure = an independent permutation of the same multiset
        la, sa, wa = _base(n, pool, rng)
        for _ in range(n_structures):
            o = rng.permutation(n); add([la[i] for i in o], [sa[i] for i in o], [wa[i] for i in o])
    elif kind == 'NEG-group-unrelated':                        # independent random loci
        for _ in range(n_structures): add(*_base(n, pool, rng))
    elif kind == 'NEG-group-one-label-pair':                   # two alternating labels
        ab = [str(x) for x in rng.choice(pool[0], size=2, replace=False, p=pool[1])]
        for _ in range(n_structures):
            k = int(rng.integers(0, 2)); add([ab[(i + k) % 2] for i in range(n)], list(rng.choice([1, -1], size=n, p=[0.7, 0.3])), _bps(n, rng))
    elif kind == 'NEG-group-same-vocabulary':                  # independent random paths over the SAME 4 labels, no equal neighbours
        labs = [str(x) for x in rng.choice(pool[0], size=4, replace=False, p=pool[1])]
        for _ in range(n_structures):
            for _try in range(50):
                seq = [labs[int(rng.integers(0, 4))]]
                while len(seq) < n:
                    x = labs[int(rng.integers(0, 4))]
                    if x != seq[-1]: seq.append(x)
                if len(set(seq)) >= min(CTRL_MIN_LABELS, n): break
            add(seq, list(rng.choice([1, -1], size=n, p=[0.7, 0.3])), _bps(n, rng))
    elif kind == 'NEG-group-alternating-dominant':             # one dominant label at every second position, the others drawn at random between
        labs = [str(x) for x in rng.choice(pool[0], size=4, replace=False, p=pool[1])]
        for _ in range(n_structures):
            add([labs[0] if i % 2 == 0 else labs[1 + int(rng.integers(0, 3))] for i in range(n)], list(rng.choice([1, -1], size=n, p=[0.7, 0.3])), _bps(n, rng))
    else: raise ValueError(kind)
    return out


def ctl_key(job): return 'ordgrp_ctl|' + '|'.join(map(str, job[:5]))


def _ctl_job(job):
    kind, n, ns, noise, rep, pool, rounds, ungrouped = job; key = ctl_key(job)
    S = planted_group(kind, n, ns, noise, pool, C.rng_for('rec07ctl', kind, n, ns, noise, rep))
    r = group_test(S, key, rounds=rounds); r.pop('members'); r.pop('key')
    row = dict(control=kind, n_components=n, n_structures=ns, noise=noise, rep=rep, truth=CTRL[kind])
    row.update({('n_structures_in_test' if k == 'n_structures' else k): v for k, v in r.items()})
    if ungrouped:
        pw = pairwise_tests(S, key, rounds=rounds); P = [x['P'] for x in pw]
        row.update(ungrouped_n_pairs=len(pw), ungrouped_min_P=min(P) if P else None, ungrouped_P_bonferroni=min(1.0, min(P) * len(P)) if P else None,
                   ungrouped_p_floor_min=min(x['p_floor'] for x in pw) if pw else None, ungrouped_pair_P=';'.join(f'{x:.6g}' for x in P))
    return key, row


def control_jobs(n_cell=8, components=CTRL_COMPONENTS, group_sizes=CTRL_GROUP_SIZES, noises=CTRL_NOISE, kinds=None):
    kinds = kinds or [k for k in CTRL if HARD_NEGATIVES or k not in CTRL_ADDED]; jobs = []
    for kind in kinds:
        for n in components:
            if kind.endswith('missing-component') and n < 4: continue
            for ns in group_sizes:
                for noise in (noises if kind == 'POS-group-shared-order' else (0.0,)):
                    for rep in range(n_cell): jobs.append((kind, n, ns, noise, rep))
    return jobs


def controls(pool=None, n_cell=8, components=CTRL_COMPONENTS, group_sizes=CTRL_GROUP_SIZES, noises=CTRL_NOISE, workers=1, log=print, cp=None,
             rounds=C.ROUNDS, ungrouped=True, kinds=None, timing=None):
    """planted groups (checkpoint unit = one planted group). Returns CONTROLS_RAW (one row per planted group, no seconds)."""
    cp = cp if cp is not None else _no_cp(); pool = pool if pool is not None else default_pool()
    pool = ([str(x) for x in pool[0]], np.asarray(pool[1], float))
    jobs = [j + (pool, tuple(rounds), bool(ungrouped)) for j in control_jobs(n_cell, components, group_sizes, noises, kinds)]
    rows, new, sec = _run_units(jobs, ctl_key, _ctl_job, workers, cp, log, 'planted groups')
    log(f'order-group controls: {len(rows)} planted groups, {new} drawn in this call, {sec:.1f} s')
    if timing is not None: timing.update(planted_groups=len(rows), planted_new_in_this_call=new, seconds_controls=round(sec, 2))
    return pd.DataFrame(rows).sort_values(['control', 'n_components', 'n_structures', 'noise', 'rep']).reset_index(drop=True)


def _pair_share_bh(s, thr):
    """share of the pairs of one planted group rejected by BH inside the group at level thr"""
    if not isinstance(s, str) or not s: return 0.0
    P = np.array([float(x) for x in s.split(';')]); return float((C.bh(P) <= thr).mean())


def control_power(D, p_thr=C.ALPHA):
    """power / false-call rate per cell (control x components x structures x noise) at the per-test P threshold p_thr (a number, or a
    dict with the key 'P'), grouped and ungrouped. called = P <= threshold and excess > 0.
    F8c: n_tested = planted groups that could be tested; rate_tested = called / n_tested is the false-call rate of a NEG- cell (an
    untestable planted negative is not a 'not called': 14 of 48 unrelated groups were testable in test G03); rate = called / n stays
    as the recovery of a POS- cell. control_validation reads NEG- cells through rec_common.validate_tested."""
    thr = min(C.ALPHA, float(p_thr.get('P', C.ALPHA) if isinstance(p_thr, dict) else p_thr)); rows = []
    for (kind, n, ns, noise), g in D.groupby(['control', 'n_components', 'n_structures', 'noise']):
        P = pd.to_numeric(g.P, errors='coerce'); ex = pd.to_numeric(g.excess, errors='coerce'); P = P.where(g.tested.astype(bool))
        tested = C.stat_tested(P, g.null_degenerate)          # F8d: the ONE definition of tested (a P and a null that is not degenerate; rec_common.stat_tested)
        called = tested & (P <= thr) & (ex > 0); fl = pd.to_numeric(g.p_floor, errors='coerce'); t = CTRL[kind]
        un = pd.to_numeric(g.ungrouped_P_bonferroni, errors='coerce') if 'ungrouped_P_bonferroni' in g else pd.Series(np.nan, index=g.index)
        cu = un <= thr; has = 'ungrouped_pair_P' in g
        rows.append(dict(control=kind, n_components=n, n_structures=ns, noise=noise, truth=t, n=len(g), n_tested=int(tested.sum()), called=int(called.sum()), rate=round(float(called.mean()), 3), rate_tested=round(float(called.sum()) / int(tested.sum()), 3) if int(tested.sum()) else np.nan,
                         called_ungrouped=int(cu.sum()), rate_ungrouped=round(float(cu.mean()), 3),
                         pair_share_called_bh=round(float(np.mean([_pair_share_bh(s, thr) for s in g.ungrouped_pair_P])), 3) if has else np.nan,
                         p_threshold=thr, p_floor_median=float(fl.median()) if fl.notna().any() else np.nan,
                         n_exact_floor_above_threshold=int((pd.to_numeric(g.p_attainable_min, errors='coerce') > thr).sum()),
                         p_floor_ungrouped_bonferroni_median=float((pd.to_numeric(g.ungrouped_p_floor_min, errors='coerce') * g.ungrouped_n_pairs).median()) if has and g.ungrouped_n_pairs.gt(0).any() else np.nan,
                         n_exact=int(g.P_how.fillna('').astype(str).str.startswith('exact').sum()), n_tail_fit=int(g.P_how.fillna('').astype(str).str.startswith('exp_tail').sum()),
                         n_null_degenerate=int(g.null_degenerate.astype(bool).sum()), ungrouped_rule=UNGROUPED_RULE, control_in_brief='no (added: HARD_NEGATIVES)' if kind in CTRL_ADDED else 'yes',
                         reading='sensitivity (power)' if t == 'POS' else 'false-call rate'))
    return pd.DataFrame(rows)


def control_validation(PW):
    """method validation per cell n_components x n_structures: every POS cell of it (control x noise) alone >= MIN_POWER and every NEG
    control type alone <= MAX_FALSE (evidence_status.validate_frame; nothing is pooled over cells)."""
    rows = []
    for (n, ns), d in PW.groupby(['n_components', 'n_structures']):
        pos = d[d.truth == 'POS']; neg = d[d.truth == 'NEG']
        V = C.validate_tested(pos, neg, 'called', ('control', 'n_components', 'n_structures', 'noise')); mv = V['validation']      # F8c: NEG- cells as called / tested; too few tested = PROVISIONAL
        w = pos.assign(r=pos.called / pos.n).sort_values(['r', 'control', 'noise']).head(1)
        rows.append(dict(n_components=n, n_structures=ns, pos_n=int(pos.n.sum()), pos_called=int(pos.called.sum()), neg_n=int(neg.n.sum()), neg_called=int(neg.called.sum()),
                         neg_tested=V['neg_tested'], neg_cells_too_few_tested='; '.join(V['too_few']),
                         pos_called_ungrouped=int(pos.called_ungrouped.sum()), neg_called_ungrouped=int(neg.called_ungrouped.sum()),
                         weakest_pos_rate=float(w.r.iloc[0]) if len(w) else np.nan, method_validation=mv,
                         weakest_pos_cell='' if not len(w) else f'{w.control.iloc[0]} noise={w.noise.iloc[0]}: {w.r.iloc[0]:.2f}',
                         failing_cells='; '.join(V['failing']) if (mv == 'FAILED_VALIDATION' or V['too_few']) else '', method=METHOD,
                         stated_range=f'planted groups of {ns} structures x {n} components (noise {min(CTRL_NOISE)}-{max(CTRL_NOISE)}, one missing component), read at P <= {d.p_threshold.iloc[0]:.3g}'))
    return pd.DataFrame(rows)


def control_cell(n_components, n_structures, V):
    """the planted cell nearest (log scale) to a group, or None when the group is outside the planted range of either axis"""
    if V is None or not len(V) or n_components is None or n_components != n_components: return None
    cs = sorted(set(V.n_components)); ss = sorted(set(V.n_structures))
    if not (cs[0] <= n_components <= cs[-1]) or not (ss[0] <= n_structures <= ss[-1]): return None
    c = min(cs, key=lambda x: abs(math.log(x) - math.log(n_components))); s = min(ss, key=lambda x: abs(math.log(x) - math.log(n_structures)))
    r = V[(V.n_components == c) & (V.n_structures == s)]
    return r.iloc[0] if len(r) else None


# ------------------------------------------------------------------------------------------------ evidence
EV_COLS = ['group_id', 'stratum', 'scope', 'group_definition', 'n_structures', 'n_structures_total', 'n_independent_loci', 'n_pairs', 'components_min', 'components_median',
           'components_max', 'statistic', 'null_mean', 'null_sd', 'excess', 'P', 'P_emp', 'P_how', 'p_floor', 'p_attainable_min', 'q', 'n_draws', 'n_joint_orders', 'null_degenerate',
           'null_mode', 'null_definition', 'null_note', 'observed', 'evidence_status', 'status_reason', 'method', 'method_validation', 'cell_power', 'control_cell', 'decision_basis', 'rec_version']
MEM_COLS = ['group_id', 'stratum', 'scope', 'locus_id', 'structure_id', 'n_components', 'labels', 'in_test', 'not_in_test_reason', 'n_partners', 'mean_ROI_g_to_members',
            'min_ROI_g_to_members', 'max_ROI_g_to_members', 'group_evidence_status', 'member_status']


def evidence(groups_result, PW=None, V=None):
    """(EVIDENCE_order_groups, ORDER_GROUP_MEMBERS) from the group results. q = BH per stratum x scope over the tested groups.
    passed = q <= ALPHA and excess > 0. Validation and power come from the planted cell nearest to the group (components x number of
    structures); a group outside the planted range is PROVISIONAL with no power cell. The members table carries the group status in a
    column of its own name and the fixed text member_status: a group result never upgrades a member locus."""
    R = [dict(r) for r in groups_result]
    if not R: return pd.DataFrame(columns=EV_COLS), pd.DataFrame(columns=MEM_COLS)
    E = pd.DataFrame([{k: v for k, v in r.items() if k != 'members'} for r in R])
    E['P'] = pd.to_numeric(E.P, errors='coerce'); E.loc[~E.tested.astype(bool), 'P'] = np.nan
    E['q'] = C.bh_by(E, 'P', ['stratum', 'scope'])
    st = []; why = []; mvs = []; cps = []; cells = []; basis = []
    # F8c: a BH family (stratum x scope) that holds a P read from the fitted tail (order_groups_tail_decides = true: NON-DEFAULT) is
    # capped: one tail P moves the BH cut of the whole family, and a tail P is not a valid P value
    tail_fam = set((r['stratum'], r['scope']) for r in E.to_dict('records') if str(r.get('P_how', '')).startswith('exp_tail'))
    for r in E.to_dict('records'):
        cell = control_cell(r['components_median'], r['n_structures'], V)
        mv = cell.method_validation if cell is not None else 'PROVISIONAL'; cpow = float(cell.weakest_pos_rate) if cell is not None and cell.weakest_pos_rate == cell.weakest_pos_rate else None
        tested = bool(r['tested']); passed = bool(tested and r['q'] <= C.ALPHA and r['excess'] > 0)
        tm_ = (r['stratum'], r['scope']) in tail_fam
        s = ES.status(tested, passed, 'PROVISIONAL' if (tm_ and mv == 'VALIDATED') else mv, None if tm_ else cpow)
        cn = f'{int(cell.n_structures)} structures x {int(cell.n_components)} components' if cell is not None else ''
        ctx = (f'method {mv} in the planted cell {cn} (weakest POS- cell recovered at {cpow:.2f})' if cell is not None and cpow is not None
               else 'group outside the planted range of the controls: no power cell, method PROVISIONAL' if cell is None else f'method {mv} in the planted cell {cn}')
        if not tested: txt = r['not_tested_reason'] or 'not tested'
        elif passed: txt = f"group q {r['q']:.3g} <= {C.ALPHA}, statistic above its null by {r['excess']:.3f}; {ctx}"
        else: txt = f"group q {r['q']:.3g}, excess {r['excess']:.3f} (P floor {r['p_floor']:.3g}): not passed; {ctx}"
        if r['stratum'] == 'within_locus': txt += '; copies of one locus (n_independent_loci = 1): the result is about this locus only'
        if tm_ and tested: txt += ('; NON-DEFAULT mode order_groups_tail_decides: this family holds P values read from a fitted exponential tail (an extrapolation, not a valid P value): '
                                    'at most SUPPORTED_PROVISIONAL, no absence stated')
        txt += '; group-level result: no member locus is upgraded by it'
        st.append(s); why.append(txt); mvs.append(mv); cps.append(cpow if cpow is not None else np.nan); cells.append(cn); basis.append('bh_q_tail_mode' if tm_ else 'bh_q_fixed_rounds')
    E['evidence_status'] = st; E['status_reason'] = why; E['method'] = METHOD; E['method_validation'] = mvs; E['cell_power'] = cps; E['control_cell'] = cells; E['decision_basis'] = basis; E['rec_version'] = C.VERSION
    stat = dict(zip(zip(E.stratum, E.group_id), E.evidence_status)); M = []
    for r in R:
        for m in r['members']:
            M.append(dict(m, group_id=r['group_id'], stratum=r['stratum'], scope=r['scope'], group_evidence_status='group: ' + stat[(r['stratum'], r['group_id'])].lower(), member_status=MEMBER_STATUS))
    E = E[EV_COLS].sort_values(['stratum', 'scope', 'group_id']).reset_index(drop=True)
    M = pd.DataFrame(M, columns=MEM_COLS).sort_values(['stratum', 'group_id', 'structure_id']).reset_index(drop=True)
    return E, M


def group_p_threshold(groups_result):
    """the P one more test needs under BH in the strictest family (stratum x scope) of the run; ALPHA when the run has no tested group"""
    fam = {}
    for r in groups_result:
        if r.get('tested') and r.get('P') is not None: fam.setdefault((r['stratum'], r['scope']), []).append(r['P'])
    return min([C.p_threshold_new_test(p) for p in fam.values()] + [C.ALPHA])


# ------------------------------------------------------------------------------------------------ main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', default=C.OUT, help='recurrence folder of the run (reads its TOKENS.pkl, written by rec03_tokens.py)')
    ap.add_argument('--units', default='', help='optional TSV locus_id, unit_id, start0, end (0-based half-open): the within_locus stratum')
    ap.add_argument('--tag', default=''); ap.add_argument('--n-cell', type=int, default=8); ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--quick', action='store_true', help=f'small control grid: components {CTRL_COMPONENTS_QUICK} x structures {CTRL_GROUP_SIZES_QUICK}')
    ap.add_argument('--controls-only', action='store_true', help='planted groups only (no token table, no locus table read)')
    import checkpoint as CK
    CK.add_args(ap)
    a = ap.parse_args(argv); os.makedirs(a.out, exist_ok=True); t0 = time.time(); TM = {}
    code = C.code_md5('rec07_order_groups', 'rec03_tokens', 'mp02_token_indices')
    const = dict(max_components=GROUP_MAX_COMPONENTS, min_loci=GROUP_MIN_LOCI, min_units=GROUP_MIN_UNITS, max_structures=GROUP_MAX_STRUCTURES, min_labels=MIN_DISTINCT_LABELS, null_mode=NULL_MODE,
                 exact=[EXACT_ON, EXACT_MAX_JOINT], hard_negatives=HARD_NEGATIVES)
    groups = []; pool = None; tm5 = 'none'
    if not a.controls_only:
        tp = os.path.join(a.out, 'TOKENS.pkl')
        if not os.path.exists(tp): raise SystemExit(f'rec07_order_groups: no token table ({tp}); run rec03_tokens.py on this folder first, or use --controls-only')
        tok = pd.read_pickle(tp)['tok']; tm5 = C.md5(tp); loci = C.load_loci().set_index('locus_id')
        ga = across_locus_groups(tok, loci); groups += [('across_locus', g, s) for g, s in ga.items()]
        print(f'across_locus: {len(ga)} groups, {sum(len(s) for s in ga.values())} loci of {GROUP_MIN_COMPONENTS}-{GROUP_MAX_COMPONENTS} components', flush=True)
        if a.units:
            U = pd.read_csv(a.units, sep='\t'); gw = within_locus_groups(tok, U, loci); groups += [('within_locus', g, s) for g, s in gw.items()]
            print(f'within_locus: {len(gw)} loci with >= {GROUP_MIN_UNITS} structures from {a.units}', flush=True)
        pools = T3.genome_pools(tok, loci)
        if pools: big = max(sorted(pools), key=lambda k: len(pools[k][0])); pool = pools[big]
    cpg = CK.Checkpoint(a.out, f'rec07_order_groups{a.tag}', fresh=a.fresh or None,
                        params=dict(settings=C.settings_fingerprint(), code=code, const=const, tokens_md5=tm5, units_md5=C.md5(a.units) if a.units else '',
                                    inputs=C.input_fingerprint(fasta=False) if not a.controls_only else {}))
    R = run_groups(groups, workers=a.workers, cp=cpg, timing=TM); cpg.finish()
    p_thr = group_p_threshold(R)
    comps, sizes = (CTRL_COMPONENTS_QUICK, CTRL_GROUP_SIZES_QUICK) if a.quick else (CTRL_COMPONENTS, CTRL_GROUP_SIZES)
    pool = pool if pool is not None else default_pool()
    cpc = CK.Checkpoint(a.out, 'rec07_order_group_controls', fresh=a.fresh or None,
                        params=dict(settings=C.settings_fingerprint(), code=code, const=const, n_cell=a.n_cell, components=list(comps), group_sizes=list(sizes), noise=list(CTRL_NOISE),
                                    pool=[[str(x) for x in pool[0]], [float(x) for x in pool[1]]]))
    D = controls(pool, n_cell=a.n_cell, components=comps, group_sizes=sizes, workers=a.workers, cp=cpc, timing=TM); cpc.finish()
    PW = control_power(D, p_thr); V = control_validation(PW); E, M = evidence(R, PW, V)
    for df, stem in ((E, f'EVIDENCE_order_groups{a.tag}'), (M, f'ORDER_GROUP_MEMBERS{a.tag}'), (D, 'CONTROLS_RAW_order_groups'), (PW, 'CONTROLS_POWER_order_groups'), (V, 'METHOD_VALIDATION_order_groups')):
        C.write_tsv(df, os.path.join(a.out, C.fname(stem)))
    TM.update(seconds_total=round(time.time() - t0, 2), workers=a.workers, n_cell=a.n_cell, quick=bool(a.quick), p_threshold_controls=p_thr, rounds=','.join(map(str, C.ROUNDS)))
    C.write_tsv(pd.DataFrame([TM]), os.path.join(a.out, C.fname(f'TIMING_order_groups{a.tag}')))
    C.run_info(a.out, 'order_groups' + a.tag, tokens_md5=tm5, groups=len(R), planted_groups=len(D), p_threshold_controls=p_thr)
    pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30); pd.set_option('display.max_rows', 500)
    print(PW[['control', 'n_components', 'n_structures', 'noise', 'truth', 'n', 'called', 'rate', 'called_ungrouped', 'rate_ungrouped', 'p_threshold', 'p_floor_median']].to_string(index=False))
    print(V[['n_components', 'n_structures', 'pos_n', 'pos_called', 'neg_n', 'neg_called', 'method_validation', 'weakest_pos_cell', 'failing_cells']].to_string(index=False))
    if len(E): print(E.evidence_status.value_counts().to_string())
    print(f'order groups: {len(R)} groups, {len(D)} planted groups; seconds: groups {TM.get("seconds_groups", 0)}, controls {TM.get("seconds_controls", 0)}, total {TM["seconds_total"]}', flush=True)
    return E, M, PW, V


if __name__ == '__main__':
    main()
