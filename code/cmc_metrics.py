"""cmc_metrics.py (2026-11-29): compound-module conservation, metric core (spec: SatChain_compound_module_conservation_spec_v1.0,
decisions addendum v1.1). Library only: no file is read or written here, no SatChain table is touched.

Question: when homologous compound-repeat modules recur, how much of their internal organisation is kept, and what varies?
A module = ordered interruption elements (E) with simple-repeat tracts between them. Two modules are compared through an accepted
one-to-one correspondence of element OCCURRENCES that was made from sequence alone (match_occurrences: order is never rewarded).

Measurements per module pair (each with numerator and denominator; None = not defined, never 0 or 1 by default):
  M1 composition   S_composition = 2m / (nA + nB)                      shared homologous elements
  M2 order         S_order = concordant pairs / (m(m-1)/2)              PRIMARY: relative order of the shared elements only
  M3 adjacency     S_adjacency = 2C / (E_A + E_B) on evaluable edges    neighbours that stay neighbours (no bridging)
  M4 path          S_LCS = 2 LCS / (nA + nB)                            secondary: mixes loss and order
  M5 spacing       tract length similarity at kept adjacencies          min / max, log2 ratio, absolute difference
  M6 sequence      identity, substitution and indel divergence, coverage of matched elements (edlib global alignment)
  M7 multiplicity  copies of each element group per module
Orientation (addendum v1.1): share of matched elements that keep their relative strand after ONE global normalisation, and a
sign-shuffle test that repeats the normalisation in every permutation.

Coordinates of callers: 0-based half-open. Paths are given in the physical order of the module; orient() turns a module read on the
other strand. usage: imported by cmc_run.py and tests/test_cmc_metrics.py"""
import itertools, math, random
from collections import Counter

NA = None
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')


N_PERM_DEFAULT = 499     # author rule 2026-11-29: no schedule above 499 draws without a stated reason (P floor 0.002); the chain passes its own count (cmc_run.N_PERM)
def rc(s): return s.translate(COMP)[::-1]


def orient(path, strands=None, tracts=None):
    """module read from the other strand: element order reversed, strands flipped, tracts reversed. path = occurrence ids;
    strands = +1 / -1 / None per element; tracts = len(path) - 1 lengths (None = unknown or gap)."""
    p = list(path)[::-1]
    s = None if strands is None else [None if x is None else -x for x in list(strands)[::-1]]
    t = None if tracts is None else list(tracts)[::-1]
    return p, s, t


# ---------------------------------------------------------------- correspondence (sequence only, order never used)
def match_occurrences(weights, min_weight=0.0, tie_eps=1e-9):
    """one-to-one correspondence of element occurrences by maximum total weight.
    weights = {(a_id, b_id): w} for the candidate pairs only (pairs that passed the homology rule of the caller: identity,
    reciprocal coverage, not low-complexity-only). Returns (matches {a: b}, ambiguous set of ids, total weight).
    An id is ambiguous when another assignment of the same total weight (within tie_eps) gives it a different partner or none:
    such pairs must be reported, not silently resolved (spec 5.3)."""
    cand = {k: w for k, w in weights.items() if w is not None and w > min_weight}
    if not cand: return {}, set(), 0.0
    a_ids = sorted({a for a, _ in cand}, key=str); b_ids = sorted({b for _, b in cand}, key=str)
    best, sols = _assign(a_ids, b_ids, cand, tie_eps, cap=2000)
    m = sols[0]; amb = set()
    for s in sols[1:]:
        for a in a_ids:
            if s.get(a) != m.get(a):
                amb.add(a)
                if s.get(a) is not None: amb.add(s[a])
                if m.get(a) is not None: amb.add(m[a])
    return dict(m), amb, best


def optimal_matchings(weights, min_weight=0.0, tie_eps=1e-9, cap=2000):
    """every assignment whose total weight is within tie_eps of the best (at most cap): used to give the RANGE of an order
    score when repeated, indistinguishable elements leave the correspondence open."""
    cand = {k: w for k, w in weights.items() if w is not None and w > min_weight}
    if not cand: return [{}]
    a_ids = sorted({a for a, _ in cand}, key=str); b_ids = sorted({b for _, b in cand}, key=str)
    return _assign(a_ids, b_ids, cand, tie_eps, cap)[1]


def _assign(a_ids, b_ids, cand, tie_eps, cap):
    """exact maximum-weight matching by branch and bound over the candidate pairs (modules hold tens of elements, candidate
    lists are short); returns best weight and all optimal solutions (first = deterministic choice)."""
    opts = {a: sorted(((w, b) for (x, b), w in cand.items() if x == a), key=lambda t: (-t[0], str(t[1]))) for a in a_ids}
    order = sorted(a_ids, key=lambda a: (len(opts[a]), str(a)))
    rest = [0.0] * (len(order) + 1)
    for i in range(len(order) - 1, -1, -1): rest[i] = rest[i + 1] + (opts[order[i]][0][0] if opts[order[i]] else 0.0)
    state = {'best': -1.0, 'sols': []}

    def go(i, used, cur, tot):
        if tot + rest[i] < state['best'] - tie_eps: return
        if i == len(order):
            if tot > state['best'] + tie_eps: state['best'] = tot; state['sols'] = [dict(cur)]
            elif abs(tot - state['best']) <= tie_eps and len(state['sols']) < cap and dict(cur) not in state['sols']: state['sols'].append(dict(cur))
            return
        a = order[i]
        for w, b in opts[a]:
            if b in used: continue
            used.add(b); cur[a] = b; go(i + 1, used, cur, tot + w); used.discard(b); del cur[a]
        go(i + 1, used, cur, tot)                                         # a stays unmatched
    go(0, set(), {}, 0.0)
    return state['best'], state['sols']


def match_fast(path_a, path_b, weights, min_weight=0.0, classes_a=None, classes_b=None):
    """correspondence for real modules (hundreds of occurrences, many identical copies): one maximum-weight assignment
    (scipy), then the copies that cannot be told apart are handled openly instead of by an arbitrary choice.
    classes_x = {id: class}: occurrences of one module with the same class are interchangeable (same element group AND same
    sequence). For every (class of A, class of B) block of matched pairs three pairings are returned:
      'resolved' = only the pairs whose two classes hold ONE matched occurrence each (nothing interchangeable),
      'max'      = interchangeable copies paired in the same physical order (most collinear reading),
      'min'      = interchangeable copies paired in reverse order (least collinear reading).
    All three have the same total weight. Returns (matches dict of the 'max' pairing, resolved dict, min dict, ambiguous ids)."""
    import numpy as np
    from scipy.optimize import linear_sum_assignment
    cand = {k: w for k, w in weights.items() if w is not None and w > min_weight}
    if not cand: return {}, {}, {}, set()
    ia = [a for a in path_a if any(k[0] == a for k in cand)]; ib = [b for b in path_b if any(k[1] == b for k in cand)]
    xa = {a: i for i, a in enumerate(ia)}; xb = {b: i for i, b in enumerate(ib)}
    W = np.zeros((len(ia), len(ib)))
    for (a, b), w in cand.items(): W[xa[a], xb[b]] = w
    r, c = linear_sum_assignment(W, maximize=True)
    pairs = [(ia[i], ib[j]) for i, j in zip(r, c) if W[i, j] > min_weight]
    ca = classes_a or {}; cb = classes_b or {}; pa = {a: i for i, a in enumerate(path_a)}; pb = {b: i for i, b in enumerate(path_b)}
    blocks = {}
    for a, b in pairs: blocks.setdefault((ca.get(a, ('id', a)), cb.get(b, ('id', b))), []).append((a, b))
    na = Counter(ca.get(a, ('id', a)) for a, _ in pairs); nb = Counter(cb.get(b, ('id', b)) for _, b in pairs)
    mx, mn, res, amb = {}, {}, {}, set()
    for (ka, kb), pr in blocks.items():
        sa = sorted((a for a, _ in pr), key=pa.get); sb = sorted((b for _, b in pr), key=pb.get)
        mx.update(zip(sa, sb)); mn.update(zip(sa, sb[::-1]))
        if na[ka] == 1 and nb[kb] == 1: res.update(pr)
        else: amb.update(sa); amb.update(sb)
    return mx, res, mn, amb


# ---------------------------------------------------------------- M1 composition
def composition(n_a, n_b, m):
    d = n_a + n_b
    return {'n_A': n_a, 'n_B': n_b, 'm': m, 'unmatched_A': n_a - m, 'unmatched_B': n_b - m,
            'S_composition': NA if d == 0 else 2 * m / d, 'jaccard_multiset': NA if d - m == 0 else m / (d - m)}


# ---------------------------------------------------------------- M2 relative order of the shared elements
def order(path_a, path_b, matches):
    """concordant = the two matched elements stand in the same relative order in A and in B (both paths already in the
    normalised orientation). Element absence is not penalised here (that is M1)."""
    pos_b = {b: i for i, b in enumerate(path_b)}
    seq = [pos_b[matches[a]] for a in path_a if a in matches and matches[a] in pos_b]
    m = len(seq); n_pairs = m * (m - 1) // 2
    if m < 2: return {'m_order': m, 'N_order_pairs': n_pairs, 'N_concordant': NA, 'N_discordant': NA, 'S_order': NA, 'Kendall_tau': NA}
    conc = n_pairs - _inversions(seq)
    s = conc / n_pairs
    return {'m_order': m, 'N_order_pairs': n_pairs, 'N_concordant': conc, 'N_discordant': n_pairs - conc, 'S_order': s, 'Kendall_tau': 2 * s - 1}


def _inversions(seq):
    """number of pairs i < j with seq[i] > seq[j] (distinct values), merge sort: O(m log m)."""
    if len(seq) < 2: return 0
    mid = len(seq) // 2; a, b = seq[:mid], seq[mid:]; inv = _inversions(a) + _inversions(b); a.sort(); b.sort(); i = 0
    for x in b:
        while i < len(a) and a[i] < x: i += 1
        inv += len(a) - i
    return inv


def order_range(path_a, path_b, weights, min_weight=0.0, tie_eps=1e-9, cap=2000):
    """S_order over every optimal correspondence: (min, max, number of optimal correspondences). min == max when resolved."""
    v = [order(path_a, path_b, m)['S_order'] for m in optimal_matchings(weights, min_weight, tie_eps, cap)]
    v = [x for x in v if x is not NA]
    return (NA, NA, 0) if not v else (min(v), max(v), len(v))


def order_phase_invariant(path_a, path_b, matches):
    """sensitivity for tandem periodic modules whose phase is not anchored: best S_order over the cyclic rotations of B.
    Label it separately; never use it for non-periodic modules."""
    best = NA
    for k in range(max(1, len(path_b))):
        s = order(path_a, list(path_b[k:]) + list(path_b[:k]), matches)['S_order']
        if s is not NA and (best is NA or s > best): best = s
    return best


# ---------------------------------------------------------------- M3 adjacency
def _edges(path): return [(path[i], path[i + 1]) for i in range(len(path) - 1)]


def adjacency(path_a, path_b, matches):
    """directed edges between consecutive elements of the FULL observed path. Evaluable = both ends have a partner. Kept = the
    partners are directly consecutive, same direction, in the other full path (no bridging over unmatched elements).
    Strict form: every observed edge in the denominator (composition and adjacency change together)."""
    inv = {b: a for a, b in matches.items()}
    ea, eb = _edges(path_a), _edges(path_b)
    ev_a = [e for e in ea if e[0] in matches and e[1] in matches]
    ev_b = [e for e in eb if e[0] in inv and e[1] in inv]
    set_b = set(eb)
    kept = [e for e in ev_a if (matches[e[0]], matches[e[1]]) in set_b]
    c = len(kept); d = len(ev_a) + len(ev_b); ds = len(ea) + len(eb)
    return {'E_A': len(ev_a), 'E_B': len(ev_b), 'C_shared_edges': c, 'edges_total_A': len(ea), 'edges_total_B': len(eb),
            'evaluable_edge_fraction': NA if ds == 0 else d / ds, 'S_adjacency': NA if d == 0 else 2 * c / d,
            'S_adjacency_strict': NA if ds == 0 else 2 * c / ds, '_kept_edges_A': kept}


# ---------------------------------------------------------------- M4 joint path (secondary)
def lcs_path(path_a, path_b, matches):
    inv = {b: a for a, b in matches.items()}
    x = list(path_a); y = [inv.get(b, ('B', b)) for b in path_b]          # unmatched ids of B stay distinct from every id of A
    n, k = len(x), len(y)
    if n + k == 0: return {'LCS': 0, 'S_LCS': NA}
    prev = [0] * (k + 1)
    for i in range(1, n + 1):
        cur = [0] * (k + 1)
        for j in range(1, k + 1): cur[j] = prev[j - 1] + 1 if x[i - 1] == y[j - 1] else max(prev[j], cur[j - 1])
        prev = cur
    return {'LCS': prev[k], 'S_LCS': 2 * prev[k] / (n + k)}


# ---------------------------------------------------------------- M5 tracts between kept neighbours
def tract_pair(len_a, len_b):
    """one matched tract. None = unknown or gapped -> every value NA. Two true zero lengths: similarity 1. One zero: 0."""
    if len_a is None or len_b is None: return {'length_A_bp': len_a, 'length_B_bp': len_b, 'absolute_difference_bp': NA, 'log2_length_ratio': NA, 'spacing_similarity': NA}
    sim = 1.0 if len_a == 0 and len_b == 0 else min(len_a, len_b) / max(len_a, len_b)
    return {'length_A_bp': len_a, 'length_B_bp': len_b, 'absolute_difference_bp': abs(len_a - len_b),
            'log2_length_ratio': math.log2(len_b / len_a) if len_a > 0 and len_b > 0 else NA, 'spacing_similarity': sim}


def spacing(path_a, path_b, matches, tracts_a, tracts_b, kept_edges=None):
    """tract after element i = tracts[i] (len(path) - 1 values). Compared only at kept adjacencies (M3)."""
    if kept_edges is None: kept_edges = adjacency(path_a, path_b, matches)['_kept_edges_A']
    ia = {e: i for i, e in enumerate(_edges(path_a))}; ib = {e: i for i, e in enumerate(_edges(path_b))}
    rows = []
    for e in kept_edges:
        r = tract_pair(tracts_a[ia[e]], tracts_b[ib[(matches[e[0]], matches[e[1]])]]); r['edge_A'] = e; rows.append(r)
    sims = sorted(r['spacing_similarity'] for r in rows if r['spacing_similarity'] is not NA)
    return {'n_tracts': len(rows), 'n_tracts_scored': len(sims), 'spacing_similarity_median': _q(sims, .5),
            'spacing_similarity_q25': _q(sims, .25), 'spacing_similarity_q75': _q(sims, .75), '_tracts': rows}


def canonical_motif(m):
    """one name for a motif, its cyclic rotations and their reverse complements ((AC)n = (CA)n = (GT)n = (TG)n)."""
    m = m.upper()
    for p in range(1, len(m) + 1):                                         # reduce to the primitive period
        if len(m) % p == 0 and m[:p] * (len(m) // p) == m: m = m[:p]; break
    c = []
    for s in (m, rc(m)): c += [s[i:] + s[:i] for i in range(len(s))]
    return min(c)


# ---------------------------------------------------------------- M6 sequence of matched elements
def element_alignment(seq_a, seq_b):
    """global alignment (edlib). identity = matches / aligned non-gap columns; substitution divergence = mismatches / aligned
    non-gap columns; indel divergence = indel bases / alignment columns; coverage = aligned non-gap columns / own length."""
    import edlib
    if not seq_a or not seq_b: return {'identity': NA, 'substitution_divergence': NA, 'indel_divergence': NA, 'coverage_A': NA, 'coverage_B': NA, 'aligned_columns': 0}
    r = edlib.align(seq_a.upper(), seq_b.upper(), mode='NW', task='path'); eq = x = gap = 0; num = ''
    for ch in r['cigar']:
        if ch.isdigit(): num += ch; continue
        k = int(num); num = ''
        if ch == '=': eq += k
        elif ch == 'X': x += k
        else: gap += k
    al = eq + x; cols = al + gap
    return {'identity': NA if al == 0 else eq / al, 'substitution_divergence': NA if al == 0 else x / al, 'indel_divergence': gap / cols,
            'coverage_A': al / len(seq_a), 'coverage_B': al / len(seq_b), 'aligned_columns': cols}


def sequence(matches, seqs_a, seqs_b):
    rows = []
    for a, b in matches.items():
        if a in seqs_a and b in seqs_b: r = element_alignment(seqs_a[a], seqs_b[b]); r['a'] = a; r['b'] = b; rows.append(r)
    idv = sorted(r['identity'] for r in rows if r['identity'] is not NA)
    return {'n_elements_aligned': len(rows), 'identity_median': _q(idv, .5), 'identity_q25': _q(idv, .25), 'identity_q75': _q(idv, .75), '_elements': rows}


# ---------------------------------------------------------------- M7 multiplicity
def multiplicity(groups_a, groups_b):
    """groups_x = element group (sequence-supported family) of each occurrence of the module, in any order. Differences are
    copy-count differences, not gains or losses (no polarisation here)."""
    ca, cb = Counter(groups_a), Counter(groups_b)
    return [{'element_group': g, 'count_A': ca.get(g, 0), 'count_B': cb.get(g, 0), 'difference_B_minus_A': cb.get(g, 0) - ca.get(g, 0)} for g in sorted(set(ca) | set(cb), key=str)]


# ---------------------------------------------------------------- orientation (addendum v1.1)
def orientation(path_a, strands_a, path_b, strands_b, matches, global_flip=None):
    """relative strand of each matched pair = strand_A * strand_B (+1 same, -1 opposite); None strands (palindromic or
    ambiguous elements) are left out. ONE global normalisation: global_flip = +1 / -1 from independent sequence evidence, or
    None -> the majority relative strand (then the same choice must be repeated in every permutation: orientation_test does).
    Returns the share of evaluable pairs that agree with the normalisation."""
    sa = dict(zip(path_a, strands_a)); sb = dict(zip(path_b, strands_b))
    rel = [sa[a] * sb[b] for a, b in matches.items() if sa.get(a) is not None and sb.get(b) is not None]
    return _orient_share(rel, global_flip)


def _orient_share(rel, global_flip=None):
    n = len(rel)
    if n == 0: return {'n_oriented_pairs': 0, 'global_flip': global_flip, 'n_concordant_orientation': NA, 'S_orientation': NA, 'flip_from': 'none'}
    plus = sum(1 for x in rel if x > 0)
    if global_flip is None: flip = 1 if plus * 2 >= n else -1; src = 'majority'
    else: flip = global_flip; src = 'given'
    c = plus if flip > 0 else n - plus
    return {'n_oriented_pairs': n, 'global_flip': flip, 'n_concordant_orientation': c, 'S_orientation': c / n, 'flip_from': src}


def orientation_test(strata, n_perm=N_PERM_DEFAULT, seed=1, global_flip=None):
    """is the relative orientation of matched elements more uniform than when strands are exchangeable?
    strata = list of (strands_A, strands_B): the +1 / -1 strands of the matched pairs of ONE exchangeability unit (same element
    family, same locus / species / motif stratum), in pair order. Pass one module pair or one locus-level pool per call, so
    that pairs sharing occurrences are not counted as independent.
    Null: inside each stratum the B strands are shuffled among the pairs (element composition, module boundaries and the
    strand frequencies of both modules are kept); the global normalisation is repeated in every permutation when
    global_flip is None. If no stratum holds both strands on the shuffled side, nothing can vary: informative = 0, P = NA.
    Returns S_orientation, null mean, empirical P = (1 + #null >= observed) / (B + 1), fixed seed."""
    st = [([a for a, b in zip(sa, sb) if a is not None and b is not None], [b for a, b in zip(sa, sb) if a is not None and b is not None]) for sa, sb in strata]
    rel = [a * b for sa, sb in st for a, b in zip(sa, sb)]
    obs = _orient_share(rel, global_flip)['S_orientation']
    informative = int(any(len(set(sb)) > 1 for _, sb in st))
    if obs is NA or not informative: return {'S_orientation': obs, 'null_mean': NA, 'P_empirical': NA, 'n_perm': 0, 'informative': 0, 'seed': seed, 'n_signs': len(rel)}
    rng = random.Random(seed); ge = 0; tot = 0.0
    for _ in range(n_perm):
        perm = []
        for sa, sb in st:
            x = list(sb); rng.shuffle(x); perm += [a * b for a, b in zip(sa, x)]
        s = _orient_share(perm, global_flip)['S_orientation']; tot += s; ge += s >= obs - 1e-12
    return {'S_orientation': obs, 'null_mean': tot / n_perm, 'P_empirical': (1 + ge) / (n_perm + 1), 'n_perm': n_perm,
            'informative': 1, 'seed': seed, 'n_signs': len(rel)}


# ---------------------------------------------------------------- order against shuffled order (secondary control, spec 9)
def order_permutation_test(path_a, path_b, matches, n_perm=N_PERM_DEFAULT, seed=1):
    """composition kept, element order of B shuffled: P that S_order is at least the observed one. Secondary control only; the
    measurement of conservation is S_order itself."""
    obs = order(path_a, path_b, matches)['S_order']
    if obs is NA: return {'S_order': NA, 'null_mean': NA, 'P_empirical': NA, 'n_perm': 0, 'seed': seed}
    rng = random.Random(seed); pb = list(path_b); ge = 0; tot = 0.0
    for _ in range(n_perm):
        rng.shuffle(pb); s = order(path_a, pb, matches)['S_order']; tot += s; ge += s >= obs - 1e-12
    return {'S_order': obs, 'null_mean': tot / n_perm, 'P_empirical': (1 + ge) / (n_perm + 1), 'n_perm': n_perm, 'seed': seed}


# ---------------------------------------------------------------- physical scale of a comparison
def stratum(a, b):
    """a, b = dicts with species, haplotype, chrom, array_id. Mutually exclusive classes (spec 8)."""
    if a['species'] != b['species']: return 'between_species'
    if a['chrom'] != b['chrom'] or a.get('haplotype') != b.get('haplotype'): return 'between_chromosomes'
    return 'within_array' if a['array_id'] == b['array_id'] else 'between_arrays_same_chromosome'


# ---------------------------------------------------------------- one module pair, every measurement
def compare_modules(A, B, matches, ambiguous=()):
    """A, B = dicts: path (occurrence ids in normalised orientation), optional strands, tracts, seqs {id: sequence},
    groups {id: element group}, meta (for stratum). matches = {a_id: b_id}. Returns one flat record; keys starting with '_'
    hold the per-edge and per-element rows."""
    pa, pb = list(A['path']), list(B['path'])
    m = {a: b for a, b in matches.items() if a in set(pa) and b in set(pb)}
    r = {}
    r.update(composition(len(pa), len(pb), len(m)))
    r.update(order(pa, pb, m))
    adj = adjacency(pa, pb, m); r.update(adj)
    r.update(lcs_path(pa, pb, m))
    if A.get('tracts') is not None and B.get('tracts') is not None: r.update(spacing(pa, pb, m, A['tracts'], B['tracts'], adj['_kept_edges_A']))
    if A.get('seqs') and B.get('seqs'): r.update(sequence(m, A['seqs'], B['seqs']))
    if A.get('strands') is not None and B.get('strands') is not None: r.update(orientation(pa, A['strands'], pb, B['strands'], m, A.get('global_flip')))
    if A.get('groups') and B.get('groups'): r['_multiplicity'] = multiplicity([A['groups'][x] for x in pa if x in A['groups']], [B['groups'][x] for x in pb if x in B['groups']])
    if A.get('meta') and B.get('meta'): r['stratum'] = stratum(A['meta'], B['meta'])
    r['n_ambiguous_matches'] = sum(1 for a, b in m.items() if a in ambiguous or b in ambiguous)
    return r


def _q(sorted_vals, q):
    """quantile by linear interpolation of an already sorted list; NA when empty."""
    if not sorted_vals: return NA
    p = q * (len(sorted_vals) - 1); lo = int(math.floor(p)); hi = min(lo + 1, len(sorted_vals) - 1)
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (p - lo)
