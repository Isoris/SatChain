"""unit tests of cmc_metrics.py on synthetic modules (no pipeline data): python -B -P -X utf8 tests/test_cmc_metrics.py
Cases: the worked table of the specification (section 7: ABCDEF against ABCDEF, ABCEF, ACBDEF, FEDCBA, AX); repeated
indistinguishable elements (ambiguity reported, range of the order score); duplicated element; insertion between matched
neighbours; opposite-strand copy; cyclic phase shift; censored / unknown / zero-length tracts; no shared elements; empty inputs;
symmetry under exchange of A and B; determinism; motif canonical form; element alignment; orientation share and its test
(POS- one inverted element, NEG- no strand variation -> uninformative); order permutation control (POS- collinear, NEG- shuffled)."""
import math, os, random, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
import cmc_metrics as C


def ids(s, tag): return [f'{tag}{i}_{ch}' for i, ch in enumerate(s)]


def by_label(sa, sb):
    """unambiguous symbols: occurrence i of A matches the occurrence of B with the same letter (each letter once)."""
    pa, pb = ids(sa, 'a'), ids(sb, 'b'); lb = {ch: x for x, ch in zip(pb, sb)}
    return pa, pb, {x: lb[ch] for x, ch in zip(pa, sa) if ch in lb}


def close(x, y, tol=5e-4): return (x is None and y is None) or (x is not None and y is not None and abs(x - y) < tol)


def main():
    # ---- specification table (section 7)
    table = [('ABCDEF', 6, 1.000, 1.000, 1.000, 1.000), ('ABCEF', 5, 0.909, 1.000, 0.857, 0.909), ('ACBDEF', 6, 1.000, 0.933, 0.400, 0.833),
             ('FEDCBA', 6, 1.000, 0.000, 0.000, 0.167), ('AX', 1, 0.250, None, None, 0.250)]
    for sb, m, comp, ordr, adj, lcs in table:
        pa, pb, mt = by_label('ABCDEF', sb); r = C.compare_modules({'path': pa}, {'path': pb}, mt)
        assert r['m'] == m and close(r['S_composition'], comp) and close(r['S_order'], ordr) and close(r['S_adjacency'], adj) and close(r['S_LCS'], lcs), (sb, r)
    pa, pb, mt = by_label('ABCDEF', 'ABCEF'); r = C.adjacency(pa, pb, mt)
    assert (r['E_A'], r['E_B'], r['C_shared_edges']) == (3, 4, 3) and close(r['S_adjacency_strict'], 6 / 9), r         # AB, BC, EF against AB, BC, CE, EF
    pa, pb, mt = by_label('ABCDEF', 'ACBDEF'); r = C.order(pa, pb, mt)
    assert r['N_order_pairs'] == 15 and r['N_discordant'] == 1 and close(r['Kendall_tau'], 2 * 14 / 15 - 1), r

    # ---- symmetry under exchange of A and B, and determinism
    for sb in ('ABCEF', 'ACBDEF', 'FEDCBA', 'AXBYC'):
        pa, pb, mt = by_label('ABCDEF', sb); inv = {b: a for a, b in mt.items()}
        r1 = C.compare_modules({'path': pa}, {'path': pb}, mt); r2 = C.compare_modules({'path': pb}, {'path': pa}, inv)
        for k in ('S_composition', 'S_order', 'S_adjacency', 'S_adjacency_strict', 'S_LCS'): assert close(r1[k], r2[k]), (sb, k, r1[k], r2[k])
        assert r1 == C.compare_modules({'path': pa}, {'path': pb}, mt)

    # ---- insertion between matched neighbours: order kept, adjacency lost at the insertion only
    pa, pb, mt = by_label('ABCD', 'ABXCD'); r = C.compare_modules({'path': pa}, {'path': pb}, mt)
    assert r['S_order'] == 1.0 and (r['E_A'], r['E_B'], r['C_shared_edges']) == (3, 2, 2) and close(r['S_adjacency'], 0.8), r

    # ---- no shared elements, empty inputs: undefined values are None, never 0 or 1
    r = C.compare_modules({'path': ids('ABC', 'a')}, {'path': ids('XYZ', 'b')}, {})
    assert r['S_composition'] == 0 and r['S_order'] is None and r['S_adjacency'] is None and r['S_LCS'] == 0, r
    r = C.compare_modules({'path': []}, {'path': []}, {})
    assert r['S_composition'] is None and r['S_order'] is None and r['S_adjacency'] is None and r['S_LCS'] is None, r

    # ---- opposite-strand copy: normalised with orient() before comparison (order, strands and tracts turn together)
    pa = ids('ABCDEF', 'a'); pb_phys = ids('FEDCBA', 'b'); mt = {x: 'b%d_%s' % (5 - i, ch) for i, (x, ch) in enumerate(zip(pa, 'ABCDEF'))}
    assert C.order(pa, pb_phys, mt)['S_order'] == 0.0
    pb, sb, tb = C.orient(pb_phys, [-1] * 6, [10, 20, 30, 40, 50])
    assert C.order(pa, pb, mt)['S_order'] == 1.0 and sb == [1] * 6 and tb == [50, 40, 30, 20, 10]
    assert C.rc('AACGTN') == 'NACGTT'

    # ---- cyclic phase shift of a periodic module: fixed-phase score low, phase-invariant score 1 (reported apart)
    pa, pb, mt = by_label('ABCDEF', 'DEFABC')
    assert close(C.order(pa, pb, mt)['S_order'], 6 / 15) and C.order_phase_invariant(pa, pb, mt) == 1.0

    # ---- repeated indistinguishable elements: two optimal correspondences; ambiguity reported, score given as a range
    pa = ['a0', 'a1', 'a2']; pb = ['b0', 'b1', 'b2']                    # a0, a1 are identical copies; so are b0, b1; a2-b2 distinct
    w = {('a0', 'b0'): 1.0, ('a0', 'b1'): 1.0, ('a1', 'b0'): 1.0, ('a1', 'b1'): 1.0, ('a2', 'b2'): 1.0}
    mt, amb, tot = C.match_occurrences(w)
    assert tot == 3.0 and len(mt) == 3 and mt['a2'] == 'b2' and amb == {'a0', 'a1', 'b0', 'b1'}, (mt, amb)
    lo, hi, n = C.order_range(pa, pb, w); assert n == 2 and close(lo, 2 / 3) and hi == 1.0, (lo, hi, n)
    assert C.compare_modules({'path': pa}, {'path': pb}, mt, amb)['n_ambiguous_matches'] == 2

    # ---- matching never rewards order: the heavier pairs win although they are anti-collinear
    w = {('a0', 'b0'): 0.80, ('a1', 'b1'): 0.80, ('a0', 'b1'): 0.95, ('a1', 'b0'): 0.95}
    mt, amb, tot = C.match_occurrences(w); assert mt == {'a0': 'b1', 'a1': 'b0'} and not amb and close(tot, 1.9), mt
    assert C.order(['a0', 'a1'], ['b0', 'b1'], mt)['S_order'] == 0.0
    # ---- duplicated element with one clearly better partner: resolved, extra copy unmatched; threshold respected
    mt, amb, tot = C.match_occurrences({('a0', 'b0'): 0.99, ('a0', 'b1'): 0.70, ('a1', 'b1'): 0.40}, min_weight=0.5)
    assert mt == {'a0': 'b0'} and not amb, (mt, amb)
    assert C.match_occurrences({}) == ({}, set(), 0.0) and C.match_occurrences({('a', 'b'): None}) == ({}, set(), 0.0)
    rng = random.Random(5)                                              # exact optimum against brute force on random small problems
    for _ in range(200):
        na, nb = rng.randint(1, 4), rng.randint(1, 4)
        w = {(f'a{i}', f'b{j}'): round(rng.uniform(.5, 1), 2) for i in range(na) for j in range(nb) if rng.random() < .7}
        best = max((sum(w[(f'a{i}', f'b{p[i]}')] for i in range(na) if p[i] is not None and (f'a{i}', f'b{p[i]}') in w) for p in _assignments(na, nb, w)), default=0.0)
        assert close(C.match_occurrences(w)[2], best, 1e-9), (w, best)

    # ---- tracts: similarity, zero lengths, unknown (gap) -> NA; only kept adjacencies are compared
    assert C.tract_pair(0, 0)['spacing_similarity'] == 1.0 and C.tract_pair(0, 30)['spacing_similarity'] == 0.0 and C.tract_pair(0, 30)['log2_length_ratio'] is None
    t = C.tract_pair(20, 40); assert t['spacing_similarity'] == 0.5 and t['log2_length_ratio'] == 1.0 and t['absolute_difference_bp'] == 20
    assert C.tract_pair(None, 40)['spacing_similarity'] is None
    pa, pb, mt = by_label('ABCD', 'ABCD'); r = C.compare_modules({'path': pa, 'tracts': [20, None, 0]}, {'path': pb, 'tracts': [40, 30, 0]}, mt)
    assert r['n_tracts'] == 3 and r['n_tracts_scored'] == 2 and close(r['spacing_similarity_median'], 0.75), r
    pa, pb, mt = by_label('ABCD', 'ACBD'); r = C.compare_modules({'path': pa, 'tracts': [10, 10, 10]}, {'path': pb, 'tracts': [10, 10, 10]}, mt)
    assert r['n_tracts'] == 0 and r['spacing_similarity_median'] is None, r    # no adjacency kept: nothing to compare
    assert C.canonical_motif('GT') == C.canonical_motif('AC') == C.canonical_motif('CACA') == C.canonical_motif('TG') == 'AC'
    assert C.canonical_motif('TTAGGG') == C.canonical_motif('CCCTAA') == 'AACCCT'

    # ---- element sequences: identical, one substitution, one deletion, empty
    s = 'ACGTTGCAAGGCTTAACCGG'
    a = C.element_alignment(s, s); assert a['identity'] == 1.0 and a['indel_divergence'] == 0 and a['coverage_A'] == 1.0
    a = C.element_alignment(s, s[:9] + 'T' + s[10:]); assert close(a['identity'], 19 / 20) and close(a['substitution_divergence'], 1 / 20) and a['indel_divergence'] == 0
    a = C.element_alignment(s, s[:9] + s[10:]); assert a['identity'] == 1.0 and close(a['indel_divergence'], 1 / 20) and close(a['coverage_A'], 19 / 20) and a['coverage_B'] == 1.0
    assert C.element_alignment('', s)['identity'] is None
    r = C.sequence({'a': 'b', 'c': 'd'}, {'a': s, 'c': s}, {'b': s, 'd': s[:9] + 'T' + s[10:]}); assert r['n_elements_aligned'] == 2 and close(r['identity_median'], (1 + 19 / 20) / 2)

    # ---- multiplicity: copy-count differences per element group
    mu = C.multiplicity(['E1', 'E1', 'E2'], ['E1', 'E2', 'E2', 'E3'])
    assert [(x['element_group'], x['count_A'], x['count_B'], x['difference_B_minus_A']) for x in mu] == [('E1', 2, 1, -1), ('E2', 1, 2, 1), ('E3', 0, 1, 1)]

    # ---- orientation: one global normalisation; palindromic (None) elements left out; given flip respected
    pa, pb, mt = by_label('ABCDEF', 'ABCDEF')
    o = C.orientation(pa, [1] * 6, pb, [-1] * 6, mt); assert o['S_orientation'] == 1.0 and o['global_flip'] == -1 and o['flip_from'] == 'majority'
    o = C.orientation(pa, [1] * 6, pb, [1, 1, -1, 1, 1, None], mt); assert o['n_oriented_pairs'] == 5 and close(o['S_orientation'], 0.8)
    o = C.orientation(pa, [1] * 6, pb, [-1] * 6, mt, global_flip=1); assert o['S_orientation'] == 0.0 and o['flip_from'] == 'given'
    assert C.orientation(pa, [None] * 6, pb, [1] * 6, mt)['S_orientation'] is None
    # NEG- no strand variation on the shuffled side: the test cannot say anything
    t = C.orientation_test([([1] * 8, [1] * 8)]); assert t['informative'] == 0 and t['P_empirical'] is None and t['S_orientation'] == 1.0
    # POS- 12 elements on mixed strands, the copy keeps every relative strand: far above the shuffled strands
    sa = [1, -1, 1, 1, -1, -1, 1, -1, 1, -1, 1, -1]
    t = C.orientation_test([(sa, sa)], n_perm=2000, seed=3); assert t['informative'] == 1 and t['S_orientation'] == 1.0 and t['P_empirical'] < 0.02 and t['null_mean'] < 0.8, t
    # NEG- strands of the copy unrelated to the reference: not above the null
    rng = random.Random(11); sb = [rng.choice((1, -1)) for _ in sa]
    t2 = C.orientation_test([(sa, sb)], n_perm=2000, seed=3); assert t2['P_empirical'] > 0.05, t2
    assert C.orientation_test([(sa, sa)], n_perm=200, seed=3) == C.orientation_test([(sa, sa)], n_perm=200, seed=3)

    # ---- order against shuffled order (secondary control): POS- collinear 7-element module, NEG- a shuffled copy
    pa, pb, mt = by_label('ABCDEFG', 'ABCDEFG'); t = C.order_permutation_test(pa, pb, mt, n_perm=2000, seed=2)
    assert t['S_order'] == 1.0 and t['P_empirical'] < 0.005 and abs(t['null_mean'] - 0.5) < 0.03, t
    pa, pb, mt = by_label('ABCDEFG', 'DAGCFBE'); t = C.order_permutation_test(pa, pb, mt, n_perm=2000, seed=2); assert t['P_empirical'] > 0.05, t
    assert C.order_permutation_test(['a'], ['b'], {'a': 'b'})['P_empirical'] is None

    # ---- physical scale of a comparison
    g = lambda sp, ch, ar: {'species': sp, 'haplotype': sp, 'chrom': ch, 'array_id': ar}
    assert C.stratum(g('Mac', 'LG01', 'x'), g('Mac', 'LG01', 'x')) == 'within_array' and C.stratum(g('Mac', 'LG01', 'x'), g('Mac', 'LG01', 'y')) == 'between_arrays_same_chromosome'
    assert C.stratum(g('Mac', 'LG01', 'x'), g('Mac', 'LG02', 'y')) == 'between_chromosomes' and C.stratum(g('Mac', 'LG01', 'x'), g('Gar', 'LG01', 'x')) == 'between_species'

    # ---- end to end on a planted locus: a 7-element module copied 3 times, one copy loses an element, one has two neighbours swapped
    rng = random.Random(7); el = {ch: ''.join(rng.choice('ACGT') for _ in range(40)) for ch in 'ABCDEFG'}

    def module(tag, order_, tr):
        path = ids(order_, tag); return {'path': path, 'tracts': tr, 'seqs': {x: el[ch] for x, ch in zip(path, order_)}, 'strands': [1] * len(path), 'groups': {x: ch for x, ch in zip(path, order_)}, 'meta': g('Mac', 'LG05', 'arr1')}
    m1 = module('p', 'ABCDEFG', [20] * 6); m2 = module('q', 'ABCEFG', [20, 20, 44, 20, 20]); m3 = module('r', 'ABDCEFG', [20] * 6)
    for other, exp_order, exp_m in ((m2, 1.0, 6), (m3, 20 / 21, 7)):
        w = {(a, b): C.element_alignment(m1['seqs'][a], other['seqs'][b])['identity'] for a in m1['path'] for b in other['path'] if m1['groups'][a] == other['groups'][b]}
        mt, amb, _ = C.match_occurrences(w, min_weight=0.8); r = C.compare_modules(m1, other, mt, amb)
        assert r['m'] == exp_m and close(r['S_order'], exp_order) and r['identity_median'] == 1.0 and r['stratum'] == 'within_array' and r['n_ambiguous_matches'] == 0 and r['S_orientation'] == 1.0, r
    print('test_cmc_metrics: all assertions passed')


def _assignments(na, nb, w):
    """every partial one-to-one assignment of a0..a(na-1) to b0..b(nb-1) or None (brute force reference)."""
    def go(i, used):
        if i == na: yield []; return
        for rest in go(i + 1, used): yield [None] + rest
        for j in range(nb):
            if j not in used and (f'a{i}', f'b{j}') in w:
                for rest in go(i + 1, used | {j}): yield [j] + rest
    return go(0, frozenset())


if __name__ == '__main__': main()
