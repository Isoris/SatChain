"""tests of code/runpair_concordance.py (decision AR8) on planted sequences and planted rows only; no project table is read:
python -B -P -X utf8 tests/test_runpair_concordance.py
 T1 pair inventory: a pair with a run under MIN_RUN_BP is not eligible under the legacy rule, with the run lengths in the reason
    (it becomes NOT_TESTED, never a negative); a pair of long runs is eligible; an assembly gap between the runs is counted and stated
 T2 call rule: POS-/NEG- separable -> within-array-like / independent-array-like on each side, UNRESOLVED between; UNRESOLVED when
    the controls overlap around d, when there are too few controls and when d has no value
 T3 combined call: >= 3 signatures and none against -> the call; both calls present -> MIXED; fewer than 3 -> UNRESOLVED
 T4 ordered blocks: POS- a 2 kb stretch copied (2 % substitutions) into another sequence is found as a long collinear block;
    NEG- unrelated random sequence and NEG- the same sequence with its 24-mers destroyed by shuffling give a short block
 T5 small-scale content and lag spectra: two arrays of the SAME monomer are closer (6-mer JS divergence, lag-spectrum distance) than
    two arrays of DIFFERENT monomers with a different period (planted, 3 % substitutions per copy)
 limit: the full table (copies, profile windows, halves / thirds controls) is not built here; that needs a planted locus set with a FASTA"""
import os, sys, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
import numpy as np
import runpair_concordance as RP

NAN = float('nan')


def rseq(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))


def mutate(rng, s, rate): return ''.join((rng.choice([b for b in 'ACGT' if b != c]) if rng.random() < rate else c) for c in s)


def array(rng, mono, copies, rate=0.03): return ''.join(mutate(rng, mono, rate) for _ in range(copies)).encode()


def main():
    rng = random.Random(29); M = RP.TH['MIN_RUN_BP']
    # ---- T1
    run = lambda s, e: dict(start0=s, end=e, bp=e - s, kind='RUN')
    a = RP.pair_inventory(run(0, M - 1), run(M + 100, 3 * M + 100), [])
    assert a['eligible_legacy_rule'] == 'no' and f'run1 {M - 1} bp' in a['eligibility_reason'] and 'run2' not in a['eligibility_reason'] and a['assembly_gaps_between'] == 0 and a['link_note'] == '', a
    b = RP.pair_inventory(run(0, M - 1), run(M + 100, M + 600), []); assert b['eligible_legacy_rule'] == 'no' and 'run1' in b['eligibility_reason'] and 'run2 500 bp' in b['eligibility_reason'], b
    c = RP.pair_inventory(run(0, 2 * M), run(2 * M + 300, 5 * M), [dict(kind='TE', start0=2 * M, end=2 * M + 100), dict(kind='GAP', start0=2 * M + 100, end=2 * M + 300)])
    assert c['eligible_legacy_rule'] == 'yes' and c['assembly_gaps_between'] == 1 and c['assembly_gap_bp_between'] == 200 and 'assembly gap' in c['link_note'], c
    d = RP.pair_inventory(run(0, 2 * M), run(2 * M + 100, 5 * M), [dict(kind='TE', start0=2 * M, end=2 * M + 100)]); assert d['eligible_legacy_rule'] == 'yes' and d['assembly_gaps_between'] == 0 and d['link_note'] == '', d
    # ---- T2
    POS = [0.02, 0.03, 0.05, 0.04]; NEG = [0.30, 0.35, 0.28, 0.40]
    assert RP.call(0.04, POS, NEG)[0] == 'within-array-like' and RP.call(0.33, POS, NEG)[0] == 'independent-array-like' and RP.call(0.15, POS, NEG)[0] == 'UNRESOLVED'
    assert RP.call(0.04, POS, NEG)[3] == 'POS-/NEG- separable'
    OVP = [0.02, 0.20, 0.31]; assert RP.call(0.29, OVP, NEG)[0] == 'UNRESOLVED' and RP.call(0.29, OVP, NEG)[3] == 'POS-/NEG- overlap'
    assert RP.call(0.04, [0.02], NEG)[0] == 'UNRESOLVED' and RP.call(0.04, POS, [0.3, 0.4])[0] == 'UNRESOLVED' and RP.call(NAN, POS, NEG)[0] == 'UNRESOLVED'
    assert RP.call(0.04, POS + [NAN], NEG + [NAN])[0] == 'within-array-like'                                    # missing control values are dropped, not counted
    # ---- T3
    W, I, U = 'within-array-like', 'independent-array-like', 'UNRESOLVED'
    assert RP.combine([W, W, W, U, U]) == (W, 3, 0) and RP.combine([I, I, I, I, U]) == (I, 0, 4) and RP.combine([W, W, W, I, U])[0] == 'MIXED'
    assert RP.combine([W, W, U, U, U])[0] == 'UNRESOLVED' and RP.combine([U] * 5)[0] == 'UNRESOLVED'
    # ---- T4
    core = rseq(rng, 2000); A = (rseq(rng, 1500) + core + rseq(rng, 1500)).encode(); Bp = (rseq(rng, 800) + mutate(rng, core, 0.02) + rseq(rng, 2200)).encode()
    pos = RP.longest_block(A, Bp); neg = RP.longest_block(A, rseq(rng, 5000).encode())
    lst = list(core); rng.shuffle(lst); neg2 = RP.longest_block(A, (rseq(rng, 800) + ''.join(lst) + rseq(rng, 2200)).encode())
    assert pos['L'] >= 1000 and pos['ident'] > 0.5, pos
    assert neg['L'] < 100 and neg2['L'] < 100, (neg, neg2)
    # ---- T5
    m1 = rseq(rng, 180); m2 = rseq(rng, 250); A1 = array(rng, m1, 30); A2 = array(rng, m1, 30); B1 = array(rng, m2, 22)
    same = RP.jsd_arr(RP.k6_counts(A1), RP.k6_counts(A2)); diff = RP.jsd_arr(RP.k6_counts(A1), RP.k6_counts(B1)); assert same < diff and same < 0.5 * diff, (same, diff)
    s1, s2, s3 = (RP.lag_spectrum(x, 1000) for x in (A1, A2, B1)); ds, dd = RP.spec_dist(s1, s2), RP.spec_dist(s1, s3); assert ds == ds and dd == dd and ds < dd and ds < 0.1, (ds, dd)
    p1, p3 = int(np.argmax(s1[100:]) + 100), int(np.argmax(s3[100:]) + 100); assert p1 % 180 == 0 and p3 % 250 == 0, (p1, p3)       # the lag peak is the monomer or a multiple of it
    assert RP.jsd({'a': 3, 'b': 1}, {'a': 3, 'b': 1}) == 0.0 and RP.jsd({'a': 1}, {'b': 1}) == 1.0 and RP.jsd({}, {}) != RP.jsd({}, {})
    print('test_runpair_concordance: all assertions passed')


if __name__ == '__main__':
    main()
