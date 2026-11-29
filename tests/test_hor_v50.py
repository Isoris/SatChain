"""FILE 1 of 3 (split 2026-11-29, each file under 5 minutes; no test line was changed): THIS FILE RUNS PARTS 1-5 and 3b (functions, order rule, planted arrays, slot test, determinism, status). Parts 6, 7, 8a: tests/test_hor_v50_e2e.py. Parts 8b, 8c and the checkpoint fingerprint: tests/test_hor_v50_checkpoint.py.
unit tests of hor_detect_v50.py and gates_hor.py on synthetic arrays (no pipeline data; about 5 minutes since the parts of 2026-11-29, was under 2):
    python -B -P -X utf8 tests/test_hor_v50.py
1 functions taken from 62: the vectorised k-mer interval spectrum equals 62.spectrum; the null copy equals 62.null_draws; the identity
  equals 62.ident on copies without indels
2 order rule on fixed profiles: the Mac LG20 profile (lag 2 = 0.37, lag 4 = 0.46, lag 6 = 0.99) gives order 6 with sub-period 2, where
  62.call_hor gives 2; an order-2 profile stays 2; a divisor with comparable identity is the order
3 planted arrays: POS- orders 3, 6, 12 recovered with the unit length in bp (genomic distance and spectrum agree, and it is not
  order x nominal unit when the slots differ in length); POS- with a weak extra tile and POS- domain inside a plain array recovered;
  NEG-mono, NEG-shuffled, NEG-gradient, NEG-two-domain, NEG-blocks not called; an order above the cap is not testable
4 determinism: the same control twice gives the same row
5 status: the power cell of a run without a call; no power -> no absence statement
6 end to end: controls -> run on a synthetic catalogue (command line) -> gate ghor PASS; one row per run; a tampered table
  (absence without power; SUPPORTED row missing from the promoted table) -> gate FAIL
7 orientation reading (hor_strand_v50.py): confident-orientation rule; +++--- gives order 6 (not 12, not 2 or 3); one flip point is
  two_domains with its breakpoint, never periodic; random orientation = scattered_flips; planted orientation unit with 10 % wrong /
  uncertain copies and a sequence HOR with an inverted half recovered; NEG- controls not called; on the synthetic catalogue: an
  orientation unit SUPPORTED, an inversion reported with its coordinate, two classes stored on opposite strands = single_strand
  (mixed_strand flag lost), a palindromic monomer = uncertain; the tables of the sequence reading byte-identical before and after;
  gate PASS, and FAIL when an inversion is written as an orientation unit. Also (2026-11-27 revision): the cut test (one flip point
  with a few wrong copies is called, + share 0.9 at random places is not), nested tiles, unit tiers S / M / L of the controls, the
  breakpoint status from the cut controls and hor_strand_breakpoints_<G>.tsv
8 progressive saving (checkpoint.py): hor_detect_v50.py run (command line), hor_detect_v50.py controls and hor_strand_v50.py controls
  (small grids, in process) are 'killed' half-way through writing a unit, resumed, and give byte-identical tables (md5); the control
  tables built from the checkpoint equal those written directly from the analysed rows (the array controls included)
array level (hor_strand_v50.py section 6, 2026-11-27): POS- array unit recovered by all three tests, NEG- random order not called,
  NEG- single inversion = one_flip; on the synthetic catalogue one array of 6 runs (+25 -7, 3,000 bp untiled) gives a periodic
  orientation unit of the planted length with composition '-|ins:untiled|+', alike inverted blocks, 5 unit rows; gate PASS
9 decisions of 2026-11-28, coded 2026-11-29 (parts 3b, 6, 7):
  HOR2 / HOR4  slot test: POS- planted slots pass; NEG- one variant at a fixed order fails; a planted order 3 read at order 6 fails
               (order 6 must be more than order 3); a held row written as SUPPORTED -> gate FAIL
  HOR5         a called run of unit tier S is SUPPORTED_PROVISIONAL (decision_label CANDIDATE, hold tier_S_report_only), never promoted,
               while status_before_holds keeps the status of the old rule; written as SUPPORTED -> gate FAIL
  HOR3         a call below the stated copy range is held; lag_3n is written for a domain call; decision_label per row
  HOR1         the SUPPORTED gene array is in hor_promoted_gene_arrays_T.tsv, the SUPPORTED satellite in hor_promoted_T.tsv
  HOR7         mine65 returns the pattern, the labels and the stretches; hor_mine65_T.tsv
  HOR10        a run holding a contig join is not tested (gap_in_run = yes) in both readings; run_N_bp
  HOR12        frame from the copies: two classes stored on opposite strands = single_strand with classes_reversed 1 in both frames;
               unrelated classes are not identifiable; frame controls and their gate item
  HOR9         the null of the array unit test repeats the choice of the flip type; unit_q_bh"""
import argparse, csv, hashlib, json, os, random, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.abspath(os.path.join(HERE, '..', 'code')); sys.path.insert(0, CODE)
import numpy as np
import evidence_status as ES
import hor_detect_v50 as H
import hor_strand_v50 as HS


def spec(t, n, o='', D=0.15, ut='M', nt='A', lenvar=0, rep=1):
    k = dict(type=t, unit_tier=ut, noise_tier=nt, between_div=D if t.startswith('POS') else 0, copies=n, order_planted=o, lenvar=lenvar, rep=rep)
    k['control_id'] = '|'.join(str(k.get(x, '')) for x in ('type', 'unit_tier', 'noise_tier', 'between_div', 'copies', 'order_planted', 'lenvar', 'rep')); return k


def main():
    t0 = time.time(); rng = random.Random(1)
    # ---- 1 functions from 62
    u = ''.join(rng.choice('ACGT') for _ in range(150)); s = ''.join(''.join(rng.choice('ACGT') if rng.random() < .05 else c for c in u) for _ in range(40)) + 'NNN' + u * 3
    for k in (6, 15, 31):
        a = H.M62.spectrum(s, k, 2000); h = H.spectrum_hist(s, k, 2000); tot = h.sum()
        assert (h > 0).sum() == len(a) and all(abs(h[d] / tot - v) < 1e-12 for d, v in a.items()), k
    pool = np.random.default_rng(3).uniform(0.5, 1, 500); npairs = [60, 60, 40, 20, 8]
    p50, p99, mx = H.M62.null_draws(pool, npairs, 200, 7); q50, q99, mx2, meds = H.null_medians(pool, npairs, 200, 7)
    assert np.array_equal(p50, q50) and np.array_equal(p99, q99) and np.array_equal(mx, mx2) and meds.shape == (200, 5)
    b = ''.join(rng.choice('ACGT') if rng.random() < .1 else c for c in u)
    if H.edlib is not None: assert abs(H.ident(u, b) - H.M62.ident(u, b)) < 1e-12

    # ---- 2 order rule
    base = {1: .27, 2: .37, 3: .32, 4: .46, 5: .27}
    prof = np.array([0.985 if n % 6 == 0 else base[n % 6] for n in range(1, 41)]); p50 = np.full(40, .32); p99 = np.full(40, .35)
    c = H.choose_order(prof, p50, p99)
    assert c['order'] == 6 and c['subperiods'] == [2] and 2 in c['candidates'], c
    assert H.M62.call_hor(list(prof), list(p99), H.MIN_EXCESS, 40) == 2                    # the old first-pass answer
    prof2 = np.array([0.95 if n % 2 == 0 else 0.80 for n in range(1, 41)]); c = H.choose_order(prof2, np.full(40, .86), np.full(40, .88)); assert c['order'] == 2, c
    prof3 = np.array([0.95 if n % 4 == 0 else 0.93 if n % 2 == 0 else 0.70 for n in range(1, 41)]); c = H.choose_order(prof3, np.full(40, .8), np.full(40, .83))
    assert c['order'] == 2 and 4 in c['comparable'], c                                     # divisor with comparable identity -> the smaller order
    assert H.choose_order(np.full(40, .9), np.full(40, .9), np.full(40, .92))['order'] is None
    assert H.near_multiple(1455, 1456) == 'equal' and H.near_multiple(2910, 1455) == 'multiple' and H.near_multiple(1455, 1060) == ''

    # ---- 3 planted arrays
    for o, n, lv in ((3, 100, 0), (6, 100, 1), (12, 100, 1), (6, 40, 0)):
        r = H.run_control(spec('POS-planted', n, o, lenvar=lv))
        assert r['called'] == 'yes' and r['hor_order'] == o and r['recovered'] == 'yes', r
        assert abs(r['unit_bp_genomic_median'] - r['unit_bp_planted']) <= 0.02 * r['unit_bp_planted'] and r['unit_bp_agree'] == 'yes', r
        if lv: assert r['slot_bp_max'] > r['slot_bp_min']
    r = H.run_control(spec('POS-planted', 40, 20)); assert r['testable'] == 'no' and r['called'] == 'no' and r['max_order_testable'] < 20, r     # above the cap: not testable, not 'absent'
    for o in (3, 6):
        r = H.run_control(spec('POS-planted-weak-tile', 100, o))                     # tiles per unit o + 1 or o; usable copies o or o - 1; the unit in bp is what both chains must give
        assert r['called'] == 'yes' and abs(r['unit_bp_genomic_median'] - r['unit_bp_planted']) <= 0.02 * r['unit_bp_planted'] and r['unit_bp_agree'] == 'yes', r
        assert (r['hor_order'], r['chain_used']) in ((o, 'usable_copies'), (o + 1, 'all_tiles')), r
    r = H.run_control(spec('POS-planted-domain', 300, 6, D=0.30)); assert r['called'] == 'yes' and r['hor_order'] == 6 and r['call_scope'] == 'domain', r
    for t in H.NEG_TYPES:
        for n in (40, 100):
            r = H.run_control(spec(t, n)); assert r['called'] == 'no' and r['hor_order'] == '', r

    # ---- 3b slot test (HOR2 / HOR4), lag 3n of a domain call (HOR3), mined pattern (HOR7)
    sp3 = spec('POS-planted', 100, 3, D=0.15, rep=3); cp3 = H.make_control(sp3); us3 = [True] * len(cp3)
    a3, rows3 = H.slot_evidence('t3', cp3, us3, 3, list(range(len(cp3))), list(range(1, len(cp3) + 1)))
    assert a3['slot_evidence'] == 'passes' and a3['slot_p_max'] <= H.SLOT_P_CALL and a3['slot_diff'] > 0.05 and len(rows3) == 3 * a3['slot_windows'] and all(r['medoid_sequence'] for r in rows3), a3
    a6, _ = H.slot_evidence('t3', cp3, us3, 6); assert a6['slot_evidence'] == 'fails' and '3:' in a6['slot_p_divisors'], a6        # POS- order 3 read at order 6: not more than order 3 (a harmonic)
    mono = H.make_control(spec('NEG-mono', 100, rep=3)); am, _ = H.slot_evidence('tm', mono, [True] * 100, 3); assert am['slot_evidence'] == 'fails' and abs(am['slot_diff']) < 0.02, am   # NEG- one variant: a lag multiple is not a HOR
    assert H.slot_evidence('tm', mono[:5], [True] * 5, 3)[0]['slot_evidence'] == 'not_testable'
    r = H.run_control(spec('POS-planted', 100, 6, lenvar=1)); assert r['slot_evidence'] == 'passes' and r['slot_evidence_planted'] == 'passes' and r['lag_3n'] in ('passes', 'fails'), r
    r = H.run_control(spec('NEG-mono', 100)); assert r['slot_tested'] == 'yes' and r['slot_evidence_planted'] == 'fails', r
    r = H.run_control(spec('POS-planted-domain', 300, 6, D=0.30)); assert r['call_scope'] == 'domain' and r['lag_3n'] in ('passes', 'fails', 'not_testable') and r['slot_evidence'] == 'passes', r
    m3 = H.mine65(cp3, 5, [(i * 200, i * 200 + 150) for i in range(len(cp3))])
    assert m3['mine65_top_length'] == 3 and len(m3['mine65_pattern'].split('-')) == 3 and m3['mine65_pattern_units'] >= 3 and m3['mine65_pattern_stretches'].startswith('copies') and len(m3['mine65_labels'].split('.')) == 100, m3
    assert H.array_type(dict(element_class='gene_array:5S_rRNA'))[0] == 'gene_array' and H.array_type(dict(element_class='satellite', gene_flag='gene_related:tRNA'))[0] == 'gene_derived_in_satellite'
    assert H.array_type(dict(element_class='satellite', gene_flag='none'))[0] == 'satellite' and H.array_type(dict(element_class='unresolved'))[0] == 'uncertain_mixture'

    # ---- 4 determinism
    a = H.run_control(spec('POS-planted', 100, 4, lenvar=1)); b = H.run_control(spec('POS-planted', 100, 4, lenvar=1)); assert a == b

    # ---- 5 status of a run without a call
    pw = {('M', 'A', D, 100, o): (1.0 if D >= 0.15 else 0.3) for D in H.BETWEEN for o in H.ORDERS}; pw[('M', 'A', 0.15, 100, 20)] = 0.5; pw[('M', 'A', 0.30, 100, 20)] = 0.5
    cell, cp, scope = H.absence_cell(pw, 'M', 0.06, 150, 40)
    assert cp == 1.0 and 'between_div=0.15' in cell and scope.startswith('orders 2,3,4,6,8,12 at between-slot divergence >= 15 %') and 'not covered: orders 20' in scope, (cell, cp, scope)
    assert ES.status(True, False, 'VALIDATED', cp) == 'NOT_DETECTED_WITH_VALIDATED_POWER'
    cell, cp, scope = H.absence_cell(pw, 'M', 0.06, 150, 4); assert '6' not in scope.split(' at ')[0], scope                # the scope never lists an order above the cap
    cell, cp, scope = H.absence_cell(pw, 'M', 0.45, 150, 40); assert cp is None and scope == '' and ES.status(True, False, 'VALIDATED', cp) == 'UNRESOLVED'   # divergence outside every tier
    cell, cp, scope = H.absence_cell({}, 'M', 0.06, 150, 40); assert cp is None and ES.status(True, False, 'VALIDATED', cp) == 'UNRESOLVED'
    assert H.unit_tier(30) == 'S' and H.unit_tier(212) == 'M' and H.unit_tier(1777) == 'L' and H.unit_tier(5000) == ''

    print(f'test_hor_v50: all tests passed ({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
