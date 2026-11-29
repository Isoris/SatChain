"""unit tests of arch_planted.py / arch_evidence.py / gates_arch.py on synthetic loci (no pipeline data): python -B -P -X utf8 tests/test_arch_evidence.py
Cases: planted composite units through the copied 13-mer measurement and the imported classify(); the two proposed tests; the copied
multi-family lag loop; Benjamini-Hochberg; the copied association test (planted adjacency, degenerate null); array_levels.analyse on
planted feature rows; the status logic; and one end-to-end run: a synthetic architecture folder -> the UNEDITED array_levels.py ->
arch_evidence.py -> gate garch (passes), then three tampered copies of the evidence tables (the gate must fail on each)."""
import csv, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(HERE, '..', 'code'); sys.path.insert(0, CODE)
import numpy as np
import arch_planted as AP, evidence_status as ES
import array_architecture as AA


def rd(p): return list(csv.DictReader(open(p, newline='', encoding='utf-8'), delimiter='\t'))
def wr(p, rows): AP.wr(p, rows, list(rows[0].keys()))


def main():
    t0 = time.time(); rng = np.random.default_rng(7); prng = random.Random(7)

    # ---- planted composite units: the copied measurement and the imported class rule
    m = AP.arch_measure(AP.plant_composite(rng, 10, 5, 10, 6000))
    assert m['n_units'] == 10 and m['same_sequence_share'] == 1.0 and m['unit_regularity'] == 1.0 and m['P_criteria'] == 1 and m['arch_class'] == 'P' and m['recurrent_spacer'] == 1, m
    m = AP.arch_measure(AP.plant_composite(rng, 10, 5, 10, 150))                 # short spacer: relative span >= 0.80, the class rule answers C before P is tested
    assert m['P_criteria'] == 1 and m['arch_class'] == 'C' and m['rel_span'] >= 0.8, m
    m = AP.arch_measure(AP.plant_composite(rng, 3, 0, 0, 6000)); assert m['P_criteria'] == 0 and m['same_sequence_share'] == 1.0, m      # 3 units < P_MIN_UNITS
    m = AP.arch_measure(AP.plant_composite(rng, 10, 30, 0, 6000)); assert m['same_sequence_share'] < 0.5 and m['P_criteria'] == 0, m     # 30 % divergence: below the 13-mer criterion
    m = AP.arch_measure(AP.plant_unrelated(rng, 10, 10, 6000)); assert m['same_sequence_share'] == 0.1 and m['unit_regularity'] == 1.0 and m['P_criteria'] == 0 and m['recurrent_spacer'] == 0, m   # only the reference itself
    m = AP.arch_measure(AP.plant_two_spacers(rng, 10, 5, 0, 6000)); assert m['same_sequence_share'] == 0.5, m                          # two alternating spacers: exactly at P_MIN_SAME
    loc = AP.plant_composite(rng, 6, 0, 0, 1000); loc['seq'] = loc['seq'][:loc['ints'][2]['start0'] - loc['lo']] + AP.rcb(loc['seq'][loc['ints'][2]['start0'] - loc['lo']:loc['ints'][2]['end'] - loc['lo']]) + loc['seq'][loc['ints'][2]['end'] - loc['lo']:]
    m = AP.arch_measure(loc); assert [u['seq_rel'] for u in m['_units']].count('-') == 1 and abs(m['same_sequence_share'] - 5 / 6) < 0.002, m   # one spacer reverse-complemented

    # ---- proposed tests
    reg = AP.arch_measure(AP.plant_composite(rng, 10, 0, 10, 6000))['_units']; irr = AP.arch_measure(AP.plant_same_spacer_irregular(rng, 10, 0, 6000))['_units']
    p1 = AP.period_given_spacers([u['sat_bp'] for u in reg], [u['interruption_bp'] for u in reg], rng, 2000); p2 = AP.period_given_spacers([u['sat_bp'] for u in irr], [u['interruption_bp'] for u in irr], rng, 2000)
    assert p1['p'] <= 0.01 < p2['p'], (p1, p2)
    assert AP.period_given_spacers([1000] * 3, [500] * 3, rng) is None
    o = AP.orientation_p(reg); assert o['n'] == 9 and o['same'] == 9 and abs(o['p'] - 1 / 512) < 1e-12, o
    assert AP.orientation_p(reg[:5]) is None                                     # 4 sharing interruptions beside the reference: below ORI_MIN_N

    # ---- copied lag loop of multi_family_units.py; the level-1 gate
    assert AP.mfu_motif([('AB'[i % 2], '+') for i in range(20)]) == (2, 1.0) and AP.mfu_motif([('ABC'[i % 3], '+') for i in range(21)])[0] == 3
    assert AP.mfu_motif([('A', '+')] * 3)[0] == '' and AP.higher_order_gate([('ABC'[i % 3], '+') for i in range(12)]) and not AP.higher_order_gate([('A', '+')] * 12)

    # ---- Benjamini-Hochberg
    q = AP.bh([0.001, 0.008, 0.039, 0.041, 0.6]); assert np.allclose(q, [0.005, 0.02, 0.05125, 0.05125, 0.6]), q

    # ---- copied association test: a planted adjacency is called; a satellite -> single part edge has a degenerate null and is not
    LOC, F = AP.assoc_genome(rng, n_loci=30, planted=(10, 2)); rows = AP.edge_calls(AP.assoc_test(LOC, F, 'fine', 100, 1)[0]); e = [r for r in rows if r['edge'] == 'TE_PLANT_A+ -> TE_PLANT_B-'][0]
    assert e['observed'] == 20 and e['n_loci'] == 10 and e['call_script_order'] == 1 and e['call_BH_normal'] == 1 and e['z_order'] >= 3, e
    LOC, F = AP.assoc_genome(rng, n_loci=12, planted=(10, 8), single_part=True); rows = AP.edge_calls(AP.assoc_test(LOC, F, 'fine', 60, 1)[0]); d = [r for r in rows if r['edge'].endswith('-> TE_PLANT_A+') and r['edge'].startswith('SynSat')]
    assert d and all(r['null_order_sd'] == 0 and r['call_script_order'] == 0 and r['z_order'] == 0 for r in d), d[:2]

    # ---- array_levels.analyse on planted feature rows (imported, unchanged)
    X = ['TE_plantX1+', 'TE_plantX2-']; Y = ['TE_plantY1-', 'TE_plantY2+', 'TE_plantY3+']; loc = AP.token_locus(rng, [X if i % 2 == 0 else Y for i in range(12)])
    L = AP.levels_measure(loc, AP.arch_measure(loc), prng, 40); assert L['n_types'] == 2 and L['p2'] == 2 and L['p2_p'] <= 0.05, L
    loc = AP.token_locus(rng, [['TE_plant01+']] * 8); L = AP.levels_measure(loc, AP.arch_measure(loc), prng, 40); assert L['grammar_degenerate'] == 1 and L['grammar_z'] == 0, L
    loc = AP.token_locus(rng, AP.grammar_units(rng, 10, 4, 0.0)); L = AP.levels_measure(loc, AP.arch_measure(loc), prng, 40); assert L['grammar_z'] <= -3 and not L['grammar_degenerate'], L
    loc = AP.plant_multi_family(rng, 6); L = AP.levels_measure(loc, AP.arch_measure(loc), prng, 20); assert L['subtype'] == 'mb', L

    # ---- status vocabulary
    assert ES.status(False, False, 'VALIDATED') == 'NOT_TESTED' and ES.status(True, True, 'VALIDATED') == 'SUPPORTED' and ES.status(True, True, 'FAILED_VALIDATION') == 'SUPPORTED_PROVISIONAL'
    assert ES.status(True, False, 'VALIDATED', 0.9) == 'NOT_DETECTED_WITH_VALIDATED_POWER' and ES.status(True, False, 'VALIDATED', 0.5) == 'UNRESOLVED' and ES.status(True, False, 'PROVISIONAL', 0.9) == 'UNRESOLVED'
    CT = [dict(method='m', size='all', method_validation='VALIDATED'), dict(method='m', size=4, method_validation='FAILED_VALIDATION'), dict(method='m', size=10, method_validation='VALIDATED')]
    assert AP.validation_of(CT, 'm', 6) == ('FAILED_VALIDATION', 4) and AP.validation_of(CT, 'm', 30) == ('VALIDATED', 10) and AP.validation_of(CT, 'm', 2) == ('PROVISIONAL', '') and AP.validation_of(CT, 'x') == ('PROVISIONAL', '')
    print(f'function tests passed ({time.time() - t0:.0f} s)', flush=True)

    # ---- end to end: synthetic architecture folder -> array_levels.py (unedited) -> arch_evidence.py -> gate garch
    T = tempfile.mkdtemp(prefix='arch_evidence_test_'); D = os.path.join(T, 'arch'); E = os.path.join(T, 'evidence'); loci = []
    try:
        plan = [('POS-composite', lambda: AP.plant_composite(rng, 12, 2, 5, 6000)), ('POS-composite', lambda: AP.plant_composite(rng, 20, 5, 10, 1000)), ('NEG-unrelated', lambda: AP.plant_unrelated(rng, 12, 10, 6000)),
                ('NEG-irregular', lambda: AP.plant_same_spacer_irregular(rng, 12, 2, 1000)), ('SMALL-3-units', lambda: AP.plant_composite(rng, 3, 0, 0, 1000)), ('POS-multi-family', lambda: AP.plant_multi_family(rng, 6))]
        for i, (nm, fn) in enumerate(plan):
            loc = fn(); loc.update(locus_id='SYN_L%04d' % (i + 1), chrom='SYN_chr%02d' % (i + 1)); loci.append(loc)
        AP.write_arch_dir(loci, D); env = dict(os.environ, SATCHAIN_GATE_LOGDIR=os.path.join(T, 'logs'), SATCHAIN_GATE_ACCEPT='garch_controls_grid'); py = [sys.executable, '-B', '-P', '-X', 'utf8']
        r = subprocess.run(py + [os.path.join(CODE, 'array_levels.py'), D, '--perm', '20'], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-2000:]
        LOCr = {(m['genome'], m['locus_id']): m for m in rd(os.path.join(D, 'loci.tsv'))}; F = {}
        for f in rd(os.path.join(D, 'features.tsv')): F.setdefault((f['genome'], f['locus_id']), []).append(f)
        rows, Tk = AP.assoc_test(LOCr, F, 'fine', 50, 1)                          # the edge tables in the stored form (the script itself also draws figures: not run here)
        wr(os.path.join(D, 'assoc_edges_fine.tsv'), [dict(level='fine', genome=x['genome'], scope='all', edge=x['edge'], observed=x['observed'], n_loci=x['n_loci'], null_order_mean=0, null_order_sd=round(x['null_order_sd'], 2),
                                                          z_order=round(x['z_order'], 2), p_order=x['p_order'], null_strand_sd=round(x['null_strand_sd'], 2), z_strand=round(x['z_strand'], 2), p_strand=x['p_strand'], over_represented=x['over_represented']) for x in rows])
        import feature_association_graph as FG
        wr(os.path.join(D, 'assoc_edges_per_locus_fine.tsv'), [dict(level='fine', genome=k[0], locus_id=k[1], edge=f'{e[1]}{e[2]} -> {e[4]}{e[5]}', observed=n) for k, t in Tk.items() for e, n in FG.edges(t).items()])
        r = subprocess.run(py + [os.path.join(CODE, 'arch_evidence.py'), '--arch', D, '--out', E, '--quick', '--reps', '2', '--seed', '3'], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-3000:]
        R = rd(os.path.join(E, 'arch_evidence_loci.tsv')); S = {(x['locus_id'], x['structure']): x for x in R}; n_struct = len({x['structure'] for x in R})
        assert len(R) == len(loci) * n_struct and all(x['evidence_status'] in ES.STATUS and x['status_reason'] for x in R), len(R)
        assert {m['locus_id']: m['arch_class'] for m in rd(os.path.join(D, 'loci.tsv'))} == {x['locus_id']: x['arch_class'] for x in R}                  # classes copied, not changed
        assert S[('SYN_L0001', 'recurrent_composite_unit')]['test_passed'] == 'yes' and S[('SYN_L0001', 'recurrent_composite_unit')]['evidence_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL')
        assert S[('SYN_L0003', 'recurrent_spacer_sequence')]['test_passed'] == 'no' and S[('SYN_L0003', 'recurrent_spacer_sequence')]['evidence_status'] in ('UNRESOLVED', 'NOT_DETECTED_WITH_VALIDATED_POWER')
        assert S[('SYN_L0003', 'regular_unit_length')]['observed'] == 'yes' and S[('SYN_L0004', 'regular_unit_length')]['test_passed'] in ('yes', 'no')
        assert S[('SYN_L0001', 'unit_period_given_interruption_lengths')]['test_passed'] == 'yes' and S[('SYN_L0004', 'unit_period_given_interruption_lengths')]['test_passed'] == 'no'
        assert S[('SYN_L0001', 'spacer_orientation_coupled')]['test_passed'] == 'yes'
        assert all(S[('SYN_L0005', s)]['evidence_status'] == 'NOT_TESTED' for s in ('recurrent_spacer_sequence', 'regular_unit_length', 'recurrent_composite_unit', 'unit_composition_similarity'))            # 3 units: never an absence
        assert S[('SYN_L0005', 'recurrent_spacer_sequence')]['observed'] == 'yes'                                                                    # the observation is kept
        assert S[('SYN_L0006', 'multi_block_unit')]['test_passed'] == 'yes' and S[('SYN_L0001', 'multi_family_motif')]['evidence_status'] == 'NOT_TESTED'
        for x in R:                                                                # no absence without a validated method and power
            if x['evidence_status'] == 'NOT_DETECTED_WITH_VALIDATED_POWER': assert x['method_validation'] == 'VALIDATED' and float(x['cell_power']) >= ES.MIN_POWER, x
            if x['evidence_status'] == 'SUPPORTED': assert x['method_validation'] == 'VALIDATED', x
        PR = rd(os.path.join(E, 'arch_evidence_promoted.tsv')); assert all(x['evidence_status'] == 'SUPPORTED' for x in PR) and len(PR) == sum(1 for x in R if x['evidence_status'] == 'SUPPORTED')
        gate = lambda ev: subprocess.run(py + [os.path.join(CODE, 'gates_arch.py'), 'garch', '--tree', T, '--arch', D, '--evidence', ev], capture_output=True, text=True, env=env)
        r = gate(E); assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-2000:]
        assert 'FAIL(ACCEPTED) garch_controls_grid' in r.stdout                    # the small test grid is never a production control set
        def tampered(name, fn):
            E2 = os.path.join(T, name); shutil.copytree(E, E2); fn(E2); r = gate(E2); assert r.returncode == 1, (name, r.stdout[-1500:]); return r.stdout
        def t_promote(E2):
            x = rd(os.path.join(E2, 'arch_evidence_loci.tsv')); bad = next(y for y in x if y['evidence_status'] != 'SUPPORTED'); p = rd(os.path.join(E2, 'arch_evidence_promoted.tsv')); AP.wr(os.path.join(E2, 'arch_evidence_promoted.tsv'), p + [bad], list(bad.keys()))
        def t_absence(E2):
            x = rd(os.path.join(E2, 'arch_evidence_loci.tsv')); y = next(z for z in x if z['evidence_status'] == 'NOT_TESTED'); y.update(evidence_status='NOT_DETECTED_WITH_VALIDATED_POWER'); AP.wr(os.path.join(E2, 'arch_evidence_loci.tsv'), x, list(x[0].keys()))
        def t_controls(E2):
            x = rd(os.path.join(E2, 'arch_evidence_controls.tsv')); y = next(z for z in x if z['method_validation'] == 'FAILED_VALIDATION'); y['method_validation'] = 'VALIDATED'; AP.wr(os.path.join(E2, 'arch_evidence_controls.tsv'), x, list(x[0].keys()))
        def t_missing(E2):
            x = rd(os.path.join(E2, 'arch_evidence_loci.tsv')); AP.wr(os.path.join(E2, 'arch_evidence_loci.tsv'), x[1:], list(x[0].keys()))
        assert 'FAIL  garch_promoted_only_supported' in tampered('t1', t_promote)
        o = tampered('t2', t_absence); assert 'FAIL  garch_no_absence_without_power' in o and 'FAIL  garch_status_consistent' in o
        assert 'FAIL  garch_controls_limits' in tampered('t3', t_controls)
        assert 'FAIL  garch_one_status' in tampered('t4', t_missing)
    finally: shutil.rmtree(T, ignore_errors=True)
    print(f'ALL TESTS PASSED ({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
