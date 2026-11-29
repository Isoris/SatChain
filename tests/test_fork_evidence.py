"""unit tests of fork_evidence.py / module_test.py on synthetic sequences (no pipeline data): python -B -P -X utf8 tests/test_fork_evidence.py
Cases: microsatellite, random-unit tandem, (AC)n-E module, 3x multiple, lattice offset (consensus shorter / longer than the spacing),
long unit with indels, scattered class (copies singly among sister classes), inverted tandem (copies alternate orientation), two domains
(one inversion), palindromic unit, step-03 strand patterns; lag table against the direct lag; tract analysis; BH; the
thresholds of both test versions (v1 fixed lag reproduces the v4.9 delta; v2 adjacent copy); and one end-to-end run of the command line
on a synthetic genome (copies in = copies in segments, deterministic output, untestable never written as 0), and its resume case (a run
stopped hard after 2 saved array batches and resumed gives the tables of the uninterrupted run; a checkpoint of other settings is set aside).
Round F1c (2026-11-29): the full control grid with its thresholds and counts of record is tests/controls_fork_evidence_full.py (a statistical control
step, 10-30 min); this file runs the real run_controls on a REDUCED set (every cell, 1 stretch per cell) and stays under 5 minutes from a cold start.
FORK_EVIDENCE_CONTROLS_CACHE (optional, a FULL controls pickle of this code version): the reduced rows are then also compared with the full run."""
import csv, hashlib, os, random, subprocess, sys, tempfile
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(HERE, '..', 'code'); sys.path.insert(0, CODE)
import numpy as np
import fork_evidence as fe, module_test


def main():
    rng = random.Random(5)
    rnd = lambda n: ''.join(rng.choice('ACGT') for _ in range(n))

    # ---- lag table = direct lag (gr2), with N
    s = rnd(3000); s = s[:500] + 'N' * 40 + s[540:]; a = fe.enc(s); T = fe.lag_table(a, 700)
    for p in (1, 2, 3, 7, 50, 213, 699): assert abs(T[p] - fe.lag(a, p)) < 1e-12, (p, T[p], fe.lag(a, p))

    # ---- tract analysis of a consensus
    t = fe.tracts('ACACACACAC', 6); assert t['pure'] and t['min_period'] == 2 and t['motif'] == 'AC', t
    t = fe.tracts('ACACACACACACACACACACACAGCTTACACACAC', 6); assert not t['pure'] and t['candidate'] and t['motif'] == 'AC' and 'GCTT' in t['e_seq'] and len(t['probe']) >= 8, t
    u = rnd(60); t = fe.tracts(u, 9); assert not t['pure'] and not t['candidate'], t
    t = fe.tracts('GATTACAGGCTAACGTTGCA' + 'A' * 20 + rnd(150), 6); assert t['has_tract'] and t['e_seq'] and not t['candidate'] and t['share'] < 0.5, t     # a monomer with a poly-A tract is not a compound candidate
    t = fe.tracts('AGAT', 6); assert t['pure'] and t['min_period'] == 4
    t = fe.tracts('AAGAGGTCC' * 4, 6); assert not t['pure'], t                    # a 9-bp motif is no primitive motif under 1-6 bp ...
    t = fe.tracts('AAGAGGTCC' * 4, 9); assert t['pure'] and t['min_period'] == 9, t   # ... and is one under 1-9 bp

    # ---- BH and the module statistic
    q = module_test.bh([0.001, 0.02, 0.03, 0.5]); assert abs(q[0] - 0.004) < 1e-12 and abs(q[3] - 0.5) < 1e-12 and all(q[i] <= q[i + 1] for i in range(3)), q
    S, M = module_test.S_mat(np.array([[0, 31, 62, 93, 124, 155]])); assert S[0] == 1.0 and M[0] == 31.0

    # ---- adjacent-copy identity: exact tandem = 1, at the true spacing whatever the consensus length; windows re-anchored
    u = rnd(200); a = fe.enc(u * 12)
    for L in (189, 200, 212):
        q_, w_, m_, xs = fe.adj_plan(len(a), L); v, sp = fe.adj_measure(a.tobytes(), xs, q_, w_, locate=True)
        assert abs(v - 1.0) < 1e-9 and abs(float(np.median(sp)) - 200) < 1e-9, (L, v, sp)

    # ---- synthetic controls (round F1c 2026-11-29: the FULL grid with its thresholds and counts of record is tests/controls_fork_evidence_full.py, a
    # statistical control step of 10-30 min; a test file stays under 5 minutes). Here: the REAL run_controls on a REDUCED set = every one of its 486 cells,
    # 1 stretch per cell (1 in 20 where a cell holds 40 or more), all stretches drawn in the order of the full run, so an evaluated stretch has the values
    # and the label it has in the full run. The thresholds of the adjacent-copy and strand-aware versions are those of the full run of record (BASE, asserted
    # to 1e-12 by the control step); the fixed-lag thresholds are measured here in full and must equal BASE. What this checks: the wiring of every control
    # type through evaluation, decision, cells and validation. Rates of the reduced set are printed and never asserted as rates of a check.
    BASE = {1: {6: (0.004128685929668009, 0.681979), 9: (0.0030064755653659184, 0.668472)}, 2: {6: (0.05627771645284791, 0.5923449113163735), 9: (0.09917645947757173, 0.5388983500237863)},
            3: {6: (0.05797037297938289, 0.5923449113163735), 9: (0.11496005817153274, 0.5388983500237863)}}
    import pickle, time
    t_ctl = time.time()
    with Pool(2) as pool: rows, summ = fe.run_controls(lambda f, xs: pool.map(f, xs, chunksize=1), subset=lambda ck, n: range(max(1, n // 20)), thr_given=BASE)
    print(f'reduced controls: {len(rows)} rows in {time.time() - t_ctl:.0f} s')
    assert all(abs(fe.THR[v][mm][i] - BASE[v][mm][i]) < 1e-12 for v in BASE for mm in BASE[v] for i in (0, 1)), ('thresholds differ from the run of record', fe.THR)      # v1 measured here; v2, v3 given
    CTL = {'NEG-microsat', 'POS-synthetic', 'NEG-microsat-v2', 'POS-synthetic-compound', 'POS-synthetic-3x-multiple', 'POS-synthetic-grid', 'NEG-shuffled-grid', 'POS-synthetic-polyA-unit', 'POS-synthetic-lattice-offset',
           'POS-inverted-tandem', 'POS-two-domain', 'NEG-palindromic-unit', 'NEG-synthetic-compound-scattered', 'POS-synthetic-compound-lowshare', 'NEG-monomer-with-tract', 'POS-interleaved-variants', 'NEG-unrelated-inserts',
           'POS-synthetic-3x-multiple-divergent', 'NEG-distinct-3-block', 'POS-multi-transition', 'NEG-gap-direct'}
    assert {r['control'] for r in rows} == CTL and {r['micro_motif_range'] for r in rows} == {'1-6', '1-9'}, sorted({r['control'] for r in rows} ^ CTL)      # every control type of the full grid is there
    cells = fe.control_cells(rows, '1-6'); srows = fe.strand_controls(); cells += fe.strand_cells(srows); VAL = fe.validate_checks(cells)
    print('  reduced set, per-cell reading (NOT the validation of record: 1 stretch per cell):')
    for chk in fe.CHECKS: print(f'    {chk}: {VAL[chk]["validation"]} | {VAL[chk]["text"]}'[:260])
    assert set(VAL) == set(fe.CHECKS) and {c['kind'] for c in cells} == {'POS', 'NEG', 'REPORTED'} and all(any(c['check'] == chk and c['kind'] == k and c['n'] > 0 for c in cells) for chk in fe.CHECKS for k in ('POS', 'NEG')), 'a check without POS- or NEG- cells'
    low = [r for r in rows if r['control'] == 'POS-synthetic-compound-lowshare']; assert low and all(r['evidence_label'] != 'compound_module' for r in low), 'a rescue-lane unit was promoted to compound_module'
    full = os.environ.get('FORK_EVIDENCE_CONTROLS_CACHE', '')      # OPTIONAL: with the full controls of THIS code version, every row of the reduced set must be a row of the full run, field for field
    if full and os.path.exists(full):
        with open(full, 'rb') as fh: thr_f, rows_f, _ = pickle.load(fh)
        key = lambda r: repr(sorted((k, str(v)) for k, v in r.items())); have = set(key(r) for r in rows_f); miss = [r for r in rows if key(r) not in have]
        assert not miss and all(abs(thr_f[v][mm][i] - BASE[v][mm][i]) < 1e-12 for v in BASE for mm in BASE[v] for i in (0, 1)), (len(miss), miss[:1])
        print(f'  reduced set against the full controls {full}: all {len(rows)} rows are rows of the full run, field for field')
    else: print('  reduced set against the full controls: SKIPPED (FORK_EVIDENCE_CONTROLS_CACHE not set); not a pass')
    cache0 = os.path.join(tempfile.mkdtemp(prefix='fe_ctl_'), 'controls_reduced.pkl')      # handed to the end-to-end runs below as their controls cache (reduced rows, thresholds of record)
    with open(cache0, 'wb') as fh: pickle.dump((fe.THR, rows, summ), fh)
    # the old default NEG- family-name rule is gone, and reproducible on request; the strand call of the controls follows the step-03 formula
    assert fe.NEG_REGEX_BEFORE_FE3 == r'Sat(Micro|LowC)_'
    u_ = ''.join(random.Random(77).choice('ACGT') for _ in range(120)); assert fe.step03_strand_call(u_, u_)[0] == '+' and fe.step03_strand_call(fe.rc(u_), u_)[0] == '-' and fe.step03_strand_call(u_, u_)[2] == 100.0
    assert fe.strand_codes('+', 5.0, 95.0, False) == (1, 0) and fe.strand_codes('-', 12.0, 85.0, False) == (-1, -1) and fe.strand_codes('+', 50.0, 99.0, True) == (0, 0) and fe.strand_codes('+', 12.0, 70.0, False) == (1, 0)
    R4 = (True, '')
    def label(seq, cons, rule='legacy_v49', key='t', v=2, **kw):
        a = fe.enc(seq[:fe.CAP]); ev = fe.evaluate(a, cons, len(cons), (key,), **kw); m = ev['mod'].get(fe.MM[rule])
        return fe.decide(len(cons), ev, rule, v, R4, None, fe.mod_call(m, m.get('P')) if m else None), ev

    # 1 microsatellite: (AC)n with 5 % substitutions, read as a 30-bp class whose consensus is (AC)15, and as a class with a noisy consensus
    ms = fe.mutate('AC' * 1000, 0.05, 0.01, rng)
    for v in (1, 2):
        o, ev = label(ms, 'AC' * 15, v=v); assert o['label'] == 'motif_tract' and o['hier'] == 'simple_LowC', o
        o, ev = label(ms, 'ACACACACTCACACACACACACGCACACAC', v=v); assert o['label'] == 'motif_tract', o
        # a microsatellite read with a consensus that is NOT a motif repeat: R3 must explain it
        o, ev = label('AC' * 1000, 'ACACACACACGTTGCAACACACACACAC', v=v); assert o['R3'] == 'explained' and o['label'] == 'motif_tract', (v, o)

    # 2 random-unit tandem (monomer satellite), 25 bp and 180 bp, 10 % substitutions
    for L in (25, 180):
        u = rnd(L); seq = ''.join(fe.mutate(u, 0.10, 0.01, rng) for _ in range(max(30, 3000 // L)))
        for v in (1, 2):
            o, ev = label(seq, u, key=f'mono{L}', v=v); assert o['label'] == 'monomer_satellite' and o['R1'] == 'pass' and o['R2'] == 'pass' and o['R3'] == 'not_explained', (L, v, o)
            o2, _ = label(seq, u, rule='design', key=f'mono{L}', v=v); assert o2['label'] == 'monomer_satellite', o2
        npass = 0                                                # NEG-shuffled: the same bases without the period; one shuffle passes R2 by chance at about 1 / 51
        for i in range(40):
            b = fe.enc(seq); np.random.default_rng(i).shuffle(b); sh = ''.join('NACGT'[x] for x in b)
            o3, _ = label(sh, u, key=f'shuf{L}_{i}', want_r1=False, want_module=False, want_spectrum=False); npass += o3['label'] == 'monomer_satellite'
            assert o3['label'] in ('unresolved', 'monomer_satellite'), o3
        assert npass <= 8, (L, npass)
    # R4 fails -> unresolved with the reason, never monomer_satellite
    a = fe.enc(seq); ev = fe.evaluate(a, u, len(u), ('r4',)); o = fe.decide(len(u), ev, 'legacy_v49', 2, (False, '3 copies at >= 80 % (< 8)'), None, None)
    assert o['label'] == 'unresolved' and 'R4 fail' in o['reason'], o

    # 3 (AC)n-E module: (AC)9-13 + a fixed 9-bp E, 40 modules: compound_module, never monomer_satellite by its 31-bp length
    E = 'GCTTAGGTC'; seq = ''.join(fe.mutate('AC' * rng.randint(9, 13) + E, 0.02, 0.0, rng) for _ in range(40)); cons = 'AC' * 11 + E
    o, ev = label(seq, cons, key='cmp'); m = ev['mod'][6]
    assert ev['tr'][6]['candidate'] and m['state'] == 'tested' and m['n'] >= 30, (ev['tr'][6], m)
    assert o['label'] in ('compound_module', 'motif_tract') and o['label'] != 'monomer_satellite', o      # R3 is asked first; when it does not explain, the module test decides
    if o['label'] == 'compound_module': assert o['status'] == 'supported_compound_model' and o['hier'] == 'compound_LowC', o
    o1, _ = label(seq, cons, key='cmp', v=1); assert o1['label'] == 'compound_module', o1
    assert fe.mod_result(m, m['P']) in ('module_support', 'module_call_not_shift_stable', 'no_module_support')
    # the same compound consensus on a stretch where the E part occurs twice only: never monomer_satellite
    seq2 = 'AC' * 200 + E + 'AC' * 150 + E + 'AC' * 200
    o, ev = label(seq2, cons, key='cmp2'); assert o['label'] in ('unresolved', 'motif_tract'), o
    if o['label'] == 'unresolved': assert 'module test untestable' in o['reason'] and o['status'] == 'candidate_only', o

    # 4 3x multiple: unit = 3 diverged copies (5 %) of a 70-bp sub-unit; R1 reports k = 3 and the sub-unit period; copies are not touched
    sub = rnd(70); unit = ''.join(fe.mutate(sub, 0.05, 0.0, rng) for _ in range(3)); seq = ''.join(fe.mutate(unit, 0.02, 0.005, rng) for _ in range(30))
    for v in (1, 2):
        o, ev = label(seq, unit, key='mul', v=v)
        assert o['R1'] == 'fail' and o['sub']['k'] == 3 and abs(o['sub']['p'] - 70) <= 2 and o['label'] == 'unresolved', (v, o)
        assert o['status'] in ('supported_monomer_reduction', 'ambiguous_keep_parent') and o['status_source'] == 'fork_R1', o
    # an exact 3x multiple: the shorter period explains the stretch equally well
    seq = ''.join(fe.mutate(sub * 3, 0.02, 0.0, rng) for _ in range(30))
    for v in (1, 2):
        o, ev = label(seq, sub * 3, key='mul2', v=v); assert o['R1'] == 'fail' and o['status'] == 'supported_monomer_reduction', (v, o)
    # untestable is written as untestable (stretch shorter than two units), never as 0
    for v in (1, 2):
        o, ev = label(sub * 3, sub * 3, key='short', v=v); assert o['R2'] == 'untestable' and o['R3'] == 'untestable' and o['label'] == 'unresolved' and 'untestable' in o['reason'], o

    # 5 lattice offset: a 200-bp tandem read with a consensus of 189 bp and of 212 bp (spacing within +-6 % of the consensus length): v2 reads the true spacing, v1 does not see the period
    u = rnd(200); seq = ''.join(fe.mutate(u, 0.05, 0.01, rng) for _ in range(30))
    for cons in (u[:189], u + u[:12]):
        o, ev = label(seq, cons, key=f'off{len(cons)}'); assert o['label'] == 'monomer_satellite' and abs(ev['period'] - 200) <= 2, (len(cons), o, ev['period'])
        o1, _ = label(seq, cons, key=f'off{len(cons)}', v=1); assert o1['label'] == 'unresolved', o1
        assert fe.spectrum_relation(fe.evaluate(fe.enc(seq), cons, len(cons), ('sp',)), len(cons)) in ('within_window', 'outside_window')

    # 6 long unit with indels: 400 bp, 10 % substitutions, 5 % indels, 15 copies: the fixed lag collapses, the adjacent-copy identity does not
    u = rnd(400); seq = ''.join(fe.mutate(u, 0.10, 0.05, rng) for _ in range(15))
    o, ev = label(seq, u, key='long'); assert o['label'] == 'monomer_satellite' and ev['adj'] > 0.6 and ev['adj'] > ev['adj_shuf_max'], (o, ev['adj'], ev['adj_shuf_max'])
    assert ev['lag_unit'] < 0.5 < ev['adj'], (ev['lag_unit'], ev['adj'])      # the fixed lag has decayed (it may still pass R2 on a random unit; see POS-synthetic-polyA-unit for the case where it fails)

    # 7 inverted tandem: copies alternate orientation (U, rc U, U, ...): not periodic window to next window, periodic against the reverse complement
    u = rnd(150); seq = ''.join(fe.mutate(u if j % 2 == 0 else fe.rc(u), 0.08, 0.01, rng) for j in range(30))
    o, ev = label(seq, u, key='inv'); o3, _ = label(seq, u, key='inv', v=3)
    # (the direct identity of an alternating tandem may sit just above its 50 shuffles by chance: excess ~0.005 here, explained by nothing -> unresolved)
    assert o['label'] == 'unresolved' and o3['label'] == 'monomer_satellite' and fe.orientation(ev) == ('inverted', True) and ev['inv_share'] >= 0.9, (o, o3, fe.orientation(ev))
    # 8 two domains: one inversion in the middle: periodic on the direct strand on both sides, the flip is reported, the label does not change
    first = ''.join(fe.mutate(u, 0.08, 0.01, rng) for _ in range(15)); seq = first + ''.join(fe.mutate(fe.rc(u), 0.08, 0.01, rng) for _ in range(15))
    o, ev = label(seq, u, key='two'); o3, _ = label(seq, u, key='two', v=3)
    assert o['label'] == o3['label'] == 'monomer_satellite' and fe.orientation(ev)[0] == 'direct' and ev['inv_share'] < 0.5, (o, o3, fe.orientation(ev), ev['inv_share'])
    assert fe.inversion_point(ev) != '' and -15 <= fe.inversion_point(ev) - len(first) <= 165, (fe.inversion_point(ev), len(first))
    # 9 palindromic unit (its own reverse complement): direct tandem; direct and inverted are the same sequence, flagged, never inverted only
    h = rnd(75); p = h + fe.rc(h); seq = ''.join(fe.mutate(p, 0.08, 0.01, rng) for _ in range(30))
    o, ev = label(seq, p, key='pal'); o3, _ = label(seq, p, key='pal', v=3)
    assert o['label'] == o3['label'] == 'monomer_satellite' and fe.orientation(ev)[0] == 'both' and ev['self_rc'][1] == 'yes' and fe.inversion_point(ev) == '', (o, fe.orientation(ev), ev['self_rc'])
    assert fe.self_revcomp('AT')[1] == 'yes' and fe.self_revcomp('ACGT')[1] == 'yes' and fe.self_revcomp('AC')[1] == 'no' and fe.self_revcomp(rnd(200))[1] == 'no'
    # a direct tandem stays direct, and its strand-aware label is its label
    seq = ''.join(fe.mutate(u, 0.08, 0.01, rng) for _ in range(30)); o, ev = label(seq, u, key='dir'); o3, _ = label(seq, u, key='dir', v=3)
    assert o['label'] == o3['label'] == 'monomer_satellite' and fe.orientation(ev)[0] == 'direct' and fe.inversion_point(ev) == '', (o, o3, fe.orientation(ev))
    # step-03 strand pattern of a stretch
    sp = fe.strand_pattern
    assert sp([1] * 6, list(range(6)))[0] == 'single_strand' and sp([1, -1] * 4, list(range(8)))[0] == 'alternating' and sp([1, 1, 1, -1, -1, -1], [0, 10, 20, 30, 40, 50])[:3] == ('two_domains', 0.5, 30)
    assert sp([1, 1, -1, 1, 1, 1, -1, 1], list(range(8)))[0] == 'scattered_flips' and sp([1, 0, 0, 0, 0], list(range(5)))[0] == 'uncertain' and sp([1, 1, 1], [0, 1, 2])[0] == 'uncertain'

    # ---- end to end: a synthetic genome with one array of each kind
    def write(p, text):
        with open(p, 'w', encoding='utf-8', newline='\n') as fh: fh.write(text)
    with tempfile.TemporaryDirectory() as td:
        u180 = rnd(180); uA = rnd(60); uB = fe.mutate(uA, 0.10, 0.0, rng); uC = fe.mutate(uA, 0.10, 0.0, rng)       # three homologous sub-units (10 % apart), as the s1/s2/s3 slots of a reduced multiple
        parts = [('micro', ['AC' * 15] * 60, 'AC' * 15), ('mono', [fe.mutate(u180, 0.05, 0.0, rng) for _ in range(20)], u180),
                 ('comp', [fe.mutate('AC' * rng.randint(9, 13) + E, 0.02, 0.0, rng) for _ in range(40)], 'AC' * 11 + E)]
        chrom = []; pos = [0]; copies = []; consrows = []; arrays = []
        def spacer(n): chrom.append(rnd(n)); pos[0] += n
        def copy(aid, k, c, idt='95.0', strand='+', margin='25.0'): copies.append((aid, pos[0], pos[0] + len(c), k, idt, strand, margin)); chrom.append(c); pos[0] += len(c)
        spacer(500)
        for i, (name, cs, cons) in enumerate(parts, 1):
            aid = f'Syn_SAT{i:05d}'; a0 = pos[0]
            for c in cs: copy(aid, 'C01', c)
            consrows.append((aid, 'C01', cons)); arrays.append((aid, a0, pos[0])); spacer(500)
        aid = 'Syn_SAT00004'; a0 = pos[0]                                 # three classes that alternate (sub-unit slots): tested on the interleaved stretch
        for j in range(15):
            for k, uu in (('C01s1', uA), ('C01s2', uB), ('C01s3', uC)): copy(aid, k, fe.mutate(uu, 0.03, 0.0, rng), '96.0')
        consrows += [(aid, 'C01s1', uA), (aid, 'C01s2', uB), (aid, 'C01s3', uC), (aid, 'C09', rnd(50))]; arrays.append((aid, a0, pos[0])); spacer(500)     # C09: a consensus row without copies
        aid = 'Syn_SAT00005'; a0 = pos[0]; uM = rnd(150); uV = fe.mutate(uM, 0.08, 0.0, rng)      # a scattered class: every 7th copy of a 150-bp tandem is a copy of the variant class C02
        for j in range(70): copy(aid, 'C02' if j % 7 == 3 else 'C01', fe.mutate(uV if j % 7 == 3 else uM, 0.03, 0.01, rng), '94.0')
        consrows += [(aid, 'C01', uM), (aid, 'C02', uV)]; arrays.append((aid, a0, pos[0])); spacer(500)
        aid = 'Syn_SAT00006'; a0 = pos[0]; uI = rnd(120)      # an inverted tandem: copies alternate orientation; step 03 gives the strand of every copy
        for j in range(30): copy(aid, 'C01', fe.mutate(uI if j % 2 == 0 else fe.rc(uI), 0.04, 0.0, rng), '95.0', '+' if j % 2 == 0 else '-', '5.0' if j % 3 == 0 else '25.0')      # FE6: every third copy resolved by step 03 (margin 5) but not under the strict rule
        consrows += [(aid, 'C01', uI)]; arrays.append((aid, a0, pos[0])); spacer(500)
        aid = 'Syn_SAT00007'; a0 = pos[0]; uT = rnd(120); flip7 = None      # two domains: 15 copies, then 15 copies on the other strand
        for j in range(30):
            if j == 15: flip7 = pos[0]
            copy(aid, 'C01', fe.mutate(uT if j < 15 else fe.rc(uT), 0.04, 0.0, rng), '95.0', '+' if j < 15 else '-')
        consrows += [(aid, 'C01', uT)]; arrays.append((aid, a0, pos[0])); spacer(500)
        aid = 'Syn_SAT00008'; a0 = pos[0]; u8 = rnd(100); seg8 = []      # FE9: one class in two segments: 20 direct copies, 300 bp of other sequence, 14 copies that alternate orientation
        for j in range(20): copy(aid, 'C01', fe.mutate(u8, 0.04, 0.0, rng))
        spacer(300); seg8.append(pos[0])
        for j in range(14): copy(aid, 'C01', fe.mutate(u8 if j % 2 == 0 else fe.rc(u8), 0.04, 0.0, rng), '95.0', '+' if j % 2 == 0 else '-')
        consrows += [(aid, 'C01', u8)]; arrays.append((aid, a0, pos[0])); spacer(500)
        g = ''.join(chrom); fa = os.path.join(td, 'syn.fa'); write(fa, '>chrS\n' + '\n'.join(g[i:i + 60] for i in range(0, len(g), 60)) + '\n')
        write(fa + '.fai', f'chrS\t{len(g)}\t6\t60\t61\n')
        d = os.path.join(td, 's03'); os.makedirs(d)
        write(os.path.join(d, '02_satellite_arrays.tsv'), 'array_id\tchrom\tstart_0based\tend\n' + ''.join(f'{a}\tchrS\t{s0}\t{e0}\n' for a, s0, e0 in arrays))
        write(os.path.join(d, '03_array_consensus.tsv'), 'array_id\tmonomer_class\tconsensus_length_bp\tconsensus_sequence\n' + ''.join(f'{a}\t{k}\t{len(c)}\t{c}\n' for a, k, c in consrows))
        write(os.path.join(d, '03_monomer_copies.tsv'), 'array_id\tchrom\tgenomic_start_0based\tgenomic_end\tmonomer_class\tbest_alignment_identity\tstrand\tstrand_status\torientation_margin\n'
              + ''.join(f'{a}\tchrS\t{s0}\t{e0}\t{k}\t{idt}\t{st}\tresolved\t{mg}\n' for a, s0, e0, k, idt, st, mg in copies))
        # FE3: a curated NEG- list by COORDINATES (the microsatellite array), and a baseline table that does not exist (the regression report must be skipped, not fail)
        curp = os.path.join(td, 'neg_curated.tsv'); write(curp, 'chrom\tstart0\tend\tnote\n' + f'chrS\t{arrays[0][1]}\t{arrays[0][2]}\tplanted (AC)n array\n')
        cache = cache0      # the synthetic controls (computed above or given) are read by every run (they do not depend on the genome)
        md5 = {}
        def tables(dest):      # the final tables; evidence_summary.tsv without its 'run' rows (wall time, workers, memory, checkpoint counts)
            out = {f: hashlib.md5(open(os.path.join(dest, f), 'rb').read()).hexdigest() for f in sorted(os.listdir(dest)) if f.endswith('.tsv') and f != 'evidence_summary.tsv'}
            out['summary_without_run_rows'] = hashlib.md5(''.join(l for l in open(os.path.join(dest, 'evidence_summary.tsv'), encoding='utf-8') if l.split('\t')[1:2] != ['run']).encode()).hexdigest()
            return out
        fe_cmd = [sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(CODE, 'fork_evidence.py'), '--genome', 'Syn', '--set', f'existing={d}', '--fasta', fa, '--controls-cache', cache, '--neg-classes', curp, '--baseline-classes', os.path.join(td, 'no_such_older_table.tsv')]
        for run in ('a', 'b'):
            dest = os.path.join(td, 'out_' + run)
            r = subprocess.run(fe_cmd + ['--dest', dest, '--workers', '2' if run == 'a' else '1'], capture_output=True, text=True)
            assert r.returncode == 0, r.stdout + r.stderr
            md5[run] = tables(dest)
        assert md5['a'] == md5['b'], 'output differs between two runs (2 workers and 1 worker)'
        # resume equivalence (checkpoint.py): batches of 2 arrays, the process stops hard after 2 saved batches, a second call resumes; final tables = run a
        dr = os.path.join(td, 'out_resume'); cmd = fe_cmd + ['--dest', dr, '--workers', '2', '--batch-arrays', '2']
        r = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, FORK_EVIDENCE_STOP_AFTER='2'))
        assert r.returncode == 9 and 'stopped after 2 saved units' in r.stdout and not os.path.exists(os.path.join(dr, 'evidence_classes.tsv')), r.stdout + r.stderr
        r = subprocess.run(cmd, capture_output=True, text=True); assert r.returncode == 0 and 'resuming: 2 units already saved' in r.stdout, r.stdout + r.stderr
        assert tables(dr) == md5['a'], 'a run stopped and resumed differs from the uninterrupted run'
        r = subprocess.run(cmd + ['--batch-arrays', '3'], capture_output=True, text=True)      # other settings: the checkpoint is set aside, not mixed in
        assert r.returncode == 0 and 'not reused' in r.stdout and tables(dr) == md5['a'], r.stdout + r.stderr
        C = {(r['array_id'], r['monomer_class']): r for r in csv.DictReader(open(os.path.join(dest, 'evidence_classes.tsv'), encoding='utf-8'), delimiter='\t')}
        assert C[('Syn_SAT00001', 'C01')]['evidence_label'] == 'motif_tract' and C[('Syn_SAT00001', 'C01')]['evidence_label_fixedlag'] == 'motif_tract', C[('Syn_SAT00001', 'C01')]
        assert C[('Syn_SAT00002', 'C01')]['evidence_label'] == 'monomer_satellite' and C[('Syn_SAT00002', 'C01')]['size_bin_design'] == 'satellite' and C[('Syn_SAT00002', 'C01')]['stretch_type'] == 'own'
        r = C[('Syn_SAT00003', 'C01')]      # independent fields are written whatever the label
        assert r['evidence_label'] in ('compound_module', 'motif_tract') and r['size_bin_design'] == 'mini' and r['tract_motif'] == 'AC' and r['e_part_present'] == 'yes' and E[:4] in r['e_part_seq'] + r['e_part_seq'], r
        assert r['module_test_result'] in ('module_support', 'module_call_not_shift_stable', 'no_module_support') and float(r['motif_tract_share_of_unit']) >= 0.5, r
        for k in ('C01s1', 'C01s2', 'C01s3'):
            r = C[('Syn_SAT00004', k)]; assert r['stretch_type'] == 'interleaved' and r['evidence_label'] == 'monomer_satellite' and r['evidence_label_own_stretch_only'] == 'unresolved', r
        r = C[('Syn_SAT00004', 'C09')]; assert r['evidence_label'] == 'unresolved' and r['test_R2_periodic'] == 'untestable' and 'no copies' in r['label_reason'], r
        r = C[('Syn_SAT00005', 'C02')]      # the scattered class: tested on the tandem run of its sister class in v2, unresolved in v1
        assert r['stretch_type'] == 'array_run' and r['evidence_label'] == 'monomer_satellite' and r['evidence_label_fixedlag'] == 'unresolved' and r['stretch_source_fixedlag'] == 'own', r
        assert int(r['stretch_class_copies']) == 10 and int(r['stretch_copies_all_classes']) == 70 and abs(float(r['stretch_period_bp']) - 150) <= 2 and r['spectrum_period_relation'] == 'within_window', r
        assert C[('Syn_SAT00005', 'C01')]['stretch_type'] == 'own' and C[('Syn_SAT00005', 'C01')]['evidence_label'] == 'monomer_satellite'
        r = C[('Syn_SAT00005', 'C01')]; assert r['periodicity_orientation'] == 'direct' and r['stretch_strand_pattern'] == 'single_strand' and r['evidence_label_strand_aware'] == 'monomer_satellite' and r['label_reason_strand_aware'] != '', r
        r = C[('Syn_SAT00006', 'C01')]      # inverted tandem: the label of this round does not change (unresolved); the strand-aware column sees it
        assert r['evidence_label'] == 'unresolved' and r['evidence_label_strand_aware'] == 'monomer_satellite' and r['periodicity_orientation'] == 'inverted' and r['stretch_strand_pattern'] == 'alternating', r
        assert abs(float(r['reverse_copy_share']) - 0.5) < 1e-6 and r['unit_self_revcomp'] == 'no' and float(r['adjacent_identity_inverted']) > 0.8, r
        r = C[('Syn_SAT00007', 'C01')]      # two domains: periodic on the direct strand, flip reported by the step-03 strands and by the sequence
        assert r['evidence_label'] == r['evidence_label_strand_aware'] == 'monomer_satellite' and r['periodicity_orientation'] == 'direct' and r['stretch_strand_pattern'] == 'two_domains' and int(r['strand_flip_position']) == flip7, r
        assert r['inversion_point_estimate'] != '' and -12 <= int(r['inversion_point_estimate']) - flip7 <= 132, (r['inversion_point_estimate'], flip7)
        assert C[('Syn_SAT00001', 'C01')]['unit_self_revcomp'] == 'no' and C[('Syn_SAT00004', 'C09')]['periodicity_orientation'] == 'untestable'
        # ---- decisions FE1-FE9 on the synthetic genome (2026-11-29)
        ESV = ('SUPPORTED', 'SUPPORTED_PROVISIONAL', 'NOT_DETECTED_WITH_VALIDATED_POWER', 'UNRESOLVED', 'NOT_TESTED')
        for r in C.values():
            for col in ('module_support_status', 'compound_rescue_status', 'array_run_status', 'r1_rescue_status', 'inversion_point_status', 'strand_flip_status'): assert r[col] in ESV, (col, r[col])
        r = C[('Syn_SAT00003', 'C01')]; assert r['compound_screen'] == 'candidate_share_ge_0p50' and r['module_support_status'] in ESV[:4] and r['compound_rescue_status'] == 'NOT_TESTED' and r['compound_candidate_strict_0p85'] in ('yes', 'no'), r      # FE1 / FE2
        assert C[('Syn_SAT00002', 'C01')]['module_support_status'] == 'NOT_TESTED' and C[('Syn_SAT00002', 'C01')]['compound_screen'] == 'no_motif_tract'
        r = C[('Syn_SAT00005', 'C02')]      # FE4: the scattered class: label from the array run, and its own series evidence (variant of the sister class: 8 % apart)
        assert r['array_run_series_support'] == 'yes' and float(r['array_run_sister_identity']) >= 85 and r['array_run_best_sister_class'] == 'C01' and r['array_run_status'].startswith('SUPPORTED') and 'pass' in r['evidence_level_class_homology'], r
        assert C[('Syn_SAT00005', 'C01')]['array_run_status'] == 'NOT_TESTED' and C[('Syn_SAT00005', 'C01')]['evidence_level_series_membership'].startswith('not_measured')
        r = C[('Syn_SAT00006', 'C01')]      # FE6 / FE7: 10 of the 30 copies are not confident under the strict rule; both labels kept, the discordance is flagged
        assert r['strand_confident_copies'] == '30' and r['strand_confident_copies_strict'] == '20' and r['strand_ambiguous_copies_strict'] == '10' and r['strand_ambiguous_copies'] == '0' and r['stretch_strand_pattern_strict'] != 'untestable', r
        assert r['strand_aware_discordant'] == 'yes' and r['strand_aware_discordance'] == 'unresolved -> monomer_satellite' and C[('Syn_SAT00002', 'C01')]['strand_aware_discordant'] == 'no', r
        assert r['inversion_point_status'] == 'NOT_TESTED' and r['strand_flip_status'] == 'NOT_TESTED', r
        r = C[('Syn_SAT00007', 'C01')]      # FE8: both estimates, each with its status and what it rests on; named a candidate orientation transition
        assert r['inversion_point_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL') and r['strand_flip_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL') and r['strand_flip_copy_index'] == '15' and int(r['inversion_point_window_bp']) == 120, r
        assert 'not a validated genomic inversion' in r['inversion_point_reason'] and 'not a validated genomic inversion' in r['strand_flip_reason'] and float(r['inversion_point_identity']) > 0.8, r
        assert C[('Syn_SAT00002', 'C01')]['inversion_point_status'] == 'UNRESOLVED' and C[('Syn_SAT00002', 'C01')]['strand_flip_status'] == 'UNRESOLVED'      # not located is never written as absent
        V = list(csv.DictReader(open(os.path.join(dest, 'evidence_validation.tsv'), encoding='utf-8'), delimiter='\t'))      # FE3: curated list by coordinates; no family-name set; the absent older table is skipped
        assert [(r['validation_set'], r['array_id'], r['agrees']) for r in V] == [('NEG-curated-motif', 'Syn_SAT00001', 'yes')], V
        SM = list(csv.DictReader(open(os.path.join(dest, 'evidence_summary.tsv'), encoding='utf-8'), delimiter='\t')); smv = {(r['section'], r['item']): r['value'] for r in SM}
        assert smv[('run', 'regression input --baseline-classes (optional; ids of an older run)')].startswith('named but absent') and smv[('run', 'NEG- family-name rule')].startswith('none')
        assert any(r['section'] == 'validation NEG-baseline-motif-name-regex' and r['value'] == 'not_scanned' for r in SM) and sum(1 for r in SM if r['section'].startswith('check validation (per cell')) == len(fe.CHECKS)
        VC = list(csv.DictReader(open(os.path.join(dest, 'evidence_validation_cells.tsv'), encoding='utf-8'), delimiter='\t')); assert {r['check'] for r in VC} == set(fe.CHECKS) and {r['kind'] for r in VC} == {'POS', 'NEG', 'REPORTED'}
        assert len(list(csv.DictReader(open(os.path.join(dest, 'evidence_strand_controls.tsv'), encoding='utf-8'), delimiter='\t'))) == 180
        segs = list(csv.DictReader(open(os.path.join(dest, 'evidence_segments.tsv'), encoding='utf-8'), delimiter='\t'))
        s8 = sorted((r for r in segs if r['array_id'] == 'Syn_SAT00008'), key=lambda r: int(r['start0']))      # FE9: the second segment of the class alternates orientation
        assert len(s8) == 2 and int(s8[1]['start0']) == seg8[0] and C[('Syn_SAT00008', 'C01')]['evidence_label'] == 'monomer_satellite', s8
        assert s8[0]['evidence_label'] == s8[0]['evidence_label_strand_aware'] == 'monomer_satellite' and s8[0]['strand_aware_discordant'] == 'no' and s8[0]['stretch_strand_pattern'] == 'single_strand', s8[0]
        assert s8[1]['label_source'] == 'segment' and s8[1]['evidence_label'] == 'unresolved' and s8[1]['evidence_label_strand_aware'] == 'monomer_satellite' and s8[1]['label_source_strand_aware'] == 'segment', s8[1]
        assert s8[1]['periodicity_orientation'] == 'inverted' and s8[1]['stretch_strand_pattern'] == 'alternating' and s8[1]['strand_aware_discordant'] == 'yes' and s8[1]['strand_aware_test_state'] == 'tested on the segment' and float(s8[1]['adjacent_identity_inverted']) > 0.8, s8[1]
        assert all(r['evidence_label_strand_aware'] and r['strand_aware_test_state'] for r in segs)
        assert sum(int(r['n_copies']) for r in segs) == len(copies)
        assert {r['label_source'] for r in segs} == {'segment', 'class'} and all(r['evidence_label'] and r['evidence_label_fixedlag'] for r in segs)
        one = [r for r in segs if r['array_id'] == 'Syn_SAT00004']; assert len(one) == 45 and all(r['label_source'] == 'class' and r['evidence_label'] == 'monomer_satellite' for r in one)
        assert all(r['label_source_strand_aware'] == 'class' and r['strand_aware_test_state'].startswith('NOT_TESTED on the segment') for r in one)
        # a class without a consensus row keeps its copies and is tested at the length of its first copy
        write(os.path.join(d, '03_array_consensus.tsv'), 'array_id\tmonomer_class\tconsensus_length_bp\tconsensus_sequence\n' + ''.join(f'{a}\t{k}\t{len(c)}\t{c}\n' for a, k, c in consrows[1:]))
        lim = os.path.join(td, 'lim.txt'); write(lim, 'Syn_SAT00001\n'); dest = os.path.join(td, 'out_c')
        r = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(CODE, 'fork_evidence.py'), '--genome', 'Syn', '--set', f'existing={d}', '--fasta', fa, '--dest', dest, '--workers', '2', '--controls-cache', cache,
                            '--limit-arrays', lim], capture_output=True, text=True)
        assert r.returncode == 0, r.stdout + r.stderr
        rows = list(csv.DictReader(open(os.path.join(dest, 'evidence_classes.tsv'), encoding='utf-8'), delimiter='\t'))
        assert len(rows) == 1 and rows[0]['unit_bp_source'].startswith('first copy') and rows[0]['n_copies'] == '60', rows
    import shutil; shutil.rmtree(os.path.dirname(cache0), ignore_errors=True)
    print('test_fork_evidence: all passed')


if __name__ == '__main__':
    main()
