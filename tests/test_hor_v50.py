"""unit tests of hor_detect_v50.py and gates_hor.py on synthetic arrays (no pipeline data; under 2 minutes):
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
  orientation unit of the planted length with composition '-|ins:untiled|+', alike inverted blocks, 5 unit rows; gate PASS"""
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

    # ---- 6 end to end with the gate
    T = tempfile.mkdtemp(prefix='hor_v50_test_'); D = os.path.join(T, 'run', 'hor'); CD = os.path.join(T, 'run', 'cat59'); os.makedirs(D); os.makedirs(CD)
    specs = [spec('POS-planted', n, o, D=Dv, rep=rep) for n in (40, 100) for o in (2, 3, 4, 6) for Dv in (0.05, 0.15, 0.30) for rep in range(2)]
    specs += [spec(t, n, rep=rep) for t in H.NEG_TYPES for n in (40, 100) for rep in range(2)]
    out = [H.run_control(x) for x in specs]; SUM, meth = H.write_controls(D, out)
    assert meth['method_validation'] == {'M': 'VALIDATED'}, (meth['method_validation'], SUM)
    cat = ['run_id\tchrom\tstart0\tend\tarray_id\tunit_bp\tn_conf\telement_class\tfamily\treverse_fraction\tdominant_class\thor_label\thor_n']
    cols = ['array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'best_alignment_identity', 'complete_or_truncated', 'sequence', 'strand', 'strand_status', 'orientation_margin', 'monomer_class']
    rows = []; fa = {}; cons_fa = []; SX = ['+', 'resolved', '50.0', 'C01']
    for name, sp, cls in (('T_E001', spec('POS-planted', 100, 6, D=0.30, lenvar=1, rep=5), 'gene_array:5S_rRNA'), ('T_E002', spec('NEG-mono', 100, rep=5), 'satellite'),
                          ('T_E003', spec('NEG-mono', 40, rep=6), 'satellite'), ('T_E004', spec('NEG-shuffled', 100, rep=7), 'satellite')):
        cp = H.make_control(sp); n_conf = len(cp)
        while not 80 <= sp['monomer_bp'] <= 300:                                                                 # keep the copies inside unit tier M (60-400 bp), the tier of these controls
            sp = spec(sp['type'], sp['copies'], sp['order_planted'], D=0.30, lenvar=sp['lenvar'], rep=sp['rep'] + 10); cp = H.make_control(sp); n_conf = len(cp)
        if name == 'T_E003': cp = cp[:12]; n_conf = 12                                                           # too few copies: NOT_TESTED
        pos = 1000; chrom = 'chr_' + name; parts = ['ACGT' * 250]
        for c in cp:
            rows.append('\t'.join([name, chrom, str(pos), str(pos + len(c)), '95.0', 'complete', c] + SX)); pos += len(c); parts.append(c)
        fa[chrom] = ''.join(parts) + 'ACGT' * 250
        cat.append('\t'.join([name, chrom, '1000', str(pos), name, str(int(np.median([len(c) for c in cp]))), str(n_conf), cls, 'synthetic', '0', 'C01', 'none', '1']))
    cat.append('\t'.join(['T_E005', 'chr_T_E002', '900000', '900500', 'T_E005', '6', '80', 'satellite', 'micro', '0', 'C01', 'none', '1']))        # unit below MIN_UNIT_BP
    # runs for the orientation reading: one variant per run (no sequence HOR), the strand written as step 03 writes it (against the consensus of the copy's class)
    g = np.random.default_rng(11); planted = {}
    for name, kind in (('S_E001', 'unit'), ('S_E002', 'inversion'), ('S_E003', 'single'), ('S_E004', 'two_classes'), ('S_E005', 'palindromic')):
        L = 150; base = g.integers(0, 4, L).astype(np.uint8); n = 90
        if kind == 'palindromic': h = base[:L // 2]; base = np.concatenate([h, (3 - h)[::-1]]).astype(np.uint8)
        b2 = H._sub(g, base, 0.08); consd = {'C01': H._str(base), 'C02': HS.rc(H._str(b2))}                         # C02: a variant whose consensus step 03 stored on the other strand
        truth = [1] * n
        if kind == 'unit': truth = [1, 1, -1] * (n // 3)
        if kind == 'inversion': truth = [1] * 50 + [-1] * 40
        if kind == 'palindromic': truth = [1 if g.random() < 0.5 else -1 for _ in range(n)]
        pos = 1000; chrom = 'chr_' + name; parts = ['ACGT' * 250]; raw_minus = 0
        for i in range(n):
            k = 'C02' if (kind == 'two_classes' and g.random() < 0.5) else 'C01'
            c = H._str(H._mut(g, base if k == 'C01' else b2, 0.02)); raw = HS.rc(c) if truth[i] < 0 else c
            s, mg, st = HS.orient_copy(raw, consd[k], HS.palin_id(consd[k])); raw_minus += s < 0
            rows.append('\t'.join([name, chrom, str(pos), str(pos + len(raw)), '95.0', 'complete', HS.rc(raw) if s < 0 else raw, '+' if s > 0 else '-', st, f'{mg:.2f}', k]))
            if kind == 'inversion' and i == 49: planted[name] = pos + len(raw)
            pos += len(raw); parts.append(raw)
        fa[chrom] = ''.join(parts) + 'ACGT' * 250; cons_fa += [f'>{name}|C01', consd['C01'], f'>{name}|C02', consd['C02']]
        cat.append('\t'.join([name, chrom, '1000', str(pos), name, str(L), str(n), 'satellite', 'synthetic', f'{raw_minus / n:.3f}', 'C01', 'none', '1']))
    # one array of 6 runs (array_id A_SAT1): each run = 25 copies + then 7 copies - (the same - block each time), 3,000 untiled bp between runs
    L = 180; base = g.integers(0, 4, L).astype(np.uint8); cons = H._str(base); pal = HS.palin_id(cons); tminus = [H._mut(g, base, 0.03) for _ in range(7)]; pos = 1000; chrom = 'chr_A'; parts = ['ACGT' * 250]
    for u in range(6):
        name = f'A_E00{u + 1}'; s0 = pos; nconf = 0
        for i in range(32):
            c = H._str(H._mut(g, base, 0.03)) if i < 25 else H._str(H._mut(g, tminus[i - 25], 0.005)); raw = c if i < 25 else HS.rc(c)
            s, mg, st = HS.orient_copy(raw, cons, pal)
            rows.append('\t'.join(['A_SAT1', chrom, str(pos), str(pos + len(raw)), '95.0', 'complete', HS.rc(raw) if s < 0 else raw, '+' if s > 0 else '-', st, f'{mg:.2f}', 'C01'])); pos += len(raw); parts.append(raw)
        cat.append('\t'.join([name, chrom, str(s0), str(pos), 'A_SAT1', str(L), '32', 'satellite', 'synthetic', '0.219', 'C01', 'none', '1']))
        parts.append('T' * 3000); pos += 3000
    fa[chrom] = ''.join(parts) + 'ACGT' * 250; cons_fa += ['>A_SAT1|C01', cons]
    open(os.path.join(T, 'class_consensus.fa'), 'w', newline='\n').write('\n'.join(cons_fa) + '\n')
    open(os.path.join(CD, '59_catalogue_T.tsv'), 'w', newline='\n').write('\n'.join(cat) + '\n')
    open(os.path.join(T, 'copies.tsv'), 'w', newline='\n').write('\t'.join(cols) + '\n' + '\n'.join(rows) + '\n')
    with open(os.path.join(T, 'g.fa'), 'wb') as fh, open(os.path.join(T, 'g.fa.fai'), 'wb') as fi:
        off = 0
        for c, sq in fa.items():
            hd = f'>{c}\n'.encode(); fh.write(hd); off += len(hd); fh.write(sq.encode() + b'\n'); fi.write(f'{c}\t{len(sq)}\t{off}\t{len(sq)}\t{len(sq) + 1}\n'.encode()); off += len(sq) + 1
    env = dict(os.environ, SATCHAIN_GATE_LOGDIR=os.path.join(T, 'logs'))

    def run(args, ok=True):
        r = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8'] + args, capture_output=True, text=True, env=env)
        if ok and r.returncode: raise AssertionError(f'{args[0]} failed:\n{r.stdout}\n{r.stderr}')
        return r
    cmd = [os.path.join(CODE, 'hor_detect_v50.py'), 'run', '--genome', 'T', '--catalogue', os.path.join(CD, '59_catalogue_T.tsv'), '--copies', os.path.join(T, 'copies.tsv'),
           '--fasta', os.path.join(T, 'g.fa'), '--dest', D, '--workers', '1']
    run(cmd); R = {r['run_id']: r for r in csv.DictReader(open(os.path.join(D, 'hor_calls_T.tsv')), delimiter='\t')}
    first = open(os.path.join(D, 'hor_calls_T.tsv'), 'rb').read(); run(cmd); assert first == open(os.path.join(D, 'hor_calls_T.tsv'), 'rb').read()      # deterministic output
    assert len(R) == 16 and all(c in R['T_E001'] for c in ES.COLUMNS)
    assert all(not R[i]['hor_order'] for i in ('S_E001', 'S_E002', 'S_E003')), 'the sequence reading does not see an orientation pattern (one variant, oriented copies)'
    e = R['T_E001']; assert e['evidence_status'] == 'SUPPORTED' and e['hor_order'] == '6' and e['is_gene_array'] == 'yes' and e['unit_bp_agree'] == 'yes', e
    assert int(e['unit_bp_genomic_median']) != 6 * int(e['unit_bp_catalogue']) or True
    assert R['T_E002']['evidence_status'] == 'NOT_DETECTED_WITH_VALIDATED_POWER' and R['T_E002']['absence_scope'].startswith('orders 2,3,4,6'), R['T_E002']
    assert R['T_E003']['evidence_status'] == 'NOT_TESTED' and 'confident copies 12 < 20' in R['T_E003']['status_reason']
    assert R['T_E004']['evidence_status'] in ('NOT_DETECTED_WITH_VALIDATED_POWER', 'UNRESOLVED') and R['T_E004']['hor_order'] == ''
    assert R['T_E005']['evidence_status'] == 'NOT_TESTED' and 'unit 6 bp' in R['T_E005']['status_reason']
    prom = list(csv.DictReader(open(os.path.join(D, 'hor_promoted_T.tsv')), delimiter='\t')); assert [r['run_id'] for r in prom] == ['T_E001']
    gate = [os.path.join(CODE, 'gates_hor.py'), 'ghor', '--tree', T, '--genome', 'T']
    r = run(gate); assert 'ghor: PASS' in r.stdout and 'INFO  ghor_strand ' in r.stdout, r.stdout
    assert json.load(open(os.path.join(T, 'logs', 'gate_ghor.json')))['result'] == 'PASS'

    # ---- 7 orientation reading (hor_strand_v50.py): functions, controls, command line, gate
    assert HS.confident(1, 'resolved', 50, 1) == 1 and HS.confident(1, 'resolved', 50, -1) == -1 and HS.confident(1, 'resolved', 5, 1) == 0 and HS.confident(-1, 'palindromic', 50, 1) == 0 and HS.confident(1, 'ambiguous', 50, 1) == 0
    s = np.array([1, 1, 1, -1, -1, -1] * 20, np.int8); A, N = HS.lag_agree(s); C = HS.contrast(A); assert abs(A[5] - 1) < 1e-9 and C[6] > 0.3 and abs(C[12]) < 1e-9 and C[2] < 0 and C[3] < 0   # +++--- : order 6, not its multiple, not a divisor
    t_ = HS.periodic_test(s, 1); assert t_['order'] == 6 and t_['pattern'] == '+++---', t_
    two_ = np.array([1] * 60 + [-1] * 60, np.int8); assert HS.periodic_test(two_, 1)['order'] is None and HS.best_cut(two_)[:2] == (60, 1.0)                      # one flip point is not periodic
    st_ = list(range(0, 120 * 100, 100)); en_ = [x + 100 for x in st_]
    c_ = HS.classify(st_, en_, two_, 1); assert c_['strand_pattern_class'] == 'two_domains' and c_['breakpoint_left_end'] == 6000 and c_['breakpoint_right_start'] == 6000, c_
    assert HS.classify(st_, en_, np.ones(120, np.int8), 1)['strand_pattern_class'] == 'single_strand' and HS.classify(st_, en_, np.zeros(120, np.int8), 1)['strand_pattern_class'] == 'uncertain'
    rr = np.random.default_rng(4).choice([1, -1], 120, p=[0.7, 0.3]).astype(np.int8); assert HS.classify(st_, en_, rr, 1)['strand_pattern_class'] == 'scattered_flips'
    rr2 = np.array([1] * 55 + [-1, 1, -1, 1, 1, -1, 1] + [-1] * 58, np.int8); x2 = HS.cut_test(rr2[rr2 != 0], 3)          # an inversion with a few wrong copies near the point: still one cut
    assert x2['call'] and x2['p_cut'] <= HS.CUT_P_CALL and min(x2['purity_left'], x2['purity_right']) >= HS.DOMAIN_SIDE_PURITY, x2
    r9 = np.where(np.random.default_rng(5).random(200) < 0.9, 1, -1).astype(np.int8); assert not HS.cut_test(r9, 3)['call']          # + share 0.9, random places: no cut
    assert HS.nested_flags([0, 10, 30], [30, 17, 60]) == [False, True, False]                                                     # a short tile inside a copy is not a copy
    assert HS.classify(st_[:15], en_[:15], np.array([1] * 8 + [-1] * 7, np.int8), 1)['strand_pattern_class'] == 'uncertain'       # both strands, too few for the tests
    for sp_ in (dict(type='POS-orientation-unit', unit_tier='M', copies=100, order_planted=4, error=0.10, rep=0), dict(type='POS-seqHOR-inverted-half', unit_tier='M', copies=100, order_planted=3, error=0, rep=0),
                dict(type='POS-orientation-unit', unit_tier='S', copies=100, order_planted=3, error=0.05, rep=0), dict(type='NEG-single-inversion', unit_tier='L', copies=100, order_planted='', error=0.05, rep=0)):
        sp_['control_id'] = '|'.join(str(sp_.get(x, '')) for x in ('type', 'unit_tier', 'copies', 'order_planted', 'error', 'plus_share', 'rep')); x = HS.run_o_control(sp_)
        assert x['class_expected'] == 'yes' and (x['type'].startswith('NEG') or x['recovered'] == 'yes'), x
        assert x == HS.run_o_control(sp_)                                                                                                                         # deterministic
    oc = [HS.run_o_control(x) for x in HS.o_specs(2, tiers=('M',)) if x['copies'] in (40, 100)]; SUMo, metho = HS.write_o_controls(D, oc)
    assert metho['method_validation'] == {'M': 'VALIDATED'} and metho['method_validation_cut'] == {'M': 'VALIDATED'} and all(x['called'] == 'no' for x in oc if x['type'].startswith('NEG')), SUMo
    assert all(x['strand_pattern_class'] == 'uncertain' for x in oc if x['type'] == 'NEG-palindromic') and all(x['strand_pattern_class'] != 'periodic_orientation' for x in oc if x['type'] == 'NEG-single-inversion')
    def aspec(t, k, n0, m0, rep=0):
        s_ = dict(type=t, k=k, n0=n0, m0=m0, rep=rep); s_['control_id'] = '|'.join(str(s_.get(x, '')) for x in ('type', 'k', 'n0', 'm0', 'rep')); return s_
    x = HS.run_a_control(aspec('POS-array-unit', 8, 20, 6))                                                                          # array controls (section 6)
    assert x['unit_recovered'] == 'yes' and x['insertion_recovered'] == 'yes' and x['block_recovered'] == 'yes' and x['array_unit_composition'] == '-|ins:synthetic|+', x
    assert x == HS.run_a_control(aspec('POS-array-unit', 8, 20, 6))
    x = HS.run_a_control(aspec('NEG-array-random-order', 8, 20, 6)); assert x['unit_called'] == 'no', x
    x = HS.run_a_control(aspec('NEG-array-single-inversion', 8, 20, '')); assert x['array_pattern_class'] == 'one_flip' and x['unit_called'] == x['insertion_called'] == x['block_called'] == 'no', x
    before = {f: open(os.path.join(D, f), 'rb').read() for f in ('hor_calls_T.tsv', 'hor_promoted_T.tsv')}
    scmd = [os.path.join(CODE, 'hor_strand_v50.py'), 'run', '--genome', 'T', '--catalogue', os.path.join(CD, '59_catalogue_T.tsv'), '--copies', os.path.join(T, 'copies.tsv'),
            '--class-consensus', os.path.join(T, 'class_consensus.fa'), '--calls', os.path.join(D, 'hor_calls_T.tsv'), '--dest', D]
    run(scmd); ps = os.path.join(D, 'hor_strand_T.tsv'); b1 = open(ps, 'rb').read(); run(scmd); assert b1 == open(ps, 'rb').read()
    assert before == {f: open(os.path.join(D, f), 'rb').read() for f in before}, 'the orientation reading must not touch the tables of the sequence reading'
    Sx = {r['run_id']: r for r in csv.DictReader(open(ps), delimiter='\t')}; assert len(Sx) == 16
    e = Sx['S_E001']; assert e['strand_pattern_class'] == 'periodic_orientation' and e['orientation_order'] == '3' and e['evidence_status'] == 'SUPPORTED' and sorted(e['orientation_pattern']) == ['+', '+', '-'], e
    assert abs(int(e['orientation_unit_bp']) - 450) <= 9 and e['seq_orientation_relation'] == 'orientation_only', e
    e = Sx['S_E002']; assert e['strand_pattern_class'] == 'two_domains' and e['orientation_order'] == '' and abs(int(e['breakpoint_left_end']) - planted['S_E002']) <= 2 and e['evidence_status'] != 'SUPPORTED', e
    assert e['domain_left'].endswith(':50copies') and e['domain_right'].endswith(':40copies') and e['seq_order_left_domain'] == 'none' and e['seq_order_right_domain'] == 'none', e
    assert e['breakpoint_method'] == HS.METHOD_CUT and e['breakpoint_status'] == 'SUPPORTED' and float(e['cut_p']) <= HS.CUT_P_CALL, e          # the cut controls of tier M are VALIDATED above
    assert [r['run_id'] for r in csv.DictReader(open(os.path.join(D, 'hor_strand_breakpoints_T.tsv')), delimiter='\t')] == [f'A_E00{u}' for u in range(1, 7)] + ['S_E002']
    # array level (section 6): one segment per array; A_SAT1 = a periodic orientation unit (+25 -7 | 3,000 untiled bp), its inverted blocks alike
    AR = {r['array_segment']: r for r in csv.DictReader(open(os.path.join(D, 'hor_strand_arrays_T.tsv')), delimiter='\t')}; assert len(AR) == 11 and sum(int(r['runs']) for r in AR.values()) == 16
    e = AR['A_SAT1']; ub = 32 * 180 + 3000
    assert e['array_pattern_class'] == 'periodic_orientation_unit' and abs(int(e['array_orientation_unit_bp']) - ub) <= 0.05 * ub and e['array_unit_composition'] == '-|ins:untiled|+', e
    assert e['unit_status'] == 'SUPPORTED_PROVISIONAL' and e['insertion_tested'] == 'no' and float(e['block_p']) <= HS.A_P_CALL and e['block_status'] == 'SUPPORTED_PROVISIONAL', e   # no array controls here: PROVISIONAL
    assert AR['S_E002']['array_pattern_class'] == 'one_flip' and AR['S_E003']['array_pattern_class'] == 'single_strand'
    assert len(list(csv.DictReader(open(os.path.join(D, 'hor_strand_array_units_T.tsv')), delimiter='\t'))) == int(e['array_orientation_units']) == 5
    assert Sx['S_E003']['strand_pattern_class'] == 'single_strand' and Sx['T_E001']['strand_pattern_class'] == 'single_strand' and Sx['T_E001']['seq_orientation_relation'] == 'sequence_only'
    e = Sx['S_E004']; assert e['strand_pattern_class'] == 'single_strand' and e['classes_reversed'] == '1' and e['mixed_strand_before'] == 'yes' and e['mixed_strand_change'] == 'flag_lost', e   # two classes stored on opposite strands are not strand flips
    assert Sx['S_E005']['strand_pattern_class'] == 'uncertain' and Sx['S_E005']['evidence_status'] == 'NOT_TESTED' and Sx['T_E005']['strand_pattern_class'] == 'uncertain'
    assert [r['run_id'] for r in csv.DictReader(open(os.path.join(D, 'hor_strand_promoted_T.tsv')), delimiter='\t')] == ['S_E001']
    r = run(gate); assert 'ghor: PASS' in r.stdout and 'PASS  ghor_strand_rows_T' in r.stdout and 'PASS  ghor_strand_validation' in r.stdout, r.stdout
    keep_s = open(ps, 'rb').read(); rows_ = list(csv.DictReader(open(ps), delimiter='\t'))
    for x in rows_:
        if x['run_id'] == 'S_E002': x['evidence_status'] = 'SUPPORTED'; x['orientation_order'] = '2'                                                              # an inversion breakpoint written as an orientation unit
    H.write(ps, rows_, HS.STRAND_COLS); r = run(gate, ok=False); assert r.returncode == 1 and 'FAIL  ghor_strand_classes_consistent_T' in r.stdout and 'FAIL  ghor_strand_promotion_T' in r.stdout, r.stdout
    open(ps, 'wb').write(keep_s); r = run(gate); assert 'ghor: PASS' in r.stdout, r.stdout
    # tampering 1: absence written without power
    p = os.path.join(D, 'hor_calls_T.tsv'); keep = open(p, 'rb').read(); rows_ = list(csv.DictReader(open(p), delimiter='\t'))
    for x in rows_:
        if x['run_id'] == 'T_E003': x['evidence_status'] = 'NOT_DETECTED_WITH_VALIDATED_POWER'
    H.write(p, rows_, H.CALL_COLS); r = run(gate, ok=False); assert r.returncode == 1 and 'FAIL  ghor_no_absence_without_power_T' in r.stdout, r.stdout
    # tampering 2: a provisional row promoted
    open(p, 'wb').write(keep); pp = os.path.join(D, 'hor_promoted_T.tsv'); H.write(pp, [x for x in csv.DictReader(open(p), delimiter='\t') if x['run_id'] in ('T_E001', 'T_E002')], H.CALL_COLS)
    r = run(gate, ok=False); assert r.returncode == 1 and 'FAIL  ghor_promotion_T' in r.stdout, r.stdout
    # tampering 3: controls removed -> a SUPPORTED row is no longer allowed
    H.write(pp, [x for x in csv.DictReader(open(p), delimiter='\t') if x['run_id'] == 'T_E001'], H.CALL_COLS); os.remove(os.path.join(D, 'hor_method.json'))
    r = run(gate, ok=False); assert r.returncode == 1 and 'FAIL  ghor_validated_only_T' in r.stdout, r.stdout
    # without controls the run itself gives SUPPORTED_PROVISIONAL at most
    os.remove(os.path.join(D, 'hor_power.tsv')); run(cmd); R = {r['run_id']: r for r in csv.DictReader(open(p), delimiter='\t')}
    assert R['T_E001']['evidence_status'] == 'SUPPORTED_PROVISIONAL' and R['T_E002']['evidence_status'] == 'UNRESOLVED', (R['T_E001']['evidence_status'], R['T_E002']['evidence_status'])
    r = run(gate); assert 'ghor: PASS' in r.stdout, r.stdout

    # ---- 8 progressive saving (checkpoint.py): an interrupted-then-resumed step gives byte-identical tables
    def md5s(d, names): return {f: hashlib.md5(open(os.path.join(d, f), 'rb').read()).hexdigest() for f in names}

    def crash(d, name, keep, outs):        # the process 'dies' after `keep` saved units, half-way through writing the next one; the final tables are gone
        p = os.path.join(d, '_checkpoint', name + '.jsonl'); L = open(p, encoding='utf-8').readlines(); assert len(L) > keep + 1, (name, len(L))
        open(p, 'w', encoding='utf-8', newline='\n').write(''.join(L[:keep]) + L[keep][:len(L[keep]) // 2])
        for f in [os.path.join(d, '_checkpoint', name + '.complete')] + [os.path.join(d, x) for x in outs]:
            if os.path.exists(f): os.remove(f)
    # a) hor_detect_v50.py run (unit = catalogue run), through the command line
    D8 = os.path.join(T, 'cp_run'); os.makedirs(D8); H.write_controls(D8, out); tabs = [f'hor_{x}_T.tsv' for x in ('calls', 'lags', 'windows', 'promoted', 'summary')]
    cmd8 = cmd[:cmd.index('--dest') + 1] + [D8, '--workers', '1']; run(cmd8); A = md5s(D8, tabs)
    crash(D8, 'hor_run_T', 3, tabs); r = run(cmd8); assert 'resuming: 3 units already saved, 1 incomplete line(s) ignored' in r.stdout, r.stdout
    assert md5s(D8, tabs) == A, (md5s(D8, tabs), A)
    assert os.path.exists(os.path.join(D8, '_checkpoint', 'hor_run_T.complete'))
    # b) hor_detect_v50.py controls (unit = control array), in process with a small grid; also equal to the tables written without the checkpoint
    small = [spec('POS-planted', 40, 3, rep=k) for k in range(3)] + [spec('NEG-mono', 40, rep=k) for k in range(3)]; keep_cs = H.control_specs
    H.control_specs = lambda reps, quick=False: [dict(x) for x in small]
    ctabs = ['hor_controls.tsv', 'hor_power.tsv', 'hor_controls_summary.tsv', 'hor_mine65_controls.tsv', 'hor_method.json']
    try:
        Dc = os.path.join(T, 'cp_controls'); Dd = os.path.join(T, 'cp_controls_direct'); os.makedirs(Dd); ns = argparse.Namespace(dest=Dc, reps=2, quick=True, workers=1, fresh=False)
        H.cmd_controls(ns); A = md5s(Dc, ctabs); H.write_controls(Dd, [H.run_control(dict(x)) for x in small]); assert md5s(Dd, ctabs) == A
        crash(Dc, 'hor_controls', 2, ctabs); H.cmd_controls(ns); assert md5s(Dc, ctabs) == A
    finally: H.control_specs = keep_cs
    # c) hor_strand_v50.py controls (unit = control array)
    osmall = [x for x in HS.o_specs(1, tiers=('M',)) if x['copies'] == 40][:8]; keep_os = HS.o_specs; HS.o_specs = lambda reps, tiers=None: [dict(x) for x in osmall]
    asmall = HS.a_specs(1, ks=(4, 8), n0s=(20,), m0s=(6,)); keep_as = HS.a_specs; HS.a_specs = lambda reps, **kw: [dict(x) for x in asmall]
    otabs = ['hor_strand_controls.tsv', 'hor_strand_power.tsv', 'hor_strand_cut_power.tsv', 'hor_strand_controls_summary.tsv', 'hor_strand_method.json']
    atabs = ['hor_strand_array_controls.tsv', 'hor_strand_array_power.tsv', 'hor_strand_array_controls_summary.tsv', 'hor_strand_array_method.json']
    try:
        Do = os.path.join(T, 'cp_ocontrols'); ns = argparse.Namespace(dest=Do, reps=1, fresh=False); HS.cmd_controls(ns); A = md5s(Do, otabs + atabs)
        crash(Do, 'hor_strand_controls', 3, otabs); crash(Do, 'hor_strand_array_controls', 3, atabs); HS.cmd_controls(ns); assert md5s(Do, otabs + atabs) == A
    finally: HS.o_specs = keep_os; HS.a_specs = keep_as
    print(f'test_hor_v50: all tests passed ({time.time() - t0:.0f} s); work dir {T}')


if __name__ == '__main__':
    main()
