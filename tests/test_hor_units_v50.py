"""whole HOR-unit comparison (hor_units_v50.py, decision HOR11 / ST1), synthetic sequences only:   python -B -P -X utf8 tests/test_hor_units_v50.py
1 compare(): forward pair, reverse-complement pair, rotated pair (the rotation is found and does not change the relation; the identity
  without rotation is below the limit), palindromic pair = ambiguous, unrelated pair = unsupported; counts of the alignment
2 block_class(): reversed block (class a), same orientation under flipped labels (class b), a gap next to the flip point (class c,
  whatever the sequences), palindromic and unrelated spans (class d); mechanism unresolved in every class
3 controls, small grid (short units, 2 arrays per cell): every POS- cell recovered, no NEG- type called reversed, NEG-gap-at-flip is
  class c; deterministic; checkpoint resume gives byte-identical tables
4 command line on a synthetic genome: R1 = sequence HOR of order 3 with a reverse-complemented second half (18 units: pairs across
  the flip are reverse complements, within a half the same orientation; orientation string ++++----), R2 = plain order-3 HOR
  (all pairs same orientation), R3 = a reversed half behind an assembly gap, R4 = palindromic copies, one array orientation unit
  table; the unit, pair, block and summary tables; statuses follow the controls; gate ghor PASS, and FAIL when a row decides the
  mechanism or a gap-associated change is written as a reversed block"""
import argparse, csv, hashlib, json, os, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.abspath(os.path.join(HERE, '..', 'code')); sys.path.insert(0, CODE)
import numpy as np
import evidence_status as ES
import hor_detect_v50 as H
import hor_strand_v50 as HS
import hor_units_v50 as HU


def main():
    t0 = time.time(); g = np.random.default_rng(21); rc = HU.rc
    # ---- 1 compare
    b = g.integers(0, 4, 900).astype(np.uint8); A = H._str(H._mut(g, b, 0.02)); B = H._str(H._mut(g, b, 0.02)); C = H._str(g.integers(0, 4, 900).astype(np.uint8))
    x = HU.compare(A, B); assert x['relation'] == 'same_orientation' and x['identity_forward'] > 0.93 and x['identity_reverse'] < 0.6 and x['rotation_bp'] == 0 and x['identity_in_phase'] > 0.93, x
    assert x['matches'] + x['mismatches'] + x['insertions'] + x['deletions'] == x['aligned_bp'] and x['matches'] > 800 and x['coverage_shorter'] == 1.0 and x['coverage_longer'] > 0.95
    x = HU.compare(A, rc(B)); assert x['relation'] == 'reverse_complement' and x['identity_reverse'] > 0.93 and x['better'] == 'reverse_complement', x
    x = HU.compare(A, B[300:] + B[:300]); assert x['relation'] == 'same_orientation' and abs(x['rotation_bp'] - 600) <= 20 and x['identity_in_phase'] == '' and x['in_phase_note'], x      # the phase is evidence of its own
    h = b[:450]; pal = np.concatenate([h, (3 - h)[::-1]]).astype(np.uint8); P1 = H._str(H._mut(g, pal, 0.02)); P2 = H._str(H._mut(g, pal, 0.02))
    assert HU.compare(P1, P2)['relation'] == 'ambiguous_both_strands' and HU.compare(A, C)['relation'] == 'unsupported' and 'matches' not in HU.compare(A, C)
    # ---- 2 block classes
    left = (A + B) * 3; right_rev = rc((B + A) * 3); right_same = (B + A) * 3
    k = lambda l, r, gd=10 ** 9: HU.block_class(l, r, gd, 500, 1800)
    assert k(left, right_rev)['block_class'] == HU.BLOCK_CLASSES[0] and k(left, right_same)['block_class'] == HU.BLOCK_CLASSES[1] and k(left, right_rev, 120)['block_class'] == HU.BLOCK_CLASSES[2]
    assert k(left, right_same, 0)['block_class'] == HU.BLOCK_CLASSES[2] and k(P1 * 4, P2 * 4)['block_class'] == HU.BLOCK_CLASSES[3] and k(left, C * 4)['block_class'] == HU.BLOCK_CLASSES[3] and k('', right_rev)['block_class'] == HU.BLOCK_CLASSES[3]
    assert all(HU.block_class(P1 * 6, (P2 * 6)[ph:] + P2[:ph], 10 ** 9, 500, 900)['block_class'] == HU.BLOCK_CLASSES[3] for ph in (0, 250, 400, 700))   # palindromic spans of equal length, in any phase: never 'reversed'
    assert all(k(l, r, d)['mechanism'] == 'unresolved' and k(l, r, d)['assembly_error_possible'] == 'yes' for l, r, d in ((left, right_rev, 10 ** 9), (left, right_same, 10 ** 9), (left, right_rev, 0)))
    assert HU.pick_units(5) == [0, 1, 2, 3, 4] and len(HU.pick_units(200)) == HU.U_MAX_UNITS and HU.pick_units(200)[0] == 0 and HU.pick_units(200)[-1] == 199
    assert HU.unit_class(1455) == ('short', 'inside') and HU.unit_class(17500) == ('long', 'inside') and HU.unit_class(5000)[1] == 'outside'
    # ---- 3 controls (small grid: wiring; the expected validation is computed here)
    T = tempfile.mkdtemp(prefix='hor_units_test_'); D = os.path.join(T, 'run', 'hor'); os.makedirs(D)
    specs = HU.u_specs(2, classes=('short',)); out = [HU.run_u_control(s) for s in specs]; SUM, meth = HU.write_u_controls(D, out); PW, _, _ = HU.u_power(out)
    neg_called = [x['control_id'] for x in out if x['type'] != 'POS-block-reversed' and x['called_reversed'] == 'yes']
    exp = 'VALIDATED' if (all(p['recovered'] == p['n'] for p in PW) and not neg_called) else 'FAILED_VALIDATION'
    assert meth['method_validation'] == {'short': exp} and exp == 'VALIDATED', (meth['method_validation'], neg_called, SUM)
    assert all(x['class_as_expected'] == 'yes' for x in out if x['type'] in HU.U_TYPES_NEG) and all(x['block_class'] == HU.BLOCK_CLASSES[2] for x in out if x['type'] == 'NEG-gap-at-flip')
    assert all(x['rotation_ok'] is True for x in out if x['type'] == 'POS-units-rotated') and out[0] == HU.run_u_control(specs[0])
    ctabs = ['hor_units_controls.tsv', 'hor_units_power.tsv', 'hor_units_controls_summary.tsv', 'hor_units_method.json']
    md5s = lambda d, names: {f: hashlib.md5(open(os.path.join(d, f), 'rb').read()).hexdigest() for f in names}
    small = specs[:8]; keep = HU.u_specs; HU.u_specs = lambda reps, classes=None: [dict(x) for x in small]
    try:
        Dc = os.path.join(T, 'cp'); ns = argparse.Namespace(dest=Dc, reps=2, fresh=False); HU.cmd_controls(ns); A0 = md5s(Dc, ctabs)
        pj = os.path.join(Dc, '_checkpoint', 'hor_units_controls.jsonl'); Ls = open(pj, encoding='utf-8').readlines(); open(pj, 'w', encoding='utf-8', newline='\n').write(''.join(Ls[:3]) + Ls[3][:len(Ls[3]) // 2])
        for f in ctabs: os.remove(os.path.join(Dc, f))
        HU.cmd_controls(ns); assert md5s(Dc, ctabs) == A0
    finally: HU.u_specs = keep
    # ---- 4 command line on a synthetic genome
    L = 150; slots = H._slots(g, g.integers(0, 4, L).astype(np.uint8), 3, 0.30, False); fa = {}; cat = []; cop = []; calls = []; strand = []; gaprows = []
    def array(name, ncopy, rev_half, pal_=False, gap_at_flip=False, call=True):
        chrom = 'chr_' + name; seq = ['ACGT' * 250]; pos = 1000; half = ncopy // 2; cps = []
        if pal_:
            hh = slots[0][:L // 2]; pb = np.concatenate([hh, (3 - hh)[::-1]]).astype(np.uint8); raws = [H._str(H._mut(g, pb, 0.02)) for _ in range(ncopy)]; sd = [1] * half + [-1] * (ncopy - half)
        else:
            fwd = [H._str(H._mut(g, slots[i % 3], 0.02)) for i in range(ncopy)]
            raws = fwd[:half] + ([rc(c) for c in fwd[half:]][::-1] if rev_half else fwd[half:]); sd = [1] * half + ([-1] * (ncopy - half) if rev_half else [1] * (ncopy - half))
        s0 = pos
        for i, c in enumerate(raws):
            cps.append((pos, pos + len(c), sd[i])); cop.append('\t'.join([name, chrom, str(pos), str(pos + len(c)), '95.0', 'complete', rc(c) if sd[i] < 0 else c, '+' if sd[i] > 0 else '-', 'resolved', '50.0', 'C01'])); pos += len(c); seq.append(c)
        fa[chrom] = ''.join(seq) + 'ACGT' * 250; flip = cps[half - 1][1]
        cat.append('\t'.join([name, chrom, str(s0), str(pos), name, str(L), str(ncopy), 'satellite', 'synthetic', '0', 'C01', 'none', '1']))
        if call: calls.append(dict(run_id=name, chrom=chrom, hor_order='3', call_start0=s0, call_end=pos, chain_used='usable_copies', evidence_status='SUPPORTED', unit_bp_genomic_median=450))
        if rev_half or pal_:
            strand.append(dict(run_id=name, chrom=chrom, strand_pattern_class='two_domains', breakpoint_left_end=flip, breakpoint_right_start=flip, domain_left=f'+:{s0}-{flip}:{half}copies', domain_right=f'-:{flip}-{pos}:{ncopy - half}copies', unit_bp_catalogue=L))
        if gap_at_flip: gaprows.append((chrom, flip + 200, flip + 200))
        return chrom, s0, pos, flip
    array('R1', 54, True); array('R2', 54, False); c3 = array('R3', 54, True, gap_at_flip=True, call=False); array('R4', 54, False, pal_=True, call=False)
    c1 = ('chr_R1', 1000)                                                                                # an orientation-unit table of an array segment: 4 units of 1,350 bp inside R1's first half, one of them holding nothing special
    P = lambda f: os.path.join(T, f)
    open(P('cat.tsv'), 'w', newline='\n').write('run_id\tchrom\tstart0\tend\tarray_id\tunit_bp\tn_conf\telement_class\tfamily\treverse_fraction\tdominant_class\thor_label\thor_n\n' + '\n'.join(cat) + '\n')
    open(P('copies.tsv'), 'w', newline='\n').write('\t'.join(['array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'best_alignment_identity', 'complete_or_truncated', 'sequence', 'strand', 'strand_status', 'orientation_margin', 'monomer_class']) + '\n' + '\n'.join(cop) + '\n')
    H.write(P('hor_calls_T.tsv'), calls); H.write(P('hor_strand_T.tsv'), strand)
    H.write(P('hor_strand_array_units_T.tsv'), [dict(array_segment='SEG1', genome='T', chrom='chr_R2', unit_index=i + 1, unit_start=1000 + i * 1350, unit_end=1000 + (i + 1) * 1350, composition='+') for i in range(4)])
    open(P('gaps.bed'), 'w', newline='\n').write(''.join(f'{c}\t{a}\t{b}\n' for c, a, b in gaprows))
    with open(P('g.fa'), 'wb') as fh, open(P('g.fa.fai'), 'wb') as fi:
        off = 0
        for c, sq in fa.items():
            hd = f'>{c}\n'.encode(); fh.write(hd); off += len(hd); fh.write(sq.encode() + b'\n'); fi.write(f'{c}\t{len(sq)}\t{off}\t{len(sq)}\t{len(sq) + 1}\n'.encode()); off += len(sq) + 1
    env = dict(os.environ, SATCHAIN_GATE_LOGDIR=os.path.join(T, 'logs'))
    def run(args, ok=True):
        r = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8'] + args, capture_output=True, text=True, env=env)
        if ok and r.returncode: raise AssertionError(f'{args[0]} failed:\n{r.stdout}\n{r.stderr}')
        return r
    cmd = [os.path.join(CODE, 'hor_units_v50.py'), 'run', '--genome', 'T', '--fasta', P('g.fa'), '--catalogue', P('cat.tsv'), '--copies', P('copies.tsv'), '--calls', P('hor_calls_T.tsv'), '--strand', P('hor_strand_T.tsv'),
           '--array-units', P('hor_strand_array_units_T.tsv'), '--gaps', P('gaps.bed'), '--dest', D]
    run(cmd); rdt = lambda f: list(csv.DictReader(open(os.path.join(D, f)), delimiter='\t')); tabs = [f'hor_{x}_T.tsv' for x in ('units', 'unit_pairs', 'unit_blocks', 'units_summary')]
    first = md5s(D, tabs); r2 = run(cmd); assert md5s(D, tabs) == first and '3 already saved' in r2.stdout, r2.stdout                                # resumed from the checkpoint: the same bytes
    U = rdt('hor_units_T.tsv'); PR = rdt('hor_unit_pairs_T.tsv'); BL = {x['run_id']: x for x in rdt('hor_unit_blocks_T.tsv')}; SM = {(x['source'], x['parent_id']): x for x in rdt('hor_units_summary_T.tsv')}
    assert sorted(SM) == [('array_orientation_unit', 'SEG1'), ('seq_hor', 'R1'), ('seq_hor', 'R2')] and sum(u['parent_id'] == 'R1' for u in U) == 18
    u1 = [u for u in U if u['parent_id'] == 'R1']; assert all(u['tiles'] == '3' and u['unit_N_bp'] == '0' and u['gap_in_unit'] == 'no' and abs(int(u['unit_bp']) - 450) < 30 for u in u1) and sum(u['compared'] == 'yes' for u in u1) == HU.U_MAX_UNITS
    assert u1[0]['tile_strands_step03'] == '+++' and u1[-1]['tile_strands_step03'] == '---' and u1[0]['hor_unit_id'] == 'R1|seq_hor|u1'
    e = SM[('seq_hor', 'R1')]; assert e['evidence_status'] == 'SUPPORTED' and e['observed'] == 'yes' and e['orientation_vs_first_unit'] == '+' * 8 + '-' * 8 and e['orientation_changes'] == '1' and e['mechanism'] == 'unresolved', e
    assert int(e['pairs']) == 120 and int(e['pairs_reverse_complement']) == 64 and int(e['pairs_same_orientation']) == 56 and 'not an inversion call' in e['status_reason'] and e['unit_class'] == 'short'
    p1 = [x for x in PR if x['parent_id'] == 'R1']; assert len(p1) == 120 and all(x['aligner'].startswith('edlib') and x['a_start0'] and x['matches'] for x in p1)
    assert all((x['relation'] == 'reverse_complement') == ((int(x['unit_a']) <= 9) != (int(x['unit_b']) <= 9)) for x in p1)                           # exactly the pairs across the planted flip point
    e = SM[('seq_hor', 'R2')]; assert e['evidence_status'] == 'NOT_DETECTED_WITH_VALIDATED_POWER' and e['observed'] == 'no' and e['orientation_vs_first_unit'] == '+' * 16 and e['pairs_reverse_complement'] == '0', e
    e = SM[('array_orientation_unit', 'SEG1')]; assert e['units_total'] == '4' and e['pairs'] == '6' and e['pairs_same_orientation'] == '6' and e['unit_bp_median'] == '1350', e
    assert BL['R1']['block_class'] == HU.BLOCK_CLASSES[0] and BL['R1']['evidence_status'] == 'SUPPORTED' and 'not told apart' in BL['R1']['status_reason'] and BL['R1']['assembly_error_possible'] == 'yes', BL['R1']
    assert BL['R3']['block_class'] == HU.BLOCK_CLASSES[2] and BL['R3']['evidence_status'] == 'UNRESOLVED' and BL['R3']['dist_assembly_gap_bp'] == '200' and 'continuity is not observed' in BL['R3']['status_reason'], BL['R3']   # HOR10 (f)
    assert BL['R4']['block_class'] == HU.BLOCK_CLASSES[3] and BL['R4']['evidence_status'] == 'UNRESOLVED', BL['R4']
    # the gate (the HOR tables themselves are not in this folder: only the unit items are read)
    import gates_hor as GH
    from gates_v50 import Gate
    def gate():
        os.environ['SATCHAIN_GATE_LOGDIR'] = os.path.join(T, 'logs'); gg = Gate(T, 'ghor_units_test'); GH.units_checks(gg, argparse.Namespace(genome=['T']), D)
        return {x[1]: x[0] for x in gg.items} if hasattr(gg, 'items') else gg
    r = run(['-c', f"import sys; sys.path.insert(0, r'{CODE}'); import argparse, gates_hor as GH; from gates_v50 import Gate; g = Gate(r'{T}', 'ghor_units_test'); GH.units_checks(g, argparse.Namespace(genome=['T']), r'{D}'); g.done()"])
    assert 'PASS  ghor_units_validation' in r.stdout and 'PASS  ghor_units_T' in r.stdout and 'INFO  ghor_e_reconcile_T' in r.stdout, r.stdout
    pb = os.path.join(D, 'hor_unit_blocks_T.tsv'); keepb = open(pb, 'rb').read()
    for field, value in (('mechanism', 'inversion'), ('block_class', HU.BLOCK_CLASSES[0])):
        rows = rdt('hor_unit_blocks_T.tsv')
        for x in rows:
            if x['run_id'] == ('R1' if field == 'mechanism' else 'R3'): x[field] = value
        H.write(pb, rows, HU.BLOCK_COLS)
        r = run(['-c', f"import sys; sys.path.insert(0, r'{CODE}'); import argparse, gates_hor as GH; from gates_v50 import Gate; g = Gate(r'{T}', 'ghor_units_test'); GH.units_checks(g, argparse.Namespace(genome=['T']), r'{D}'); g.done()"], ok=False)
        assert r.returncode == 1 and 'FAIL  ghor_units_T' in r.stdout, r.stdout
        open(pb, 'wb').write(keepb)
    # without controls nothing is SUPPORTED
    D2 = os.path.join(T, 'nocontrols'); run(cmd[:-1] + [D2]); S2 = list(csv.DictReader(open(os.path.join(D2, 'hor_units_summary_T.tsv')), delimiter='\t'))
    assert {x['evidence_status'] for x in S2} == {'SUPPORTED_PROVISIONAL', 'UNRESOLVED'}, S2
    print(f'test_hor_units_v50: all tests passed ({time.time() - t0:.0f} s); work dir {T}')


if __name__ == '__main__':
    main()
