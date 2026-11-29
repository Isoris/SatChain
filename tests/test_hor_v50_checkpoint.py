"""FILE 3 of 3 (split 2026-11-29): THIS FILE RUNS PARTS 8b and 8c (resume of the control steps) and part 10 (checkpoint fingerprint: same fingerprint resumes, a changed constant or code file is refused and named). Parts 1-5: tests/test_hor_v50.py. Parts 6, 7, 8a: tests/test_hor_v50_e2e.py.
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
    T = tempfile.mkdtemp(prefix='hor_v50_cp_test_')
    # ---- 8 progressive saving (checkpoint.py): an interrupted-then-resumed step gives byte-identical tables
    def md5s(d, names): return {f: hashlib.md5(open(os.path.join(d, f), 'rb').read()).hexdigest() for f in names}

    def crash(d, name, keep, outs):        # the process 'dies' after `keep` saved units, half-way through writing the next one; the final tables are gone
        p = os.path.join(d, '_checkpoint', name + '.jsonl'); L = open(p, encoding='utf-8').readlines(); assert len(L) > keep + 1, (name, len(L))
        open(p, 'w', encoding='utf-8', newline='\n').write(''.join(L[:keep]) + L[keep][:len(L[keep]) // 2])
        for f in [os.path.join(d, '_checkpoint', name + '.complete')] + [os.path.join(d, x) for x in outs]:
            if os.path.exists(f): os.remove(f)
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
    fsmall = HS.f_specs(1, tiers=('M',))[:10]; keep_fs = HS.f_specs; HS.f_specs = lambda reps, tiers=None: [dict(x) for x in fsmall]
    ftabs = ['hor_strand_frame_controls.tsv', 'hor_strand_frame_power.tsv', 'hor_strand_frame_controls_summary.tsv', 'hor_strand_frame_method.json']
    otabs = ['hor_strand_controls.tsv', 'hor_strand_power.tsv', 'hor_strand_cut_power.tsv', 'hor_strand_controls_summary.tsv', 'hor_strand_method.json']
    atabs = ['hor_strand_array_controls.tsv', 'hor_strand_array_power.tsv', 'hor_strand_array_controls_summary.tsv', 'hor_strand_array_method.json']
    try:
        Do = os.path.join(T, 'cp_ocontrols'); ns = argparse.Namespace(dest=Do, reps=1, fresh=False); HS.cmd_controls(ns); A = md5s(Do, otabs + atabs + ftabs)
        crash(Do, 'hor_strand_controls', 3, otabs); crash(Do, 'hor_strand_array_controls', 3, atabs); crash(Do, 'hor_strand_frame_controls', 3, ftabs); HS.cmd_controls(ns); assert md5s(Do, otabs + atabs + ftabs) == A
    finally: HS.o_specs = keep_os; HS.a_specs = keep_as; HS.f_specs = keep_fs
    # ---- 10 checkpoint fingerprint (author decision 2026-11-29): a checkpoint written with another code / constant / grid is REFUSED and what changed is named
    D10 = os.path.join(T, 'cp_hash'); small10 = [spec('POS-planted', 40, 3, rep=0), spec('POS-planted', 40, 3, rep=1), spec('NEG-mono', 40, rep=0)]; keep_cs = H.control_specs; H.control_specs = lambda reps, quick=False: [dict(x) for x in small10]
    ctabs10 = ['hor_controls.tsv', 'hor_power.tsv', 'hor_controls_summary.tsv', 'hor_mine65_controls.tsv', 'hor_method.json']; ns10 = argparse.Namespace(dest=D10, reps=2, quick=True, workers=1, fresh=False); keep_perm = H.PERM
    try:
        H.cmd_controls(ns10); A10 = md5s(D10, ctabs10); n10 = len(open(os.path.join(D10, '_checkpoint', 'hor_controls.jsonl')).readlines())
        H.cmd_controls(ns10); assert md5s(D10, ctabs10) == A10 and not os.path.exists(os.path.join(D10, '_checkpoint', 'hor_controls.STALE.txt'))            # POS- same fingerprint: resumed, same bytes
        H.PERM = 499                                                                                                                                       # NEG- a changed constant
        try: H.cmd_controls(ns10); refused = ''
        except SystemExit as e: refused = str(e)
        assert 'REFUSED' in refused and 'constants.PERM: 1000 -> 499' in refused and 'not discarded' in refused, refused
        assert len(open(os.path.join(D10, '_checkpoint', 'hor_controls.jsonl')).readlines()) == n10 and os.path.exists(os.path.join(D10, '_checkpoint', 'hor_controls.STALE.txt')) and md5s(D10, ctabs10) == A10   # nothing reused, nothing deleted
        H.PERM = keep_perm; H.cmd_controls(ns10); assert md5s(D10, ctabs10) == A10                                                                           # the old constant back: the checkpoint is valid again
        H.control_specs = lambda reps, quick=False: [dict(x) for x in small10[:2]]                                                                          # NEG- another grid
        try: H.cmd_controls(ns10); refused = ''
        except SystemExit as e: refused = str(e)
        assert 'REFUSED' in refused and 'grid: 3 -> 2' in refused, refused
        H.cmd_controls(argparse.Namespace(dest=D10, reps=2, quick=True, workers=1, fresh=True))                                                             # --fresh: the explicit way on; the old units are moved aside
        assert any('.stale_' in f for f in os.listdir(os.path.join(D10, '_checkpoint')))
        d = H._fp_diff(dict(code={'a.py': '1', 'b.py': '2'}, reps=10), dict(code={'a.py': '1', 'b.py': '3'}, reps=10)); assert d == ['code.b.py: 2 -> 3'], d
    finally: H.control_specs = keep_cs; H.PERM = keep_perm
    print(f'test_hor_v50_checkpoint: all tests passed ({time.time() - t0:.0f} s)')


if __name__ == '__main__':
    main()
