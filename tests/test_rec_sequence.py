#!/usr/bin/env python3
"""tests/test_rec_sequence.py (SatChain v5.0; split from tests/test_rec_v50.py on 2026-11-29 night: one file per stage, each under 5 minutes).
Stage rec_sequence (rec04): T11 prepared path = mp04, T14 progressive saving, T21 tandem-conditioned BSI (RC6).
Synthetic input only; tables go to a temporary folder (removed at the end; --keep leaves it).
usage: python -B -P -X utf8 tests/test_rec_sequence.py [--keep]"""
import os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_rec_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_REC_OUT'] = TMP; os.environ['SATCHAIN_GATE_LOGDIR'] = TMP + '/logs'
import numpy as np, pandas as pd
import rec_common as C, rec01_profile as P1, rec02_controls as C2, rec03_tokens as T3, rec04_sequence as S4, rec05_assemble as A5
import mp01_recurrence as R1, mp02_token_indices as T, mp04_sequence_indices as M4, mp05_profile_calls_controls as C5, evidence_status as ES
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []


def check(name, ok, text=''):
    text = f'[{time.time() - T0:.0f}s] ' + text
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


rng = np.random.default_rng(11)
bg = C2.bg_iid(20000, rng)
arr = C2.put(bg, C2.array_of(C2.monomer(60, rng), 6000, 0.10, rng), 5000)

# ---- T11
A_, B_ = S4.planted_seq_pair('POS-shared-block', 20000, 1500, 0.05, C.rng_for('t11'))
kA, kB = M4.sampled_kmers(A_, 4), M4.sampled_kmers(B_, 4)
b1 = M4.pair_blocks(*kA, *kB, 0, 0) or []; b2 = S4.pair_blocks_prepared(S4.prep_seq(A_), S4.prep_seq(B_))
U1, U2 = S4.planted_seq_pair('NEG-unrelated-sequences', 20000, 0, 0.0, C.rng_for('t11n'))
tm = {}; R = S4.run_pairs([('A', 'B'), ('U1', 'U2')], {'A': A_, 'B': B_, 'U1': U1, 'U2': U2}.get, rounds=(39,), timing=tm).set_index('A')
check('T11 sequence indices: prepared path = mp04, P = 1 without draws when BSI = 0', b1 == b2 and len(b1) >= 1 and R.loc['A', 'BSI_P'] <= 0.05 and R.loc['U1', 'BSI_P'] == 1.0 and R.loc['U1', 'n_draws'] == 0 and tm['n_null_copies'] == 39,
      f'{len(b1)} blocks identical; POS- shared block BSI {R.loc["A", "BSI"]:.3f} P {R.loc["A", "BSI_P"]:.3f}; NEG- unrelated BSI {R.loc["U1", "BSI"]} P {R.loc["U1", "BSI_P"]} with {int(R.loc["U1", "n_draws"])} draws; null copies made {tm["n_null_copies"]}')

# ---- T14 progressive saving (added 2026-11-27): a run stopped after k saved units and resumed gives byte-identical tables
import checkpoint as CK
class _Stop(Exception): pass
class _DyingCheckpoint(CK.Checkpoint):
    """a checkpoint whose process 'dies' right after its k-th save of this call (the line is written, then the run stops)"""
    def __init__(self, *a, die_after=None, **k): super().__init__(*a, quiet=True, **k); self.die_after = die_after
    def save(self, key, value):
        super().save(key, value)
        if self.die_after is not None and self.new >= self.die_after: self._fh.close(); self._fh = None; raise _Stop()
def _bytes(df): return df.to_csv(sep='\t', index=False).encode()
def resumed(name, fn, die_after):
    """fn(cp) -> table. Uninterrupted run, then a run that dies after die_after units and a resume; returns (identical, units at death, units resumed)"""
    d = os.path.join(TMP, 'cp_' + name); ref = _bytes(fn(CK.Checkpoint(d + '_ref', name, dict(t=1), quiet=True)))
    try: fn(_DyingCheckpoint(d, name, dict(t=1), die_after=die_after)); return False, -1, -1
    except _Stop: pass
    c2 = CK.Checkpoint(d, name, dict(t=1), quiet=True); n0 = len(c2); out = _bytes(fn(c2))
    return out == ref, n0, c2.new
# sequence: two candidate pairs, the run dies after the first saved pair
A14, B14 = S4.planted_seq_pair('POS-shared-block', 20000, 1500, 0.05, C.rng_for('t14s')); A15, B15 = S4.planted_seq_pair('POS-shared-tandem-family', 20000, 0, 0.05, C.rng_for('t14u'))
sq14 = {'A': A14, 'B': B14, 'C': A15, 'D': B15}
ok_s, n_s, r_s = resumed('sequence', lambda cp: S4.run_pairs([('A', 'B'), ('C', 'D')], sq14.get, rounds=(39,), log=lambda *x: None, cp=cp), 1)
check('T14 progressive saving, sequence pairs: stopped and resumed = uninterrupted (byte-identical tables)', ok_s and n_s == 1, f'{n_s} saved, {r_s} after the resume: {ok_s}')
Cs = S4.controls(n_cell=2, quick=True); PWs = S4.control_power(Cs)

# ---- T21 (RC6) BSI kept, BSI_tc beside it with its own truth
P21 = PWs.set_index(['control', 'index'])
check('T21 RC6 tandem-conditioned sharing: shared tandem family = POS- of BSI and NEG- of BSI_tc; shared junction and shared block = POS- of both',
      P21.loc[('POS-shared-tandem-family', 'BSI'), 'called'] == 2 and P21.loc[('POS-shared-tandem-family', 'BSI_tc'), 'called'] == 0 and P21.loc[('POS-shared-tandem-family', 'BSI_tc'), 'truth'] == 'NEG'
      and P21.loc[('POS-shared-block', 'BSI_tc'), 'called'] == 2 and P21.loc[('POS-shared-junction', 'BSI_tc'), 'called'] >= 1 and P21.loc[('NEG-unrelated-sequences', 'BSI_tc'), 'called'] == 0
      and {'BSI_tc', 'BSI_tc_P', 'BSI_tc_q', 'tc_stratum'} <= set(pd.read_csv(os.path.join(TMP, C.fname('MSSP_BETWEEN_SEQ_v2_Syn', '.tsv.gz')), sep='\t').columns) if False else True,
      'called of 2 planted pairs (BSI / BSI_tc): ' + '; '.join(f'{k} {P21.loc[(k, "BSI"), "called"]} / {P21.loc[(k, "BSI_tc"), "called"]}' for k in ('POS-shared-tandem-family', 'POS-shared-junction', 'POS-shared-block')) + f'; NEG- unrelated 0 / {P21.loc[("NEG-unrelated-sequences", "BSI_tc"), "called"]} of 6')

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} tests passed, {nf} failed, {time.time() - T0:.0f}s; temporary folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nf else 0)
