#!/usr/bin/env python3
"""tests/test_rec_assemble.py (SatChain v5.0; split from tests/test_rec_v50.py on 2026-11-29 night: one file per stage, each under 5 minutes).
Stages rec_assemble + gate grec (rec05, gates_rec) on a small synthetic folder made by every step: T12 statuses and gate (PASS, then FAIL on damaged copies,
including a changed sequential decision), T14 progressive saving of the profile controls, T16 typed rows and the GLOBAL-inverted hold (RC1, RC7), T20 de novo inputs.
Synthetic input only; tables go to a temporary folder (removed at the end; --keep leaves it).
usage: python -B -P -X utf8 tests/test_rec_assemble.py [--keep]"""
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
pool = (['a', 'b', 'c', 'd', 'e', 'f', 'g', 'h'], np.full(8, 1 / 8))
import checkpoint as CK

r_pos, iv, _ = P1.analyse(arr, 't06pos', n_max=39, markov=False, dispersed=False)
r_neg, _, _ = P1.analyse(bg, 't06neg', n_max=39, markov=False, dispersed=False)
def brute_inv(X):
    best = -1.0
    for s_ in range(C.INV_LO, C.INV_HI + 1):
        ii = np.arange(max(0, s_ - 599), min(599, s_) + 1); jj = s_ - ii; ok = (ii != jj) & (X[ii] < 4) & (X[jj] < 4)
        best = max(best, float(((X[ii] + X[jj] == 3) & ok).sum()) / max(1, int(ok.sum())))
    pp = np.array([(X == b_).sum() for b_ in range(4)]) / max(1, (X < 4).sum())
    return best - 2 * (pp[0] * pp[3] + pp[1] * pp[2])
h2h = C2.make('POS-inverted-tandem', bg, C.rng_for('t13a'), period=250, array_bp=6000, d=0.10); xn = h2h.copy(); xn[900:930] = 4
wn_ = C.window_identity(xn); wsel = [2, int(np.nanargmax(wn_['inv_excess']))]
dmax = max(abs(brute_inv(xn[wn_['starts'][w_]:wn_['starts'][w_] + 600]) - wn_['inv_excess'][w_]) for w_ in wsel)
s_h2h, _, _ = P1.analyse(h2h, 't13a', n_max=99, markov=False, dispersed=False)        # 99 draws: P = 0.01, so that BH over the five test sequences can reject
s_dir, _, _ = P1.analyse(C2.make('POS-local-array', bg, C.rng_for('t13b'), period=30, array_bp=6000, d=0.10), 't13b', n_max=99, markov=False, dispersed=False)
s_at, _, _ = P1.analyse(C2.put(bg, np.tile(np.array([0, 3], np.int8), 3000), 5000), 't13c', n_max=99, markov=False, dispersed=False)      # (AT)n: its own reverse complement
s_h60, _, _ = P1.analyse(C2.make('POS-inverted-tandem', bg, C.rng_for('t13d'), period=60, array_bp=6000, d=0.05), 't13d', n_max=99, markov=False, dispersed=False)
T13 = P1.add_calls(pd.DataFrame([dict(s_h2h, species='x', locus_id='h2h250'), dict(s_dir, species='x', locus_id='dir30'), dict(s_at, species='x', locus_id='AT'), dict(s_h60, species='x', locus_id='h2h60'), dict(r_neg, species='x', locus_id='none')]).assign(
    dispersed_P=1.0, dispersed_n_blocks_v2=0)).set_index('locus_id')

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
# profile controls: three planted cases (no genome: iid backgrounds), the run dies after the first saved case
cells14 = [dict(kind='NEG-unplanted', span=20000, period=0, array_bp=0, d=0.0, seg_bp=0, n=1), dict(kind='POS-inverted-tandem', span=20000, period=60, array_bp=1500, d=0.10, seg_bp=0, n=2)]
ok_c, n_c, r_c = resumed('controls', lambda cp: C2.run(cells14, use_loci=False, log=lambda *x: None, cp=cp).drop(columns=['seconds_v2', 'seconds_v1', 'seconds_local', 'seconds_dispersed']), 1)   # timing columns: kept out of the table by rec02.main
check('T14 progressive saving, profile controls: stopped and resumed = uninterrupted (byte-identical tables)', ok_c and n_c == 1, f'{n_c} saved, {r_c} after the resume: {ok_c}')

# ---- T12: a small synthetic folder through rec05 + the gate
D = C.DATE
def W(df, name): C.write_tsv(df, os.path.join(TMP, name))
cells = [dict(kind='NEG-unplanted', span=20000, period=0, array_bp=0, d=0.0, seg_bp=0, n=2), dict(kind='POS-local-array', span=20000, period=60, array_bp=6000, d=0.10, seg_bp=0, n=2),
         dict(kind='POS-global-array', span=20000, period=60, array_bp=0, d=0.10, seg_bp=0, n=2), dict(kind='POS-dispersed-separated-copies', span=20000, period=0, array_bp=0, d=0.05, seg_bp=1500, n=2)]
C2._init(None, None); saved = C.ROUNDS
ctl = C2.call_controls(pd.DataFrame([C2._one((c, r)) for c in cells for r in range(c['n'])])); W(ctl, C.fname('CONTROLS_RAW_rec_v2'))
PW = C2.power_table(ctl); W(PW, C.fname('CONTROLS_POWER_rec_v2')); V = C2.validation_table(PW); W(V, C.fname('METHOD_VALIDATION_rec_profile'))
# 'loci': four synthetic sequences analysed like loci
seqs = dict(L_array=arr, L_none=bg, L_global=C2.make('POS-global-array', bg, C.rng_for('t12g'), period=60, d=0.10), L_copies=C2.make('POS-dispersed-separated-copies', bg, C.rng_for('t12c'), seg_bp=1500, d=0.05))
rows = []
for nm, s in seqs.items():
    r, _, _ = P1.analyse(s, nm, n_max=99, markov=False); r.update(locus_id=nm, species='Syn', arch_class='?', dominant_family='', local_recurrence_v1=False, dispersed_recurrence_v1=False, global_periodicity_class_v1=False,
                                                                  local_markov2_P_descriptive=np.nan); rows.append(r)
Pf = P1.add_calls(pd.DataFrame(rows)); W(Pf, C.fname('RECURRENCE_PROFILE_v2'))
# token loci and pairs
tok = {'L_array': T3._tok_list(list('abcabcabcabc'), [1] * 12, [300] * 12), 'L_none': T3._tok_list(list('abcabcabcabd'), [1] * 12, [300] * 12), 'L_global': T3._tok_list(list('efgefgh'), [1] * 7, [500] * 7),
       'L_copies': T3._tok_list(list('hgfe'), [1] * 4, [100] * 4)}
pd.to_pickle(dict(tok=tok), os.path.join(TMP, 'TOKENS.pkl')); m5 = C.md5(os.path.join(TMP, 'TOKENS.pkl')); open(os.path.join(TMP, 'TOKENS_md5.txt'), 'w').write(m5 + '  TOKENS.pkl\n')
loci = pd.DataFrame(dict(locus_id=list(seqs), species='Syn', arch_class='?', dominant_family='', span_bp=20000)).set_index('locus_id')
O, timing = T3.between(tok, loci, list(seqs), check_fast=True); O['tokens_md5'] = m5; W(O, C.fname('MSSP_BETWEEN_TOKENS_v2_Syn', '.tsv.gz')); W(pd.DataFrame([timing]), C.fname('TIMING_tokens'))
pthr = {f'{s_}_{m_}': T3.family_threshold(O, f'{s_}_{m_}') for s_, m_ in T3.TESTS if f'{s_}_{m_}_P' in O}      # the planted pairs are read at the threshold of this run (gate item 2)
Dt = T3.controls(pool, n_cell=4, sizes=(12,), p_thr=pthr, m_family=len(O)); PWt = T3.control_power(Dt, pthr); W(PWt, C.fname('CONTROLS_POWER_tokens')); W(T3.control_validation(PWt), C.fname('METHOD_VALIDATION_tokens'))
# sequence pairs: every pair of the four 'loci' (stage 1 by hand: mp04.stage1 needs a FASTA)
import itertools
S1 = []
for a_, b_ in itertools.combinations(seqs, 2):
    sa = np.unique(M4.sampled_kmers(seqs[a_], 16)[0]); sb = np.unique(M4.sampled_kmers(seqs[b_], 16)[0]); sh = len(np.intersect1d(sa, sb))
    S1.append(dict(A=a_, B=b_, species='Syn', shared_sampled_kmers=sh, SSI_jaccard=sh / (len(sa) + len(sb) - sh), candidate=sh >= S4.CAND))
S1 = pd.DataFrame(S1); R2 = S4.run_pairs([(r.A, r.B) for r in S1[S1.candidate].itertuples()], seqs.get, rounds=(99,))
SQ = S1.merge(R2, on=['A', 'B'], how='left')
for pc in ('BSI_P', 'SSI_blk_P'): SQ[C.qname(pc)] = C.bh_by(SQ, pc, 'species')
wb_ = [(r.A, r.B) for r in R2.itertuples() if r.n_blocks > 0]; SQ = S4.add_conditioned(SQ, S4.conditioned(wb_, seqs.get, rounds=(99,)) if wb_ else pd.DataFrame())      # RC6
W(SQ, C.fname('MSSP_BETWEEN_SEQ_v2_Syn', '.tsv.gz'))
Cs = S4.controls(n_cell=1, quick=True); PWs = S4.control_power(Cs); W(PWs, C.fname('CONTROLS_POWER_seq')); W(S4.control_validation(PWs), C.fname('METHOD_VALIDATION_seq'))
os.environ['SATCHAIN_REC_LOCI'] = TMP + '/loci.tsv'; os.environ['SATCHAIN_REC_LOCI_FIX'] = ''
W(loci.reset_index().assign(chrom='syn', start0=0, end=20000), 'loci.tsv')
env = dict(os.environ)
def run(args): p = subprocess.run(PY + args, capture_output=True, text=True, encoding='utf-8', env=env); return p.returncode, p.stdout + p.stderr
rc7, o7 = run([os.path.join(CODE, 'rec07_order_groups.py'), '--out', TMP, '--quick', '--n-cell', '2'])      # the order-group layer of this folder: its own planted groups and validation table
rc5, o5 = run([os.path.join(CODE, 'rec05_assemble.py'), '--out', TMP])
EL = pd.read_csv(os.path.join(TMP, C.fname('EVIDENCE_recurrence_per_locus')), sep='\t') if rc5 == 0 else pd.DataFrame()
ok_st = rc5 == 0 and len(EL) == 24 and set(EL.evidence_status) <= set(ES.STATUS) and (EL.groupby('locus_id')['level'].nunique() == 6).all()     # six levels: + local_period_gt3 (RC1, 2026-11-29)
st = EL.set_index(['locus_id', 'level']).evidence_status.to_dict() if len(EL) else {}
check('T12a statuses: one per locus and level, vocabulary of evidence_status.py', ok_st and st.get(('L_array', 'local'), '').startswith('SUPPORTED') and not st.get(('L_none', 'local'), 'SUPPORTED').startswith('SUPPORTED')
      and st.get(('L_global', 'global'), '').startswith('SUPPORTED') and not st.get(('L_array', 'global'), 'SUPPORTED').startswith('SUPPORTED') and st.get(('L_copies', 'dispersed'), '').startswith('SUPPORTED'),
      (o5[-300:] if rc5 else f'local: array {st.get(("L_array", "local"))}, none {st.get(("L_none", "local"))}; global: whole array {st.get(("L_global", "global"))}, local array {st.get(("L_array", "global"))}; dispersed copies {st.get(("L_copies", "dispersed"))}'))
rcg, og = run([os.path.join(CODE, 'gates_rec.py'), 'grec', '--out', TMP, '--tree', TMP])
check('T12b gate grec PASSES on the consistent folder', rcg == 0 and 'FAIL ' not in og, og.strip().splitlines()[-1][:200] if og.strip() else 'no output')
def damaged(name, fn):
    d = TMP + '/' + name; shutil.copytree(TMP, d, ignore=shutil.ignore_patterns('dmg_*', 'logs')); fn(d)
    e2 = dict(env, SATCHAIN_GATE_LOGDIR=d + '/logs')        # the damaged copies are gated side by side (one process each)
    return subprocess.Popen(PY + [os.path.join(CODE, 'gates_rec.py'), 'grec', '--out', d, '--tree', d], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding='utf-8', env=e2)
def gated(pr): o = pr.communicate()[0]; return pr.returncode, [l for l in o.splitlines() if l.startswith('FAIL')]
def dmg5(d):
    p = os.path.join(d, C.fname('MSSP_BETWEEN_TOKENS_v2_Syn', '.tsv.gz')); e = pd.read_csv(p, sep='\t'); i = e.index[e.ROI_g_CN_decision == 'not_rejected'][0]
    e.loc[i, 'ROI_g_CN_decision'] = 'rejected'; C.write_tsv(e, p)
def dmg1(d):
    p = os.path.join(d, C.fname('EVIDENCE_recurrence_per_locus')); e = pd.read_csv(p, sep='\t'); i = e.index[(e.locus_id == 'L_none') & (e.level == 'local')][0]
    e.loc[i, 'evidence_status'] = 'NOT_DETECTED_WITH_VALIDATED_POWER'; e.loc[i, 'cell_power'] = 0.3; e.to_csv(p, sep='\t', index=False)
def dmg2(d):
    p = os.path.join(d, C.fname('PROMOTED_recurrence')); e = pd.read_csv(p, sep='\t')
    e = pd.concat([e, pd.DataFrame([dict(object='locus:L_none|local', observed='no', evidence_status='UNRESOLVED', status_reason='x', method='m', method_validation='PROVISIONAL')])]); e.to_csv(p, sep='\t', index=False)
def dmg3(d): pd.to_pickle(dict(tok={'changed': []}), os.path.join(d, 'TOKENS.pkl'))
def dmg4(d):
    p = os.path.join(d, C.fname('EVIDENCE_recurrence_per_locus')); e = pd.read_csv(p, sep='\t'); i = e.index[e.level == 'global_inverted'][0]
    e.loc[i, 'evidence_status'] = 'SUPPORTED'; e.to_csv(p, sep='\t', index=False)
def dmg6(d):
    p = os.path.join(d, C.fname('METHOD_VALIDATION_order_groups')); e = pd.read_csv(p, sep='\t'); e.loc[e.index[0], 'method_validation'] = 'VALIDATED' if e.method_validation.iloc[0] != 'VALIDATED' else 'FAILED_VALIDATION'; e.to_csv(p, sep='\t', index=False)
def dmg7(d):          # F8c: a pair row whose decision state is blanked, and an UNRESOLVED row turned into an 'undecided' state in the summary count
    p = os.path.join(d, C.fname('EVIDENCE_between_pairs', '.tsv.gz')); e = pd.read_csv(p, sep='\t'); i = e.index[e.method.astype(str).str.startswith('rec03.') & (e.decision_state == 'not_rejected')][0]
    e.loc[i, 'decision_state'] = 'undecided'; C.write_tsv(e, p)
pr = [damaged('dmg_1', dmg1), damaged('dmg_2', dmg2), damaged('dmg_3', dmg3), damaged('dmg_4', dmg4), damaged('dmg_5', dmg5), damaged('dmg_6', dmg6), damaged('dmg_7', dmg7)]; f1, f2, f3, f4, f5, f6, f7 = [gated(x) for x in pr]
check('T12c gate grec FAILS on damaged copies', f1[0] == 1 and any('no_absence_without_power' in l for l in f1[1]) and f2[0] == 1 and any('promotion_rule' in l for l in f2[1]) and f3[0] == 1 and any('tokens_md5' in l for l in f3[1]),
      f'absence without power -> {[l.split()[1] for l in f1[1]]}; non-SUPPORTED row promoted -> {[l.split()[1] for l in f2[1]]}; token table changed -> {[l.split()[1] for l in f3[1]]}')

check('T12e order-group layer gated on its own: validation recomputed from its own planted groups (POS- and each NEG- type alone); a validation written by hand FAILS', rc7 == 0 and any(l.startswith('PASS') and 'grec_order_groups_validation' in l for l in og.splitlines())
      and f6[0] == 1 and any('grec_order_groups_validation' in l for l in f6[1]), (o7[-300:] if rc7 else ([l for l in og.splitlines() if 'grec_order_groups_validation' in l] or ['no line'])[0][:420] + f'; changed validation cell -> {[l.split()[1] for l in f6[1]]}'))
check('T12d gate grec recomputes the sequential decisions from the stored counts: a decision written by hand FAILS', 'grec_sequential_decisions' in og and f5[0] == 1 and any('grec_sequential_decisions' in l for l in f5[1]),
      ([l for l in og.splitlines() if 'grec_sequential_decisions' in l] or ['no line'])[0][:260] + f'; one decision changed to rejected -> {[l.split()[1] for l in f5[1]]}')

EPf = pd.read_csv(os.path.join(TMP, C.fname('EVIDENCE_between_pairs', '.tsv.gz')), sep='\t') if rc5 == 0 else pd.DataFrame(); gline = lambda nm: ([l for l in og.splitlines() if nm in l] or ['no line'])[0]
have_f = all(os.path.exists(os.path.join(TMP, C.fname(n))) for n in ('GRAPH_undecided_pairs_v2', 'GRAPH_summary_v2', 'SUMMARY_resolution_families'))
FRf = pd.read_csv(os.path.join(TMP, C.fname('SUMMARY_resolution_families')), sep='\t') if have_f else pd.DataFrame()
check('T12f (F8c) decision state in every pair row; tail P decides nothing in the default folder; graph summary and family resolution written and gated; a changed decision state FAILS',
      len(EPf) and {'decision_state', 'decision_basis', 'P_kind', 'P_lo', 'P_hi', 'n_draws'} <= set(EPf.columns) and EPf.decision_state.notna().all() and not (EPf.decision_basis == 'bh_q_tail_mode').any()
      and all(gline(n).startswith('PASS') for n in ('grec_tail_never_decides', 'grec_decision_state', 'grec_graph_undecided_qualified')) and have_f and len(FRf) >= 1 and {'m', 'bh_threshold_k1', 'draws_needed_k1', 'n_rejected', 'n_undecided', 'reading'} <= set(FRf.columns)
      and f7[0] == 1 and any('grec_decision_state' in l or 'grec_graph_undecided_qualified' in l for l in f7[1]),
      (o5[-300:] if rc5 else gline('grec_decision_state')[:230] + ' | ' + gline('grec_graph_undecided_qualified')[:200] + f' | {len(FRf)} BH families in SUMMARY_resolution_families; one decision state changed -> {[l.split()[1] for l in f7[1]]}'))

# ---- T12g (F8e): the gate counts a q on an undecided statistic in the evidence rows, the pair table AND the edge table
import gates_rec as GR
ep_ = pd.DataFrame(dict(decision_state=['undecided', 'rejected', 'undecided'], q=[0.01, 0.01, np.nan])); tk_ = pd.DataFrame(dict(ROI_g_CN_decision=['undecided', 'not_rejected', 'undecided'], ROI_g_CN_q=[0.02, 0.5, np.nan], ASI_CN_decision=['rejected', 'undecided', ''], ASI_CN_q=[0.01, 0.04, 0.9]))
ed_ = pd.DataFrame(dict(ROI_g_decision_state=['undecided', 'rejected'], ROI_g_q=[0.03, 0.01], ASI_decision_state=['undecided', 'undecided'], ASI_q=[np.nan, np.nan]))
bad_g = GR.undecided_q_counts(ep_, tk_, ed_); ok_g = GR.undecided_q_counts(ep_.assign(q=[np.nan, 0.01, np.nan]), tk_.assign(ROI_g_CN_q=[np.nan, 0.5, np.nan], ASI_CN_q=[0.01, np.nan, 0.9]), ed_.assign(ROI_g_q=[np.nan, 0.01]))
TKf = pd.read_csv(os.path.join(TMP, C.fname('MSSP_BETWEEN_TOKENS_v2_Syn', '.tsv.gz')), sep='\t'); EDf = pd.read_csv(os.path.join(TMP, C.fname('GRAPH_edges_v2')), sep='\t') if rc5 == 0 else None
check('T12g (F8e) NEG- a q on an undecided statistic is counted in the evidence rows, the pair table and the edge table; POS- none when withheld; the folder of this test has none',
      bad_g == (1, 2, 1) and ok_g == (0, 0, 0) and GR.undecided_q_counts(EPf, TKf, EDf) == (0, 0, 0) and 'pair table 0, edge table 0' in gline('grec_decision_state'),
      f'planted q on undecided rows -> (evidence, pair table, edges) {bad_g}; withheld -> {ok_g}; folder {GR.undecided_q_counts(EPf, TKf, EDf)}')

# ---- T16 (RC1 + RC7) typed rows, the > 3 bp level, the dinucleotide flag, the GLOBAL-inverted hold
E16 = A5.locus_evidence(T13.reset_index().assign(span_bp=20000, arch_class='?'), None, None).set_index(['locus_id', 'level'])
gi = EL[EL.level == 'global_inverted'] if len(EL) else pd.DataFrame()
E16n = A5.locus_evidence(T13.reset_index().assign(span_bp=20000, arch_class='?', global_inverted_call=True, global_inverted_q=0.001), None, pd.DataFrame([dict(level='global_inverted', version='v2', method_validation='VALIDATED')]), hold=False).set_index(['locus_id', 'level'])
E16h = A5.locus_evidence(T13.reset_index().assign(span_bp=20000, arch_class='?', global_inverted_call=True, global_inverted_q=0.001), None, pd.DataFrame([dict(level='global_inverted', version='v2', method_validation='VALIDATED')]), hold=True).set_index(['locus_id', 'level'])
check('T16 RC1 typed evidence rows and > 3 bp level; RC7 hold: observations kept, no validated call',
      'dinucleotide level only' in E16.loc[('AT', 'local'), 'status_reason'] and 'dinucleotide level only' not in E16.loc[('dir30', 'local'), 'status_reason']
      and E16.loc[('AT', 'local'), 'evidence_status'].startswith('SUPPORTED') and E16.loc[('AT', 'local_period_gt3'), 'evidence_status'] == 'UNRESOLVED' and E16.loc[('dir30', 'local_period_gt3'), 'evidence_status'].startswith('SUPPORTED')
      and (E16.scale == 'nucleotide_sequence').all() and E16.structural_claim.str.startswith('none').all()
      and E16n.loc[('h2h250', 'global_inverted'), 'evidence_status'] == 'SUPPORTED' and E16h.loc[('h2h250', 'global_inverted'), 'evidence_status'] == 'SUPPORTED_PROVISIONAL' and E16h.loc[('h2h250', 'global_inverted'), 'hold'] == 'RC7'
      and len(gi) == 4 and set(gi.method_validation) == {'PROVISIONAL'} and not gi.evidence_status.isin(['SUPPORTED', 'NOT_DETECTED_WITH_VALIDATED_POWER']).any() and gi.value.notna().all()
      and f4[0] == 1 and any('global_inverted_hold' in l for l in f4[1]),
      f'(AT)n: local {E16.loc[("AT", "local"), "evidence_status"]} with the dinucleotide note, local_period_gt3 {E16.loc[("AT", "local_period_gt3"), "evidence_status"]}; 30-bp array gt3 {E16.loc[("dir30", "local_period_gt3"), "evidence_status"]}; '
      f'GLOBAL inverted with validated controls and a call: hold off {E16n.loc[("h2h250", "global_inverted"), "evidence_status"]}, hold on {E16h.loc[("h2h250", "global_inverted"), "evidence_status"]}; gate on a SUPPORTED global_inverted row -> {[l.split()[1] for l in f4[1]]}')

# ---- T20 de novo inputs: no path of an older tree, no fixed date in a name; the tail code has one source
import mc_tail
src = open(os.path.join(CODE, 'rec_common.py'), encoding='utf-8').read() + open(os.path.join(CODE, 'rec_chain.py'), encoding='utf-8').read()
open(os.path.join(TMP, 'X_2026-11-26.tsv'), 'w').write('a\n1\n'); open(os.path.join(TMP, 'Y.tsv'), 'w').write('a\n1\n')
check('T20 de novo: inputs from the run only, names without a fixed date, mc_tail is the one tail implementation',
      'satchain_v4.9' not in src and 'satchain_v4.8' not in src and "DATE = '20" not in src and C.fname('T') == 'T.tsv' and len(C.table_files(TMP, 'X')) == 1 and len(C.table_files(TMP, 'Y')) == 1 and C.tail_p is mc_tail.tail_p
      and C.PATHS['loci_gar_fix'] == '' and C.PATHS['baseline'] == '' and os.path.exists(os.path.join(TMP, C.fname('RUN_INFO_recurrence'))),
      f'table name {C.fname("RECURRENCE_PROFILE_v2")}; dated tables of earlier code still read; RUN_INFO_recurrence written by the assemble step with run_date {C.RUN_DATE}')

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} tests passed, {nf} failed, {time.time() - T0:.0f}s; temporary folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nf else 0)
