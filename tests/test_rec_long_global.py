#!/usr/bin/env python
"""Tests of rec06_long_global.py (decision RC2: long-unit GLOBAL recurrence, scale multi_kb_composite_unit). Synthetic sequences only
(rec02 generators, seeded); no genome, no project table, single process.
  L1  POS- composite units of 12 kb x 4 copies are called; unit length, copy count and fraction explained as planted
  L2  each NEG- type is not called (same-family insertions, order-shuffled blocks, unplanted, short tandem only)
  L3  POS- with per-copy length jitter: REPORTED whatever the outcome (only what was measured to hold is asserted)
  L4  analyse() on the same key gives the same record and the same unit rows twice; no seconds in the record
  L5  a sequence too short for 3 units of 3 kb is NOT TESTED with a reason, has no P and is not called
  L6  the segment-permutation null keeps length and composition; seconds per Mb per null draw (printed once)
  L7  power / validation tables: the column schema, the level, the vocabulary of evidence_status.py
  L8  run_controls stopped after one saved case and resumed = uninterrupted run (byte-identical tables)
  L9  main() on a synthetic FASTA: the adaptive round, the output tables and their columns, per-species BH, statuses; loci stopped
      after two saved units and resumed = uninterrupted; a second call of main() gives byte-identical result tables
usage (from the SatChain folder): python -B -P -X utf8 tests\\test_rec_long_global.py [--keep]"""
import io, os, shutil, sys, tempfile, time, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_rec06_').replace('\\', '/'); KEEP = '--keep' in sys.argv
# the environment is read when rec_common is imported: a synthetic genome 'SYN' (upper case: Windows upper-cases environment names, and rec_common reads the genome name from SATCHAIN_REC_FASTA_<G>) and a synthetic locus table, nothing of the project
os.environ['SATCHAIN_REC_OUT'] = TMP + '/out'; os.environ['SATCHAIN_REC_LOCI'] = TMP + '/loci.tsv'; os.environ['SATCHAIN_REC_LOCI_FIX'] = ''
os.environ['SATCHAIN_REC_GENOMES'] = 'SYN'; os.environ['SATCHAIN_REC_FASTA_SYN'] = TMP + '/syn.fa'; os.environ.pop('SATCHAIN_REC_DATE', None)
import numpy as np, pandas as pd
import rec_common as C, rec06_long_global as L6, rec02_controls as C2, evidence_status as ES, checkpoint as CK
RES = []


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def case(kind, u=0, c=0, j=0.0, d=0.0, rep=0, n_max=C.ROUNDS[0]):
    key = '|'.join(map(str, ('t06', kind, u, c, j, d, rep))); seq = L6.make(kind, u, c, j, d, C.rng_for(*key.split('|')))
    rec, rows = L6.analyse(seq, key, n_max=n_max); rec['species'] = 'SYN'
    return seq, rec, rows, bool(L6.call_controls(pd.DataFrame([rec])).global_long_call.iloc[0])


def show(r): return (f"cov {r['global_long_cov']:.2f} unit {r['global_long_unit_bp']:.0f} copies {r['global_long_n_copies']} spans {r['global_long_n_spans']} P {r['global_long_P']:.3f} "
                     f"draws {r['global_long_n_draws']} adjacent homology {r['adjacent_block_homology_median']:.2f}")


# ---- L1 POS
seqP, rP, rowsP, cP = case('POS-long-composite-units', 12000, 4, 0.0, 0.10)
cps = [x for x in rowsP if x['row_type'] == 'unit_copy']
check('L1 POS- composite units 12 kb x 4 copies: called, unit and copies as planted', cP and abs(rP['global_long_unit_bp'] - 12000) <= 600 and rP['global_long_n_copies'] == 4 and rP['global_long_cov'] >= 0.8
      and rP['global_long_P'] <= 0.05 and len(cps) == 4 and all(a['rel_end'] == b['rel_start0'] for a, b in zip(cps[:-1], cps[1:])) and len(seqP) <= 120000, show(rP))

# ---- L2 NEG types
neg = {k: case(k, *a) for k, a in (('NEG-same-family-insertions', (12000, 4, 0.0, 0.10)), ('NEG-order-shuffled', (12000, 4, 0.0, 0.10)), ('NEG-unplanted', ()), ('NEG-short-tandem-only', (0, 0, 0.0, 0.10)))}
for k, (s, r, rows, called) in neg.items():
    check(f'L2 {k}: not called', not called and r['global_long_tested'] and len(s) <= 120000, f"cov {r['global_long_cov']:.2f} copies {r['global_long_n_copies']} spans {r['global_long_n_spans']} P {r['global_long_P']:.3f} draws {r['global_long_n_draws']}")
w = ''.join('ast'[['array', 'spacer', 'TE'].index(k)] for k in ['array', 'spacer', 'TE'] * 6); o = L6.squarefree_order(['array', 'spacer', 'TE'] * 6, C.rng_for('t06sq'))
word = ''.join(w[i] for i in o)
check('L2b order shuffle: every block once, no run of blocks immediately repeated', sorted(o) == list(range(18)) and not any(word[i:i + p] == word[i + p:i + 2 * p] for p in range(1, 10) for i in range(18 - 2 * p + 1)), word)

# ---- L3 POS with length jitter: reported
seqJ, rJ, rowsJ, cJ = case('POS-long-composite-units', 12000, 4, 0.1, 0.10)
lens = [x['length_bp'] for x in rowsJ if x['row_type'] == 'unit_copy' and x['copy_status'] == 'complete']
check('L3 POS- with per-copy length jitter 0.1: tested, candidate spans seen (outcome reported, not asserted)', rJ['global_long_tested'] and rJ['global_long_n_spans'] >= 1 and 0 <= rJ['global_long_cov'] <= 1,
      f"REPORT: called {cJ}; {show(rJ)}; complete copy lengths {lens}; copy_length_cv {rJ['copy_length_cv']:.3f} ({rJ['copy_length_cv_status'].split(':')[0]})")

# ---- L4 determinism
k4 = 't06|same'; s4 = L6.make('POS-long-composite-units', 5000, 3, 0.0, 0.05, C.rng_for('t06', 'same'))
a4, u4 = L6.analyse(s4, k4, n_max=29); b4, v4 = L6.analyse(s4.copy(), k4, n_max=29)
check('L4 analyse(): same key, same record and unit rows; no timing in the record', C.cp_value(a4) == C.cp_value(b4) or str(C.cp_value(a4)) == str(C.cp_value(b4)), f'{len(a4)} fields, {len(u4)} unit rows')
check('L4b unit rows identical; record carries no seconds / memory', u4 == v4 and not any('second' in k or 'rss' in k for k in a4), f"P {a4['global_long_P']:.3f} after {a4['global_long_n_draws']} draws")

# ---- L5 not tested
r5, u5 = L6.analyse(C2.bg_iid(6000, C.rng_for('t06short')), 't06|short'); d5 = L6.add_calls(pd.DataFrame([dict(r5, species='SYN')]))
check('L5 too short for 3 units of 3 kb: NOT TESTED with the reason, no P, not called', (not r5['global_long_tested']) and 'callable bp' in r5['global_long_not_tested_reason'] and np.isnan(r5['global_long_P'])
      and not d5.global_long_call.iloc[0] and np.isnan(d5.global_long_q.iloc[0]) and u5 == [], r5['global_long_not_tested_reason'][:70])

# ---- L6 null + timing
rng = C.rng_for('t06null'); x = L6.segment_permutation(seqP, rng); cb = int((seqP < 4).sum()); t = time.perf_counter(); nd = 10
nulls = [L6.long_cov(L6.segment_permutation(seqP, rng), cb) for _ in range(nd)]; per = (time.perf_counter() - t) / nd / (len(seqP) / 1e6)
check('L6 segment-permutation null: same length and composition, order changed; null fraction explained below the planted one', len(x) == len(seqP) and (np.bincount(x, minlength=5) == np.bincount(seqP, minlength=5)).all()
      and not (x == seqP).all() and max(nulls) < rP['global_long_cov'], f'null fraction explained max {max(nulls):.2f} of {nd} draws vs observed {rP["global_long_cov"]:.2f}')
print(f'TIMING  null draw: {per:.2f} s per Mb per draw (one process, {len(seqP)} bp, {nd} draws; fixture)', flush=True)

# ---- L7 tables
cells7 = [dict(kind='POS-long-composite-units', unit_bp=5000, n_copies=3, jitter=0.0, d=0.05, n=2), dict(kind='NEG-unplanted', unit_bp=0, n_copies=0, jitter=0.0, d=0.0, n=2),
          dict(kind='CHAR-long-composite-units-array-heavy', unit_bp=5000, n_copies=3, jitter=0.0, d=0.05, n=1)]
D7 = L6.run_controls(cells7, log=lambda *a: None); PW = L6.power_table(D7); V = L6.validation_table(PW)
PCOLS = ['control', 'unit_bp', 'n_copies', 'jitter', 'divergence', 'level', 'truth', 'n', 'called_v2', 'rate_v2', 'reading']
VCOLS = ['level', 'version', 'method', 'pos_n', 'pos_called', 'neg_n', 'neg_called', 'sensitivity', 'false_positive_rate', 'weakest_pos_cell', 'method_validation', 'stated_range', 'failing_cells']
check('L7 power table: schema, level, truth vocabulary', list(PW.columns) == PCOLS and set(PW.level) == {'global_long_structural'} and set(PW.truth) == {'POS', 'NEG', 'not defined'} and len(PW) == 3 and int(PW.n.sum()) == 5,
      '; '.join(f'{r.control} {r.called_v2}/{r.n}' for r in PW.itertuples()))
v = V.iloc[0]
check('L7b validation table: schema, method id, per-cell rule', list(V.columns) == VCOLS and len(V) == 1 and v.level == 'global_long_structural' and v.version == 'v2' and v.method == L6.METHOD
      and v.method == 'rec06.global_long_v1 (tandem arrangement of a multi-kb unit, segment-permutation null)' and v.method_validation in ES.METHOD_VALIDATION and v.pos_n == 2 and v.neg_n == 2,
      f'{v.method_validation} on this 5-case fixture (pos {v.pos_called}/{v.pos_n}, neg {v.neg_called}/{v.neg_n}); not a production validation')
bad = PW.copy(); bad.loc[bad.truth == 'POS', 'called_v2'] = 0
check('L7c one POS cell at 0 -> FAILED_VALIDATION with the cell named', L6.validation_table(bad).method_validation.iloc[0] == 'FAILED_VALIDATION' and 'POS-long-composite-units' in L6.validation_table(bad).failing_cells.iloc[0])
dsg = L6.design(6); dq = L6.design(6, quick=True); pos = [c for c in dsg if c['kind'].startswith('POS')]
check('L7d design: 36 POS cells (unit x copies x jitter x divergence), the four NEG types, n = 6', len(pos) == 36 and {c['unit_bp'] for c in pos} == {5000, 12000, 23000} and {c['n_copies'] for c in pos} == {3, 6}
      and {c['jitter'] for c in pos} == {0.0, 0.1} and {c['d'] for c in pos} == {0.05, 0.10, 0.20} and all(c['n'] == 6 for c in pos)
      and {c['kind'] for c in dsg if c['kind'].startswith('NEG')} == {'NEG-same-family-insertions', 'NEG-order-shuffled', 'NEG-unplanted', 'NEG-short-tandem-only'}, f'{len(dsg)} cells, quick {len(dq)} cells')


# ---- L8 / L9 progressive saving (pattern of T14 in test_rec_v50.py)
class _Stop(Exception): pass


class _DyingCheckpoint(CK.Checkpoint):
    """a checkpoint whose process 'dies' right after its k-th save of this call (the line is written, then the run stops)"""
    def __init__(self, *a, die_after=None, **k): super().__init__(*a, quiet=True, **k); self.die_after = die_after

    def save(self, key, value):
        super().save(key, value)
        if self.die_after is not None and self.new >= self.die_after: self._fh.close(); self._fh = None; raise _Stop()


def _bytes(df): return df.to_csv(sep='\t', index=False).encode()


def resumed(name, fn, die_after):
    d = os.path.join(TMP, 'cp_' + name); ref = _bytes(fn(CK.Checkpoint(d + '_ref', name, dict(t=1), quiet=True)))
    try: fn(_DyingCheckpoint(d, name, dict(t=1), die_after=die_after)); return False, -1, -1
    except _Stop: pass
    c2 = CK.Checkpoint(d, name, dict(t=1), quiet=True); n0 = len(c2); out = _bytes(fn(c2))
    return out == ref, n0, c2.new


cells8 = [dict(kind='POS-long-composite-units', unit_bp=5000, n_copies=3, jitter=0.1, d=0.05, n=2), dict(kind='NEG-unplanted', unit_bp=0, n_copies=0, jitter=0.0, d=0.0, n=1)]
ok8, n8, r8 = resumed('controls', lambda cp: L6.run_controls(cells8, cp=cp, log=lambda *a: None).drop(columns=['seconds_long_global']), 1)     # the timing column is moved to the timing table by main()
check('L8 run_controls stopped after one saved case and resumed = uninterrupted (byte-identical table)', ok8 and n8 == 1 and r8 == 2, f'{n8} case saved at the stop, {r8} run after the resume')

# ---- L9 main() on a synthetic genome: one POS locus, six loci without a long unit, one locus too short
parts = [('L_pos', L6.make('POS-long-composite-units', 5000, 4, 0.0, 0.05, C.rng_for('t06', 'locus')))] + [(f'L_none{i}', C2.bg_iid(9500, C.rng_for('t06', 'none', i))) for i in range(6)] \
    + [('L_short', C2.bg_iid(6000, C.rng_for('t06', 'shortlocus')))]
seq = []; rows = []; p = 0
for nm, s in parts:
    seq.append(np.full(100, 4, np.int8)); p += 100; rows.append(dict(locus_id=nm, species='SYN', chrom='syn', start0=p, end=p + len(s), arch_class='?')); seq.append(s); p += len(s)
g = np.concatenate(seq); txt = ''.join('ACGTN'[i] for i in g)
with open(TMP + '/syn.fa', 'w', newline='\n') as fh: fh.write('>syn\n' + '\n'.join(txt[i:i + 60] for i in range(0, len(txt), 60)) + '\n')
with open(TMP + '/syn.fa.fai', 'w', newline='\n') as fh: fh.write(f'syn\t{len(txt)}\t5\t60\t61\n')
Lt = pd.DataFrame(rows); C.write_tsv(Lt, TMP + '/loci.tsv'); Ld = C.load_loci()
back = C.Fasta(TMP + '/syn.fa').codes('syn', rows[0]['start0'], rows[0]['end'])
ok9, n9, r9 = resumed('loci', lambda cp: L6.add_calls(L6._frame(L6.escalate(L6.run_loci(Ld, cp=cp, log=lambda *a: None), Ld, cp=cp, log=lambda *a: None))), 2)
check('L9a loci stopped after two saved units and resumed = uninterrupted (byte-identical table); FASTA round trip', ok9 and n9 == 2 and (back == parts[0][1]).all(), f'{n9} units saved at the stop, {r9} run after the resume')


def run_main(extra=()):
    old = sys.argv; sys.argv = ['rec06_long_global.py', '--out', TMP + '/out', '--quick', '--n-cell', '1', '--tag', '_t'] + list(extra); buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf): L6.main()
        return 0, buf.getvalue()
    except SystemExit as e: return (e.code or 0), buf.getvalue() + str(e)
    except Exception as e: return 1, buf.getvalue() + repr(e)
    finally: sys.argv = old


RESULT = ['RECURRENCE_LONG_GLOBAL_t', 'LONG_GLOBAL_UNITS_t', 'CONTROLS_RAW_long_global', 'CONTROLS_POWER_long_global', 'METHOD_VALIDATION_long_global']
rc, o1 = run_main(); have = sorted(os.listdir(TMP + '/out')) if os.path.isdir(TMP + '/out') else []
ok_files = rc == 0 and all(C.fname(x) in have for x in RESULT + ['TIMING_long_global_t', 'RUN_INFO_recurrence'])
check('L9b main(): exit 0, the six tables and RUN_INFO written (names without a date)', ok_files, (o1[-300:] if rc else o1.strip().splitlines()[-1]))
if ok_files:
    rd = lambda x: pd.read_csv(os.path.join(TMP, 'out', C.fname(x)), sep='\t')
    P = rd(RESULT[0]).set_index('locus_id'); U = rd(RESULT[1]); RAW = rd(RESULT[2]); TM = rd('TIMING_long_global_t'); RI = rd('RUN_INFO_recurrence')
    NEED = ['species', 'chrom', 'start0', 'end', 'span_bp', 'callable_bp', 'global_long_tested', 'global_long_not_tested_reason', 'global_long_cov', 'global_long_unit_bp', 'global_long_n_copies',
            'global_long_n_spans', 'adjacent_block_homology_median', 'adjacent_block_homology_min', 'global_long_P', 'global_long_q', 'global_long_call', 'global_long_n_draws', 'global_long_P_resolved',
            'scale', 'unit_definition', 'null_long', 'rec_version']
    check('L9c locus table: the columns of the brief in their order, scale typed, no timing, no architecture class', list(P.columns[:len(NEED)]) == NEED and set(P.scale) == {'multi_kb_composite_unit'}
          and not any('second' in c or 'rss' in c or 'arch_class' in c for c in list(P.columns) + list(RAW.columns)) and len(P) == 8, f'{len(P.columns) + 1} columns')
    a = P.loc['L_pos']
    check('L9d POS locus: second round of draws (BH family of 7 tested loci), then called; loci without a unit P = 1 with no draw; short locus not tested',
          bool(a.global_long_call) and a.global_long_n_draws == C.ROUNDS[-1] and a.global_long_q <= 0.05 and a.global_long_n_copies == 4 and abs(a.global_long_unit_bp - 5000) <= 250
          and (P.loc[[f'L_none{i}' for i in range(6)], 'global_long_P'] == 1).all() and (P.loc[[f'L_none{i}' for i in range(6)], 'global_long_n_draws'] == 0).all() and not P.drop(index='L_pos').global_long_call.any()
          and (not P.loc['L_short', 'global_long_tested']) and pd.isna(P.loc['L_short', 'global_long_P']),
          f'L_pos: P {a.global_long_P:.4f} q {a.global_long_q:.4f} after {a.global_long_n_draws} draws, unit {a.global_long_unit_bp:.0f} x {a.global_long_n_copies}, fraction explained {a.global_long_cov:.2f}')
    mv = rd(RESULT[4]).method_validation.iloc[0]
    check('L9e statuses: vocabulary of evidence_status.py; a call under the --quick control design is SUPPORTED_PROVISIONAL (never promoted); no absence written', set(P.evidence_status) <= set(ES.STATUS)
          and P.loc['L_short', 'evidence_status'] == 'NOT_TESTED' and a.evidence_status == 'SUPPORTED_PROVISIONAL' and set(P.method_validation) == {'PROVISIONAL'} and set(P.loc[[f'L_none{i}' for i in range(6)], 'evidence_status']) == {'UNRESOLVED'}
          and 'NOT_DETECTED_WITH_VALIDATED_POWER' not in set(P.evidence_status) and set(P.method) == {L6.METHOD}
          and L6.add_evidence(L6.add_calls(pd.DataFrame([dict(rP, species='SYN')])), 'VALIDATED').evidence_status.iloc[0] == 'SUPPORTED',
          f'control table of this 9-case fixture: {mv}; L_pos {a.evidence_status}: {a.status_reason[:90]}')
    uc = U[(U.locus_id == 'L_pos') & (U.row_type == 'unit_copy')]
    check('L9f unit table: candidate spans and unit copies, genome = locus start0 + relative, half-open', set(U.row_type) == {'candidate_span', 'unit_copy'} and len(uc) == 4 and (U.start0 == U.rel_start0 + 100).all()
          and (U.end == U.rel_end + 100).all() and (U.length_bp == U.end - U.start0).all() and (uc.end.values[:-1] == uc.start0.values[1:]).all() and set(U.locus_id) == {'L_pos'}, f'{len(U)} rows, {len(uc)} unit copies')
    check('L9g timing table holds the seconds; RUN_INFO has the step and the PROPOSAL constants', {'kind', 'seconds', 'n_draws'} <= set(TM.columns) and set(TM.kind) == {'control', 'locus', 'TOTAL'}
          and 'long_global_t' in set(RI.step) and 'LONG_UNIT_MIN_BP=3000' in RI.proposals.iloc[-1], f'{len(TM)} timing rows')
    m1 = {x: C.md5(os.path.join(TMP, 'out', C.fname(x))) for x in RESULT}; rc2, o2 = run_main()
    m2 = {x: C.md5(os.path.join(TMP, 'out', C.fname(x))) for x in RESULT}
    check('L9h second call of main() (every unit read from the checkpoint): byte-identical result tables', rc2 == 0 and m1 == m2 and 'already saved' in o2, o2.strip().splitlines()[-1] if o2.strip() else '')

nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} tests passed, {nf} failed, {time.time() - T0:.0f}s; temporary folder {TMP}' + ('' if KEEP else ' (removed)'))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if nf else 0)
