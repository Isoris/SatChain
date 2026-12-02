#!/usr/bin/env python3
"""tests/test_rec_phases.py (SatChain v5.0; 2026-12-01, lane DRIVERREQ; requests 3 and 4 of receipt WIRING; decision RC4): the evidence
step and the gate on the folders of recurrence phases B and C, the phase labels of the coverage table, and the crosswalk stop of rec03.
SYNTHETIC token loci only (rec03_tokens.synthetic_tokens and hand-written orders); the folders are made with the functions rec03's main
calls, in a temporary folder. Nothing here is a result on real loci.
  POS- P01 coverage / manifest of a phase-B call carry phase B on the loci it ran on, list phase A as another folder and C as PENDING;
  NEG-     a phase-A call writes the table of before (rows A, B PENDING, C PENDING)
  NEG- P02 rec03_tokens.py --cross without its crosswalk stops (exit 2) before anything is written; --allow-missing-crosswalk is the way back (argument parsed)
  POS- P03 phase B folder: rec05_assemble.py --phase B writes pair evidence, graph, summary, resolution and promoted tables in THAT folder,
           every row with phase B and its scope; BH families = scope x test of the folder; gate grec --phase B passes (log gate_grec_B)
  POS- P04 phase C folder: only the cross-genome scope X+Y enters (phase C); the within-genome rows of the folder are left out and counted;
           validation from the cross-genome planted pairs; gate grec --phase C passes under its own name
  NEG- P05 stops (exit 2, nothing written): absent folder, folder without a pair table, --phase B on a phase-A folder, --phase C on a
           folder without a cross-genome scope, phase folder without its control tables
  NEG- P06 the gate FAILS on damaged copies: a row relabelled to another phase; a within-genome row added to the phase-C evidence;
           a phase-A table (BSI row) added to a phase folder; an edge table whose phase column is another phase
  NEG- P07 the phase-A path is untouched by --phase: the default call on a folder without profile tables still writes its pair tables
usage: python -B -P -X utf8 tests/test_rec_phases.py [--keep]"""
import json, os, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_recphase_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_REC_OUT'] = TMP; os.environ['SATCHAIN_GATE_LOGDIR'] = TMP + '/logs'
for k in ('SATCHAIN_REC_LOCI', 'SATCHAIN_REC_FEATURES', 'SATCHAIN_REC_DATE'): os.environ.pop(k, None)
import numpy as np, pandas as pd
import rec_common as C, rec03_tokens as T3, rec05_assemble as A5, gates_rec as GR
PY =[sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; quiet = lambda *x, **k: None


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + f' | [{time.time() - T0:.0f}s] ' + text, flush=True)


def rd(folder, name):
    p = os.path.join(folder, name); return pd.read_csv(p, sep='\t') if os.path.exists(p) else None


def make_folder(out, tok, loci, phase, cross=(), label_map=None, n_cell=1, sizes=(12,)):
    """a phase folder as rec03_tokens.main writes it (same functions, same order), from synthetic tokens; -> (pair table, seconds)"""
    os.makedirs(out, exist_ok=True); t = time.time(); p = os.path.join(out, 'TOKENS.pkl')
    pd.to_pickle(dict(tok=tok, children={}, level='coarse', source='synthetic', version=C.VERSION), p); m = C.md5(p); open(os.path.join(out, 'TOKENS_md5.txt'), 'w').write(f'{m}  TOKENS.pkl\n')
    ids = list(tok); O, tm = T3.between(tok, loci, ids, log=quiet, schedule='sequential_ci', cross=list(cross), label_map=label_map)
    O['tokens_md5'] = m; O['token_level'] = 'coarse'; O['rec_version'] = C.VERSION
    O['phase'] = np.where(O.scope.astype(str).str.contains('+', regex=False), 'C', 'B' if phase == 'B' else 'A')
    for sp, d in O.groupby('scope'): C.write_tsv(d, os.path.join(out, C.fname(f'MSSP_BETWEEN_TOKENS_v2_{sp}', '.tsv.gz')))
    M = T3.manifest(loci.assign(chrom='syn', start0=0, end=loci.span_bp), ids, tok, phase=phase); C.write_tsv(M, os.path.join(out, C.fname('LOCUS_MANIFEST')))
    C.write_tsv(T3.coverage(O, M, None, '', phase=phase), os.path.join(out, C.fname('COVERAGE_recurrence_tokens')))
    Ow = O[~O.scope.astype(str).str.contains('+', regex=False)]; Ox = O[O.scope.astype(str).str.contains('+', regex=False)]
    def thr_of(X): return {f'{s}_{mo}': min(T3.family_threshold(d, f'{s}_{mo}') for _, d in X.groupby('scope')) for s, mo in T3.TESTS if f'{s}_{mo}_P' in X}
    def m_of(X): return int(max([d[f'{s}_{mo}_P'].notna().sum() for _, d in X.groupby('scope') for s, mo in T3.TESTS if f'{s}_{mo}_P' in X] + [0]))
    p_thr = thr_of(Ow); need = min([p_thr[x] for x in T3.CTRL_TEST.values() if x in p_thr] + [C.ALPHA]); pools = T3.genome_pools(tok, loci); big = max(pools, key=lambda k: len(pools[k][0]))
    D = T3.controls(pools[big], n_cell=n_cell, cap=T3.seq_control_cap(need, m_of(Ow)), sizes=sizes, log=quiet, schedule='sequential_ci', p_thr=p_thr, m_family=m_of(Ow))
    PW = T3.control_power(D, p_thr); C.write_tsv(PW, os.path.join(out, C.fname('CONTROLS_POWER_tokens'))); C.write_tsv(T3.control_validation(PW), os.path.join(out, C.fname('METHOD_VALIDATION_tokens')))
    if len(Ox):
        px = thr_of(Ox); Dx = T3.controls(pools[big], n_cell=n_cell, cap=0, sizes=sizes, log=quiet, cross=True, schedule='sequential_ci', p_thr=px, m_family=m_of(Ox))
        PWx = T3.control_power(Dx, px); C.write_tsv(PWx, os.path.join(out, C.fname('CONTROLS_POWER_tokens_cross'))); C.write_tsv(T3.control_validation(PWx), os.path.join(out, C.fname('METHOD_VALIDATION_tokens_cross')))
    C.write_tsv(T3.resolution_table(O), os.path.join(out, C.fname('RESOLUTION_tokens')))
    C.write_tsv(loci.reset_index(), os.path.join(out, 'loci_fixture.tsv'))
    return O, time.time() - t


def step(script, *args, loci=None, logdir=None):
    env = dict(os.environ); env.pop('SATCHAIN_REC_OUT', None)
    if loci: env['SATCHAIN_REC_LOCI'] = loci
    if logdir: env['SATCHAIN_GATE_LOGDIR'] = logdir
    return subprocess.run(PY + [f'{CODE}/{script}'] + list(args), capture_output=True, text=True, encoding='utf-8', errors='replace', env=env)


class R:      # result of an in-process call, shaped like subprocess.CompletedProcess
    def __init__(self, rc, out, err): self.returncode, self.stdout, self.stderr = rc, out, err


def inproc(mod, argv, loci='', logdir=None):
    """the script's main() in this process (same code path as the command line; a subprocess costs about 10 s of imports on a loaded machine)"""
    import contextlib, io
    keep = (sys.argv, C.PATHS['loci'], os.environ.get('SATCHAIN_GATE_LOGDIR')); so, se = io.StringIO(), io.StringIO(); rc = 0
    sys.argv = [mod.__file__] + list(argv); C.PATHS['loci'] = loci
    if logdir: os.environ['SATCHAIN_GATE_LOGDIR'] = logdir
    try:
        with contextlib.redirect_stdout(so), contextlib.redirect_stderr(se): mod.main()
    except SystemExit as e: rc = e.code if isinstance(e.code, int) else (0 if e.code is None else 1); se.write('' if isinstance(e.code, (int, type(None))) else str(e.code))
    finally:
        sys.argv, C.PATHS['loci'] = keep[0], keep[1]
        if keep[2] is not None: os.environ['SATCHAIN_GATE_LOGDIR'] = keep[2]
    return R(rc, so.getvalue(), se.getvalue())


def assemble(folder, phase, sub=False):
    args = ['--out', folder] + (['--phase', phase] if phase else [])
    return step('rec05_assemble.py', *args, loci=f'{folder}/loci_fixture.tsv') if sub else inproc(A5, args, loci=f'{folder}/loci_fixture.tsv')
def gate(folder, phase, name=None, sub=False):
    args = ['grec', '--out', folder, '--tree', folder, '--phase', phase] + (['--gate-name', name] if name else [])
    return step('gates_rec.py', *args, loci=f'{folder}/loci_fixture.tsv', logdir=f'{folder}/logs') if sub else inproc(GR, args, loci=f'{folder}/loci_fixture.tsv', logdir=f'{folder}/logs')
def glog(folder, name):
    p = f'{folder}/logs/gate_{name}.json'; return json.load(open(p)) if os.path.exists(p) else {}


# ---------------------------------------------------------------- fixtures: phase B (one genome, 6 loci) and phase C (two genomes, joined labels)
tokB, lociB = T3.synthetic_tokens(6, 20261201, sizes=(5, 9, 12, 12, 14, 30), genome='Syn')
tokB['Syn_SYN00003'] = [tuple(x) for x in tokB['Syn_SYN00002']]            # a planted pair: the same order twice (12 components)
B = f'{TMP}/recurrence_phaseB'; OB, secB = make_folder(B, tokB, lociB, 'B')
ordr = list('abcdefghabcd'); L = lambda pre, s: T3._tok_list([pre + c for c in s], [1] * len(s), [300 + 10 * i for i in range(len(s))])
tokC = {'X1': L('x', ordr), 'X2': L('x', 'hgfedcbahgfe'), 'X3': L('x', 'abcdabcdabcd'), 'Y1': L('y', ordr), 'Y2': L('y', 'pqrspqrspqrs'), 'Y3': L('y', 'hgfedcbahgfe')}
lociC = pd.DataFrame(dict(locus_id=list(tokC), species=['X', 'X', 'X', 'Y', 'Y', 'Y'], arch_class='?', dominant_family='', span_bp=5000)).set_index('locus_id')
cw = {**{'x' + c: 'J' + c for c in 'abcdefgh'}, **{'y' + c: 'J' + c for c in 'abcdefgh'}}
Cc = f'{TMP}/recurrence_phaseC/X_Y'; OC, secC = make_folder(Cc, tokC, lociC, 'A', cross=[('X', 'Y')], label_map=cw)
print(f'fixtures: phase B {len(OB)} pairs in {secB:.0f} s, phase C folder {len(OC)} pairs ({int(OC.scope.eq("X+Y").sum())} cross-genome) in {secC:.0f} s', flush=True)

# ---- P01 coverage and manifest labels
CVB = rd(B, 'COVERAGE_recurrence_tokens.tsv'); MB = rd(B, 'LOCUS_MANIFEST.tsv'); MA = T3.manifest(lociB.assign(chrom='syn', start0=0, end=lociB.span_bp), list(tokB), tokB); CVA = T3.coverage(OB.assign(phase='A'), MA)
runB = CVB[CVB.state == 'RUN']
check('POS- P01 phase-B call: the rows of its loci carry phase B; A is listed as another folder, C as PENDING; manifest says B',
      list(runB.phase.str[0]) == ['B'] and list(runB.scope) == ['Syn'] and int(runB.loci_eligible.iloc[0]) == 6 and int(runB.pairs_eligible.iloc[0]) == 15 and set(CVB[CVB.phase.str[0] == 'A'].state) == {'NOT_IN_THIS_CALL'}
      and set(CVB[CVB.phase.str[0] == 'C'].state) == {'PENDING'} and ''.join(sorted(set(CVB.phase.str[0]))) == 'ABC' and set(MB.phase) == {'B'} and set(MB.phases_of_this_table) == {'B (within genome)'} and MB.selection_rule.str.startswith('phase B').all(),
      str([(p[:9], s, st) for p, s, st in zip(CVB.phase, CVB.scope, CVB.state)]))
check('NEG- P01 phase-A call: the table of before (loci rows A, B PENDING, C PENDING)', [(p[0], st) for p, st in zip(CVA.phase, CVA.state)] == [('A', 'RUN'), ('B', 'PENDING'), ('C', 'PENDING')]
      and CVA.phase.iloc[0] == 'A (loci of the architecture table, within genome)' and set(MA.phases_of_this_table) == {'A (within genome)'}, str(list(zip(CVA.phase, CVA.state))))

# ---- P02 rec03: --cross without the crosswalk stops before anything is written
o2 = f'{TMP}/p02'; p = step('rec03_tokens.py', '--out', o2, '--cross', 'X,Y', '--crosswalk', f'{TMP}/nope.tsv'); open(f'{TMP}/empty_cw.tsv', 'w').close()
pe = inproc(T3, ['--out', o2, '--cross', 'X,Y', '--crosswalk', f'{TMP}/empty_cw.tsv']); pn = inproc(T3, ['--out', o2, '--cross', 'X,Y'])
check('NEG- P02 rec03 --cross with an absent (real process), an empty or no crosswalk: exit 2, reason given, no folder made; the way back exists as an option', [p.returncode, pe.returncode, pn.returncode] == [2, 2, 2] and 'crosswalk table is absent or empty' in p.stderr
      and 'no --crosswalk given' in pn.stderr and not os.path.exists(o2) and "'--allow-missing-crosswalk'" in open(f'{CODE}/rec03_tokens.py', encoding='utf-8').read(), (p.stderr + pn.stderr)[-300:])

# ---- P03 phase B: assemble + gate
a = assemble(B, 'B', sub=True); EP = rd(B,'EVIDENCE_between_pairs.tsv.gz'); ED = rd(B, 'GRAPH_edges_v2.tsv'); GS = rd(B, 'GRAPH_summary_v2.tsv'); FR = rd(B, 'SUMMARY_resolution_families.tsv'); PR = rd(B, 'PROMOTED_recurrence.tsv'); UU = rd(B, 'GRAPH_undecided_pairs_v2.tsv')
okB = a.returncode == 0 and EP is not None and len(EP) == 6 * len(OB) and set(EP.phase) == {'B'} and set(EP.scope) == {'Syn'} and not EP['index'].astype(str).str.startswith('BSI').any()
tabs = all(X is not None and 'phase' in X.columns and (not len(X) or set(X.phase.astype(str)) == {'B'}) for X in (ED, GS, FR, UU)) and PR is not None and {'phase', 'scope'} <= set(PR.columns)
fam = FR is not None and set(FR.scope) == {'Syn'} and int(FR.m.max()) <= len(OB) and 'not computed in this folder' in str(GS.edge_rule_indices_computed.iloc[0]) and 'FCS_w;ROI_g;ASI' in str(GS.edge_rule_indices_computed.iloc[0])
planted = EP[(EP.A == 'Syn_SYN00002') & (EP.B == 'Syn_SYN00003') & (EP['index'] == 'ROI_g')]
check('POS- P03 rec05 --phase B: pair evidence of that folder only, every row phase B + scope, tables carry the phase; BH families of the folder (one scope, m <= its pairs); BSI stated as not computed',
      okB and tabs and fam and len(planted) == 1 and planted.observed.iloc[0] == 'yes', f'exit {a.returncode}; {len(EP) if EP is not None else None} rows; planted identical pair ROI_g: {planted.evidence_status.iloc[0] if len(planted) else None} ({planted.decision_state.iloc[0] if len(planted) else None}); '
      f'statuses {EP.evidence_status.value_counts().to_dict() if EP is not None else None}; edges {len(ED) if ED is not None else None}; {a.stderr.strip()[-300:]}')
gB = gate(B, 'B'); jB = glog(B, 'grec_B'); lines = [l for l in gB.stdout.splitlines() if l.startswith(('FAIL', 'PASS'))]
check('POS- P03 gate grec --phase B passes with its own log; the phase item and the token items ran; locus-level items are not checked',
      gB.returncode == 0 and jB.get('result') == 'PASS' and jB.get('phase') == 'B' and any('grec_phase_scope_rows' in l and l.startswith('PASS') for l in lines) and any('grec_tokens_md5' in l and l.startswith('PASS') for l in lines)
      and any('grec_sequential_decisions' in l for l in lines) and any('grec_scope_phases_tracked' in l and l.startswith('PASS') for l in lines) and not any('grec_one_status_per_locus_level' in l or 'grec_controls_local' in l for l in lines)
      and 'grec_phase_folder' in gB.stdout and not os.path.exists(f'{B}/logs/gate_grec.json'), f'exit {gB.returncode}; {len(lines)} items; FAIL lines: {[l[:160] for l in lines if l.startswith("FAIL")]} {gB.stderr.strip()[-400:]}')

# ---- P04 phase C: assemble + gate
a = assemble(Cc, 'C'); EC = rd(Cc, 'EVIDENCE_between_pairs.tsv.gz'); EDc = rd(Cc, 'GRAPH_edges_v2.tsv'); FRc = rd(Cc, 'SUMMARY_resolution_families.tsv'); MVc = rd(Cc, 'SUMMARY_method_validation.tsv')
nx_ = int(OC.scope.eq('X+Y').sum()); nw = len(OC) - nx_
r11 = EC[(EC.A == 'X1') & (EC.B == 'Y1') & (EC['index'] == 'ROI_g')] if EC is not None else []
check('POS- P04 rec05 --phase C: only the cross-genome scope enters (phase C); within-genome rows left out and counted; validation from the cross-genome planted pairs; own BH family',
      a.returncode == 0 and EC is not None and len(EC) == 6 * nx_ and set(EC.phase) == {'C'} and set(EC.scope) == {'X+Y'} and f'{nw} within-genome rows of this folder left out' in a.stdout and set(FRc.scope) == {'X+Y'}
      and len(r11) == 1 and r11.observed.iloc[0] == 'yes' and MVc is not None and MVc.measure.astype(str).str.contains('between genomes').all() and (EDc is None or not len(EDc) or set(EDc.phase) == {'C'}),
      f'exit {a.returncode}; {len(EC) if EC is not None else None} rows = 6 x {nx_}; X1-Y1 ROI_g {r11.evidence_status.iloc[0] if len(r11) else None} ({r11.decision_state.iloc[0] if len(r11) else None}, method {r11.method_validation.iloc[0] if len(r11) else None}); {a.stderr.strip()[-300:]}')
gC = gate(Cc, 'C', 'grec_C_X_Y'); jC = glog(Cc, 'grec_C_X_Y'); linesC = [l for l in gC.stdout.splitlines() if l.startswith(('FAIL', 'PASS'))]
check('POS- P04 gate grec --phase C passes under its own name; cross-genome control cells recomputed', gC.returncode == 0 and jC.get('result') == 'PASS' and jC.get('phase') == 'C' and any('grec_controls_cross_' in l for l in linesC)
      and any('grec_phase_scope_rows' in l and l.startswith('PASS') for l in linesC), f'exit {gC.returncode}; FAIL lines: {[l[:160] for l in linesC if l.startswith("FAIL")]} {gC.stderr.strip()[-400:]}')

# ---- P05 stops
e1 = f'{TMP}/empty_folder'; os.makedirs(e1); C.write_tsv(lociB.reset_index(), f'{e1}/loci_fixture.tsv')
s = [inproc(A5, ['--out', f'{TMP}/no_such_folder', '--phase', 'B'], loci=f'{B}/loci_fixture.tsv'), assemble(e1, 'B'), assemble(Cc, 'B'), assemble(B, 'C')]
nc = f'{TMP}/no_controls'; os.makedirs(nc)
for f in os.listdir(B):
    if f.startswith(('MSSP_', 'TOKENS', 'loci_fixture')): shutil.copy2(f'{B}/{f}', f'{nc}/{f}')
s.append(assemble(nc, 'B')); gx = inproc(GR, ['grec', '--out', f'{TMP}/no_such_folder', '--phase', 'B']); ge = gate(e1, 'B')
check('NEG- P05 stops with the reason and writes nothing: absent folder, no pair table, --phase B on a folder with phase-A / cross rows, --phase C without a cross scope, no control tables; gate: absent folder exit 2, empty folder FAIL',
      [x.returncode for x in s] == [2, 2, 2, 2, 2] and 'does not exist' in s[0].stderr and 'no token pair table' in s[1].stderr and 'phase B needs the folder written by' in s[2].stderr and 'holds no cross-genome scope' in s[3].stderr
      and 'control tables' in s[4].stderr and all('Nothing was written' in x.stderr for x in s) and not os.path.exists(f'{nc}/EVIDENCE_between_pairs.tsv.gz') and not os.path.exists(f'{e1}/PROMOTED_recurrence.tsv')
      and gx.returncode == 2 and ge.returncode == 1 and 'grec_tables_present' in ge.stdout, ' / '.join(x.stderr.strip()[-90:] for x in s))

# ---- P06 the gate fails on damaged copies
def damaged(src, name, fn):
    d = f'{TMP}/dmg_{name}'; shutil.copytree(src, d, ignore=shutil.ignore_patterns('logs')); fn(d); return d
def relabel(d):
    e = rd(d, 'EVIDENCE_between_pairs.tsv.gz'); e.loc[e.index[:3], 'phase'] = 'A'; C.write_tsv(e, f'{d}/EVIDENCE_between_pairs.tsv.gz')
def add_within(d):
    e = rd(d, 'EVIDENCE_between_pairs.tsv.gz'); x = e.iloc[:2].copy(); x['A'] = 'X1'; x['B'] = 'X2'; x['scope'] = 'X'; C.write_tsv(pd.concat([e, x], ignore_index=True), f'{d}/EVIDENCE_between_pairs.tsv.gz')
def add_bsi(d):
    e = rd(d, 'EVIDENCE_between_pairs.tsv.gz'); x = e.iloc[:1].copy(); x['index'] = 'BSI'; x['method'] = 'rec04.BSI'; x['evidence_status'] = 'UNRESOLVED'; x['decision_state'] = 'not_rejected'; C.write_tsv(pd.concat([e, x], ignore_index=True), f'{d}/EVIDENCE_between_pairs.tsv.gz')
def edge_phase(d):
    f = rd(d, 'SUMMARY_resolution_families.tsv'); f['phase'] = 'A'; C.write_tsv(f, f'{d}/SUMMARY_resolution_families.tsv')
dm = [(damaged(B, 'relabel', relabel), 'B', 'grec_phase_scope_rows'), (damaged(Cc, 'within', add_within), 'C', 'grec_phase_scope_rows'), (damaged(B, 'bsi', add_bsi), 'B', 'grec_phase_no_sequence_index'), (damaged(B, 'famphase', edge_phase), 'B', 'grec_phase_scope_rows')]
res6 = []
for d, ph_, item in dm:
    r = gate(d, ph_); res6.append((r.returncode, any(l.startswith('FAIL') and item in l for l in r.stdout.splitlines())))
check('NEG- P06 gate FAILS (exit 1, the item named) on: a row relabelled to phase A; a within-genome row in the phase-C evidence; a sequence-index row in a phase folder; a family table of another phase',
      res6 == [(1, True)] * 4, str(res6))

# ---- P07 the default (phase A) call is not changed by the new argument: same folder content read as before (token pairs only: no profile tables)
A7 = f'{TMP}/phaseA_like'; shutil.copytree(B, A7, ignore=shutil.ignore_patterns('logs', 'EVIDENCE_*', 'GRAPH_*', 'PROMOTED_*', 'SUMMARY_*', 'RUN_INFO*'))
for f in os.listdir(A7):
    if f.startswith('MSSP_BETWEEN_TOKENS'): t7 = pd.read_csv(f'{A7}/{f}', sep='\t'); t7['phase'] = 'A'; C.write_tsv(t7, f'{A7}/{f}')
a7 = assemble(A7, None); E7 = rd(A7, 'EVIDENCE_between_pairs.tsv.gz'); cmpc = [c for c in EP.columns if c != 'phase']
same = E7 is not None and len(E7) == len(EP) and E7[cmpc].astype(str).equals(EP[cmpc].astype(str))
check('NEG- P07 default call (phase A) on the same pair table: runs without --phase, rows carry phase A, every other column equals the phase-B table (the phase changes no value)', a7.returncode == 0 and same and set(E7.phase) == {'A'}, f'exit {a7.returncode} {a7.stderr.strip()[-300:]}')

# ---- P08 stage blocks of the phase evidence steps and gates
import tomllib
with open(f'{ROOT}/dag/stages.toml', 'rb') as fh: ST = {s['id']: s for s in tomllib.load(fh)['stage']}
flat = lambda s: [t for c in s['cmds'] for t in c]
try:
    aB, gBs, aC, gCs = ST['rec_assemble_B'], ST['grec_B'], ST['rec_assemble_C'], ST['grec_C']; fa, fg, fc, fgc = flat(aB), flat(gBs), flat(aC), flat(gCs)
    okS = (aB['after'] == ['rec_tokens_B'] and gBs['after'] == ['rec_assemble_B'] and aC['after'] == ['rec_tokens_C'] and gCs['after'] == ['rec_assemble_C'] and aC['scope'] == gCs['scope'] == 'pair' and aB['scope'] == gBs['scope'] == 'joint'
           and all(s['state'] == 'optional' for s in (aB, gBs, aC, gCs)) and fa[fa.index('--phase') + 1] == 'B' and fg[fg.index('--phase') + 1] == 'B' and fc[fc.index('--phase') + 1] == 'C' and fgc[fgc.index('--phase') + 1] == 'C'
           and fa[fa.index('--out') + 1] == '{run}/recurrence_phaseB' and fc[fc.index('--out') + 1] == '{run}/recurrence_phaseC/{a}_{b}' and all('recurrence_phaseB/' in o for o in aB['outputs']) and all('recurrence_phaseC/{a}_{b}/' in o for o in aC['outputs'])
           and gBs['outputs'] == ['{run}/logs/gate_grec_B.json'] and gCs['outputs'] == ['{run}/logs/gate_grec_C_{a}_{b}.json'] and fgc[fgc.index('--gate-name') + 1] == 'grec_C_{a}_{b}'
           and aB['env']['SATCHAIN_REC_LOCI'].startswith('{s.arch_phase_b}') and not (set(aB['outputs']) | set(aC['outputs'])) & set(ST['rec_assemble']['outputs'])
           and {os.path.basename(o) for o in aB['outputs']} <= set(os.listdir(B)) and {os.path.basename(o) for o in aC['outputs']} <= set(os.listdir(Cc))
           and all(ST[s].get('acceptance_exit') == 4 for s in ('rec_tokens', 'rec_tokens_B', 'rec_tokens_C')) and 'grec' not in gBs['outputs'][0].replace('grec_B', ''))
    whyS = ''
except Exception as e: okS, whyS = False, f'{type(e).__name__}: {e}'
check('POS- P08 stages rec_assemble_B / grec_B / rec_assemble_C / grec_C: after their token stage, --phase, own folders and gate logs, never a file of the phase-A stages; every declared output is written by the fixture run; the three token stages carry acceptance_exit = 4', okS, whyS)

bad = [n for n, o in RES if not o]
print(f'\n{len(RES) - len(bad)} of {len(RES)} checks passed in {time.time() - T0:.1f} s' + (f'; FAILED: {bad}' if bad else ''))
print(f'fixture sizes: phase B {len(OB)} pairs (6 evidence rows per pair), phase C {int(OC.scope.eq("X+Y").sum())} cross-genome pairs; fixture statuses are not results')
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
