#!/usr/bin/env python3
"""tests/test_wiring_rec.py (SatChain v5.0; 2026-11-30, lane WIRING): the start gate and the small producers of the recurrence phases
(code/rec_phase_tools.py; decisions RC4, RC5, RC9), the stage blocks that use them (dag/stages.toml), and the zero-length gap rows of
the architecture step (decision HOR10). Synthetic tables and a temporary run root only: nothing here is a result on real loci.
  NEG- G01 gate: no acceptance file, a file without its keys, or a phase that is not listed -> exit 4 with the reason
  POS- G02 gate: a listed phase passes; A accepted does not accept B or C; a needed input absent or empty -> exit 4
  POS- G03 crosswalk: family rows with one global id kept; subfamily, superseded, ambiguous and two-global-id rows listed as left out;
           read as rec03_tokens.py reads it (local_id -> global_id)
  NEG- G04 crosswalk: absent library, a genome without rows, no global family in both genomes -> exit 2, no table
  POS- G05 units: every composite unit as locus_id, unit_id, start0, end; rec07.within_locus_groups cuts the token path with it
  NEG- G06 units: absent table, missing column, end <= start -> exit 2; a table without unit rows -> header + NOTE row
  POS- G07 stage blocks: the three token stages start with their gate; phases B and C write into their own folders; rec_order_groups
           gets --units; sat_profiles gets --anchors and --denominators; run_family declares its 13 tables
  NEG- G08 the real driver on a temporary run root: `run rec_tokens` and `run rec_tokens_B` stop at the gate (exit 4), rec03 is never
           started; with phase A accepted only, rec_tokens_B is still refused
  POS- G09 architecture gap rows: an N interval gives its bp; a contig join inside or at either end of a stretch is seen with 0 bp;
  NEG-     a join one base outside is not seen (it was, when joins were widened to 1 bp)
usage: python -B -P -X utf8 tests/test_wiring_rec.py [--keep]"""
import csv, os, shutil, subprocess, sys, tempfile, time, tomllib
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_wiring_').replace('\\', '/'); KEEP = '--keep' in sys.argv
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; TAB = '\t'; TOOL = f'{CODE}/rec_phase_tools.py'


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(x) for x in r) + '\n')


def text(path, s):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write(s)


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def tool(*args): return subprocess.run(PY + [TOOL] + list(args), capture_output=True, text=True)


# ---- G01, G02 gate
acc = f'{TMP}/acc.txt'; p0 = tool('gate', '--phase', 'A', '--acceptance', acc)
text(acc, 'accepted_by: author\nphases: A\n'); p1 = tool('gate', '--phase', 'A', '--acceptance', acc)
text(acc, '# acceptance of the token benchmark\naccepted_by: author\ndate: 2026-12-01\nphases: A\nbenchmark: bench_rec_tokens 2026-11-29\n')
pa = tool('gate', '--phase', 'A', '--acceptance', acc); pb = tool('gate', '--phase', 'B', '--acceptance', acc); pc = tool('gate', '--phase', 'C', '--acceptance', acc)
check('NEG- G01 gate refuses: no file, missing keys, phase not listed (exit 4, reason given)', p0.returncode == 4 and 'acceptance file is absent' in p0.stderr and p1.returncode == 4 and "['date', 'benchmark']" in p1.stderr
      and pb.returncode == 4 and 'and not B' in pb.stderr and '25 hours' in pb.stderr and pc.returncode == 4, (p0.stderr + p1.stderr + pb.stderr).strip()[-260:])
text(acc, 'accepted_by: author\ndate: 2026-12-01\nphases: A, B ,C\nbenchmark: bench_rec_tokens 2026-11-29\nnote: budget stop accepted\n'); text(f'{TMP}/empty.tsv', '')
ok3 = [tool('gate', '--phase', x, '--acceptance', acc).returncode for x in 'ABC']; pn = tool('gate', '--phase', 'C', '--acceptance', acc, '--need', f'{TMP}/nope.tsv'); pe = tool('gate', '--phase', 'C', '--acceptance', acc, '--need', acc, f'{TMP}/empty.tsv')
check('POS- G02 gate passes a listed phase; A alone accepts only A; a needed input absent or empty stops', pa.returncode == 0 and 'accepted by author' in pa.stdout and ok3 == [0, 0, 0] and pn.returncode == 4 and pe.returncode == 4 and 'absent or empty' in pe.stderr, f'{ok3} {pa.stdout.strip()[-120:]}')

# ---- G03, G04 crosswalk
GC = ['global_id', 'genome', 'local_id', 'level', 'local_family', 'status', 'founder', 'successor']
G = [('SATF0001', 'Xa', 'XaSat01', 'family', 'XaSat01', 'new', 'XaSat01', ''), ('SATF0001', 'Yb', 'YbSat07', 'family', 'YbSat07', 'assigned', 'XaSat01', ''), ('SATF0002', 'Xa', 'XaSat02', 'family', 'XaSat02', 'new', 'XaSat02', ''),
     ('SATF0003', 'Yb', 'YbSat09', 'family', 'YbSat09', 'new', 'YbSat09', ''), ('', 'Yb', 'YbSat11', 'family', 'YbSat11', 'ambiguous', '', ''), ('SATF0001', 'Xa', 'XaSat01.V1', 'subfamily', 'XaSat01', 'assigned', '', ''),
     ('SATF0004', 'Xa', 'XaSat05', 'family', 'XaSat05', 'assigned', '', 'SATF0001'), ('SATF0005', 'Xa', 'XaSat06', 'family', 'XaSat06', 'new', '', ''), ('SATF0006', 'Xa', 'XaSat06', 'family', 'XaSat06', 'assigned', '', ''),
     ('SATF0009', 'Zc', 'ZcSat01', 'family', 'ZcSat01', 'new', '', '')]
wr(f'{TMP}/xsp/global_ids.tsv', GC, G); p = tool('crosswalk', '--global-ids', f'{TMP}/xsp/global_ids.tsv', '--genomes', 'Xa', 'Yb', '--out', f'{TMP}/cw/CROSSWALK_family.tsv')
cw = {}; ex = {}
if p.returncode == 0:
    import pandas as pd
    d = pd.read_csv(f'{TMP}/cw/CROSSWALK_family.tsv', sep='\t'); cw = dict(zip(d.local_id.astype(str), d.global_id.astype(str)))          # exactly as rec03_tokens.py builds label_map (no comment character)
    ex ={r['local_id']: r['reason'] for r in rd(f'{TMP}/cw/CROSSWALK_family_excluded.tsv')}
check('POS- G03 crosswalk kept and left out as stated', cw == {'XaSat01': 'SATF0001', 'YbSat07': 'SATF0001', 'XaSat02': 'SATF0002', 'YbSat09': 'SATF0003'} and set(ex) == {'YbSat11', 'XaSat01.V1', 'XaSat05', 'XaSat06'}
      and 'two global ids' in ex['XaSat06'] and 'ambiguous' in ex['YbSat11'], f'{cw} {sorted(ex)} {p.stderr.strip()[-200:]}')
wr(f'{TMP}/xsp/g2.tsv', GC, [g for g in G if g[1] == 'Xa']); wr(f'{TMP}/xsp/g3.tsv', GC, [g for g in G if g[2] in ('XaSat02', 'YbSat09')])
q = [tool('crosswalk', '--global-ids', f'{TMP}/xsp/nope.tsv', '--genomes', 'Xa', 'Yb', '--out', f'{TMP}/cw2/c.tsv'), tool('crosswalk', '--global-ids', f'{TMP}/xsp/g2.tsv', '--genomes', 'Xa', 'Yb', '--out', f'{TMP}/cw2/c.tsv'),
     tool('crosswalk', '--global-ids', f'{TMP}/xsp/g3.tsv', '--genomes', 'Xa', 'Yb', '--out', f'{TMP}/cw2/c.tsv')]
check('NEG- G04 crosswalk stops: absent library, genome without rows, no global family in both genomes', [x.returncode for x in q] == [2, 2, 2] and 'is absent' in q[0].stderr and 'genome Yb has no usable' in q[1].stderr and 'no global family has members in both' in q[2].stderr
      and not os.path.exists(f'{TMP}/cw2/c.tsv'), ' / '.join(x.stderr.strip()[-100:] for x in q))

# ---- G05, G06 units
UC = ['genome', 'locus_id', 'locus_class', 'chrom', 'unit_index', 'family', 'unit_start0', 'unit_end', 'unit_bp', 'has_gap']
U = [('Xa', 'Xa_L1', 'P', 'c1', 1, 'XaSat01', 1000, 2000, 1000, 0), ('Xa', 'Xa_L1', 'P', 'c1', 2, 'XaSat01', 2000, 3000, 1000, 0), ('Xa', 'Xa_L1', 'P', 'c1', 3, 'XaSat01', 3000, 4000, 1000, 1), ('Xa', 'Xa_L2', 'C', 'c2', 1, 'XaSat02', 500, 900, 400, 0)]
wr(f'{TMP}/arch/composite_units.tsv', UC, U); p = tool('units', '--composite-units', f'{TMP}/arch/composite_units.tsv', '--out', f'{TMP}/rec/ORDER_GROUP_UNITS.tsv')
R = rd(f'{TMP}/rec/ORDER_GROUP_UNITS.tsv') if p.returncode == 0 else []; grp = {}; why = ''
try:
    import pandas as pd, rec07_order_groups as R7
    tok = {'Xa_L1': [('satA' if i % 2 == 0 else f'int{i % 3}', '+', 100, 1000 + 250 * i, 1000 + 250 * i + 200) for i in range(12)], 'Xa_L2': [('satB', '+', 100, 520, 600)]}
    grp = R7.within_locus_groups(tok, pd.read_csv(f'{TMP}/rec/ORDER_GROUP_UNITS.tsv', sep='\t'))          # exactly as rec07_order_groups.py reads --units (no comment character)
except Exception as e: why = f'{type(e).__name__}: {e}'
check('POS- G05 units table = every composite unit; rec07 cuts the token path of a locus into its units', p.returncode == 0 and [(r['locus_id'], r['unit_id'], r['start0'], r['end']) for r in R] == [(u[1], f'u{u[4]}', str(u[6]), str(u[7])) for u in U]
      and set(grp) == {'Xa_L1'} and [s['structure_id'] for s in grp['Xa_L1']] == ['Xa_L1#u1', 'Xa_L1#u2', 'Xa_L1#u3'] and all(len(s['tokens']) == 4 for s in grp['Xa_L1']), why or f'{ {k: [len(s["tokens"]) for s in v] for k, v in grp.items()} } {p.stderr.strip()[-150:]}')
wr(f'{TMP}/arch/u_bad.tsv', UC, [('Xa', 'Xa_L1', 'P', 'c1', 1, 'f', 2000, 2000, 0, 0)]); wr(f'{TMP}/arch/u_col.tsv', [c for c in UC if c != 'unit_end'], []); wr(f'{TMP}/arch/u_none.tsv', UC, [])
q = [tool('units', '--composite-units', f'{TMP}/arch/{n}', '--out', f'{TMP}/rec2/u.tsv') for n in ('nope.tsv', 'u_col.tsv', 'u_bad.tsv')]; pz = tool('units', '--composite-units', f'{TMP}/arch/u_none.tsv', '--out', f'{TMP}/rec3/u.tsv')
check('NEG- G06 units stop on an absent table, a missing column, a reversed unit; no unit row = header + NOTE', [x.returncode for x in q] == [2, 2, 2] and not os.path.exists(f'{TMP}/rec2/u.tsv') and pz.returncode == 0 and rd(f'{TMP}/rec3/u.tsv') == []
      and any(r['item'] == 'NOTE' for r in rd(f'{TMP}/rec3/u_summary.tsv')), ' / '.join(x.stderr.strip()[-80:] for x in q))

# ---- G07 stage blocks
with open(f'{ROOT}/dag/stages.toml', 'rb') as fh: ST = {s['id']: s for s in tomllib.load(fh)['stage']}
def flat(s): return [t for c in s['cmds'] for t in c]
gates = {sid: (ST[sid]['cmds'][0][1].endswith('rec_phase_tools.py') and ST[sid]['cmds'][0][2:5] == ['gate', '--phase', ph] and ST[sid]['cmds'][1][1].endswith('rec03_tokens.py') and ST[sid]['state'] == ('wired' if ph == 'A' else 'optional'))
         for sid, ph in (('rec_tokens', 'A'), ('rec_tokens_B', 'B'), ('rec_tokens_C', 'C'))}
outA = set(ST['rec_tokens']['outputs']); B = ST['rec_tokens_B']; Cc = ST['rec_tokens_C']; fb = flat(B); fc = flat(Cc)
own = not (outA & set(B['outputs'])) and not (outA & set(Cc['outputs'])) and all('recurrence_phaseB/' in o for o in B['outputs']) and all('recurrence_phaseC/' in o for o in Cc['outputs'])
sched = all(f[f.index('--schedule') + 1] == 'sequential_ci' and '--max-seconds' in f for f in (flat(ST['rec_tokens']), fb, fc))
rf = ST['run_family']['outputs']; sp = flat(ST['sat_profiles']); og = flat(ST['rec_order_groups'])
check('POS- G07 stage blocks as specified', all(gates.values()) and own and sched and fb[fb.index('--phase') + 1:][:1] == ['B'] and '--cross' in fc and '--crosswalk' in fc and B['env']['SATCHAIN_REC_LOCI'].startswith('{s.arch_phase_b}')
      and '--units' in og and og[og.index('--units') + 1] in ST['rec_units']['outputs'] and og[og.index('--units') + 1] in ST['rec_order_groups']['inputs'] and 'rec_units' in ST['rec_order_groups']['after']
      and '--anchors' in sp and sp[sp.index('--anchors') + 1] in ST['profile_anchors']['outputs'] and '--denominators' in sp and sp[sp.index('--denominators') + 1] in ST['genome_denominators']['outputs']
      and len([o for o in rf if o.endswith('.tsv')]) == 13 and len(rf) == 14 and all(ST[s]['outputs'] for s in ('rec_loci_B', 'rec_crosswalk_C', 'rec_units', 'run_family_loci', 'profile_anchors', 'profile_anchors_controls', 'genome_denominators')),
      f'gates {gates} own folders {own} schedule {sched} run_family outputs {len(rf)}')

# ---- G08 the real driver, temporary run root: the gate stops the stage before rec03 starts
RUN = f'{TMP}/run'
for f in ('architecture_v50/loci.tsv', 'architecture_v50/features.tsv', 'architecture_v50_phaseB/loci.tsv', 'architecture_v50_phaseB/features.tsv', 'merge/locus_table.tsv'): text(f'{RUN}/{f}', 'locus_id\n')
def drive(stage):
    return subprocess.run(PY[:2] + ['-X', 'utf8', f'{CODE}/satchain_v5.py', 'run', stage, '--genomes-toml', f'{ROOT}/config/genomes_v102.toml', '--run-root', RUN, '--allow-missing-upstream', '--no-freeze', '--no-receipt-hash'], capture_output=True, text=True)
def log(stage):
    p_ = f'{RUN}/logs/{stage}.all.log'; return open(p_, encoding='utf-8').read() if os.path.exists(p_) else ''
d1 = drive('rec_tokens'); l1 = log('rec_tokens'); d2 = drive('rec_tokens_B'); l2 = log('rec_tokens_B')
text(f'{RUN}/run_inputs/rec_benchmark_acceptance.txt', 'accepted_by: test\ndate: 2026-11-30\nphases: A\nbenchmark: synthetic test\n'); d3 = drive('rec_tokens_B'); l3 = log('rec_tokens_B')
check('NEG- G08 driver: rec_tokens and rec_tokens_B stop at the gate (exit 4); rec03 never started; A accepted does not start B', d1.returncode == 4 and d2.returncode == 4 and d3.returncode == 4 and 'NOT STARTED' in l1 and 'NOT STARTED' in l2 and 'and not B' in l3
      and all(x.count('\n$ ') == 1 and 'rec03_tokens.py' not in x for x in (l1, l2, l3)) and not os.path.exists(f'{RUN}/recurrence/TOKENS.pkl') and not os.path.exists(f'{RUN}/recurrence_phaseB/TOKENS.pkl') and not os.path.exists(f'{RUN}/logs/done/rec_tokens.all.json'),
      f'exit {d1.returncode} {d2.returncode} {d3.returncode}; {(d1.stdout + d1.stderr).strip()[-200:]}')

# ---- G09 zero-length gap rows in the architecture step
try:
    import array_architecture as AA
    T = {k: AA.Track() for k in ('te', 'rte', 'ins', 'nc', 'gap')}
    for a, b in ((1500, 1600), (3000, 3000), (5000, 5000), (5999, 5999), (7000, 7000), (8201, 8201)): T['gap'].add('c1', a, b, None)        # as load_tracks now adds them: a join stays (a, a)
    def it(a, b): d = AA.interruption('c1', a, b, '+', T, {}); return d['has_gap'], d['gap_bp'], d['class']
    g = [it(1400, 1700), it(2900, 3100), it(5000, 5400), it(6400, 7000), it(6000, 6400), it(8000, 8200), it(4000, 4400)]
    src = open(f'{CODE}/array_architecture.py', encoding='utf-8').read(); src2 = open(f'{CODE}/array_architecture_fastagaps.py', encoding='utf-8').read()
    check('POS- / NEG- G09 N interval = its bp; join inside or at either end seen with 0 bp; a join one base outside not seen; no widening left in the two scripts',
          g == [(1, 100, 'assembly_gap'), (1, 0, 'assembly_gap'), (1, 0, 'assembly_gap'), (1, 0, 'assembly_gap'), (0, 0, 'unannotated'), (0, 0, 'unannotated'), (0, 0, 'unannotated')]
          and 'int(f[1]) + 1)' not in src and 'int(f[1]) + 1)' not in src2 and "'--min-locus-bp'" in src, str(g))
except Exception as e:
    check('POS- / NEG- G09 architecture gap rows', False, f'{type(e).__name__}: {e}')

bad = [n for n, o in RES if not o]
print(f'\n{len(RES) - len(bad)} of {len(RES)} checks passed in {time.time() - T0:.1f} s' + (f'; FAILED: {bad}' if bad else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
