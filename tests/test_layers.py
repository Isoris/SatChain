#!/usr/bin/env python3
"""tests/test_layers.py (SatChain v5.0): small synthetic tests of the E way and the rejoin. No genome, no run tree: everything is built in
a temporary folder (removed at the end; --keep leaves it). Runs in well under two minutes.

  T01 tract scan: every rotation and the reverse complement of several motifs, every start phase (also A-C-A-C-A at period 5), window
      borders; the numpy scan of e_seed_tracts.py against the regular-expression scan of gates_layers.py (two implementations)
  T02 strict_primitive against sizerule.primitive (why the tract scan has its own)
  T03 seed merge: overlap merges, abutting or another motif does not; ids from coordinates
  T04 union bp; running union of arch_layers.Acc
  T05 majority / tie label of satlib_labels.py
  T06 module guard of the compound scan: NEG- synthetic monomer arrays give 0 boundaries with the guard and many without; the POS-
      junction array keeps its 5 boundaries
  T07 seed stage on a synthetic genome: tracts in the pads, classes all with a row; gate gseeds PASSES; then FAILS on four damaged copies
      (tract seeds removed, a tract row removed, no 02 table, a stale not-scanned list)
  T08 rejoin on the synthetic tree: rows conserved per layer, motif_tract = exact tracts (bp), absent sources blank; gate grejoin PASSES;
      then FAILS on three damaged copies (row removed, labels overwritten, source changed after the rejoin)
  T09 locus table and architecture join on the synthetic tree: union bp never above the span, counts kept
  T10 checkpoint (code/checkpoint.py): an interrupted-then-resumed run writes the same bytes as an uninterrupted one: rejoin (unit genome),
      seed stage (unit chromosome), compound scan (unit motif); the interruption = units dropped from the checkpoint + a line cut by a crash
  T11 the three E-line measurements (e_measures.py): module-recurrence statistic on planted / scattered copies; the stage on the synthetic
      genome; gate gmeasures PASSES, then FAILS on three damaged copies (element erased, observation erased, periodicity without recurrence)
usage: python -B -P -X utf8 tests/test_layers.py [--keep]"""
import collections, csv, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_layers_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_ROOT'] = TMP; os.environ['SATCHAIN_E_OUT'] = TMP + '/scan_functions'; os.environ.pop('SATCHAIN_E_MODULE_GUARD', None)
import layers_common as LC, sizerule, e_seed_tracts as ES, gates_layers as GL, satlib_labels as SL, arch_layers as AL
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []
RC = str.maketrans('ACGT', 'TGCA')


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def run(args, expect=0):
    p = subprocess.run(PY + args, capture_output=True, text=True, encoding='utf-8', env=dict(os.environ))
    return p.returncode, p.stdout + p.stderr


def wr(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write('\t'.join(cols) + '\n')
        for r in rows: fh.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


# ------------------------------------------------------------------------------------------------ T01 tract scan
rng = random.Random(11); bad = []; n = 0
def noise(k, avoid=''):
    """random sequence without any tract (so the planted tract is the only one)"""
    while True:
        s = ''.join(rng.choice('ACGT') for _ in range(k))
        if not ES.exact_tracts(s, 6) and (not avoid or (s[0] != avoid[0] and s[-1] != avoid[-1])): return s
for motif in ('A', 'AC', 'AG', 'AT', 'AAT', 'ACG', 'ACTC', 'AAAC', 'AACAC', 'AAGTC', 'AACCCT', 'AAACAC'):
    p = len(motif); units = [motif[i:] + motif[:i] for i in range(p)]; units += [u.translate(RC)[::-1] for u in units]
    for u in sorted(set(units)):
        for extra in range(0, p):                                   # every end phase
            body = u * 6 + u[:extra]
            if len(body) < max(12, 4 * p): continue
            left = noise(40); right = noise(40)
            while left[-1] == body[p - 1]: left = noise(40)         # the run must not grow into the flank
            while right[0] == body[len(body) - p]: right = noise(40)
            s = left + body + right; want = (40, 40 + len(body), sizerule.canonical(motif)); n += 1
            a = {(x, y, m) for x, y, m, sd in ES.exact_tracts(s, 6)}; b = GL.regex_tracts(s, 6)
            if want not in a or want not in b or a != b: bad.append((u, extra, want, sorted(a), sorted(b)))
check('T01a tract scan: every rotation, strand and end phase of 12 motifs, found by both implementations at the planted coordinates', not bad, f'{n} planted tracts; wrong: {len(bad)} {bad[:1]}')
s = 'ACACA' * 6 + noise(30)
check('T01b a period-5 tract that starts A-C-A-C-A is kept (review finding 5)', (0, 30, 'AACAC') in {(x, y, m) for x, y, m, _ in ES.exact_tracts(s, 6)} and (0, 30, 'AACAC') in GL.regex_tracts(s, 6))
s = 'AC' * 10 + noise(50) + 'AGG' * 7
a = {(x, y, m) for x, y, m, _ in ES.exact_tracts(s, 6)}
check('T01c tracts at the first and at the last base of a window are found', (0, 20, 'AC') in a and (70, 91, 'AGG') in a and a == GL.regex_tracts(s, 6), str(sorted(a)))
check('T01d a run of N is not a tract; a tract is cut at N', not ES.exact_tracts('N' * 40, 6) and {(x, y) for x, y, m, _ in ES.exact_tracts('AC' * 8 + 'N' + 'AC' * 8, 6)} == {(0, 16), (17, 33)})
r2 = random.Random(5); diff = 0
for _ in range(300):
    s = ''.join(r2.choice('ACGT') for _ in range(400))
    for _k in range(3):
        m = ''.join(r2.choice('ACGT') for _ in range(r2.randint(1, 6))); x = r2.randint(0, 340); t = (m * 30)[:r2.randint(12, 50)]; s = s[:x] + t + s[x + len(t):]
    diff += {(x, y, m) for x, y, m, _ in ES.exact_tracts(s[:400], 6)} != GL.regex_tracts(s[:400], 6)
check('T01e 300 random sequences with planted repeats: the two implementations give the same tract sets', diff == 0, f'different: {diff}')
j = ES.join_near([(0, 20, 'AC', '+'), (22, 40, 'AC', '-'), (60, 80, 'AC', '+'), (5, 30, 'AG', '+')])
check('T01f near-exact joining: same motif within the point-change limit only', sorted((x[0], x[1], x[2], x[4]) for x in j) == [(0, 40, 'AC', 2), (5, 30, 'AG', 1), (60, 80, 'AC', 1)], str(j))
# ------------------------------------------------------------------------------------------------ T02
check('T02 strict_primitive keeps ACACA, reduces ACAC; sizerule.primitive (consensus rule) reduces both', LC.strict_primitive('ACACA') == 'ACACA' and LC.strict_primitive('ACAC') == 'AC' and sizerule.primitive('ACACA') == 'AC')
# ------------------------------------------------------------------------------------------------ T03 seed merge
I = lambda c, s, e, m, src: dict(chrom=c, start0=s, end=e, motif=m, seed_source=src, source_row='x')
inp = [I('c1', 0, 100, 'AC', 'a'), I('c1', 99, 150, 'AC', 'b'), I('c1', 150, 200, 'AC', 'a'), I('c1', 50, 60, 'AG', 'a'), I('c2', 0, 100, 'AC', 'a')]
gs = ES.merge_seeds('Tst', inp)
check('T03 seed merge: 1-bp overlap merges, abutting and another motif or chromosome do not; ids are the coordinates',
      sorted((g['chrom'], g['start0'], g['end'], g['motif'], len(g['rows'])) for g in gs) == [('c1', 0, 150, 'AC', 2), ('c1', 50, 60, 'AG', 1), ('c1', 150, 200, 'AC', 1), ('c2', 0, 100, 'AC', 1)]
      and all(g['seed_id'] == f"Tst_S_{g['chrom']}_{g['start0']}_{g['end']}_{g['motif']}" for g in gs) and all(r.get('seed_id') for r in inp))
# ------------------------------------------------------------------------------------------------ T04 union bp
A = AL.Acc(10, 100)
for x, y in ((0, 20), (15, 30), (15, 25), (50, 60), (95, 200)): A.cover('k', x, y)
check('T04 union bp: overlapping intervals counted once; running union clipped to the row', LC.union_bp([(0, 10), (5, 20), (30, 40), (30, 35)]) == 30 and A.bp('k') == 35 and A.bp('other') == 0)
# ------------------------------------------------------------------------------------------------ T05 majority / tie
C = collections.Counter
check('T05 majority label: uniform, mixed (majority by copies), tie stated, no class',
      SL.majority(C(a=5), 'none')[:2] == ('a', 'uniform') and SL.majority(C(a=5, b=3), 'none') == ('a', 'mixed', 0.625) and SL.majority(C(a=4, b=4), 'none')[:2] == ('tie:a|b', 'tie') and SL.majority(C(), 'none')[0] == 'none')
# ------------------------------------------------------------------------------------------------ T06 module guard
sav = sys.argv; sys.argv = [sys.argv[0], 'functions']
import e_compound_scan as S
sys.argv = sav
def boundaries(seq, motif):
    p = len(motif); rots = {motif[i:] + motif[:i] for i in range(p)}; rc_ = S.sq.rc(motif); rr = {rc_[i:] + rc_[:i] for i in range(p)}
    tr, cand, jx, bl = S.run_breaks(seq, p, rots, rr, max(12, 4 * p)); return sum(len(b[1]) for b in bl), len(jx)
on = off = rec = 0; r6 = random.Random(3)
arrays = [(m, S.synthetic_monomer_array(m, body, r6)) for m in ('A', 'AC', 'AAT', 'ACTC', 'AACCCT') for body in (60, 100, 160, 195)]
for m, sx in arrays: b, j = boundaries(sx, m); on += b; rec += j
g0 = S.MODULE_GUARD_MIN_TRACT_TO_BREAK; S.MODULE_GUARD_MIN_TRACT_TO_BREAK = None
for m, sx in arrays: off += boundaries(sx, m)[0]
S.MODULE_GUARD_MIN_TRACT_TO_BREAK = g0; S.rng.seed(5); J = S.rand_seq(50); pos = boundaries(S.synthetic_array('AC', [S.mutate(J, 0.02) for _ in range(5)]), 'AC')[0]
neg = boundaries(S.synthetic_array('AC', [S.rand_seq(50) for _ in range(5)]), 'AC')[0]
check('T06 module guard: NEG- synthetic monomer arrays (5 motifs x 4 body lengths, 40 copies) give 0 module boundaries with the guard, hundreds without; POS- junction array keeps 5; NEG- unrelated junctions 0',
      on == 0 and off > 500 and rec == off and pos == 5 and neg == 0, f'with guard {on}, guard off {off}, recurring breaks {rec}, POS- {pos}, NEG- unrelated {neg}')

# ------------------------------------------------------------------------------------------------ synthetic genome for T07-T09
R = random.Random(20261126)
def rseq(k):
    while True:
        s = ''.join(R.choice('ACGT') for _ in range(k))
        if not ES.exact_tracts(s, 6): return s
mono = rseq(88) + 'A' * 14 + rseq(78)                                   # a 180-bp monomer that holds one (A)14
E = 'GCACAGCTTACACAG'
chr1 = rseq(600) + 'AC' * 20 + rseq(380) + mono * 12 + rseq(500) + ('AC' * 9 + E) * 8 + 'AC' * 9 + rseq(700) + 'AAGTC' * 6 + rseq(300)
chr2 = rseq(900) + 'AG' * 15 + rseq(150) + 'ACACA' * 7 + rseq(900)
fa = TMP + '/genome/Tst.fa'; os.makedirs(TMP + '/genome')
with open(fa, 'w', encoding='utf-8', newline='\n') as fh, open(fa + '.fai', 'w', encoding='utf-8', newline='\n') as fi:
    off = 0
    for name, s in (('c1', chr1), ('c2', chr2)):
        h = f'>{name}\n'; fh.write(h); off += len(h); fi.write(f'{name}\t{len(s)}\t{off}\t60\t61\n')
        for i in range(0, len(s), 60): fh.write(s[i:i + 60] + '\n')
        off += len(s) + (len(s) + 59) // 60
p_mono = 600 + 40 + 380; p_cmp = p_mono + 180 * 12 + 500; cmp_len = (18 + len(E)) * 8 + 18; p_5 = p_cmp + cmp_len + 700
S03 = TMP + '/s03_pristine/Tst/existing'
# array A1 starts 100 bp AFTER the (AC)20 tract: that tract lies in the pad; A2 = the compound; A3 on c2 holds (AG)15 and (ACACA)7
arrs = [dict(array_id='Tst_A1', chrom='c1', start_0based=p_mono - 280, end=p_mono + 180 * 12), dict(array_id='Tst_A2', chrom='c1', start_0based=p_cmp, end=p_cmp + cmp_len),
        dict(array_id='Tst_A3', chrom='c2', start_0based=850, end=1150), dict(array_id='Tst_A4', chrom='c1', start_0based=p_5 - 50, end=p_5 + 80)]
wr(S03 + '/02_satellite_arrays.tsv', ['array_id', 'chrom', 'start_0based', 'end'], arrs)
cons = [dict(array_id='Tst_A1', monomer_class='C01', consensus_sequence=mono), dict(array_id='Tst_A2', monomer_class='C01', consensus_sequence='AC' * 9 + E), dict(array_id='Tst_A3', monomer_class='C01', consensus_sequence='AG' * 6),
        dict(array_id='Tst_A3', monomer_class='C02', consensus_sequence=rseq(40)), dict(array_id='Tst_A4', monomer_class='C01', consensus_sequence='AAGTCAAGTC')]
wr(S03 + '/03_array_consensus.tsv', ['array_id', 'monomer_class', 'consensus_sequence'], cons)
FK = TMP + '/fork/Tst'
ECOLS = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'segment_id', 'unit_bp', 'primitive_period_bp', 'primitive_motif', 'size_bin_legacy_v49', 'size_bin_design', 'evidence_label', 'label_reason', 'consensus_motif_1to6']
seg = [dict(array_id='Tst_A1', monomer_class='C01', chrom='c1', start0=p_mono, end=p_mono + 2160, unit_bp=180, primitive_period_bp=180, primitive_motif='', evidence_label='monomer_satellite', sb='satellite'),
       dict(array_id='Tst_A2', monomer_class='C01', chrom='c1', start0=p_cmp, end=p_cmp + cmp_len, unit_bp=33, primitive_period_bp=33, primitive_motif='AC', evidence_label='compound_module', sb='mini'),
       dict(array_id='Tst_A3', monomer_class='C01', chrom='c2', start0=900, end=930, unit_bp=12, primitive_period_bp=2, primitive_motif='AG', evidence_label='motif_tract', sb='micro'),
       dict(array_id='Tst_A3', monomer_class='C02', chrom='c2', start0=1000, end=1120, unit_bp=40, primitive_period_bp=40, primitive_motif='', evidence_label='unresolved', sb='mini'),
       dict(array_id='Tst_A4', monomer_class='C01', chrom='c1', start0=p_5, end=p_5 + 30, unit_bp=10, primitive_period_bp=5, primitive_motif='AAGTC', evidence_label='unresolved', sb='micro')]
for i, r in enumerate(seg, 1): r.update(genome='Tst', set='existing', segment_id=f'Tst_EVS{i:07d}', size_bin_legacy_v49=r['sb'], size_bin_design=r['sb'], label_reason='synthetic', consensus_motif_1to6='')
wr(FK + '/evidence_segments.tsv', ECOLS, seg); wr(FK + '/evidence_classes.tsv', ECOLS, seg)
seedcmd = [CODE + '/e_seed_tracts.py', '--genome', 'Tst', '--set', f'existing={S03}', '--fork', FK, '--fasta', fa]
rc, out = run(seedcmd)
tr = rd(FK + '/e_tracts.tsv') if rc == 0 else []; sd = rd(FK + '/e_seeds.tsv') if rc == 0 else []; cl = rd(FK + '/e_seed_classes.tsv') if rc == 0 else []
tk = {(r['chrom'], int(r['start0']), int(r['end']), r['motif'], r['context']) for r in tr}
check('T07a seed stage runs; the (AC)20 tract in the pad of an array, the (ACACA)7 tract, one (A)14 per monomer and the 9 (AC)9 tracts of the compound are exact tracts',
      rc == 0 and any(x[0] == 'c1' and x[1] <= 600 and 640 <= x[2] <= 644 and x[1] >= 596 and x[3:] == ('AC', 'pad_outside_array') for x in tk)      # a random flank base can lengthen the run by a few bp
      and any(x[0] == 'c2' and x[1] <= 1080 and x[2] >= 1115 and x[2] - x[1] <= 43 and x[3] == 'AACAC' for x in tk) and sum(1 for x in tk if x[3] == 'A') == 12 and sum(1 for x in tk if x[3] == 'AC' and x[1] >= p_cmp) == 9,
      out[-300:] if rc else f'{len(tr)} tracts, {len(sd)} seeds: {sorted(x for x in tk if x[3] != "A")}')
srcs = {(r['array_id'], r['monomer_class']): (r['seeded'], r['seed_sources'], r['reason_not_seeded']) for r in cl}
check('T07b every class has a row: motif_tract segment, short-period class with another label (finding 11), compound unit, monomer with a tract part; the class without a tract is NOT seeded and says why',
      srcs.get(('Tst_A3', 'C01'), ('',))[1] == 'motif_tract_segment' and srcs.get(('Tst_A4', 'C01'), ('', ''))[1] == 'short_period_class' and 'compound_unit' in srcs.get(('Tst_A2', 'C01'), ('', ''))[1]
      and srcs.get(('Tst_A1', 'C01'), ('', ''))[1] == 'compound_unit' and srcs.get(('Tst_A3', 'C02'), ('', '', ''))[0] == 'no' and bool(srcs.get(('Tst_A3', 'C02'), ('', '', ''))[2]), str(srcs))
big = max(sd, key=lambda r: int(r['span_bp'])) if sd else {}
check('T07c a seed is a region, not bp of motif: the monomer-array seed spans the array, its exact tract bp is 12 x 14', bool(big) and big['motif'] == 'A' and int(big['span_bp']) >= 2160 and int(big['exact_tract_bp']) == 168,
      f"span {big.get('span_bp')} exact {big.get('exact_tract_bp')}")
gate = lambda extra, tree=TMP: run([CODE + '/gates_layers.py', 'gseeds', '--tree', tree, '--genome', 'Tst', '--fasta', fa, '--sets-root', TMP + '/s03_pristine'] + extra)
rc, out = gate([]); check('T07d gate gseeds PASSES on the synthetic tree', rc == 0 and 'gate gseeds: PASS' in out, '\n'.join(l for l in out.split('\n') if l.startswith('FAIL'))[:400])
def damaged(name, fn):
    d = f'{TMP}/NEG-{name}/fork/Tst'; shutil.copytree(FK, d); fn(d); return f'{TMP}/NEG-{name}'
def drop(path, keep):
    L = open(path, encoding='utf-8').read().split('\n'); open(path, 'w', encoding='utf-8', newline='\n').write('\n'.join(l for l in L if l.startswith('#') or keep(l)))
d = damaged('seeds_removed', lambda d: (drop(d + '/e_seeds.tsv', lambda l: '\ttract_in_array\t' not in l), drop(d + '/e_seed_inputs.tsv', lambda l: '\ttract_in_array\t' not in l)))
rc, out = gate(['--fork-root', d + '/fork']); check('T07e NEG- seeds found only by the direct scan removed (seed and input rows): gseeds FAILS on the full tract table', rc == 1 and 'FAIL  gseeds_tracts_in_seeds_Tst' in out)
d = damaged('tract_removed', lambda d: drop(d + '/e_tracts.tsv', lambda l: '\tAACAC\t' not in l))
rc, out = gate(['--fork-root', d + '/fork']); check('T07f NEG- one tract row removed from e_tracts.tsv: gseeds FAILS on the independent re-scan', rc == 1 and 'FAIL  gseeds_rescan_Tst' in out)
rc, out = run([CODE + '/gates_layers.py', 'gseeds', '--tree', TMP, '--genome', 'Tst', '--fasta', fa, '--sets-root', TMP + '/nowhere'])
check('T07g NEG- no 02 table under the sets root: gseeds FAILS (no check is not a pass)', rc == 1 and 'FAIL  gseeds_rescan_Tst' in out)
CPD = TMP + '/epath/compounds'; first = sd[0] if sd else {}
wr(CPD + '/Tst_regions.tsv', ['genome', 'motif', 'region', 'chrom', 'start0', 'end'], [dict(genome='Tst', motif=r['motif'], region=i, chrom=r['chrom'], start0=r['start0'], end=r['end']) for i, r in enumerate(sd[1:])])
NS = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'seed_id', 'motif', 'period_bp', 'bp', 'seed_source', 'reason']
wr(CPD + '/Tst_seeds_not_scanned.tsv', NS, [dict(first, bp=1, reason='outside the test restriction')])
rc1, out1 = gate([])
wr(CPD + '/Tst_seeds_not_scanned.tsv', NS, [dict(first, start0=int(first.get('start0', 0)) + 7, bp=1, reason='outside the test restriction')])
rc2, out2 = gate([])
check('T07h scan accounting: a seed listed as not scanned by id AND coordinates passes; the same id with other coordinates (stale list) FAILS', rc1 == 0 and rc2 == 1 and 'FAIL  gseeds_scan_Tst' in out2,
      '\n'.join(l for l in (out1 + out2).split('\n') if l.startswith('FAIL'))[:300])
shutil.rmtree(CPD)

# ------------------------------------------------------------------------------------------------ T08 rejoin
CAT = TMP + '/run/cat59'
wr(CAT + '/59_catalogue_Tst.tsv', ['run_id', 'chrom', 'start0', 'end', 'source', 'array_id', 'unit_bp', 'dominant_class', 'family', 'element_class', 'tier', 'n_conf'],
   [dict(run_id='Tst_E1', chrom='c1', start0=p_mono, end=p_mono + 2160, source='existing', array_id='Tst_A1', unit_bp=180, dominant_class='C01', family='TstSat01', element_class='satellite', tier='major', n_conf=12),
    dict(run_id='Tst_E2', chrom='c1', start0=p_cmp, end=p_cmp + cmp_len, source='existing', array_id='Tst_A2', unit_bp=33, dominant_class='C01', family='TstSatLowC_AC', element_class='satellite', tier='minor', n_conf=8)])
for lib, f in (('satlib_labels', 'satDNA_library.tsv'), ('epath/library', 'E_library.tsv')):
    wr(f'{TMP}/{lib}/{f}', ['library_id', 'entry_type', 'genome', 'scan_name'], [])
    wr(f'{TMP}/{lib}/MANIFEST.tsv', LC.MANIFEST_COLS, [dict(file=f, rows=0, md5=LC.md5(f'{TMP}/{lib}/{f}'), source_stage='test', library=lib, version='test')])
rjcmd = [CODE + '/rejoin_layers.py', '--genomes', 'Tst', '--run', TMP, '--defs', TMP + '/nodefs']
rc, out = run(rjcmd); F = rd(TMP + '/rejoin/feature_layers_Tst.tsv') if rc == 0 else []; SRCT = rd(TMP + '/rejoin/sources.tsv') if rc == 0 else []
n = collections.Counter(r['layer'] for r in F); mt = [r for r in F if r['layer'] == 'motif_tract']
check('T08a rejoin: rows conserved (2 runs, 5 class segments, every exact tract); layer motif_tract = the exact tracts, its bp = tract bp, never the seed span',
      rc == 0 and n['monomer_run'] == 2 and n['class_segment'] == 5 and n['motif_tract'] == len(tr) and sum(int(r['bp']) for r in mt) == sum(int(r['bp']) for r in tr) and sum(int(r['bp']) for r in mt if r['motif'] == 'A') == 168,
      out[-300:] if rc else str(dict(n)))
ab = [r for r in SRCT if r['state'] == 'absent' and r['layer']]
check('T08b absent sources (no compound scan, no 59e table, no gap BED) are rows with BLANK counts, never zero', len(ab) >= 4 and all(r['rows_written'] == '' and r['rows_in_file'] == '' for r in ab), str([(r['source'], r['rows_written']) for r in ab])[:200])
iv = rd(TMP + '/rejoin/interval_labels_Tst.tsv') if rc == 0 else []
by = collections.defaultdict(list)
for r in F: by[r['chrom']].append((int(r['start0']), int(r['end'])))
check('T08c interval table: bp = union of the features; the compound interval carries run + class segment + tract together',
      sum(int(r['bp']) for r in iv) == sum(LC.union_bp(v) for v in by.values()) and any(r['layers'] == 'monomer_run;class_segment;motif_tract' and 'compound_module' in r['evidence_labels'] for r in iv))
cs_ = [r for r in F if r['layer'] == 'class_segment']; cm_ = [r for r in cs_ if r['evidence_label'] == 'compound_module']
check('T08h promoted view carried by the rejoin (round F1c): the observed label of every class segment is unchanged; a compound_module segment without a promoted label in satlib_labels (stage not run here) carries '
      'evidence_label_promoted = not_promoted (...), every other segment its own label; the interval table has the column evidence_labels_promoted and never shows compound_module there',
      rc == 0 and cm_ and all(r['evidence_label_promoted'].startswith('not_promoted (compound_module') for r in cm_) and all(r['evidence_label_promoted'] == r['evidence_label'] for r in cs_ if r['evidence_label'] != 'compound_module')
      and all('promotion_state' in r for r in F) and iv and all('compound_module' not in [x for x in r['evidence_labels_promoted'].split(';')] for r in iv) and any('not_promoted' in r['evidence_labels_promoted'] for r in iv),
      str(collections.Counter((r['evidence_label'], r['evidence_label_promoted'][:40]) for r in cs_))[:300])
gj = lambda rj=TMP + '/rejoin': run([CODE + '/gates_layers.py', 'grejoin', '--tree', TMP, '--genome', 'Tst', '--rejoin', rj])
rc, out = gj(); check('T08d gate grejoin PASSES on the synthetic tree', rc == 0 and 'gate grejoin: PASS' in out, '\n'.join(l for l in out.split('\n') if l.startswith('FAIL'))[:400])
def rj_copy(name): d = f'{TMP}/NEG-{name}'; shutil.copytree(TMP + '/rejoin', d); return d
d = rj_copy('row_removed'); L = open(d + '/feature_layers_Tst.tsv', encoding='utf-8').read().split('\n'); k = next(i for i, l in enumerate(L) if '\tmotif_tract\t' in l)
open(d + '/feature_layers_Tst.tsv', 'w', encoding='utf-8', newline='\n').write('\n'.join(L[:k] + L[k + 1:]))
rc, out = gj(d); check('T08e NEG- one feature row removed: grejoin FAILS on the row count', rc == 1 and 'FAIL  grejoin_motif_tract_Tst' in out)
d = rj_copy('labels_overwritten'); rows = rd(d + '/feature_layers_Tst.tsv'); head = [l for l in open(d + '/feature_layers_Tst.tsv', encoding='utf-8') if l.startswith('#')]
for r in rows:
    if r['layer'] == 'class_segment': r['evidence_label'] = 'monomer_satellite'
wr(d + '/feature_layers_Tst.tsv', list(rows[0]), rows, [h[2:].rstrip('\n') for h in head])
rc, out = gj(d); check('T08f NEG- evidence labels of the class segments overwritten, row counts kept: grejoin FAILS on the field spot check', rc == 1 and 'FAIL  grejoin_fields_Tst' in out)
d = rj_copy('source_changed'); shutil.copy2(FK + '/e_tracts.tsv', TMP + '/e_tracts.keep')
L = open(FK + '/e_tracts.tsv', encoding='utf-8').read(); open(FK + '/e_tracts.tsv', 'w', encoding='utf-8', newline='\n').write(L.replace('\tAC\t', '\tAG\t', 1))
rc, out = gj(); shutil.copy2(TMP + '/e_tracts.keep', FK + '/e_tracts.tsv')
check('T08g NEG- a source file changed after the rejoin, same number of rows: grejoin FAILS on the source md5', rc == 1 and 'FAIL  grejoin_sources_md5' in out)
# ------------------------------------------------------------------------------------------------ T09 locus table, architecture join
rc, out = run([CODE + '/locus_table.py', '--run', TMP, '--out', TMP + '/merge', '--genomes', 'Tst', '--gap', '300'])
L = rd(TMP + '/merge/locus_table.tsv') if rc == 0 else []; O = rd(TMP + '/merge/locus_objects.tsv') if rc == 0 else []
okb = all(int(r[c]) <= int(r['span_bp']) for r in L for c in r if c.endswith('_union_bp') and r[c].isdigit()) and all(int(x.rsplit(':', 1)[1]) <= int(r['span_bp']) for r in L for c in r if '_union_bp' in c for x in r[c].split(';') if ':' in x)
m1 = next((r for r in L if 'Tst_A1' in r['old_array_ids']), {})
check('T09a locus table: every object kept; union bp never above the span; the monomer locus has 12 tract rows and 168 bp of (A)n; absent layers blank',
      rc == 0 and len(O) == len(F) and okb and m1.get('n_motif_tract') == '12' and m1.get('motif_tract_union_bp') == '168' and m1.get('motifs_union_bp') == 'A:168' and m1.get('n_E_element') == ''
      and m1.get('composition') == 'monomer way + motif tracts', out[-300:] if rc else str({k: m1.get(k) for k in ('n_motif_tract', 'motif_tract_union_bp', 'motifs_union_bp', 'n_E_element', 'composition')}))
wr(TMP + '/arch/loci.tsv', ['genome', 'locus_id', 'chrom', 'start0', 'end', 'span_bp', 'arch_class'], [dict(genome='Tst', locus_id='Tst_A1', chrom='c1', start0=p_mono, end=p_mono + 2160, span_bp=2160, arch_class='C')])
rc, out = run([CODE + '/arch_layers.py', '--arch', TMP + '/arch', '--rejoin', TMP + '/rejoin', '--genomes', 'Tst'])
al = rd(TMP + '/rejoin/architecture/loci_layers.tsv')[0] if rc == 0 else {}
check('T09b architecture join: arch_class copied; tract bp = 168 (not the 2,160-bp seed); labels as union bp; absent layer blank',
      rc == 0 and al.get('arch_class') == 'C' and al.get('motif_tract_union_bp') == '168' and al.get('evidence_labels_union_bp') == 'monomer_satellite:2160' and al.get('n_E_element') == '' and al.get('two_or_more_layers_union_bp') == '2160',
      out[-300:] if rc else str({k: al.get(k) for k in ('motif_tract_union_bp', 'evidence_labels_union_bp', 'n_E_element', 'two_or_more_layers_union_bp')}))

# ------------------------------------------------------------------------------------------------ T10 checkpoint: interrupted + resumed = uninterrupted
# An interruption leaves the checkpoint as a prefix of its units, maybe with a line cut in the middle, and no .complete file. The test makes
# that state from a finished run (units dropped, a cut line appended), reruns, and compares the md5 of every table with the uninterrupted run.
import hashlib
def md5f(p): return hashlib.md5(open(p, 'rb').read()).hexdigest() if os.path.exists(p) else 'absent'
def interrupt(ck, keep):
    L = open(ck, encoding='utf-8').read().split('\n'); L = [l for l in L if l]
    open(ck, 'w', encoding='utf-8', newline='\n').write('\n'.join(L[:keep]) + '\n["cut-by-a-crash", [{"x": 1')
    c = ck[:-len('.jsonl')] + '.complete'
    if os.path.exists(c): os.remove(c)
    return len(L)
# T10c rejoin (unit = genome; run first: T10a rewrites e_tracts.tsv, a source of the rejoin): a rerun takes the genome from the checkpoint
# and writes the same bytes; a table changed on disk makes the genome run again (same bytes)
RJT = ['feature_layers_Tst.tsv', 'interval_labels_Tst.tsv', 'sources.tsv', 'library_manifest.tsv']
r0 = {f: md5f(f'{TMP}/rejoin/{f}') for f in RJT}; rc, out = run(rjcmd); r1 = {f: md5f(f'{TMP}/rejoin/{f}') for f in RJT}
open(f'{TMP}/rejoin/interval_labels_Tst.tsv', 'a', encoding='utf-8').write('# changed\n'); rc2, out2 = run(rjcmd); r2 = {f: md5f(f'{TMP}/rejoin/{f}') for f in RJT}
check('T10c checkpoint, rejoin: a rerun takes the genome from the checkpoint (same bytes); a table changed on disk makes the genome run again (same bytes)',
      rc == 0 and rc2 == 0 and 'Tst: taken from the checkpoint' in out and 'checkpoint entry not used' in out2 and r0 == r1 == r2, (out + out2)[-300:])
# T10a seed stage (unit = chromosome of the direct scan)
SEEDT = ['e_tracts.tsv', 'e_seeds.tsv', 'e_seed_inputs.tsv', 'e_seed_classes.tsv', 'e_seeds_summary.tsv']
m0 = {f: md5f(f'{FK}/{f}') for f in SEEDT}; nu = interrupt(f'{FK}/_checkpoint/e_seed_scan.jsonl', 1); rc, out = run(seedcmd)
check('T10a checkpoint, seed stage: 1 of 2 chromosome units kept + a cut line; the resumed run writes the same bytes (md5 of 5 tables)',
      rc == 0 and nu == 2 and 'resuming: 1 units already saved, 1 incomplete line(s) ignored' in out and m0 == {f: md5f(f'{FK}/{f}') for f in SEEDT}, out[-300:] if rc else f'{nu} units; md5 equal {m0 == {f: md5f(f"{FK}/{f}") for f in SEEDT}}')
# T10b compound scan (unit = motif; one random stream per motif), on the synthetic genome
# the scan draws NEG- random genome windows from chromosomes > 50 kb only: the scan genome = the synthetic one + a 60-kb random chromosome c3
fa3 = TMP + '/genome/Tst_scan.fa'
with open(fa3, 'w', encoding='utf-8', newline='\n') as fh, open(fa3 + '.fai', 'w', encoding='utf-8', newline='\n') as fi:
    off = 0
    for name, s in (('c1', chr1), ('c2', chr2), ('c3', ''.join(R.choice('ACGT') for _ in range(60000)))):
        h = f'>{name}\n'; fh.write(h); off += len(h); fi.write(f'{name}\t{len(s)}\t{off}\t60\t61\n')
        for i in range(0, len(s), 60): fh.write(s[i:i + 60] + '\n')
        off += len(s) + (len(s) + 59) // 60
CFG = TMP + '/config_Tst.toml'; open(CFG, 'w', encoding='utf-8', newline='\n').write(f'[genome.Tst]\nuse = true\nfasta = "{fa3}"\n')
SO = TMP + '/scan_ck'; SCANT = ['regions', 'interruptions', 'elements', 'element_copies', 'compounds', 'tests', 'controls', 'module_boundaries', 'element_members', 'cluster_members', 'long_breaks_rejected', 'seeds_not_scanned']
env0 = dict(os.environ); os.environ.update(SATCHAIN_CONFIG=CFG, SATCHAIN_E_OUT=SO, SATCHAIN_E_SEEDS=FK + '/e_seeds.tsv', SATCHAIN_E_MOTIF_MAX_BP='6', PYTHONHASHSEED='0')
rc1, out1 = run([CODE + '/e_compound_scan.py', 'Tst']); m1 = {t: md5f(f'{SO}/Tst_{t}.tsv') for t in SCANT}
nu = interrupt(f'{SO}/_checkpoint/scan_Tst.jsonl', 2) if rc1 == 0 else 0
rc2, out2 = run([CODE + '/e_compound_scan.py', 'Tst']); m2 = {t: md5f(f'{SO}/Tst_{t}.tsv') for t in SCANT}
os.environ.clear(); os.environ.update(env0)
check('T10b checkpoint, compound scan: 2 motif units kept + a cut line; the resumed run writes the same bytes (md5 of 12 tables)',
      rc1 == 0 and rc2 == 0 and nu >= 3 and 'taken from the checkpoint' in out2 and m1 == m2 and 'absent' not in m1.values(), (out1 + out2)[-400:] if rc1 or rc2 else f'{nu} motif units; differ: {[t for t in SCANT if m1[t] != m2[t]]}')

# ------------------------------------------------------------------------------------------------ T11 the three E-line measurements (e_measures.py, gate gmeasures)
import numpy as np, e_measures as EMS
r11 = np.random.default_rng(7); E_LEN = 15
def planted(n, jit, rr):
    x = [0]
    for _ in range(n - 1): x.append(x[-1] + E_LEN + 2 * (16 + int(rr.integers(-jit, jit + 1))))
    return x
pj = [EMS.modrec_test(planted(20, 2, r11), [E_LEN] * 20, r11)['P_D'] for _ in range(5)]
sc = []
for _ in range(40):                                                      # NEG- E copies scattered at random (gaps >= 12 bp) in a 1.5-kb tract
    g = 12 + r11.dirichlet(np.ones(19)) * (1500 - 12 * 19); x = np.concatenate([[0], np.cumsum(g + E_LEN)]).astype(int)
    sc.append(EMS.modrec_test(list(x), [E_LEN] * 20, r11)['P_D'])
check('T11a module-recurrence statistic: a planted (AC)n-E module with tract jitter +-2 units passes P_D <= 0.01 (5 of 5); E copies scattered at random pass in <= 2 of 40',
      all(p <= EMS.P_CUT for p in pj) and sum(p <= EMS.P_CUT for p in sc) <= 2, f'POS- P {pj}; NEG- passes {sum(p <= EMS.P_CUT for p in sc)} of 40')
os.environ.update(SATCHAIN_CONFIG=CFG, PYTHONHASHSEED='0')
EL11 = TMP + '/elib_meas'
rc, out = run([CODE + '/e_library.py', '--genomes', 'Tst', '--compounds', SO, '--fork-root', TMP + '/fork', '--out', EL11, '--version', 'test'])
rc2, out2 = run([CODE + '/e_measures.py', '--genomes', 'Tst', '--compounds', SO, '--elib', EL11, '--reps', '2', '--grid-reps', '4', '--grid-quick', '--axes-reps', '0']) if rc == 0 else (1, out)
os.environ.clear(); os.environ.update(env0)
FM = rd(EL11 + '/E_measures_family.tsv') if rc2 == 0 else []; BM = rd(EL11 + '/E_measures_block.tsv') if rc2 == 0 else []
big = max(BM, key=lambda r: int(r['copies_in_block'])) if BM else {}
check('T11b e_measures on the synthetic genome: one family row per element; the planted 8-copy compound unit is tested for module recurrence (fixed tract: SUPPORTED); periodicity only where recurrence is supported',
      rc2 == 0 and len(FM) == len(rd(SO + '/Tst_elements.tsv')) and big.get('module_recurrence_status', '').startswith('SUPPORTED') and int(big.get('copies_in_block', 0)) >= 8
      and all(r['module_periodicity_status'] == 'NOT_TESTED' for r in BM if not r['module_recurrence_status'].startswith('SUPPORTED')), (out + out2)[-400:] if rc2 else str({k: big.get(k) for k in ('element', 'copies_in_block', 'module_recurrence_status', 'module_periodicity_status')}))
gm = lambda el: run([CODE + '/gates_layers.py', 'gmeasures', '--tree', TMP, '--genome', 'Tst', '--compounds', SO, '--elib', el, '--rejoin', TMP + '/no_rejoin'])
rc, out = gm(EL11); check('T11c gate gmeasures PASSES on the synthetic tree', rc == 0 and 'gate gmeasures: PASS' in out, '\n'.join(l for l in out.split('\n') if l.startswith('FAIL'))[:400])
rcp, outp = run([CODE + '/gates_layers.py', 'gpromote', '--tree', TMP, '--genome', 'Tst', '--compounds', SO, '--elib', EL11, '--fork-root', TMP + '/fork', '--labels', TMP + '/no_labels'])
PRO11 = rd(EL11 + '/E_promoted.tsv') if os.path.exists(EL11 + '/E_promoted.tsv') else None; LIB11 = rd(EL11 + '/E_library.tsv') if rc2 == 0 else []
check('T11g promotion (2026-11-29): e_measures writes E_promoted.tsv and promotion_state in E_library.tsv; every promoted row is SUPPORTED with a VALIDATED method; gate gpromote PASSES on the stage output (its own recomputation of the '
      'controls agrees with the stage)', rcp == 0 and 'gate gpromote: PASS' in outp and PRO11 is not None and all(r['evidence_status'] == 'SUPPORTED' and r['method_validation'] == 'VALIDATED' for r in PRO11)
      and bool(LIB11) and all(r.get('promotion_state') in ('PROMOTED', 'NOT_PROMOTED', 'OBSERVATION_ONLY') for r in LIB11),
      '\n'.join(l for l in outp.split('\n') if l.startswith('FAIL'))[:400] + f' | promoted rows {None if PRO11 is None else len(PRO11)}; library states {dict(collections.Counter(r.get("promotion_state") for r in LIB11))}')
def damaged11(name, table, fn):
    d = f'{TMP}/NEG-{name}'; shutil.copytree(EL11, d); rows = rd(f'{d}/{table}'); cols = list(rows[0]); rows = fn(rows); wr(f'{d}/{table}', cols, rows); return d
d = damaged11('family_removed', 'E_measures_family.tsv', lambda R_: R_[1:])
rc, out = gm(d); check('T11d NEG- a family row removed (an element erased): gmeasures FAILS (the synthetic genome has one element, so the table is then empty)',
                       rc == 1 and ('FAIL  gmeasures_e_recurrence_Tst' in out or 'FAIL  gmeasures_tables' in out), out[-300:])
def unobserve(R_):
    for r in R_:
        if int(r['copies']) >= 3: r['observed_e_recurrence'] = 'no'; break
    return R_
d = damaged11('observation_erased', 'E_measures_family.tsv', unobserve)
rc, out = gm(d); check('T11e NEG- the observation of a >= 3-copy element set to no: gmeasures FAILS', rc == 1 and 'FAIL  gmeasures_e_recurrence_Tst' in out)
def ungate(R_):
    for r in R_:
        if int(r['copies_in_block']) >= 3: r['module_recurrence_status'] = 'NOT_TESTED'; r['module_periodicity_status'] = 'NOT_DETECTED_WITH_VALIDATED_POWER'; break
    return R_
d = damaged11('periodicity_without_recurrence', 'E_measures_block.tsv', ungate)
rc, out = gm(d); check('T11f NEG- a >= 3-copy unit left untested with a periodicity status: gmeasures FAILS (two items)', rc == 1 and 'FAIL  gmeasures_module_tested_Tst' in out and 'FAIL  gmeasures_periodicity_gated_Tst' in out)

bad = [n for n, ok in RES if not ok]
print(f'\n{len(RES) - len(bad)} of {len(RES)} tests passed in {time.time() - T0:.0f} s' + (f'; FAILED: {bad}' if bad else '') + (f'; folder kept: {TMP}' if KEEP else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
