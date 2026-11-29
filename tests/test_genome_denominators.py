#!/usr/bin/env python3
"""tests/test_genome_denominators.py (SatChain v5.0; 2026-11-30, lane WIRING): code/genome_denominators.py (decision PR5 item 3) on a
synthetic genome with KNOWN ANSWERS, and the consumer (sat_profiles.landscape_ext). A fixture is not a validation on real data.
Genome Syn: c1 1,000 bp with N at 100-200 and 400-450; c2 500 bp, no N; c3 300 bp with N at 0-300 (all N).
Gap BED: c1 0-0 (chromosome start), c1 100-200, c1 150-200 (an overlapping row), c1 400-450, c1 700-700 (contig join), c3 0-300.
Excluded intervals: c1 150-300 (50 bp of it N, 100 bp not N), cX 0-10 (a sequence of another genome).
  POS- D01 assembly 1,800; N 450 (the overlap counted once, zero-length rows 0 bp); non-N 1,350; per chromosome adds up
  POS- D02 with --exclude-bed: 100 non-N bp removed -> 1,250; an interval that is already N removes nothing
  POS- D03 --count-n-from-fasta agrees with the BED and is written per chromosome
  POS- D04 the consumer: sat_profiles.landscape_ext writes genome_context:<name> rows with these denominators (no NOT_TESTED row)
  NEG- D05 absent .fai / absent gap BED -> exit 2, no table
  NEG- D06 gap BED of another FASTA (unknown sequence; interval beyond the end) -> exit 2
  NEG- D07 a gap BED that misses an N run: --count-n-from-fasta stops (never a silently larger denominator)
  NEG- D08 shuffled chromosome order in the BED gives the same numbers (no order dependence)
usage: python -B -P -X utf8 tests/test_genome_denominators.py [--keep]"""
import csv, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_denom_').replace('\\', '/'); KEEP = '--keep' in sys.argv
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []; TAB = '\t'


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def text(path, s):
    with open(path, 'w', encoding='utf-8', newline='\n') as fh: fh.write(s)


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


rng = random.Random(7)
seqs = {'c1': [rng.choice('ACGT') for _ in range(1000)], 'c2': [rng.choice('acgt') for _ in range(500)], 'c3': ['N'] * 300}
for a, b in ((100, 200), (400, 450)): seqs['c1'][a:b] = ['N'] * (b - a)
fa = f'{TMP}/syn.fa'; fai = ''; off = 0; body = ''
for c, s in seqs.items():
    s = ''.join(s); head = f'>{c} test\n'; lines = [s[i:i + 60] for i in range(0, len(s), 60)]
    fai += f'{c}\t{len(s)}\t{off + len(head)}\t60\t61\n'; body += head + '\n'.join(lines) + '\n'; off = len(body)
text(fa, body); text(fa + '.fai', fai)
rows = ['c1\t0\t0', 'c1\t100\t200', 'c1\t150\t200', 'c1\t400\t450', 'c1\t700\t700', 'c3\t0\t300']
text(f'{TMP}/gaps.bed', '\n'.join(rows) + '\n'); text(f'{TMP}/excl.bed', '# comment\nc1\t150\t300\tdup\ncX\t0\t10\tother_genome\n')


def run(out, *extra, gaps=f'{TMP}/gaps.bed', fai_=fa + '.fai'):
    return subprocess.run(PY + [f'{CODE}/genome_denominators.py', '--genome', 'Syn', '--fai', fai_, '--gaps', gaps, '--out', out] + list(extra), capture_output=True, text=True)


p = run(f'{TMP}/a/den.tsv'); D = {r['name']: int(r['bp']) for r in rd(f'{TMP}/a/den.tsv')} if p.returncode == 0 else {}
B = {r['chrom']: r for r in rd(f'{TMP}/a/den_by_chrom.tsv')} if p.returncode == 0 else {}
check('POS- D01 assembly 1800, non-N 1350, chromosomes add up', D == {'assembly_bp': 1800, 'non_N_bp': 1350} and B and (B['c1']['N_bp'], B['c1']['non_N_bp'], B['c1']['n_zero_length_rows'], B['c3']['non_N_bp']) == ('150', '850', '2', '0')
      and sum(int(r['non_N_bp']) for r in B.values()) == 1350, f'{D} {p.stderr.strip()[-200:]}')
p = run(f'{TMP}/b/den.tsv', '--exclude-bed', f'{TMP}/excl.bed'); D2 = {r['name']: int(r['bp']) for r in rd(f'{TMP}/b/den.tsv')} if p.returncode == 0 else {}
B2 = {r['chrom']: r for r in rd(f'{TMP}/b/den_by_chrom.tsv')} if p.returncode == 0 else {}
check('POS- D02 excluded intervals: 100 non-N bp removed, N part not removed twice', D2.get('non_N_bp_outside_excluded_intervals') == 1250 and D2.get('non_N_bp') == 1350 and B2['c1']['excluded_bp'] == '150' and B2['c1']['excluded_non_N_bp'] == '100', f'{D2} {p.stderr.strip()[-200:]}')
p = run(f'{TMP}/c/den.tsv', '--count-n-from-fasta', fa); B3 = {r['chrom']: r for r in rd(f'{TMP}/c/den_by_chrom.tsv')} if p.returncode == 0 else {}
check('POS- D03 N recounted in the FASTA equals the BED', p.returncode == 0 and [B3[c]['N_bp_counted_in_fasta'] for c in ('c1', 'c2', 'c3')] == ['150', '0', '300'], p.stderr.strip()[-200:])
try:
    import sat_profiles as SP
    lx = SP.landscape_ext('Syn', [], {}, f'{TMP}/b/den.tsv'); gc = {r['metric']: r for r in lx if r['metric'].startswith('genome_context')}
    lx0 = SP.landscape_ext('Syn', [], {}, ''); gc0 = [r for r in lx0 if r['metric'].startswith('genome_context')]
    check('POS- D04 consumer writes one genome_context row per denominator (and the NOT_TESTED row only without the table)', set(gc) == {'genome_context:assembly_bp', 'genome_context:non_N_bp', 'genome_context:non_N_bp_outside_excluded_intervals'}
          and str(gc['genome_context:non_N_bp']['denominator']) == '1350' and len(gc0) == 1 and gc0[0]['alignment_status'] == 'NOT_TESTED', str(sorted(gc)))
except Exception as e:
    check('POS- D04 consumer writes one genome_context row per denominator', False, f'{type(e).__name__}: {e}')
p1 = run(f'{TMP}/d/den.tsv', fai_=f'{TMP}/nope.fai'); p2 = run(f'{TMP}/d/den.tsv', gaps=f'{TMP}/nope.bed')
check('NEG- D05 absent input stops, no table', p1.returncode == 2 and p2.returncode == 2 and 'is absent' in p1.stderr and 'is absent' in p2.stderr and not os.path.exists(f'{TMP}/d/den.tsv'), (p1.stderr + p2.stderr).strip()[-200:])
text(f'{TMP}/g2.bed', 'cZ\t5\t9\n'); text(f'{TMP}/g3.bed', 'c2\t490\t600\n'); p1 = run(f'{TMP}/e/den.tsv', gaps=f'{TMP}/g2.bed'); p2 = run(f'{TMP}/e/den.tsv', gaps=f'{TMP}/g3.bed')
check('NEG- D06 gap BED of another FASTA stops', p1.returncode == 2 and 'not in the .fai' in p1.stderr and p2.returncode == 2 and 'outside the sequence' in p2.stderr and not os.path.exists(f'{TMP}/e/den.tsv'), (p1.stderr + p2.stderr).strip()[-200:])
text(f'{TMP}/g4.bed', 'c1\t100\t200\nc3\t0\t300\n'); p1 = run(f'{TMP}/f/den.tsv', '--count-n-from-fasta', fa, gaps=f'{TMP}/g4.bed')
check('NEG- D07 a BED that misses an N run is refused when the FASTA is recounted', p1.returncode == 2 and 'differ from the N counted in the FASTA' in p1.stderr and not os.path.exists(f'{TMP}/f/den.tsv'), p1.stderr.strip()[-200:])
random.Random(3).shuffle(rows); text(f'{TMP}/g5.bed', '\n'.join(rows) + '\n'); p = run(f'{TMP}/g/den.tsv', gaps=f'{TMP}/g5.bed')
check('NEG- D08 row order of the BED changes nothing', p.returncode == 0 and {r['name']: int(r['bp']) for r in rd(f'{TMP}/g/den.tsv')} == D and D != {})

bad = [n for n, o in RES if not o]
print(f'\n{len(RES) - len(bad)} of {len(RES)} checks passed in {time.time() - T0:.1f} s' + (f'; FAILED: {bad}' if bad else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
