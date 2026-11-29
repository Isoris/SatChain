#!/usr/bin/env python3
"""tests/test_e_long_breaks.py (SatChain v5.0, round F1c 2026-11-29; review finding SAT.EW1.I011, decision EW1 section 3): the breaks longer
than MAXJ (e_compound_scan.py; 200 bp, a PROPOSAL constant) end a block as before and are now LISTED in <G>_long_breaks_over_cap.tsv.
The real scan on a small synthetic genome (one process per call; seconds).

Fixture (genome Tst, chromosome c1), three seeds:
  (AC)n   tract 200 bp | 300-bp random break | tract | 150-bp junction J | tract | J (2 % changed) | tract | 1,000-bp random break | tract
          -> POS- two breaks over the cap (300 bp, 1,000 bp); NEG- the two 150-bp junctions recur, are <= MAXJ and are module boundaries
  (AAT)n  8 tracts separated by one 18-bp element: NEG- no break above 40 bp at all
  (AAGTC)n  tract | 201-bp random break | tract | 200-bp random break | tract: the cap itself (201 listed, 200 not)

  LB1 POS- the three breaks over the cap are rows with the planted coordinates, lengths, sequence, bridge_status UNRESOLVED, cap_bp 200
  LB2 the two flanking blocks of each row are two DIFFERENT blocks of <G>_compounds.tsv and their coordinates touch the break (block rule unchanged)
  LB3 NEG- breaks <= MAXJ are not rows: the 200-bp break, the recurring 150-bp junctions (they are in <G>_module_boundaries.tsv), the (AAT)n array
  LB4 unit test of breaks_over_cap() on hand-made tracts: listing only (same tracts and blocks before and after)
  LB5 a rerun takes every motif from the checkpoint and writes the same bytes (the new table is a checkpointed list like the other eleven)
  LB6 OPTIONAL regression (only when SATCHAIN_TEST_CODE_BEFORE names a folder with the code as it was before round F1c): the twelve baseline
      tables are byte-identical between that code and the code of the tree; skipped, said aloud, when the folder is absent
usage: python -B -P -X utf8 tests/test_e_long_breaks.py [--keep]"""
import csv, hashlib, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_longbreaks_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_ROOT'] = TMP
for k in ('SATCHAIN_E_MOTIF_EXT_MAX_BP', 'SATCHAIN_E_MOTIF_MAX_BP', 'SATCHAIN_E_MODULE_GUARD', 'SATCHAIN_E_DRAWS'): os.environ.pop(k, None)
import layers_common as LC, e_seed_tracts as ES
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def rd(path):
    if not os.path.exists(path): return []
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def md5f(p): return hashlib.md5(open(p, 'rb').read()).hexdigest() if os.path.exists(p) else 'absent'


# ------------------------------------------------------------------------------------------------ synthetic genome
R = random.Random(20261130)
def rseq(k):
    """random sequence without any exact tract of period 1-9 (so a planted break holds no tract of its own) that neither starts nor ends with A or C"""
    while True:
        s = ''.join(R.choice('ACGT') for _ in range(k))
        if not ES.exact_tracts(s, 9) and s[0] in 'GT' and s[-1] in 'GT' and s[1] in 'GT' and s[-2] in 'GT': return s
def mut(s, rate): return s[:2] + ''.join(R.choice('ACGT'.replace(c, '')) if R.random() < rate else c for c in s[2:-2]) + s[-2:]
chr1 = rseq(900); seeds = []; planted = {}
def array(motif, parts):
    """parts = tract units (int) or break sequences (str); records the genome coordinates of every break"""
    global chr1
    a = len(chr1)
    for x in parts:
        if isinstance(x, int): chr1 += motif * x
        else: planted.setdefault(motif, []).append((len(chr1), len(chr1) + len(x), x)); chr1 += x
    seeds.append((motif, a, len(chr1))); chr1 += rseq(3000)
J = rseq(150)
array('AC', [100, rseq(300), 100, J, 100, mut(J, 0.02), 100, rseq(1000), 100])      # tracts of 200 bp: longer than the 150-bp junction, so the module guard (tract >= break) accepts it
E = rseq(18); array('AAT', [x for i in range(8) for x in (10, mut(E, 0.0))][:-1])
array('AAGTC', [12, rseq(201), 12, rseq(200), 12])
fa = TMP + '/Tst.fa'
with open(fa, 'w', encoding='utf-8', newline='\n') as fh, open(fa + '.fai', 'w', encoding='utf-8', newline='\n') as fi:
    off = 0
    for name, s in (('c1', chr1), ('c3', ''.join(R.choice('ACGT') for _ in range(60000)))):      # the scan draws its NEG- random windows from chromosomes above 50 kb
        h = f'>{name}\n'; fh.write(h); off += len(h); fi.write(f'{name}\t{len(s)}\t{off}\t60\t61\n')
        for i in range(0, len(s), 60): fh.write(s[i:i + 60] + '\n')
        off += len(s) + (len(s) + 59) // 60
LC.wr(TMP + '/e_seeds.tsv', ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'seed_id', 'motif', 'seed_source'],
      [dict(genome='Tst', set='existing', array_id=f'Tst_A{i}', monomer_class='C01', chrom='c1', start0=a, end=b, seed_id=f'Tst_S_c1_{a}_{b}_{m}', motif=m, seed_source='planted') for i, (m, a, b) in enumerate(seeds)])
CFG = TMP + '/config.toml'; open(CFG, 'w', encoding='utf-8', newline='\n').write(f'[genome.Tst]\nuse = true\nfasta = "{fa}"\n')
BASE = ['regions', 'interruptions', 'elements', 'element_copies', 'compounds', 'tests', 'controls', 'module_boundaries', 'element_members', 'cluster_members', 'long_breaks_rejected', 'seeds_not_scanned']
def scan(out, code=CODE):
    env = dict(os.environ, SATCHAIN_CONFIG=CFG, SATCHAIN_E_OUT=out, SATCHAIN_E_SEEDS=TMP + '/e_seeds.tsv', SATCHAIN_E_MOTIF_MAX_BP='6', PYTHONHASHSEED='0')
    t = time.time(); p = subprocess.run(PY + [code + '/e_compound_scan.py', 'Tst'], capture_output=True, text=True, encoding='utf-8', env=env)
    return p.returncode, p.stdout + p.stderr, time.time() - t
md5s = lambda out, names=BASE: {t: md5f(f'{out}/Tst_{t}.tsv') for t in names}

OUT = TMP + '/scan'; rc, out, sec = scan(OUT)
OV = rd(OUT + '/Tst_long_breaks_over_cap.tsv'); CMPB = {(r['motif'], r['block']): r for r in rd(OUT + '/Tst_compounds.tsv')}; JB = rd(OUT + '/Tst_module_boundaries.tsv')
canon = {'AC': 'AC', 'AAT': 'AAT', 'AAGTC': 'AAGTC'}
want = {(m, a, b): q for m in planted for a, b, q in planted[m] if b - a > 200}; got = {(r['motif'], int(r['start0']), int(r['end'])): r for r in OV}
# a tract can run a few bases into a break by chance (the first bases of the break continue the motif): compare with a tolerance and report it
def near(k):
    return next((g for g in got if g[0] == k[0] and abs(g[1] - k[1]) <= 6 and abs(g[2] - k[2]) <= 6), None)
hit = {k: near(k) for k in want}
check('LB1 POS- every planted break over the cap (300 bp and 1,000 bp in (AC)n, 201 bp in (AAGTC)n) is ONE row of Tst_long_breaks_over_cap.tsv with its coordinates (a tract may take up to 6 bases of a break), its length, its '
      'sequence, cap_bp 200, tested_as_module_boundary no, bridge_status UNRESOLVED; no other row',
      rc == 0 and len(want) == 3 and all(hit.values()) and len(OV) == 3 and all(int(r['break_bp']) == int(r['end']) - int(r['start0']) > 200 and r['cap_bp'] == '200' and r['tested_as_module_boundary'] == 'no' and r['bridge_status'] == 'UNRESOLVED'
                                                                                 and r['sequence'] == chr1[int(r['start0']):int(r['end'])] for r in OV),
      out[-400:] if rc else f"{[(r['motif'], r['start0'], r['end'], r['break_bp']) for r in OV]} planted {sorted((m, a, b) for m, a, b in want)}; scan {sec:.0f} s")
ok2 = []
for r in OV:
    bl_, br_ = CMPB.get((r['motif'], r['block_left'])), CMPB.get((r['motif'], r['block_right']))
    ok2.append(bool(bl_ and br_) and r['block_left'] != r['block_right'] and bl_['end'] == r['start0'] == r['block_left_end'] and br_['start0'] == r['end'] == r['block_right_start0'] and bl_['start0'] == r['block_left_start0'] and br_['end'] == r['block_right_end']
               and float(r['tract_to_break_ratio_left']) > 0 and float(r['tract_to_break_ratio_right']) > 0)
check('LB2 flanking blocks: each row names two DIFFERENT blocks of Tst_compounds.tsv; the left block ends where the break starts and the right block starts where it ends (the break still ends the block: rule unchanged); both '
      'tract-to-break ratios are written', OV and all(ok2), str([(r['motif'], r['block_left'], r['block_right']) for r in OV]))
j150 = [r for r in JB if r['motif'] == 'AC']; p200 = [(a, b) for a, b, q in planted['AAGTC'] if b - a == 200][0]
check('LB3 NEG- breaks at or under the cap are not rows: the 200-bp break of (AAGTC)n, the two recurring 150-bp junctions of (AC)n (they are the 2 module boundaries of Tst_module_boundaries.tsv, in one block), the (AAT)n array '
      '(18-bp elements only)',
      not any(g[0] == 'AAGTC' and abs(g[1] - p200[0]) <= 6 for g in got) and len(j150) == 2 and len({r['block'] for r in j150}) == 1 and not any(g[0] == 'AAT' for g in got) and not any(int(r['break_bp']) <= 200 for r in OV),
      f"module boundaries (AC)n {[(r['start0'], r['length_bp']) for r in j150]}")
# ------------------------------------------------------------------------------------------------ LB4 the function alone
import c4_common as C4
S = C4.scanner(); p, rots, rrots, mt = C4.motif_sets('AC'); s4 = rseq(50) + 'AC' * 30 + rseq(250) + 'AC' * 30 + rseq(30) + 'AC' * 30 + rseq(50)
tr, cand, jx, bl = S['run_breaks'](s4, p, rots, rrots, mt); tr0 = [list(t) for t in tr]; bl0 = [[list(t) for t in b[0]] for b in bl]
rows = S['breaks_over_cap'](tr, bl, s4, 7, 1000)
check('LB4 breaks_over_cap() on hand-made tracts: the 250-bp break is the only row (block numbers offset by 7: 7 and 8; coordinates offset by 1,000), the 30-bp gap is none; tracts and blocks are the same objects after the call',
      len(rows) == 1 and 244 <= rows[0][2] <= 250 and rows[0][3] == S['MAXJ'] == 200 and (rows[0][4], rows[0][7]) == (7, 8) and rows[0][0] >= 1000 + 50 + 60 - 1 and [list(t) for t in tr] == tr0 and [[list(t) for t in b[0]] for b in bl] == bl0
      and len(S['OVER_CAP_COLS']) == len(rows[0]) + 4, str(rows[0][:10]) if rows else 'no row')
# ------------------------------------------------------------------------------------------------ LB5 checkpoint
ALLN = BASE + ['long_breaks_over_cap']; m0 = md5s(OUT, ALLN); rc5, out5, _ = scan(OUT); m1 = md5s(OUT, ALLN)
check('LB5 checkpoint: a rerun takes the three motifs from the checkpoint and writes the same bytes for the twelve baseline tables and for the new table', rc5 == 0 and m0 == m1 and 'absent' not in m0.values() and out5.count('taken from the checkpoint') == 3,
      out5[-300:] if rc5 else str([k for k in m0 if m0[k] != m1[k]]))
# ------------------------------------------------------------------------------------------------ LB6 optional regression against the code before round F1c
OLD = os.environ.get('SATCHAIN_TEST_CODE_BEFORE', '')
if OLD and os.path.exists(os.path.join(OLD, 'e_compound_scan.py')):
    OUTB = TMP + '/scan_before'; rcb, outb, secb = scan(OUTB, OLD.replace('\\', '/')); mb = md5s(OUTB); diff = [k for k in BASE if mb[k] != m0[k]]
    check(f'LB6 REGRESSION against the code before round F1c ({OLD}): the twelve baseline tables of the fixture are byte-identical (md5); the old code writes no over-cap table',
          rcb == 0 and not diff and 'absent' not in mb.values() and not os.path.exists(OUTB + '/Tst_long_breaks_over_cap.tsv'), outb[-300:] if rcb else f'different: {diff or "none"}; ' + ' '.join(f'{k}:{v[:8]}' for k, v in sorted(mb.items())))
else: print('INFO  LB6 regression against the code before round F1c: SKIPPED (SATCHAIN_TEST_CODE_BEFORE not set or without e_compound_scan.py); not a pass', flush=True)

bad = [n for n, ok in RES if not ok]
print(f'\n{len(RES) - len(bad)} of {len(RES)} tests passed in {time.time() - T0:.0f} s' + (f'; FAILED: {bad}' if bad else '') + (f'; folder kept: {TMP}' if KEEP else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
