#!/usr/bin/env python3
"""tests/test_e_ext79.py (SatChain v5.0, 2026-11-29; decision EW1, author follow-up): the SEPARATELY controlled 7-9 bp extension of the
compound scan. Fixtures only (synthetic genome in a temporary folder). About 2-3 minutes.

  EX1 the switch: sizerule.e_motif_ext_max() is 0 by default, follows SATCHAIN_E_MOTIF_EXT_MAX_BP, refuses a value at or below the baseline
      limit or above 9, and never moves sizerule.e_motif_max() (the single knob of the baseline)
  EX2 byte identity: the scan of a two-genome synthetic config, switch OFF against switch ON (9): md5 of the 12 baseline tables of BOTH
      genomes are equal (the second genome also proves that the random state the baseline leaves is put back); no row of a 7-9 bp motif is
      in a baseline table; the planted 7-, 8- and 9-bp compounds are elements of <G>_ext79_elements.tsv; the 7-9 bp seeds stay listed in
      <G>_seeds_not_scanned.tsv (same bytes); with the switch OFF no ext79 file is written; switch 8 scans 7-8 bp only
  EX3 checkpoint: the extension has its own checkpoint; a call resumed after losing the extension units writes the same bytes; the baseline
      checkpoint written with the switch OFF is taken as it is when the switch is turned ON (no recomputation of the baseline)
  EX4 planted control cells through the real scan (c4_ext79_controls.py, small subset: lengths 7 and 9, 1 array per POS- cell, 2 per NEG-
      category): the table has the cell form, 12 POS- cells and 5 NEG- categories per motif length, no NEG- call; the stored validation
      equals the gate's own recomputation (gates_layers.revalidate); a length whose cells do not all pass is FAILED_VALIDATION
  EX5 seed level NEG-: (AAC)n, (AC)n, (AAGC)n and (A)n are never reported as tracts of a 9-, 8-, 8- or 7-bp motif by the tract scan
  EX6 promotion: an element of a 7-9 bp motif is PROMOTED only when the cells of its motif length are VALIDATED (e_measures.promotion)
The full grid (432 planted motifs, about 9 min) is a statistical step: python code/c4_ext79_controls.py (not part of this test).
usage: python -B -P -X utf8 tests/test_e_ext79.py [--keep]"""
import csv, hashlib, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_ext79_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_ROOT'] = TMP
for k in ('SATCHAIN_E_MOTIF_EXT_MAX_BP', 'SATCHAIN_E_MOTIF_MAX_BP', 'SATCHAIN_E_MODULE_GUARD', 'SATCHAIN_E_DRAWS'): os.environ.pop(k, None)
import layers_common as LC, sizerule, e_seed_tracts as ES, gates_layers as GL, e_measures as EMS, c4_ext79_controls as X79
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def rd(path):
    if not os.path.exists(path): return []
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def md5f(p): return hashlib.md5(open(p, 'rb').read()).hexdigest() if os.path.exists(p) else 'absent'


# ------------------------------------------------------------------------------------------------ EX1 the switch
def ext_with(v):
    old = os.environ.pop('SATCHAIN_E_MOTIF_EXT_MAX_BP', None)
    if v is not None: os.environ['SATCHAIN_E_MOTIF_EXT_MAX_BP'] = v
    try: return sizerule.e_motif_ext_max()
    except SystemExit as e: return 'refused'
    finally:
        os.environ.pop('SATCHAIN_E_MOTIF_EXT_MAX_BP', None)
        if old is not None: os.environ['SATCHAIN_E_MOTIF_EXT_MAX_BP'] = old
base = sizerule.e_motif_max()
check('EX1 switch: default 0 (settings e_motif_ext_max_bp); 9 and 8 accepted; 6 (= the baseline limit), 3 and 10 refused; e_motif_max() stays 6 whatever the switch',
      ext_with(None) == 0 and ext_with('0') == 0 and ext_with('9') == 9 and ext_with('8') == 8 and ext_with('6') == 'refused' and ext_with('3') == 'refused' and ext_with('10') == 'refused' and base == 6 and sizerule.e_motif_max() == 6,
      f'default {ext_with(None)}, 9 -> {ext_with("9")}, 6 -> {ext_with("6")}, 10 -> {ext_with("10")}, e_motif_max {sizerule.e_motif_max()}')

# ------------------------------------------------------------------------------------------------ synthetic genome
R = random.Random(20261129)
def rseq(k):
    while True:
        s = ''.join(R.choice('ACGT') for _ in range(k))
        if not ES.exact_tracts(s, 9): return s
def mut(s, rate): return ''.join(R.choice('ACGT'.replace(c, '')) if R.random() < rate else c for c in s)
M7, M8, M9 = 'AACGTCT', 'AAGCTGAC', 'AACCTGTCG'
arrays = []; chr1 = rseq(800)
def put(motif, units, n, ebp):
    global chr1
    E = rseq(ebp); a = len(chr1); chr1 += ''.join(motif * units + mut(E, 0.02) for _ in range(n)) + motif * units; arrays.append((motif, a, len(chr1))); chr1 += rseq(2600)
put('AC', 9, 8, 15); put('AAT', 8, 8, 18); put(M7, 6, 10, 20); put(M8, 5, 10, 20); put(M9, 5, 10, 22); put('AAGTC', 6, 8, 16)
fa = TMP + '/Tst.fa'
with open(fa, 'w', encoding='utf-8', newline='\n') as fh, open(fa + '.fai', 'w', encoding='utf-8', newline='\n') as fi:
    off = 0
    for name, s in (('c1', chr1), ('c3', ''.join(R.choice('ACGT') for _ in range(60000)))):
        h = f'>{name}\n'; fh.write(h); off += len(h); fi.write(f'{name}\t{len(s)}\t{off}\t60\t61\n')
        for i in range(0, len(s), 60): fh.write(s[i:i + 60] + '\n')
        off += len(s) + (len(s) + 59) // 60
LC.wr(TMP + '/e_seeds.tsv', ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'seed_id', 'motif', 'seed_source'],
      [dict(genome='Tst', set='existing', array_id=f'Tst_A{i}', monomer_class='C01', chrom='c1', start0=a, end=b, seed_id=f'Tst_S_c1_{a}_{b}_{m}', motif=m, seed_source='planted') for i, (m, a, b) in enumerate(arrays)])
CFG = TMP + '/config.toml'; open(CFG, 'w', encoding='utf-8', newline='\n').write(f'[genome.Tst]\nuse = true\nfasta = "{fa}"\n\n[genome.Tsu]\nuse = true\nfasta = "{fa}"\n')
SCANT = ['regions', 'interruptions', 'elements', 'element_copies', 'compounds', 'tests', 'controls', 'module_boundaries', 'element_members', 'cluster_members', 'long_breaks_rejected', 'seeds_not_scanned']
def scan(out, ext, args=('both',)):
    env = dict(os.environ, SATCHAIN_CONFIG=CFG, SATCHAIN_E_OUT=out, SATCHAIN_E_SEEDS=TMP + '/e_seeds.tsv', SATCHAIN_E_MOTIF_MAX_BP='6', PYTHONHASHSEED='0')
    if ext is not None: env['SATCHAIN_E_MOTIF_EXT_MAX_BP'] = str(ext)
    p = subprocess.run(PY + [CODE + '/e_compound_scan.py'] + list(args), capture_output=True, text=True, encoding='utf-8', env=env)
    return p.returncode, p.stdout + p.stderr
def md5s(out, pre=''): return {(g, t): md5f(f'{out}/{g}_{pre}{t}.tsv') for g in ('Tst', 'Tsu') for t in SCANT if not (pre and t == 'seeds_not_scanned')}

# ------------------------------------------------------------------------------------------------ EX2 byte identity
OFF, ON, ON8 = TMP + '/scan_off', TMP + '/scan_on', TMP + '/scan_on8'
rc0, out0 = scan(OFF, None); rc1, out1 = scan(ON, 9)
m_off, m_on = md5s(OFF), md5s(ON); diff = [k for k in m_off if m_off[k] != m_on[k]]
check('EX2a byte identity: the 12 baseline tables of BOTH genomes are the same bytes with the extension OFF and ON (24 md5); none is absent',
      rc0 == 0 and rc1 == 0 and not diff and 'absent' not in m_off.values(), (out0 + out1)[-400:] if rc0 or rc1 else f'different: {diff}')
EXT_M = {sizerule.canonical(m) for m in (M7, M8, M9)}
base_rows = [r for t in SCANT[:-1] for r in rd(f'{ON}/Tst_{t}.tsv')]; leak = [r['motif'] for r in base_rows if len(r['motif']) > 6]
extel = rd(f'{ON}/Tst_ext79_elements.tsv'); got = {r['motif'] for r in extel if r['status'] == 'element'}; extreg = {r['motif'] for r in rd(f'{ON}/Tst_ext79_regions.tsv')}
ns = [r for r in rd(f'{ON}/Tst_seeds_not_scanned.tsv') if len(r['motif']) > 6]
check('EX2b with the switch ON: no row of a 7-9 bp motif in any baseline table; the planted 7-, 8- and 9-bp compounds are elements above chance of Tst_ext79_elements.tsv; every extension table exists and holds 7-9 bp motifs only; '
      'the three 7-9 bp seeds stay rows of Tst_seeds_not_scanned.tsv (not scanned by the baseline)',
      not leak and got == EXT_M and extreg == EXT_M and len(ns) == 3 and all(os.path.exists(f'{ON}/Tst_ext79_{t}.tsv') for t in SCANT[:-1])
      and all(6 < len(r['motif']) <= 9 for t in SCANT[:-1] for r in rd(f'{ON}/Tst_ext79_{t}.tsv')), f'leak {leak[:3]}; ext elements {sorted(got)}; regions {sorted(extreg)}; not-scanned rows of 7-9 bp {len(ns)}')
check('EX2c with the switch OFF no extension file is written', not [f for f in os.listdir(OFF) if 'ext79' in f] and not os.path.exists(f'{OFF}/_checkpoint/scan_Tst_ext79.jsonl'), str([f for f in os.listdir(OFF) if 'ext79' in f]))
rc8, out8 = scan(ON8, 8, ('Tst',)); r8 = {r['motif'] for r in rd(f'{ON8}/Tst_ext79_regions.tsv')}
check('EX2d switch 8: motifs of 7 and 8 bp scanned by the extension, the 9-bp motif not; baseline tables of Tst again the same bytes',
      rc8 == 0 and r8 == {sizerule.canonical(M7), sizerule.canonical(M8)} and all(md5f(f'{ON8}/Tst_{t}.tsv') == m_off[('Tst', t)] for t in SCANT), out8[-300:] if rc8 else str(sorted(r8)))

# ------------------------------------------------------------------------------------------------ EX3 checkpoint
e_on = md5s(ON, 'ext79_'); ck = f'{ON}/_checkpoint/scan_Tst_ext79.jsonl'; L = [l for l in open(ck, encoding='utf-8').read().split('\n') if l]
open(ck, 'w', encoding='utf-8', newline='\n').write('\n'.join(L[:1]) + '\n["cut-by-a-crash", [{"x": 1')
if os.path.exists(ck[:-len('.jsonl')] + '.complete'): os.remove(ck[:-len('.jsonl')] + '.complete')
rcr, outr = scan(ON, 9)
check('EX3a checkpoint of the extension: 1 of 3 motif units kept + a cut line; the resumed call writes the same bytes (baseline and extension tables), the baseline motifs come from their own checkpoint',
      rcr == 0 and len(L) == 3 and md5s(ON) == m_off and md5s(ON, 'ext79_') == e_on and outr.count('taken from the checkpoint') >= 4, outr[-300:] if rcr else f'{len(L)} ext units; from checkpoint {outr.count("taken from the checkpoint")}')
rcs, outs = scan(OFF, 9)
check('EX3b the switch turned ON over a finished OFF run: every baseline motif is taken from the baseline checkpoint (no recomputation), baseline tables unchanged, extension tables of the first genome = those of the ON run (in mode both the control value POS_synthetic_module_tokens_P of a LATER genome depends on what was recomputed before it: as before this change; stage e_scan runs one genome per call)',
      rcs == 0 and md5s(OFF) == m_off and all(v == e_on[k] for k, v in md5s(OFF, 'ext79_').items() if k[0] == 'Tst') and all(f'({m})n: taken from the checkpoint' in outs for m in ('AC', 'AAT', 'AAGTC')), outs[-300:])

# ------------------------------------------------------------------------------------------------ EX4 planted cells through the real scan (subset)
XO = TMP + '/ext_controls'; rows, cells, val, sec = X79.run(XO, TMP + '/ext_work', lengths=(7, 9), reps_pos=1, reps_neg=2, seed=20261129)
tab = rd(XO + '/ext79_validation.tsv'); rev = GL.revalidate(tab, lambda r: (r['method'], r['method_key']))
npos = {L_: sum(1 for c in tab if c['method_key'] == L_ and c['kind'] == 'POS') for L_ in ('7', '9')}; ncat = {L_: {c['cell'] for c in tab if c['method_key'] == L_ and c['kind'] == 'NEG'} for L_ in ('7', '9')}
negc = sum(int(c['called']) for c in tab if c['kind'] == 'NEG'); consistent = all((v == 'VALIDATED') == all(c['within_limit'] == 'yes' for c in tab if c['method_key'] == k[1] and c['kind'] in ('POS', 'NEG')) for k, v in val.items())
check('EX4 planted cells through the real scan (lengths 7 and 9; 1 array per POS- cell, 2 per NEG- category): cell form; 12 POS- cells and 5 NEG- categories per length; 0 NEG- calls; stored validation = the gate recomputation; '
      'VALIDATED exactly when every cell is inside its limit',
      LC.header(XO + '/ext79_validation.tsv') == LC.CELL_COLS and npos == {'7': 12, '9': 12} and all(len(v) == 5 for v in ncat.values()) and negc == 0 and all(rev[k][0] == v for k, v in val.items()) and consistent
      and {c['method_validation'] for c in tab if c['method_key'] == '7'} == {val[('E_EXT79_v1', '7')]},
      f'{len(rows)} planted motifs in {sec:.0f} s; validation {dict((k[1], v) for k, v in val.items())}; POS- cells called ' + ', '.join(f'{L_} bp {sum(int(c["called"]) for c in tab if c["method_key"] == L_ and c["kind"] == "POS")}/{npos[L_]}' for L_ in ('7', '9'))
      + f'; NEG- calls {negc}')

# ------------------------------------------------------------------------------------------------ EX5 seed-level NEG-: a shorter motif is never read as 7-9
bad = []
for short, k in (('AAC', 9), ('AC', 8), ('AAGC', 8), ('A', 7), ('AAC', 9)):
    s = rseq(60) + short * (3 * k // len(short) * 4) + rseq(60); tr = ES.exact_tracts(s, 9)
    if not tr or any(len(m) != len(short) for _, _, m, _ in tr): bad.append((short, k, tr))
check('EX5 NEG- seed level: (AAC)n, (AC)n, (AAGC)n, (A)n written 9 / 8 / 8 / 7 bp long are tracts of their primitive motif only (never a 7-9 bp motif)', not bad, str(bad[:2]))

# ------------------------------------------------------------------------------------------------ EX6 promotion follows the cells of the motif length
f9 = dict(motif='AACCTGTCG', e_recurrence_status='SUPPORTED', method_validation_e_recurrence='VALIDATED', module_recurrence_status='SUPPORTED', method_validation_module_recurrence='VALIDATED')
st = {v: EMS.promotion('E_element', f9, {'9': v} if v else {})[0] for v in ('VALIDATED', 'FAILED_VALIDATION', 'PROVISIONAL', '')}
check('EX6 promotion: a SUPPORTED element of a 9-bp motif is PROMOTED only with VALIDATED cells of 9 bp; FAILED_VALIDATION, PROVISIONAL or no cells = NOT_PROMOTED; a 6-bp motif does not ask the extension',
      st == {'VALIDATED': 'PROMOTED', 'FAILED_VALIDATION': 'NOT_PROMOTED', 'PROVISIONAL': 'NOT_PROMOTED', '': 'NOT_PROMOTED'} and EMS.promotion('E_element', dict(f9, motif='AAGTCC'), {})[0] == 'PROMOTED', str(st))

bad = [n for n, ok in RES if not ok]
print(f'\n{len(RES) - len(bad)} of {len(RES)} tests passed in {time.time() - T0:.0f} s' + (f'; FAILED: {bad}' if bad else '') + (f'; folder kept: {TMP}' if KEEP else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
