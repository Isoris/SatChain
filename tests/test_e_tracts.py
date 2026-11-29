#!/usr/bin/env python3
"""tests/test_e_tracts.py (SatChain v5.0 closure, 2026-11-29): decisions EW1, EW2, EW3 on synthetic sequence only (no genome, no run tree).

  EW1a (CA)35 is a 2-bp primitive motif in a 70-bp tract, never a 70-bp motif
  EW1b one knob: sizerule.e_motif_max() follows SATCHAIN_E_MOTIF_MAX_BP; the seed stage and the gate ask it
  EW1c seed stage on a synthetic genome: e_tracts.tsv holds the 1-6 bp tracts only and is byte-identical whether the 7-9 bp detection
       exists or not (compared with the exact scan at 1-6 bp); the planted 7-, 8- and 9-bp tracts are rows of e_tracts_not_validated.tsv
       (NOT_VALIDATED / NOT_TESTED, with the reason) and seeds; the (CA)35 nested in every 220-bp monomer is in e_tracts.tsv AND the
       monomer segment is untouched; NEG-: random sequence gives no 7-9 bp tract
  EW1d with e_motif_max_bp = 9 the same tracts move to e_tracts.tsv (scanned range), nothing is left in the not-validated table
  EW1e gate gseeds passes on that tree with the default limit
  EW2a the detector on hand cases: one substitution, one inserted base (phase shift), a terminal partial copy; period, phase and
       mismatch / indel counts are separate fields; modulo alone decides nothing
  EW2b planted controls per cell (period x kind x span class): POS- perfect tracts and tracts of >= 40 bp with one change recovered
       >= 0.80 in every cell of periods 1-6; NEG- random sequence <= 0.05 per period; one changed base never splits a 40-80 bp tract in two
  EW2c the imperfect table of the seed stage: the planted imperfect (CA)n is ONE candidate row that names the exact tracts inside it;
       e_tracts.tsv is unchanged by it; with e_imperfect_seeds = 1 it becomes a seed source, with 0 (default) the seeds are as before
  EW3a period 1 through the scanner: planted poly(A)-E-poly(A) and poly(C)-E-poly(C) modules with irregular tract lengths give one block
       and the planted E as one element family (per condition); NEG- monomers with one (A)n per copy give 0 module boundaries; NEG-
       isolated poly(A) tails between unrelated sequence give no element
usage: python -B -P -X utf8 tests/test_e_tracts.py [--keep]"""
import collections, csv, hashlib, os, random, shutil, subprocess, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_e_tracts_').replace('\\', '/'); KEEP = '--keep' in sys.argv
os.environ['SATCHAIN_ROOT'] = TMP; os.environ['SATCHAIN_E_OUT'] = TMP + '/scan_functions'; os.environ.pop('SATCHAIN_E_MODULE_GUARD', None); os.environ.pop('SATCHAIN_E_MOTIF_MAX_BP', None); os.environ.pop('SATCHAIN_E_IMPERFECT_SEEDS', None)
import layers_common as LC, sizerule, e_seed_tracts as ES
PY = [sys.executable, '-B', '-P', '-X', 'utf8']; RES = []


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + str(text) if text != '' else ''), flush=True)


def run(args, **env):
    p = subprocess.run(PY + args, capture_output=True, text=True, encoding='utf-8', env=dict(os.environ, **env)); return p.returncode, p.stdout + p.stderr


def wr(path, cols, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', encoding='utf-8', newline='\n') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows: fh.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')


def rd(path):
    with open(path, encoding='utf-8') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter='\t'))


def md5f(p): return hashlib.md5(open(p, 'rb').read()).hexdigest()


R = random.Random(20261129)
def rseq(k, pmax=9):
    while True:
        s = ''.join(R.choice('ACGT') for _ in range(k))
        if not ES.exact_tracts(s, pmax) and not ES.imperfect_chains(s, pmax)[0]: return s


# ------------------------------------------------------------------------------------------------ EW1
t = ES.exact_tracts(rseq(40) + 'CA' * 35 + rseq(40), 9)
check('EW1a (CA)35: primitive motif AC, period 2, one tract of about 70 bp; never a longer motif', len(t) == 1 and t[0][2] == 'AC' and 70 <= t[0][1] - t[0][0] <= 73, t)
os.environ['SATCHAIN_E_MOTIF_MAX_BP'] = '8'; v8 = sizerule.e_motif_max(); os.environ.pop('SATCHAIN_E_MOTIF_MAX_BP'); v0 = sizerule.e_motif_max()
check('EW1b one knob: e_motif_max() = SATCHAIN_E_MOTIF_MAX_BP when set, else settings e_motif_max_bp (6: the scanned range of record); target 9', v8 == 8 and v0 == 6 and sizerule.E_MOTIF_TARGET_MAX == 9 and sizerule.E_MOTIF_BASELINE_MAX == 6, (v8, v0))
m7, m8, m9 = 'AAGGTCC', 'ACGGTTCA', 'AACCGGTCT'
mono = rseq(75) + 'CA' * 35 + rseq(75)                                   # a 220-bp monomer that holds (CA)35
imp = 'CACACACACACACGCACACACACACACACACA'                                  # (CA)n with one substitution: two exact tracts for the exact scan, one imperfect tract
chr1 = rseq(600) + m7 * 6 + rseq(300) + m8 * 5 + rseq(300) + m9 * 5 + rseq(400) + mono * 10 + rseq(500) + imp + rseq(500) + 'AC' * 12 + rseq(300)
p7 = 600; p8 = p7 + 42 + 300; p9 = p8 + 40 + 300; pm = p9 + 45 + 400; pi = pm + 2200 + 500
fa = TMP + '/genome/Tst.fa'; os.makedirs(TMP + '/genome')
with open(fa, 'w', encoding='utf-8', newline='\n') as fh, open(fa + '.fai', 'w', encoding='utf-8', newline='\n') as fi:
    fh.write('>c1\n'); fi.write(f'c1\t{len(chr1)}\t4\t60\t61\n')
    for i in range(0, len(chr1), 60): fh.write(chr1[i:i + 60] + '\n')
S03 = TMP + '/s03_pristine/Tst/existing'; FK = TMP + '/fork/Tst'
wr(S03 + '/02_satellite_arrays.tsv', ['array_id', 'chrom', 'start_0based', 'end'], [dict(array_id='Tst_A1', chrom='c1', start_0based=500, end=p9 + 100), dict(array_id='Tst_A2', chrom='c1', start_0based=pm, end=pm + 2200),
                                                                                  dict(array_id='Tst_A3', chrom='c1', start_0based=pi - 100, end=len(chr1) - 100)])
wr(S03 + '/03_array_consensus.tsv', ['array_id', 'monomer_class', 'consensus_sequence'], [dict(array_id='Tst_A2', monomer_class='C01', consensus_sequence=mono)])
ECOLS = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'segment_id', 'unit_bp', 'primitive_period_bp', 'primitive_motif', 'size_bin_legacy_v49', 'size_bin_design', 'evidence_label', 'label_reason', 'consensus_motif_1to6']
seg = [dict(genome='Tst', set='existing', array_id='Tst_A2', monomer_class='C01', chrom='c1', start0=pm, end=pm + 2200, segment_id='Tst_EVS0000001', unit_bp=220, primitive_period_bp=220, primitive_motif='', size_bin_legacy_v49='satellite',
            size_bin_design='satellite', evidence_label='monomer_satellite', label_reason='synthetic', consensus_motif_1to6='')]
wr(FK + '/evidence_segments.tsv', ECOLS, seg); wr(FK + '/evidence_classes.tsv', ECOLS, seg); seg_md5 = md5f(FK + '/evidence_segments.tsv')
# the step-03 copies of the monomer array (copy ids), for the copy-level parent links of the tracts (request of lane F5)
wr(S03 + '/03_monomer_copies.tsv', ['array_id', 'monomer_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'expected_period_bp', 'strand', 'monomer_class'],
   [dict(array_id='Tst_A2', monomer_id=f'Tst_A2_m{j + 1:04d}', chrom='c1', genomic_start_0based=pm + 220 * j, genomic_end=pm + 220 * (j + 1), expected_period_bp=220, strand='+', monomer_class='C01') for j in range(10)])
cmd = [CODE + '/e_seed_tracts.py', '--genome', 'Tst', '--set', f'existing={S03}', '--fork', FK, '--fasta', fa]
rc, out = run(cmd)
tr = rd(FK + '/e_tracts.tsv') if rc == 0 else []; nv = rd(FK + '/e_tracts_not_validated.tsv') if rc == 0 else []; sd = rd(FK + '/e_seeds.tsv') if rc == 0 else []; it = rd(FK + '/e_tracts_imperfect.tsv') if rc == 0 else []
want = {(a, b, m) for a, b, m, _ in ES.exact_tracts(chr1, 6)}; got = {(int(r['start0']), int(r['end']), r['motif']) for r in tr}
nvk = {(r['motif'], int(r['start0']), int(r['end']) - int(r['start0'])) for r in nv}
check('EW1c seed stage: e_tracts.tsv = the exact 1-6 bp scan (no row of a longer motif); the planted 7-, 8- and 9-bp tracts are rows of e_tracts_not_validated.tsv with scan_state NOT_VALIDATED, status NOT_TESTED and a reason, and are seeds',
      rc == 0 and got == want and max(int(r['period_bp']) for r in tr) <= 6 and {sizerule.canonical(m7), sizerule.canonical(m8), sizerule.canonical(m9)} == {r['motif'] for r in nv}
      and all(r['scan_state'] == 'NOT_VALIDATED' and r['evidence_status'] == 'NOT_TESTED' and 'not a statement that no E organisation exists' in r['status_reason'] and r['seed_id'] for r in nv)
      and {r['motif'] for r in sd if int(r['period_bp'] or 0) > 6} == {r['motif'] for r in nv}, out[-400:] if rc else f'{len(tr)} tracts 1-6 bp; not validated: {sorted(nvk)}')
ca = [r for r in tr if r['motif'] == 'AC' and pm <= int(r['start0']) < pm + 2200]
check('EW1c2 the (CA)35 nested in each of the 10 monomers of 220 bp is in the tract table (period 2, 70 bp, context = inside a satellite-size class segment); the monomer path (segment table) is untouched',
      len(ca) == 10 and all(70 <= int(r['bp']) <= 73 and r['period_bp'] == '2' and r['context'] == 'inside_class_segment_satellite_unit' and r['context_evidence_label'] == 'monomer_satellite' for r in ca) and md5f(FK + '/evidence_segments.tsv') == seg_md5,
      [(r['start0'], r['bp'], r['context']) for r in ca][:3])
pl = rd(FK + '/e_tract_parent_copies.tsv') if rc == 0 else []; plk = {r['feature_id']: r for r in pl}
check('CR5 copy-level parents (lane F5): every (CA)35 tract nested in a monomer names its step-03 copy (monomer_id), lies inside it at offset 75; a tract outside every copy (the 7-bp motif tract, the spacer tracts) has no row',
      len(pl) == 10 and all(plk.get(r['tract_id'], {}).get('monomer_id', '').startswith('Tst_A2_m') and plk[r['tract_id']]['feature_inside_copy'] == 'yes' and plk[r['tract_id']]['feature_start_offset_in_copy'] == '75'
                            and plk[r['tract_id']]['copy_unit_bp'] == '220' for r in ca) and len({r['monomer_id'] for r in pl}) == 10 and not any(r['tract_id'] in plk for r in nv), [(r['feature_id'], r['monomer_id'], r['feature_start_offset_in_copy']) for r in pl][:2])
neg = sum(1 for _ in range(200) for x in ES.exact_tracts(''.join(R.choice('ACGT') for _ in range(5000)), 9) if len(x[2]) >= 7)
check('EW1c3 NEG- 1 Mb of random sequence: no exact tract of a 7-9 bp motif (4 exact periods of 28-36 bp do not arise by chance)', neg == 0, f'{neg} tracts')
m_base = md5f(FK + '/e_tracts.tsv') if rc == 0 else ''
FK9 = TMP + '/fork9/Tst'; shutil.copytree(FK, FK9, ignore=shutil.ignore_patterns('_checkpoint', 'e_*'))
rc9, out9 = run([CODE + '/e_seed_tracts.py', '--genome', 'Tst', '--set', f'existing={S03}', '--fork', FK9, '--fasta', fa], SATCHAIN_E_MOTIF_MAX_BP='9')
tr9 = rd(FK9 + '/e_tracts.tsv') if rc9 == 0 else []; nv9 = rd(FK9 + '/e_tracts_not_validated.tsv') if rc9 == 0 else [{}]
check('EW1d with e_motif_max_bp = 9 the 7-9 bp tracts are in e_tracts.tsv (scanned range) and the not-validated table is empty; the 1-6 bp rows are the same',
      rc9 == 0 and not nv9 and {(r['start0'], r['end'], r['motif']) for r in tr9 if int(r['period_bp']) <= 6} == {(r['start0'], r['end'], r['motif']) for r in tr} and {r['motif'] for r in tr9 if int(r['period_bp']) > 6} == {r['motif'] for r in nv},
      out9[-300:] if rc9 else f'{len(tr9)} tracts, {sum(1 for r in tr9 if int(r["period_bp"]) > 6)} of 7-9 bp')
# the scan side of the accounting: seeds of 7-9 bp motifs are listed as not scanned (as e_compound_scan.py does), every other seed is inside a region
CPD = TMP + '/epath/compounds'
wr(CPD + '/Tst_regions.tsv', ['genome', 'motif', 'region', 'chrom', 'start0', 'end'], [dict(genome='Tst', motif=r['motif'], region=i, chrom=r['chrom'], start0=r['start0'], end=r['end']) for i, r in enumerate(sd) if int(r['period_bp']) <= 6])
wr(CPD + '/Tst_seeds_not_scanned.tsv', ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'seed_id', 'motif', 'period_bp', 'bp', 'seed_source', 'reason'],
   [dict(r, bp=int(r['end']) - int(r['start0']), reason='primitive motif longer than 6 bp (e_motif_max_bp / micro motif max of the size rule)') for r in sd if int(r['period_bp']) > 6])
rcg, outg = run([CODE + '/gates_layers.py', 'gseeds', '--tree', TMP, '--genome', 'Tst', '--fasta', fa, '--sets-root', TMP + '/s03_pristine'])
check('EW1e gate gseeds PASSES: every 1-6 bp tract is in a seed and found again by the independent re-scan with the same limit; the 7-9 bp seeds are accounted for as not scanned', rcg == 0 and 'gate gseeds: PASS' in outg,
      '\n'.join(l for l in outg.split('\n') if l.startswith('FAIL'))[:500] or outg[-300:])

# ------------------------------------------------------------------------------------------------ EW2
fl, fr = rseq(30), rseq(30)
c1 = ES.imperfect_chains(fl + 'CA' * 7 + fr, 6)[0]; s2 = fl + 'CACACACGCACACACACA' + fr; c2 = ES.imperfect_chains(s2, 6)[0]; s3 = fl + 'CACACACACCACACACACA' + fr; c3 = ES.imperfect_chains(s3, 6)[0]
s4 = fl + 'CAG' * 6 + 'CA' + fr; c4 = ES.imperfect_chains(s4, 6)[0]
d2 = ES.describe_chain(s2, c2[0]) if c2 else {}; d3 = ES.describe_chain(s3, c3[0]) if c3 else {}; d4 = ES.describe_chain(s4, c4[0]) if c4 else {}
check('EW2a hand cases: (CA)7 exact = one run, identity 1; one substitution = ONE candidate (2 exact runs, 1 mismatch, no indel, in phase); one inserted base = ONE candidate with a phase shift (an odd span does not reject it); '
      'a terminal partial copy is in phase with a non-zero modulo',
      len(c1) == 1 and c1[0]['n_anchor'] == 1 and c1[0]['identity'] == 1.0 and len(c2) == 1 and c2[0]['motif'] == 'AC' and c2[0]['n_anchor'] == 2 and d2.get('mismatch_count') == 1 and d2.get('insertion_bp') == 0 and d2.get('deletion_bp') == 0
      and d2.get('phase_state', '').startswith('in_phase') and len(c3) == 1 and d3.get('mismatch_count') == 0 and d3.get('insertion_bp') + d3.get('deletion_bp') == 1 and d3.get('phase_state') == 'phase_shift_by_indel'
      and len(c4) == 1 and c4[0]['motif'] == sizerule.canonical('CAG') and d4.get('phase_state') == 'in_phase_terminal_partial_copy', (c1, c2, d2, c3, d3, c4, d4))
ctl = ES.imperfect_controls(6); val = ES.imperfect_validation(ctl); ok_cell = ES.imperfect_cell_ok(ctl)
P = lambda f: [r for r in ctl if r['control'] == 'POS' and f(r)]
perfect = P(lambda r: r['kind'] in ('perfect', 'terminal_partial_copy')); one40 = P(lambda r: r['span_class'] == 'span 40-80 bp' and r['kind'] in ('one_substitution', 'one_insertion', 'one_deletion'))
negr = [r for r in ctl if r['control'] != 'POS']
print('  imperfect detector, recovered / 20 per cell (period 1..6):')
for kind in ('perfect', 'one_substitution', 'one_insertion', 'one_deletion', 'three_separated_substitutions', 'distributed_substitutions', 'terminal_partial_copy'):
    for cls in ('span at the minimum (12-19 bp or 4 periods)', 'span 20-39 bp', 'span 40-80 bp'):
        x = P(lambda r: r['kind'] == kind and r['span_class'] == cls)
        if x: print(f'    {kind:32s} {cls:44s} ' + ' '.join(f"{r['recovered']:2d}" for r in sorted(x, key=lambda r: r['period_bp'])))
print('    NEG- windows with a candidate / 1000: ' + '; '.join(f"{r['control']} p{r['period_bp']}: {r['recovered']}" for r in negr))
print(f'  all cells: {val["validation"]} ({val["text"]}); cells (period, span class) whose every kind passes: {sum(ok_cell.values())} of {len(ok_cell)}')
check('EW2b planted controls, per cell: perfect tracts and terminal partial copies >= 0.80 in every cell; tracts of 40-80 bp with one substitution / insertion / deletion >= 0.80 in every cell of periods 1-6, and never split in two; '
      'NEG- random sequence <= 0.05 of the 100-bp windows in every period; the cells at the 12-bp minimum with a change do NOT all pass, so the whole grid is not VALIDATED and those candidates stay candidates',
      all(r['rate'] >= 0.8 for r in perfect) and all(r['rate'] >= 0.8 and r['split_in_two'] == 0 for r in one40) and all(r['rate'] <= 0.05 for r in negr) and val['validation'] == 'FAILED_VALIDATION' and any(ok_cell.values()) and not all(ok_cell.values()),
      f"weakest perfect {min(r['rate'] for r in perfect)}, weakest 40-80 bp one change {min(r['rate'] for r in one40)}, worst NEG- {max(r['rate'] for r in negr)}")
row = [r for r in it if pi - 5 <= int(r['start0']) <= pi + 5]
check('EW2c seed stage: the planted (CA)n with one substitution is ONE row of e_tracts_imperfect.tsv (category IMPERFECT_TRACT_CANDIDATE or SUPPORTED_IMPERFECT_TRACT, 1 mismatch, in phase) that names the 2 exact tracts inside it; '
      'every exact tract is also there as EXACT_TRACT with its id; the default seeds hold no imperfect source',
      len(row) == 1 and row[0]['tract_category'] in ('IMPERFECT_TRACT_CANDIDATE', 'SUPPORTED_IMPERFECT_TRACT') and row[0]['mismatch_count'] == '1' and row[0]['n_exact_tracts_inside'] == '2' and row[0]['exact_tract_ids'].count('Tst_T_') == 2
      and row[0]['primitive_period_bp'] == '2' and row[0]['call_method'] == ES.IMPERFECT_METHOD and row[0]['evidence_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL')
      and sum(1 for r in it if r['tract_category'] == 'EXACT_TRACT' and int(r['primitive_period_bp']) <= 6) >= len(tr) - 2 and not any('imperfect_tract' in r['seed_source'] for r in sd) and os.path.exists(FK + '/e_tracts_imperfect_controls.tsv'),
      out[-300:] if rc else [(r['start0'], r['end'], r['tract_category'], r['mismatch_count'], r['n_exact_tracts_inside']) for r in row])
FKI = TMP + '/forkI/Tst'; shutil.copytree(FK, FKI, ignore=shutil.ignore_patterns('_checkpoint', 'e_*'))
rci, outi = run([CODE + '/e_seed_tracts.py', '--genome', 'Tst', '--set', f'existing={S03}', '--fork', FKI, '--fasta', fa], SATCHAIN_E_IMPERFECT_SEEDS='1')
sdi = rd(FKI + '/e_seeds.tsv') if rci == 0 else []
check('EW2d settings e_imperfect_seeds = 1: imperfect candidates become a seed source (flagged in seed_source); e_tracts.tsv is byte-identical either way (the exact table is never changed by the imperfect scan)',
      rci == 0 and any('imperfect_tract' in r['seed_source'] for r in sdi) and md5f(FKI + '/e_tracts.tsv') == m_base, outi[-300:] if rci else sorted({r['seed_source'] for r in sdi}))

# ------------------------------------------------------------------------------------------------ EW3: period 1 through the scanner's own code
sav = sys.argv; sys.argv = [sys.argv[0], 'functions']
import e_compound_scan as S
sys.argv = sav
def scan(seq, motif):
    p = len(motif); rots = {motif[i:] + motif[:i] for i in range(p)}; rc_ = S.sq.rc(motif); rr = {rc_[i:] + rc_[:i] for i in range(p)}; POINT = max(4, p + 1)
    tr_, cand, jx, bl = S.run_breaks(seq, p, rots, rr, max(12, 4 * p)); ints = []
    for b, (blk, bnd) in enumerate(bl):
        for x, y in zip(blk, blk[1:]):
            if POINT < y[0] - x[1] <= S.LONG: ints.append((b, x[1], y[0], seq[x[1]:y[0]]))
    return bl, ints, sum(len(b[1]) for b in bl)
r3 = random.Random(7); res3 = []
def noA(n, base): return ''.join(r3.choice('ACGT'.replace(base, '')) for _ in range(n))
for base in ('A', 'C'):
    for jit, elen, ncopy in ((0, 20, 10), (4, 20, 10), (8, 20, 10), (4, 12, 6), (4, 35, 20)):      # tract-length jitter (bases), E length, copies
        hits = 0
        for rep in range(10):
            E = noA(elen, base); seq = rseq(300) + base * 20
            for c in range(ncopy): seq += ''.join(r3.choice('ACGT'.replace(ch, '')) if r3.random() < 0.02 else ch for ch in E) + base * (24 + r3.randint(-jit, jit))      # tracts of 16-32 bp: all above the 12-bp exact minimum
            seq += rseq(300); bl, ints, nb = scan(seq, base)
            fams = S.cluster([q for _, _, _, q in ints], 3) if len(ints) >= 3 else []
            big = max((len(f[1]) for f in fams), default=0); oneblock = len({ints[i][0] for i in fams[0][1]}) == 1 if fams else False
            hits += big >= 0.8 * ncopy and oneblock
        res3.append((base, jit, elen, ncopy, hits))
S.rng.seed(11); neg_b = 0
for body in (60, 100, 160, 195): neg_b += scan(S.synthetic_monomer_array('A', body, random.Random(body)), 'A')[2]
tails = rseq(400) + ''.join('A' * r3.randint(14, 30) + ''.join(r3.choice('CGT') for _ in range(r3.randint(80, 200))) for _ in range(30)) + rseq(400)      # TE-like poly(A) tails: unrelated sequence between isolated tracts
bl, ints, nb = scan(tails, 'A'); tfam = S.cluster([q for _, _, _, q in ints], 3) if len(ints) >= 3 else []
print('  period-1 modules (base, tract jitter bp, E length, copies): arrays of 10 with the planted E family recovered in one block: ' + '; '.join(f'{b} jitter {j} E {e} n {n}: {h}/10' for b, j, e, n, h in res3))
check('EW3a period 1 stays in the scan: poly(A)-E-poly(A) and poly(C)-E-poly(C) modules with regular and irregular tract lengths, short and long E, 6 to 20 copies: the planted E is one element family in one block in >= 8 of 10 arrays of every '
      'condition; NEG- monomers with one (A)n per copy: 0 module boundaries; NEG- isolated poly(A) tails between unrelated sequence: no element and no boundary',
      all(h >= 8 for *_, h in res3) and neg_b == 0 and not tfam and nb == 0, f'weakest condition {min(h for *_, h in res3)}/10; NEG- monomer boundaries {neg_b}; NEG- tails: {len(ints)} interruptions, {len(tfam)} families, {nb} boundaries')

bad = [n for n, ok in RES if not ok]
print(f'\n{len(RES) - len(bad)} of {len(RES)} tests passed in {time.time() - T0:.0f} s' + (f'; FAILED: {bad}' if bad else '') + (f'; folder kept: {TMP}' if KEEP else ''))
if not KEEP: shutil.rmtree(TMP, ignore_errors=True)
sys.exit(1 if bad else 0)
