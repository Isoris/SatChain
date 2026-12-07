#!/usr/bin/env python3
"""test_seed_build.py (2026-12-04, lane WL45 L09; author decision WL45.SEEDS.TARGETED_S03): code/seed_build.py (stage seeds_build).
  A  synthetic cases, expected rows written by hand: thresholds at their bounds, N in the unit, the 1-6 bp motif share, containment
     (two arrays of one table, main + new table, partial overlap, another chromosome), the per-array same-unit rule, the unit_bp
     bounds and their order after the same-unit rule, stretch_seq, LF line ends, same bytes on a second call, the [seed_build] keys.
  B  the rekeyseeds command of stage_tools (stage seeds_rekey) gives a stretch inside two arrays to the SMALLEST one only: the
     behaviour is recorded here as it is (the command is not changed; it is superseded for new runs by stage seeds_build).
  C  wiring: stage seeds_build has a unit only for a genome with seeds_detector, seeds_rekey only with seeds_source, none of the
     first for config/genomes_v102.toml; step 03 of a genome with seeds_detector gets its seed table from seeds_build.
  D  real inputs (SKIP with the reason when a file is absent or is not the file of 4 Dec 2026):
     v4.9 inputs -> the v4.9 seed tables byte for byte (md5 of lane WL45 L08; the input of record after CRLF removal);
     inputs of the cfg L run of 3 Dec 2026 -> the fresh tables of lane WL45 L08 (md5).
Writes only a temporary folder. Paths of part D: SATCHAIN_TEST_V49_TREE, SATCHAIN_TEST_CFGL_RUN, SATCHAIN_TEST_L08 replace the defaults.
usage: python -B -X utf8 tests/test_seed_build.py     (exit 0 = every line PASS or SKIP)"""
import sys, os, csv, gzip, hashlib, shutil, tempfile, tomllib, types
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
import seed_build as SB, stage_tools as ST
FAILS = []; SKIPS = []
def check(name, ok, txt=''):
    print(f'{"PASS" if ok else "FAIL"}  {name}  {txt}', flush=True)
    if not ok: FAILS.append(name)
def skip(name, why):
    print(f'SKIP  {name}  {why}', flush=True); SKIPS.append(name)
TMP = tempfile.mkdtemp(prefix='seed_build_')
md5 = lambda p: hashlib.md5(open(p, 'rb').read()).hexdigest()
SETTINGS = tomllib.load(open(os.path.join(ROOT, 'config', 'settings.toml'), 'rb'))
P = SB.params_from(SETTINGS.get('seed_build'))

# ---------------------------------------------------------------------------------------------------------------- the [seed_build] keys
RECORD = dict(min_primitive_bp=10, min_copies=5, min_stretch_bp=300, min_adj_copy_identity=80, motif_max_bp=6, max_motif_share=0.85, dedup_length_tolerance=0.05,
              dedup_min_circular_identity=85, unit_bp_min=10, unit_bp_max=99, stretch_seq_max_bp=3000)
check('A01 settings.toml [seed_build] holds the values of the builder of 21 Nov 2026', P == RECORD, str({k: (P.get(k), v) for k, v in RECORD.items() if P.get(k) != v}))
def raises(f, exc):
    try: f()
    except exc: return True
    except Exception: return False
    return False
check('A02 NEG a missing key raises', raises(lambda: SB.params_from({k: v for k, v in RECORD.items() if k != 'min_copies'}), KeyError))
check('A03 NEG an unknown key raises', raises(lambda: SB.params_from(dict(RECORD, min_copy=5)), KeyError))
check('A04 NEG no section raises', raises(lambda: SB.params_from(None), KeyError))
check('A05 NEG a text value raises', raises(lambda: SB.params_from(dict(RECORD, unit_bp_max='99')), ValueError))

# ---------------------------------------------------------------------------------------------------------------- synthetic inputs
# units written by hand; no random step in this test
U20 = 'ACGTTGCAAGCTTAGGCATC'                      # 20 bp
U20_ROT = U20[7:] + U20[:7]                       # the same unit from another start: circular identity 100 %
U20_2MM = 'ACGTTGCAAGCTTAGGCAGG'                  # 2 substitutions at the end: 90 %
U20_5MM = 'TCGTAGCATGCTAAGGGATC'                  # 5 substitutions spread over the unit: below 85 %
U21 = U20 + 'A'                                   # 21 bp, 1 bp longer: within 5 % of 20 (1 <= 1.0)
U22 = U20 + 'AT'                                  # 22 bp: 2 > 0.05 x 20, outside the length tolerance although the sequence is close
V20 = 'TTGACCGATAGGCTCAATGC'                      # another 20-bp unit
AC12 = 'ACACACACACAC'                             # 2-bp motif
M5x4 = 'ACGTT' * 4                                # 5-bp motif
M6x3 = 'ACGTTG' * 3                               # 6-bp motif
M7x3 = 'ACGTTGC' * 3                              # 7-bp motif: outside the 1-6 bp test
UN = 'ACGTTGCAAGNTTAGGCATC'                       # N in the unit
U10 = 'ACGTTGCAAG'; U9 = 'ACGTTGCAA'
W99 = ('ACGTTGCAAGCTTAGGCATCTTGACCGATAGGCTCAATGCGGATCCTTAGCAAGTCCGATTACGGCTAACGTAGCTTCAAGGTCCATGCAAGTCTAGGACTT' + 'A' * 20)[:99]   # 99 bp
W100 = W99 + 'G'                                  # 100 bp, the 99-bp unit plus one base
X100 = ('GGCATTCGATCCGATAGCTAAGCTTCGGATACCGTAGCATCGGATTACGCTAGGCTAACGGTCATGCAAGGCTTACGATCGGATCAAGCTTGCATGCCGAT' + 'C' * 10)[:100]   # another 100-bp unit
for name, u, n in (('U20', U20, 20), ('V20', V20, 20), ('U21', U21, 21), ('U22', U22, 22), ('W99', W99, 99), ('W100', W100, 100), ('X100', X100, 100), ('M7x3', M7x3, 21)):
    assert len(u) == n and SB.motif_share(u, 6) < 0.85, name
check('A06 identity of the hand-made units', SB.circular_identity(U20_ROT, U20) == 100 and SB.circular_identity(U20_2MM, U20) == 90 and SB.circular_identity(U20_5MM, U20) < 85
      and SB.circular_identity(V20, U20) < 85 and SB.circular_identity(U22, U20) >= 85 and SB.circular_identity(W99, W100) >= 85 and SB.circular_identity(X100, W100) < 85,
      f'rot {SB.circular_identity(U20_ROT, U20):.0f}, 2 mm {SB.circular_identity(U20_2MM, U20):.0f}, 5 mm {SB.circular_identity(U20_5MM, U20):.0f}, other {SB.circular_identity(V20, U20):.0f}, 22 bp {SB.circular_identity(U22, U20):.0f}')
check('A07 motif share: 2-, 5-, 6-bp motifs = 1.0, the 7-bp motif below the bound', SB.motif_share(AC12, 6) == 1.0 and SB.motif_share(M5x4, 6) == 1.0 and SB.motif_share(M6x3, 6) == 1.0 and SB.motif_share(M7x3, 6) < 0.85
      and SB.motif_share(M7x3, 7) == 1.0, f'7-bp motif at 1-6 bp: {SB.motif_share(M7x3, 6):.2f}')

ACOLS = ['array_id', 'chrom', 'start_0based', 'end', 'array_length_bp', 'period_mode_bp']
DCOLS = ['chrom', 'start', 'end', 'length', 'period_bp', 'primitive_bp', 'unit_class', 'copies', 'lag_identity', 'adj_copy_identity', 'bin_frac_mean', 'tandem_bins', 'entropy_mean', 'entropy_min', 'unit']
N = [0]
def case(sat, new, det, fasta=None):
    """sat / new = [(id, chrom, start, end)]; det = [(chrom, start, end, primitive_bp, copies, adj identity, unit)] (length = end - start unless an 8th value is given)"""
    N[0] += 1; d = f'{TMP}/c{N[0]}'; os.makedirs(d)
    for name, rows in (('sat', sat), ('new', new)):
        with open(f'{d}/{name}.tsv', 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(ACOLS); w.writerows([[a, c, s, e, e - s, 20] for a, c, s, e in rows])
    with gzip.open(f'{d}/det.tsv.gz', 'wt', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(DCOLS)
        for r in det:
            c, s, e, pb, cp, adj, u = r[:7]; ln = r[7] if len(r) > 7 else e - s
            w.writerow([c, s, e, ln, pb, pb, 'mini_10-99', cp, '0.9', adj, '0.5', 5, '3.5', '3.0', u])
    rows, n = SB.build(f'{d}/det.tsv.gz', [f'{d}/sat.tsv', f'{d}/new.tsv'], P)
    return d, rows, n
row = lambda aid, u, c, s, e: (aid, u, len(u), c, s, e, e - s)
OK = (10, '6.0', '90.0')                         # primitive_bp, copies, adjacent-copy identity of a stretch that passes

# ---- thresholds at their bounds (one array, units that differ so the same-unit rule keeps all)
S1 = ('S1', 'chrA', 1000, 9000)
d, rows, n = case([S1], [], [('chrA', 1000, 1400, 10, '5.0', '80.0', U20, 300),        # every field AT its bound: kept
                             ('chrA', 1500, 1900, 9, '6.0', '90.0', V20),            # primitive_bp 9
                             ('chrA', 2000, 2400, 10, '4.9', '90.0', V20),           # copies 4.9
                             ('chrA', 2500, 2900, 10, '6.0', '90.0', V20, 299),      # length 299
                             ('chrA', 3000, 3400, 10, '6.0', '79.9', V20),           # identity 79.9
                             ('chrA', 3500, 3900, 10, 'NA', '90.0', V20)])           # non-numeric
check('A10 thresholds: the stretch at every bound is kept, each stretch one step below a bound is dropped', rows == [row('S1', U20, 'chrA', 1000, 1400)] and n['dropped_thresholds'] == 4 and n['dropped_non_numeric'] == 1, str(rows))

# ---- N in the unit, motif share
d, rows, n = case([S1], [], [('chrA', 1000, 1400) + OK + (UN,), ('chrA', 1500, 1900) + OK + (AC12,), ('chrA', 2000, 2400) + OK + (M5x4,), ('chrA', 2500, 2900) + OK + (M6x3,),
                             ('chrA', 3000, 3400) + OK + (M7x3,), ('chrA', 3500, 3900) + OK + (U20.lower(),)])
check('A11 N in the unit: dropped', n['dropped_N_in_unit'] == 1 and not any('N' in r[1] for r in rows))
check('A12 units that are a 2-, 5- or 6-bp motif: dropped; the 7-bp motif stays (the test covers 1-6 bp)', n['dropped_motif_share'] == 3 and row('S1', M7x3, 'chrA', 3000, 3400) in rows and len(rows) == 2, str([r[1] for r in rows]))
check('A13 a lower-case unit is written in upper case', row('S1', U20, 'chrA', 3500, 3900) in rows)

# ---- containment
S2 = ('S2', 'chrA', 4000, 12000); N1 = ('N1', 'chrA', 2000, 3000); NB = ('NB', 'chrB', 1000, 9000)
d, rows, n = case([S1, S2], [N1, NB], [('chrA', 2100, 2500) + OK + (U20,),            # inside S1 (main) and N1 (new): two rows
                                       ('chrA', 5000, 5400) + OK + (V20,),            # inside S1 and S2 (two arrays of ONE table): two rows
                                       ('chrA', 8800, 9200) + OK + (U20_5MM,),        # crosses the end of S1, inside S2: S2 only
                                       ('chrA', 11800, 12200) + OK + (U22,),          # crosses the end of S2: no row
                                       ('chrA', 1000, 1400) + OK + (M7x3,),           # starts AT the start of S1: inside
                                       ('chrA', 11600, 12000) + OK + (W99,),          # ends AT the end of S2: inside
                                       ('chrC', 2100, 2500) + OK + (U20,),            # chromosome without an array: no row
                                       ('chrB', 2100, 2500) + OK + (U20,)])           # chrB coordinates like N1 of chrA: NB only
by = {}
for r in rows: by.setdefault(r[0], []).append(r)
check('A20 a stretch inside a main-set array and a new-set array is a seed of BOTH', row('S1', U20, 'chrA', 2100, 2500) in rows and row('N1', U20, 'chrA', 2100, 2500) in rows)
check('A21 a stretch inside two arrays of one table is a seed of both', row('S1', V20, 'chrA', 5000, 5400) in rows and row('S2', V20, 'chrA', 5000, 5400) in rows)
check('A22 partial overlap gives no row; the containing array still gets it', [r[0] for r in rows if r[1] == U20_5MM] == ['S2'] and not any(r[1] == U22 for r in rows))
check('A23 a stretch that starts or ends exactly at the array bound is inside', row('S1', M7x3, 'chrA', 1000, 1400) in rows and row('S2', W99, 'chrA', 11600, 12000) in rows)
check('A24 the chromosome counts: no row from a chromosome without array, chrB row on the chrB array only', [r for r in rows if r[3] == 'chrB'] == [row('NB', U20, 'chrB', 2100, 2500)] and not any(r[3] == 'chrC' for r in rows))
check('A25 counts: 2 stretches in two arrays, 4 in one, 2 in none; 8 rows', n['stretches_in_two_or_more_arrays'] == 2 and n['stretches_in_one_array'] == 4 and n['stretches_in_no_array'] == 2 and len(rows) == 8, str(dict(n)))
check('A26 order: arrays as the detector table first reaches them (one stretch in two arrays: the array that starts first); within an array longest stretch first, then the unit descending',
      [r[0] for r in rows] == ['S1', 'S1', 'S1', 'N1', 'S2', 'S2', 'S2', 'NB'] and [r[1] for r in by['S1']] == [V20, M7x3, U20] and [r[1] for r in by['S2']] == [V20, U20_5MM, W99], str([(r[0], r[1][:6]) for r in rows]))

# ---- one unit once per array
d, rows, n = case([S1, ('S3', 'chrA', 20000, 30000)], [], [('chrA', 1000, 1500) + OK + (U20,),          # 500 bp: kept (longest)
                                                           ('chrA', 2000, 2450) + OK + (U20_ROT,),      # the same unit from another start: dropped
                                                           ('chrA', 3000, 3440) + OK + (U20_2MM,),      # 90 %: dropped
                                                           ('chrA', 4000, 4430) + OK + (U20_5MM,),      # below 85 %: kept
                                                           ('chrA', 5000, 5420) + OK + (U22,),          # close sequence, length outside 5 %: kept
                                                           ('chrA', 6000, 6410) + OK + (U21,),          # 21 bp against 20 (within 5 %), close sequence: dropped
                                                           ('chrA', 7000, 7400) + OK + (V20,),          # another unit: kept
                                                           ('chrA', 21000, 21400) + OK + (U20_ROT,)])   # the unit dropped in S1 is the only one of S3: kept there
check('A30 same-unit rule: rotation, 90 % copy and 21-bp copy dropped; < 85 % copy, 22-bp unit and another unit kept (longest stretch first)',
      [r for r in rows if r[0] == 'S1'] == [row('S1', U20, 'chrA', 1000, 1500), row('S1', U20_5MM, 'chrA', 4000, 4430), row('S1', U22, 'chrA', 5000, 5420), row('S1', V20, 'chrA', 7000, 7400)]
      and n['dropped_same_unit_in_array'] == 3, str([(r[1], r[6]) for r in rows]))
check('A31 the rule is per array: the same unit is a seed of another array', row('S3', U20_ROT, 'chrA', 21000, 21400) in rows)
d, rows, n = case([S1], [], [('chrA', 1000, 1400) + OK + (U20_ROT,), ('chrA', 2000, 2400) + OK + (U20,)])
check('A32 equal stretch length: the unit later in the alphabet is kept (descending sort on the unit)', [r[1] for r in rows] == [max(U20, U20_ROT)], str([r[1] for r in rows]))

# ---- unit_bp bounds, their order after the same-unit rule, stretch_seq, bytes
SEQ = ''.join('ACGT'[(i * i + 3 * i // 7) % 4] for i in range(12000))      # chrA: a fixed sequence, no random step
def fasta(d):
    with open(f'{d}/g.fa', 'w', newline='\n') as fh:
        fh.write('>chrA\n' + ''.join(SEQ[i:i + 60].lower() + '\n' for i in range(0, len(SEQ), 60)))
    with open(f'{d}/g.fa.fai', 'w', newline='\n') as fh: fh.write(f'chrA\t{len(SEQ)}\t6\t60\t61\n')
    return f'{d}/g.fa'
DET = [('chrA', 1000, 1400) + OK + (U10,),            # 10 bp: written
       ('chrA', 1500, 1900) + OK + (U9,),             # 9 bp (the detector column says 10): not written
       ('chrA', 2000, 2600) + OK + (W100,),           # 100 bp, 600-bp stretch: kept by the same-unit rule, not written (> 99)
       ('chrA', 3000, 3500) + OK + (W99,),            # 99 bp, close to the 100-bp unit and shorter stretch: dropped by the same-unit rule BEFORE the bounds
       ('chrA', 4000, 8000) + OK + (V20,),            # 4,000-bp stretch: stretch_seq = its first 3,000 bp
       ('chrA', 8100, 8500) + OK + (X100,)]           # another 100-bp unit: not written
d, rows, n = case([S1], [], DET); fa = fasta(d); k = SB.write_v2(rows, fa, f'{d}/v2.tsv', P); SB.write_all_units(rows, f'{d}/all.tsv')
raw = open(f'{d}/v2.tsv', 'rb').read(); v2 = [l.split('\t') for l in raw.decode().split('\n')]
check('A40 unit_bp bounds: 10 bp written; 9 bp and 100 bp not', k == 2 and [r[1] for r in v2[1:3]] == [V20, U10], str([r[1] for r in v2[1:-1]]))
check('A41 the bounds come AFTER the same-unit rule: the 99-bp unit removed by a 100-bp unit is not written', W99 not in [r[1] for r in rows] and W100 in [r[1] for r in rows] and W99 not in raw.decode())
check('A42 header and columns of the seeds_v2 layout', v2[0] == ['array_id', 'unit', 'unit_bp', 'chrom', 'stretch_start', 'stretch_end', 'stretch_bp', 'stretch_seq'] and v2[1][:7] == ['S1', V20, '20', 'chrA', '4000', '8000', '4000'])
check('A43 stretch_seq: at most 3,000 bp, upper case, the FASTA at the stretch', v2[1][7] == SEQ[4000:7000] and v2[2][7] == SEQ[1000:1400])
check('A44 LF line ends, one final newline', b'\r' not in raw and raw.endswith(b'\n') and not raw.endswith(b'\n\n') and len(v2) == 4)
all_ = open(f'{d}/all.tsv', 'rb').read().decode().split('\n')
check('A45 --out-all-units table: every kept unit (stretch 4,000, 600, then three of 400 bp by unit descending), no sequence column', all_[0].split('\t') == SB.COLS_ALL and [l.split('\t')[2] for l in all_[1:-1]] == ['20', '100', '100', '10', '9'], str([l.split('\t')[2] for l in all_[1:-1]]))
rows2, _ = SB.build(f'{d}/det.tsv.gz', [f'{d}/sat.tsv', f'{d}/new.tsv'], P); SB.write_v2(rows2, fa, f'{d}/v2_again.tsv', P)
check('A46 a second call writes the same bytes', open(f'{d}/v2_again.tsv', 'rb').read() == raw)
P2 = dict(P, unit_bp_max=100, stretch_seq_max_bp=50); SB.write_v2(rows, fa, f'{d}/v2_p2.tsv', P2); t = [l.split('\t') for l in open(f'{d}/v2_p2.tsv').read().split('\n')[1:-1]]
check('A47 the thresholds are read from the parameters (unit_bp_max 100, stretch_seq_max_bp 50)', [r[2] for r in t] == ['20', '100', '100', '10'] and all(len(r[7]) == 50 for r in t), str([(r[2], len(r[7])) for r in t]))
check('A48 NEG a table without the detector columns raises', raises(lambda: SB.build(f'{d}/sat.tsv', [f'{d}/sat.tsv', f'{d}/new.tsv'], P), ValueError))
shutil.copy(f'{d}/v2.tsv', f'{d}/g2.fa')
check('A49 NEG a FASTA without .fai raises', raises(lambda: SB.write_v2(rows, f'{d}/g2.fa', f'{d}/x.tsv', P), FileNotFoundError) and not os.path.exists(f'{d}/x.tsv'))

# ---------------------------------------------------------------------------------------------------------------- A5x the three rules EXACTLY at their bound
# 2026-12-04, lane WL45 L13 (condition C2 of the verifier of stage seeds_build, lane L12): a comparison written > for >= (or < for <=) at one
# of these three bounds was caught only by the real tables of part D, which is skipped when its inputs are absent. Units written by hand;
# each expectation follows from the rule text of the module, and the precondition (the unit IS at the bound) is a check of its own.
MS85 = 'A' * 18 + 'CGT'                           # 21 bp; 17 of the 20 positions equal the next base: share 17 / 20 = 0.85 exactly
MS83 = 'A' * 17 + 'CGTC'                          # 21 bp; best share 15 / 18 (3-bp lag) = 0.833: below the bound
U20_3MM = 'ACGATGCAAGCATAGGCTTC'                  # U20 with 3 substitutions (positions 4, 12, 18): 17 / 20 = 85 % exactly
U20_4MM = 'ACGATGCTAGCATAGGCTTC'                  # U20 with 4 substitutions: 80 %
K40 = U20 + V20                                   # 40 bp; 5 % of 40 = 2 bp exactly
K42 = K40 + 'AT'                                  # 42 bp: 2 bp longer = AT the length tolerance
K43 = K40 + 'ATG'                                 # 43 bp: 3 bp longer = outside it (the sequence stays close)
check('A50 precondition: motif share of the hand-made units is exactly 0.85 and below', SB.motif_share(MS85, 6) == 0.85 == P['max_motif_share'] and 0.80 < SB.motif_share(MS83, 6) < 0.85, f'{SB.motif_share(MS85, 6)!r} {SB.motif_share(MS83, 6)!r}')
check('A51 precondition: circular identity exactly 85 and exactly 80; the two longer units are close in sequence', SB.circular_identity(U20_3MM, U20) == 85 == P['dedup_min_circular_identity']
      and SB.circular_identity(U20_4MM, U20) == 80 and SB.circular_identity(K42, K40) >= 85 and SB.circular_identity(K43, K40) >= 85, f'{SB.circular_identity(U20_3MM, U20)!r} {SB.circular_identity(U20_4MM, U20)!r}')
check('A52 precondition: 2 bp is exactly the length tolerance of a 40-bp unit, 3 bp is above it', abs(len(K42) - len(K40)) == P['dedup_length_tolerance'] * len(K40) and abs(len(K43) - len(K40)) > P['dedup_length_tolerance'] * len(K40)
      and all(SB.motif_share(u, 6) < 0.85 for u in (K40, K42, K43, U20_3MM, U20_4MM)))
d, rows, n = case([S1], [], [('chrA', 1000, 1400) + OK + (MS85,), ('chrA', 2000, 2400) + OK + (MS83,)])
check('A53 motif share EXACTLY 0.85: dropped (rule: kept only when the share is < the bound); 0.833: kept', rows == [row('S1', MS83, 'chrA', 2000, 2400)] and n['dropped_motif_share'] == 1, str([r[1] for r in rows]))
d, rows, n = case([S1], [], [('chrA', 1000, 1500) + OK + (U20,), ('chrA', 2000, 2450) + OK + (U20_3MM,), ('chrA', 3000, 3440) + OK + (U20_4MM,)])
check('A54 circular identity EXACTLY 85 % to a kept unit: dropped (rule: same unit when identity >= the bound); 80 %: kept', [r[1] for r in rows] == [U20, U20_4MM] and n['dropped_same_unit_in_array'] == 1, str([r[1] for r in rows]))
d, rows, n = case([S1], [], [('chrA', 1000, 1500) + OK + (K40,), ('chrA', 2000, 2450) + OK + (K42,), ('chrA', 3000, 3440) + OK + (K43,)])
check('A55 length difference EXACTLY 5 % of the kept unit: dropped (rule: same unit when the difference is <= the tolerance); 3 bp of 40: kept', [r[1] for r in rows] == [K40, K43] and n['dropped_same_unit_in_array'] == 1, str([len(r[1]) for r in rows]))
d, rows, n = case([S1], [], [('chrA', 1000, 1500) + OK + (U20,), ('chrA', 2000, 2450) + OK + (U21,)])
check('A56 21 bp against a kept 20-bp unit (1 bp = exactly 5 % of 20): dropped', [r[1] for r in rows] == [U20] and abs(len(U21) - len(U20)) == P['dedup_length_tolerance'] * len(U20), str([len(r[1]) for r in rows]))

# ---- condition C3: values of [seed_build] that are refused
NAN, INF = float('nan'), float('inf')
check('A60 NEG nan raises ValueError (whole-number key and fraction key)', raises(lambda: SB.params_from(dict(RECORD, min_stretch_bp=NAN)), ValueError) and raises(lambda: SB.params_from(dict(RECORD, max_motif_share=NAN)), ValueError))
check('A61 NEG inf and -inf raise ValueError, not OverflowError', all(raises(lambda v=v, k=k: SB.params_from(dict(RECORD, **{k: v})), ValueError) for v in (INF, -INF) for k in ('unit_bp_max', 'min_copies', 'dedup_min_circular_identity')))
BADV = dict(min_primitive_bp=0, min_copies=0, min_stretch_bp=0, min_adj_copy_identity=100.5, motif_max_bp=0, max_motif_share=1.01, dedup_length_tolerance=-0.01, dedup_min_circular_identity=101, unit_bp_min=0, stretch_seq_max_bp=0)
bad_ok = {k: raises(lambda k=k, v=v: SB.params_from(dict(RECORD, **{k: v})), ValueError) for k, v in BADV.items()}
check('A62 NEG a value outside its range raises (one key at a time)', all(bad_ok.values()), str([k for k, v in bad_ok.items() if not v]))
check('A63 NEG negative values and a share of 0 raise', all(raises(lambda k=k, v=v: SB.params_from(dict(RECORD, **{k: v})), ValueError) for k, v in (('min_adj_copy_identity', -1), ('max_motif_share', 0), ('dedup_length_tolerance', 1.5), ('unit_bp_max', -5))))
EDGE = dict(RECORD, min_adj_copy_identity=100, max_motif_share=1, dedup_length_tolerance=0, dedup_min_circular_identity=100, min_primitive_bp=1, unit_bp_min=1, unit_bp_max=1)
check('A64 POS the ends of each range are accepted; the values of record are accepted', SB.params_from(EDGE)['max_motif_share'] == 1.0 and SB.params_from(RECORD) == P)
check('A65 NEG unit_bp_min above unit_bp_max raises; a boolean raises', raises(lambda: SB.params_from(dict(RECORD, unit_bp_min=100)), ValueError) and raises(lambda: SB.params_from(dict(RECORD, min_copies=True)), ValueError))

# ---------------------------------------------------------------------------------------------------------------- B rekeyseeds as it is
d, rows, n = case([S1, S2], [N1], [('chrA', 2100, 2500) + OK + (U20,), ('chrA', 5000, 5400) + OK + (V20,)]); fa = fasta(d); SB.write_v2(rows, fa, f'{d}/built.tsv', P)
built = [l.split('\t')[:6] for l in open(f'{d}/built.tsv').read().split('\n')[1:-1]]
nr, kept, dropped = ST.rekey_seeds(f'{d}/built.tsv', [f'{d}/sat.tsv', f'{d}/new.tsv'], f'{d}/rekeyed.tsv')
rk = list(csv.DictReader(open(f'{d}/rekeyed.tsv', newline='', encoding='utf-8'), delimiter='\t'))
check('B01 the builder gives the two stretches to 4 arrays (S1 + N1, S1 + S2)', sorted((r[0], r[1]) for r in built) == sorted([('S1', U20), ('N1', U20), ('S1', V20), ('S2', V20)]))
check('B02 RECORDED BEHAVIOUR of rekeyseeds {execution version}: every row goes to the SMALLEST containing array (N1 twice, S1 twice by id tie-break); S2 and S1 lose a seed',
      (nr, kept, dropped) == (4, 4, 0) and sorted((r['array_id'], r['unit']) for r in rk) == sorted([('N1', U20), ('N1', U20), ('S1', V20), ('S1', V20)]),
      str(sorted((r['array_id'], r['array_id_source'], r['unit'][:6]) for r in rk)))
check('B03 so the re-keyed table is not the built table: arrays with a seed 2 against 3', len({r['array_id'] for r in rk}) == 2 and len({r[0] for r in built}) == 3)

# ---------------------------------------------------------------------------------------------------------------- C wiring
import importlib.util
spec = importlib.util.spec_from_file_location('satchain_v5', os.path.join(CODE, 'satchain_v5.py')); D = importlib.util.module_from_spec(spec); sys.modules['satchain_v5'] = D; spec.loader.exec_module(D)
GT = f'{TMP}/genomes_test.toml'
with open(GT, 'w', newline='\n', encoding='utf-8') as fh:
    fh.write('[genome.Tnew]\nuse = true\nfasta = "{run}/g/Tnew.fa"\ngaps = "{run}/g/Tnew.bed"\nseeds_detector = "{run}/epath/detector/detector_scan_Tnew.tsv.gz"\nseeds = "{run}/seeds/Tnew/seeds_built.tsv"\n'
             '[genome.Told]\nuse = true\nfasta = "{run}/g/Told.fa"\ngaps = "{run}/g/Told.bed"\nseeds_source = "{run}/older/seeds_v2_Told.tsv"\nseeds = "{run}/seeds/Told/seeds_rekeyed.tsv"\n'
             '[genome.Tnone]\nuse = true\nfasta = "{run}/g/Tnone.fa"\ngaps = "{run}/g/Tnone.bed"\n')
def units_of(toml, run):
    D.GENOMES_TOML = os.path.join(ROOT, 'config', 'genomes.toml')
    ctx, stages = D.load_all(types.SimpleNamespace(genomes_toml=toml, run_root=run, stages=[], genome=None, with_=None))
    by = {s['id']: s for s in stages}
    return ctx, stages, {i: [u for u, _ in D.units(ctx, by[i])] for i in ('seeds_build', 'seeds_rekey')}, by
ctx, stages, U, by = units_of(GT, f'{TMP}/run')
check('C01 seeds_build: a unit only for the genome with seeds_detector; seeds_rekey only for the genome with seeds_source', U == {'seeds_build': ['Tnew'], 'seeds_rekey': ['Told']}, str(U))
check('C02 seeds_build runs after the detector and the stages that write both 02 tables; both step-03 stages run after it',
      {'detector', 'up02_arrays', 'pin_arrays_sat', 'new58c', 'pin_arrays_new'} <= set(by['seeds_build']['after']) and 'seeds_build' in by['s03_sat']['after'] and 'seeds_build' in by['s03_new']['after'] and by['seeds_build']['enabled'])
report, problems = D.check(ctx, stages, {'seeds_build', 's03_sat', 's03_new'})
lines = {(s['id'], u): l for s, u, l, c in report}
src = lambda sid, g, tail: [why for k, p, why in lines[(sid, g)] if p.lstrip('?').endswith(tail)]
check('C03 dry-run: the seed table of step 03 is produced by seeds_build (new genome) or seeds_rekey (genome with seeds_source); no ORDER problem',
      all('seeds_build' in w for sid in ('s03_sat', 's03_new') for w in src(sid, 'Tnew', 'seeds_built.tsv')) and len(src('s03_sat', 'Tnew', 'seeds_built.tsv')) == 1
      and all('seeds_rekey' in w for w in src('s03_sat', 'Told', 'seeds_rekeyed.tsv')) and not [p for p in problems if p[2] in ('ORDER', 'CONFIG', 'NOSCRIPT')], str(src('s03_sat', 'Tnew', 'seeds_built.tsv')))
check('C04 dry-run: the inputs of seeds_build are produced by upstream stages (detector scan, both 02 tables)',
      all('produced by' in w for tail in ('detector_scan_Tnew.tsv.gz', 'satellites/02_satellite_arrays.tsv', 'new03_Tnew/02_satellite_arrays.tsv') for w in src('seeds_build', 'Tnew', tail))
      and 'detector' in src('seeds_build', 'Tnew', 'detector_scan_Tnew.tsv.gz')[0], str(lines[('seeds_build', 'Tnew')]))
row_ = [r for r in D.plan(ctx, stages, {'seeds_build'})][0]
check('C05 the command of the stage names the module, both tables, the FASTA and the output', row_[6][0][1].endswith('/seed_build.py') and row_[4] == [f'{TMP}/run/seeds/Tnew/seeds_built.tsv'.replace('\\', '/')]
      and '--arrays' in row_[6][0] and row_[6][0][-1] == row_[4][0], str(row_[6][0][1:]))
for name in ('genomes_v102.toml', 'genomes_v101.toml'):
    _, _, U, _ = units_of(os.path.join(ROOT, 'config', name), f'{TMP}/run')
    check(f'C06 config/{name}: no unit of seeds_build; seeds_rekey for Gar and Mac as before', U == {'seeds_build': [], 'seeds_rekey': ['Gar', 'Mac']}, str(U))
_, _, U, _ = units_of(os.path.join(ROOT, 'config', 'genomes.toml'), f'{TMP}/run')
check('C07 config/genomes.toml: Gar and Mac (pinned v4.9 table with their pinned arrays) have neither stage', U == {'seeds_build': [], 'seeds_rekey': []}, str(U))
gen = tomllib.load(open(os.path.join(ROOT, 'config', 'genomes.toml'), 'rb'))['genome']
check('C08 config/genomes.toml: the genomes that are not yet in use (de novo arrays) are set to build their seeds', all(gen[g].get('seeds_detector') == f'{{run}}/epath/detector/detector_scan_{g}.tsv.gz'
      and gen[g].get('seeds') == f'{{run}}/seeds/{g}/seeds_built.tsv' and 'seeds_source' not in gen[g] for g in gen if not gen[g].get('use', True)) and any(not gen[g].get('use', True) for g in gen))
import ast
doc = ast.get_docstring(ast.parse(open(os.path.join(CODE, 'seed_build.py'), encoding='utf-8').read())) or ''
check('C09 the module docstring and the DAG say that rekeying is superseded for new runs', 'superseded' in doc and 'SMALLEST' in doc and 'SUPERSEDED for new runs by stage seeds_build' in by['seeds_rekey'].get('source', ''))

# ---- condition C3 (lane WL45 L13): one seed origin per genome; a [seed_build] table the module refuses is refused by the driver too
GB = f'{TMP}/genomes_both.toml'
with open(GB, 'w', newline='\n', encoding='utf-8') as fh:
    fh.write(open(GT, encoding='utf-8').read() + '[genome.Tboth]\nuse = true\nfasta = "{run}/g/Tboth.fa"\ngaps = "{run}/g/Tboth.bed"\nseeds_source = "{run}/older/seeds_v2_Tboth.tsv"\n'
             'seeds_detector = "{run}/epath/detector/detector_scan_Tboth.tsv.gz"\nseeds = "{run}/seeds/Tboth/seeds_built.tsv"\n')
ctxb, stagesb, _, _ = units_of(GB, f'{TMP}/run'); refb = D.config_refusals(ctxb)
check('C10 NEG a genome with seeds_source AND seeds_detector is refused, and only that genome is named', len(refb) == 1 and 'Tboth' in refb[0] and 'seeds_source' in refb[0] and 'seeds_detector' in refb[0], str(refb))
check('C11 POS the test config without that genome and the three configs of the tree are not refused',
      D.config_refusals(ctx) == [] and all(D.config_refusals(units_of(os.path.join(ROOT, 'config', n_), f'{TMP}/run')[0]) == [] for n_ in ('genomes.toml', 'genomes_v101.toml', 'genomes_v102.toml')))
check('C12 the refusal looks only at the genomes asked for (a run of other genomes is not stopped)', D.config_refusals(ctxb, ['Tnew', 'Told']) == [] and len(D.config_refusals(ctxb, ['Tboth'])) == 1)
import subprocess
def drv(cmd, toml):
    r = subprocess.run([sys.executable, '-B', '-X', 'utf8', os.path.join(CODE, 'satchain_v5.py'), cmd, '--genomes-toml', toml, '--run-root', f'{TMP}/run'] + (['--no-freeze'] if cmd == 'run' else []),
                       capture_output=True, text=True, encoding='utf-8', errors='replace')
    return r.returncode, r.stdout + r.stderr
rc_, out_ = drv('check-config', GB)
check('C13 check-config: exit 1 and a REFUSED line for the genome with both keys', rc_ == 1 and '!! REFUSED' in out_ and 'Tboth' in out_, out_[:300].replace('\n', ' | '))
rc_, out_ = drv('run', GB)
check('C14 run: refused before anything is created (exit 2, no logs folder)', rc_ == 2 and 'REFUSED' in out_ and not os.path.exists(f'{TMP}/run/logs'), f'exit {rc_} {out_[:200]!r}')
rc_, out_ = drv('dry-run', GB)
check('C15 dry-run: the refusal is listed as a problem (exit 1)', rc_ == 1 and 'CONFIGURATION REFUSED' in out_ and 'Tboth' in out_, f'exit {rc_}')
ctxs, _, _, _ = units_of(GT, f'{TMP}/run'); keep_ = ctxs.settings.get('seed_build')
for lab, val in (('nan', dict(keep_, max_motif_share=NAN)), ('inf', dict(keep_, unit_bp_max=INF)), ('out of range', dict(keep_, dedup_min_circular_identity=185)), ('unknown key', dict(keep_, min_copy=5))):
    ctxs.settings['seed_build'] = val; r_ = D.config_refusals(ctxs)
    check(f'C16 NEG [seed_build] with {lab}: refused by the driver', len(r_) == 1 and 'seed_build' in r_[0], str(r_))
ctxs.settings['seed_build'] = keep_
check('C17 POS [seed_build] of the tree: not refused', D.config_refusals(ctxs) == [])

# ---------------------------------------------------------------------------------------------------------------- D real inputs
V9 = os.environ.get('SATCHAIN_TEST_V49_TREE', 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18')
RUN = os.environ.get('SATCHAIN_TEST_CFGL_RUN', 'D:/satchain_v5.0_run_v1.0.2_cfgL_2026-12-03')
L08 = os.environ.get('SATCHAIN_TEST_L08', 'D:/_WL_g03_configL_rules_2026-12-04/L08_seed_provenance')
REC = 'F:/data/satellite_FISH/satchain_v5.0/inputs/{G}/seeds_v2_{G}.tsv'       # the v4.9 table as it entered v5.0 (input of record)
# tag, genome: (detector, main 02 table, new 02 table, FASTA, md5 of the three tables read, md5 expected: all units, v2, rows v2)
REAL = {
 ('v49', 'Gar'): (f'{V9}/extras/underdetected_2026-11-20/detector_scan_Gar.tsv.gz', f'{V9}/out/fClaHyb_Gar_satellites/02_satellite_arrays.tsv', f'{V9}/new03_Gar/02_satellite_arrays.tsv',
                  'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.fa',
                  ('08977d13d57ce2217b45db15bbec5e32', 'f0af130bd9d0d54d04ccf01501390cba', '6018c1b400dfbdf99939356fee9bca37', 'f7cd6519e35832a1025d55a526b3a15d'), '8a1159bad83dc5317b0317b40f41e1da', 'd79c92cb7e0c32772d723c127f0775bd', 4029),
 ('v49', 'Mac'): (f'{V9}/extras/underdetected_2026-11-20/detector_scan_Mac.tsv.gz', f'{V9}/out/fClaHyb_Mac_satellites/02_satellite_arrays.tsv', f'{V9}/new03_Mac/02_satellite_arrays.tsv',
                  'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa',
                  ('21fc438e4b0c6a2d373daffa69e0da30', 'ca50eb602966601a47816b562f56869d', '837fc466317946f0446f4b9675670e6f', '7ad8a6440bff66b29190c7940365d7ed'), '1a7926ea7c2e942e8576f811a498f362', '18d1b9105a1d0c3effc4d28c6b73221c', 4392),
 ('v50fresh', 'Gar'): (f'{RUN}/epath/detector/detector_scan_Gar.tsv.gz', f'{RUN}/out/fClaHyb_Gar_satellites/02_satellite_arrays.tsv', f'{RUN}/new03_Gar/02_satellite_arrays.tsv',
                  'D:/satchain_genomes/Gar_v1.0.2/fClaHyb_Gar_genome/fClaHyb_Gar_LG.fa',
                  ('ac3aa9be0672b0101c32e3394b511d0e', 'f516d6689f9097eb7e0d6dbaa8ae987b', '4b29d06f62aa8e4c70f3a8b92b698465', '411bb53e866605dd8aa8c4be89ebfa27'), 'd5b8483ef46cc7de62ac5b1c566d521e', '4c8e31b6c97ed2f93826e75b743c0375', 4025),
 ('v50fresh', 'Mac'): (f'{RUN}/epath/detector/detector_scan_Mac.tsv.gz', f'{RUN}/out/fClaHyb_Mac_satellites/02_satellite_arrays.tsv', f'{RUN}/new03_Mac/02_satellite_arrays.tsv',
                  'D:/satchain_genomes/Mac_v1.0.2/fClaHyb_Mac_genome/fClaHyb_Mac_LG.fa',
                  ('99a302b22e1827e0e9603c213c2df8c9', '4318c8758be3e8876ecc40b311f2bcb3', '2e66c2f555edde4d2cf7a317440beb29', 'e208987b2b99628f078fb7a6e2c95e20'), '2eff8c1bbb54e05099c5919f1d716a8d', 'abc9dbd201692bb78371cd787cb3175e', 4387),
}
for (tag, G), (det, a_sat, a_new, fa, in_md5, m_all, m_v2, n_v2) in REAL.items():
    name = f'D {tag} {G}'; files = [det, a_sat, a_new, fa + '.fai']; absent = [p for p in files + [fa] if not os.path.isfile(p)]
    if absent: skip(name, 'input absent: ' + '; '.join(absent)); continue
    changed = [p for p, m in zip(files, in_md5) if md5(p) != m]
    if changed: skip(name, 'input is not the file of 4 Dec 2026 (md5 differs), so the expected table does not apply: ' + '; '.join(changed)); continue
    rows, n = SB.build(det, [a_sat, a_new], P); o1 = f'{TMP}/seeds_{tag}_{G}.tsv'; o2 = f'{TMP}/seeds_v2_{tag}_{G}.tsv'; SB.write_all_units(rows, o1); k = SB.write_v2(rows, fa, o2, P)
    check(f'{name}: table before the size bounds = md5 of lane L08', md5(o1) == m_all, f'{len(rows)} rows, md5 {md5(o1)}')
    check(f'{name}: seeds_v2 table = md5 of lane L08', md5(o2) == m_v2 and k == n_v2, f'{k} rows, md5 {md5(o2)}')
    ref = f'{L08}/seeds_v2_{tag}_{G}.tsv'
    if os.path.isfile(ref): check(f'{name}: byte-identical to {ref}', open(ref, 'rb').read() == open(o2, 'rb').read())
    else: skip(f'{name}: byte comparison with the L08 file', f'{ref} absent (the md5 above is the same comparison)')
    if tag == 'v49':
        rec = REC.format(G=G)
        if os.path.isfile(rec): check(f'{name}: equal to the input of record {rec} after CRLF removal', open(rec, 'rb').read().replace(b'\r\n', b'\n') == open(o2, 'rb').read())
        else: skip(f'{name}: comparison with the input of record', f'{rec} absent')

shutil.rmtree(TMP, ignore_errors=True)
print(f'\n{"ALL PASS" if not FAILS else "FAILED: " + ", ".join(FAILS)}' + (f'  ({len(SKIPS)} SKIP)' if SKIPS else ''))
sys.exit(1 if FAILS else 0)
