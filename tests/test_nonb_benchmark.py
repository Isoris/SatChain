#!/usr/bin/env python3
"""tests/test_nonb_benchmark.py (SatChain v5.0, lane F6, 2026-11-30): BENCHMARK of the FAST tier of the non-B lane on SYNTHETIC
sequences (spec section 6: benchmark representative sets with cold and warm caches; no promised speed). Nothing here is project data.

Sets (fixed seed):
  representatives   N unique sequences, length uniform 100-2,000 nt, built like a module: random sequence around one (motif)n tract
                    of 20-60 % of the length (motif of 1-6 nt), so the pairwise tracks meet the tract saturation they meet in modules
  junction windows  N unique windows of 100 / 200 / 400 nt (flanks 50 / 100 / 200), half tract and half random
  E copies          N unique sequences of 12-40 nt (the length of short interruptions), and the same with 50 nt of flank on each side
Measured: seconds per sequence cold (scan + cache write) and warm (cache read), per set; the control cells of the stage (cold).
Projection, with the arithmetic, for 10,000 unique representatives, for the junction windows and for the VARIANT tier at the stated
sample size. The numbers of entities of the real run are NOT known to this lane (no real table was read): the projection states the
counts it assumes. Writes BENCHMARK.tsv when --out is given.
Checks: B1 warm cache scans nothing; B2 cold results = warm results; B3 every measured step is printed with its projection.
usage: python -B -P -X utf8 tests/test_nonb_benchmark.py [--n 150] [--out BENCHMARK.tsv]"""
import os, random, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
import nonb_common as NB, nonb_scan as NS, nonb_controls as CT
T0 = time.time(); TMP = tempfile.mkdtemp(prefix='satchain_test_nonb_bench_').replace('\\', '/'); RES = []; TAB = chr(9); NL = chr(10)
N = int(sys.argv[sys.argv.index('--n') + 1]) if '--n' in sys.argv else 150; OUTF = sys.argv[sys.argv.index('--out') + 1] if '--out' in sys.argv else ''
R = random.Random(20261130)


def check(name, ok, text=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (' | ' + text if text else ''), flush=True)


def rs(k): return ''.join(R.choice('ACGT') for _ in range(k))
def module_like(n):
    m = rs(R.randint(1, 6)); t = int(n * R.uniform(0.2, 0.6)); a = R.randint(0, n - t); return (rs(a) + (m * (t // len(m) + 1))[:t] + rs(n))[:n]


sets = {'representatives 100-2,000 nt (module-like)': [module_like(R.randint(100, 2000)) for _ in range(N)],
        'junction windows 100 / 200 / 400 nt': [module_like(R.choice([100, 200, 400])) for _ in range(N)],
        'E copies 12-40 nt': [rs(R.randint(12, 40)) for _ in range(N)],
        'E copies with 50-nt flanks (112-140 nt)': [module_like(R.randint(112, 140)) for _ in range(N)],
        'compound blocks above 2 kb (3, 5, 20, 50, 100, 200 kb; pairwise tracks NOT_TESTED above 5 kb)': [module_like(k) for k in (3000, 5000, 20000, 50000, 100000, 200000)]}
rows = []; per = {}; same = True; warm_miss = 0
for name, seqs in sets.items():
    seqs = list(dict.fromkeys(seqs)); d = f'{TMP}/{len(rows)}'; S = NS.Scanner(d); t = time.time(); cold = [S.scan(s) for s in seqs]; tc = time.time() - t; S.cache.close()
    S2 = NS.Scanner(d); t = time.time(); warm = [S2.scan(s) for s in seqs]; tw = time.time() - t; warm_miss += S2.cache.misses; S2.cache.close(); same = same and cold == warm
    bp = sum(map(len, seqs)); nc = sum(len(r['cand']) for r in cold); per[name] = tc / len(seqs)
    rows.append(dict(step='FAST scan: ' + name, input_size=f'{len(seqs)} unique sequences, {bp} nt (mean {bp // len(seqs)} nt), {nc} candidates', seconds_cold=f'{tc:.2f}', seconds_warm=f'{tw:.3f}', seconds_per_sequence_cold=f'{tc / len(seqs):.4f}',
                     seconds_per_sequence_warm=f'{tw / len(seqs):.5f}', projected_wall_time=''))
t = time.time(); cells, val = CT.control_cells(n=3); tcc = time.time() - t; nseq = len(CT.control_sequences(n=3))
n25 = len(CT.control_sequences(n=25))
rows.append(dict(step='control cells of the stage (n = 3 per cell here; the stage uses 25)', input_size=f'{nseq} planted and random sequences, {len(cells)} cells', seconds_cold=f'{tcc:.1f}', seconds_warm='(through the cache: as the warm scan)', seconds_per_sequence_cold=f'{tcc / nseq:.4f}',
                 seconds_per_sequence_warm='', projected_wall_time=f'25 per cell = {n25:,} sequences x {tcc / nseq:.4f} s = {n25 * tcc / nseq / 60:.1f} min cold, once per parameter set and detector code (measured once on this loaded machine: 421 s)'))
a, b, c, d, e5 = (per[k] for k in sets); NFAM = 200; NCOPY = 200      # THE ONE STATED ASSUMPTION of every projection below: 200 E families (and 200 module groups), 200 sampled copies each; the real numbers are not known to this lane
rows[4]['projected_wall_time'] = f'ASSUMED {NFAM} compound types, one representative block each: {NFAM} x {e5:.2f} s (mean of the six sizes; linear tracks only above 5 kb) = {NFAM * e5 / 60:.1f} min cold'
rows[0]['projected_wall_time'] = f'10,000 unique representatives x {a:.4f} s = {10000 * a / 60:.1f} min cold; warm 10,000 x {float(rows[0]["seconds_per_sequence_warm"]):.5f} s = {10000 * float(rows[0]["seconds_per_sequence_warm"]):.0f} s'
nw = 2 * NFAM * 2 * 3
rows[1]['projected_wall_time'] = (f'ASSUMED {NFAM} E families + {NFAM} module groups, one representative instance each: {2 * NFAM} x 2 edges x 3 flanks = {nw:,} windows x {b:.4f} s = {nw * b / 60:.1f} min cold if every window were unique '
                                  f'(the time scales with the number of families: above 20 minutes beyond {int(1200 / b / 12):,} families + groups)')
rows[2]['projected_wall_time'] = f'VARIANT tier, ASSUMED {NFAM} E families x {NCOPY} sampled copies = {NFAM * NCOPY:,} copies x {c:.4f} s = {NFAM * NCOPY * c / 60:.1f} min if every copy were unique (identical copies share one scan)'
rows[3]['projected_wall_time'] = (f'VARIANT tier junction reading, the same {NFAM} x {NCOPY} = {NFAM * NCOPY:,} windows x {d:.4f} s = {NFAM * NCOPY * d / 60:.1f} min if all unique; ABOVE 20 MINUTES when more than {int(1200 / d):,} windows are unique '
                                  '(reason: one window per sampled copy; lower variant_sample_per_family or accept the time: open decision)')
print(f'benchmark on synthetic sequences ({N} per set, seed fixed); parameter set {NB.parameter_set()}')
for r in rows: print(f"  {r['step']}: {r['input_size']}; cold {r['seconds_cold']} s ({r['seconds_per_sequence_cold']} s per sequence), warm {r['seconds_warm']} s" + NL + f"      projection: {r['projected_wall_time']}")
check('B1 warm cache: nothing is scanned again', warm_miss == 0, f'{warm_miss} cache misses on the second pass')
check('B2 cold and warm results are identical', same)
check('B3 every step has a measured time and a projection with its arithmetic', all(r['seconds_per_sequence_cold'] and r['projected_wall_time'] for r in rows), f'{len(rows)} steps')
if OUTF:
    cols = list(rows[0])
    with open(OUTF, 'w', encoding='utf-8', newline=NL) as fh:
        fh.write(f'# lane F6 benchmark on SYNTHETIC sequences (tests/test_nonb_benchmark.py --n {N}); {time.strftime("%Y-%m-%d %H:%M")}; parameter set {NB.parameter_set()}; machine shared with other running agents, so times are upper values' + NL)
        fh.write('# counts of real entities are ASSUMED where the projection says so: this lane read no real table' + NL + TAB.join(cols) + NL)
        for r in rows: fh.write(TAB.join(str(r[c]) for c in cols) + NL)
    print('-> ' + OUTF)
shutil.rmtree(TMP, ignore_errors=True); nf = sum(1 for _, ok in RES if not ok)
print(f'\n{len(RES) - nf} of {len(RES)} checks passed; {time.time() - T0:.0f} s' + ('' if not nf else f'; FAILED: {[n for n, ok in RES if not ok]}'))
sys.exit(1 if nf else 0)
