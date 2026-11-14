"""R6 review tests (2026-11-10): one small test per fix in 61, 62, 63, 64, 65, plot_benchmarks.py and plot_sweep.py.
Runs both ways:  python -E -P tests/test_r6_hor_bench.py   and   python -E -P -m pytest tests/test_r6_hor_bench.py -q.
Synthetic data only, except test_r6_plot_benchmarks_partial, which copies two small v4.7 benchmark tables when they exist (read-only)."""
import os, sys, csv, random, shutil, subprocess, tempfile, importlib.util
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.join(HERE, '..', 'satchain')
sys.path.insert(0, HERE)
from test_gaps_jsd import write_genome, run, tsv, hor_data, COPY_COLS, CAT_COLS   # noqa: E402
V47 = r'F:\data\satellite_FISH\satchain_v4.7_2026-11-01\final'


def load(name):
    spec = importlib.util.spec_from_file_location(name.replace('.', '_'), os.path.join(SC, name + '.py'))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


class StrFasta:
    """in-memory stand-in for the scripts' Fasta: get() clamps like the real one"""
    def __init__(self, seqs): self.s = seqs
    def get(self, c, a, b):
        s = self.s[c]; a = max(0, a); b = min(len(s), b); return s[a:b] if b > a else ''


def test_r6_61_refine_context_clamp():
    """an IN edge 30 bp from the chromosome start: the refined edge must be the genomic edge (30), not 30 - 70 (flank 100 clamped)"""
    m = load('61_unit_boundaries'); rng = random.Random(1)
    cons = ''.join(rng.choice('ACGT') for _ in range(150)); pre = ''.join(rng.choice('ACGT') for _ in range(30))
    fa = StrFasta({'c': pre + cons * 6})
    pos, ph = m.refine(fa, 'c', 30, 'L', cons, 100)
    print('61 refine near chromosome start:', pos, ph)
    assert abs(pos - 30) <= 2 and ph in (1, 2, 3, 150), 'refined edge in genomic coordinates (R6)'
    g, gi = m.context(fa, 'c', 30, 'L', False, 60, 100)
    assert gi == 30 and g[:gi] == pre and g[gi:] == cons[:60], 'context edge index = bases actually fetched before the edge (R6)'
    g, gi = m.context(fa, 'c', 30, 'L', True, 60, 100)
    assert gi == len(g) - 30 and g[gi:] == m.rc(pre), "'-' arrays: the edge index follows the reverse complement"


def test_r6_62_fasta_empty_interval():
    d = tempfile.mkdtemp(prefix='r6_62_'); fa = write_genome(d, [('c', 'ACGT' * 100)])
    m = load('62_hor_detect'); F = m.Fasta(fa)
    assert F.get('c', 10, 5) == '' and F.get('c', 10, 10) == '' and F.get('c', 0, 8) == 'ACGTACGT', 'b <= a returns empty (R6; was read to EOF)'


def test_r6_63_silhouette_and_modal_rate():
    m = load('63_expansion_tracks'); g = np.random.default_rng(3)
    X = np.vstack([g.normal(0, 1, (40, 5)), g.normal(4, 1, (40, 5))]); lab = np.array([0] * 40 + [1] * 40)
    D = np.sqrt(((X[:, None, :] - X[None]) ** 2).sum(-1)); ref = []                 # the pre-R6 dense implementation
    for i in range(len(X)):
        own = (lab == lab[i]).copy(); own[i] = False; a_ = D[i, own].mean(); b_ = D[i, lab != lab[i]].mean(); ref.append((b_ - a_) / max(a_, b_))
    assert abs(m.silhouette(X, lab) - float(np.mean(ref))) < 1e-12, 'row-wise silhouette = dense silhouette (R6 memory fix)'
    seqs = ['AAAA', 'AAAA', 'CCCC', 'GGGG', 'AAAAA', 'AAAAA', 'AAAAA']   # modal length 4 (4 units, 2 identical); length 5 x 3
    null, n, obs = m.exact_null(seqs, 5, np.random.default_rng(0))
    assert n == 4 and abs(obs - 0.5) < 1e-12, 'observed exact rate on the modal-length units: 2 of 4 (R6 denominator fix)'


def test_r6_64_zero_length_gap_not_profiled():
    rng = random.Random(4); unit = ''.join(rng.choice('ACGT') for _ in range(200))
    seq = unit * 10 + unit * 5 + ''.join(rng.choice('ACGT') for _ in range(500)) + unit * 5 + 'A' * 200
    d = tempfile.mkdtemp(prefix='r6_64_'); fa = write_genome(d, [('c', seq)]); cat = os.path.join(d, 'cat.tsv')
    runs = [(0, 2000), (2000, 3000), (3500, 4500)]                          # r0|r1 touch (gap 0), r1 -> r2 gap 500
    with open(cat, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t'); w.writerow(CAT_COLS)
        for i, (s, e) in enumerate(runs): w.writerow([f'r{i}', 'c', s, e, e - s, 'A1', 'F', 200, 10, 0.0, 'PASS', 'satellite', 'SatF'])
    out = run('64_object_profiles.py', ['--catalogue', cat, '--genome', fa, '--dest', os.path.join(d, 'o'), '--ks', '2,3'])
    O = tsv(os.path.join(d, 'o', '64_objects.tsv')); gaps = [o for o in O if o['object_type'] == 'gap']
    print('64 objects:', [(o['object_type'], o['start'], o['end']) for o in O])
    assert len(gaps) == 1 and gaps[0]['start'] == '3000' and 'zero-length' in out, 'touching runs give no empty interruption object (R6)'


def test_r6_65_confident_copies_default():
    H = hor_data(); d = tempfile.mkdtemp(prefix='r6_65_'); cop = os.path.join(d, 'copies.tsv')
    rows = tsv(H['copies'])
    with open(cop, 'w', newline='') as fh:                                  # chrN: every second copy identity 70 (weak), every fourth truncated
        w = csv.DictWriter(fh, fieldnames=COPY_COLS, delimiter='\t'); w.writeheader()
        for i, r in enumerate(x for x in rows if x['chrom'] == 'chrN'):
            r = dict(r); r['best_alignment_identity'] = 70 if i % 2 else 97; r['complete_or_truncated'] = 'truncated' if i % 4 == 0 else 'complete'; w.writerow(r)
    base = ['--catalogue', H['cat'], '--copies', cop, '--runs', 'chrN_r0', '--t-min', '0.95', '--t-max', '0.95', '--null', '2']
    o1 = run('65_hor_mining.py', base + ['--dest', os.path.join(d, 'a'), '--name', 'n'])
    o2 = run('65_hor_mining.py', base + ['--dest', os.path.join(d, 'b'), '--name', 'n', '--min-identity', '60', '--include-truncated'])
    n1 = int(o1.split('copies ')[1].split(',')[0]); n2 = int(o2.split('copies ')[1].split(',')[0])
    print('65 copies default / old rule:', n1, n2)
    assert n1 == 30 and n2 == 120, 'default = complete AND identity >= 80 (R6); --min-identity 60 --include-truncated = the old input'


def test_r6_plot_benchmarks_partial():
    """one tag, only the band-test and 59e tables: those two figures are written, the others skipped, no crash (R6)"""
    src_b = os.path.join(V47, 'benchmarks', 'threshold_band_test_Gar_summary.tsv'); src_e = os.path.join(V47, 'cat59', '59e_sweep_Gar.tsv')
    if not (os.path.exists(src_b) and os.path.exists(src_e)): print('skip: v4.7 tables not found'); return
    d = tempfile.mkdtemp(prefix='r6_pb_'); os.makedirs(os.path.join(d, 'benchmarks')); os.makedirs(os.path.join(d, 'cat59'))
    shutil.copy(src_b, os.path.join(d, 'benchmarks')); shutil.copy(src_e, os.path.join(d, 'cat59'))
    out = run('plot_benchmarks.py', [d, os.path.join(d, 'fig'), '--tags', 'Gar']); print(out)
    got = sorted(os.listdir(os.path.join(d, 'fig')))
    assert got == ['bench_band_test.pdf', 'bench_band_test.png', 'bench_interruptions.pdf', 'bench_interruptions.png'], got


def test_r6_plot_sweep_one_comparison():
    d = tempfile.mkdtemp(prefix='r6_ps_'); p = os.path.join(d, 's.tsv')
    with open(p, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t'); w.writerow(['comparison', 'n_a', 'n_b', 'k', 'p_in', 'p_out', 'diag_a', 'diag_b', 'diag_total', 'null_max_total', 'best_kmer_balanced_acc', 'null_max_acc'])
        for k in (5, 7, 9):
            for pin in (0.65, 0.8): w.writerow(['A vs B', 10, 12, k, pin, round(1 - pin, 2), 1, 1, 2 * k, k, 0.7, 0.55])
    run('plot_sweep.py', [p, os.path.join(d, 's.png'), 'test'])
    assert os.path.exists(os.path.join(d, 's.png')) and os.path.exists(os.path.join(d, 's.pdf')), 'one comparison, p_in off the ramp, PNG + PDF (R6)'


def test_r6_band_test_runs_with_short_contig():
    """R6-verify 2026-11-10: benchmark_band_test end to end on a synthetic genome with a contig <= 10 kb (the R6 edit had left lens /
    got / tried undefined, so the null draw raised NameError; no test ran the script)"""
    import gzip
    d = tempfile.mkdtemp(prefix='r6_bt_'); rg = random.Random(5)
    fa = os.path.join(d, 'g.fa'); unit = ''.join(rg.choice('ACGT') for _ in range(170))
    chr1 = ''.join(rg.choice('ACGT') for _ in range(20000)) + unit * 60 + ''.join(rg.choice('ACGT') for _ in range(60000))
    with open(fa, 'w') as fh: fh.write('>chr1\n' + chr1 + '\n>ctg\n' + ''.join(rg.choice('ACGT') for _ in range(5000)) + '\n')
    with gzip.open(os.path.join(d, '02_scan_windows.tsv.gz'), 'wt') as fh:
        fh.write('chrom\tstart\tend\tperiod\tlag_identity_max\n')
        fh.write('chr1\t20000\t30000\t170\t0.95\n'); fh.write('chr1\t40000\t50000\t0\t0.31\n'); fh.write('chr1\t60000\t70000\t0\t0.10\n')
    with open(os.path.join(d, '02_satellite_arrays.tsv'), 'w') as fh: fh.write('chrom\tstart_0based\tend\nchr1\t20000\t30200\n')
    run('benchmark_band_test.py', [d, fa, 'T', '-', '-', os.path.join(d, 'bt'), 5])
    S = tsv(os.path.join(d, 'bt_summary.tsv')); bands = {r['band'] for r in S}
    assert 'random_outside_arrays' in bands and '0.40-1.00' in bands, bands
    R = tsv(os.path.join(d, 'bt.tsv')); assert all(r['chrom'] == 'chr1' for r in R if r['band'] == 'random_outside_arrays'), 'null never drawn on the 5-kb contig'


if __name__ == '__main__':
    for n, f in list(globals().items()):
        if n.startswith('test_r6_'): print('==', n); f()
    print('ALL R6 TESTS PASSED')
