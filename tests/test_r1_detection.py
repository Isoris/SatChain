"""R1 review tests (2026-11-10) for the detection stage: 57, 58b, 58c, val58_new, kmer_separation_sweep.
Runs both ways:  python -E -P tests/test_r1_detection.py   (every test_* function, in order)   and   python -m pytest tests -q.
All data are synthetic and written to a temp dir; nothing real is read."""
import os, sys, random, tempfile, subprocess, csv, importlib.util, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.join(HERE, '..', 'satchain'); NL = chr(10)
sys.path.insert(0, SC)


def load(name):
    spec = importlib.util.spec_from_file_location(name.replace('-', '_'), os.path.join(SC, name + '.py'))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


V = load('val58_new')


def write_genome(d, chroms, width=60):
    fa = os.path.join(d, 'g.fa'); off = 0; fai = []
    with open(fa, 'w', newline=NL) as fh:
        for n, s in chroms: fh.write(f'>{n}\n' + '\n'.join(s[i:i + width] for i in range(0, len(s), width)) + '\n')
    for n, s in chroms:
        hdr = len(n) + 2; fai.append(f'{n}\t{len(s)}\t{off + hdr}\t{width}\t{width + 1}\n'); off += hdr + len(s) + (len(s) + width - 1) // width
    open(fa + '.fai', 'w', newline=NL).writelines(fai)
    return fa


def test_trf_support_long_call_lookback():
    """a 300-kb compatible TRF call starting 250 kb before the candidate covers it (the fixed 200-kb look-back missed it)"""
    trf = V.IvDict(); trf['c'].append((0, 300000, 20, 15000.0)); trf['c'].append((240000, 240100, 5, 20.0)); trf.finish()
    asis, cov = V.trf_support(trf, 'c', 250000, 252000, 20)
    assert asis and abs(cov - 1.0) < 1e-12, (asis, cov)
    plain = {'c': sorted(trf['c'])}                                   # a plain dict (no .longest) works the same
    assert V.trf_support(plain, 'c', 250000, 252000, 20) == (asis, cov)


def test_ov_long_interval_lookback():
    d = V.IvDict(); d['c'].append((0, 4000000)); d['c'].append((5000000, 5000100)); d.finish()
    assert V.ov(d, 'c', 3500000, 3600000) == 100000
    assert V.ov(d, 'c', 4500000, 5000050) == 50
    assert V.ov(d, 'x', 0, 10) == 0


def test_dinuc_shuffle_nfree_unchanged_and_n_kept():
    rng = np.random.default_rng(1); c = rng.integers(0, 4, 1001).astype(np.int64)
    old = lambda c, nr: np.concatenate([c[:len(c) // 2 * 2].reshape(-1, 2)[nr.permutation(len(c) // 2)].ravel(), c[len(c) // 2 * 2:]])
    assert np.array_equal(V.dinuc_shuffle(c, np.random.default_rng(58)), old(c, np.random.default_rng(58)))
    cn = c.copy(); cn[100:301] = 4                                   # an N run (odd start / end)
    sh = V.dinuc_shuffle(cn, np.random.default_rng(58))
    assert len(sh) == len(cn) and sorted(sh.tolist()) == sorted(cn.tolist())
    assert (sh[100:301] == 4).all() and (sh >= 4).sum() == 201        # N layout kept; partial blocks at the edges stay in place


def test_fetch_clamped_to_chromosome():
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as d:
        fa = write_genome(d, [('a', 'ACGT' * 25), ('b', 'TTTT' * 25)])   # fetch keeps the file open: cleanup errors ignored
        f = V.make_fetch(fa)
        assert f('a', 90, 200) == b'GTACGTACGT' and f('a', -5, 4) == b'ACGT' and f('b', 0, 8) == b'TTTTTTTT' and f('a', 150, 200) == b''


def test_58b_cov_floor4():
    m = load('58b_new_candidates')
    assert m.cov_floor4(0.4999) == '0.4999' and m.cov_floor4(0.49995) == '0.4999' and m.cov_floor4(0.5) == '0.5000'
    assert m.cov_floor4(0.29) == '0.2900' and m.cov_floor4(1.0) == '1.0000' and m.cov_floor4(0.0) == '0.0000'
    assert m.cov_floor4(1497 / 3000) == '0.4990'                       # printed 0.50 before, kept by 58c at --trf-cover 0.5


def _bedrow(c, s, e, tier, lag, cls, trf, cov):
    return f'{c}\t{s}\t{e}\t{tier}|unit{lag}|{cls}|TE0.10|TRF{trf}|TRFcov{cov}\t0\t.\t{s}\t{e}\t0,0,0\n'


def test_58c_overlap_running_max_and_rounding_warning():
    with tempfile.TemporaryDirectory() as d:
        bed = os.path.join(d, 'b.bed'); out = os.path.join(d, 'o.tsv')
        with open(bed, 'w', newline=NL) as fh:
            fh.write(_bedrow('c', 0, 1000, 'new_array', 20, '7-39', 1, '0.90'))
            fh.write(_bedrow('c', 100, 200, 'new_array', 20, '7-39', 1, '0.90'))
            fh.write(_bedrow('c', 300, 400, 'new_array', 20, '7-39', 1, '0.90'))     # inside the first, not the previous
            fh.write(_bedrow('c', 5000, 6000, 'weak', 20, '7-39', 0, '0.50'))        # old 2-dp bed: 0.497 printed as 0.50, flag 0
        r = subprocess.run([sys.executable, '-P', os.path.join(SC, '58c_new_arrays_02format.py'), 'T', bed, out], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        assert '2 kept intervals overlap' in r.stdout, r.stdout
        assert '58c WARNING: 1 candidates' in r.stdout, r.stdout
        rows = list(csv.DictReader(open(out), delimiter='\t'))
        assert len(rows) == 4                                                       # rule unchanged: the warning does not drop rows
        with open(bed, 'w', newline=NL) as fh: fh.write(_bedrow('c', 5000, 6000, 'weak', 20, '7-39', 0, '0.4990'))
        r = subprocess.run([sys.executable, '-P', os.path.join(SC, '58c_new_arrays_02format.py'), 'T', bed, out + '2'], capture_output=True, text=True)
        assert r.returncode == 0 and 'WARNING' not in r.stdout and '-> 0 kept' in r.stdout, r.stdout


def test_57_uint8_codes_same_histogram():
    m = load('57_genome_tandem_scan')
    rnd = random.Random(5); unit = ''.join(rnd.choice('ACGT') for _ in range(37))
    s = (''.join(rnd.choice('ACGT') for _ in range(700)) + unit * 30 + 'N' * 50 + ''.join(rnd.choice('ACGTn') for _ in range(600))).encode()
    c8 = m.CODE[np.frombuffer(s, dtype=np.uint8)]; c64 = c8.astype(np.int64)
    assert c8.dtype == np.uint8
    for lo, hi in ((2, 1000), (1000, 1000)):
        h8, n8, r8 = m.hist(c8, lo, hi); h64, n64, r64 = m.hist(c64, lo, hi)
        assert np.array_equal(h8, h64) and n8 == n64 and r8 == r64
    h, nv, rec = m.hist(c8, 2, 1000); assert int(np.argmax(h[7:])) + 7 == 37          # raw next-recurrence peak at the unit


def test_kmer_sweep_empty_group_skipped():
    cols = ['array_id', 'monomer_class', 'genomic_start_0based', 'genomic_end', 'complete_or_truncated', 'best_alignment_identity', 'sequence']
    rnd = random.Random(3); a = ''.join(rnd.choice('ACGT') for _ in range(60)); b = ''.join(rnd.choice('ACGT') for _ in range(60))
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'cp.tsv')
        with open(p, 'w', newline=NL) as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator=NL); w.writerow(cols)
            for i in range(12): w.writerow(['A1', 'C01' if i % 2 else 'C02', i * 60, i * 60 + 60, 'complete', 95, a if i % 2 else b])
        r = subprocess.run([sys.executable, '-P', os.path.join(SC, 'kmer_separation_sweep.py'), p, 'A1', '999999', os.path.join(d, 'o'),
                            '--perms', '3'], capture_output=True, text=True)
        assert r.returncode == 0, r.stderr
        rep = list(csv.DictReader(open(os.path.join(d, 'o.k_report.tsv')), delimiter='\t'))
        assert {x['comparison']: x['k_where_rule_holds'] for x in rep}['left vs right of boundary'] == 'skipped_empty_group'
        assert any(x['comparison'] in ('C01 vs C02', 'C02 vs C01') and x['rule_holds_at_k'] == 'yes' for x in rep), rep


if __name__ == '__main__':
    for n, f in list(globals().items()):
        if n.startswith('test_') and callable(f): f(); print('ok', n)
