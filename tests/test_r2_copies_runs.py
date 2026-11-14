"""R2 review tests (2026-11-10) for the fixes in 03_monomer_copies, 56_path_hmm, val56_runfilter, val56_signal, famnew, runs_of_record,
faidx_lite. Synthetic data only, written to a temp dir; nothing real is read.
Runs both ways:  python -E -P tests/test_r2_copies_runs.py   and   python -P -m pytest tests/test_r2_copies_runs.py -q"""
import os, sys, csv, tempfile, subprocess, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.environ.get('R2_SATCHAIN_DIR') or os.path.join(HERE, '..', 'satchain')   # env override: run against another checkout
sys.path.insert(0, SC)


def load(name):
    spec = importlib.util.spec_from_file_location(name.replace('.', '_'), os.path.join(SC, name + '.py'))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def run(script, args, ok=True):
    r = subprocess.run([sys.executable, '-E', '-P', os.path.join(SC, script)] + [str(x) for x in args], capture_output=True, text=True)
    if ok: assert r.returncode == 0, r.stderr[-2000:]
    return r


def wtsv(p, header, rows):
    with open(p, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(header); w.writerows(rows)


def wlines(p, lines):
    with open(p, 'w', newline='') as fh: fh.write(''.join(l + '\n' for l in lines))


def rtsv(p): return list(csv.DictReader(open(p), delimiter='\t'))


# ---------------------------------------------------------------- 56_path_hmm
A02 = ['array_id', 'chrom', 'start_0based', 'end', 'array_length_bp', 'period_mode_bp']
C03 = ['array_id', 'chrom', 'genomic_start_0based', 'genomic_end', 'best_alignment_identity', 'complete_or_truncated']


def test_56_duplicate_keeps_higher_identity():
    m = load('56_path_hmm')
    with tempfile.TemporaryDirectory() as d:
        wtsv(os.path.join(d, '02_satellite_arrays.tsv'), A02, [['A1', 'c1', 0, 1000, 1000, 100]])
        rows = [['A1', 'c1', i * 100, i * 100 + 100, 95, 'complete'] for i in range(6)]
        rows.insert(3, ['A1', 'c1', 300, 400, 50, 'complete'])           # exact duplicate of tile 3 with LOWER identity (written first)
        wtsv(os.path.join(d, '03_monomer_copies.tsv'), C03, rows)
        P, _ = m.paths([d], 80, 65, 0.5)
        obs = list(P[('A1', 1)][1])
        assert obs == [0] * 6, obs                                          # the duplicate is dropped and the kept tile is C, not J


def test_56_summary_shared_never_exceeds_either_set():
    """two overlapping arrays give overlapping runs; shared bp must be <= the merged bp of both sets (v4.7: step36_only < 0)"""
    with tempfile.TemporaryDirectory() as d:
        o = os.path.join(d, 'out'); os.makedirs(o)
        wtsv(os.path.join(o, '02_satellite_arrays.tsv'), A02, [['A1', 'c1', 0, 2000, 2000, 100], ['A2', 'c1', 500, 2500, 2000, 100]])
        rows = [['A1', 'c1', i * 100, i * 100 + 100, 95, 'complete'] for i in range(20)]
        rows += [['A2', 'c1', 500 + i * 100, 600 + i * 100, 95, 'complete'] for i in range(20)]
        wtsv(os.path.join(o, '03_monomer_copies.tsv'), C03, rows)
        wlines(os.path.join(o, '36_characterized_intervals.bed'), ['c1\t0\t2500\tr36'])
        dest = os.path.join(d, 'hmm'); run('56_path_hmm.py', ['--out', o, '--dest', dest, '--post', '0.5', '--train-n', '2'])
        s = rtsv(os.path.join(dest, '56_summary.tsv'))[0]
        assert float(s['shared_Mb']) <= min(float(s['hmm_Mb']), float(s['step36_Mb'])) + 1e-9, s
        assert float(s['step36_only_Mb']) >= 0 and float(s['hmm_only_Mb']) >= 0, s
        assert b'\r' not in open(os.path.join(dest, '56_runs_post0.5.bed'), 'rb').read()


# ---------------------------------------------------------------- val56_runfilter
def test_val56_benchmark_is_union():
    """two runs overlapping by 1 kb, a step-36 run covering both: frac_36_bp_kept must be 1.0, not > 1 (v4.7: 1.0021 / 1.0143)"""
    with tempfile.TemporaryDirectory() as d:
        runs = os.path.join(d, 'runs.bed'); wlines(runs, ['c1\t1000\t5000\tr1', 'c1\t4000\t8000\tr2'])
        b36 = os.path.join(d, '36.bed'); wlines(b36, ['c1\t1000\t8000\tx'])
        a02 = os.path.join(d, 'a02.tsv'); wtsv(a02, ['array_id', 'chrom', 'start_0based', 'end'], [['A1', 'c1', 1000, 8000]])
        sig = os.path.join(d, 'sig.bedgraph')
        wlines(sig, [f'c1\t{s}\t{s + 1000}\t{0.9 if 1000 <= s < 8000 else 0.01 * (s // 1000 % 5)}' for s in range(0, 40000, 1000)])
        dest = os.path.join(d, 'v'); run('val56_runfilter.py', ['--tag', 'T', '--runs', runs, '--bed36', b36, '--a02', a02, '--dest', dest, '--signal', sig, '--q', '0.9'])
        b = rtsv(os.path.join(dest, 'val56_benchmark_T.tsv'))[0]
        assert b['runs_kept'] == '2' and float(b['frac_36_bp_kept']) == 1.0, b
        assert abs(float(b['kept_Mb']) - 0.007) < 1e-9 and float(b['added_beyond_36_Mb']) == 0.0 and b['bp_rule'] == 'union', b


# ---------------------------------------------------------------- val56_signal
def test_val56_signal_long_interval_not_missed():
    """an HMM run [0, 10000) followed by three short runs inside it: a bin at 9500 is inside the HMM set (the old 3-back test missed it)"""
    with tempfile.TemporaryDirectory() as d:
        h = os.path.join(d, 'h.bed'); wlines(h, ['c1\t0\t10000\ta', 'c1\t1000\t1100\tb', 'c1\t2000\t2100\tc', 'c1\t3000\t3100\td'])
        r36 = os.path.join(d, '36.bed'); wlines(r36, ['c1\t50000\t50001\tz'])
        a02 = os.path.join(d, 'a02.tsv'); wtsv(a02, ['array_id', 'chrom', 'start_0based', 'end'], [['A1', 'c1', 0, 20000]])
        sig = os.path.join(d, 's.bedgraph'); wlines(sig, ['c1\t9000\t10000\t0.5'])            # midpoint 9500
        out = run('val56_signal.py', ['T', sig, h, r36, a02]).stdout
        line = [l for l in out.splitlines() if 'hmm_only' in l][0]
        assert 'bins       1' in line, out


# ---------------------------------------------------------------- famnew
def test_famnew_coverage_is_query_span():
    """a gappy hit whose alignment length (30) exceeds the 20-bp query: coverage = span 10 / 20 = 0.5, not 1.5"""
    with tempfile.TemporaryDirectory() as d:
        wtsv(os.path.join(d, '03_array_consensus.tsv'), ['array_id', 'monomer_class', 'consensus_sequence'], [['N1', 'C01', 'A' * 20]])
        bl = os.path.join(d, 'b.tsv')
        wlines(bl, ['N1|C01\tGar|GarSat1\t90.0\t30\t1\t10\t1\t30\t1e-5\t40\t20\t300',      # span 10 -> cov 0.5, score 45 + 1
                    'N1|C01\tMac|MacSat2\t85.0\t16\t3\t18\t1\t16\t1e-5\t30\t20\t300'])     # span 16 -> cov 0.8, score 68
        out = os.path.join(d, 'f.tsv'); run('famnew.py', ['assign', 'Gar', d, bl, out])
        r = rtsv(out)[0]
        assert r['family'] == 'MacSat2' and r['coverage'] == '0.8', r   # old rule: GarSat1 with coverage 1.5


# ---------------------------------------------------------------- faidx_lite
def test_faidx_duplicate_name_raises():
    from faidx_lite import Fai
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 'g.fa'); wlines(p, ['>a', 'ACGT', '>b x', 'GG', '>a', 'TTTT'])
        try: Fai(p); raise AssertionError('duplicate record name not refused')
        except ValueError: pass
        wlines(p, ['>a', 'ACgt', 'AC', '>b x', 'GG'])
        f = Fai(p); assert f.get('a') == 'ACGTAC' and f.sizes() == {'a': 6, 'b': 2}


# ---------------------------------------------------------------- runs_of_record
def test_runs_of_record_dominant_family_inside_interval():
    """family X has a 100-kb run touching the candidate interval by 1 kb, family Y covers 5 kb inside: Y dominates"""
    with tempfile.TemporaryDirectory() as d:
        cat = os.path.join(d, 'cat'); os.makedirs(cat)
        cols = ['run_id', 'chrom', 'start0', 'end', 'bp', 'family', 'unit_bp', 'unit_class', 'n_conf', 'element_class', 'array_id',
                'putative_centromeric_array_L1', 'tier', 'gates_passed']
        wtsv(os.path.join(cat, '59_catalogue_T.tsv'), cols, [['r1', 'c1', 0, 101000, 101000, 'X', 180, 'satellite', 500, 'satellite', 'a1', 'no', 'major', 3],
                                                              ['r2', 'c1', 102000, 107000, 5000, 'Y', 180, 'satellite', 30, 'satellite', 'a2', 'no', 'minor', 3]])
        g = os.path.join(d, 'R0', 'fClaHyb_T'); os.makedirs(os.path.join(g, 'fClaHyb_T_genome')); os.makedirs(os.path.join(g, 'fClaHyb_T_centromeres_satellites'))
        wlines(os.path.join(g, 'fClaHyb_T_genome', 'fClaHyb_T_LG.fa.fai'), ['c1\t200000\t4\t60\t61'])
        wlines(os.path.join(g, 'fClaHyb_T_centromeres_satellites', 'fClaHyb_T.centromeres.confidence.bed'), ['c1\t100000\t110000\tcen'])
        out = os.path.join(d, 'out'); run('runs_of_record.py', [cat, os.path.join(d, 'R0'), out, '--tags', 'T'])
        r = rtsv(os.path.join(out, 'T', 'centromere_check.tsv'))[0]
        assert r['dominant_family'] == 'Y' and r['satellite_bp_inside'] == '6000', r


# ---------------------------------------------------------------- 03_monomer_copies checkpoint
def test_03_checkpoint_restores_status_after_lost_status_table():
    m = load('03_monomer_copies')
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, 'g.fa'); wlines(fa, ['>c1', 'ACGT' * 5000])
        arr = os.path.join(d, 'a.tsv'); wtsv(arr, ['array_id', 'chrom', 'start_0based', 'end', 'array_length_bp', 'period_mode_bp'],
                                             [['A1', 'c1', 0, 6000, 6000, 4], ['A2', 'c1', 8000, 14000, 6000, 4]])
        out = os.path.join(d, 'o'); os.makedirs(out)
        calls = {'n': 0}
        def fake(r):
            calls['n'] += 1
            x = {k: 'NA' for k in m.STATUS_EXTRA}; x.update(library_rebuilt='yes', converged='yes', iterations=3)
            if r['array_id'] == 'A2' and calls['n'] <= 2: return {'aid': 'A2', 'status': 'FAILED:Boom:x', 'iters': [], 'cons': [], 'mono': [], 'nlib': 0, 'extra': x}
            return {'aid': r['array_id'], 'status': 'DECOMPOSED', 'iters': [], 'cons': [], 'mono': [], 'nlib': 1, 'extra': x}
        m.decompose_array = fake
        argv = sys.argv
        try:
            sys.argv = ['03', '--genome', fa, '--arrays', arr, '--tag', 'Gar', '--out', out, '--min-array-bp', '100']; m.main()
            os.remove(os.path.join(out, '03_array_status.tsv'))           # a killed pass never writes the status table
            m.main()
        finally:
            sys.argv = argv
        st = {r['array_id']: r for r in rtsv(os.path.join(out, '03_array_status.tsv'))}
        assert st['A1']['status'] == 'DECOMPOSED' and st['A1']['converged'] == 'yes', st['A1']   # was DONE_PREVIOUS_CHECKPOINT / NA
        assert st['A2']['status'] == 'DECOMPOSED', st['A2']


def test_03_park_never_overwrites():
    m = load('03_monomer_copies')
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, 't.tsv')
        for k in range(3): wlines(p, [str(k)]); m._park(p)
        assert sorted(os.listdir(d)) == ['t.tsv.stale', 't.tsv.stale2', 't.tsv.stale3']
        assert open(os.path.join(d, 't.tsv.stale')).read() == '0\n'


if __name__ == '__main__':
    n = 0
    for k, f in list(globals().items()):
        if k.startswith('test_') and callable(f): f(); n += 1; print('ok', k)
    print(n, 'tests passed')
