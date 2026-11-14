"""R3 review (2026-11-10) of steps 53 / 53b / 55c / o2 summary: one synthetic test per fix. Nothing real is read.
Runs both ways:  python -E -P tests/test_r3_topology_clusters.py   and   python -E -P -m pytest tests/test_r3_topology_clusters.py -q"""
import ast, collections, csv, os, random, subprocess, sys, tempfile, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.join(HERE, '..', 'satchain')


def load(name):
    spec = importlib.util.spec_from_file_location('m' + name.replace('-', '_'), os.path.join(SC, name + '.py'))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def test_53_select_units_run_mode():
    """--arrays used to be dropped in run mode; now a run is kept by its run_id or its parent array id"""
    S = load('53_array_segmentation')
    units = [dict(array_id='Gar_E1', parent='Gar_SAT1'), dict(array_id='Gar_E2', parent='Gar_SAT1'), dict(array_id='Gar_E3', parent='Gar_SAT2')]
    assert S.select_units(units, None) == units
    assert [u['array_id'] for u in S.select_units(units, {'Gar_E3'})] == ['Gar_E3']
    assert [u['array_id'] for u in S.select_units(units, {'Gar_SAT1'})] == ['Gar_E1', 'Gar_E2']
    ext = [dict(array_id='Gar_SAT1'), dict(array_id='Gar_SAT2')]               # extents mode: same as the old filter
    assert [u['array_id'] for u in S.select_units(ext, {'Gar_SAT2'})] == ['Gar_SAT2']


def test_53_overflow_bin_is_not_a_period():
    """a 25-kb random block repeated twice: every 10-mer recurs at 25,000 bp, which falls in the >= 20 kb overflow bin; that bin
    used to be returned as local_period = 20000"""
    S = load('53_array_segmentation')
    rnd = random.Random(1); blk = ''.join(rnd.choice('ACGT') for _ in range(25000)); seq = (blk + blk).encode()
    a = S.ENC[np.frombuffer(seq, np.uint8)]
    f, _ = S.window_seq_features(a, 25000)
    assert f['local_period'] != 20000, f
    assert f['period_strength'] < 0.05                                         # only chance recurrences remain below 20 kb
    assert f['strength_at_02'] > 0.9                                           # the true 25-kb recurrence is still seen by strength_at_02
    # an ordinary 171-bp satellite still gets its period
    mono = ''.join(rnd.choice('ACGT') for _ in range(171)); arr = (mono * 40).encode()
    f2, _ = S.window_seq_features(S.ENC[np.frombuffer(arr, np.uint8)], 171)
    assert f2['local_period'] == 171 and f2['period_strength'] > 0.9


def test_53b_alternate_split_follows_path_order():
    """odd / even transitions in path order, no transition across a break; the halves together are the unit's transitions"""
    T = load('53b_topology_compare')
    rnd = random.Random(3); path = []
    for i in range(400):
        path.append((i, None if i in (100, 250) else rnd.choice(['V1', 'V1', 'V2', 'U'])))
    ta, ca, tb, cb = T.alternate_split(path)
    _, tr, _ = T.stats(path, random.Random(0), 0)
    assert ta + tb == tr                                                      # every transition once, none across the breaks
    assert abs(sum(ta.values()) - sum(tb.values())) <= 1
    assert sum(ca.values()) == sum(ta.values()) and sum(cb.values()) == sum(tb.values())
    # path order: a strict ABAB... path puts every V1>V2 in one half and every V2>V1 in the other (the old count split gave both halves both)
    alt = [(i, 'V1' if i % 2 == 0 else 'V2') for i in range(41)]
    ta, _, tb, _ = T.alternate_split(alt)
    assert set(ta) == {('V1', 'V2')} and set(tb) == {('V2', 'V1')}


def test_55c_pairwise_distance_matches_broadcast():
    """the squared-norm distance matrix equals the old broadcast one (silhouette is unchanged) without the n x n x d array"""
    src = open(os.path.join(SC, '55c_cluster_kmer.py'), encoding='utf-8').read()
    ns = {'np': np, 'collections': collections}
    for node in ast.parse(src).body:
        if isinstance(node, ast.FunctionDef) and node.name in ('pdist_euclid', 'silhouette'): exec(compile(ast.Module([node], []), '55c', 'exec'), ns)
    Z = np.random.default_rng(5).normal(size=(300, 20))
    old = np.sqrt(((Z[:, None] - Z[None]) ** 2).sum(2))
    assert np.allclose(ns['pdist_euclid'](Z), old, atol=1e-9)
    lab = (Z[:, 0] > 0).astype(int)
    s = ns['silhouette'](Z, lab, np.random.default_rng(7), n=200)
    # brute force on the same subsample
    i = np.random.default_rng(7).choice(300, 200, replace=False); Zs, ls = Z[i], lab[i]; D = np.sqrt(((Zs[:, None] - Zs[None]) ** 2).sum(2)); v = []
    for q in range(200):
        same = ls == ls[q]; same[q] = False; a = D[q, same].mean(); b = D[q, ls != ls[q]].mean(); v.append((b - a) / max(a, b))
    assert abs(s - float(np.mean(v))) < 1e-9


def test_o2_summary_topologies_only():
    """the workflow call (--topologies G:existing=... --catalogue G=..., no --scratch) used to stop with 'no catalogue for Mac'"""
    d = tempfile.mkdtemp(prefix='r3_o2_')
    top = os.path.join(d, 'top.tsv'); cat = os.path.join(d, 'cat.tsv')
    with open(top, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(['array_id', 'unit', 'start0', 'end', 'order2_z', 'order2_excess_bits', 'memory_z', 'var_n_trans', 'n_trans', 'order2_top_context', 'order2_sims'])
        for k, z in enumerate([5.0, 0.1, 4.0, -1.0, 'NA']):
            w.writerow([f'Gar_E{k}', 'array', 0, 1000, z, 0.2, 1.0, 300, 300, 'a>b:c', 100])
        w.writerow(['Gar_E0', 'seg1', 0, 500, 9.0, 0.2, 1.0, 300, 300, 'x', 100])
    with open(cat, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(['run_id', 'family', 'unit_bp'])
        for k in range(5): w.writerow([f'Gar_E{k}', 'GarSat01', 171])
    r = subprocess.run([sys.executable, '-E', '-P', os.path.join(SC, '53b_o2_summary.py'), '--topologies', f'Gar:existing={top}', '--catalogue', f'Gar={cat}',
                        '--dest', d], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    sw = list(csv.DictReader(open(os.path.join(d, '53b_o2_sweep.tsv')), delimiter='\t'))
    assert {x['genome'] for x in sw} == {'Gar'}
    x = next(x for x in sw if x['min_transitions_variant_only'] == '20' and x['q_cut'] == '0.05' and x['excess_floor_bits'] == '0.0')
    assert (x['n_runs'], x['n_testable'], x['n_reported'], x['n_hits']) == ('5', '4', '4', '2'), x


if __name__ == '__main__':
    for k, f in list(globals().items()):
        if k.startswith('test_') and callable(f): f(); print('ok', k)
