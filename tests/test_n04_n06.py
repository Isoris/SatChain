"""test_n04_n06.py (2026-12-18): stages n04, n05, n06bc on SYNTHETIC data with PLANTED TRUTH. No genome of the project is read.
sections (--only n04,groups,n05,n06b,n06c; default all)
usage: python -B -P -X utf8 tests/test_n04_n06.py [--only n04]"""
import argparse, collections, math, os, random, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'code'))
import module_order as MO
from n_series import block_order as BO, n04_order as N4, n04_n06_contract as K
ap = argparse.ArgumentParser(); ap.add_argument('--only', default=''); A = ap.parse_args(); ONLY = {x for x in A.only.split(',') if x}; T0 = time.time(); RES = []
def want(s): return not ONLY or s in ONLY
def check(name, ok, detail=''): RES.append(bool(ok)); print(('PASS  ' if ok else 'FAIL  ') + name + (f'   [{detail}]' if not ok else ''), flush=True)


def slow_band(x, lo, hi):
    """module_order.sw restricted to a band, plain loops"""
    n = len(x); H = np.zeros((n + 1, n + 1)); P = np.zeros((n + 1, n + 1), int)
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            if not lo <= j - i <= hi: continue
            d = H[i - 1, j - 1] + (2 if x[i - 1] == x[j - 1] else -2); u = H[i - 1, j] - 1; l = H[i, j - 1] - 1; m = max(0, d, u, l); H[i, j] = m; P[i, j] = 0 if m == 0 else 1 if m == d else 2 if m == u else 3
    i, j = np.unravel_index(np.argmax(H), H.shape); s = H[i, j]; pr = []
    while i > 0 and j > 0 and P[i, j]:
        if P[i, j] == 1: pr.append((i - 1, j - 1)); i -= 1; j -= 1
        elif P[i, j] == 2: i -= 1
        else: j -= 1
    return s, pr


if want('n04'):
    r = random.Random(1); bad = bad2 = 0
    for _ in range(150):
        n = r.randint(2, 26); X = np.array([[r.randrange(r.choice([2, 4, 7])) for _ in range(n)] for _ in range(5)]); C, W, m = BO.collapse(X); s, mk, npr = BO.align(C); lo, hi = r.choice(K.BANDS); sb, mb, _ = BO.align(C, lo, hi)
        for b in range(5):
            x = list(C[b][:m[b]]); s0, pr = MO.sw(x); same = [(i, j) for i, j in pr if x[i] == x[j]]; bad += s0 != s[b] or {z for p in same for z in p} != set(np.flatnonzero(mk[b])) or len(same) != npr[b] or W[b].sum() != n
            s1, pr = slow_band(x, lo, hi); bad2 += s1 != sb[b] or {z for i, j in pr if x[i] == x[j] for z in (i, j)} != set(np.flatnonzero(mb[b]))
    check('n04: batched alignment = module_order.sw (score, pairs, ties) on 750 strings', bad == 0, bad); check('n04: banded alignment = plain loops on 750 strings', bad2 == 0, bad2)
    bl = [(0, 1), (2,), (0, 1), (3, 3, 4), (5,)]; X = BO.permute(bl, 400, np.random.default_rng(3)); ok = True
    valid = set()
    import itertools
    for p in itertools.permutations(bl): valid.add(tuple(t for b in p for t in b))
    cnt = collections.Counter(map(tuple, X.tolist())); check('n04: a permutation keeps the block multiset and the order inside blocks', set(cnt) <= valid and all(sorted(x) == sorted(t for b in bl for t in b) for x in cnt))
    check('n04: number of distinct orders = enumeration (60)', round(BO.arrangements(bl)) == 60 and len(set(itertools.permutations(bl))) == 60); check('n04: all orders are drawn', len(cnt) >= 55, len(cnt))
    check('n04: blocks split at gap > cut only', BO.blocks_of(list('abcd'), [50, 51, 10], 50) == [('a', 'b'), ('c', 'd')])
    check('n04: identical blocks, few copies, few orders are refused', [N4.structural(x)[:10] for x in ([(0, 1)] * 5, [(0,), (1,)], [(0, 1, 2), (3, 4, 5)])] == ['all blocks', 'fewer than', 'fewer than'])
    c = BO.coverage(np.array([[0, 1, 2, 3] * 4, list(range(16))])); check('n04: planted tandem module covers 1, a string without repeat covers 0', c.tolist() == [1.0, 0.0], c)
    c = BO.coverage(np.array([[0, 1, 0, 1, 0, 1, 0, 1]]), 1, 99, True); check('n04: filters refuse a pattern of two labels', c[0] == 0)
    mod = [(0, 1), (2,), (3, 4), (5,)]; t = N4.test_unit(mod * 4, 'x', 199); t2 = N4.test_unit(mod * 4, 'x', 199); check('n04: planted module of 4 blocks x 4 copies is called by both tests', t['p'] <= .05 and t['p_search'] <= .05, (t['p'], t['p_search']))
    check('n04: same key, same result', t['p'] == t2['p'] and (t['cov_null'] == t2['cov_null']).all() and (t['max_null'] == t2['max_null']).all())
    rr = lambda a, b: N4.rate_row('null', 'x', [0.01] * a + [1.0] * (1000 - a), [0.01] * b + [1.0] * (1000 - b), 1000); g = [[v['state'] for v in N4.gate_of(rr(*x)).values()] for x in ((50, 50), (91, 50), (91, 208))]; check('n04: one failing null cell closes the gate of that test only', g == [['ELIGIBLE'] * 2, ['NOT_ELIGIBLE', 'ELIGIBLE'], ['NOT_ELIGIBLE'] * 2], g)
    check('n04: P floor and ties', N4.p_upper(1.0, np.array([1.0, .5, .5])) == 0.5 and N4.p_upper(1.0, np.zeros(999)) == 0.001)

if want('groups'):
    import tempfile
    from n_series import copy_groups as CG, n06bc_origin_properties as N6
    from n_series.common import scan_namespace, write_tsv
    H = ['copy_id', 'haplotype', 'chrom', 'start0', 'end', 'strand', 'sequence_reading', 'host_motif', 'run_id', 'chain_id', 'locus_id', 'entry_id', 'entry_state', 'reference_sequence']; LONG = 'GATTCGGATTCGGATT'
    Q = [LONG, LONG[:8], 'TTGGA', LONG]; rows = []; at = 100
    for k, q in enumerate(Q): rows.append(dict(zip(H, [f'c{k}', 'H', 'chr1', at, at + len(q), '+', q, 'AC', 'H_AC:1', 'H_AC:1.M0', 'L1', 'E1' if k != 2 else 'E2', 'element', LONG if k != 2 else 'TTGGA']))); at += len(q) + 30
    with tempfile.TemporaryDirectory() as d:
        write_tsv(f'{d}/E_copies.tsv.gz', rows, H, gz=True); C = CG.load_copies(d); c = CG.chains(C)[0]; T = {x['token']: x for x in CG.group_table(C)}
        check('groups: default = the entries of the inventory', c['tok'] == ['E1+', 'E1+', 'E2+', 'E1+'] and c['gaps'] == [30, 30, 30] and (T['E1']['copies'], T['E1']['copies_length_ok']) == (3, 2), (c, T['E1']))
        write_tsv(f'{d}/g.tsv', [dict(copy_id=f'c{k}', group_id=g) for k, g in enumerate(('A', '', 'B', 'A'))], ['copy_id', 'group_id']); C = CG.load_copies(d, f'{d}/g.tsv'); c = CG.chains(C)[0]; T = {x['token']: x for x in CG.group_table(C)}
        check('groups: a copy without annotation is no token and the gap spans it', c['tok'] == ['A+', 'B+', 'A+'] and c['gaps'] == [30 + 8 + 30, 30] and T['A']['copies'] == 2 and T['A']['ref'] == LONG, c)
        tk = lambda bp: write_tsv(f'{d}/t.tsv', [dict(copy_id=f'c{k}', token_id=g, token_state='element' if g else '', token_reference_bp=bp if g == 'A' else 5 if g else '') for k, g in enumerate(('A', 'A', 'B', 'A'))], ['copy_id', 'token_id', 'token_state', 'token_reference_bp'])
        tk(8); T = {x['token']: x for x in CG.group_table(CG.load_copies(d, f'{d}/t.tsv'))}; check('groups: token_id columns; the reference has the stated length', T['A']['ref'] == LONG[:8] and T['A']['modal'] == LONG and T['A']['state'] == 'element', T['A']); tk(9)
        try: CG.load_copies(d, f'{d}/t.tsv'); ok = False
        except SystemExit: ok = True
        check('groups: a reference length without a reading is refused', ok)
        write_tsv(f'{d}/bad.tsv', [dict(copy_id='c0', group_id='A')], ['copy_id', 'group_id'])
        try: CG.load_copies(d, f'{d}/bad.tsv'); ok = False
        except SystemExit: ok = True
        check('groups: a table that misses copies is refused', ok); check('groups: length bins are those of the scan', tuple(scan_namespace()['LBINS']) == N6.BINS)

if want('n05'):
    from n_series import n05_junctions as N5
    check('n05: minimum pairwise identity by hand', N5.min_identity(['ACGTACGTAC', 'ACGTACGTAC', 'ACGTACGTTT']) == 80.0)
    check('n05: an inverted member is compared in both orientations', N5.min_identity(['AACCGGTTAC', N5.rc('AACCGGTTAC')], True) == 100)
    class FA:
        S = 'TTTTTGGACGTACCCCC' + 'A' * 20 + 'GAGAAGGACGTACCCGA'
        def get(self, c, a, b): return self.S[max(0, a):b]
    i = FA.S.index('ACGTA'); j = FA.S.index('ACGTA', i + 1); x = N5.shared_extent(FA(), [dict(chrom='c', s=i, e=i + 5), dict(chrom='c', s=j, e=j + 5)], 10); check('n05: shared extent around the junctions', x == (2, 3), x)
    f = dict(host_motif='AC', junctions=5, length_median=47, gc=.4, complexity=.8, same_left_entry=1, same_right_entry=1)
    check('n05: calipers', N5.calipers(f, dict(f, length_median=58)) == '' and N5.calipers(f, dict(f, length_median=60, gc=.6, host_motif='AG')) == 'host motif;length;GC')
    c = N5.calibration(1000); check('n05: rank test holds its level; no call is possible with 10 sets; ties remove power', all(x['false_call_rate'] < .075 for x in c) and all(x['power_identical_focal'] == 0 for x in c if x['natural_sets'] <= 10) and all(x['power_identical_focal'] < .05 for x in c if x['natural_sets'] == 200 and x['share_fully_identical'] >= .3), c)

if want('n06b') or want('n06c'): from n_series import n06bc_origin_properties as N6
if want('n06b'):
    check('n06b: edits and phases', N6.nearest('ACACACAC', 'AC') == (0, 1) and N6.nearest('ACAGACAC', 'AC') == (1, 1) and N6.nearest('GGGG', 'AC') == (4, 2))
    L, e = 5, .07; tot = sum(math.comb(L, d) * 3 ** d * N6.expected(1, d, L, e) for d in range(L + 1)); check('n06b: the probabilities of all sequences sum to 1', abs(tot - 1) < 1e-12, tot)
    g = np.linspace(.001, .9, 2000); check('n06b: the largest expectation is at d / L', abs(g[np.argmax([N6.expected(1e6, 4, 20, x) for x in g])] - .2) < 1e-3)
    check('n06b: class of an easy and of an impossible sequence', N6.classify(1e6, 1, 10, 5)[0] == N6.CLASSES[1] and N6.classify(1e6, 12, 30, 50)[0] == N6.CLASSES[3])
    check('n06b: chromosomes expected', abs(N6.chrom_expected(2, [.5, .5]) - 1.5) < 1e-12 and abs(N6.chrom_expected(1, [.2, .8]) - 1) < 1e-12)
if want('n06c'):
    check('n06c: dyad on planted hairpins', N6.dyad('GATTCGAATC') == 1.0 and N6.dyad('AAAAAAAA') == 0 and N6.dyad('GGCAAAGCC') == 6 / 9, (N6.dyad('GATTCGAATC'), N6.dyad('GGCAAAGCC')))
    r = np.random.default_rng(1); T = [dict(id=i, hap='H', stratum=f's{i % 12}', p=2, bin='13-20', length=int(r.integers(13, 21)), gc=float(r.random()), copies=1, loci=1) for i in range(360)]; D = N6.Design(T + [dict(T[0], stratum='tiny')], 'H', 'gc')
    check('n06c: a small stratum is left out and counted', (D.n, D.small, D.total) == (360, 1, 361), (D.n, D.small, D.total)); check('n06c: a permutation never leaves its stratum', (D.st[D.order(50, r)] == D.st).all())
    y = np.exp(D.x * 2 + r.standard_normal(360) * .5); e, p = D.p(y, 999, r); lo, hi = D.boot(y, 300, r); check('n06c: planted association found, interval holds it', p == .001 and lo < e < hi and e > .5, (e, p, lo, hi))
    v = np.mean([D.p(N6.abundance(D, 'grows with length', r), 199, r)[1] <= .05 for _ in range(300)]); check('n06c: abundance that follows length gives no excess of calls', v < .1, v)
    check('n06c: BH by hand', np.allclose(N6.bh([.01, .04, .03, .5]), [.04, .16 / 3, .16 / 3, .5]))
print(f'test_n04_n06:{sum(RES)} of {len(RES)} checks passed, {len(RES) - sum(RES)} failed; {time.time() - T0:.0f} s; sections {A.only or "all"}'); sys.exit(0 if all(RES) else 1)
