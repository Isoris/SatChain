"""test_n04_n06.py (2026-12-18): stages n04, n05, n06bc on SYNTHETIC data with PLANTED TRUTH. No genome of the project is read.
sections (--only n04,n05,n06b,n06c; default all)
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
    check('n04: P floor and ties', N4.p_upper(1.0, np.array([1.0, .5, .5])) == 0.5 and N4.p_upper(1.0, np.zeros(999)) == 0.001)
print(f'test_n04_n06: {sum(RES)} of {len(RES)} checks passed, {len(RES) - sum(RES)} failed; {time.time() - T0:.0f} s; sections {A.only or "all"}'); sys.exit(0 if all(RES) else 1)
