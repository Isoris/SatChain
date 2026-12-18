"""n10_spacing.py (stage n10; 2026-12-18, lane WL143, author idea of 18 Dec 2026): stretches of an array copied inside the array, found from the
SPACING of the interruptions alone. Element sequences are not used for the call; they are the independent check.
  unit      array = interruptions of one host motif on one chromosome, at most 200 bp apart, one strand, >= 12 spacers (bp between neighbours)
  score     best local alignment without gaps of the spacer series with itself, shifted by >= 5 spacers: an equal spacer scores -log2(its share in
            the array), an unequal one -4. Every shift is tested, so a copy up- or downstream is found; which copy came first is NOT known
  two nulls spacers randomised inside windows of 8; random order with the same neighbouring pairs (Euler). P = the larger; 499 draws, then 9,999
            fresh draws when P <= 0.02. Call: BH q <= 0.05 per genome and >= 5 equal spacers
  controls  calibrate: three negative controls (gate: lower 99 % bound of the share with P <= 0.05 is <= 0.05) and planted copies
  units     (both copies together) / (distance between their starts), for copies side by side: about 2 = one duplicated stretch; >= 2.5 = a short
            tandem repeat of 3 or more units, which this test also calls (independent check, 18 Dec 2026): counted apart in the summary
  not shown mechanism, date, function; assembly errors (check the reads); arrays with both strands (inverted copies) are counted, not tested
usage: python -B -P -X utf8 code/n_series/n10_spacing.py calibrate|run --run <run root> --out-dir <dir> --genomes Gar Mac [--workers 2]
`run` refuses without a passed calibration of the same input."""
import argparse, collections, json, os, random, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import beta
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from n_series.common import CHECK_COLUMNS, check_row, log_to, md5, read_tsv, write_tsv
MISMATCH, SHIFT, MIN_SPACERS, MAX_GAP, WINDOW, MIN_EQUAL, ALPHA = 4., 5, 12, 200, 8, 5, .05
CONTROLS = ('N1', 'N2', 'N5', 'POS_8_0', 'POS_8_0.2', 'POS_15_0', 'POS_15_0.2', 'POS_30_0', 'POS_30_0.2')
COLS = 'haplotype motif chrom start0 end strand blocks spacers P P_windows P_pairs score first second length equal_spacers elements_paired elements_same_sequence P_sequence different_elements copy1_start0 copy1_end copy2_start0 copy2_end distance_bp placement units q called'.split()


def table(run, g): return f'{run}/epath/compounds/{g}_interruptions.tsv'


def arrays(rows, max_gap=MAX_GAP, min_spacers=MIN_SPACERS):
    """interruption rows of one genome -> (arrays, number of arrays with both strands). Spacers in the reading direction of the motif"""
    raw = collections.defaultdict(list); out, mixed = [], 0
    for r in rows: raw[(r['motif'], r['chrom'])].append((int(r['start0']), int(r['end']), r['flank_strand'], r['sequence_motif_reading'], r['block']))
    for (m, c), v in raw.items():
        v.sort(); U = [[v[0]]]
        for x in v[1:]:
            if x[0] - U[-1][-1][1] <= max_gap: U[-1].append(x)
            else: U.append([x])
        for u in U:
            if len(u) < min_spacers + 1: continue
            st = {x[2] for x in u}
            if len(st) > 1 or not st <= {'+', '-'}: mixed += 1; continue
            if st == {'-'}: u = u[::-1]
            gap = np.array([max(0, max(a[0], b[0]) - min(a[1], b[1])) for a, b in zip(u[:-1], u[1:])])
            out.append(dict(motif=m, chrom=c, start=min(x[0] for x in u), end=max(x[1] for x in u), gap=gap, seq=[x[3] for x in u], pos=[(x[0], x[1]) for x in u],
                            blocks=';'.join(dict.fromkeys(x[4] for x in u)), strand=st.pop()))
    return out, mixed


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty(len(p))
    q[o] = np.minimum(np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1], 1); return q


def window_orders(n, B, w, R):
    """(B, n) index arrays: order randomised inside windows of w, random start of the windows per draw"""
    win = (np.arange(n)[None, :] + R.integers(0, w, size=(B, 1))) // w; return np.argsort(win + R.random((B, n)), axis=1)


def euler(c, R):
    """random order with the same counts of neighbouring pairs, first and last kept; every such order equally likely (Wilson's algorithm)"""
    E = collections.defaultdict(list)
    for a, b in zip(c[:-1], c[1:]): E[a].append(b)
    r = random.Random(int(R.integers(2 ** 62))); end = c[-1]; ok = {end}; last = {}
    for v in E:
        u = v
        while u not in ok: last[u] = int(r.random() * len(E[u])); u = E[u][last[u]]
        u = v
        while u not in ok: ok.add(u); u = E[u][last[u]]
    L = {}
    for v, e in E.items():
        e = e[:]
        if v == end: r.shuffle(e)
        else: x = e.pop(last[v]); r.shuffle(e); e.append(x)
        e.reverse(); L[v] = e
    u = c[0]; out = [u]
    while L.get(u): u = L[u].pop(); out.append(u)
    assert len(out) == len(c); return out


def coder(gap): _, c, n = np.unique(gap, return_inverse=True, return_counts=True); return c.astype(np.int32), (-np.log2(n / n.sum())).astype(np.float32)


def best(M, w):
    """best score per row of M (one spacer series per row)"""
    B, n = M.shape; top = np.zeros(B, np.float32); X = w[M]
    for d in range(SHIFT, n - 4):
        c = np.cumsum(np.where(M[:, d:] == M[:, :-d], X[:, d:], -MISMATCH), 1, dtype=np.float32); lo = np.minimum.accumulate(c, 1)
        lo = np.minimum(np.concatenate([np.zeros((B, 1), np.float32), lo[:, :-1]], 1), 0); np.maximum(top, (c - lo).max(1), out=top)
    return top


def where(c, w):
    """(score, first spacer of copy 1, first spacer of copy 2, length) of the best alignment"""
    b = (0., 0, 0, 0)
    for d in range(SHIFT, len(c) - 4):
        k = 0.; a = 0
        for i, x in enumerate(np.where(c[d:] == c[:-d], w[c[d:]], -MISMATCH)):
            if k <= 0: k, a = 0., i
            k += float(x)
            if k > b[0] + 1e-6: b = (k, a, a + d, i - a + 1)
    return b


def p_value(c, w, o, R, B, kind):
    ge = done = 0; st = max(10, min(500, 40_000 // len(c)))
    while done < B:
        b = min(st, B - done)
        M = c[window_orders(len(c), b, WINDOW, R)] if kind == 'windows' else np.array([euler(c.tolist(), R) for _ in range(b)], np.int32)
        ge += int((best(M, w) >= o - 1e-3).sum()); done += b
    return (1 + ge) / (B + 1)


def test(gap, R, fine=True):
    c, w = coder(gap)
    if len(w) < 3: return None
    o = float(best(c[None, :], w)[0]); p = p_value(c, w, o, R, 499, 'windows'); e = p_value(c, w, o, R, 499, 'pairs') if p <= ALPHA else 0
    if fine and 0 < max(p, e) <= .02: p, e = p_value(c, w, o, R, 9_999, 'windows'), p_value(c, w, o, R, 9_999, 'pairs')
    return max(p, e), p, e, o, c, w


def real(job):
    run, g, k, T = job; R = np.random.default_rng([77, k, ord(g[0])]); out = []
    for u in arrays(read_tsv(table(run, g)))[0][k::T]:
        r = test(u['gap'], R)
        if r is None: continue
        v, i, j, l = where(r[4], r[5]); assert abs(v - r[3]) < .1, (v, r[3])
        x, y = u['gap'][i:i + l], u['gap'][j:j + l]; s, t = np.array(u['seq'][i + 1:i + l]), np.array(u['seq'][j + 1:j + l]); m = min(l, j - i)
        eq = int((s == t).sum()); ps = (1 + sum(int((s == R.permutation(t)).sum()) >= eq for _ in range(9_999))) / 10_000 if r[0] <= ALPHA and l > 5 else ''
        P = u['pos']; span = lambda q: (min(P[q][0], P[q + l][0]), max(P[q][1], P[q + l][1])); A, B = span(i), span(j)
        out.append(dict(haplotype=g, motif=u['motif'], chrom=u['chrom'], start0=u['start'], end=u['end'], strand=u['strand'], blocks=u['blocks'], spacers=len(u['gap']), P=r[0], P_windows=r[1],
                        P_pairs=r[2], score=round(r[3], 2), first=i, second=j, length=l, equal_spacers=int((x == y).sum()), elements_paired=len(s), elements_same_sequence=eq, P_sequence=ps,
                        different_elements=len(set(s)), copy1_start0=A[0], copy1_end=A[1], copy2_start0=B[0], copy2_end=B[1], distance_bp=abs(B[0] - A[0]), placement='side by side' if j - i <= l + 2 else 'apart', units=round((max(A[1], B[1]) - min(A[0], B[0])) / max(1, abs(B[0] - A[0])), 2)))
    return out


def control(job):
    run, g, kind, n = job; R = np.random.default_rng([5, sum(map(ord, kind)), ord(g[0])]); D = [u['gap'] for u in arrays(read_tsv(table(run, g)))[0]]; h = m = 0; big = [z for z in D if 50 <= len(z) <= 300]
    for _ in range(n if D else 0):
        x = D[int(R.integers(len(D)))]
        if kind == 'N1': x = R.permutation(x)
        elif kind == 'N2': x = x[window_orders(len(x), 1, 16, R)[0]]
        elif kind == 'N5': x = np.array(euler(x.tolist(), R))
        else:
            if not big: break
            size, bad = int(kind.split('_')[1]), float(kind.split('_')[2]); x = R.permutation(big[int(R.integers(len(big)))]); s = int(R.integers(0, len(x) - size)); seg = x[s:s + size].copy()
            f = R.random(size) < bad; seg[f] = R.choice(x, int(f.sum())); q = int(R.choice([z for z in range(len(x) + 1) if z <= s or z >= s + size])); x = np.concatenate([x[:q], seg, x[q:]])
        r = test(x, R, False)
        if r: m += 1; h += r[0] <= ALPHA
    return dict(haplotype=g, control=kind, P_le_005=h, n=m, share=round(h / m, 4) if m else '', lower_99=(round(float(beta.ppf(.01, h, m - h + 1)), 4) if h else 0.) if m else '')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('mode', choices=('calibrate', 'run'))
    ap.add_argument('--run', required=True); ap.add_argument('--out-dir', required=True); ap.add_argument('--genomes', nargs='+', required=True); ap.add_argument('--workers', type=int, default=2)
    ap.add_argument('--replicates', type=int, default=200, help='per negative control; a planted control uses a fifth')
    a = ap.parse_args(argv); log = log_to(time.time()); run = a.run.replace('\\', '/').rstrip('/'); o = a.out_dir.replace('\\', '/').rstrip('/'); gate = f'{o}/N10_GATE.json'; inp = {g: md5(table(run, g)) for g in a.genomes}
    if a.mode == 'calibrate':
        rows = []
        with ProcessPoolExecutor(a.workers) as ex:
            for r in ex.map(control, [(run, g, k, a.replicates if k[0] == 'N' else max(1, a.replicates // 5)) for g in a.genomes for k in CONTROLS]): rows.append(r); log(*r.values())
        write_tsv(f'{o}/N10_calibration.tsv', rows, list(rows[0])); ok = all(r['n'] and r['lower_99'] <= ALPHA for r in rows if r['control'][0] == 'N')
        with open(gate, 'w', encoding='utf-8') as fh: json.dump(dict(state='PASS' if ok else 'FAIL', inputs=inp), fh, indent=1)
        log('GATE', 'PASS' if ok else 'FAIL'); return int(not ok)
    G = {}
    if os.path.isfile(gate):
        with open(gate, encoding='utf-8') as fh: G = json.load(fh)
    if G.get('state') != 'PASS' or G.get('inputs') != inp: sys.exit('!! n10: no passed calibration of this input (run `calibrate` first)')
    with ProcessPoolExecutor(a.workers) as ex: X = [r for x in ex.map(real, [(run, g, k, 8) for g in a.genomes for k in range(8)], chunksize=1) for r in x]
    S, C, out = [], [], []
    for g in a.genomes:
        D = [r for r in X if r['haplotype'] == g]; mixed = arrays(read_tsv(table(run, g)))[1]
        for r, v in zip(D, bh([r['P'] for r in D]) if D else []): r['q'] = round(float(v), 5); r['called'] = int(v <= ALPHA and r['equal_spacers'] >= MIN_EQUAL)
        K = [r for r in D if r['called']]; ps = [r['P_sequence'] for r in K if r['P_sequence'] != '']; out += D
        S.append(dict(haplotype=g, arrays_tested=len(D), called=len(K), side_by_side=sum(r['placement'] == 'side by side' for r in K), apart=sum(r['placement'] == 'apart' for r in K), tandem_of_3_or_more_units=sum(r['placement'] == 'side by side' and r['units'] >= 2.5 for r in K),
                      sequences_agree_P_le_005=sum(p <= ALPHA for p in ps), sequences_testable=len(ps), both_strands_not_tested=mixed)); log(*S[-1].items())
        C.append(check_row('copies_inside_array', g, len(D), sum(not (r['start0'] <= min(r['copy1_start0'], r['copy2_start0']) and max(r['copy1_end'], r['copy2_end']) <= r['end']) for r in D), 'both copies lie inside their array'))
    write_tsv(f'{o}/N10_arrays.tsv', out, COLS); write_tsv(f'{o}/N10_summary.tsv', S, list(S[0])); write_tsv(f'{o}/CHECKS.tsv', C, CHECK_COLUMNS)
    return int(any(c['result'] == 'FAIL' for c in C))


if __name__ == '__main__': sys.exit(main())
