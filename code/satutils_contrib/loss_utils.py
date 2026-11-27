"""loss_utils.py (contributor: pipeline loss audit M095, 2026-11-17). Reusable functions of the audit: interval arithmetic, the periodicity
score of a sequence at a given unit length, tile chaining, gene clusters, unit-multiple test, neighbour identity of repeated blocks, and
the detector-row helper. Functions only; no project paths; inputs are plain sequences, lists, numpy arrays. Candidates for code/satutils/:
intervals -> a new satutils.intervals; periodicity -> satutils.seq (next to self_period); detectors -> satutils.detect.
Self-test: python -E -P code/satutils_contrib/loss_utils.py"""
import bisect, collections, random
import numpy as np

DETECTOR_COLUMNS = ['detector', 'genome', 'locus', 'chrom', 'start0', 'end', 'item', 'count', 'frequency', 'confidence', 'evidence']


# ---------------------------------------------------------------- intervals (half-open, 0-based)
def union(iv):
    """Merge overlapping or touching intervals. Input: iterable of (start, end). Output: sorted list of [start, end]. No threshold."""
    m = []
    for s, e in sorted(iv):
        if m and s <= m[-1][1]:
            if e > m[-1][1]: m[-1][1] = e
        else: m.append([s, e])
    return m


def total_bp(merged):
    """bp of a merged interval list."""
    return sum(e - s for s, e in merged)


def intersect(X, Y):
    """Intersection of two MERGED sorted interval lists -> merged list."""
    out = []; j = 0
    for s, e in X:
        while j < len(Y) and Y[j][1] <= s: j += 1
        k = j
        while k < len(Y) and Y[k][0] < e:
            a = max(s, Y[k][0]); b = min(e, Y[k][1])
            if b > a: out.append([a, b])
            k += 1
    return out


def subtract(X, Y):
    """X minus Y for two MERGED sorted interval lists -> merged list."""
    out = []; j = 0
    for s, e in X:
        cur = s
        while j < len(Y) and Y[j][1] <= s: j += 1
        k = j
        while k < len(Y) and Y[k][0] < e:
            if Y[k][0] > cur: out.append([cur, Y[k][0]])
            cur = max(cur, Y[k][1]); k += 1
        if cur < e: out.append([cur, e])
    return out


def covered_bp(merged, s, e):
    """bp of [s, e) covered by a MERGED sorted interval list (bisect; no look-back constant needed because the list is merged)."""
    i = max(0, bisect.bisect_right([x[0] for x in merged], s) - 1) if merged else 0; t = 0
    while i < len(merged) and merged[i][0] < e:
        t += max(0, min(e, merged[i][1]) - max(s, merged[i][0])); i += 1
    return t


def first_missing_level(s, e, levels, min_share=0.5):
    """Drop-out level of an item. levels: ordered list of (name, merged intervals) from the earliest pipeline level to the last. Returns the
    name of the first level that covers < min_share (default 0.5) of [s, e), or 'kept' when every level holds it."""
    for name, iv in levels:
        if covered_bp(iv, s, e) < min_share * (e - s): return name
    return 'kept'


# ---------------------------------------------------------------- periodicity of a sequence at a unit length
def _idl(a, ok, d):
    if d <= 0 or d >= len(a): return float('nan')
    m = ok[:-d] & ok[d:]; n = int(m.sum())
    return float(((a[:-d] == a[d:]) & m).sum() / n) if n > 50 else float('nan')


def periodicity_score(seq, L, cap=20000):
    """Is a sequence a tandem repeat of unit L (or L / n)? Ungapped self-identity at lag L minus the larger self-identity at the
    non-harmonic lags 0.73 L and 1.37 L. Input: seq (str or bytes, N ignored), L (unit, bp). Output: (score, identity at L); (nan, nan)
    when L < 7 or the sequence is shorter than 2 L. The lag is searched within +/- tol (0 bp for L < 25, 1 bp for 25-75, 2 % above).
    Sequences longer than cap (20,000) are cut to their middle. Threshold to call 'periodic' (PERIODIC_EXCESS): 0.08 gave <= 1 % false
    positives on random genome windows of both fClaHyb haplotypes and a recall of 0.72 / 0.51 on supported classes; recalibrate per genome
    with random windows. Weak for 25-79-bp units with indel-rich copies (ungapped)."""
    L = int(round(L)); n = len(seq)
    if L < 7 or n < 2 * L or n - 1.4 * L < 60: return float('nan'), float('nan')
    if n > cap: m = n // 2; seq = seq[m - cap // 2:m + cap // 2]
    a = np.frombuffer(seq.encode() if isinstance(seq, str) else bytes(seq), dtype=np.uint8); a = np.where(a >= 97, a - 32, a); ok = a != 78
    tol = 0 if L < 25 else 1 if L <= 75 else int(round(0.02 * L))

    def f(d):
        v = [x for x in (_idl(a, ok, k) for k in range(d - tol, d + tol + 1)) if x == x]
        return max(v) if v else float('nan')
    x = f(L); nul = [v for v in (f(int(round(0.73 * L))), f(int(round(1.37 * L)))) if v == v]
    return (x - max(nul), x) if x == x and nul else (float('nan'), float('nan'))


def periodic_windows(seq, L, threshold, offset=0):
    """Sub-intervals of a sequence that are periodic at unit L. Windows of max(500, 5 L) bp, step half a window; a window passes when
    periodicity_score >= threshold (PERIODIC_EXCESS_LOCAL; calibrate as a high quantile, e.g. 0.999, of the same statistic on random
    windows: 0.060 Gar / 0.092 Mac). Output: merged list of [start, end, best score] in the coordinates of seq + offset."""
    w = int(max(500, 5 * L)); out = []
    for ws in range(0, max(1, len(seq) - w + 1), max(1, w // 2)):
        sc, _ = periodicity_score(seq[ws:ws + w], L)
        if sc == sc and sc >= threshold:
            if out and ws + offset <= out[-1][1]: out[-1][1] = ws + w + offset; out[-1][2] = max(out[-1][2], sc)
            else: out.append([ws + offset, ws + w + offset, sc])
    return out


def calibrate_threshold(null_scores, max_false_positive=0.01, grid=(0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.25, 0.30, 0.40)):
    """Smallest cut of the grid whose share of null scores at or above it is <= max_false_positive (default 1 %). Returns (cut, rate)."""
    v = np.asarray([x for x in null_scores if x == x])
    for c in grid:
        if (v >= c).mean() <= max_false_positive: return c, float((v >= c).mean())
    return grid[-1], float((v >= grid[-1]).mean())


# ---------------------------------------------------------------- step-03 tiles
def tile_symbol(identity, complete, conf=80.0, weak=65.0):
    """The observation symbol of 56_path_hmm for one tile: 'C' complete and identity >= conf (80), 'W' identity >= weak (65) otherwise,
    'J' below weak."""
    return 'C' if complete and identity >= conf else 'W' if identity >= weak else 'J'


def chain_tiles(tiles, gap_units=1.0):
    """Chain neighbouring tiles of one array into stretches. tiles: list of (start, end, label) sorted by start. Two tiles join when the
    gap between them is <= gap_units (default 1) x the longer of the two tiles. Output: list of dicts start0, end, n_tiles, tile_bp,
    unit_bp (median tile length), label (dominant by bp), n_labels, dominant_share."""
    out = []; cur = []
    for t in tiles:
        if cur and t[0] - cur[-1][1] > gap_units * max(cur[-1][1] - cur[-1][0], t[1] - t[0]): out.append(cur); cur = []
        cur.append(t)
    if cur: out.append(cur)
    res = []
    for c in out:
        lb = collections.Counter()
        for s, e, l in c: lb[l] += e - s
        bp = sum(e - s for s, e, _ in c); dom = lb.most_common(1)[0]
        res.append(dict(start0=c[0][0], end=c[-1][1], n_tiles=len(c), tile_bp=bp, unit_bp=int(np.median([e - s for s, e, _ in c])), label=dom[0], n_labels=len(lb), dominant_share=round(dom[1] / bp, 3)))
    return res


def minority_blocks(labels, min_run=3):
    """Blocks of >= min_run (default 3) consecutive items whose label is not the most frequent label of the list (copies of another
    family inside a run). Input: list of labels in genome order. Output: list of (first index, last index, label, majority label)."""
    if not labels: return []
    maj = collections.Counter(labels).most_common(1)[0][0]; out = []; k = 0
    while k < len(labels):
        m = k
        while m + 1 < len(labels) and labels[m + 1] == labels[k]: m += 1
        if labels[k] != maj and m - k + 1 >= min_run: out.append((k, m, labels[k], maj))
        k = m + 1
    return out


# ---------------------------------------------------------------- annotated genes
def gene_clusters(features, min_genes=5, max_gap=5000):
    """Clusters of same-class genes on one chromosome. features: sorted list of (start, end). A cluster = >= min_genes (default 5)
    features whose neighbours are <= max_gap (default 5,000 bp) apart (start of the next minus end of the previous). Output: list of dicts
    start0, end, n_genes, spacing_median / min / max (between starts), spacing_cv. Regular spacing (CV < 0.2) or a periodicity score at
    the median spacing separates gene ARRAYS from irregular gene clusters."""
    out = []; cur = []

    def close(c):
        if len(c) >= min_genes:
            sp = np.diff([x[0] for x in c])
            out.append(dict(start0=c[0][0], end=c[-1][1], n_genes=len(c), spacing_median=int(np.median(sp)), spacing_min=int(sp.min()), spacing_max=int(sp.max()), spacing_cv=round(float(sp.std() / max(1, sp.mean())), 3)))
    for s, e in features:
        if cur and s - cur[-1][1] > max_gap: close(cur); cur = []
        cur.append((s, e))
    close(cur)
    return out


# ---------------------------------------------------------------- units
def markov_copy(s, rng):
    """First-order Markov copy of a sequence (same length, same dinucleotide transitions): the decoy of the definitions."""
    t = s + s[0]; nx = collections.defaultdict(list)
    for a, b in zip(t, t[1:]): nx[a].append(b)
    out = [rng.choice(s)]
    while len(out) < len(s): out.append(rng.choice(nx[out[-1]]))
    return ''.join(out)


def unit_multiple(s, n_values=(2, 3, 4), min_subunit=30, min_identity=70.0, n_decoys=20, margin=5.0, seed=95):
    """Is a unit n copies of a shorter unit? For each n: identity (%) of the unit with itself rotated by L / n (edlib global alignment,
    best rotation within +/- 5 % of L / n), compared with the same statistic on n_decoys (20) Markov copies. Call when identity >=
    min_identity (HOR_MIN_ID, default 70) and > decoy maximum + margin (5 points). Sub-units shorter than min_subunit (30 bp) are not
    tested. Output: list of dicts n, subunit_bp, self_identity, null_max, call (bool). Confirm in the genome with periodicity_score at
    subunit_bp. (satutils.seq.self_period answers the same question without the decoy null.)"""
    import edlib
    rng = random.Random(seed); L = len(s); out = []

    def selfid(x, n):
        k0 = L / n; lo = int(round(k0 * 0.95)); hi = int(round(k0 * 1.05)); best = (0.0, 0)
        for k in range(lo, hi + 1, max(1, (hi - lo) // 40)):
            d = edlib.align(x, x[k:] + x[:k], mode='NW', k=int(0.5 * L))['editDistance']
            if d >= 0 and 100 * (1 - d / L) > best[0]: best = (100 * (1 - d / L), k)
        return best
    for n in n_values:
        if L / n < min_subunit: continue
        v, k = selfid(s, n); nul = max(selfid(markov_copy(s, rng), n)[0] for _ in range(n_decoys))
        out.append(dict(n=n, subunit_bp=k, self_identity=round(v, 1), null_max=round(nul, 1), call=bool(v >= min_identity and v > nul + margin)))
    return out


def neighbour_identity(a, b):
    """Identity (%) of sequence a to its best infix placement in b (edlib HW): used for neighbouring copies of a long-period repeat
    (b = the next copy with some flank) against a null (b = the sequence just downstream of a). Call a long-period repeat when the median
    neighbour identity is >= 80 (LONGPERIOD_MIN_ID) and the null is < 65."""
    import edlib
    if not a or len(b) < len(a): return float('nan')
    return 100.0 * (1 - edlib.align(a, b, mode='HW')['editDistance'] / len(a))


# ---------------------------------------------------------------- detector rows
def detector_row(detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, evidence, **own):
    """One row of a detector table: the eleven shared columns (DETECTOR_COLUMNS) then the detector's own columns. evidence: dict or
    'key=value;key=value' string."""
    if isinstance(evidence, dict): evidence = ';'.join(f'{k}={v}' for k, v in evidence.items())
    r = dict(detector=detector, genome=genome, locus=locus, chrom=chrom, start0=start0, end=end, item=item, count=count, frequency=frequency, confidence=confidence, evidence=evidence)
    r.update(own); return r


def write_detector(path, rows):
    """Write detector rows (dicts from detector_row) as a TSV: shared columns first, then the union of the own columns."""
    own = []
    for r in rows:
        for k in r:
            if k not in DETECTOR_COLUMNS and k not in own: own.append(k)
    cols = DETECTOR_COLUMNS + own
    with open(path, 'w', newline='\n', encoding='utf-8') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows: fh.write('\t'.join(str(r.get(k, '')).replace('\t', ' ').replace('\n', ' ') for k in cols) + '\n')


if __name__ == '__main__':
    rng = random.Random(1); rand = lambda n: ''.join(rng.choice('ACGT') for _ in range(n)); ok = []

    def check(name, cond): ok.append(cond); print('ok  ' if cond else 'FAIL', name)
    check('union', union([(5, 9), (1, 3), (2, 6)]) == [[1, 9]])
    check('subtract', subtract([[0, 10]], [[2, 4], [8, 12]]) == [[0, 2], [4, 8]])
    check('intersect', intersect([[0, 10]], [[2, 4], [8, 12]]) == [[2, 4], [8, 10]])
    check('covered_bp', covered_bp([[0, 5], [10, 20]], 3, 12) == 4)
    check('first_missing_level', first_missing_level(0, 10, [('a', [[0, 10]]), ('b', [[0, 3]])]) == 'b')
    u = rand(120); arr = ''.join(''.join(c if rng.random() > 0.05 else rng.choice('ACGT') for c in u) for _ in range(12))
    check('periodicity: tandem array scores high', periodicity_score(arr, 120)[0] > 0.4)
    check('periodicity: random sequence scores ~0', abs(periodicity_score(rand(1500), 120)[0]) < 0.08)
    pw = periodic_windows(rand(2000) + arr + rand(2000), 120, 0.2)
    check('periodic_windows finds the array', len(pw) == 1 and pw[0][0] <= 2300 and pw[0][1] >= 3000)
    check('calibrate_threshold', calibrate_threshold([0.0] * 99 + [0.5])[0] == 0.05)
    check('tile_symbol', [tile_symbol(90, True), tile_symbol(90, False), tile_symbol(50, True)] == ['C', 'W', 'J'])
    ch = chain_tiles([(0, 100, 'A'), (100, 200, 'A'), (210, 300, 'B'), (900, 1000, 'A')])
    check('chain_tiles', len(ch) == 2 and ch[0]['n_tiles'] == 3 and ch[0]['label'] == 'A' and ch[0]['n_labels'] == 2)
    check('minority_blocks', minority_blocks(list('AAAABBBAAAB')) == [(4, 6, 'B', 'A')])
    gcl = gene_clusters([(i * 1000, i * 1000 + 100) for i in range(8)] + [(50000, 50100)])
    check('gene_clusters', len(gcl) == 1 and gcl[0]['n_genes'] == 8 and gcl[0]['spacing_median'] == 1000 and gcl[0]['spacing_cv'] == 0.0)
    sub = rand(200); tri = sub + ''.join(c if rng.random() > 0.1 else rng.choice('ACGT') for c in sub) + ''.join(c if rng.random() > 0.1 else rng.choice('ACGT') for c in sub)
    um = {r['n']: r for r in unit_multiple(tri)}
    check('unit_multiple: 3 x 200 bp called at n = 3', um[3]['call'] and not unit_multiple(rand(600))[0]['call'])
    check('neighbour_identity', neighbour_identity(sub, rand(50) + sub + rand(50)) == 100.0 and neighbour_identity(sub, rand(300)) < 70)
    r = detector_row('demo', 'Gar', 'L1', 'chr1', 0, 10, 'x', 1, 0.5, 'clear', {'a': 1, 'b': 2}, extra='y')
    check('detector_row', list(r)[:11] == DETECTOR_COLUMNS and r['evidence'] == 'a=1;b=2' and r['extra'] == 'y')
    print(f'{sum(ok)} / {len(ok)} tests passed')
