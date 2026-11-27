"""p1_utils.py (2026-11-17, contributor P1 'hidden multiples'): is a repeat unit n x a shorter period, and what are its sub-units?
Functions only, no project paths. Terms: UNIT = the sequence the pipeline calls the monomer (a class consensus); SUB-UNIT = one of
the n pieces of a unit that is n x a shorter period p; SLOT = the place of a sub-unit in the unit (1..n).
Improves on satutils.seq.self_period: boundaries move with indels (anchored cut), sub-units down to 7 bp, a chance threshold from
shuffled sequences per sub-unit length, and the order of the higher-order unit (plain multiple / higher-order unit / nested).

Detectors (rows = dicts with the shared columns first: detector, genome, locus, chrom, start0, end, item, count, frequency,
confidence, evidence):
  detect_multiple_unit   a unit that is n x a shorter period                      thresholds t_mult 0.80 (+ null cap), t_plain 0.95
  detect_subunit_match   which monomer each sub-unit of a multiple belongs to     threshold = family threshold at sub-unit length
  detect_phase_artefact  two groups of copies of a multiple that are the same     thresholds max_rot 0.02, ratio 0.34
                         unit read k sub-units later
Helpers: period_scan, call_period, null_cap, slot_matrix, hor_order, star_msa, shuffle_mono, shuffle_dinuc, circ_id,
best_monomer, internal_tract, cigar_map, split_copy, slot_columns, phase_test."""
import collections, random
import numpy as np, edlib
NS = range(2, 9); PMIN = 7
PSTRATA = ((7, 12), (12, 20), (20, 40), (40, 80), (80, 200), (200, 10 ** 9))
COMP = str.maketrans('ACGTN', 'TGCAN')
SHARED = ('detector', 'genome', 'locus', 'chrom', 'start0', 'end', 'item', 'count', 'frequency', 'confidence', 'evidence')
def rc(s):
    """reverse complement"""
    return s.translate(COMP)[::-1]
def pstratum(p):
    """sub-unit length stratum (bp) used for the chance thresholds: 7-11, 12-19, 20-39, 40-79, 80-199, 200+"""
    for a, b in PSTRATA:
        if a <= p < b: return f'{a}-{b - 1}' if b < 10 ** 9 else f'{a}+'
    return 'below'
def nw_id(a, b):
    """identity (0..1) of two sequences aligned end to end: 1 - edits / length of the longer"""
    if not a or not b: return 0.0
    return 1 - edlib.align(a, b, mode='NW', task='distance')['editDistance'] / max(len(a), len(b))
def cuts(s, n, tol=0.15):
    """two candidate cuts of unit s into n sub-units, each a list of n + 1 positions (0 .. len(s)): the even cut, and the anchored
    cut (sub-unit 1 searched again within +- tol x p of k x p, edlib infix), which follows indels between sub-units"""
    L = len(s); p = L / n; even = [int(round(k * p)) for k in range(n)] + [L]
    w = max(2, int(round(tol * p))); q = s[:max(6, int(round(p)))]; st = [0]
    for k in range(1, n):
        lo = max(st[-1] + 1, int(round(k * p)) - w); hi = min(L, int(round(k * p)) + w + len(q))
        if hi - lo < 4: st.append(even[k]); continue
        a = edlib.align(q, s[lo:hi], mode='HW', task='locations')
        b = lo + a['locations'][0][0] if a['editDistance'] >= 0 and a['locations'] else even[k]
        st.append(min(max(b, st[-1] + 1), L - (n - k)))
    return even, st + [L]
def adj_id(s, b):
    """adjacent sub-unit identity A_n (0..1) of unit s cut at boundaries b: mean over the cyclic neighbour pairs (one pair when
    n = 2) of the end-to-end identity. (A shifted self-alignment of the whole unit is not used: with gaps a shift of L / n costs at
    most L / n edits, so its identity cannot fall below 1 - 1 / n whatever the sequence.)"""
    n = len(b) - 1; seg = [s[b[k]:b[k + 1]] for k in range(n)]
    pairs = [(0, 1)] if n == 2 else [(k, (k + 1) % n) for k in range(n)]
    return float(np.mean([nw_id(seg[i], seg[j]) for i, j in pairs]))
def period_scan(s, ns=NS, pmin=PMIN):
    """unit s -> {n: (A_n, boundaries)} for every n in ns with len(s) / n >= pmin (default n = 2..8, sub-unit >= 7 bp); the better
    of the even and the anchored cut is kept"""
    out = {}
    for n in ns:
        if len(s) / n < pmin: break
        ev, an = cuts(s, n); a = adj_id(s, ev); b = adj_id(s, an) if an != ev else a
        out[n] = (b, an) if b > a else (a, ev)
    return out
def shuffle_mono(s, rng):
    """null 1: the bases of s in random order"""
    x = list(s); rng.shuffle(x); return ''.join(x)
def shuffle_dinuc(s, rng):
    """null 2: dinucleotide-preserving shuffle (Altschul & Erickson 1985: a random Eulerian walk, same first and last base)"""
    if len(s) < 4: return s
    nxt = collections.defaultdict(list)
    for a, b in zip(s, s[1:]): nxt[a].append(b)
    last = s[-1]
    for _ in range(200):
        le = {v: rng.choice(l) for v, l in nxt.items() if v != last}; ok = True
        for v in le:
            u = v; seen = set()
            while u != last and u not in seen and u in le: seen.add(u); u = le[u]
            if u != last: ok = False; break
        if ok: break
    else: return s
    lists = {}
    for v, l in nxt.items():
        l = l[:]
        if v in le: l.remove(le[v]); rng.shuffle(l); l.append(le[v])
        else: rng.shuffle(l)
        lists[v] = l
    out = [s[0]]; ix = collections.Counter(); u = s[0]
    for _ in range(len(s) - 1):
        b = lists[u][ix[u]]; ix[u] += 1; out.append(b); u = b
    return ''.join(out)
def null_cap(seqs, reps=3, q=0.99, seed=1117):
    """chance level of A_n per sub-unit-length stratum: every sequence is shuffled (both nulls, reps times each) and scanned;
    -> {stratum: the q-quantile (default 99th percentile) of the null A_n, the higher of the two nulls, rounded up to 0.01}"""
    rng = random.Random(seed); v = collections.defaultdict(lambda: collections.defaultdict(list))
    for s in seqs:
        if 'N' in s: continue
        for nm, f in (('mono', shuffle_mono), ('dinuc', shuffle_dinuc)):
            for _ in range(reps):
                for n, (a, _b) in period_scan(f(s, rng)).items(): v[pstratum(len(s) / n)][nm].append(a)
    return {st: float(np.ceil(100 * max(np.quantile(x, q) for x in d.values())) / 100) for st, d in v.items()}
def call_period(scan, L, t_mult=0.80, cap=None):
    """the shortest period: the LARGEST n whose A_n >= max(t_mult, cap[stratum of L / n]); scan = period_scan output or {n: A_n};
    cap = null_cap output (None = no chance cap). -> n (1 = not a multiple)"""
    best = 1
    for n, a in scan.items():
        a = a[0] if isinstance(a, tuple) else a
        if a >= max(t_mult, (cap or {}).get(pstratum(L / n), 0.0)) and n > best: best = n
    return best
def slot_matrix(s, b):
    """sub-units of s cut at b and their n x n identity matrix (end-to-end alignment, 0..1)"""
    n = len(b) - 1; seg = [s[b[k]:b[k + 1]] for k in range(n)]; M = np.ones((n, n))
    for i in range(n):
        for j in range(i + 1, n): M[i, j] = M[j, i] = nw_id(seg[i], seg[j])
    return seg, M
def hor_order(M, t_plain=0.95):
    """order k of the higher-order unit inside an n-sub-unit unit: the smallest divisor k of n such that all sub-units k slots apart
    are >= t_plain identical. k = 1: plain multiple (the monomer tiled n at a time); k = n: higher-order unit of n diverged
    sub-units; 1 < k < n: n / k copies of a k-sub-unit higher-order unit."""
    n = len(M)
    for k in range(1, n):
        if n % k == 0 and all(M[i, (i + k) % n] >= t_plain for i in range(n)): return k
    return n
def circ_id(a, b, floor=0.0):
    """circular identity (0..1) on both strands: the longer sequence as an infix of the doubled shorter one -> (identity, strand);
    (-1, '+') when below floor"""
    q, t = (a, b) if len(a) >= len(b) else (b, a); n = len(q); k = int(n * (1 - floor)); best = (-1.0, '+')
    for sd, tt in (('+', t + t), ('-', rc(t) + rc(t))):
        r = edlib.align(q, tt, mode='HW', task='distance', k=k)['editDistance']
        if r >= 0 and 1 - r / n > best[0]: best = (1 - r / n, sd); k = r
    return best
def best_monomer(sub, targets, band=0.7, max_len=None, skip=(), floor=0.55, top=3):
    """which known unit a sub-unit matches: targets = iterable of (name, group, sequence); compared when the length ratio is >= band
    (and the target is <= max_len); -> the best hit of each group, best first: [(identity 0..1, group, name, strand, target length)]"""
    best = {}
    for name, grp, t in targets:
        if name in skip or not band * len(sub) <= len(t) <= len(sub) / band or (max_len and len(t) > max_len): continue
        v, sd = circ_id(sub, t, floor)
        if v > best.get(grp, (0,))[0]: best[grp] = (v, name, sd, len(t))
    return sorted(((v, g, k, sd, tl) for g, (v, k, sd, tl) in best.items()), reverse=True)[:top]
def internal_tract(s, max_motif=12):
    """longest internal short tandem tract of a unit (circular): motif period q <= max_motif, match +1 / mismatch -4, at least
    max(8, 3 q) matched positions -> (q, tract bp); (0, 0) when none"""
    L = len(s); a = np.frombuffer(s.encode(), np.uint8); best = (0, 0)
    for q in range(1, min(max_motif, L // 3) + 1):
        m = np.where(a == np.roll(a, -q), 1, -4); m = np.concatenate([m, m]); c = np.cumsum(m)
        run = int((c - np.minimum.accumulate(np.minimum(c, 0))).max())
        t = min(L, run + q) if run >= max(8, 3 * q) else 0
        if t > best[1]: best = (q, t)
    return best
def cigar_map(q, ref, mode='NW'):
    """align q to ref (NW = end to end, HW = q as an infix of ref) -> (ref start, m, edits): m[x] = index in q of the base aligned
    to ref position start + x (or of the next q base when that ref base is missing); the last entry is the q index after the end"""
    a = edlib.align(q, ref, mode=mode, task='path'); st = a['locations'][0][0]; m = []; i = 0; num = ''
    for ch in a['cigar']:
        if ch.isdigit(): num += ch; continue
        k = int(num); num = ''
        if ch in '=X':
            for _ in range(k): m.append(i); i += 1
        elif ch == 'I': i += k
        elif ch == 'D': m += [i] * k
    m.append(i)
    return st, m, a['editDistance']
def split_copy(copy, unit, b, complete=True):
    """POST-HOC CORRECTION of one copy of a multiple unit: the copy (same strand and phase as the unit consensus) is aligned to the
    consensus and the sub-unit boundaries b are carried over -> list of n entries (start, end, sequence, edits to the consensus
    sub-unit) in copy coordinates, None for a sub-unit the copy does not reach (truncated copies: complete=False)"""
    st, m, _ = cigar_map(copy, unit, 'NW' if complete else 'HW'); en = st + len(m) - 1; out = []
    for i in range(len(b) - 1):
        lo, hi = max(b[i], st), min(b[i + 1], en)
        if hi <= lo or m[hi - st] <= m[lo - st]: out.append(None); continue
        x, y = m[lo - st], m[hi - st]; sq = copy[x:y]
        e = edlib.align(sq, unit[b[i]:b[i + 1]], mode='NW' if (lo == b[i] and hi == b[i + 1]) else 'HW', task='distance')['editDistance']
        out.append((x, y, sq, e))
    return out
def star_msa(segs):
    """star alignment of the sub-units on their medoid, inserted bases kept as columns -> (gapped strings, index of the centre)"""
    d = [[edlib.align(a, b, mode='NW', task='distance')['editDistance'] for b in segs] for a in segs]
    c = int(np.argmin([sum(x) for x in d])); ref = segs[c]; ins = [0] * (len(ref) + 1); al = []
    for s in segs:
        cols = [''] * len(ref); extra = [''] * (len(ref) + 1); i = j = 0; num = ''
        for ch in edlib.align(s, ref, mode='NW', task='path')['cigar']:
            if ch.isdigit(): num += ch; continue
            k = int(num); num = ''
            if ch in '=X':
                for _ in range(k): cols[j] = s[i]; i += 1; j += 1
            elif ch == 'I': extra[j] += s[i:i + k]; i += k
            elif ch == 'D':
                for _ in range(k): cols[j] = '-'; j += 1
        al.append((cols, extra))
        for j, e in enumerate(extra): ins[j] = max(ins[j], len(e))
    out = []
    for cols, extra in al:
        x = []
        for j in range(len(ref) + 1):
            x.append(extra[j].ljust(ins[j], '-'))
            if j < len(ref): x.append(cols[j])
        out.append(''.join(x))
    return out, c
def slot_columns(unit, b):
    """unit position -> (slot, column of the sub-unit alignment): array (len(unit), 2) from star_msa of the sub-units"""
    seg = [unit[b[i]:b[i + 1]] for i in range(len(b) - 1)]; msa, _ = star_msa(seg); out = np.full((len(unit), 2), -1, int)
    for i, row in enumerate(msa):
        p = b[i]
        for col, ch in enumerate(row):
            if ch != '-': out[p] = (i, col); p += 1
    return out
def phase_test(consA, consB, colmap, n, max_rot=0.02, ratio=0.34):
    """are two group consensuses of an n-sub-unit unit (strings on the positions of the same unit; '-' or 'N' = unknown) the same
    unit read k sub-units later? D0 = positions that differ in place; Dk = positions that differ when B is read k slots later
    (through colmap = slot_columns). Phase artefact when the best k has Dk <= max(1, max_rot x compared positions) and
    Dk <= ratio x D0 and D0 >= 2. -> dict(D0, k, Dk, compared, artefact)"""
    L = len(consA); at = {}
    for p in range(L):
        s, c = colmap[p]
        if s >= 0: at[(int(s), int(c))] = p
    ok = lambda x: x in 'ACGT'
    d0 = sum(1 for p in range(L) if ok(consA[p]) and ok(consB[p]) and consA[p] != consB[p]); best = (None, 10 ** 9, 0)
    for k in range(1, n):
        dk = cmp_ = 0
        for (s, c), p in at.items():
            p2 = at.get(((s + k) % n, c))
            if p2 is None or not ok(consA[p]) or not ok(consB[p2]): continue
            cmp_ += 1; dk += consA[p] != consB[p2]
        if cmp_ and dk < best[1]: best = (k, dk, cmp_)
    k, dk, cmp_ = best
    return dict(D0=d0, k=k, Dk=dk if k else None, compared=cmp_, artefact=bool(k and d0 >= 2 and dk <= max(1, max_rot * cmp_) and dk <= ratio * d0))
# ---------------------------------------------------------------- detectors
def _row(detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, evidence, **own):
    r = dict(zip(SHARED, (detector, genome, locus, chrom, start0, end, item, count, frequency, confidence,
                          ';'.join(f'{k}={v}' for k, v in evidence.items())))); r.update(own); return r
def detect_multiple_unit(name, s, t_mult=0.80, t_plain=0.95, cap=None, genome='', locus='', chrom='', start0='', end='', copies=''):
    """DETECTOR multiple_unit: is unit s n x a shorter period? One row, or None when it is not.
    item = 'plain multiple' (hor order 1), 'higher-order unit' (order n) or 'nested higher-order unit' (1 < order < n);
    count = n; frequency = number of copies of the unit when given (per array, as passed by the caller); confidence = A_n minus the
    threshold used ('clear' margin >= 0.05, else 'weak', as a number in evidence). Thresholds: t_mult 0.80 with the chance cap
    (null_cap), t_plain 0.95. Own columns: unit, unit_bp, n, subunit_bp, hor_order, boundaries, slot_identity_min / mean."""
    sc = period_scan(s); n = call_period(sc, len(s), t_mult, cap)
    if n == 1: return None
    a, b = sc[n]; seg, M = slot_matrix(s, b); k = hor_order(M, t_plain); off = M[np.triu_indices(n, 1)]
    thr = max(t_mult, (cap or {}).get(pstratum(len(s) / n), 0.0))
    item = 'plain multiple' if k == 1 else 'higher-order unit' if k == n else 'nested higher-order unit'
    return _row('multiple_unit', genome, locus, chrom, start0, end, item, n, copies, 'clear' if a - thr >= 0.05 else 'weak',
                dict(A_n=f'{a:.3f}', threshold=f'{thr:.2f}', margin=f'{a - thr:.3f}', slot_min=f'{off.min():.3f}', slot_mean=f'{off.mean():.3f}', hor_order=k),
                unit=name, unit_bp=len(s), n=n, subunit_bp=round(len(s) / n, 1), hor_order=k, boundaries=','.join(map(str, b)),
                slot_identity_min=round(float(off.min()), 3), slot_identity_mean=round(float(off.mean()), 3))
def detect_subunit_match(name, s, b, targets, threshold, genome='', locus='', chrom='', start0='', end=''):
    """DETECTOR subunit_match: one row per sub-unit (slot) of a multiple unit s cut at b, with its best monomer among targets
    (best_monomer: (name, group, sequence); circular, both strands). threshold = function(sub-unit length) -> the identity (0..1)
    at which two units of that length are the same family. item = matched group or 'none'; count = slot; frequency = identity to
    it (0..1, per sub-unit); confidence = 'clear' (>= threshold + 0.05), 'weak' (>= threshold) or 'none'."""
    out = []
    for i in range(len(b) - 1):
        sg = s[b[i]:b[i + 1]]; pr = best_monomer(sg, targets, max_len=0.7 * len(s), skip=(name,)); th = threshold(len(sg))
        v, g, k, sd, tl = pr[0] if pr else (0.0, 'none', 'none', '.', 0)
        out.append(_row('subunit_match', genome, locus, chrom, start0, end, g if v >= th else 'none', i + 1, round(v, 3),
                        'clear' if v >= th + 0.05 else 'weak' if v >= th else 'none',
                        dict(best=g, best_unit=k, identity=f'{v:.3f}', threshold=f'{th:.2f}', strand=sd, target_bp=tl),
                        unit=name, slot=i + 1, sub_start0=b[i], sub_end=b[i + 1], subunit_bp=len(sg), sequence=sg))
    return out
def detect_phase_artefact(name, unit, b, groups, max_rot=0.02, ratio=0.34, genome='', locus='', chrom='', start0='', end=''):
    """DETECTOR phase_artefact: groups = {group name: (consensus string on the positions of unit, number of copies)} (subfamilies,
    letters or variants of a multiple unit). Every pair is tested with phase_test; one row per pair. item = 'phase artefact' or
    'different sequence'; count = k (sub-units of shift); frequency = share of the copies of the pair that sit in the smaller group;
    confidence = 'clear' when Dk = 0, else 'weak' (artefact rows) / 'na'."""
    cm = slot_columns(unit, b); n = len(b) - 1; out = []; g = sorted(groups, key=lambda x: -groups[x][1])
    for x in range(len(g)):
        for y in range(x + 1, len(g)):
            t = phase_test(groups[g[x]][0], groups[g[y]][0], cm, n, max_rot, ratio); na, nb = groups[g[x]][1], groups[g[y]][1]
            out.append(_row('phase_artefact', genome, locus, chrom, start0, end, 'phase artefact' if t['artefact'] else 'different sequence', t['k'] or 0,
                            round(nb / max(1, na + nb), 3), ('clear' if t['Dk'] == 0 else 'weak') if t['artefact'] else 'na',
                            dict(D0=t['D0'], Dk=t['Dk'], k=t['k'], compared=t['compared']), unit=name, group_a=g[x], group_b=g[y], copies_a=na, copies_b=nb))
    return out
if __name__ == '__main__':
    rng = random.Random(3); mono = ''.join(rng.choice('ACGT') for _ in range(120))
    def mut(s, k):
        x = list(s)
        for i in rng.sample(range(len(s)), k): x[i] = rng.choice([c for c in 'ACGT' if c != x[i]])
        return ''.join(x)
    plain = mono * 3; A, B, C = mono, mut(mono, 14), mut(mono, 14); hor = A + B[:60] + B[62:] + C; rnd = ''.join(rng.choice('ACGT') for _ in range(360))
    r = detect_multiple_unit('plain', plain); assert r['n'] == 3 and r['item'] == 'plain multiple', r
    r = detect_multiple_unit('hor', hor); assert r['n'] == 3 and r['item'] == 'higher-order unit', r
    assert detect_multiple_unit('rnd', rnd) is None
    nested = A + B + A + B; r = detect_multiple_unit('nested', nested); assert r['n'] == 4 and r['hor_order'] == 2, r
    m = detect_subunit_match('hor', hor, [int(x) for x in r['boundaries'].split(',')] if False else period_scan(hor)[3][1], [('M1', 'famM', mono[40:] + mono[:40]), ('X', 'famX', rnd[:120])], lambda L: 0.75)
    assert [x['item'] for x in m] == ['famM'] * 3, m
    sp = split_copy(mut(hor, 5), hor, period_scan(hor)[3][1]); assert len(sp) == 3 and all(sp) and sum(x[3] for x in sp) <= 5
    d2 = A + B; ph = detect_phase_artefact('d2', d2, [0, 120, 240], {'V1': (A + B, 60), 'V2': (B + A, 50), 'V3': (mut(A + B, 9), 20)})
    assert ph[0]['item'] == 'phase artefact' and ph[0]['count'] == 1 and ph[1]['item'] == 'different sequence', ph
    s2 = shuffle_dinuc(hor, rng); cnt = lambda s: collections.Counter(zip(s, s[1:])); assert cnt(s2) == cnt(hor) and s2 != hor
    assert internal_tract('ACGTTGCA' + 'AC' * 15 + 'GGATCCTA')[0] == 2
    print('p1_utils self-test: 9 checks passed')
