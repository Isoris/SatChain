#!/usr/bin/env python3
"""arch_utils.py (2026-11-17): reusable functions of the array-architecture layer (contributor file; functions only, no project paths).

Everything here works on plain Python / numpy objects. A locus is an ordered list of ITEMS (dicts with at least `tok` = oriented name,
`kind`, `x` = position along the reading direction in bp, `bp`), read along the + strand of its dominant satellite. A UNIT is a dict
with `items` (the items from one anchor to the next), `x0`, `bp`, `gap` (True when it holds an assembly gap).

Functions
  token_edit_distance, normalised_distance     edit distance between two unit strings (token lists)
  units_from_anchor                            cut an ordered item list into units at every anchor token
  unit_types                                   cluster unit strings into types (average linkage on the normalised edit distance)
  core_parts                                   frequency of every part per unit, core / accessory, core string and its conservation
  geometry_key, geometry_types, geometry_stretches   same ordered parts, same orientations, part lengths within a tolerance
  period_strength                              period of a set of start positions (largest P with |mean exp(2 pi i x / P)| near its maximum)
  kmer_codes, kmer_containment, oriented_similarity   label-free "same sequence in the same orientation" between two DNA strings
  robust_z_segments                            stretches where a profile row departs from its background (median / MAD)
  membership                                   signed distance of a locus to a class definition; best / second best / gap
  tandem_share                                 is a run a tandem block of one family, a higher-order run, or a tiled unique segment
DETECTORS (return table rows: detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, evidence, ...)
  detect_core_parts, detect_unit_types, detect_geometry_stretches, detect_period, detect_deviation_segments, detect_tiled_runs
Self-test: python -E -P arch_utils.py
"""
import collections, itertools, math
import numpy as np

DETECTOR_COLUMNS = ['detector', 'genome', 'locus', 'chrom', 'start0', 'end', 'item', 'count', 'frequency', 'confidence', 'evidence']


def _row(detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, evidence, **extra):
    r = dict(detector=detector, genome=genome, locus=locus, chrom=chrom, start0=start0, end=end, item=item, count=count, frequency=frequency, confidence=confidence,
             evidence=';'.join(f'{k}={v}' for k, v in evidence.items()) if isinstance(evidence, dict) else evidence); r.update(extra); return r


# ---------------------------------------------------------------- unit strings
def token_edit_distance(a, b):
    """Levenshtein distance between two token sequences (lists or tuples of strings). No threshold."""
    if a == b: return 0
    pr = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cu = [i]
        for j, y in enumerate(b, 1): cu.append(min(pr[j] + 1, cu[-1] + 1, pr[j - 1] + (x != y)))
        pr = cu
    return pr[-1]


def normalised_distance(a, b):
    """token_edit_distance / length of the longer sequence; 0 = identical strings, 1 = nothing in common."""
    return token_edit_distance(a, b) / max(1, len(a), len(b))


def units_from_anchor(items, is_anchor):
    """Cut an ordered item list into units: each unit runs from one anchor item to the item before the next anchor.
    items: list of dicts with `x` (bp) and `kind`; is_anchor: function(item) -> bool. Items before the first anchor and the last
    anchor itself (incomplete unit) are left out. Returns [dict(items, x0, bp, gap)]; gap = an item of kind 'GAP' inside."""
    idx = [i for i, x in enumerate(items) if is_anchor(x)]; out = []
    for a, b in zip(idx, idx[1:]):
        its = items[a:b]; out.append(dict(items=its, x0=its[0]['x'], bp=items[b]['x'] - its[0]['x'], gap=any(x.get('kind') == 'GAP' for x in its)))
    return out


def unit_types(strings, cut=0.34):
    """Cluster unit strings (token tuples) into types. Average linkage on normalised_distance, clusters cut at `cut` (default 0.34:
    two strings sharing about two thirds of their tokens in order fall in one type). Returns {string: 'T1' ...}, T1 = most frequent."""
    cnt = collections.Counter(strings); keys = sorted(cnt)
    if len(keys) == 1: return {keys[0]: 'T1'}
    from scipy.cluster.hierarchy import linkage, fcluster
    lab = fcluster(linkage(np.array([normalised_distance(a, b) for a, b in itertools.combinations(keys, 2)]), 'average'), cut, 'distance')
    size = collections.Counter()
    for k, l in zip(keys, lab): size[l] += cnt[k]
    order = {l: 'T%d' % (i + 1) for i, (l, _) in enumerate(sorted(size.items(), key=lambda z: (-z[1], z[0])))}
    return {k: order[l] for k, l in zip(keys, lab)}


def core_parts(unit_tokens, core_min=0.8):
    """Composition of a set of units as frequencies. unit_tokens: list of token tuples (one per unit).
    For every token: occurrences per unit and share of units carrying it. Core = tokens carried by >= core_min of the units (default
    0.8), with their median multiplicity; core string = the most frequent unit string after reduction to the core tokens;
    conservation = share of units whose reduced string equals it.
    Returns dict(freq={token: (per_unit, carrying_share)}, core=tuple, conservation=float, n_core_types=int)."""
    n = len(unit_tokens)
    if not n: return dict(freq={}, core=(), conservation=0.0, n_core_types=0)
    occ = collections.Counter(); car = collections.Counter(); per = collections.defaultdict(list)
    for t in unit_tokens:
        c = collections.Counter(t)
        for k, v in c.items(): occ[k] += v; car[k] += 1; per[k].append(v)
    mult = {k: max(1, int(round(float(np.median(per[k]))))) for k in car if car[k] / n >= core_min}
    def red(t):
        left = dict(mult); out = []
        for x in t:
            if left.get(x, 0) > 0: out.append(x); left[x] -= 1
        return tuple(out)
    rc = collections.Counter(red(t) for t in unit_tokens); core, k = rc.most_common(1)[0]
    return dict(freq={t: (occ[t] / n, car[t] / n) for t in occ}, core=core, conservation=k / n, n_core_types=len(mult))


# ---------------------------------------------------------------- geometry
def geometry_key(unit, tol=0.25, run_kinds=('RUN', 'GENE')):
    """Geometry of a unit = its ordered tokens with the length of every part in logarithmic bins of width `tol` (default 0.25: two
    parts fall in one bin when their lengths differ by less than about 25 %). The length of the satellite blocks (kinds in
    `run_kinds`) is left out, because in composite units it is the part that varies."""
    return tuple((x['tok'], 'run' if x.get('kind') in run_kinds else int(round(math.log(max(x['bp'], 1)) / math.log(1 + tol)))) for x in unit['items'])


def geometry_types(units, tol=0.25):
    """Name the geometries of a locus g1, g2 ... by frequency. Returns (labels per unit ['' for gap units], {label: (key, n)})."""
    cnt = collections.Counter(geometry_key(u, tol) for u in units if not u['gap']); order = sorted(cnt.items(), key=lambda z: (-z[1], str(z[0]))); name = {k: 'g%d' % (i + 1) for i, (k, _) in enumerate(order)}
    return [('' if u['gap'] else name[geometry_key(u, tol)]) for u in units], {name[k]: (k, n) for k, n in order}


def geometry_stretches(labels):
    """Maximal stretches of consecutive units with the same label. Returns [(label, first_index, last_index)]."""
    out = []; i = 0
    while i < len(labels):
        j = i
        while j + 1 < len(labels) and labels[j + 1] == labels[i]: j += 1
        out.append((labels[i], i, j)); i = j + 1
    return out


# ---------------------------------------------------------------- period as a frequency
def period_strength(xs, n_grid=400, min_period=200.0, near_max=0.9):
    """Core period of a set of start positions xs (bp). R(P) = |mean exp(2 pi i x / P)| on a log grid of `n_grid` periods between
    max(min_period, half the smallest step) and half the covered span; the period returned is the LARGEST P with R >= near_max x max R
    (R is also high at P/2, P/3 ..., never at 2P); inside that band the peak is taken. Needs >= 4 positions. Returns dict(P, R, median_step) or None."""
    if len(xs) < 4: return None
    xs = np.asarray(sorted(xs), dtype=float); d = np.diff(xs); lo = max(min_period, float(np.min(d[d > 0])) * 0.5 if (d > 0).any() else min_period); hi = max(lo * 1.5, (xs[-1] - xs[0]) / 2.0)
    grid = np.exp(np.linspace(math.log(lo), math.log(hi), n_grid)); R = np.abs(np.exp(2j * np.pi * xs[:, None] / grid[None, :]).mean(axis=0)); ok = R >= near_max * R.max(); j = int(np.max(np.nonzero(ok)[0])); i0 = j
    while i0 > 0 and ok[i0 - 1]: i0 -= 1                               # the last band above the cut; the period is the PEAK inside it, not its upper edge
    i = i0 + int(np.argmax(R[i0:j + 1]))
    return dict(P=float(grid[i]), R=float(R[i]), median_step=float(np.median(d)))


# ---------------------------------------------------------------- label-free sequence similarity
_LUT = np.full(256, 255, dtype=np.uint8)
for _i, _c in enumerate(b'ACGT'): _LUT[_c] = _i; _LUT[_c + 32] = _i
_COMP = bytes.maketrans(b'ACGTacgt', b'TGCAtgca')


def kmer_codes(seq, k=13):
    """Distinct forward k-mer codes of a DNA string (bytes or str); k-mers with a non-ACGT base are dropped."""
    if isinstance(seq, str): seq = seq.encode()
    s = _LUT[np.frombuffer(seq, dtype=np.uint8)]; n = len(s) - k + 1
    if n <= 0: return np.zeros(0, dtype=np.uint64)
    bad = np.convolve((s == 255).astype(np.int32), np.ones(k, dtype=np.int32), 'valid') > 0; f = np.zeros(n, dtype=np.uint64); s64 = np.where(s == 255, 0, s).astype(np.uint64)
    for j in range(k): f = (f << np.uint64(2)) | s64[j:j + n]
    return np.unique(f[~bad])


def kmer_containment(a, b):
    """Share of the distinct k-mers of the smaller set found in the other (a, b = arrays from kmer_codes)."""
    m = min(len(a), len(b)); return float(len(np.intersect1d(a, b, assume_unique=True)) / m) if m else 0.0


def oriented_similarity(seq, ref, k=13, min_cont=0.10):
    """Does `seq` hold the same sequence as `ref`, and in which orientation? Containment of the forward k-mers of seq in ref and in the
    reverse complement of ref. Returns dict(containment, orientation '+' / '-', same = containment >= min_cont (default 0.10; random
    sequences of 10 kb share < 0.001 of their 13-mers; copies diverged by 10 % share about 0.25))."""
    if isinstance(seq, str): seq = seq.encode()
    if isinstance(ref, str): ref = ref.encode()
    q = kmer_codes(seq, k); cf = kmer_containment(q, kmer_codes(ref, k)); cr = kmer_containment(q, kmer_codes(ref.translate(_COMP)[::-1], k))
    return dict(containment=max(cf, cr), orientation='+' if cf >= cr else '-', same=max(cf, cr) >= min_cont)


# ---------------------------------------------------------------- profile deviations
def robust_z_segments(values, background, z_min=4.0, min_windows=4, floor=0.02):
    """Stretches where a profile row departs from its background. values: 1-D array (one value per window); background: boolean mask of
    the windows that define the background (median and 1.4826 x MAD, the scale never below `floor`). A segment = >= min_windows
    (default 4) consecutive windows with |z| >= z_min (default 4) and the same sign. Returns [(first, last, 'high' | 'low', mean z)]."""
    v = np.asarray(values, dtype=float); bg = v[np.asarray(background, dtype=bool)]
    if len(bg) < 10: return []
    med = float(np.median(bg)); sc = max(1.4826 * float(np.median(np.abs(bg - med))), floor); z = (v - med) / sc; out = []
    for sign, lab in ((1, 'high'), (-1, 'low')):
        m = sign * z >= z_min; i = 0
        while i < len(m):
            if m[i]:
                j = i
                while j + 1 < len(m) and m[j + 1]: j += 1
                if j - i + 1 >= min_windows: out.append((i, j, lab, float(z[i:j + 1].mean())))
                i = j + 1
            else: i += 1
    return sorted(out)


# ---------------------------------------------------------------- class membership
def membership(scores, ambiguous_gap=0.05):
    """scores: {class: signed distance to its definition} (>= 0 inside; the smallest margin over the conditions of the class).
    Returns dict(best, best_score, second, second_score, gap, ambiguous); best = 'unclassified' when no score is >= 0;
    ambiguous when best - second < ambiguous_gap (default 0.05)."""
    o = sorted(scores.items(), key=lambda z: -z[1]); b = o[0]; s2 = o[1] if len(o) > 1 else ('', -9.0); cls = b[0] if b[1] >= 0 else 'unclassified'
    return dict(best=cls, best_score=b[1], second=s2[0], second_score=s2[1], gap=b[1] - s2[1], ambiguous=cls != 'unclassified' and (b[1] - s2[1]) < ambiguous_gap)


# ---------------------------------------------------------------- tandem or tiled
def tandem_share(copies, max_gap=10):
    """Is a run a tandem block? copies: [(start, end, family, strand)] in order. tandem share = share of adjacent copy pairs (next start
    within max_gap bp of the previous end) that repeat the same family on the same strand. passes = copies / distinct families.
    call: 'tandem' (share > 0.34), 'higher-order run' (share <= 0.34 and passes >= 1.5: the same string of families repeated),
    'tiled segment' (share <= 0.34 and passes < 1.5: a unique segment covered once by different monomer classes), 'too few copies' (< 3)."""
    pairs = same = 0
    for a, b in zip(copies, copies[1:]):
        if 0 <= b[0] - a[1] <= max_gap: pairs += 1; same += int(a[2] == b[2] and a[3] == b[3])
    nf = len({c[2] for c in copies}); sh = same / pairs if pairs else None; passes = len(copies) / max(1, nf)
    call = 'too few copies' if (len(copies) < 3 or sh is None) else ('tandem' if sh > 0.34 else ('higher-order run' if passes >= 1.5 else 'tiled segment'))
    return dict(tandem_share=sh, n_families=nf, passes=passes, call=call)


# ---------------------------------------------------------------- detectors
def detect_core_parts(units, genome='', locus='', chrom='', start0='', end='', core_min=0.8):
    """DETECTOR core_parts: every part of the composite unit with its frequency. frequency = occurrences per unit; count = units
    carrying the part; confidence = share of units carrying it; item = token. Extra column core_or_accessory (core when carried by >=
    core_min of the units, default 0.8). Units with a gap are ignored."""
    us = [tuple(x['tok'] for x in u['items']) for u in units if not u['gap']]; c = core_parts(us, core_min); n = len(us); rows = []
    for t, (f, s) in sorted(c['freq'].items(), key=lambda z: -z[1][1]):
        rows.append(_row('core_parts', genome, locus, chrom, start0, end, t, int(round(s * n)), round(f, 3), round(s, 3), dict(n_units=n, core_min=core_min, core_conservation=round(c['conservation'], 3)), core_or_accessory='core' if s >= core_min else 'accessory'))
    return rows


def detect_unit_types(units, genome='', locus='', chrom='', start0='', end='', cut=0.34):
    """DETECTOR unit_types: the types of composite unit of a locus. item = type (T1 ...); count = units of the type; frequency = share
    of the units; confidence = share of the units of the type that have its modal string. Extra column modal_string."""
    us = [u for u in units if not u['gap']]; st = [tuple(x['tok'] for x in u['items']) for u in us]
    if not us: return []
    ty = unit_types(st, cut); by = collections.defaultdict(list)
    for s in st: by[ty[s]].append(s)
    rows = []
    for t, v in sorted(by.items(), key=lambda z: int(z[0][1:])):
        m, k = collections.Counter(v).most_common(1)[0]; rows.append(_row('unit_types', genome, locus, chrom, start0, end, t, len(v), round(len(v) / len(us), 3), round(k / len(v), 3), dict(n_units=len(us), cut=cut, distinct_strings=len(set(v))), modal_string=' '.join(m)))
    return rows


def detect_geometry_stretches(units, genome='', locus='', chrom='', to_genome=None, tol=0.25):
    """DETECTOR geometry_stretches: stretches of consecutive units with the same geometry (same ordered parts and orientations, part
    lengths within about tol, default 25 %). item = geometry (g1 ...); count = units in the stretch; frequency = share of the units
    of the locus with that geometry; confidence = 'clear' when the geometry occurs >= 3 times in the locus, else 'weak'.
    to_genome: optional function(x_reading_bp) -> genome coordinate; without it start0 / end are reading positions."""
    labels, types = geometry_types(units, tol); n = sum(1 for u in units if not u['gap']); rows = []; f = to_genome or (lambda x: x)
    for lab, i, j in geometry_stretches(labels):
        if not lab: continue
        a, b = units[i]['x0'], units[j]['x0'] + units[j]['bp']; ga, gb = sorted((f(a), f(b)))
        rows.append(_row('geometry_stretches', genome, locus, chrom, int(ga), int(gb), lab, j - i + 1, round(types[lab][1] / max(1, n), 3), 'clear' if types[lab][1] >= 3 else 'weak',
                         dict(first_unit=i + 1, last_unit=j + 1, units_with_geometry=types[lab][1], tol=tol), geometry=' '.join(f'{t}:{b_}' for t, b_ in types[lab][0])))
    return rows


def detect_period(positions_by_item, genome='', locus='', chrom='', start0='', end='', min_R=0.5):
    """DETECTOR period: period of the start positions of each item. positions_by_item: {item: [positions in bp]}. item = name;
    count = positions; frequency = 1 / period in kb (repeats per kb); confidence = 'clear' when R >= min_R (default 0.5) else 'weak'."""
    rows = []
    for it, xs in positions_by_item.items():
        p = period_strength(xs)
        if p: rows.append(_row('period', genome, locus, chrom, start0, end, it, len(xs), round(1000.0 / p['P'], 4), 'clear' if p['R'] >= min_R else 'weak', dict(period_bp=int(p['P']), R=round(p['R'], 3), median_step_bp=int(p['median_step']))))
    return rows


def detect_deviation_segments(rows_by_name, background, window_start0, step, win, genome='', locus='', chrom='', z_min=4.0, min_windows=4, floors=None):
    """DETECTOR deviation_segments: stretches where a label-free profile row departs from its background. rows_by_name: {row name:
    values per window}; background: boolean mask; window_start0: genome coordinate of window 0; step / win in bp. item = '<row>-high'
    or '<row>-low'; count = windows; frequency = share of the windows of the locus inside the segment; confidence = mean |z|."""
    out = []; n = len(next(iter(rows_by_name.values())))
    for name, v in rows_by_name.items():
        for i, j, lab, z in robust_z_segments(v, background, z_min, min_windows, (floors or {}).get(name, 0.02)):
            out.append(_row('deviation_segments', genome, locus, chrom, window_start0 + i * step + win // 2 - step // 2, window_start0 + j * step + win // 2 + step // 2, f'{name}-{lab}', j - i + 1, round((j - i + 1) / n, 4), round(abs(z), 2), dict(z_min=z_min, min_windows=min_windows, mean_z=round(z, 2))))
    return out


def detect_tiled_runs(runs, genome='', locus='', chrom=''):
    """DETECTOR tiled_runs: catalogue runs that are not tandem blocks of one family. runs: [dict(start0, end, name, copies=[(start,
    end, family, strand)])]. item = name; count = copies; frequency = tandem share; confidence = the call of tandem_share()."""
    rows = []
    for r in runs:
        t = tandem_share(r['copies'])
        if t['call'] in ('tiled segment', 'higher-order run'): rows.append(_row('tiled_runs', genome, locus, chrom, r['start0'], r['end'], r['name'], len(r['copies']), round(t['tandem_share'], 3), t['call'], dict(n_families=t['n_families'], passes=round(t['passes'], 2))))
    return rows


if __name__ == '__main__':
    # made-up locus: 6 units 'S+ | a+ b-' of 1,000 bp (S 400, a 300, b 300), unit 4 carries an extra part c+
    items = []; x = 0
    for i in range(7):
        items.append(dict(tok='S+', kind='RUN', x=x, bp=400)); x += 400
        if i == 6: break
        for t, b in (('a+', 300), ('b-', 300)) + ((('c+', 200),) if i == 3 else ()): items.append(dict(tok=t, kind='TE', x=x, bp=b)); x += b
    U = units_from_anchor(items, lambda it: it['tok'] == 'S+'); assert len(U) == 6 and U[0]['bp'] == 1000 and U[3]['bp'] == 1200
    st = [tuple(q['tok'] for q in u['items']) for u in U]; assert token_edit_distance(st[0], st[3]) == 1 and abs(normalised_distance(st[0], st[3]) - 0.25) < 1e-9
    ty = unit_types(st); assert ty[st[0]] == 'T1' and len(set(ty.values())) == 1                     # one extra token: same type at cut 0.34
    c = core_parts(st); assert c['core'] == ('S+', 'a+', 'b-') and c['conservation'] == 1.0 and abs(c['freq']['c+'][1] - 1 / 6) < 1e-9
    lab, gt = geometry_types(U); assert lab.count('g1') == 5 and lab[3] == 'g2' and geometry_stretches(lab) == [('g1', 0, 2), ('g2', 3, 3), ('g1', 4, 5)]
    p = period_strength([1000 * i for i in range(12)]); assert abs(p['P'] - 1000) / 1000 < 0.01 and p['R'] > 0.98, p
    rng = np.random.RandomState(1); a = ''.join('ACGT'[i] for i in rng.randint(0, 4, 3000)); rc = a.encode().translate(_COMP)[::-1].decode(); b = ''.join('ACGT'[i] for i in rng.randint(0, 4, 3000))
    s1 = oriented_similarity(a, a); s2 = oriented_similarity(rc, a); s3 = oriented_similarity(b, a); assert s1['orientation'] == '+' and s1['containment'] == 1.0 and s2['orientation'] == '-' and s2['same'] and not s3['same']
    v = np.zeros(100); v[40:50] = 1.0; seg = robust_z_segments(v, np.ones(100, dtype=bool)); assert seg and seg[0][:3] == (40, 49, 'high')
    m = membership({'continuous': 0.12, 'blocks': -0.12, 'scattered': -0.6}); assert m['best'] == 'continuous' and not m['ambiguous'] and membership({'a': -0.1, 'b': -0.3})['best'] == 'unclassified'
    t1 = tandem_share([(i * 200, i * 200 + 200, 'F', '+') for i in range(8)]); t2 = tandem_share([(i * 200, i * 200 + 200, 'F%d' % i, '+') for i in range(6)]); t3 = tandem_share([(i * 200, i * 200 + 200, 'F%d' % (i % 3), '+') for i in range(12)])
    assert t1['call'] == 'tandem' and t2['call'] == 'tiled segment' and t3['call'] == 'higher-order run'
    d = detect_core_parts(U, 'X', 'L1', 'chr1', 0, x); assert list(d[0])[:11] == DETECTOR_COLUMNS and [r['core_or_accessory'] for r in d if r['item'] == 'c+'] == ['accessory']
    assert len(detect_unit_types(U)) == 1 and len(detect_geometry_stretches(U)) == 3 and detect_period({'S+': [u['x0'] for u in U] + [x - 400]})[0]['item'] == 'S+'
    assert detect_deviation_segments({'GC': v}, np.ones(100, dtype=bool), 5000, 100, 300)[0]['item'] == 'GC-high'
    assert detect_tiled_runs([dict(start0=0, end=1200, name='r1', copies=[(i * 200, i * 200 + 200, 'F%d' % i, '+') for i in range(6)])])[0]['confidence'] == 'tiled segment'
    print('arch_utils self-test: all checks passed')
