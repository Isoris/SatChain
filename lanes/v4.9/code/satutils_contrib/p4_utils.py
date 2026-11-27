"""p4_utils.py (2026-11-17, pattern 4 'unit-length variants'): reusable functions for LENGTH VARIATION of tandem-repeat monomers.
Contributor file of satutils_contrib (functions only, no project paths). Uses satutils.seq for strands.

What is here
  project_keep(ref, s)        the insertion-keeping replacement of satutils.seq.project (same inputs): row on the reference positions
                              PLUS the inserted bases and the deletions, left-normalised
  gaps / row_from / orient    the parts of project_keep
  call_events(ref, copies)    DETECTOR core: gaps shared by copies = indel events, with type and features
  seg_features / event_type   tandem segment, direct repeat, slippage, sub-unit multiple
  subperiods(ref)             shorter periods inside a unit (for 'sub-unit multiple')
  length_classes / assign_length_class   modes of a copy-length distribution
  adjacency_of_classes        are copies of one class next to each other more than by chance
  detect_indel_events, detect_tandem_segments, detect_length_classes   rows in the common detector-table layout
  DETECTOR_COLUMNS, detector_row

ALIGNMENT. Affine gap cost (parasail global alignment; match +2, mismatch -3, first gap base -GAP_OPEN = -16, further gap bases
-GAP_EXTEND = -1): a segment gained or lost is one gap. With this cost an insertion + deletion pair of the same length close together
(the tie that made satutils.seq.project read two neighbouring substitutions as a base without partner under unit cost) is never
preferred to substitutions: a 1-bp pair costs 32, two mismatches cost 10; a pair of length n separated by m matched bases is only chosen
when it saves more than 30 score units, i.e. roughly >= 7 mismatches in a row are avoided. equal_indel_pairs() counts what is left.
Gaps are LEFT-NORMALISED (moved to the leftmost equivalent place, never across another gap), as in VCF normalisation, so the same
event has the same coordinates in every copy.
COORDINATES (1-based on the reference). Insertion 'I<p>+<n>': n bases between reference bases p and p+1 (p = 0 or p = unit length: the
junction between two units). Deletion 'D<p>-<n>': reference bases p .. p+n-1 are missing in the copy.
Events are not polarised: insertion / deletion are relative to the reference monomer."""
import sys, os, collections
import numpy as np, edlib, parasail
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from satutils.seq import rc, B
MAT = parasail.matrix_create('ACGTN', 2, -3); GAP_OPEN, GAP_EXTEND = 16, 1
HOMO = 3; STRADJ = 2; SUBTOL = 0.05; SUBID = 0.75; TDID = 0.80; TDMIN = 4; MH = 3; MINCAR = 5; MINSHARE = 0.02
DETECTOR_COLUMNS = ['detector', 'genome', 'locus', 'chrom', 'start0', 'end', 'item', 'count', 'frequency', 'confidence', 'evidence']
def clean(s):
    """upper case, every character that is not A, C, G, T becomes N"""
    return ''.join(c if c in 'ACGT' else 'N' for c in s.upper())
def ident(a, b):
    """identity 0-1 of two short sequences aligned end to end: 1 - edits / length of the longer"""
    if not a or not b: return 0.0
    return 1 - edlib.align(a, b, mode='NW', task='distance')['editDistance'] / max(len(a), len(b))
def orient(ref, s, max_candidates=12):
    """the copy on the strand and rotation of the reference. Strand: the one on which the reference is found with fewer edits in the
    doubled copy (rule of satutils.seq.project). Rotation: the whole-reference search alone is NOT safe for copies with a long
    insertion or deletion (several windows tie, e.g. 'reference with 20 bases deleted' against 'copy with 20 bases inserted', and the
    first one is a wrong start), so the candidate starts are: every best window of the whole reference, of its first half (start) and
    of its second half (end), and the copy as stored; the candidate with the best AFFINE end-to-end score wins (ties: as stored, then
    the smallest shift). Input: two sequences. Output: sequence. Threshold: max_candidates 12."""
    best = None
    for q in (s, rc(s)):
        a = edlib.align(ref[:min(len(ref), len(q))], q + q, mode='HW', task='locations')
        if a['editDistance'] >= 0 and (best is None or a['editDistance'] < best[0]): best = (a['editDistance'], q, a['locations'])
    _, q, locs = best; n = len(q); h = max(1, len(ref) // 2); cand = [0] if q == s else []
    cand += [st % n for st, en in locs]
    if len(ref) >= 20:
        cand += [st % n for st, en in edlib.align(ref[:h], q + q, mode='HW', task='locations')['locations']]
        cand += [(en + 1) % n for st, en in edlib.align(ref[h:], q + q, mode='HW', task='locations')['locations']]
    seen = []; [seen.append(k) for k in cand if k not in seen]
    if len(seen) == 1: k = seen[0]; return q[k:] + q[:k]
    sc = [(parasail.nw_striped_32(q[k:] + q[:k], ref, GAP_OPEN, GAP_EXTEND, MAT).score, -j, k) for j, k in enumerate(seen[:max_candidates])]
    k = max(sc)[2]; return q[k:] + q[:k]
def gaps(ref, q, gap_open=GAP_OPEN, gap_extend=GAP_EXTEND):
    """affine global alignment of an oriented copy q to ref. Output: left-normalised gap list [(kind, r, i, n)]: kind 'I' (bases of
    the copy only) or 'D' (bases of the reference only), r = number of reference bases before the gap, i = number of copy bases before
    it, n = length. Thresholds: gap_open 16, gap_extend 1 (match +2, mismatch -3)."""
    cg = parasail.nw_trace_striped_32(q, ref, gap_open, gap_extend, MAT).cigar.decode
    if isinstance(cg, bytes): cg = cg.decode()
    ev = []; r = i = 0; num = ''
    for ch in cg:
        if ch.isdigit(): num += ch; continue
        n = int(num); num = ''
        if ch in '=XM': r += n; i += n
        elif ch == 'I': ev.append(['I', r, i, n]); i += n
        elif ch == 'D': ev.append(['D', r, i, n]); r += n
    pr = pi = 0
    for e in ev:                                   # left-normalise, never across the previous gap
        k, r, i, l = e
        if k == 'I':
            while r - 1 >= pr and i - 1 >= pi and q[i - 1] == q[i + l - 1]: r -= 1; i -= 1
            e[1], e[2] = r, i; pr, pi = r, i + l
        else:
            while r - 1 >= pr and i - 1 >= pi and ref[r - 1] == ref[r + l - 1]: r -= 1; i -= 1
            e[1], e[2] = r, i; pr, pi = r + l, i
    return [tuple(e) for e in ev]
def row_from(ref, q, ev):
    """row on the reference positions from a gap list: 0-3 = A, C, G, T; 4 = reference base missing in the copy; 5 = N"""
    row = np.full(len(ref), 4, np.int8); r = i = 0
    for k, er, ei, l in list(ev) + [('E', len(ref), len(q), 0)]:
        n = er - r
        if n > 0: row[r:er] = [B.get(c, 5) for c in q[i:i + n]]
        r = er; i = ei
        if k == 'I': i += l
        elif k == 'D': r += l
    return row
def project_keep(ref, s):
    """insertion-keeping version of satutils.seq.project (same inputs: reference monomer, copy as stored). Output dict:
    row (as project, but 5 = N), insertions [(after reference position p (0 .. len(ref)), inserted sequence)], deletions
    [(first, last reference position, 1-based)], unit (the copy on the strand and rotation of the reference), length, gaps.
    len(unit) == len(ref) + inserted bases - deleted bases always holds."""
    ref = clean(ref); q = orient(ref, clean(s)); ev = gaps(ref, q)
    return dict(row=row_from(ref, q, ev), insertions=[(r, q[i:i + l]) for k, r, i, l in ev if k == 'I'], deletions=[(r + 1, r + l) for k, r, i, l in ev if k == 'D'], unit=q, length=len(q), gaps=ev)
def equal_indel_pairs(ev, max_between=3):
    """number of insertion + deletion pairs of the same length with <= max_between aligned bases between them in one gap list (the
    pattern that under unit cost is often two substitutions). Under the affine cost used here it should be 0 or rare."""
    n = 0
    for a, b in zip(ev, ev[1:]):
        if {a[0], b[0]} == {'I', 'D'} and a[3] == b[3]:
            end_a = a[1] + (a[3] if a[0] == 'D' else 0)
            if b[1] - end_a <= max_between: n += 1
    return n
def motif(s):
    """shortest motif m with s = m repeated a whole number of times"""
    for p in range(1, len(s) + 1):
        if len(s) % p == 0 and s == s[:p] * (len(s) // p): return s[:p]
def subperiods(ref, min_identity=SUBID, min_period=7):
    """shorter periods inside a unit: shifts p (min_period .. half the unit) at which the unit read p bases later (circular) is
    >= min_identity (0.75) identical to itself AND needs no more edits than p (the trivial 'delete p, insert p' alignment always
    exists); local maxima only. Output [(p, identity)]. Units < 28 bp: []."""
    L = len(ref)
    if L < 4 * min_period: return []
    sc = {}
    for p in range(min_period, L // 2 + 1):
        d = edlib.align(ref, ref[p:] + ref[:p], mode='NW', task='distance', k=int((1 - min_identity) * L) + 1)['editDistance']
        if 0 <= d <= min((1 - min_identity) * L, p): sc[p] = 1 - d / L
    return [(p, round(v, 3)) for p, v in sc.items() if v >= sc.get(p - 1, 0) and v >= sc.get(p + 1, 0)]
def features(l, seq, ctx_left, ctx_right, subs=()):
    """features of one left-normalised event: seq = gained or lost bases, ctx_left / ctx_right = sequence just before / after them.
    Output dict: motif (<= 6 bp, else ''), motif_copies_adjacent, microhomology_bp (the event can slide right by that many bases),
    tandem_identity (best identity of seq with the equally long segment before or after it), subunit ('k x p' when the length is
    within SUBTOL = 5 % of k x a sub-period p)."""
    m = motif(seq); lm = len(m); adj = 0
    while ctx_right[adj * lm:(adj + 1) * lm] == m: adj += 1
    back = 0
    while len(ctx_left) >= (back + 1) * lm and ctx_left[len(ctx_left) - (back + 1) * lm:len(ctx_left) - back * lm] == m: back += 1
    adj += back
    both = seq + ctx_right; h = 0
    while h < len(ctx_right) and both[h] == ctx_right[h]: h += 1
    tdr = ident(seq, ctx_right[:l]) if len(ctx_right) >= l else 0.0; tdl = ident(seq, ctx_left[-l:]) if len(ctx_left) >= l else 0.0
    sub = ''
    for p, v in subs:
        k = round(l / p)
        if k >= 1 and abs(l - k * p) <= max(1, SUBTOL * k * p): sub = f'{k}x{p}'; break
    return dict(motif=m if lm <= 6 else '', motif_copies_adjacent=adj if lm <= 6 else 0, microhomology_bp=h, tandem_identity=round(max(tdr, tdl), 3), subunit=sub)
def seg_features(X, a, l, subs=()):
    """X = the molecule that HAS the segment (reference for a deletion, carrier copy for an insertion), read as a circle; the segment
    starts at 0-based a and is l long. It is left-normalised first. Output (a, features)."""
    n = len(X); X5 = X * 5; a += 2 * n; k = 0
    while k < n and X5[a - 1] == X5[a + l - 1]: a -= 1; k += 1
    w = max(l, 30); return a - 2 * n, features(l, X5[a:a + l], X5[max(0, a - w):a], X5[a + l:a + l + w], subs)
def event_type(l, f, tandem_identity=TDID, microhomology=MH):
    """type of an event from its features (first rule that holds):
    slippage          <= 30 bp, whole copies of a 1-6-bp motif repeated next to it (homopolymer >= HOMO = 3 further bases, longer
                      motif >= STRADJ = 2 further copies)
    subunit_multiple  length = k x a sub-period of the unit (features['subunit'])
    tandem_segment    >= TDMIN = 4 bp and >= tandem_identity (0.80) identical to the neighbouring segment: tandem duplication of a part
                      of the monomer or loss of one of two tandem copies (what out-of-register exchange makes)
    direct_repeat     microhomology of >= `microhomology` (3) bases at its ends, shorter than the event
    other"""
    m = f['motif']
    if m and l <= 30 and ((len(m) == 1 and f['motif_copies_adjacent'] >= HOMO) or (len(m) > 1 and f['motif_copies_adjacent'] >= STRADJ)): return 'slippage'
    if f['subunit']: return 'subunit_multiple'
    if l >= TDMIN and f['tandem_identity'] >= tandem_identity: return 'tandem_segment'
    if microhomology <= f['microhomology_bp'] < l: return 'direct_repeat'
    return 'other'
def event_name(kind, r, l):
    """'I<p>+<n>' or 'D<p>-<n>' (see module docstring)"""
    return f'I{r}+{l}' if kind == 'I' else f'D{r + 1}-{l}'
def call_events(ref, copies, min_carriers=MINCAR, min_share=MINSHARE, subs=None, min_report=2):
    """DETECTOR core. Inputs: reference monomer, list of copies (as stored; any strand / rotation).
    Every copy is aligned (orient, gaps); identical gaps of different copies are one event; near-identical gaps are merged into the
    most frequent one (events < 5 bp: same length, place within 1 bp; longer: length and place within 10 % of the length (>= 1 / 2 bp),
    inserted sequence >= 80 % identical; insertion after the last base = insertion before base 1).
    An event is CALLED with >= min_carriers (5) copies and >= min_share (0.02) of the copies. Events with < min_report carriers are
    not returned (they stay in `gaps`).
    Output dict: units (oriented copies), gaps (per copy), M (rows on the reference positions), subperiods,
    events = list of dicts (kind 'I'/'D', r, length, name, carriers = sorted copy indices, sequence, called, type, features...,
    inserted = {copy index: inserted sequence} for insertions), most frequent first; equal_indel_pairs (count over all copies)."""
    ref = clean(ref); L = len(ref); n = len(copies); subs = subperiods(ref) if subs is None else subs
    Q = []; GA = []; M = np.zeros((n, L), np.int8)
    for x, s in enumerate(copies):
        q = orient(ref, clean(s)); ev = gaps(ref, q); Q.append(q); GA.append(ev); M[x] = row_from(ref, q, ev)
    key = lambda e: (e[0], 0 if (e[0] == 'I' and e[1] == L) else e[1], e[3])
    cnt = collections.Counter(key(e) for ev in GA for e in ev); iseq = collections.defaultdict(collections.Counter)
    for q, ev in zip(Q, GA):
        for e in ev:
            if e[0] == 'I': iseq[key(e)][q[e[2]:e[2] + e[3]]] += 1
    heads = []; h_of = {}
    for k_, c in sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0])):
        kind, r, l = k_; hit = None
        for h in heads:
            if h[0] != kind: continue
            dr = abs(h[1] - r); dr = min(dr, L - dr); hl = h[2]
            if hl < 5:
                if l != hl or dr > 1: continue
            else:
                if abs(l - hl) > max(1, round(0.1 * hl)) or dr > max(2, round(0.1 * hl)): continue
                if kind == 'I' and ident(iseq[h].most_common(1)[0][0], iseq[k_].most_common(1)[0][0]) < 0.8: continue
            hit = h; break
        if hit is None: heads.append(k_); hit = k_
        h_of[k_] = hit
    car = collections.defaultdict(dict); where = {}
    for x, ev in enumerate(GA):
        for e in ev:
            h = h_of[key(e)]; car[h].setdefault(x, Q[x][e[2]:e[2] + e[3]] if e[0] == 'I' else '')
            if key(e) == h and h not in where: where[h] = (x, e)
    out = []
    for h in sorted(car, key=lambda h: (-len(car[h]), h)):
        kind, r, l = h; nc = len(car[h])
        if nc < min_report: continue
        x, e = where[h]
        if kind == 'I': sq = Q[x][e[2]:e[2] + l]; _, ft = seg_features(Q[x], e[2], l, subs)
        else: sq = ref[r:r + l]; _, ft = seg_features(ref, r, l, subs)
        out.append(dict(kind=kind, r=r, length=l, name=event_name(kind, r, l), carriers=sorted(car[h]), sequence=sq, called=bool(nc >= min_carriers and nc >= min_share * n),
                        type=event_type(l, ft), at_unit_junction=int((kind == 'I' and r in (0, L)) or (kind == 'D' and (r == 0 or r + l == L))),
                        inserted=dict(car[h]) if kind == 'I' else {}, **ft))
    return dict(ref=ref, units=Q, gaps=GA, M=M, subperiods=subs, events=out, gap_keys=len(cnt), equal_indel_pairs=sum(equal_indel_pairs(ev) for ev in GA))
def length_classes(lengths, tol_bp=3, tol_percent=2.0, min_share=0.05, min_n=8):
    """LENGTH CLASSES = modes of a copy-length distribution. Modes are taken from the most frequent length downwards; a mode opens a
    class when it lies >= TOL = max(tol_bp (3), tol_percent (2 %) of the mode) from every open class and the lengths within TOL / 2 of
    it hold >= min_share (5 %) of the copies and >= min_n (8) copies. Input: 1-D integer array. Output: list of modes, largest class
    first (always >= 1 element)."""
    L = np.asarray(lengths); cnt = collections.Counter(L.tolist()); N = len(L); modes = []; vals = np.array(sorted(cnt)); cc = np.array([cnt[v] for v in vals])
    for m, c in sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0])):
        tol = max(tol_bp, tol_percent / 100 * m)
        if any(abs(m - x) < max(tol, max(tol_bp, tol_percent / 100 * x)) for x in modes): continue
        if int(cc[np.abs(vals - m) <= tol / 2].sum()) >= max(min_n, min_share * N): modes.append(int(m))
    return modes or [int(vals[cc.argmax()])]
def assign_length_class(lengths, modes, tol_bp=3, tol_percent=2.0):
    """index of the nearest class mode for every length, -1 ('other') when it is >= TOL from it"""
    L = np.asarray(lengths); md = np.array(modes); d = np.abs(L[:, None] - md[None, :]); j = d.argmin(1); tol = np.maximum(tol_bp, tol_percent / 100 * md[j])
    return np.where(d[np.arange(len(L)), j] < tol, j, -1)
def adjacency_of_classes(parts, labels, lag=1):
    """are copies of the same MINORITY class (label >= 1) next to each other more often than by chance?
    parts = list of (start0 array, end array) per array, copies in genome order; labels = class index per copy, concatenated in the
    same order. Only pairs whose copies touch (end of one = start of the next, over `lag` steps) are counted.
    Output (observed same-class pairs, expected when the labels are shuffled inside each array). Ratio > 1 = blocks; lag 1 < 1 with
    lag 2 > 1 = alternation (higher-order unit); 1 = no order."""
    obs = exp = 0.0; p = 0
    for s0, e0 in parts:
        n = len(s0); lb = labels[p:p + n]; p += n
        if n <= lag: continue
        t = np.ones(n - lag, bool)
        for j in range(lag): t &= (s0[1 + j:n - lag + 1 + j] == e0[j:n - lag + j])
        npair = int(t.sum())
        if not npair: continue
        a, b = lb[:-lag][t], lb[lag:][t]; obs += int(((a == b) & (a >= 1)).sum()); c = np.bincount(lb[lb >= 1], minlength=2)[1:]
        exp += npair * float((c * (c - 1)).sum()) / (n * (n - 1))
    return obs, exp
def detector_row(detector, genome, locus, item, count, frequency, confidence, evidence, chrom='NA', start0='NA', end='NA', **own):
    """one row of a detector table (common columns first, then the detector's own). evidence = dict -> 'key=value;key=value'"""
    ev = ';'.join(f'{k}={v}' for k, v in evidence.items()) if isinstance(evidence, dict) else str(evidence)
    return dict(detector=detector, genome=genome, locus=locus, chrom=chrom, start0=start0, end=end, item=item, count=count, frequency=frequency, confidence=confidence, evidence=ev, **own)
def _conf(e, n):
    return 'clear' if (e['called'] and len(e['carriers']) >= 10) else ('weak' if e['called'] else 'below threshold')
def detect_indel_events(ref, copies, genome='NA', locus='NA', called_only=True, **kw):
    """DETECTOR 'indel_event': one row per indel event of a set of copies of one monomer family (call_events).
    count = carrier copies, frequency = share of the copies (per copy). confidence: clear (called, >= 10 carriers), weak (called).
    Own columns: kind, position, length_bp, type, sequence."""
    res = call_events(ref, copies, **kw); n = len(copies); out = []
    for e in res['events']:
        if called_only and not e['called']: continue
        out.append(detector_row('indel_event', genome, locus, e['name'], len(e['carriers']), round(len(e['carriers']) / n, 4), _conf(e, n),
                                dict(type=e['type'], microhomology_bp=e['microhomology_bp'], tandem_identity=e['tandem_identity'], motif=e['motif'] or 'none', subunit=e['subunit'] or 'none', junction=e['at_unit_junction']),
                                kind='insertion' if e['kind'] == 'I' else 'deletion', position=e['r'] if e['kind'] == 'I' else e['r'] + 1, length_bp=e['length'], type=e['type'], sequence=e['sequence']))
    return out
def detect_tandem_segments(ref, copies, genome='NA', locus='NA', **kw):
    """DETECTOR 'tandem_segment_inside_monomer': the called events of type tandem_segment or subunit_multiple (a part of the monomer
    present twice in a row in some copies and once in others). count / frequency as detect_indel_events."""
    return [dict(r, detector='tandem_segment_inside_monomer') for r in detect_indel_events(ref, copies, genome, locus, **kw) if r['type'] in ('tandem_segment', 'subunit_multiple')]
def detect_length_classes(lengths, genome='NA', locus='NA', **kw):
    """DETECTOR 'length_class': one row per length class of a copy-length distribution (length_classes). item = '<mode> bp',
    count = copies in the class, frequency = share of the copies, confidence = clear (>= 2 classes, class >= 10 % of copies) / weak.
    Own columns: mode_bp, difference_to_main_bp, n_classes."""
    L = np.asarray(lengths); md = length_classes(L, **kw); lb = assign_length_class(L, md, kw.get('tol_bp', 3), kw.get('tol_percent', 2.0)); out = []
    for j, m in enumerate(md):
        c = int((lb == j).sum()); out.append(detector_row('length_class', genome, locus, f'{m} bp', c, round(c / len(L), 4), 'clear' if (len(md) >= 2 and c >= 0.1 * len(L)) else 'weak',
                                                          dict(classes=len(md), other=int((lb < 0).sum())), mode_bp=m, difference_to_main_bp=m - md[0], n_classes=len(md)))
    return out
if __name__ == '__main__':
    import random
    rg = random.Random(1); ref = ''.join(rg.choice('ACGT') for _ in range(120))
    dup = ref[:60] + ref[40:60] + ref[60:]                  # tandem duplication of bases 41-60 (20 bp)
    dele = ref[:80] + ref[95:]                              # deletion of bases 81-95
    sub2 = ref[:30] + ('A' if ref[30] != 'A' else 'C') + ('A' if ref[31] != 'A' else 'C') + ref[32:]      # two neighbouring substitutions
    rot = lambda s, k: s[k:] + s[:k]
    copies = [ref] * 20 + [rot(dup, 17)] * 8 + [rc(rot(dele, 50))] * 6 + [sub2] * 6
    p = project_keep(ref, rot(dup, 17)); assert p['length'] == 140 and len(p['insertions']) == 1 and len(p['insertions'][0][1]) == 20 and (p['row'] < 4).all(), p['insertions']
    p2 = project_keep(ref, sub2); assert not p2['insertions'] and not p2['deletions'] and (p2['row'] < 4).all()
    res = call_events(ref, copies); ev = {e['name']: e for e in res['events']}
    assert res['equal_indel_pairs'] == 0
    ins = [e for e in res['events'] if e['kind'] == 'I']; de = [e for e in res['events'] if e['kind'] == 'D']
    assert len(ins) == 1 and ins[0]['length'] == 20 and len(ins[0]['carriers']) == 8 and ins[0]['type'] == 'tandem_segment' and 20 <= ins[0]['r'] <= 40, ins
    assert len(de) == 1 and de[0]['length'] == 15 and len(de[0]['carriers']) == 6 and 66 <= de[0]['r'] <= 80, de
    assert all(len(u) == 120 + sum(g[3] if g[0] == 'I' else -g[3] for g in gp) for u, gp in zip(res['units'], res['gaps']))
    md = length_classes(np.array([200] * 80 + [201] * 5 + [253] * 30 + [230] * 2)); assert md == [200, 253], md
    assert list(assign_length_class(np.array([199, 253, 230]), md)) == [0, 1, -1]
    s0 = np.arange(0, 1000, 100); o, e = adjacency_of_classes([(s0, s0 + 100)], np.array([0, 0, 1, 1, 1, 0, 0, 0, 0, 0])); assert o == 2 and abs(e - 9 * 6 / 90) < 1e-9
    hp = 'ACGTTGCAAT' * 3 + 'AAAAAAA' + 'GCTAGGCTTC' * 3; assert seg_features(hp[:30] + 'A' + hp[30:], 33, 1)[0] == 30
    assert subperiods(('ACGTTGCAATCGGATC' * 4)) and subperiods(('ACGTTGCAATCGGATC' * 4))[0][0] == 16
    rows = detect_indel_events(ref, copies, 'test', 'fam'); assert [r['item'] for r in rows] == [ins[0]['name'], de[0]['name']] and list(rows[0])[:11] == DETECTOR_COLUMNS
    assert len(detect_tandem_segments(ref, copies)) == 1 and len(detect_length_classes(np.array([200] * 80 + [253] * 30))) == 2
    print('p4_utils self-test passed:', ins[0]['name'], de[0]['name'])
