"""p8_utils.py (2026-11-17, contributor: pattern 8 'strand switches'). Reusable functions for the strand of tandem repeats along a
locus and for inversion junctions. Functions only; no project paths. Uses satutils.seq.rc when the package is importable.
  strand_windows       window-wise strand caller along a sequence, against one or several representatives (both strands, circular)
  strand_segments      window calls -> segments of one strand (per frame), short unsupported segments dropped
  align_positions      per base of a sequence: matched or not, and its position in the representative (one strand)
  arm_end              base-level end of a repeat arm on one strand (where own-strand matches stop beating other-strand matches)
  junction             both arms of one strand switch: breakpoint interval, width, monomer position on both sides
  mirror_arms          are the two arms of a junction mirror images of each other (diagonal vs off-diagonal chunk identity)
  inversion_phase      do the four monomer positions around an inverted block fit an inversion in place of a tandem array
  recurrence_groups    group blocks of similar length (a block that recurs in every composite unit is one event copied, not many)
  detector_row         one row of a detector table (shared first columns)
"""
import collections
import numpy as np, edlib
try:
    from satutils.seq import rc
except Exception:                                    # stand-alone use
    _C = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
    def rc(s):
        """reverse complement"""
        return s.translate(_C)[::-1]
DETECTOR_COLUMNS = ['detector', 'genome', 'locus', 'chrom', 'start0', 'end', 'item', 'count', 'frequency', 'confidence', 'evidence']
FLIP = {'+': '-', '-': '+'}

def _hw_identity(q, t, kmax=-1):
    r = edlib.align(q, t, mode='HW', task='distance', k=kmax)
    return 0.0 if r['editDistance'] < 0 else 100.0 * (1 - r['editDistance'] / max(1, len(q)))

def strand_windows(seq, reps, window=None, step=None, min_identity=70.0, margin=8.0, max_n=0.3):
    """Window-wise strand caller along a locus, independent of any per-array consensus.
    Every window of `seq` is aligned as a whole (edlib 'HW') inside the representative repeated (so the phase is free = circular) on
    both strands, for every representative in `reps` (dict name -> sequence); the best representative gives the call.
    Thresholds: window = length of the first representative clamped to 100-300 bp (default); step = window // 2; a window is called
    '+' or '-' when the best identity >= min_identity (70) and the two strands differ by >= margin (8 points); windows with more than
    max_n (0.3) of N are 'N'; everything else '.'.
    Output: list of dicts (start, end, family, id_fwd, id_rev, call); coordinates are indices in `seq`."""
    names = list(reps)
    if not names: return []
    w = window or min(max(len(reps[names[0]]), 100), 300); st = step or max(1, w // 2)
    tg = {}
    for f in names:
        s = reps[f].upper(); t = s * (2 + w // len(s)); tg[f] = (t, rc(t))
    kmax = int(w * (100 - min_identity + 12) / 100); out = []; seq = seq.upper()
    for i in range(0, max(1, len(seq) - w + 1), st):
        q = seq[i:i + w]
        if q.count('N') > max_n * len(q): out.append(dict(start=i, end=i + len(q), family='', id_fwd=0.0, id_rev=0.0, call='N')); continue
        best = None
        for f in names:
            x = _hw_identity(q, tg[f][0], kmax); y = _hw_identity(q, tg[f][1], kmax)
            if best is None or max(x, y) > max(best[1], best[2]): best = (f, x, y)
        f, x, y = best
        call = ('+' if x > y else '-') if (max(x, y) >= min_identity and abs(x - y) >= margin) else '.'
        out.append(dict(start=i, end=i + len(q), family=f if max(x, y) > 0 else '', id_fwd=round(x, 1), id_rev=round(y, 1), call=call))
    return out

def strand_segments(windows, frame_of=None, single_window_margin=25.0):
    """Window calls (output of strand_windows) -> segments of consecutive confident windows on one strand.
    frame_of: optional dict family -> (frame name, '+' or '-'): families whose representatives are homologous share a frame and the
    sign puts them on one strand; a family missing from the dict is its own frame (strands of unrelated families are never compared).
    Thresholds: a segment made of ONE window is kept only when its strand margin >= single_window_margin (25 points).
    Output: dict frame -> list of segments (strand, start, end, n_windows, confident_bp, windows=[(start, end, margin, family)])."""
    raw = collections.defaultdict(list)
    for x in windows:
        if x['call'] not in ('+', '-'): continue
        fr, sg = (frame_of or {}).get(x['family'], (x['family'], '+'))
        raw[fr].append((x['start'], x['end'], x['call'] if sg == '+' else FLIP[x['call']], abs(x['id_fwd'] - x['id_rev']), x['family']))
    out = {}
    for fr, v in raw.items():
        R = []
        for (s, e, st, mg, f) in v:
            if R and R[-1]['strand'] == st: R[-1]['windows'].append((s, e, mg, f))
            else: R.append(dict(strand=st, windows=[(s, e, mg, f)]))
        R = [x for x in R if len(x['windows']) >= 2 or x['windows'][0][2] >= single_window_margin]
        M = []
        for x in R:
            if M and M[-1]['strand'] == x['strand']: M[-1]['windows'] += x['windows']
            else: M.append(x)
        for x in M:
            ws = x['windows']
            x.update(start=ws[0][0], end=ws[-1][1], n_windows=len(ws), confident_bp=sum(min(e, ws[i + 1][0] if i + 1 < len(ws) else e) - s for i, (s, e, _, _) in enumerate(ws)))
        out[fr] = M
    return out

def align_positions(q, rep, strand='+'):
    """Per base of q: matched (1 / 0) and its position in the representative.
    q is aligned end to end inside the representative repeated (edlib 'HW', path), on the given strand of the representative.
    Output: (match int8 array, position int64 array); position is 0-based on the representative's OWN strand whatever `strand` is,
    -1 for an inserted base. No thresholds."""
    r = len(rep); t = rep * (len(q) // r + 3)
    if strand == '-': t = rc(t)
    a = edlib.align(q, t, mode='HW', task='path')
    m = np.zeros(len(q), dtype=np.int8); tp = np.full(len(q), -1, dtype=np.int64)
    if a['editDistance'] < 0 or not a['cigar']: return m, tp
    i = 0; x = a['locations'][0][0]; num = 0
    for ch in a['cigar']:
        if ch.isdigit(): num = num * 10 + ord(ch) - 48; continue
        if ch == '=': m[i:i + num] = 1; tp[i:i + num] = np.arange(x, x + num); i += num; x += num
        elif ch == 'X': tp[i:i + num] = np.arange(x, x + num); i += num; x += num
        elif ch == 'I': i += num
        elif ch == 'D': x += num
        num = 0
    ok = tp >= 0; tp[ok] = tp[ok] % r
    if strand == '-': tp[ok] = r - 1 - tp[ok]
    return m, tp

def arm_end(q, rep, strand, side, anchor=None, drift=0.08, tol=3.0):
    """Base-level end of a repeat arm inside q.
    q is aligned to the representative on the arm's strand and on the other strand; per base D = match_own - match_other - drift;
    side 'L' (the arm lies at the left of q): the arm ends where the running sum of D from the left is highest;
    side 'R' (the arm lies at the right of q): the arm starts where the running sum from the right is highest.
    anchor: index that is known to be inside the arm (centre of the last confident window); the end is not searched on the arm side
    of it. Thresholds: drift = 0.08 per base (own strand must beat the other strand by this much, so the sum falls in unrelated
    sequence); tol = 3 (indices whose sum is within tol of the maximum give the uncertainty band).
    Output: dict pos (index: one past the last arm base for 'L', first arm base for 'R'), lo, hi (band), mono (1-based position in
    the representative of the arm's base at the junction, -1 if none), score, arm_identity (% matches over the 300 arm bases next to
    the junction). None when q is shorter than 30 bp or more than half N."""
    if len(q) < 30 or q.count('N') > 0.5 * len(q): return None
    q2 = q.replace('N', 'A'); mo, tpo = align_positions(q2, rep, strand); mx, _ = align_positions(q2, rep, FLIP[strand])
    D = mo.astype(float) - mx.astype(float) - drift
    D[np.frombuffer(q.encode(), dtype=np.uint8) == 78] = -1.0
    if side == 'L':
        C = np.concatenate([[0.0], np.cumsum(D)])
        if anchor is not None: C[:max(0, min(len(C) - 1, anchor))] = -1e9
        t = int(np.argmax(C)); band = np.nonzero(C >= C.max() - tol)[0]; j = t - 1
        while j >= 0 and tpo[j] < 0: j -= 1
        mono = int(tpo[j]) + 1 if j >= 0 else -1
        idn = float(mo[max(0, t - 300):t].mean()) * 100 if t > 0 else 0.0
    else:
        C = np.concatenate([np.cumsum(D[::-1])[::-1], [0.0]])
        if anchor is not None: C[max(1, min(len(C), anchor + 1)):] = -1e9
        t = len(C) - 1 - int(np.argmax(C[::-1])); band = np.nonzero(C >= C.max() - tol)[0]; j = t
        while j < len(q) and tpo[j] < 0: j += 1
        mono = int(tpo[j]) + 1 if j < len(q) else -1
        idn = float(mo[t:t + 300].mean()) * 100 if t < len(q) else 0.0
    return dict(pos=t, lo=int(band.min()), hi=int(band.max()), mono=mono, score=float(C.max()), arm_identity=round(idn, 1))

def junction(q, rep_left, strand_left, rep_right, strand_right, anchor_left=None, anchor_right=None, direct_bp=100, abrupt_bp=20, phase_tol=10):
    """One strand switch inside q (left arm on strand_left of rep_left, right arm on strand_right of rep_right).
    Output: dict left_end, right_start (indices in q), width (right_start - left_end; < 0 = the arms overlap), mono_left, mono_right
    (1-based positions in the representative), mono_difference (circular, same family only), same_monomer_position (a junction that is
    its own mirror image breaks both arms at the same position), kind.
    Thresholds: kind = 'abrupt' when |width| <= abrupt_bp (20), 'arms overlap' when width < -abrupt_bp, 'short spacer' up to direct_bp
    (100), else 'interruption'; same position = |difference| <= max(phase_tol, |width| + phase_tol) with phase_tol = 10."""
    l = arm_end(q, rep_left, strand_left, 'L', anchor_left); r = arm_end(q, rep_right, strand_right, 'R', anchor_right)
    if l is None or r is None: return None
    w = r['pos'] - l['pos']; d = ''; same = ''
    if rep_left == rep_right and l['mono'] > 0 and r['mono'] > 0:
        u = len(rep_left); d = (r['mono'] - l['mono']) % u; d = d if d <= u / 2 else d - u; same = int(abs(d) <= max(phase_tol, abs(w) + phase_tol))
    kind = 'abrupt' if abs(w) <= abrupt_bp else ('arms overlap' if w < 0 else ('short spacer' if w <= direct_bp else 'interruption'))
    return dict(left_end=l['pos'], right_start=r['pos'], width=w, mono_left=l['mono'], mono_right=r['mono'], mono_difference=d, same_monomer_position=same, kind=kind,
                left_band=(l['lo'], l['hi']), right_band=(r['lo'], r['hi']), left_identity=l['arm_identity'], right_identity=r['arm_identity'])

def mirror_arms(left, right, unit, max_chunks=8, min_chunks=3, min_delta=2.0, min_rows=0.75):
    """Mirror test of the two arms of a junction (a recent inversion duplication / palindrome gives symmetric arms).
    left = sequence that ENDS at the junction, right = sequence that STARTS at it. Chunk i (size = unit clamped to 100-1,500 bp) counted
    outward on the left is compared (edlib 'HW', the left chunk inside the padded target) with the reverse complement of chunk j
    outward on the right, padded by one chunk on both sides so that the monomer phase is free. In mirrored arms chunk i matches chunk i
    better than any other chunk (diagonal > off-diagonal); in an ordinary array every chunk matches every chunk equally.
    Thresholds: at least min_chunks (3) chunks per arm, at most max_chunks (8); 'mirrored' = diagonal mean - off-diagonal mean >=
    min_delta (2 points) and the diagonal is the best of its row in >= min_rows (0.75) of rows; 'uninformative (arms homogeneous)' =
    off-diagonal >= 99 %; 'not mirrored' = delta < 1 or rows < 0.5; else 'weak'. Chunks with N are skipped.
    Output: dict verdict, n, chunk, diag, off, delta, rows_best, first_chunk, matrix (numpy, rows = left chunks)."""
    cs = min(max(unit, 100), 1500); n = int(min(max_chunks, len(left) // cs, len(right) // cs))
    if n < min_chunks: return dict(n=max(n, 0), verdict='arms too short', chunk=cs)
    L = len(left); Ls = [left[L - (i + 1) * cs:L - i * cs] for i in range(n)]
    Rs = [rc(right[max(0, j * cs - cs):(j + 1) * cs + cs]) for j in range(n)]
    M = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(n):
            if Ls[i] and Rs[j] and 'N' not in Ls[i] and Rs[j].count('N') <= 5: M[i, j] = _hw_identity(Ls[i], Rs[j])
    dg = np.diag(M); off = M[~np.eye(n, dtype=bool)]
    if np.isnan(dg).all() or np.isnan(off).all(): return dict(n=n, verdict='not testable', chunk=cs)
    d = float(np.nanmean(dg)); o = float(np.nanmean(off)); rows = tested = 0
    for i in range(n):
        rest = np.delete(M[i], i)
        if not np.isnan(M[i, i]) and not np.isnan(rest).all(): tested += 1; rows += int(M[i, i] >= np.nanmax(rest))
    rs = rows / max(1, tested)
    if d - o >= min_delta and rs >= min_rows: v = 'mirrored'
    elif o >= 99.0 and d - o < min_delta: v = 'uninformative (arms homogeneous)'
    elif d - o < 1.0 or rs < 0.5: v = 'not mirrored'
    else: v = 'weak'
    return dict(n=n, verdict=v, chunk=cs, diag=round(d, 2), off=round(o, 2), delta=round(d - o, 2), rows_best=round(rs, 2),
                first_chunk=round(float(dg[0]), 1) if not np.isnan(dg[0]) else '', matrix=M)

def inversion_phase(p_left_flank_end, p_block_start, p_block_end, p_right_flank_start, unit, tol=10):
    """Do the monomer positions around an inverted block fit an inversion IN PLACE of a stretch of one tandem array?
    Positions are 1-based positions in the representative (own strand of the representative, as given by arm_end / junction): last base
    of the left flank, first and last base of the inverted block (genome order), first base of the right flank.
    An inversion in place keeps the phase of the array: the block's last base continues the left flank (difference +1 or -1) and the
    block's first base is continued by the right flank. Any other combination means the block was not simply turned around where it
    stood (inserted piece, different source, later changes at the junctions).
    Threshold: both circular differences within tol (10) bp of one base step.
    Output: dict d_block_end_vs_left_flank, d_block_start_vs_right_flank, consistent (1 / 0)."""
    def cd(x):
        x %= unit; return x if x <= unit / 2 else x - unit
    d1 = cd(p_block_end - p_left_flank_end); d2 = cd(p_block_start - p_right_flank_start)
    ok = (abs(d1 - 1) <= tol and abs(d2 + 1) <= tol) or (abs(d1 + 1) <= tol and abs(d2 - 1) <= tol)
    return dict(d_block_end_vs_left_flank=d1, d_block_start_vs_right_flank=d2, consistent=int(ok))

def recurrence_groups(lengths, tol=0.30, min_n=3):
    """Group blocks of similar length inside one locus: sorted lengths are chained while a length is <= (1 + 2 * tol) x the smallest of
    its group (tol 0.30); groups of >= min_n (3) are recurrent (the same block in many composite units = one event copied with the unit).
    Output: list, one group number per input (0 = not recurrent), same order as the input."""
    order = sorted(range(len(lengths)), key=lambda i: lengths[i]); groups = []
    for i in order:
        if groups and lengths[i] <= lengths[groups[-1][0]] * (1 + 2 * tol): groups[-1].append(i)
        else: groups.append([i])
    out = [0] * len(lengths); g = 0
    for grp in groups:
        if len(grp) >= min_n:
            g += 1
            for i in grp: out[i] = g
    return out

def detector_row(detector, genome, locus, chrom, start0, end, item, count=1, frequency='', confidence='', evidence=None, **own):
    """One row of a detector table: the shared first columns (DETECTOR_COLUMNS), then the caller's own columns.
    evidence: dict of measured quantities, written as key=value;key=value."""
    ev = ';'.join(f'{k}={v}' for k, v in (evidence or {}).items())
    row = dict(detector=detector, genome=genome, locus=locus, chrom=chrom, start0=start0, end=end, item=item, count=count, frequency=frequency, confidence=confidence, evidence=ev)
    row.update(own); return row

if __name__ == '__main__':
    import random
    rng = random.Random(8)
    def mut(s, rate):
        return ''.join((rng.choice('ACGT') if rng.random() < rate else ch) for ch in s)
    rep = ''.join(rng.choice('ACGT') for _ in range(200))
    def array(n, start_phase=0, rate=0.05):
        return ''.join(mut(rep, rate) for _ in range(n + 1))[start_phase:start_phase + n * 200]
    flankL = ''.join(rng.choice('ACGT') for _ in range(500))
    # 1. inversion in place: 60 monomers, bases 4,070-7,130 turned around
    arr = array(60); a, b = 4070, 7130; inv = arr[:a] + rc(arr[a:b]) + arr[b:]; seq = flankL + inv
    W = strand_windows(seq, {'rep': rep}); S = strand_segments(W)['rep']
    assert [s['strand'] for s in S] == ['+', '-', '+'], [s['strand'] for s in S]
    pos = []
    for A, B in zip(S, S[1:]):
        qs = max(0, A['windows'][-1][0] - 400); qe = B['windows'][0][1] + 400
        j = junction(seq[qs:qe], rep, A['strand'], rep, B['strand'], (A['windows'][-1][0] + A['windows'][-1][1]) // 2 - qs, (B['windows'][0][0] + B['windows'][0][1]) // 2 - qs)
        pos.append((qs + j['left_end'], qs + j['right_start'], j))
    assert abs(pos[0][0] - (500 + a)) <= 8 and abs(pos[1][0] - (500 + b)) <= 8, pos
    assert pos[0][2]['kind'] == 'abrupt' and pos[1][2]['kind'] == 'abrupt'
    ph = inversion_phase(pos[0][2]['mono_left'], pos[0][2]['mono_right'], pos[1][2]['mono_left'], pos[1][2]['mono_right'], 200)
    assert ph['consistent'] == 1, ph
    m = mirror_arms(seq[:pos[0][0]], seq[pos[0][1]:], 200)
    assert m['verdict'] in ('not mirrored', 'weak'), m['verdict']
    # 2. palindrome (inverted duplication): arm + 30-bp spacer + reverse complement of the arm
    arm = array(20, start_phase=37); pal = flankL + arm + 'ACGTTGCA' * 4 + rc(arm)
    W = strand_windows(pal, {'rep': rep}); S = strand_segments(W)['rep']
    assert [s['strand'] for s in S] == ['+', '-']
    j = junction(pal[3500:5500], rep, '+', rep, '-', 600, 1400)
    assert abs(3500 + j['left_end'] - 4500) <= 8 and abs(j['width'] - 32) <= 16 and j['same_monomer_position'] == 1, j
    m = mirror_arms(pal[:3500 + j['left_end']], pal[3500 + j['right_start']:], 200)
    assert m['verdict'] == 'mirrored' and m['diag'] > 99, m
    # 3. no switch: one strand only; an unrelated family is its own frame
    W = strand_windows(flankL + array(30), {'rep': rep}); S = strand_segments(W)
    assert len(S['rep']) == 1 and S['rep'][0]['strand'] == '+'
    assert recurrence_groups([230, 240, 7000, 250, 90000]) == [1, 1, 0, 1, 0]
    r = detector_row('strand_switch', 'X', 'L1', 'chr1', 10, 20, 'direct_junction', evidence=dict(width=3))
    assert list(r)[:11] == DETECTOR_COLUMNS and r['evidence'] == 'width=3'
    print('p8_utils self-test: OK (inversion in place found at both breakpoints within 8 bp, phase consistent, arms not mirrored; palindrome: junction within 8 bp, same monomer position, arms mirrored)')
