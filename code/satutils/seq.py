"""satutils.seq: sequences of tandem repeats. A monomer has no natural start (the repeat is a chain) and can be read on either
strand, so every comparison here is circular and tries both strands."""
import numpy as np, edlib
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan'); B = {c: i for i, c in enumerate('ACGT')}; BASES = 'ACGT'
def rc(s):
    """reverse complement"""
    return s.translate(COMP)[::-1]
def circular_identity(a, b, floor=0.0, band=0.7):
    """identity (%) of two units: 100 x (1 - edits / length of the longer), the longer one aligned as a whole inside the doubled
    shorter one, both strands. Returns -1.0 when the length ratio is below `band` or the identity is below `floor`."""
    q, t = (a, b) if len(a) >= len(b) else (b, a); n = len(q)
    if len(t) < band * n: return -1.0
    k = int(n * (1 - floor / 100)); best = -1
    for tt in (t + t, rc(t) + rc(t)):
        r = edlib.align(q, tt, mode='HW', k=k)['editDistance']
        if r >= 0 and (best < 0 or r < best): best = r; k = r
    return 100 * (1 - best / n) if best >= 0 else -1.0
def _row_from_cigar(cig, query_is_ref, ref_len, other, start=0):
    """cigar of edlib (I = base of the query only, D = base of the target only) -> row of base codes on the reference positions"""
    row = np.full(ref_len, 4, np.int8); i = start; j = 0; num = ''; ops = []
    for ch in cig:
        if ch.isdigit(): num += ch
        else: ops.append([ch, int(num)]); num = ''
    # 2026-11-17: an insertion and a deletion of the same length with <= 3 matched bases between them cost the same as that many
    # substitutions, and the aligner may pick the indel pair (found by the test: two neighbouring substitutions came out as a base
    # without partner). Such a window is read ungapped, as substitutions.
    k = 0
    while k + 2 < len(ops):
        a, m, b = ops[k], ops[k + 1], ops[k + 2]
        if {a[0], b[0]} == {'I', 'D'} and a[1] == b[1] and m[0] in '=X' and m[1] <= 3: ops[k:k + 3] = [['X', a[1] + m[1]]]
        else: k += 1
    k = 0
    while k + 1 < len(ops):
        a, b = ops[k], ops[k + 1]
        if {a[0], b[0]} == {'I', 'D'} and a[1] == b[1]: ops[k:k + 2] = [['X', a[1]]]
        else: k += 1
    for ch, n in ops:
        if ch in '=X':
            for _ in range(n): row[j] = B.get(other[i], 4); i += 1; j += 1
        elif (ch == 'I') == query_is_ref: j += n          # reference base with nothing in the copy
        else: i += n                                      # extra base in the copy (dropped here)
    return row
def project(ref, s):
    """line a copy up on the reference monomer: the copy is put on the strand and rotation that match `ref`, aligned end to end, and
    returned as one base code per reference position (0-3 = A, C, G, T; 4 = no base). Bases the copy has in addition are dropped."""
    best = None
    for q in (s, rc(s)):
        a = edlib.align(ref[:min(len(ref), len(q))], q + q, mode='HW', task='locations')
        if a['editDistance'] >= 0 and (best is None or a['editDistance'] < best[0]): best = (a['editDistance'], q, a['locations'][0][0] % len(q))
    _, q, k = best; q = q[k:] + q[:k]
    return _row_from_cigar(edlib.align(q, ref, mode='NW', task='path')['cigar'], False, len(ref), q)
def project_anchored(ref, s, nxt=None, prv=None, max_edit=0.3):
    """as project, but the unit is cut by the reference from real neighbouring sequence instead of joining the copy to itself:
    `nxt` = the unit after the copy, `prv` = the unit before it (both in the copy's stored orientation). Returns (row, unit sequence,
    start of the unit inside the copy, 1) or (project(ref, s), s, -1, 0) when there is no neighbour or the match is poor."""
    Lr = len(ref); best = None
    for tgt in ((s + nxt[:Lr]) if nxt else None, (rc(s) + rc(prv[-Lr:])) if prv else None):
        if not tgt: continue
        a = edlib.align(ref, tgt, mode='HW', task='path')
        if a['editDistance'] < 0 or a['locations'][0][0] >= len(s): continue
        if best is None or a['editDistance'] < best[0]: best = (a['editDistance'], tgt, a['locations'][0][0], a['locations'][0][1], a['cigar'])
    if best is None or best[0] > max_edit * Lr: return project(ref, s), s, -1, 0
    _, tgt, st, en, cig = best
    return _row_from_cigar(cig, True, Lr, tgt, st), tgt[st:en + 1], st, 1
def rotate_onto(ref, s):
    """s on the strand and rotation that best match ref (so positions of s read in the frame of ref, up to indels)"""
    best = None
    for t in (s, rc(s)):
        a = edlib.align(ref[:min(len(ref), len(t))], t + t, mode='HW', task='locations')
        if a['editDistance'] >= 0 and (best is None or a['editDistance'] < best[0]): best = (a['editDistance'], t, a['locations'][0][0] % len(t))
    return best[1][best[2]:] + best[1][:best[2]]
def self_period(s, max_n=8, min_identity=80.0):
    """is the unit n x a shorter period? Returns (n, period, mean identity between the n parts) for the largest n whose parts are all
    >= min_identity alike (gapped), else (1, len(s), 100.0). A unit of n ~identical parts is a plain multiple; diverged parts
    (e.g. 84-93 %) are a higher-order unit."""
    out = (1, len(s), 100.0)
    for n in range(2, max_n + 1):
        p = len(s) // n
        if p < 15: break
        parts = [s[i * p:(i + 1) * p] for i in range(n)]
        ids = [100 * (1 - edlib.align(parts[i], parts[j], mode='NW')['editDistance'] / p) for i in range(n) for j in range(i + 1, n)]
        if min(ids) >= min_identity: out = (n, p, float(np.mean(ids)))
    return out
