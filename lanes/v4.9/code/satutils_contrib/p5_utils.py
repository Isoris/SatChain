"""p5_utils.py (2026-11-17, contributor: pattern 5 'run-end copies'). Reusable functions for monomers next to a boundary.
Functions only; no project paths. Uses satutils.seq.rc when the package is importable.
  frame_free_align      tile vs reference without any frame: edits per tile base, states, reference position of every base
  xdrop_prefix          length of the best-scoring prefix of an edit profile
  nonhomologous_tails   5' / 3' parts of a tile that do not match the reference (flank inside a tile)
  is_homologous         is a tile a copy of the reference at all
  best_orientation      tile put on the strand of the reference
  window_edge           does a tile touch a step-03 tiling window edge
  segments              tiles -> series of touching tiles of one family, one run, one orientation
  rank_from_ends        rank of every tile from the upstream / downstream end of its segment (satellite orientation)
  classify_run_end      boundary type of one segment end
  flank_cluster_sizes   how many other ends carry the same sequence just outside the boundary (recurrent spacer test)
  detector_row          one row of a detector table (shared first columns)
"""
import re
import numpy as np, edlib
try:
    from satutils.seq import rc
except Exception:                                    # stand-alone use
    _C = str.maketrans('ACGTN', 'TGCAN')
    def rc(s):
        """reverse complement"""
        return s.translate(_C)[::-1]
_CIG = re.compile(r'(\d+)([=XID])')
DETECTOR_COLUMNS = ['detector', 'genome', 'locus', 'chrom', 'start0', 'end', 'item', 'count', 'frequency', 'confidence', 'evidence']
BOUNDARY_TYPES = ['strand_switch', 'window_edge', 'small_gap', 'catalogue_run_cut', 'assembly_gap', 'family_change', 'spacer_recurrent', 'spacer_repeated_twice', 'spacer_unique', 'array_edge']

def frame_free_align(q, ref):
    """Align a tile on the reference monomer without any frame: the tile is the query and must align end to end, the target is the
    reference repeated (len(q) // len(ref) + 3 times), edlib 'HW'. A tile that is partial, longer than one unit or cut at another
    phase is therefore not penalised; only bases that differ inside the tile count.
    Input: q (tile, already on the strand of ref, see best_orientation), ref. No thresholds.
    Output: (edits, states, refpos)
      edits   int16 array, one value per tile base: 0 = match, 1 = substitution or inserted base; reference bases missing from the
              tile are added to the tile base that follows them
      states  list of (tile index, reference position 0-based, state); state = the tile base for a substitution, 'i' for an inserted
              stretch, '-' for a missing reference base
      refpos  int32 array, reference position (0-based, modulo the unit) of every tile base; refpos[0] is the phase of the cut"""
    L = len(ref); a = edlib.align(q, ref * (len(q) // L + 3), mode='HW', task='path'); j = a['locations'][0][0]; i = 0; n = len(q)
    qd = np.zeros(n, np.int16); qr = np.zeros(n, np.int32); st = []
    for num, op in _CIG.findall(a['cigar']):
        num = int(num)
        if op == '=': qr[i:i + num] = np.arange(j, j + num); i += num; j += num
        elif op == 'X':
            for _ in range(num): qd[i] += 1; qr[i] = j; st.append((i, j % L, q[i])); i += 1; j += 1
        elif op == 'I': qd[i:i + num] += 1; qr[i:i + num] = j; st.append((i, j % L, 'i')); i += num
        else:
            ii = min(i, n - 1); qd[ii] += num
            for k in range(num): st.append((ii, (j + k) % L, '-'))
            j += num
    return qd, st, qr % L

def xdrop_prefix(edits, match=1, penalty=2):
    """Length of the best-scoring prefix of an edit profile (score + match per matching base, - penalty per edit; last maximum).
    Sequence up to ~ match / (match + penalty) = 33 % divergence keeps a rising score, unrelated sequence (~ 50 % edits) falls.
    Input: edits (array from frame_free_align). Output: int (0 .. len(edits))."""
    sc = np.where(np.asarray(edits) == 0, match, -penalty * np.asarray(edits, np.int32)); c = np.cumsum(sc); n = len(c)
    return n - int(np.argmax(c[::-1])) if n and c.max() > 0 else 0

def nonhomologous_tails(edits, min_tail=8):
    """5' and 3' parts of a tile that do not match the reference (typically flanking sequence that the tiling put inside the tile).
    A tail = what is left after the best-scoring prefix read from the other end (xdrop_prefix); tails shorter than min_tail (8 bp)
    are set to 0; when the two tails overlap the tile is split in the middle (nothing homologous).
    Output: (tail5, tail3) in bp."""
    n = len(edits); t3 = n - xdrop_prefix(edits); t5 = n - xdrop_prefix(edits[::-1])
    t3 = t3 if t3 >= min_tail else 0; t5 = t5 if t5 >= min_tail else 0
    if t5 + t3 >= n: t5 = n // 2; t3 = n - t5
    return t5, t3

def is_homologous(edits, tail5, tail3, ref_len, max_div=0.30, min_core=30, min_core_share=0.25):
    """Is the tile a copy of the reference at all? Core = tile without its tails; True when the core is >= min(min_core bp,
    min_core_share x unit) long and has <= max_div (30 %) edits per base."""
    n = len(edits); core = n - tail5 - tail3
    if core < min(min_core, min_core_share * ref_len) or core <= 0: return False
    return float(np.asarray(edits)[tail5:n - tail3].sum()) / core <= max_div

def best_orientation(q, ref):
    """(tile on the strand of the reference, True when it was kept as given), by frame-free edit distance of both strands."""
    T = ref * (len(q) // len(ref) + 3); q2 = rc(q)
    d1 = edlib.align(q, T, mode='HW', task='distance')['editDistance']; d2 = edlib.align(q2, T, mode='HW', task='distance')['editDistance']
    return (q, True) if d1 <= d2 else (q2, False)

def window_edge(start_in_array, end_in_array, window=5000, overlap=500):
    """Does the tile start or end on a step-03 tiling window edge? Step 03 decomposes long arrays in windows; tiles are cut at
    array-relative coordinates overlap + k x window (500 + k x 5,000 in SatChain v4.8). Output: bool."""
    return start_in_array % window == overlap or end_in_array % window == overlap

def segments(tiles):
    """Tiles of one family in genome order -> list of segments (lists of tiles). A segment continues while consecutive tiles touch
    (end == next start), lie in the same run and have the same orientation. Each tile is a dict with keys s, e, run, ori."""
    out = []; cur = []
    for t in tiles:
        if cur and not (cur[-1]['run'] is t['run'] and cur[-1]['e'] == t['s'] and cur[-1]['ori'] == t['ori']): out.append(cur); cur = []
        cur.append(t)
    if cur: out.append(cur)
    return out

def rank_from_ends(n, orientation='+'):
    """Rank of every tile of a segment of n tiles, listed in GENOME order, from the two ends in the satellite's own orientation.
    Output: list of (position in satellite orientation 1-based, rank_up, rank_down, rank_end = min of both, nearer end 'up'/'down';
    ties go to 'up'). On the '-' orientation the genomic last tile is the upstream one."""
    out = []
    for g in range(n):
        p = g if orientation == '+' else n - 1 - g; ru = p + 1; rd = n - p
        out.append((p + 1, ru, rd, min(ru, rd), 'up' if ru <= rd else 'down'))
    return out

def classify_run_end(unit_bp, neighbour=None, resumes=False, has_assembly_gap=False, other_family_tandem=False):
    """Boundary type of one segment end. Inputs:
      unit_bp              length of the reference monomer
      neighbour            None, or dict for the adjacent tile beyond the end WHEN it is a homologous tile of the same family:
                           gap (bp to it), same_orientation, same_run, window_edge (either tile on a tiling window edge)
      resumes              a segment of the same family starts again within the allowed distance (100 kb in p5_extract)
      has_assembly_gap     an assembly gap lies in the interruption (or within 1 kb beyond the end when nothing resumes)
      other_family_tandem  the touching tile beyond (gap <= 5 bp) belongs to a segment of >= 3 tiles of another family
    Order of the rules (first that applies):
      strand_switch      same-family tile within max(5 bp, 0.1 unit), other orientation
      window_edge        same-family tile, same run and orientation, 0 < gap < 2 units, a tile on a step-03 window edge
      small_gap          same, no window edge
      catalogue_run_cut  same-family tile touches, same orientation (only the catalogue run changes)
      assembly_gap, family_change, spacer (same family resumes; make it recurrent / repeated twice / unique with
      flank_cluster_sizes and spacer_label), array_edge (nothing resumes: towards non-satellite sequence)."""
    nb = neighbour
    if nb is not None:
        if nb['gap'] <= max(5, 0.1 * unit_bp) and not nb['same_orientation']: return 'strand_switch'
        if nb['same_orientation'] and nb['same_run'] and 0 < nb['gap'] < 2 * unit_bp: return 'window_edge' if nb.get('window_edge') else 'small_gap'
        if nb['same_orientation'] and nb['gap'] == 0: return 'catalogue_run_cut'
    if has_assembly_gap: return 'assembly_gap'
    if other_family_tandem: return 'family_change'
    return 'spacer' if resumes else 'array_edge'

def flank_cluster_sizes(flanks, core=(30, 70), max_edit=8, max_probes=150):
    """Recurrent-spacer test from sequence. flanks: list of strings read inside -> outside, 20 bp inside the boundary + 80 bp outside
    (all ends of one family and one side of one array). For each flank, its core (positions 30-70 = 10-50 bp outside) is searched in
    every other flank (edlib HW, <= max_edit = 8 edits = 20 %). Output: list of cluster sizes (1 = this junction is seen once).
    With more than max_probes flanks a regular subsample is used and the count scaled."""
    ok = [i for i, f in enumerate(flanks) if len(f) >= core[1] + 20]; out = [1] * len(flanks)
    if len(ok) < 2: return out
    step = max(1, len(ok) // max_probes); probe = ok[::step]
    for i in ok:
        c = flanks[i][core[0]:core[1]]
        out[i] = 1 + step * sum(1 for j in probe if j != i and edlib.align(c, flanks[j], mode='HW', task='distance', k=max_edit)['editDistance'] >= 0)
    return out

def spacer_label(cluster_size):
    """'spacer_recurrent' (junction sequence seen >= 3 times), 'spacer_repeated_twice' (2), 'spacer_unique' (1)"""
    return 'spacer_recurrent' if cluster_size >= 3 else 'spacer_repeated_twice' if cluster_size == 2 else 'spacer_unique'

def detector_row(detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, evidence, *own):
    """One row (list) of a detector table: the shared columns (DETECTOR_COLUMNS) then the detector's own. evidence: dict or string."""
    ev = ';'.join(f'{k}={v}' for k, v in evidence.items()) if isinstance(evidence, dict) else evidence
    return [detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, ev] + list(own)

if __name__ == '__main__':
    import random
    rnd = random.Random(1); ref = ''.join(rnd.choice('ACGT') for _ in range(200)); junk = ''.join(rnd.choice('ACGT') for _ in range(60))
    q = ref[50:] + ref[:50]; e, st, rp = frame_free_align(q, ref); assert e.sum() == 0 and rp[0] == 50                 # shifted frame costs nothing
    q = ref[120:] + ref[:20]; e, st, rp = frame_free_align(q, ref); assert e.sum() == 0 and len(q) == 100             # partial tile costs nothing
    q = ref[:100] + 'T' + ref[101:] if ref[100] != 'T' else ref[:100] + 'A' + ref[101:]; e, st, rp = frame_free_align(q, ref); assert e.sum() == 1 and st[0][1] == 100
    q = ref + junk; e, st, rp = frame_free_align(q, ref); t5, t3 = nonhomologous_tails(e); assert t5 == 0 and 50 <= t3 <= 62, (t5, t3)
    assert is_homologous(e, t5, t3, 200); e2, _, _ = frame_free_align(junk + junk[::-1], ref); assert not is_homologous(e2, *nonhomologous_tails(e2), 200)
    assert best_orientation(rc(ref), ref) == (ref, False)
    assert window_edge(0, 5500) and not window_edge(100, 700)
    assert rank_from_ends(3, '+') == [(1, 1, 3, 1, 'up'), (2, 2, 2, 2, 'up'), (3, 3, 1, 1, 'down')] and rank_from_ends(3, '-')[0] == (3, 3, 1, 1, 'down')
    assert classify_run_end(200, dict(gap=0, same_orientation=False, same_run=True)) == 'strand_switch'
    assert classify_run_end(200, dict(gap=118, same_orientation=True, same_run=True, window_edge=True)) == 'window_edge'
    assert classify_run_end(200, None, resumes=True) == 'spacer' and classify_run_end(200, None) == 'array_edge'
    assert classify_run_end(200, None, resumes=True, has_assembly_gap=True) == 'assembly_gap' and classify_run_end(200, None, other_family_tandem=True) == 'family_change'
    fl = [ref[:100], ref[:100], ref[2:102], junk + junk[:40]]; assert flank_cluster_sizes(fl) == [3, 3, 3, 1] and spacer_label(3) == 'spacer_recurrent'
    r = [dict(s=0, e=10, run=1, ori='+'), dict(s=10, e=20, run=1, ori='+'), dict(s=25, e=35, run=1, ori='+')]; r[0]['run'] = r[1]['run'] = r[2]['run'] = ref
    assert [len(x) for x in segments(r)] == [2, 1]
    assert detector_row('d', 'G', 'l', 'c', 0, 1, 'x', 1, 0.5, 'clear', dict(a=1, b=2))[10] == 'a=1;b=2'
    print('p5_utils self-test: 14 checks passed')
