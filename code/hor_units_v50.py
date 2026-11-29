#!/usr/bin/env python3
"""hor_units_v50.py (SatChain v5.0, 2026-11-29; decision HOR11, cross-reference ST1): WHOLE HOR-unit sequences compared in the observed
and in the reverse-complement orientation, rotation-aware. A third reading beside the sequence reading (hor_detect_v50.py) and the
orientation reading (hor_strand_v50.py): their tables are only READ here; nothing of them is changed, and no call is vetoed.

Why: the orientation reading sees strand labels of single copies (step 03, against a class consensus). Whether a block of copies IS
the reverse complement of its neighbours as a sequence, and how alike complete units are, was not measured. An orientation change
is an OBSERVATION; an inversion, a misjoined or misoriented contig and a strand-assignment artifact are not told apart by strand
labels, and not by this script either: every row carries mechanism = unresolved.

UNITS (genomic sequence as assembled, never re-oriented; the reverse complement is only made for the comparison):
  seq_hor                  a run with a sequence call (hor_calls_<G>.tsv: hor_order n, call span, chain_used): unit u = tiles u*n ..
                           (u+1)*n - 1 of the call chain, from the start of its first tile to the start of the next unit (the last
                           unit ends at the end of its last tile), so untiled bp inside a unit belong to it.
  array_orientation_unit   the units of a periodic array segment (hor_strand_array_units_<G>.tsv: flip point to flip point).
  Up to U_MAX_UNITS units per parent are compared (evenly spread, first and last included); units above U_MAX_UNIT_BP or holding an
  assembly gap are listed and not compared.
PAIR COMPARISON (every pair of the compared units of one parent; edlib): the shorter unit is aligned inside the doubled longer one
  (circular = any rotation), once as it is and once reverse-complemented:
    identity_forward / identity_reverse = 1 - edit distance / length of the shorter unit
    rotation_bp        start of the better alignment in the longer unit (phase offset; recorded, never used as orientation)
    identity_in_phase  global alignment of the two units without rotation, in the better orientation (1 - edit distance / longer)
    matches, mismatches, insertions, deletions, aligned_bp   of the better circular alignment; coverage_shorter (1: infix alignment),
    coverage_longer    aligned span / length of the longer unit
    relation           same_orientation (forward - reverse >= U_MARGIN and forward >= U_MIN_ID) | reverse_complement (the mirror) |
                       ambiguous_both_strands (both >= U_MIN_ID: palindromic or low-complexity unit) | unsupported (both below)
BLOCKS (hor_strand_<G>.tsv, every two_domains run): the span left and the span right of the flip point (at most U_BLOCK_BP next to
  the point), the shorter inside the longer with one period (copy or HOR unit) of room, both orientations. Class of the orientation change:
    a reversed_block_sequence_supported           the right span is the reverse complement of the left span as a sequence
    b compatible_with_orientation_assignment_artifact   the strand labels flip, the sequences do not (same orientation)
    c gap_or_contig_boundary_associated           an assembly gap or contig join within the pad of the flip point: continuity is not
                                                  observed (takes precedence over a, b, d)
    d ambiguous_or_unsupported                    both orientations alike (palindromic / low complexity) or no homology
  Class a is NOT an inversion call: an inverted block and a misoriented piece of the assembly give the same sequence relation
  (assembly_error_possible = yes always; independent_evidence = not_evaluated: long-read or read-pair support is outside this step).
STATUS (evidence_status.py; the tested statement is 'a reverse-complement relation between units / blocks is supported by sequence'):
  SUPPORTED / SUPPORTED_PROVISIONAL a reverse-complement relation is seen (method VALIDATED or not); NOT_DETECTED_WITH_VALIDATED_POWER
  none seen and the planted reversed blocks of the same unit-length class are recovered; UNRESOLVED ambiguous, unsupported, gap
  associated or no power; NOT_TESTED nothing to compare. Nothing here is promoted to the catalogue.
CONTROLS (same functions; fixed seeds; checkpointed): POS-units-forward, POS-units-rotated (units cut in another phase: the rotation
  must be found and must not change the relation), POS-block-reversed (second half of the array reverse-complemented = inversion OR
  misoriented piece: the same sequence), NEG-false-strand-flip (labels flip, sequence does not), NEG-palindromic-unit,
  NEG-unrelated-block, NEG-gap-at-flip (reversed block behind an assembly gap: must be class c, not a). Cells = unit-length class x
  divergence between units. Per-cell rule (evidence_status.validate_cells).

usage: hor_units_v50.py controls --dest <dir> [--reps 10] [--fresh]
       hor_units_v50.py run --genome <G> --fasta <genome fa> --catalogue <59 catalogue> --copies <03 copies> [...] --calls <hor_calls_<G>.tsv>
                [--strand <hor_strand_<G>.tsv>] [--array-units <hor_strand_array_units_<G>.tsv>] [--gaps <bed>] --dest <dir> [--controls <dir>] [--fresh]
outputs <dest>/: hor_units_controls.tsv hor_units_power.tsv hor_units_controls_summary.tsv hor_units_method.json   (controls)
                 hor_units_<G>.tsv (one row per unit) hor_unit_pairs_<G>.tsv (one row per compared pair) hor_unit_blocks_<G>.tsv (one row
                 per two_domains run) hor_units_summary_<G>.tsv (one row per parent run / segment)
"""
import argparse, collections, json, os, re, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import evidence_status as ES
import hor_detect_v50 as H
import hor_strand_v50 as HS
import checkpoint as CK
import edlib
from gaps import Gaps

METHOD = 'hor_unit_compare_v50'
# ---- ONE block of settings; PROPOSAL = not fixed by decision HOR11 (receipt: open decisions)
U_MARGIN = 0.03          # PROPOSAL: identity difference between the two orientations needed to name one (3 points, as CLASS_ORIENT_MARGIN of the orientation reading)
U_MIN_ID = 0.60          # PROPOSAL: identity needed on the named orientation (two unrelated sequences reach about 0.5 in a circular infix alignment)
U_MAX_UNITS = 16         # PROPOSAL: units compared per parent (all pairs among them)
U_MAX_UNIT_BP = 40000    # PROPOSAL: longer units are listed, not compared
U_BLOCK_BP = 20000       # PROPOSAL: bp of each span read next to a flip point
U_BLOCK_MIN_QUERY = 300  # PROPOSAL: shortest span compared after the cut that leaves one period of room
U_GAP_PAD_MIN = 500      # PROPOSAL: a gap within max(this, one catalogue unit) of the flip point makes the change gap-associated
U_ROT_TOL = 0.02         # controls: planted rotation found within this share of the unit
U_PAIR_SHARE = 0.9       # controls: share of the pairs of an array that must carry the planted relation
U_CLASSES = {'short': (300, 2400), 'long': (10000, 18000)}   # unit bp of the controls (the reported candidate units are 12 and 17.5 kb)
U_DIV = (0.01, 0.05, 0.15)                                   # divergence between the units of an array
U_TYPES_POS = ('POS-units-forward', 'POS-units-rotated', 'POS-block-reversed')
U_TYPES_NEG = ('NEG-false-strand-flip', 'NEG-palindromic-unit', 'NEG-unrelated-block', 'NEG-gap-at-flip')
U_CONTROL_UNITS = {'short': 8, 'long': 4}   # units per control array (half before, half after the planted flip point); fewer long units: an alignment of two 15-kb units takes about a second
RELATIONS = ('same_orientation', 'reverse_complement', 'ambiguous_both_strands', 'unsupported')
BLOCK_CLASSES = ('reversed_block_sequence_supported', 'compatible_with_orientation_assignment_artifact', 'gap_or_contig_boundary_associated', 'ambiguous_or_unsupported')
ALIGNER = 'edlib ' + getattr(edlib, '__version__', '') + ' (HW infix in the doubled longer unit; NW for the in-phase identity)'
rc = HS.rc
_CIG = re.compile(r'(\d+)([=XID])')


def relation(f, v):
    if f - v >= U_MARGIN and f >= U_MIN_ID: return 'same_orientation'
    if v - f >= U_MARGIN and v >= U_MIN_ID: return 'reverse_complement'
    return 'ambiguous_both_strands' if min(f, v) >= U_MIN_ID else 'unsupported'


def compare(a, b, circular=True, path=True):
    """two sequences in their observed orientation -> dict (docstring: PAIR COMPARISON). circular=False: the shorter inside the longer
    as it is (blocks of a tandem array: every phase is present in the longer span)"""
    q, t = (a, b) if len(a) <= len(b) else (b, a); tt = t + t if circular else t; L = max(len(q), 1)
    rf = edlib.align(q, tt, mode='HW', task='locations'); rr = edlib.align(rc(q), tt, mode='HW', task='locations')
    f = 1 - rf['editDistance'] / L; v = 1 - rr['editDistance'] / L; fwd = f >= v; best = rf if fwd else rr; loc = best['locations'][0] if best.get('locations') else (0, 0)
    out = dict(identity_forward=round(f, 4), identity_reverse=round(v, 4), relation=relation(f, v), better='forward' if fwd else 'reverse_complement', shorter_is='a' if len(a) <= len(b) else 'b',
               rotation_bp=int((loc[0] or 0) % max(len(t), 1)), coverage_shorter=1.0, coverage_longer=round(min(1.0, ((loc[1] or 0) - (loc[0] or 0) + 1) / max(len(t), 1)), 4))
    if path and out['relation'] != 'unsupported':            # the alignment columns only where one orientation (or both) is supported; an unsupported pair has no alignment worth counting
        qb = q if fwd else rc(q); c = collections.Counter()
        for n_, op in _CIG.findall(edlib.align(qb, tt, mode='HW', task='path').get('cigar') or ''): c[op] += int(n_)
        ed = edlib.align(qb, t, mode='NW', task='distance', k=int((1 - U_MIN_ID) * max(len(t), 1)))['editDistance']       # bounded: an in-phase identity under U_MIN_ID is written as below the limit, not computed
        out.update(matches=c['='], mismatches=c['X'], insertions=c['I'], deletions=c['D'], aligned_bp=c['='] + c['X'] + c['I'] + c['D'],
                   identity_in_phase=round(1 - ed / max(len(t), 1), 4) if ed >= 0 else '', in_phase_note='' if ed >= 0 else f'below {U_MIN_ID} without rotation')
    return out


def _med(v):
    v = [x for x in v if x != '']; return round(float(np.median(v)), 4) if v else ''


def pick_units(n):
    """indices of the units compared: all when n <= U_MAX_UNITS, else evenly spread with the first and the last"""
    return list(range(n)) if n <= U_MAX_UNITS else sorted({int(round(x)) for x in np.linspace(0, n - 1, U_MAX_UNITS)})


def compare_units(units):
    """units: list of dicts with seq (and unit_index). Returns (pair rows, summary dict). The orientation of every unit against the first
    compared unit is a derived column; the pair rows are the evidence"""
    idx = [i for i in pick_units(len(units)) if units[i].get('seq')]; P = []
    for x in range(len(idx)):
        for y in range(x + 1, len(idx)):
            a, b = units[idx[x]], units[idx[y]]; r = compare(a['seq'], b['seq']); r.update(unit_a=a['unit_index'], unit_b=b['unit_index']); P.append(r)
    S = dict(units_total=len(units), units_compared=len(idx), pairs=len(P))
    if not P: return P, S
    cnt = collections.Counter(r['relation'] for r in P); first = idx[0]
    rel1 = {first: '+'}; rel1.update({(r['unit_b']): {'same_orientation': '+', 'reverse_complement': '-'}.get(r['relation'], '?') for r in P if r['unit_a'] == units[first]['unit_index']})
    pat = ''.join(rel1.get(units[i]['unit_index'], rel1.get(i, '?')) for i in idx); known = [c for c in pat if c in '+-']
    S.update(pairs_same_orientation=cnt['same_orientation'], pairs_reverse_complement=cnt['reverse_complement'], pairs_ambiguous=cnt['ambiguous_both_strands'], pairs_unsupported=cnt['unsupported'],
             identity_same_median=round(float(np.median([r['identity_forward'] for r in P if r['relation'] == 'same_orientation'])), 4) if cnt['same_orientation'] else '',
             identity_reverse_median=round(float(np.median([r['identity_reverse'] for r in P if r['relation'] == 'reverse_complement'])), 4) if cnt['reverse_complement'] else '',
             identity_in_phase_median=_med([r.get('identity_in_phase', '') for r in P]), pairs_in_phase_below_limit=sum(1 for r in P if r.get('in_phase_note')), rotation_bp_median=int(np.median([r['rotation_bp'] for r in P])),
             orientation_vs_first_unit=pat, orientation_changes=sum(1 for i in range(1, len(known)) if known[i] != known[i - 1]))
    return P, S


def block_class(left, right, gap_dist, pad, unit_bp=0):
    """class of one orientation change from the two spans next to the flip point (docstring: BLOCKS). Returns dict.
    unit_bp = the period of the array (copy or HOR unit): the shorter span is cut to leave one period of room inside the longer one,
    so that every phase can be reached in BOTH orientations (two spans of equal length have no room: the phase of the two spans
    then decides, and a palindromic unit looked reversed)."""
    if left and right and unit_bp:
        q, t = (left, right) if len(left) <= len(right) else (right, left); room = len(t) - int(unit_bp)
        if len(q) > room >= U_BLOCK_MIN_QUERY:               # the cut span may be shorter than one unit: it is still compared inside the longer span in both orientations
            if q is left: left = left[-room:]                    # keep the part next to the flip point
            else: right = right[:room]
    r = compare(left, right, circular=False, path=False) if (left and right) else dict(identity_forward='', identity_reverse='', relation='unsupported')
    if gap_dist != '' and gap_dist <= pad: cls = BLOCK_CLASSES[2]
    elif r['relation'] == 'reverse_complement': cls = BLOCK_CLASSES[0]
    elif r['relation'] == 'same_orientation': cls = BLOCK_CLASSES[1]
    else: cls = BLOCK_CLASSES[3]
    return dict(block_class=cls, block_relation=r['relation'], identity_forward=r['identity_forward'], identity_reverse=r['identity_reverse'], left_bp=len(left or ''), right_bp=len(right or ''),
                mechanism='unresolved', assembly_error_possible='yes', independent_evidence='not_evaluated')


# ====================================================================================================== controls
def u_specs(reps, classes=tuple(U_CLASSES)):
    S = []
    def add(**k): k['control_id'] = '|'.join(str(k.get(x, '')) for x in ('type', 'unit_class', 'div', 'rep')); S.append(k)
    for uc in classes:
        for t in U_TYPES_POS + U_TYPES_NEG:
            for d in U_DIV:
                for rep in range(reps): add(type=t, unit_class=uc, div=d, rep=rep)
    return S


def run_u_control(spec):
    spec = dict(spec); g = np.random.default_rng(H.seed_of('U|' + spec['control_id'])); t = spec['type']; lo, hi = U_CLASSES[spec['unit_class']]; d = spec['div']; n = U_CONTROL_UNITS[spec['unit_class']]; h = n // 2
    L = int(g.integers(lo, hi + 1)); base = g.integers(0, 4, L).astype(np.uint8)
    if t == 'NEG-palindromic-unit': x = base[:L // 2]; base = np.concatenate([x, (3 - x)[::-1]]).astype(np.uint8)
    mk = lambda b: [H._str(H._mut(g, b, d / 2)) for _ in range(h)]
    A = mk(base); B = mk(g.integers(0, 4, L).astype(np.uint8) if t == 'NEG-unrelated-block' else base); rot = 0
    if t in ('POS-block-reversed', 'NEG-gap-at-flip'): B = [rc(u) for u in B][::-1]                       # the second half as one reverse-complemented block
    if t == 'POS-units-rotated':                                                                           # the second half cut in another phase
        rot = int(g.integers(L // 10, L - L // 10)); whole = ''.join(B); B = [whole[rot + i * L: rot + (i + 1) * L] for i in range(h - 1)] + [whole[rot + (h - 1) * L:] + whole[:rot]]
    units = [dict(unit_index=i + 1, seq=s) for i, s in enumerate(A + B)]; P, S = compare_units(units)
    cross = [r for r in P if (r['unit_a'] <= h) != (r['unit_b'] <= h)]; within = [r for r in P if (r['unit_a'] <= h) == (r['unit_b'] <= h)]
    sh = lambda rows, rel: (sum(r['relation'] == rel for r in rows) / len(rows)) if rows else 0.0
    left, right = ''.join(A)[-U_BLOCK_BP:], ''.join(B)[:U_BLOCK_BP]; gd = 0 if t == 'NEG-gap-at-flip' else 10 ** 9
    Bc = block_class(left, right, gd, max(U_GAP_PAD_MIN, L), L); rots = [min(r['rotation_bp'], L - r['rotation_bp']) for r in cross] if t != 'POS-units-rotated' else [r['rotation_bp'] for r in cross]
    want = rot % L
    rot_ok = all(min(abs(x - want), abs(x - (L - want)), abs(L - abs(x - want))) <= max(5, U_ROT_TOL * L) for x in [r['rotation_bp'] for r in cross]) if t == 'POS-units-rotated' else ''
    spec.update(unit_bp=L, rotation_planted=rot, pairs=len(P), cross_pairs=len(cross), cross_same=round(sh(cross, 'same_orientation'), 3), cross_reverse=round(sh(cross, 'reverse_complement'), 3),
                cross_ambiguous=round(sh(cross, 'ambiguous_both_strands'), 3), cross_unsupported=round(sh(cross, 'unsupported'), 3), within_same=round(sh(within, 'same_orientation'), 3),
                identity_forward_median=round(float(np.median([r['identity_forward'] for r in cross])), 4), identity_reverse_median=round(float(np.median([r['identity_reverse'] for r in cross])), 4),
                identity_in_phase_median=_med([r.get('identity_in_phase', '') for r in cross]), rotation_found_median=int(np.median([r['rotation_bp'] for r in cross])), rotation_ok=rot_ok,
                block_class=Bc['block_class'], block_identity_forward=Bc['identity_forward'], block_identity_reverse=Bc['identity_reverse'], orientation_vs_first_unit=S.get('orientation_vs_first_unit', ''))
    a_cls = Bc['block_class'] == BLOCK_CLASSES[0]
    spec['called_reversed'] = 'yes' if (a_cls or (t != 'NEG-gap-at-flip' and sh(cross, 'reverse_complement') > 1 - U_PAIR_SHARE)) else 'no'     # behind a gap the pair relation is still an observation; the class must not be a
    if t == 'POS-units-forward': spec['recovered'] = 'yes' if sh(P, 'same_orientation') >= U_PAIR_SHARE and Bc['block_class'] == BLOCK_CLASSES[1] else 'no'
    elif t == 'POS-units-rotated': spec['recovered'] = 'yes' if sh(P, 'same_orientation') >= U_PAIR_SHARE and rot_ok else 'no'
    elif t == 'POS-block-reversed': spec['recovered'] = 'yes' if sh(cross, 'reverse_complement') >= U_PAIR_SHARE and sh(within, 'same_orientation') >= U_PAIR_SHARE and a_cls else 'no'
    else: spec['recovered'] = ''
    spec['class_expected'] = {'NEG-false-strand-flip': BLOCK_CLASSES[1], 'NEG-palindromic-unit': BLOCK_CLASSES[3], 'NEG-unrelated-block': BLOCK_CLASSES[3], 'NEG-gap-at-flip': BLOCK_CLASSES[2]}.get(t, '')
    spec['class_as_expected'] = ('yes' if Bc['block_class'] == spec['class_expected'] else 'no') if spec['class_expected'] else ''
    return spec


U_CONTROL_COLS = ['control_id', 'type', 'unit_class', 'div', 'rep', 'unit_bp', 'rotation_planted', 'pairs', 'cross_pairs', 'cross_same', 'cross_reverse', 'cross_ambiguous', 'cross_unsupported', 'within_same',
                  'identity_forward_median', 'identity_reverse_median', 'identity_in_phase_median', 'rotation_found_median', 'rotation_ok', 'block_class', 'block_identity_forward', 'block_identity_reverse',
                  'orientation_vs_first_unit', 'called_reversed', 'recovered', 'class_expected', 'class_as_expected']


def u_power(C):
    """power per cell (type x unit class x divergence), false 'reversed' calls per NEG- type and on the forward POS- types; validation per unit class"""
    S = lambda r, k: str(r.get(k, '')); cells = collections.defaultdict(list)
    for r in C:
        if S(r, 'type') in U_TYPES_POS: cells[(S(r, 'unit_class'), S(r, 'type'), float(r['div']))].append(r)
    P = [dict(unit_class=uc, type=t, div=d, n=len(rs), recovered=sum(S(r, 'recovered') == 'yes' for r in rs), power=round(sum(S(r, 'recovered') == 'yes' for r in rs) / len(rs), 3), reference_cell='yes')
         for (uc, t, d), rs in sorted(cells.items())]
    SUM = []; val = {}
    for uc in sorted({S(r, 'unit_class') for r in C}):
        ref = [p for p in P if p['unit_class'] == uc]; rows = [r for r in C if S(r, 'unit_class') == uc]
        neg = [(S(r, 'type'), S(r, 'called_reversed') == 'yes', 1) for r in rows if S(r, 'type') in U_TYPES_NEG + ('POS-units-forward', 'POS-units-rotated')]
        V = ES.validate_cells([(f"{p['type']} div={p['div']}", p['recovered'], p['n']) for p in ref], neg); val[uc] = V['validation']
        pn = sum(p['n'] for p in ref); pr = sum(p['recovered'] for p in ref)
        SUM.append(dict(unit_class=uc, set='POS- cells (planted relation of the units recovered)', n=pn, called_or_recovered=pr, rate=round(pr / pn, 4) if pn else '', limit=f'>= {ES.MIN_POWER} in every cell', method_validation=val[uc], per_cell=V['text']))
        for t in U_TYPES_POS + U_TYPES_NEG:
            rs = [r for r in rows if S(r, 'type') == t]
            if not rs: continue
            k = sum(S(r, 'called_reversed') == 'yes' for r in rs)
            SUM.append(dict(unit_class=uc, set=t + ': called reversed', n=len(rs), called_or_recovered=k, rate=round(k / len(rs), 4), limit='' if t == 'POS-block-reversed' else f'<= {ES.MAX_FALSE}', method_validation='',
                            classes=';'.join(f'{a}:{b}' for a, b in sorted(collections.Counter(S(r, 'block_class') for r in rs).items())),
                            class_as_expected=sum(S(r, 'class_as_expected') == 'yes' for r in rs) if t in U_TYPES_NEG else ''))
    meth = dict(method=METHOD, method_validation=val, min_power=ES.MIN_POWER, max_false=ES.MAX_FALSE, n_controls=len(C), aligner=ALIGNER,
                constants={k: v for k, v in globals().items() if k.startswith('U_') and isinstance(v, (int, float, tuple, dict, str))})
    return P, SUM, meth


def write_u_controls(dest, out):
    P, SUM, meth = u_power(out)
    H.write(os.path.join(dest, 'hor_units_controls.tsv'), out, U_CONTROL_COLS); H.write(os.path.join(dest, 'hor_units_power.tsv'), P, ['unit_class', 'type', 'div', 'n', 'recovered', 'power', 'reference_cell'])
    H.write(os.path.join(dest, 'hor_units_controls_summary.tsv'), SUM, ['unit_class', 'set', 'n', 'called_or_recovered', 'rate', 'limit', 'method_validation', 'per_cell', 'classes', 'class_as_expected'])
    json.dump(meth, open(os.path.join(dest, 'hor_units_method.json'), 'w'), indent=1, sort_keys=True); return SUM, meth


def cmd_controls(a):
    os.makedirs(a.dest, exist_ok=True); t0 = time.time(); specs = u_specs(a.reps); ids = [s['control_id'] for s in specs]; assert len(set(ids)) == len(ids)
    cp = H.open_checkpoint(a.dest, 'hor_units_controls', dict(reps=a.reps, grid=len(specs), code=H.code_fingerprint(('hor_units_v50.py', 'hor_strand_v50.py', 'hor_detect_v50.py', 'evidence_status.py')), constants=H.constants_fingerprint(globals())), fresh=a.fresh)
    todo = [s for s in specs if not cp.done(s['control_id'])]; print(f'unit-comparison controls: {len(specs)} arrays ({len(specs) - len(todo)} already saved)', flush=True)
    for k, s in enumerate(todo):
        cp.save(s['control_id'], H.native(run_u_control(s)))
        if k % 50 == 0: print(f'  {k} / {len(todo)}  {time.time() - t0:.0f} s', flush=True)
    SUM, meth = write_u_controls(a.dest, [cp.get(i) for i in ids]); cp.finish()
    for s in SUM: print(' ', s['unit_class'], s['set'], s['n'], s['called_or_recovered'], s['rate'], s['method_validation'], s.get('classes', ''))
    print(f'unit-comparison controls done in {time.time() - t0:.0f} s; method_validation {meth["method_validation"]}')


# ====================================================================================================== real units
def unit_class(bp):
    """the control class whose length range is nearest to a unit (the controls hold two classes; a unit between them takes the nearer one)"""
    best = min(U_CLASSES.items(), key=lambda kv: 0 if kv[1][0] <= bp <= kv[1][1] else min(abs(bp - kv[1][0]), abs(bp - kv[1][1])))
    lo, hi = best[1]; return best[0], ('inside' if lo <= bp <= hi else 'outside')


def seq_hor_units(call, tiles):
    """units of one sequence call from the tiles of its run (HS.tiles_of): list of dicts (unit_index, start0, end, tiles, strands, untiled_bp)"""
    n = int(call['hor_order']); a0, b0 = int(call['call_start0']), int(call['call_end']); use_all = call.get('chain_used') == 'all_tiles'
    ch = [(k, x) for k, x in tiles if a0 <= k[0] and k[1] <= b0 and (use_all or x[5])]; U = []
    for u in range(len(ch) // n):
        part = ch[u * n:(u + 1) * n]; s = part[0][0][0]; e = ch[(u + 1) * n][0][0] if (u + 1) * n < len(ch) else part[-1][0][1]
        U.append(dict(unit_index=u + 1, start0=s, end=e, tiles=len(part), tile_strands_step03=''.join(('+' if x[0] > 0 else '-') if x[1] == 0 else '?' for _, x in part),
                      tiles_complete=sum(1 for _, x in part if x[6]), untiled_bp=max(0, (e - s) - sum(min(k[1], e) - k[0] for k, _ in part)), tile_starts=';'.join(str(k[0]) for k, _ in part[:24])))
    return U


UNIT_COLS = ['parent_id', 'hor_unit_id', 'genome', 'chrom', 'source', 'unit_index', 'start0', 'end', 'unit_bp', 'unit_N_bp', 'gap_in_unit', 'dist_assembly_gap_bp', 'hor_order', 'tiles', 'tiles_complete',
             'tile_strands_step03', 'untiled_bp', 'composition', 'compared', 'not_compared_reason', 'tile_starts']
PAIR_COLS = ['parent_id', 'genome', 'chrom', 'source', 'unit_a', 'unit_b', 'a_start0', 'a_end', 'b_start0', 'b_end', 'a_bp', 'b_bp', 'shorter_is', 'identity_forward', 'identity_reverse', 'better', 'relation',
             'rotation_bp', 'identity_in_phase', 'in_phase_note', 'aligned_bp', 'matches', 'mismatches', 'insertions', 'deletions', 'coverage_shorter', 'coverage_longer', 'a_tile_strands_step03', 'b_tile_strands_step03', 'aligner']
BLOCK_COLS = ['run_id', 'genome', 'chrom', 'flip_left_end', 'flip_right_start', 'domain_left', 'domain_right', 'left_bp', 'right_bp', 'identity_forward', 'identity_reverse', 'block_relation', 'block_class',
              'dist_assembly_gap_bp', 'gap_pad_bp', 'observed', 'evidence_status', 'status_reason', 'method', 'method_validation', 'unit_class', 'mechanism', 'assembly_error_possible', 'independent_evidence']
SUMMARY_COLS = ['parent_id', 'genome', 'chrom', 'source', 'start0', 'end', 'hor_order', 'unit_bp_median', 'unit_class', 'unit_class_range', 'units_total', 'units_compared', 'pairs', 'pairs_same_orientation',
                'pairs_reverse_complement', 'pairs_ambiguous', 'pairs_unsupported', 'identity_same_median', 'identity_reverse_median', 'identity_in_phase_median', 'pairs_in_phase_below_limit', 'rotation_bp_median', 'orientation_vs_first_unit',
                'orientation_changes', 'observed', 'evidence_status', 'status_reason', 'method', 'method_validation', 'cell_power', 'mechanism', 'assembly_error_possible', 'independent_evidence']


def _parent(key, source, G, chrom, units, order, fa, GP, gidx, val, power):
    """units of one parent -> (unit rows, pair rows, summary row)"""
    for u in units:
        u['unit_bp'] = u['end'] - u['start0']; u['unit_N_bp'] = GP.n_bp(chrom, u['start0'], u['end']) if GP is not None else ''
        u['gap_in_unit'] = ('yes' if GP.between(chrom, u['start0'], u['end']) else 'no') if GP is not None else 'table_not_given'
        u['dist_assembly_gap_bp'] = HS.nearest(gidx, chrom, u['start0'], u['end'])[0] if gidx is not None else 'table_not_given'
        why = 'holds an assembly gap or a contig join' if u['gap_in_unit'] == 'yes' else f"longer than {U_MAX_UNIT_BP} bp" if u['unit_bp'] > U_MAX_UNIT_BP else 'empty' if u['unit_bp'] <= 0 else ''
        u['seq'] = '' if why else (fa.get(chrom, u['start0'], u['end']) or '').upper()
        if not why and not u['seq']: why = 'sequence not read'
        u.update(parent_id=key, hor_unit_id=f"{key}|{source}|u{u['unit_index']}", genome=G, chrom=chrom, source=source, hor_order=order, not_compared_reason=why)
    ok = [u for u in units if not u['not_compared_reason']]; sel = {ok[i]['unit_index'] for i in pick_units(len(ok))} if ok else set()
    for u in units:
        u['compared'] = 'yes' if u['unit_index'] in sel else 'no'
        if u['compared'] == 'no' and not u['not_compared_reason']: u['not_compared_reason'] = f'not among the {U_MAX_UNITS} units sampled for this parent'
    P, S = compare_units(ok); byi = {u['unit_index']: u for u in units}
    for r in P:
        a, b = byi[r['unit_a']], byi[r['unit_b']]
        r.update(parent_id=key, genome=G, chrom=chrom, source=source, a_start0=a['start0'], a_end=a['end'], b_start0=b['start0'], b_end=b['end'], a_bp=a['unit_bp'], b_bp=b['unit_bp'],
                 a_tile_strands_step03=a.get('tile_strands_step03', ''), b_tile_strands_step03=b.get('tile_strands_step03', ''), aligner=ALIGNER)
    med = int(np.median([u['unit_bp'] for u in units])) if units else 0; uc, rng = unit_class(med) if med else ('', '')
    v = val.get(uc, 'PROVISIONAL') if rng == 'inside' else 'PROVISIONAL'; cp = power.get(uc) if rng == 'inside' else None
    S.update(parent_id=key, genome=G, chrom=chrom, source=source, start0=min(u['start0'] for u in units) if units else '', end=max(u['end'] for u in units) if units else '', hor_order=order, unit_bp_median=med,
             unit_class=uc, unit_class_range=rng, method=METHOD, mechanism='unresolved', assembly_error_possible='yes', independent_evidence='not_evaluated')
    tested = S['pairs'] > 0; rev = S.get('pairs_reverse_complement', 0); clear = tested and not S.get('pairs_ambiguous') and not S.get('pairs_unsupported')
    if not tested: st = ES.status(False, False, ''); why = 'not tested: fewer than two units could be compared (' + (ok and 'one unit' or (units[0]['not_compared_reason'] if units else 'no unit')) + ')'
    elif rev: st = ES.status(True, True, v); why = (f"{rev} of {S['pairs']} unit pairs are reverse complements of each other (median identity {S['identity_reverse_median']}); orientation of the compared units against the first: "
                                                    f"{S['orientation_vs_first_unit']}. A sequence relation, not an inversion call: an inverted block and a misoriented piece of the assembly give the same relation.")
    elif clear: st = ES.status(True, False, v, cp); why = (f"all {S['pairs']} unit pairs are in the same orientation (median identity {S['identity_same_median']}, in phase {S['identity_in_phase_median']})" +
                                                           ('' if st == 'NOT_DETECTED_WITH_VALIDATED_POWER' else '; no statement about absence of reversed units (method not validated for this unit length, or power unknown)'))
    else: st = 'UNRESOLVED'; why = f"{S.get('pairs_ambiguous', 0)} ambiguous and {S.get('pairs_unsupported', 0)} unsupported of {S['pairs']} unit pairs: palindromic or low-complexity units, or units without homology"
    if v != 'VALIDATED': why += f' Method {v} for unit class {uc or "-"} ({rng or "no unit"}).'
    S.update(observed='yes' if rev else 'no', evidence_status=st, status_reason=why, method_validation=v if tested else '', cell_power='' if cp is None else round(cp, 3))
    for u in units: u.pop('seq', None)
    return units, P, S


def cmd_run(a):
    G = a.genome; os.makedirs(a.dest, exist_ok=True); t0 = time.time(); cd = a.controls or a.dest; mp = os.path.join(cd, 'hor_units_method.json'); pp = os.path.join(cd, 'hor_units_power.tsv')
    if os.path.exists(mp) and os.path.exists(pp):
        VAL = json.load(open(mp))['method_validation']; pw = collections.defaultdict(list)
        for r in H.rd(pp):
            if r['type'] == 'POS-block-reversed': pw[r['unit_class']].append(float(r['power']))
        POWER = {k: min(v) for k, v in pw.items()}
    else: VAL, POWER = {}, {}; print('WARNING: no unit-comparison controls next to this run (hor_units_method.json): every relation is at most SUPPORTED_PROVISIONAL', flush=True)
    cat = {r['run_id']: r for r in H.rd(a.catalogue)}; calls = [r for r in H.rd(a.calls) if r.get('hor_order')] if a.calls and os.path.exists(a.calls) else []
    fa = H.M62.Fasta(a.fasta); GP = Gaps(a.gaps) if (a.gaps and os.path.exists(a.gaps)) else None; gidx = HS.bed_index(a.gaps)
    T, _ = HS.load_tiles([cat[r['run_id']] for r in calls if r['run_id'] in cat], a.copies) if calls else ({}, {})
    work = []                                                   # (key, source, chrom, units, order)
    for c in calls:
        if c['run_id'] not in cat: continue
        U = seq_hor_units(c, HS.tiles_of(T, c['run_id']))
        if U: work.append((c['run_id'], 'seq_hor', c['chrom'], U, int(c['hor_order'])))
    if a.array_units and os.path.exists(a.array_units):
        by = collections.defaultdict(list)
        for r in H.rd(a.array_units): by[(r['array_segment'], r['chrom'])].append(dict(unit_index=int(r['unit_index']), start0=int(r['unit_start']), end=int(r['unit_end']), composition=r.get('composition', '')))
        for (sg, ch), U in sorted(by.items()): work.append((sg, 'array_orientation_unit', ch, sorted(U, key=lambda u: u['unit_index']), ''))
    fp = dict(genome=G, fasta=CK.stat_of(a.fasta), calls=CK.md5_of(a.calls) if calls else '', array_units=CK.md5_of(a.array_units) if (a.array_units and os.path.exists(a.array_units)) else '',
              gaps=CK.md5_of(a.gaps) if GP is not None else '', copies={p: CK.stat_of(p) for p in a.copies}, code=H.code_fingerprint(('hor_units_v50.py', 'hor_strand_v50.py', 'hor_detect_v50.py', 'evidence_status.py')), controls=json.dumps(VAL, sort_keys=True))
    fp['constants'] = H.constants_fingerprint(globals()); ckp = H.open_checkpoint(a.dest, f'hor_units_{G}', fp, fresh=a.fresh); keys = [f'{w[1]}|{w[0]}' for w in work]
    print(f'{G}: parents with units {len(work)} (sequence calls {sum(w[1] == "seq_hor" for w in work)}, array orientation units {sum(w[1] != "seq_hor" for w in work)}); {sum(ckp.done(k) for k in keys)} already saved', flush=True)
    for k, (key, source, chrom, U, order) in zip(keys, work):                                # unit of the checkpoint = one parent
        if not ckp.done(k): ckp.save(k, H.native(list(_parent(key, source, G, chrom, U, order, fa, GP, gidx, VAL, POWER))))
    UN, PR, SM = [], [], []
    for k in keys: u, p, s_ = ckp.get(k); UN += u; PR += p; SM.append(s_)
    # blocks: every two_domains run of the orientation reading
    BL = []; UNIT_OF = {}
    for c in calls:
        try: UNIT_OF[c['run_id']] = int(float(c.get('unit_bp_genomic_median') or 0))
        except ValueError: pass
    if a.strand and os.path.exists(a.strand):
        for r in H.rd(a.strand):
            if r.get('strand_pattern_class') != 'two_domains' or not r.get('domain_left'): continue
            ch = r['chrom']; le, rs = int(r['breakpoint_left_end']), int(r['breakpoint_right_start']); ls = int(r['domain_left'].split(':')[1].split('-')[0]); re_ = int(r['domain_right'].split(':')[1].split('-')[1])
            left = (fa.get(ch, max(ls, le - U_BLOCK_BP), le) or '').upper(); right = (fa.get(ch, rs, min(re_, rs + U_BLOCK_BP)) or '').upper()
            gd = HS.nearest(gidx, ch, le, rs)[0] if gidx is not None else ''; pad = max(U_GAP_PAD_MIN, int(float(r.get('unit_bp_catalogue') or 0)))
            ub = max(int(float(r.get('unit_bp_catalogue') or 0)), UNIT_OF.get(r['run_id'], 0)); b = block_class(left, right, gd, pad, ub); mb = min(len(left), len(right)); uc, rng = ('short' if mb < U_CLASSES['long'][0] else 'long'), ('inside' if mb >= U_CLASSES['short'][0] else 'outside')   # the block spans of the controls run from one short unit to U_BLOCK_BP
            v = VAL.get(uc, 'PROVISIONAL') if rng == 'inside' else 'PROVISIONAL'; cp = POWER.get(uc) if rng == 'inside' else None
            cls = b['block_class']
            if cls == BLOCK_CLASSES[0]: st = ES.status(True, True, v); why = f"the span right of the flip point is the reverse complement of the span left of it (identity {b['identity_reverse']} against {b['identity_forward']} as it is): a reversed block supported by sequence; inversion or misoriented assembly piece not told apart"
            elif cls == BLOCK_CLASSES[1]: st = ES.status(True, False, v, cp); why = f"the strand labels flip, but the two spans are in the same orientation as sequences (identity {b['identity_forward']} against {b['identity_reverse']} reverse-complemented): compatible with a strand-assignment artifact"
            elif cls == BLOCK_CLASSES[2]: st = 'UNRESOLVED'; why = f'an assembly gap or contig join lies {gd} bp from the flip point (pad {pad} bp): continuity is not observed, the orientation change is not interpreted'
            else: st = 'UNRESOLVED'; why = f"the two spans do not name one orientation (identity {b['identity_forward']} as it is, {b['identity_reverse']} reverse-complemented): palindromic or low-complexity copies, or no homology"
            if v != 'VALIDATED': why += f' Method {v} for unit class {uc} ({rng}).'
            b.update(run_id=r['run_id'], genome=G, chrom=ch, flip_left_end=le, flip_right_start=rs, domain_left=r['domain_left'], domain_right=r['domain_right'], dist_assembly_gap_bp=gd if gidx is not None else 'table_not_given', gap_pad_bp=pad,
                     observed='yes', evidence_status=st, status_reason=why, method=METHOD, method_validation=v, unit_class=uc)
            BL.append(b)
    H.write(os.path.join(a.dest, f'hor_units_{G}.tsv'), UN, UNIT_COLS); H.write(os.path.join(a.dest, f'hor_unit_pairs_{G}.tsv'), PR, PAIR_COLS)
    H.write(os.path.join(a.dest, f'hor_unit_blocks_{G}.tsv'), BL, BLOCK_COLS); H.write(os.path.join(a.dest, f'hor_units_summary_{G}.tsv'), SM, SUMMARY_COLS); ckp.finish()
    print(f'{G}: units {len(UN)}, pairs {len(PR)}, parents {len(SM)} {dict(collections.Counter(s_["evidence_status"] for s_ in SM))}; orientation changes (two_domains runs) {len(BL)} '
          f'{dict(collections.Counter(b["block_class"] for b in BL))} | {time.time() - t0:.0f} s', flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('controls'); c.add_argument('--dest', required=True); c.add_argument('--reps', type=int, default=10); CK.add_args(c)
    r = sub.add_parser('run'); r.add_argument('--genome', required=True); r.add_argument('--fasta', required=True); r.add_argument('--catalogue', required=True); r.add_argument('--copies', nargs='+', required=True)
    r.add_argument('--calls', default=''); r.add_argument('--strand', default=''); r.add_argument('--array-units', default=''); r.add_argument('--gaps', default=''); r.add_argument('--dest', required=True)
    r.add_argument('--controls', default=''); CK.add_args(r)
    a = ap.parse_args(); (cmd_controls if a.cmd == 'controls' else cmd_run)(a)


if __name__ == '__main__':
    main()
