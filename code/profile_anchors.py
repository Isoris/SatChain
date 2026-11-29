#!/usr/bin/env python3
"""profile_anchors.py (SatChain v5.0; NEW 2026-11-30, lane WIRING; decision PR3, recheck S7: "anchors: consumer coded, NO PRODUCER"):
the table of independent phase anchors that sat_profiles.py reads with --anchors (read_anchors: set, monomer_id, anchor_type,
copy_pos0, unit_col0, side, source, confidence), made from the E way: the exact (motif)n tracts nested in step-03 monomer copies
(fork/<G>/e_tract_parent_copies.tsv, lane F1).

THE RULE (a PROPOSED contract, settings [profile_anchors]; nothing here is an approved threshold)
  An anchor is a JUNCTION: the two ends of an exact motif tract that lies INSIDE a copy of a short unit (unit_bp range of the settings,
  decision PR3: 10-49 bp), paired with the ends of the SAME tract in the family representative. Both sides are located by an exact
  scan, never by aligning the copy to the unit, so the anchor is independent of the rotation the profile step finds:
    unit side   the family representative (family_representatives.fa) is scanned as a circle for exact tracts of the motif on either
                strand. Exactly ONE tract is needed. None, several, or a unit that IS the motif: no anchor (the junction is not unique).
    copy side   the stored copy sequence (03_monomer_copies.tsv) is scanned; the tract must lie where the link table puts it (offsets on
                the genome strand; the stored sequence may be reverse-complemented: column reverse_complemented, else both readings are
                tried and exactly one must fit), within position_tolerance_bp.
    strand      the relative strand of copy and unit comes from the strand of the motif on each side. A motif equal to its own
                reverse complement up to rotation ((AT)n, (CG)n, ...) cannot give it: no anchor.
    pairing     same strand: copy tract start <-> unit tract start (side left), copy tract last base <-> unit tract last base (side
                right). Opposite strand: copy start <-> unit last base, copy last base <-> unit start.
    junction    two more conditions, both measured as needed on the planted cells (without them a shifted or a moved tract gave a
                certain but wrong phase): the tract has the SAME length in the copy and in the unit (max_tract_length_difference_bp;
                a tract that slipped is a shiftable junction), and the flank_bp bases beside the tract equal those beside the unit's
                tract on BOTH sides (ungapped, <= flank_max_mismatch per side; at least min_flank_bp of the copy on each side, so a
                tract at the copy border is not used).
  A tract that crosses the copy border (an arbitrary monomer cut), an N gap, or an assembly join is never used (PR3 item 3).
  unit_col0 refers to the FAMILY representative (columns unit_level, unit_id): it is valid for the family-level profile only.
WHAT IT CANNOT DO (by construction): in a unit that is exactly periodic the tract recurs at every period, so it is not unique and no
  anchor is written; tract junctions confirm or contradict a phase and choose among tied rotations of imperfect copies.
OUTPUTS of `build` (<out>, and beside it <out stem>_rejected.tsv, <out stem>_summary.tsv)
  anchors   set, monomer_id, anchor_type (junction), copy_pos0, unit_col0, side, source, confidence, genome, array_id, monomer_class,
            unit_level, unit_id, feature_id, motif, relative_strand, tract_bp_copy, tract_bp_unit, copy_bp, unit_bp, method_version
  rejected  one row per link that gave no anchor, with the reason (nothing is dropped silently)
  summary   links read, in scope, anchors, copies with an anchor, links per reason; ZERO anchors is a row here, never an empty silence
`controls`: planted units 10-49 bp (decision PR3 item 8, the "Targeted 8" measurement): per condition x unit length the anchors
  written, anchor precision, correct phase and false certainty, through sat_profiles.orient_all + anchored_phase (the consumer's own
  code); per-cell validation (evidence_status.validate_cells). Synthetic: it validates the rule on planted cases, not on real arrays.
STOPS (exit 2, nothing written) when the link table, a copy table or the definitions are absent, or a needed column is missing.
  A unit length is VALIDATED only when every POS- cell of that length holds >= CTRL_MIN_POS_N planted copies with the whole tract and its
  flanks; `build --validation` writes the verdict of its unit-length stratum on every anchor (column method_validation).
usage: profile_anchors.py build --genome G --links <e_tract_parent_copies.tsv> --copies-files <existing> <new> --defs <dir> --out <tsv> [--validation <tsv>]
       profile_anchors.py controls --dest <dir> [--reps 30] [--copies 12]"""
import argparse, collections, csv, hashlib, os, random, sys, time, tomllib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
csv.field_size_limit(1 << 30)
TAB = '\t'; VERSION = 'profile_anchors.v1_2026-11-30'
COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
DEFAULTS = dict(unit_bp=[10, 49], min_tract_bp=6, min_tract_periods=3, position_tolerance_bp=2, max_tract_length_difference_bp=0, flank_bp=6, min_flank_bp=3, flank_max_mismatch=1)        # PROPOSALS, settings [profile_anchors]
ACOLS = ['set', 'monomer_id', 'anchor_type', 'copy_pos0', 'unit_col0', 'side', 'source', 'confidence', 'genome', 'array_id', 'monomer_class', 'unit_level', 'unit_id', 'feature_id', 'motif', 'relative_strand',
         'tract_bp_copy', 'tract_bp_unit', 'copy_bp', 'unit_bp', 'method_version', 'method_validation']
RCOLS = ['genome', 'set', 'monomer_id', 'array_id', 'monomer_class', 'feature_id', 'motif', 'copy_unit_bp', 'reason', 'detail']


def die(msg): print('!! profile_anchors: ' + msg, file=sys.stderr); sys.exit(2)


def rc(s): return s.translate(COMP)[::-1]


def params():
    """settings.toml [profile_anchors] over DEFAULTS; an unknown key stops the run"""
    P = dict(DEFAULTS); p = os.environ.get('SATCHAIN_SETTINGS') or os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'config', 'settings.toml')
    if os.path.isfile(p):
        with open(p, 'rb') as fh: S = tomllib.load(fh).get('profile_anchors', {})
        bad = [k for k in S if k not in P]
        if bad: die(f'settings [profile_anchors]: unknown key(s) {bad}')
        P.update(S)
    return P


def rotations(m): return {m[i:] + m[:i] for i in range(len(m))}


def strand_symmetric(m): return rc(m) in rotations(m)


def min_len(m, P): return max(int(P['min_tract_bp']), int(P['min_tract_periods']) * len(m))


def tract_runs(seq, m, min_bp):
    """maximal exact tracts of (m)n in a linear sequence -> [(start0, end, strand)]; strand '+' = a rotation of m, '-' = of rc(m)"""
    p = len(m); n = len(seq); R = {x: '+' for x in rotations(m)}
    for x in rotations(rc(m)): R.setdefault(x, '-')
    out = []; i = 0
    while i + p <= n:
        sd = R.get(seq[i:i + p])
        if sd is None: i += 1; continue
        j = i + p
        while j < n and seq[j] == seq[j - p]: j += 1
        if j - i >= min_bp: out.append((i, j, sd))
        i = max(i + 1, j - p + 1)
    return out


def unit_tracts(rep, m, min_bp):
    """the same on the unit read as a circle -> ('whole', []) when the unit is the motif, else ('ok', [(start0, end0 in 0..L, strand, bp)])
    with start0 < L and the tract running start0 .. start0 + bp (mod L)"""
    L = len(rep); seen = {}
    for s, e, sd in tract_runs(rep + rep, m, min_bp):
        if e - s >= L: return 'whole', []
        if s < L: seen[(s, sd)] = e - s
        elif (s - L, sd) not in seen and not any(s0 <= s - L < s0 + b for (s0, _), b in seen.items()): seen[(s - L, sd)] = e - s
    # a tract that starts before the origin and wraps is seen twice in the doubled string (once cut at 0): keep the longest per end
    best = {}
    for (s, sd), b in seen.items():
        k = ((s + b) % L, sd)
        if k not in best or b > best[k][1]: best[k] = (s, b)
    return 'ok', sorted((s, (s + b) % L, sd, b) for (e, sd), (s, b) in best.items())


def anchors_of(copy_seq, rep, m, fs, fe, revcomp, P):
    """anchors of one tract of one copy -> ([(copy_pos0, unit_col0, side)], info dict) or ([], dict(reason=..., detail=...)).
    fs, fe = offsets of the tract in the copy on the GENOME strand (link table); revcomp = True / False / None (unknown)"""
    tol = int(P['position_tolerance_bp']); L = len(rep); n = len(copy_seq); mb = min_len(m, P)
    if strand_symmetric(m): return [], dict(reason='motif_strand_symmetric', detail=f'{m}: its reverse complement is a rotation of itself, the relative strand cannot be read')
    st, ut = unit_tracts(rep, m, mb)
    if st == 'whole': return [], dict(reason='unit_is_the_motif', detail=f'the representative ({L} bp) is one ({m})n tract: no unique junction')
    if not ut: return [], dict(reason='unit_has_no_tract_of_this_motif', detail=f'no exact ({m})n of >= {mb} bp in the representative')
    if len(ut) > 1: return [], dict(reason='unit_has_several_tracts', detail=f'{len(ut)} tracts of ({m})n in the representative: the junction is not unique')
    us, ue, usd, ub = ut[0]
    runs = tract_runs(copy_seq, m, mb)
    def fit(a, b): return [r for r in runs if abs(r[0] - a) <= tol and abs(r[1] - b) <= tol]
    A = fit(fs, fe); B = fit(n - fe, n - fs)
    hit = A if revcomp is False else B if revcomp is True else (A or B) if not (A and B and A != B) else None
    if hit is None: return [], dict(reason='stored_strand_ambiguous', detail='the tract fits the stored copy in both readings at two places')
    if not hit: return [], dict(reason='tract_not_found_in_stored_copy', detail=f'no exact ({m})n of >= {mb} bp within {tol} bp of offsets {fs}-{fe} (copy {n} bp)')
    if len(runs) > 1: return [], dict(reason='copy_has_several_tracts', detail=f'{len(runs)} tracts of ({m})n in the copy: the junction is not unique')
    cs, ce, csd = hit[0]; rel = '+' if csd == usd else '-'; last = (us + ub - 1) % L
    pairs = [(cs, us, 'left'), (ce - 1, last, 'right')] if rel == '+' else [(cs, last, 'left'), (ce - 1, us, 'right')]
    d = abs((ce - cs) - ub)
    if d > int(P['max_tract_length_difference_bp']):
        return [], dict(reason='tract_length_differs_from_unit', detail=f'{ce - cs} bp in the copy, {ub} bp in the representative: a shiftable junction is not a unique homologous position')
    # the junction itself: the bases beside the tract must be those beside the tract of the unit, on BOTH sides (ungapped, read at the junction; PR3 item 3)
    w = int(P['flank_bp']); wl = min(w, cs); wr = min(w, n - ce); mf = int(P['min_flank_bp'])
    if wl < mf or wr < mf: return [], dict(reason='tract_at_copy_edge', detail=f'{wl} / {wr} bp of the copy beside the tract (>= {mf} bp needed on both sides): the copy border is an arbitrary monomer cut')
    dbl = rep + rep + rep; ul = dbl[L + us - w:L + us]; ur = dbl[L + us + ub:L + us + ub + w]; cl = copy_seq[cs - wl:cs]; cr = copy_seq[ce:ce + wr]
    if rel == '+': mm = (sum(1 for x, y in zip(cl, ul[len(ul) - wl:]) if x != y), sum(1 for x, y in zip(cr, ur[:wr]) if x != y))
    else: mm = (sum(1 for x, y in zip(rc(cl), ur[:wl]) if x != y), sum(1 for x, y in zip(rc(cr), ul[len(ul) - wr:]) if x != y))
    if max(mm) > int(P['flank_max_mismatch']):
        return [], dict(reason='junction_flank_differs', detail=f'{mm[0]} / {mm[1]} mismatches in the {wl} / {wr} bp beside the tract (<= {P["flank_max_mismatch"]} allowed per side): the tract sits in another context than in the unit')
    return pairs, dict(relative_strand=rel, tract_bp_copy=ce - cs, tract_bp_unit=ub, confidence=f'both_ends_agree;flank_mismatches_{mm[0]}_{mm[1]}')


# ---------------------------------------------------------------------------------------------------------------- build
def need(path, what):
    if not path or not os.path.isfile(path): die(f'{path or "(no path)"} is absent ({what}). Nothing was written.')


def read_tsv(path):
    with open(path, encoding='utf-8', newline='') as fh: return list(csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB))


def read_fa(p):
    out = {}; name = None
    for l in open(p, encoding='utf-8'):
        l = l.rstrip('\r\n')
        if l.startswith('>'): name = l[1:].split()[0]; out[name] = []
        elif name: out[name].append(l.strip())
    return {k: ''.join(v).upper() for k, v in out.items()}


def write(path, cols, rows, comments=()):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path + '.tmp', 'w', encoding='utf-8', newline='\n') as fh:
        for c in comments: fh.write('# ' + c + '\n')
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join('' if r.get(c) is None else str(r.get(c)) for c in cols) + '\n')


def cmd_build(a):
    t0 = time.time(); P = params(); G = a.genome; lo, hi = (int(x) for x in P['unit_bp'])
    need(a.links, 'tract x copy link table of stage e_seeds'); need(os.path.join(a.defs, 'classes_families.tsv'), 'definitions'); need(os.path.join(a.defs, 'family_representatives.fa'), 'definitions')
    for p in a.copies_files: need(p, 'step-03 copy table')
    VAL = {}
    if a.validation:
        need(a.validation, 'validation table of the planted anchor controls, stage profile_anchors_controls')
        VAL = {r['scope']: r['method_validation'] for r in read_tsv(a.validation)}
    cells = sorted(int(k.split('=')[1]) for k in VAL if k.startswith('unit_bp='))
    def val_of(u):
        if not VAL: return 'NOT_AVAILABLE (no --validation table)'
        le = [c for c in cells if c <= u]
        return VAL[f'unit_bp={le[-1]}'] if le else 'PROVISIONAL (unit shorter than every planted cell)'
    fam ={(r['array_id'], r['monomer_class']): r['family'] for r in read_tsv(os.path.join(a.defs, 'classes_families.tsv')) if r.get('family') not in ('unsupported', '', None)}
    frep = read_fa(os.path.join(a.defs, 'family_representatives.fa'))
    cnt = collections.Counter(); want = collections.defaultdict(list); REJ = []
    def rej(r, reason, detail=''): cnt['reason:' + reason] += 1; REJ.append(dict(genome=G, set=r['set'], monomer_id=r['monomer_id'], array_id=r['array_id'], monomer_class=r['monomer_class'], feature_id=r['feature_id'], motif=r.get('_m', ''), copy_unit_bp=r.get('copy_unit_bp', ''), reason=reason, detail=detail))
    with open(a.links, encoding='utf-8', newline='') as fh:
        rdr = csv.DictReader((l for l in fh if not l.startswith('#')), delimiter=TAB)
        miss = [c for c in ('feature_id', 'set', 'array_id', 'monomer_id', 'monomer_class', 'copy_unit_bp', 'feature_inside_copy', 'feature_start_offset_in_copy', 'feature_end_offset_in_copy') if c not in (rdr.fieldnames or [])]
        if miss: die(f'{a.links}: columns missing {miss}. Nothing was written.')
        for r in rdr:
            cnt['links_read'] += 1
            try: u = float(r['copy_unit_bp'])
            except ValueError: u = -1
            if not (lo <= u <= hi): cnt['links_unit_outside_range'] += 1; continue
            cnt['links_in_unit_range'] += 1; r['_m'] = r['feature_id'].rsplit('_', 1)[-1].upper()
            if not r['_m'] or set(r['_m']) - set('ACGT'): rej(r, 'motif_not_readable_from_feature_id'); continue
            if r['feature_inside_copy'].strip().lower() not in ('yes', 'true', '1'): rej(r, 'tract_not_inside_copy', 'a tract over the copy border is an arbitrary monomer cut, never phase evidence'); continue
            if (r['array_id'], r['monomer_class']) not in fam: rej(r, 'class_without_family'); continue
            want[(r['set'], r['monomer_id'])].append(r)
    OUT = []; found = set(); cache = {}
    for st, p in zip(('existing', 'new'), a.copies_files):
        with open(p, encoding='utf-8', newline='') as fh:
            rd = csv.reader(fh, delimiter=TAB); h = next(rd); ix = {k: i for i, k in enumerate(h)}
            miss = [c for c in ('monomer_id', 'sequence') if c not in ix]
            if miss: die(f'{p}: columns missing {miss}. Nothing was written.')
            im, isq, irc = ix['monomer_id'], ix['sequence'], ix.get('reverse_complemented')
            for f in rd:
                k = (st, f[im])
                if k not in want: continue
                found.add(k); seq = f[isq].upper(); rv = None
                if irc is not None and irc < len(f): rv = True if f[irc].strip().lower() in ('1', 'true', 'yes', 'y') else False if f[irc].strip().lower() in ('0', 'false', 'no', 'n') else None
                for r in want[k]:
                    F = fam[(r['array_id'], r['monomer_class'])]; rep = frep.get(F, '')
                    if not rep: rej(r, 'family_without_representative', F); continue
                    pairs, info = anchors_of(seq, rep, r['_m'], int(r['feature_start_offset_in_copy']), int(r['feature_end_offset_in_copy']), rv, P)
                    if not pairs: rej(r, info['reason'], info['detail']); continue
                    cnt['links_with_anchor'] += 1
                    for cp, uc, side in pairs:
                        OUT.append(dict(set=st, monomer_id=f[im], anchor_type='junction', copy_pos0=cp, unit_col0=uc, side=side, source='e_tract_parent_copies.tsv:' + r['feature_id'], confidence=info['confidence'], genome=G, array_id=r['array_id'],
                                        monomer_class=r['monomer_class'], unit_level='family', unit_id=F, feature_id=r['feature_id'], motif=r['_m'], relative_strand=info['relative_strand'], tract_bp_copy=info['tract_bp_copy'], tract_bp_unit=info['tract_bp_unit'],
                                        copy_bp=len(seq), unit_bp=len(rep), method_version=VERSION, method_validation=val_of(len(rep))))
    for k, rs in want.items():
        if k not in found:
            for r in rs: rej(r, 'copy_not_in_copy_tables', 'the link names a copy that the two copy tables of this run do not hold')
    for k_, v_ in collections.Counter(r['method_validation'] for r in OUT).items(): cnt['anchors_method_validation:' + k_] = v_
    cnt['anchors'] = len(OUT); cnt['copies_with_anchor'] = len({(r['set'], r['monomer_id']) for r in OUT})
    stem = a.out[:-4] if a.out.endswith('.tsv') else a.out
    head = [f'{G}: phase anchors for sat_profiles.py --anchors ({VERSION}; decision PR3). PROPOSED rule, settings [profile_anchors] = {P}. unit_col0 = column of the FAMILY representative (valid at family level only).',
            'anchor = an end of an exact motif tract inside a copy, paired with the end of the one tract of that motif in the family representative; coordinates 0-based; copy_pos0 on the copy as stored in step 03']
    write(a.out, ACOLS, OUT, head); write(stem + '_rejected.tsv', RCOLS, REJ, [f'{G}: links of the unit range that gave no anchor, with the reason'])
    S = [dict(genome=G, item=k, n=v) for k, v in sorted(cnt.items())]
    if not OUT: S.append(dict(genome=G, item='NOTE', n=0, note='no anchor was written: every copy stays sequence_only / ambiguous in the profile step (reasons above); this is a stated result, not a skipped step'))
    write(stem + '_summary.tsv', ['genome', 'item', 'n', 'note'], S, [f'{G}: counts of the anchor build; seconds {time.time() - t0:.1f}'])
    for p in (stem + '_rejected.tsv', stem + '_summary.tsv', a.out): os.replace(p + '.tmp', p)
    print(f'[{G}] links {cnt["links_read"]}, in unit range {cnt["links_in_unit_range"]}, with an anchor {cnt["links_with_anchor"]}; anchors {len(OUT)} on {cnt["copies_with_anchor"]} copies; {time.time() - t0:.1f} s -> {a.out}', flush=True)


# ---------------------------------------------------------------------------------------------------------------- controls (PR3 item 8)
CONDITIONS = ['POS-unique_tract_exact_copies', 'POS-unique_tract_imperfect_copies', 'NEG-homogeneous_AT_unit', 'NEG-homogeneous_CA_unit', 'NEG-shiftable_junction', 'NEG-palindromic_unit', 'NEG-duplicated_tract', 'NEG-tract_moved_in_copy']
CTRL_LENGTHS = (10, 12, 16, 24, 36, 49)
CTRL_MIN_POS_N = 30          # PROPOSAL: planted copies holding the whole tract that a POS- cell needs before its unit length can be VALIDATED (the profile step's own minimum of copies)
CCOLS = ['control', 'unit_bp', 'units', 'copies', 'copies_plus', 'copies_minus', 'copies_tract_inside', 'anchors_written', 'copies_with_anchor', 'anchors_at_planted_phase', 'anchor_precision', 'copies_anchored', 'copies_anchored_at_planted_phase', 'correct_phase_share',
         'copies_falsely_certain', 'false_certainty_share', 'copies_conflict', 'copies_sequence_phase_correct', 'expected', 'cell_pass', 'no_anchor_reasons']


def _rand(rng, n, m, P):
    """random sequence of n bp without any tract of m (either strand)"""
    while True:
        s = ''.join(rng.choice('ACGT') for _ in range(n))
        if not tract_runs(s + s, m, min_len(m, P) - len(m)): return s


def planted(cond, L, rng, P):
    """the planted unit of a condition -> (unit, motif, tract). The tract is an exact (CA)n of 6 bp (units under 16 bp) or 8 bp, at a
    random place of a random unit that holds no other CA / TG tract; the two homogeneous conditions are the motif end to end."""
    m = 'AT' if cond == 'NEG-homogeneous_AT_unit' else 'CA'; t = 6 if L < 16 else 8; tract = (m * t)[:t]
    if cond.startswith('NEG-homogeneous'): return (m * L)[:L - L % 2], m, tract
    if cond == 'NEG-palindromic_unit':                           # unit = half + reverse complement of the half: (CA)n on one strand, (TG)n on the other
        h = max(L // 2, t + 1); x = _rand(rng, h - t, m, P); pos = rng.randrange(0, h - t + 1); half = x[:pos] + tract + x[pos:]; return half + rc(half), m, tract
    if cond == 'NEG-duplicated_tract':                           # the same tract twice in the unit
        x = _rand(rng, max(L - 2 * t, 4), m, P); c = len(x) // 2; return tract + x[:c] + tract + x[c:], m, tract
    x = _rand(rng, L - t, m, P); pos = rng.randrange(0, L - t + 1)
    return x[:pos] + tract + x[pos:], m, tract


def make_copy(cond, unit, m, tract, rng, P):
    """one copy: a rotation of the unit on a random strand, changed as the condition says -> (stored sequence, planted rotation k, strand)"""
    L = len(unit); r = rng.randrange(L); u = unit; i0 = unit.find(tract); t = len(tract)
    if cond == 'POS-unique_tract_imperfect_copies':             # 4 % substitutions (at least one), outside the tract and its two neighbours
        free = [i for i in range(L) if not (i0 - 1 <= i <= i0 + t)]
        for i in rng.sample(free, min(len(free), max(1, round(0.04 * L)))): u = u[:i] + rng.choice([b for b in 'ACGT' if b != u[i]]) + u[i + 1:]
    elif cond == 'NEG-shiftable_junction':                      # the tract runs two motif periods further into the flank (length kept): the junction moved, the unit did not
        n_ext = 2 * len(m) if L >= t + 2 * len(m) + 2 else len(m)      # one period only where two would leave under 2 bp of flank
        ext = ''.join(tract[(t + j) % len(m)] for j in range(n_ext)); v = unit[i0:] + unit[:i0]; v = tract + ext + v[t + n_ext:]; u = v[L - i0:] + v[:L - i0]
    elif cond == 'NEG-tract_moved_in_copy':                     # the tract cut out and put back elsewhere: another arrangement; the rest of the unit keeps its phase
        rest = unit[:i0] + unit[i0 + t:]; j = (i0 + max(3, len(rest) // 2)) % (len(rest) + 1); u = rest[:j] + tract + rest[j:]
    s = u[r:] + u[:r]; k = (L - r) % L; sd = rng.choice('+-')
    return (s if sd == '+' else rc(s)), k, sd


def cmd_controls(a):
    import evidence_status as ES, sat_profiles as SP
    t0 = time.time(); P = params(); rows = []; tol = SP.ANCHOR_TOL
    def near(x, y, n): return min((x - y) % n, (y - x) % n) <= tol
    for cond in CONDITIONS:
        for L in CTRL_LENGTHS:
            c = collections.Counter(); why = collections.Counter()
            for rep_i in range(a.reps):
                rng = random.Random(int(hashlib.md5(f'{cond}|{L}|{rep_i}'.encode()).hexdigest()[:12], 16)); unit, m, tract = planted(cond, L, rng, P); c['units'] += 1
                for _ in range(a.copies):
                    s, k, sd = make_copy(cond, unit, m, tract, rng, P); c['copies'] += 1; c['copies_plus' if sd == '+' else 'copies_minus'] += 1
                    runs = tract_runs(s, m, min_len(m, P)); anc = []; mf = int(P['min_flank_bp']); c['copies_tract_inside'] += any(e_ - b_ >= len(tract) and b_ >= mf and e_ <= len(s) - mf for b_, e_, _ in runs)
                    # the producer's own path. The link table would give the tract offsets on the genome strand; here the stored copy IS the
                    # genome strand and the offsets are those of the longest exact tract of the copy (what the E way lists)
                    r0 = max(runs, key=lambda x: x[1] - x[0]) if runs else (0, 0, '+'); pairs, info = anchors_of(s, unit, m, r0[0], r0[1], False, P)
                    if pairs: anc = [('junction', p_, c_, side) for p_, c_, side in pairs]
                    else: why[info['reason']] += 1
                    strand, q, k0, _, rots, _ = SP.orient_all(unit, s); ph = SP.anchored_phase(len(q), strand, rots, anc); n = len(q)
                    c['anchors_written'] += len(anc); c['copies_with_anchor'] += bool(anc)
                    for _, p_, c_, _ in anc: c['anchors_at_planted_phase'] += near(((p_ if strand == '+' else n - 1 - p_) - c_) % n, k, n)
                    anchored = ph['phase_source'] in ('junction_anchored', 'boundary_anchored')
                    c['copies_anchored'] += anchored; c['copies_conflict'] += ph['phase_source'] == 'unresolved_anchor_conflict'; c['copies_sequence_phase_correct'] += near(k0, k, n)
                    if anchored: c['copies_anchored_at_planted_phase' if near(ph['rotation'], k, n) else 'copies_falsely_certain'] += 1
            pos = cond.startswith('POS-'); N = c['copies']
            r = dict(control=cond, unit_bp=L, **{k_: c.get(k_, 0) for k_ in ('units', 'copies', 'copies_plus', 'copies_minus', 'copies_tract_inside', 'anchors_written', 'copies_with_anchor', 'anchors_at_planted_phase', 'copies_anchored', 'copies_anchored_at_planted_phase', 'copies_falsely_certain', 'copies_conflict', 'copies_sequence_phase_correct')})
            r['anchor_precision'] = round(c['anchors_at_planted_phase'] / c['anchors_written'], 4) if c['anchors_written'] else ''; E_ = c['copies_tract_inside']
            r['correct_phase_share'] = round(c['copies_anchored_at_planted_phase'] / E_, 4) if E_ else ''; r['false_certainty_share'] = round(c['copies_falsely_certain'] / N, 4)
            r['expected'] = f'anchored at the planted phase in >= {ES.MIN_POWER:.2f} of the copies that hold the whole tract' if pos else f'falsely certain in <= {ES.MAX_FALSE:.2f} of the copies'
            r['cell_pass'] = (r['correct_phase_share'] != '' and r['correct_phase_share'] >= ES.MIN_POWER and r['false_certainty_share'] <= ES.MAX_FALSE) if pos else (r['false_certainty_share'] <= ES.MAX_FALSE)
            r['no_anchor_reasons'] = '; '.join(f'{k_}: {v}' for k_, v in sorted(why.items())); rows.append(r)
    def verdict(sel, scope):
        v = ES.validate_cells([(f"{r['control']} unit={r['unit_bp']}", r['copies_anchored_at_planted_phase'], r['copies_tract_inside']) for r in sel if r['control'].startswith('POS-')], [(r['control'], r['copies_falsely_certain'], r['copies']) for r in sel])
        nmin = min((r['copies_tract_inside'] for r in sel if r['control'].startswith('POS-')), default=0); npos = nmin if nmin >= CTRL_MIN_POS_N else 0
        val = v['validation'] if (npos or v['validation'] == 'FAILED_VALIDATION') else 'PROVISIONAL'
        return dict(method=VERSION, scope=scope, method_validation=val, pos_cells=v['pos_cells'], pos_copies_with_whole_tract=nmin, neg_categories=v['neg_categories'], failing='; '.join(str(x) for x in v['failing']) if isinstance(v['failing'], (list, tuple)) else v['failing'],
                    text=v['text'] + ('' if npos else f'; a POS- cell has only {nmin} planted copies that hold the tract with its two flanks (< {CTRL_MIN_POS_N}): the rule gives no or almost no anchor at this unit length and is not tested there'),
                    range=f'exact (CA)n tract of {min_len("CA", P)}+ bp; planted unit lengths {", ".join(map(str, CTRL_LENGTHS))} bp', evidence_kind='synthetic_fixture')
    VR = [verdict(rows, 'all')] + [verdict([r for r in rows if r['unit_bp'] == L], f'unit_bp={L}') for L in CTRL_LENGTHS]
    os.makedirs(a.dest, exist_ok=True); p1 = os.path.join(a.dest, 'profile_anchors_controls.tsv'); p2 = os.path.join(a.dest, 'profile_anchors_validation.tsv')
    write(p1, CCOLS, rows, [f'PR3 item 8 (Targeted 8): planted units, {a.reps} units x {a.copies} copies per cell, both strands ({VERSION}); settings {P}; consumer tolerance ANCHOR_TOL {tol}',
                            'anchor_precision = anchors whose implied rotation is the planted one / anchors written; correct_phase_share = copies anchored at the planted rotation / copies that hold the whole tract (a rotation that cuts the tract leaves an arbitrary monomer cut: no anchor by rule); false_certainty_share = copies anchored at another rotation / ALL copies',
                            'SYNTHETIC planted units: no real array and no held-out real array entered (no real data may be read in the coding phase)'])
    write(p2, ['method', 'scope', 'method_validation', 'pos_cells', 'pos_copies_with_whole_tract', 'neg_categories', 'failing', 'text', 'range', 'evidence_kind'], VR,
          ['per-cell rule of evidence_status.validate_cells: every POS- cell and every NEG- category judged alone (false certainty of the POS- cells counts as a category too); scope all = every cell, unit_bp=L = the cells of one planted unit length',
           'an anchor of a unit of u bp is read in the stratum of the largest planted length <= u (profile_anchors.py build --validation)'])
    os.replace(p1 + '.tmp', p1); os.replace(p2 + '.tmp', p2)
    print(f'anchor controls: {len(rows)} cells; ' + '; '.join(f'{v["scope"]} {v["method_validation"]}' for v in VR) + f'; {time.time() - t0:.1f} s -> {p1}', flush=True)
    return rows, VR


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); sp = ap.add_subparsers(dest='cmd', required=True)
    b = sp.add_parser('build'); b.add_argument('--genome', required=True); b.add_argument('--links', required=True); b.add_argument('--copies-files', nargs=2, required=True, metavar=('EXISTING', 'NEW'))
    b.add_argument('--defs', required=True); b.add_argument('--out', required=True); b.add_argument('--validation', default='', help='profile_anchors_validation.tsv of the planted controls: written per anchor as method_validation (stratum of its unit length)')
    c = sp.add_parser('controls'); c.add_argument('--dest', required=True); c.add_argument('--reps', type=int, default=30); c.add_argument('--copies', type=int, default=12)
    a = ap.parse_args(argv)
    cmd_build(a) if a.cmd == 'build' else cmd_controls(a)


if __name__ == '__main__':
    main()
