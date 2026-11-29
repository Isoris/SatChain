"""nonb_controls.py (SatChain v5.0, lane F6, NEW 2026-11-30; spec section 6): the planted control cells of every track of the non-B
lane. FIXTURES ONLY: every sequence is built by construction from the track's own published rule (the survey names published positive
sets, G4Hunter's and ZSeeker's, but gives no sequence, so none is quoted here). A passing cell shows that the code applies the rule it
states; it does not show agreement with the reference tool, and it is not a validation on real data.

Per track (method = track, method_key = parameter set), cells in the form of layers_common.CELL_COLS, never pooled:
  POS-<design cell>          the motif of the rule at one point of its stated range, between random flanks; recovered = a candidate of the
                             track covers >= 80 % of the planted interval. n = N_PER_CELL sequences per cell.
  NEG-mutated_motif          the same motifs with rule-breaking substitutions (irregular spacing, fragments of at most 3 nt); called = a
                             candidate covers >= 80 % of the planted interval
  NEG-gap_interrupted        the same motifs cut by 20 unknown bases (assembly gap) in the middle; called as above
  NEG-truncated_at_end       the sequence ends in the middle of the motif (contig end); called = a candidate covers >= 80 % of the planted interval
  NEG-random_uniform_200nt   random sequence of 200 nt; called = ANY candidate of the track (chance rate of the rule at that length).
                             ONE set of 40 n sequences (1,000 at n = 25) shared by all tracks (round F6b: n = 100 left cells near 0.05 to noise)
  NEG-dinucleotide_shuffle   3 dinucleotide-preserving shuffles of every POS sequence; called = ANY candidate (composition-driven calls)
  NEG-low_complexity         low-complexity sequences the rule must not call (track-specific list; where low complexity IS the motif of
                             the rule, e.g. direct repeats, the row is REPORTED and does not count)
Rule (evidence_status.validate_cells): every POS- cell alone >= 0.80, every NEG- category alone <= 0.05. A permissive published rule
(short inverted repeats, short STRs) is called by chance in random sequence: its NEG-random category is then above the limit, the
track is FAILED_VALIDATION, said so, and its rows are UNRESOLVED (round F6b: a rule that fails its chance control is recorded, never
read as a finding). Which NEG- categories are the right test of a permissive rule is an open decision for the author; all cells are written.
Every cell is judged ALONE on its own counts (called / n against its limit); the 95 % Wilson interval is written beside it, and a cell
whose interval holds its limit is marked "within the binomial uncertainty of the limit" (the verdict is still the counted rate).
REQUIRED DESIGN (round F6b): required_cells() lists every (track, kind, cell) this code plants, with its n; design_hash() is its sha1.
The stage writes the hash in nonB_manifest.json; gate gnonb regenerates the list from the code and requires every cell exactly once with
at least that n, so removing, diluting or erasing cells of the table is seen."""
import random
import nonb_common as NB, nonb_detect as D

N_PER_CELL = 25; SEED = 20261130; FLANK = 30; MIN_COVER = 0.80; RANDOM_FACTOR = 40; SHUFFLES = 3
_OTHER = {'A': 'CGT', 'C': 'AGT', 'G': 'ACT', 'T': 'ACG'}


def rnd(rng, k, alphabet='ACGT'): return ''.join(rng.choice(alphabet) for _ in range(k))


def mutate(s, rng):
    """substitutions at irregular spacing (gaps 2, 3, 4 cycling): no fragment longer than 3 nt survives"""
    s = list(s); i = 1; g = 0
    while i < len(s): s[i] = rng.choice(_OTHER[s[i]]); i += (2, 3, 4)[g % 3]; g += 1
    return ''.join(s)


def _break_runs(m, base, sub):
    """the middle base of every run of `base` replaced (run rules: G runs, C runs)"""
    out = list(m); i = 0
    while i < len(m):
        if m[i] == base:
            j = i
            while j < len(m) and m[j] == base: j += 1
            out[(i + j - 1) // 2] = sub; i = j
        else: i += 1
    return ''.join(out)


def designs(p):
    """{track: [(cell label, builder(rng) -> (motif, mutated motif))]}: the design range of each rule, as cells"""
    def gq(run, lo, hi, base='G', loop='AT'):
        def b(rng):
            m = (base * run + '{}') * 3 + base * run; m = m.format(*[rnd(rng, rng.randint(lo, hi), loop) for _ in range(3)])
            return m, _break_runs(m, base, 'A' if base == 'G' else 'T')
        return b

    def alt(unit, lo, hi):
        def b(rng):
            m = unit * rng.randint(lo, hi); out = list(m)
            for i in range(2, len(out), 3): out[i] = out[i - 1]
            return m, ''.join(out)
        return b

    def sym(kind, alo, ahi, slo, shi, alphabet='ACGT', sp_alphabet='ACGT'):
        def b(rng):
            while True:
                arm = rnd(rng, rng.randint(alo, ahi), alphabet); sp = rnd(rng, rng.randint(slo, shi), sp_alphabet)
                second = NB.rc(arm) if kind == 'IR' else arm[::-1] if kind == 'MR' else arm
                # the spacer must not extend the arms (then the planted spacer would not be the spacer of the motif)
                if sp and kind in ('IR', 'MR') and ((kind == 'IR' and sp[0] == NB.rc(sp[-1])) or (kind == 'MR' and sp[0] == sp[-1])): continue
                if kind == 'DR' and sp and sp[0] == arm[0]: continue
                return arm + sp + second, arm + sp + mutate(second, rng)
        return b

    def fixed(m, mm):
        return lambda rng: (m, mm)

    def strb(ulo, uhi, blo, bhi, copies=2):
        def b(rng):
            while True:
                u = rnd(rng, rng.randint(ulo, uhi))
                if len(u) == 1 or not any(u == u[:d] * (len(u) // d) for d in range(1, len(u)) if len(u) % d == 0): break
            bp = max(rng.randint(blo, bhi), copies * len(u)); m = (u * (bp // len(u) + 1))[:bp]; return m, mutate(m, rng)
        return b
    w = int(p['g4h_window']); t1, t2 = [float(v) for v in p['g4h_thresholds'][:2]]; imt = float(p['im_g4h_threshold'])
    grun = [('G3 x4 spacer 1', gq(3, 1, 1, loop='ACT')), ('G3 x4 spacer 4', gq(3, 4, 4, loop='ACT')), ('G3 x4 spacer 7', gq(3, 7, 7, loop='ACT')), ('G5 x4 spacer 1-7', gq(5, 1, 7, loop='ACT'))]
    strd = {t: [(f'unit 1 {mb}-{mb + 4} bp', strb(1, 1, mb, mb + 4, k)), (f'unit 2-4 {max(mb, 4 * k)}-{max(mb, 4 * k) + 4} bp', strb(2, 4, max(mb, 4 * k), max(mb, 4 * k) + 4, k)), ('unit 5-9 30-40 bp', strb(5, 9, 30, 40, k))] for t, mb, k in NB.str_tracks(p)}
    return {**strd, **{
        f'G4H_w{w}_ge{t1:g}': [('G3 x4 loops 1-3 nt A/T', gq(3, 1, 3)), ('G4 x4 loops 1-2 nt A/T', gq(4, 1, 2))],
        f'G4H_w{w}_ge{t2:g}': [('G4 x4 loops 1-2 nt A/T', gq(4, 1, 2)), ('G5 x4 loop 1 nt A/T', gq(5, 1, 1))],
        'G4_Grun_rule': grun + [('G15 alone (long run read as four runs)', fixed('G' * 15, 'GGAGGAGGAGGAGGA')), ('G7 A G3 A G3', fixed('GGGGGGGAGGGAGGG', 'GGAGGAGAGAGAGAG'))],
        'G4_Grun_rule_unsplit': grun,
        'IM_Ctract_rule': [('C3 x4 spacer 1', gq(3, 1, 1, 'C', 'AGT')), ('C3 x4 spacer 6', gq(3, 6, 6, 'C', 'AGT')), ('C3 x4 spacer 12', gq(3, 12, 12, 'C', 'AGT')), ('C5 x4 spacer 1-12', gq(5, 1, 12, 'C', 'AGT'))],
        f'IM_G4H_w{w}_Crich_ge{imt:g}': [('C3 x4 loops 1-3 nt A/T', gq(3, 1, 3, 'C')), ('C4 x4 loops 1-2 nt A/T', gq(4, 1, 2, 'C'))],
        'Z_ZSeeker_style': [('(GC)8-12', alt('GC', 8, 12)), ('(CG)13-20', alt('CG', 13, 20)), ('(GT)25-30', alt('GT', 25, 30)), ('(AC)25-30', alt('AC', 25, 30))],
        'Z_APR_rule': [('(GC)5-8', alt('GC', 5, 8)), ('(AC)5-9', alt('AC', 5, 9)), ('(GT)5-9', alt('GT', 5, 9))],
        'IR_gfa': [('arm 6-7 spacer 0-4', sym('IR', 6, 7, 0, 4)), ('arm 8-12 spacer 5-30', sym('IR', 8, 12, 5, 30)), ('arm 8-12 spacer 60-100', sym('IR', 8, 12, 60, 100)), ('arm 20-30 spacer 0-100', sym('IR', 20, 30, 0, 100))],
        'IR_gfa_cruciform': [('arm 6-7 spacer 0-4', sym('IR', 6, 7, 0, 4)), ('arm 12-20 spacer 0-4', sym('IR', 12, 20, 0, 4))],
        'MR_gfa': [('arm 10-11 spacer 0-7', sym('MR', 10, 11, 0, 7)), ('arm 12-20 spacer 8-50', sym('MR', 12, 20, 8, 50)), ('arm 12-20 spacer 60-100', sym('MR', 12, 20, 60, 100))],
        'MR_gfa_triplex': [('pyrimidine motif: arm 10-12 spacer 0-7', sym('MR', 10, 12, 0, 7, 'CT', 'CT')), ('purine motif: arm 12-20 spacer 0-7', sym('MR', 12, 20, 0, 7, 'AG', 'AG'))],
        'MR_gfa_triplex_arm': [('pyrimidine arm 10-12 spacer 0-7', sym('MR', 10, 12, 0, 7, 'CT')), ('purine arm 12-20 spacer 0-7', sym('MR', 12, 20, 0, 7, 'AG'))],
        'DR_gfa': [('unit 10-12 spacer 0', sym('DR', 10, 12, 0, 0)), ('unit 15-30 spacer 1-50', sym('DR', 15, 30, 1, 50)), ('unit 15-30 spacer 60-100', sym('DR', 15, 30, 60, 100)), ('unit 100-300 spacer 0-100', sym('DR', 100, 300, 0, 100))],
        'DR_gfa_slipped': [('unit 10-12 spacer 0', sym('DR', 10, 12, 0, 0)), ('unit 30-100 spacer 0', sym('DR', 30, 100, 0, 0))],
    }}


LOWC = {'poly-A': 'A' * 60, '(AT)n': 'AT' * 30, '(AAT)n': 'AAT' * 20, '(AC)n': 'AC' * 30, '(AG)n': 'AG' * 30, '(AAG)n': 'AAG' * 20}
# low-complexity sequences each rule must NOT call; None = low complexity is itself a motif of the rule (REPORTED, not counted)
LOWC_EXPECT = {'G4': ('poly-A', '(AT)n', '(AAT)n', '(AC)n', '(AG)n'), 'IM': ('poly-A', '(AT)n', '(AAT)n', '(AC)n', '(AG)n'), 'Z_': ('poly-A', '(AT)n', '(AAT)n', '(AG)n', '(AAG)n'),
               'IR': ('poly-A', '(AG)n', '(AAG)n'), 'MR_gfa_triplex': ('(AT)n', '(AC)n'), 'MR': None, 'DR': None, 'STR': None}


def lowc_expect(track):
    for k in sorted(LOWC_EXPECT, key=len, reverse=True):
        if track.startswith(k): return LOWC_EXPECT[k]
    return None


def covered(res, track, a, b):
    """does a candidate of the track cover >= MIN_COVER of [a, b)?"""
    return any(min(c['e'], b) - max(c['s'], a) >= MIN_COVER * (b - a) for c in res['cand'] if c['t'] == track)


def any_call(res, track): return any(c['t'] == track for c in res['cand'])


def random_sequences(n=N_PER_CELL):
    """the ONE shared set of random 200-nt sequences (RANDOM_FACTOR x n) of the category NEG-random_uniform_200nt"""
    rng = random.Random(f'{SEED}|random_shared'); return [rnd(rng, 200) for _ in range(n * RANDOM_FACTOR)]


def control_sequences(p=None, n=N_PER_CELL):
    """every control sequence: [(track, kind, cell, name, sequence, planted start0, planted end0)]; the same list is the FASTA of the
    reference comparison (tests/compare_nonb_reference.py). Deterministic: one random stream per track and cell. The shared random set
    is listed once, with track 'ALL'."""
    p = p or NB.params(); out = []
    for track, cells in designs(p).items():
        for label, build in cells:
            rng = random.Random(f'{SEED}|{track}|{label}')
            for i in range(n):
                m, mm = build(rng); L, Rr = rnd(rng, FLANK), rnd(rng, FLANK); a = len(L); tag = f'{track}|{label}|{i}'.replace(' ', '_')
                seq = L + m + Rr; out.append((track, 'POS', label, 'POS-' + tag, seq, a, a + len(m)))
                out.append((track, 'NEG', 'mutated_motif', 'NEG-mutated-' + tag, L + mm + Rr, a, a + len(mm)))
                h = len(m) // 2; out.append((track, 'NEG', 'gap_interrupted', 'NEG-gap-' + tag, L + m[:h] + 'N' * 20 + m[h:] + Rr, a, a + len(m) + 20))
                out.append((track, 'NEG', 'truncated_at_end', 'NEG-truncated-' + tag, L + m[:h], a, a + len(m)))
                for j in range(SHUFFLES): out.append((track, 'NEG', 'dinucleotide_shuffle', f'NEG-dinucshuffle{j}-' + tag, NB.dinuc_shuffle(seq, rng), -1, -1))
        exp = lowc_expect(track)
        for name, s in LOWC.items():
            out.append((track, 'NEG' if exp is not None and name in exp else 'REPORTED', 'low_complexity' if exp is not None and name in exp else f'low_complexity {name} (a motif of the rule or not a stated negative)', f'LOWC-{track}|{name}', s, -1, -1))
    for i, s in enumerate(random_sequences(n)): out.append(('ALL', 'NEG', 'random_uniform_200nt', f'NEG-random-shared|{i}', s, -1, -1))
    return out


def required_cells(p=None, n=N_PER_CELL):
    """THE REQUIRED DESIGN: [(track, kind, cell label as written in the table, required n)] for every implemented track, generated from
    this code (never read from an output table). REPORTED rows are listed too (kind REPORTED)."""
    import collections
    p = p or NB.params(); c = collections.Counter(); order = []
    for track, kind, cell, name, seq, a, b in control_sequences(p, n):
        for t in (list(designs(p)) if track == 'ALL' else [track]):
            k = (t, kind, ('POS-' if kind == 'POS' else 'NEG-' if kind == 'NEG' else '') + cell)
            if k not in c: order.append(k)
            c[k] += 1
    out = [(t, kd, cell, c[(t, kd, cell)]) for t, kd, cell in order]
    return out + [('IR_dyad_density', 'POS', 'POS-planted arms 8 spacer 4: density >= planted share', n), ('IR_dyad_density', 'NEG', 'NEG-purine_only_sequence: density > 0', n)]


def design_hash(p=None, n=N_PER_CELL):
    import hashlib, json
    return hashlib.sha1(json.dumps([list(x) for x in required_cells(p, n)]).encode()).hexdigest()[:16]


def judge(rows):
    """per-cell verdict of rows in the CELL_COLS form, EACH ROW ALONE (never summed across rows of one label).
    -> {track: (VALIDATED | FAILED_VALIDATION | PROVISIONAL, [failing cells], text with Wilson intervals and near-limit cells)}"""
    import collections, evidence_status as ES
    by = collections.defaultdict(list)
    for r in rows: by[r['method']].append(r)
    out = {}
    for t, v in by.items():
        fail = []; near = []; npos = nneg = 0
        for r in v:
            if r['kind'] not in ('POS', 'NEG'): continue
            k = float(r['called'] or 0); n = int(float(r['n'] or 0))
            if not n: fail.append(f"{r['cell']}: no sequence"); continue
            lim = ES.MIN_POWER if r['kind'] == 'POS' else ES.MAX_FALSE; lo, hi = NB.wilson(k, n); ok = k / n >= lim if r['kind'] == 'POS' else k / n <= lim
            npos += r['kind'] == 'POS'; nneg += r['kind'] == 'NEG'
            if not ok: fail.append(f"{r['cell']} {k:g}/{n} = {k / n:.3f} (95 % interval {lo:.3f}-{hi:.3f})")
            if lo <= lim <= hi and (k > 0 or r['kind'] == 'POS'): near.append(f"{r['cell']} {k:g}/{n} (95 % interval {lo:.3f}-{hi:.3f})")
        val = 'PROVISIONAL' if not npos or not nneg else 'FAILED_VALIDATION' if fail else 'VALIDATED'
        out[t] = (val, fail, f'{npos} POS- cells, {nneg} NEG- categories, each judged alone' + ('; FAILING: ' + '; '.join(fail) if fail else '') + ('; within the binomial uncertainty of the limit: ' + '; '.join(near) if near else ''))
    return out


def control_cells(p=None, n=N_PER_CELL, scan=None):
    """-> (rows in layers_common.CELL_COLS form, one per (track, kind, cell); {track: dict(validation, failing, text)}). scan = the function
    that scans one sequence (the stage passes its cached scan; default nonb_detect.scan with p)."""
    import layers_common as LC
    p = p or NB.params(); ps = NB.parameter_set(p); scan = scan or (lambda s: D.scan(s, p)); agg = {}; tracks = list(designs(p))
    for track, kind, cell, name, seq, a, b in control_sequences(p, n):
        r = scan(seq)
        for t in (tracks if track == 'ALL' else [track]):
            hit = covered(r, t, a, b) if a >= 0 else any_call(r, t); k = agg.setdefault((t, kind, cell), [0, 0]); k[0] += int(hit); k[1] += 1
    rows = []
    for track in tracks:
        cells = [(kind, ('POS-' if kind == 'POS' else 'NEG-' if kind == 'NEG' else '') + cell, v[0], v[1]) for (t, kind, cell), v in agg.items() if t == track]
        rows += LC.cell_rows(track, ps, 'fixture', cells, counted='sequences')
    # the per-sequence measure: dyad density. POS = a planted perfect inverted repeat (arms 8, spacer 4) raises the density to at least the planted share; NEG = purine-only sequence has none
    rng = random.Random(f'{SEED}|dyad'); pos = neg = 0
    for i in range(n):
        arm = rnd(rng, 8); s = rnd(rng, FLANK) + arm + rnd(rng, 4) + NB.rc(arm) + rnd(rng, FLANK); v = scan(s)['cov']['IR_dyad_density'][2]; pos += int(v != '' and float(v) >= 16 / len(s) - 1e-9)
        v = scan(rnd(rng, 100, 'AG'))['cov']['IR_dyad_density'][2]; neg += int(v != '' and float(v) > 0)
    rows += LC.cell_rows('IR_dyad_density', ps, 'fixture', [('POS', 'POS-planted arms 8 spacer 4: density >= planted share', pos, n), ('NEG', 'NEG-purine_only_sequence: density > 0', neg, n)], counted='sequences')
    J = judge(rows)
    for r in rows: r['method_validation'] = J[r['method']][0]
    return rows, {t: dict(validation=v[0], failing=v[1], text=v[2]) for t, v in J.items()}
