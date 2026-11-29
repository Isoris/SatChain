"""arch_block_homology.py (SatChain v5.0; NEW 2026-11-29; decisions AR1, AR2, AR3): SEQUENCE EVIDENCE THAT A SATELLITE BLOCK +
ITS INTERRUPTION REPEATS AS ONE COMPOSITE UNIT, and the planted controls that decide whether the method may be called validated.

Why (AR2): the feature rule (same TE family in the interruptions, regular lengths) also fires when one element family was inserted
k times independently into one array. What separates a copied composite unit from independent insertions is the JUNCTION: copies
of one unit break the satellite at the same monomer position and carry the interruption with the same extent; independent
insertions break it at unrelated positions, and truncated copies end at different places.

Observations per pair of adjacent units (unit = anchor block of the dominant family + everything up to the next anchor block;
never across an assembly gap: such a pair is not testable), kept as separate columns, none of them a class:
  matching_interruption_sequence  identity of the two interruptions (global edit distance / longer length, best strand; pairs longer
                                  than ALIGN_MAX are compared by shared canonical 13-mers and marked 'kmer')
  same_interruption_extent        lengths within END_TOL (or END_FRAC) AND global identity >= ID_MIN: the same copy end to end,
                                  not a truncated or longer copy of the same family
  junction phase (left, right)    position inside the satellite monomer at which the block stops / starts again, read by aligning
                                  the W bp next to the junction to the reference monomer of the locus (edlib infix); None when the
                                  window does not align (diverged or not satellite)
  shared_junction_phase           left phases of the two units equal within PH_TOL bp (circular)
  unit length ratio, block copy-number difference (monomers), orientation of interruption 2 against interruption 1
  the same for i against i + 2 (sensitivity: adjacency is the primary comparison)
Tests per locus (each with its own method id, statistic, null, P; AR3: they may agree, disagree or be untestable):
  ABH1 adjacent_block_homology     share of testable adjacent pairs with same_interruption_extent >= SHARE_MIN
  ABH2 junction_phase_coincidence  number of adjacent pairs with shared left phase against independent insertions at random monomer
                                   positions: under that null each pair coincides with probability p0 = (2 PH_TOL + 1) / monomer bp,
                                   pairs independent; P = P(Binomial(n pairs, p0) >= observed). Passed when P <= ALPHA.
  PGS  unit_period_given_interruption_lengths  arch_planted.period_given_spacers (imported, unchanged; AR3 test 1)
  ORI  spacer_orientation_coupled              same strand of interruption i + 1 against i in the pairs with matching sequence,
                                               against a fair coin (binomial; AR3 test 2 on the pairwise orientations)
Claim repeated_composite_unit (predeclared rule, calibrated only on the planted controls): ABH1 AND ABH2 passed.
PGS and ORI are reported beside it as additional evidence; they are not part of the rule.
Domain (AR1): >= MIN_UNITS (4) units. Fewer = NOT_TESTED (observations kept). Status vocabulary = evidence_status.py; the method
is VALIDATED only when every planted POS- cell of the design range (units x divergence <= 10 % x unit jitter <= 20 % x spacer
length x monomer length) is recovered at >= 0.80 AND every NEG- category alone is called at <= 0.05 (evidence_status.
method_validation_strict). An object-level 'not detected' needs the power of its own cell.

Planted loci (ground truth by construction; one continuous array, so the satellite keeps its phase across an insertion):
  POS-copied-unit                  a master unit (interruption + block of whole monomers at a fixed rotation) copied k times;
                                   copies diverged, block copy number jittered inside the block, interruption with a small indel
  NEG-independent-insertions       one array; the SAME element inserted k times at random positions (full length, near identical)
  NEG-independent-regular-spacing  as above at regular spacing, each position moved by a random part of one monomer
                                   (insertion opportunity at regular distance, phase still unrelated)
  NEG-independent-truncated        as the first, each copy 5' truncated to 20-100 % and on a random strand
  NEG-unrelated-spacers            regular units, every interruption an unrelated sequence of the same length
Nothing here reads pipeline data by itself. arch_planted.run_controls() takes the planted cases through control_records();
arch_evidence.py measures real loci through locus_from_features() and writes the three observations with their statuses.
usage: imported; python -B -P -X utf8 arch_block_homology.py --controls [--reps 20] [--out DIR] runs the planted control grid only."""
import argparse, collections, math, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import edlib
import evidence_status as ES

TH = dict(MIN_UNITS=4, W=40, PH_TOL=1, PH_MAX_ED=0.25, ID_MIN=0.80, END_TOL=20, END_FRAC=0.05, ALIGN_MAX=8000, K=13, KMER_MIN=0.50, SHARE_MIN=0.50, ALPHA=0.01, MIN_SP=30)
METHOD = 'ABH_v1'; SEED = 1
COMP = str.maketrans('ACGTacgtNn', 'TGCAtgcaNn')
GRID = dict(units=(4, 6, 10), div=(0, 5, 10), jit=(0, 10, 20), spacer=(500, 3000), mono=(60, 200))
NEG = ('NEG-independent-insertions', 'NEG-independent-regular-spacing', 'NEG-independent-truncated', 'NEG-unrelated-spacers')


def rc(s): return s.translate(COMP)[::-1]
def binom_tail(n, k, p): return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1)) if n else 1.0


def kmers(s, k):
    out = set()
    for i in range(len(s) - k + 1):
        w = s[i:i + k]
        if 'N' in w: continue
        r = rc(w); out.add(w if w <= r else r)
    return out


def ident_global(a, b, T):
    """(identity over the longer sequence, orientation '+' / '-', mode). Global alignment both strands; long pairs by k-mers."""
    if not a or not b: return None, '.', 'none'
    L = max(len(a), len(b))
    if L > T['ALIGN_MAX']:
        ka, kb = kmers(a, T['K']), kmers(b, T['K']); m = min(len(ka), len(kb))
        return ((len(ka & kb) / m) if m else None), '.', 'kmer'
    best = (None, '.')
    for o, x in (('+', b), ('-', rc(b))):
        d = edlib.align(a, x, mode='NW', task='distance', k=int(L * (1 - T['ID_MIN'] + 0.15)))['editDistance']
        i = None if d < 0 else 1 - d / L
        if i is not None and (best[0] is None or i > best[0]): best = (i, o)
    return (best[0] if best[0] is not None else 0.0), best[1], 'align'


def phase(win, ref3, M, side, T):
    """monomer position of a junction. win = the W bp of satellite next to it; ref3 = reference monomer x 3. side 'left': the
    satellite stops at the end of win; 'right': it starts at the start of win. None when win does not align."""
    if len(win) < T['W'] or 'N' in win: return None
    r = edlib.align(win, ref3, mode='HW', task='locations')
    if r['editDistance'] < 0 or r['editDistance'] > T['PH_MAX_ED'] * len(win) or not r['locations']: return None
    s, e = r['locations'][0]
    return (e + 1) % M if side == 'left' else s % M


def circ(a, b, M): d = abs(a - b) % M; return min(d, M - d)


def units_of(loc, T):
    """anchor blocks of the dominant family, merged when < MIN_SP bp and no gap lie between them; units between consecutive anchors."""
    gaps = sorted(loc.get('gaps', [])); hasgap = lambda a, b: any(s < b and e > a for s, e in gaps); anc = []
    for s, e, fam in sorted(loc['runs']):
        if fam != loc['dominant_family']: continue
        if anc and s - anc[-1][1] < T['MIN_SP'] and not hasgap(anc[-1][1], s): anc[-1][1] = max(anc[-1][1], e)
        else: anc.append([s, e])
    return [dict(i=i, blk_start=anc[i][0], blk_end=anc[i][1], next_start=anc[i + 1][0], unit_bp=anc[i + 1][0] - anc[i][0], blk_bp=anc[i][1] - anc[i][0], int_bp=anc[i + 1][0] - anc[i][1],
                 gap=hasgap(anc[i][0], anc[i + 1][0])) for i in range(len(anc) - 1)], anc


def measure(loc, T=TH):
    """loc = dict(seq (str, upper), lo (coordinate of seq[0]), runs [(start, end, family)], gaps [(start, end)], dominant_family,
    monomer_bp). Returns (pair rows, locus record). Pure measurement: no status here."""
    get = lambda a, b: loc['seq'][max(0, a - loc['lo']): max(0, b - loc['lo'])]; M = int(loc['monomer_bp']); U, anc = units_of(loc, T)
    ref = None
    for s, e in sorted(anc, key=lambda x: -(x[1] - x[0])):
        w = get(s, s + M)
        if len(w) == M and 'N' not in w: ref = w; break
    for u in U:
        u['testable'] = (not u['gap']) and u['int_bp'] >= T['MIN_SP'] and ref is not None
        u['int_seq'] = get(u['blk_end'], u['next_start']) if u['testable'] else ''
        u['phL'] = phase(get(u['blk_end'] - T['W'], u['blk_end']), ref * 3, M, 'left', T) if u['testable'] else None
        u['phR'] = phase(get(u['next_start'], u['next_start'] + T['W']), ref * 3, M, 'right', T) if u['testable'] else None
    rows = []
    for lag in (1, 2):
        for a, b in zip(U, U[lag:]):
            ok = a['testable'] and b['testable'] and all(not U[j]['gap'] for j in range(a['i'], b['i'] + 1))
            r = dict(unit_i=a['i'], unit_j=b['i'], lag=lag, testable=int(ok), unit_bp_i=a['unit_bp'], unit_bp_j=b['unit_bp'], int_bp_i=a['int_bp'], int_bp_j=b['int_bp'])
            if ok:
                idn, ori, mode = ident_global(a['int_seq'], b['int_seq'], T); L = max(a['int_bp'], b['int_bp'])
                same_len = abs(a['int_bp'] - b['int_bp']) <= max(T['END_TOL'], T['END_FRAC'] * L)
                thr = T['ID_MIN'] if mode == 'align' else T['KMER_MIN']
                r.update(interruption_identity=idn, identity_mode=mode, orientation=ori, matching_interruption_sequence=int(idn is not None and idn >= thr), same_interruption_extent=int(idn is not None and idn >= thr and same_len),
                         phase_left_i=a['phL'], phase_left_j=b['phL'], phase_right_i=a['phR'], phase_right_j=b['phR'],
                         shared_junction_phase=(None if a['phL'] is None or b['phL'] is None else int(circ(a['phL'], b['phL'], M) <= T['PH_TOL'])),
                         unit_length_ratio=min(a['unit_bp'], b['unit_bp']) / max(a['unit_bp'], b['unit_bp']), block_copy_difference=round((b['blk_bp'] - a['blk_bp']) / M, 1))
            rows.append(r)
    adj = [r for r in rows if r['lag'] == 1 and r['testable']]; ph = [r for r in adj if r['shared_junction_phase'] is not None]
    n = len(adj); ext = sum(r['same_interruption_extent'] for r in adj); mat = sum(r['matching_interruption_sequence'] for r in adj); k = sum(r['shared_junction_phase'] for r in ph)
    p0 = min(1.0, (2 * T['PH_TOL'] + 1) / M); same = [r for r in adj if r['matching_interruption_sequence'] and r['orientation'] in '+-']; plus = sum(r['orientation'] == '+' for r in same)
    rec = dict(n_units=len(U), n_units_testable=sum(u['testable'] for u in U), n_adjacent_pairs=n, monomer_bp=M, pairs_matching_interruption_sequence=mat, pairs_same_interruption_extent=ext,
               share_same_extent=ext / n if n else None, pairs_with_phase=len(ph), pairs_shared_junction_phase=k, p0_phase=p0, P_junction_phase=binom_tail(len(ph), k, p0) if ph else None,
               orientation_pairs=len(same), orientation_same=plus, P_orientation=binom_tail(len(same), plus, 0.5) if len(same) >= 4 else None,
               unit_bp_median=sorted(u['unit_bp'] for u in U)[len(U) // 2] if U else None, int_bp_median=sorted(u['int_bp'] for u in U)[len(U) // 2] if U else None,
               lag2_pairs=sum(1 for r in rows if r['lag'] == 2 and r['testable']), lag2_same_extent=sum(r.get('same_interruption_extent', 0) for r in rows if r['lag'] == 2 and r['testable']),
               _blocks=[u['blk_bp'] for u in U if u['testable']], _spacers=[u['int_bp'] for u in U if u['testable']])
    return rows, rec


def tests(rec, T=TH, rng=None):
    """the four tests of one locus -> {method id: dict(tested, passed, statistic, P, reason)} and the composite claim."""
    out = {}; n = rec['n_adjacent_pairs']; dom = rec['n_units_testable'] >= T['MIN_UNITS'] and n >= T['MIN_UNITS'] - 1
    why = '' if dom else f'fewer than {T["MIN_UNITS"]} testable units (validated domain, AR1)'
    out['ABH1'] = dict(method='ABH1 adjacent_block_homology', tested=dom, passed=bool(dom and rec['share_same_extent'] is not None and rec['share_same_extent'] >= T['SHARE_MIN']), statistic=rec['share_same_extent'], P=None, reason=why)
    mono_ok = rec['monomer_bp'] >= 2 * T['PH_TOL'] + 3                 # a monomer shorter than the tolerance window cannot carry a phase
    t2 = dom and mono_ok and rec['pairs_with_phase'] >= T['MIN_UNITS'] - 1
    out['ABH2'] = dict(method='ABH2 junction_phase_coincidence', tested=t2, passed=bool(t2 and rec['P_junction_phase'] <= T['ALPHA']), statistic=rec['pairs_shared_junction_phase'], P=rec['P_junction_phase'],
                       reason=why or ('' if t2 else ('monomer length unknown or too short for a junction phase' if not mono_ok else 'junction windows do not align to the reference monomer')))
    pg = None
    if dom and len(rec['_blocks']) >= 4:
        import numpy as np, arch_planted as AP
        pg = AP.period_given_spacers(rec['_blocks'], rec['_spacers'], rng if rng is not None else np.random.default_rng(SEED))
    out['PGS'] = dict(method='PGS unit_period_given_interruption_lengths', tested=pg is not None, passed=bool(pg and pg['p'] <= 0.05), statistic=pg['cv'] if pg else None, P=pg['p'] if pg else None, reason='' if pg else (why or 'fewer than 4 blocks'))
    to = rec['P_orientation'] is not None
    out['ORI'] = dict(method='ORI spacer_orientation_coupled', tested=to, passed=bool(to and rec['P_orientation'] <= 0.05), statistic=rec['orientation_same'], P=rec['P_orientation'], reason='' if to else 'fewer than 4 pairs with matching interruption sequence')
    claim = dict(tested=out['ABH1']['tested'] and out['ABH2']['tested'], passed=out['ABH1']['passed'] and out['ABH2']['passed'])
    claim['reason'] = '' if claim['tested'] else (out['ABH1']['reason'] or out['ABH2']['reason'])
    return out, claim


# ---------------------------------------------------------------- planted loci (ground truth by construction)
def rseq(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))
def mut(rng, s, d): return s if d <= 0 else ''.join(rng.choice([b for b in 'ACGT' if b != c]) if rng.random() < d else c for c in s)
def array(rng, mono, n, d=0.03): return [mut(rng, mono, d) for _ in range(n)]


def build(parts, M):
    """parts = list of ('sat' | 'int', sequence) in order -> locus object (runs = satellite parts, one family)."""
    seq = []; runs = []; pos = 0
    for kind, s in parts:
        if kind == 'sat' and s: runs.append((pos, pos + len(s), 'SynSat'))
        seq.append(s); pos += len(s)
    return dict(seq=''.join(seq), lo=0, runs=runs, gaps=[], dominant_family='SynSat', monomer_bp=M)


def plant_pos(rng, k, div, jit, spacer_bp, M, n0=20):
    """a master unit copied k times. Every copy: block of whole monomers at one rotation (same junction phases), copy number
    n0 x (1 +- jit) changed INSIDE the block, monomers diverged; interruption diverged (pair divergence about div %) with one
    internal deletion of up to 2 % of its length."""
    mono = rseq(rng, M); rot = rng.randrange(M); mono = mono[rot:] + mono[:rot]; master = rseq(rng, spacer_bp); parts = [('sat', ''.join(array(rng, mono, n0)))]
    for _ in range(k):
        sp = mut(rng, master, div / 200.0); cut = rng.randrange(len(sp) // 4, len(sp) // 2); dl = rng.randint(0, max(1, int(0.02 * len(sp)))); sp = sp[:cut] + sp[cut + dl:]
        n = max(3, round(n0 * (1 + rng.uniform(-jit, jit) / 100.0)))
        parts += [('int', sp), ('sat', ''.join(array(rng, mono, n, 0.03 + div / 200.0)))]
    return build(parts, M)


def plant_neg_insertions(rng, k, div, spacer_bp, M, n0=20, regular=False, truncated=False):
    """ONE array of (k + 1) x n0 monomers; the same element inserted k times. The array keeps its phase across each insertion."""
    mono = rseq(rng, M); arr = ''.join(array(rng, mono, (k + 1) * n0)); L = len(arr); el = rseq(rng, spacer_bp)
    if regular: pos = [int((i + 1) * L / (k + 1) + rng.uniform(-M / 2, M / 2)) for i in range(k)]
    else: pos = sorted(rng.sample(range(3 * M, L - 3 * M), k))
    pos = sorted(set(max(2 * M, min(L - 2 * M, p)) for p in pos)); parts = []; last = 0
    for p in pos:
        c = mut(rng, el, div / 200.0)
        if truncated:
            c = c[len(c) - max(60, int(len(c) * rng.uniform(0.2, 1.0))):]
            if rng.random() < 0.5: c = rc(c)
        parts += [('sat', arr[last:p]), ('int', c)]; last = p
    parts.append(('sat', arr[last:])); return build(parts, M)


def plant_neg_unrelated(rng, k, jit, spacer_bp, M, n0=20):
    mono = rseq(rng, M); parts = [('sat', ''.join(array(rng, mono, n0)))]
    for _ in range(k): parts += [('int', rseq(rng, spacer_bp)), ('sat', ''.join(array(rng, mono, max(3, round(n0 * (1 + rng.uniform(-jit, jit) / 100.0))))))]
    return build(parts, M)


def call(loc, T=TH):
    rows, rec = measure(loc, T); t, claim = tests(rec, T); return claim['passed'], claim['tested'], t, rec


def run_controls(reps=20, T=TH, seed=SEED, grid=GRID, log=None):
    """every cell of the design range. Returns (power rows per POS- cell, false-call rows per NEG- category and cell,
    validation, failing list)."""
    pos = collections.OrderedDict(); neg = collections.OrderedDict(); negcat = collections.Counter(); negn = collections.Counter()
    for k in grid['units']:
        for M in grid['mono']:
            for sp in grid['spacer']:
                for div in grid['div']:
                    for jit in grid['jit']:
                        rng = random.Random(f'{seed}|POS|{k}|{M}|{sp}|{div}|{jit}'); c = sum(call(plant_pos(rng, k, div, jit, sp, M), T)[0] for _ in range(reps))
                        pos[(k, M, sp, div, jit)] = (c, reps)
                    for name in NEG:
                        rng = random.Random(f'{seed}|{name}|{k}|{M}|{sp}'); c = 0
                        for _ in range(reps):
                            div = rng.choice(grid['div'])
                            if name == 'NEG-independent-insertions': loc = plant_neg_insertions(rng, k, div, sp, M)
                            elif name == 'NEG-independent-regular-spacing': loc = plant_neg_insertions(rng, k, div, sp, M, regular=True)
                            elif name == 'NEG-independent-truncated': loc = plant_neg_insertions(rng, k, div, sp, M, truncated=True)
                            else: loc = plant_neg_unrelated(rng, k, rng.choice(grid['jit']), sp, M)
                            c += call(loc, T)[0]
                        neg[(name, k, M, sp)] = (c, reps); negcat[name] += c; negn[name] += reps
                if log: log(f'controls: units {k}, monomer {M}, spacer {sp} done')
    val, failing = ES.method_validation_strict({'|'.join(map(str, c)): v for c, v in pos.items()}, {n: (negcat[n], negn[n]) for n in NEG})
    return pos, neg, val, failing

# ---------------------------------------------------------------- adapters for arch_planted.py / arch_evidence.py (one framework)
ABH_METHODS = ('abh.same_extent', 'abh.junction_phase', 'abh.claim')
ABH_STRUCTURE = {'abh.same_extent': 'adjacent_interruptions_same_extent', 'abh.junction_phase': 'shared_junction_architecture', 'abh.claim': 'repeated_composite_unit_sequence'}
ABH_CRITERION = {'abh.same_extent': f'>= {TH["MIN_UNITS"]} testable units and >= {TH["SHARE_MIN"]} of adjacent pairs with the same interruption end to end (identity >= {TH["ID_MIN"]}, lengths within {TH["END_TOL"]} bp or {TH["END_FRAC"]})',
                 'abh.junction_phase': f'>= {TH["MIN_UNITS"]} testable units; adjacent pairs breaking the satellite at the same monomer position (+-{TH["PH_TOL"]} bp) against independent insertions, binomial P <= {TH["ALPHA"]}',
                 'abh.claim': 'abh.same_extent AND abh.junction_phase (decision AR2: sequence of the interruption AND shared junction architecture)'}
# what a planted case is for each observation (AR2: separate observations, one status per claim). Independent insertions of ONE
# element DO carry the same interruption sequence: they are positives of abh.same_extent and the hard negatives of the other two.
ABH_ROLE = {'POS-copied-composite-unit': dict.fromkeys(ABH_METHODS, 'POS'),
            'NEG-independent-insertions-same-element': {'abh.same_extent': 'POS', 'abh.junction_phase': 'NEG', 'abh.claim': 'NEG'},
            'NEG-independent-insertions-regular-spacing': {'abh.same_extent': 'POS', 'abh.junction_phase': 'NEG', 'abh.claim': 'NEG'},
            'NEG-independent-insertions-truncated': dict.fromkeys(ABH_METHODS, 'NEG'),
            'NEG-unrelated-spacers-regular-units': {'abh.same_extent': 'NEG', 'abh.junction_phase': 'INFO', 'abh.claim': 'NEG'}}
QUICK_GRID = dict(units=(4, 10), div=(0, 10), jit=(0, 20), spacer=(500,), mono=(200,))


def control_records(reps=20, quick=False, seed=SEED, T=TH):
    """planted cases as records of arch_planted.run_controls (case, cell = (units, divergence %, jitter %, spacer bp, variant),
    val, call per method), so that power_table() and controls_table() of the architecture layer treat this method like the others."""
    grid = QUICK_GRID if quick else GRID; out = []

    def rec(case, cell, loc):
        rows, r = measure(loc, T); t, claim = tests(r, T)
        return dict(case=case, cell=cell, val={'abh.same_extent': r['share_same_extent'] if r['share_same_extent'] is not None else float('nan'),
                                              'abh.junction_phase': r['P_junction_phase'] if r['P_junction_phase'] is not None else float('nan'), 'abh.claim': int(claim['passed'])},
                    call={'abh.same_extent': int(t['ABH1']['passed']), 'abh.junction_phase': int(t['ABH2']['passed']), 'abh.claim': int(claim['passed'])})
    for k in grid['units']:
        for M in grid['mono']:
            for sp in grid['spacer']:
                var = f'monomer {M} bp'
                for div in grid['div']:
                    for jit in grid['jit']:
                        rng = random.Random(f'{seed}|POS|{k}|{M}|{sp}|{div}|{jit}')
                        for _ in range(reps): out.append(rec('POS-copied-composite-unit', (k, div, jit, sp, var), plant_pos(rng, k, div, jit, sp, M)))
                nn = reps if quick else reps * 3
                for case, kw in (('NEG-independent-insertions-same-element', {}), ('NEG-independent-insertions-regular-spacing', dict(regular=True)), ('NEG-independent-insertions-truncated', dict(truncated=True))):
                    rng = random.Random(f'{seed}|{case}|{k}|{M}|{sp}')
                    for _ in range(nn): out.append(rec(case, (k, '', '', sp, var), plant_neg_insertions(rng, k, rng.choice(grid['div']), sp, M, **kw)))
                rng = random.Random(f'{seed}|NEG-unrelated|{k}|{M}|{sp}')
                for _ in range(nn): out.append(rec('NEG-unrelated-spacers-regular-units', (k, '', '', sp, var), plant_neg_unrelated(rng, k, rng.choice(grid['jit']), sp, M)))
    return out


def locus_from_features(L, fr, get):
    """rows of one locus of the architecture layer (loci.tsv row L, its features.tsv rows fr) + get(chrom, a, b) -> locus object:
    sequence of the whole span, RUN_SAT rows of every family, GAP rows, dominant family, monomer length (unit_bp_mode)."""
    s0, e0 = int(L['start0']), int(L['end'])
    runs = [(int(r['start0']), int(r['end']), r['sublabel']) for r in fr if r['level'] == 'coarse' and r['kind'] == 'RUN_SAT']
    gaps = [(int(r['start0']), int(r['end'])) for r in fr if r['kind'] == 'GAP' and int(r['end']) > int(r['start0'])]
    try: mono = int(float(L.get('unit_bp_mode') or 0))
    except ValueError: mono = 0
    if mono < 2:                                                          # no unit_bp_mode in loci.tsv: the unit_bp of the dominant family's runs (features.tsv detail)
        ub = collections.Counter()
        for r in fr:
            if r['level'] == 'coarse' and r['kind'] == 'RUN_SAT' and r['sublabel'] == L['dominant_family']:
                for kv in r.get('detail', '').split(';'):
                    if kv.startswith('unit_bp=') and kv[8:].replace('.', '', 1).isdigit(): ub[int(float(kv[8:]))] += int(r['end']) - int(r['start0'])
        mono = ub.most_common(1)[0][0] if ub else 0
    seq = get(L['chrom'], s0, e0); seq = seq.decode() if isinstance(seq, (bytes, bytearray)) else seq
    return dict(seq=seq.upper(), lo=s0, start0=s0, end=e0, runs=runs, gaps=gaps, dominant_family=L['dominant_family'], monomer_bp=max(1, mono), source_class=L.get('arch_class', ''))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--controls', action='store_true'); ap.add_argument('--reps', type=int, default=20); ap.add_argument('--out', default='')
    a = ap.parse_args()
    if not a.controls: ap.error('this module is a library; --controls runs the planted control grid (no pipeline data)')
    pos, neg, val, failing = run_controls(a.reps, log=lambda s: print(s, flush=True))
    lines = ['kind\tcategory\tunits\tmonomer_bp\tspacer_bp\tdivergence_pct\tunit_jitter_pct\tcalled\tn\trate']
    lines += [f'POS\tPOS-copied-unit\t{k}\t{M}\t{sp}\t{div}\t{jit}\t{c}\t{n}\t{c / n:.3f}' for (k, M, sp, div, jit), (c, n) in pos.items()]
    lines += [f'NEG\t{name}\t{k}\t{M}\t{sp}\tmixed\tmixed\t{c}\t{n}\t{c / n:.3f}' for (name, k, M, sp), (c, n) in neg.items()]
    print(f'method {METHOD}: {val}; failing: {failing or "none"}; POS cells {len(pos)} (min power {min(c / n for c, n in pos.values()):.2f}); NEG cells {len(neg)} (max rate {max(c / n for c, n in neg.values()):.2f})')
    if a.out:
        os.makedirs(a.out, exist_ok=True); open(os.path.join(a.out, 'abh_controls.tsv'), 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
        open(os.path.join(a.out, 'abh_validation.txt'), 'w', encoding='utf-8', newline='\n').write(f'method {METHOD}\nthresholds {TH}\ngrid {GRID}\nreps {a.reps} seed {SEED}\nvalidation {val}\nfailing {failing}\n')


if __name__ == '__main__': main()
