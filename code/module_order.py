"""module_order.py (SatChain v5.0, rewritten 2026-11-29; decisions AR4, AR5, AR6): the ONE ordered-token engine of the chain.

A locus, a compound or a run is written as its ordered string of typed tokens (consecutive copies of one label collapsed into one
token). The string is aligned to itself off the main diagonal (Smith-Waterman, gaps allowed), so a block of tokens that is repeated
in the same relative order is found even when later copies lost members. The score is compared with ORDER nulls that keep the
composition (which labels, how many of each) and change only the order. This measures ORDER. It does not measure composition
(that is the unit-composition statistic of array_levels.py, decision AR5) and it does not show sequence homology of the blocks
(that is arch_block_homology.py, decision AR2): the same element inserted independently many times gives a string of two alternating
labels whose order cannot be permuted, so the test is NOT TESTED there (degenerate null), never a positive.

The prototype of 2026-11-20 (one array, fixed v4.8 / v4.9 paths, figure) is kept in retired/module_order_prototype_2026-11-20.py.

API (no path, no global state; every parameter is an argument):
    Token                      kind, name, strand, start0, end, source_id, parent, n (collapsed copies)
    label(tok)                 the comparison key: '<kind>:<name><strand>'
    collapse(tokens)           consecutive tokens of one label -> one token (start of the first, end of the last, n added)
    sw(x, ...)                 best local self-alignment off the diagonal: (score, aligned index pairs)
    sw_score(x, ...)           the same score without the traceback (numpy rows; used for the null draws)
    shuffled(x, rng)           one order-null draw: composition kept; (labels, how)   how = slot | free | free_adjacent_allowed
    order_recurrence(x, ...)   dict: tested, score, null_median, p, n_draws, null_degenerate, pairs, copy1, copy2, lost1, lost2, reason
    slot_test(...)             DNA test of aligned partners against the same label elsewhere (needs a slot sequence getter)
    tokens_from_features(rows) architecture features of one locus (features.tsv, level fine) -> list of token segments split at GAP
    tokens_from_copies(copies) (start0, end, family, strand) of the copies of a run -> tokens (decision AR6)
    control_records(...)       planted POS- / NEG- cases in the record form of arch_planted.controls_table
CLI:  python code/module_order.py            self-test on planted token strings (no file)
      python code/module_order.py --tokens T.tsv --out O.tsv [--shuffles 199]     T: group, start0, end, name [, kind, strand]"""
import argparse, collections, csv, random, sys
import numpy as np

Token = collections.namedtuple('Token', 'kind name strand start0 end source_id parent n')
TH = dict(MA=2, MI=-2, GP=-1,          # match, mismatch, gap of the token alignment (prototype values, kept)
          N_SHUFFLE=199,               # order-null draws (P floor 0.005); the draws stop early at H_STOP null scores >= observed
          H_STOP=10,
          MIN_TOKENS=6,                # PROPOSAL: fewer tokens than this = NOT TESTED
          MIN_LABELS=3,                # PROPOSAL: a repeated block must hold >= 3 different labels among its aligned pairs to be called
          MIN_PAIRS=3,                 # PROPOSAL: aligned token pairs of the block
          ALPHA=0.01,                  # PROPOSAL: P of the order score for a call
          DOMINANT=0.40,               # a label holding >= this share of the tokens (the satellite between interruptions) keeps its positions in the null
          FREE_TRIES=50)
METHOD = 'order.self_alignment'
STRUCTURE = 'architecture_order_recurrence'
CRITERION = (f"self-alignment score of the token string above the composition-preserving order null (P <= {TH['ALPHA']}), aligned block with >= {TH['MIN_PAIRS']} "
             f"token pairs of >= {TH['MIN_LABELS']} labels; >= {TH['MIN_TOKENS']} tokens; a null that cannot change the order = not tested")


def label(t): return f'{t.kind}:{t.name}{t.strand}'


def collapse(tokens):
    """consecutive tokens with the same label -> one token; n = collapsed copies. Input order = genomic order"""
    out = []
    for t in sorted(tokens, key=lambda z: (z.start0, z.end)):
        if out and label(out[-1]) == label(t): out[-1] = out[-1]._replace(end=max(out[-1].end, t.end), n=out[-1].n + t.n)
        else: out.append(t)
    return out


def sw(x, MA=TH['MA'], MI=TH['MI'], GP=TH['GP']):
    """best local self-alignment of the list x off the main diagonal (upper triangle: copy 1 before copy 2): (score, index pairs)"""
    n = len(x); H = np.zeros((n + 1, n + 1)); P = np.zeros((n + 1, n + 1), np.int8)
    for i in range(1, n + 1):
        for j in range(i + 1, n + 1):
            d = H[i - 1, j - 1] + (MA if x[i - 1] == x[j - 1] else MI); u = H[i - 1, j] + GP; l = H[i, j - 1] + GP
            m = max(0, d, u, l); H[i, j] = m; P[i, j] = 0 if m == 0 else 1 if m == d else 2 if m == u else 3
    i, j = np.unravel_index(np.argmax(H), H.shape); best = H[i, j]; pairs = []
    while i > 0 and j > 0 and P[i, j]:
        if P[i, j] == 1: pairs.append((int(i) - 1, int(j) - 1)); i -= 1; j -= 1
        elif P[i, j] == 2: i -= 1
        else: j -= 1
    return float(best), pairs[::-1]


def encode(x):
    code = {}; return np.fromiter((code.setdefault(v, len(code)) for v in x), dtype=np.int64, count=len(x))


def sw_score(x, MA=TH['MA'], MI=TH['MI'], GP=TH['GP']):
    """the score of sw() without the traceback: one numpy row per token (the gap chain along a row is a running maximum)"""
    c = x if isinstance(x, np.ndarray) else encode(x); n = len(c)
    if n < 2: return 0.0
    prev = np.zeros(n + 1); best = 0.0; ramp = GP * np.arange(n + 1, dtype=float)
    for i in range(1, n):                                   # row i, columns j = i + 1 .. n
        j = np.arange(i + 1, n + 1)
        d = prev[j - 1] + np.where(c[j - 1] == c[i - 1], MA, MI); u = prev[j] + GP
        cell = np.maximum(0.0, np.maximum(d, u))
        row = np.maximum.accumulate(cell - ramp[j]) + ramp[j]          # H[i, j] = max over k <= j of cell[k] + GP * (j - k)
        cur = np.zeros(n + 1); cur[j] = row; prev = cur
        m = float(row.max())
        if m > best: best = m
    return best


def shuffled(x, rng, T=TH):
    """one draw of the order null: the same labels, the same number of each, another order.
    slot: a label holding >= DOMINANT of the tokens (the satellite between the interruptions) keeps its positions, the other labels are
          permuted among the other positions (the question is the order of the interruptions, not where the satellite is);
    free: all tokens permuted, draws with two equal neighbours rejected (a collapsed string never has them);
    free_adjacent_allowed: no such permutation found in FREE_TRIES tries."""
    cnt = collections.Counter(x); top, ntop = cnt.most_common(1)[0]
    if len(cnt) > 1 and ntop / len(x) >= T['DOMINANT']:
        pos = [i for i, v in enumerate(x) if v != top]; lab = [x[i] for i in pos]; rng.shuffle(lab); y = list(x)
        for i, v in zip(pos, lab): y[i] = v
        return y, 'slot'
    y = list(x)
    for _ in range(T['FREE_TRIES']):
        rng.shuffle(y)
        if all(a != b for a, b in zip(y, y[1:])): return y, 'free'
    return y, 'free_adjacent_allowed'


def order_recurrence(x, rng, T=TH, n_shuffle=None):
    """x = list of labels (already collapsed). Returns a dict; 'tested' False with a reason when the string is too short or the null
    cannot change the order. 'passed' = the criterion of this module (CRITERION)."""
    n_shuffle = n_shuffle or T['N_SHUFFLE']; n = len(x); nl = len(set(x))
    out = dict(tested=False, passed=False, n_tokens=n, n_labels=nl, score='', null_median='', p='', n_draws=0, null='', null_degenerate='', pairs=[], n_pairs=0, n_pair_labels=0,
               copy1='', copy2='', lost1='', lost2='', reason='')
    if n < T['MIN_TOKENS']: out['reason'] = f'{n} tokens < {T["MIN_TOKENS"]}'; return out
    if nl < 2: out['reason'] = 'one label: no order'; return out
    score, pairs = sw(x, T['MA'], T['MI'], T['GP']); c = encode(x); codes = {v: k for v, k in zip(x, c)}; h = 0; null = []; how = collections.Counter()
    for _ in range(n_shuffle):
        y, hw = shuffled(x, rng, T); how[hw] += 1; s = sw_score(np.array([codes[v] for v in y], dtype=np.int64), T['MA'], T['MI'], T['GP']); null.append(s); h += s >= score - 1e-12
        if h >= T['H_STOP']: break
    deg = all(abs(s - score) < 1e-12 for s in null)
    same = [(i, j) for i, j in pairs if x[i] == x[j]]; npl = len({x[i] for i, _ in same})
    out.update(score=score, null_median=float(np.median(null)), p=(1 + h) / (1 + len(null)), n_draws=len(null), null=how.most_common(1)[0][0], null_degenerate=int(deg), pairs=pairs, n_pairs=len(same), n_pair_labels=npl)
    if pairs:
        i0, i1, j0, j1 = pairs[0][0], pairs[-1][0], pairs[0][1], pairs[-1][1]
        out.update(copy1=(i0, i1), copy2=(j0, j1), lost1=(i1 - i0 + 1) - len(pairs), lost2=(j1 - j0 + 1) - len(pairs))
    if deg: out['reason'] = 'degenerate order null: no other order of these labels exists (e.g. one element alternating with the satellite); uninformative, not H0'; return out
    out['tested'] = True
    out['passed'] = bool(out['p'] <= T['ALPHA'] and len(same) >= T['MIN_PAIRS'] and npl >= T['MIN_LABELS'])
    if not out['passed']:
        out['reason'] = (f'P {out["p"]:.3f} > {T["ALPHA"]}' if out['p'] > T['ALPHA'] else f'aligned block: {len(same)} same-label pairs of {npl} labels (needs >= {T["MIN_PAIRS"]} pairs of >= {T["MIN_LABELS"]} labels)')
    return out


def slot_test(slot_seq, x, pairs, rng, n=200):
    """decisive DNA test of the prototype: is a token more like its aligned partner (same block position) than like copies of the same
    label elsewhere? slot_seq(k) -> DNA of token k with the tract after it. Returns (median identity aligned, median identity elsewhere, P, pairs used)"""
    import edlib
    ident = lambda a, b: 100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b), 1))
    al = dict(pairs); same = [(i, j) for i, j in pairs if x[i] == x[j]]; obs = [ident(slot_seq(i), slot_seq(j)) for i, j in same]
    if not obs: return float('nan'), float('nan'), float('nan'), 0
    mid = float(np.median(obs)); off = []; diffs = []
    for _ in range(n):
        cur = []
        for i, j in same:
            cand = [m for m in range(len(x)) if x[m] == x[i] and m not in (i, j) and al.get(m) != j and al.get(i) != m]
            if cand: cur.append(ident(slot_seq(i), slot_seq(rng.choice(cand))))
        if cur: off.extend(cur); diffs.append(float(np.median(cur)))
    p = (1 + sum(v >= mid for v in diffs)) / (len(diffs) + 1) if diffs else float('nan')
    return mid, (float(np.median(off)) if off else float('nan')), p, len(same)


# ------------------------------------------------------------------------------------------------ adapters
def tokens_from_features(rows, level='fine', gap_kinds=('GAP',)):
    """features.tsv rows of ONE locus (array_architecture.py) -> list of token segments. The string is cut at every assembly gap: tokens
    on the two sides of a gap are never aligned as neighbours (nothing is joined across N). Returns [[Token, ...], ...] (collapsed)."""
    segs = [[]]
    for r in sorted((r for r in rows if r.get('level', level) == level), key=lambda r: (int(r['start0']), int(r['end']))):
        if r['kind'] in gap_kinds:
            if segs[-1]: segs.append([])
            continue
        segs[-1].append(Token(r['kind'], r.get('sublabel') or r.get('label') or r['kind'], r.get('strand', '') if r.get('strand') in ('+', '-') else '', int(r['start0']), int(r['end']), r.get('feature_id', ''), r.get('locus_id', ''), 1))
    return [collapse(s) for s in segs if s]


def tokens_from_copies(copies, kind='family'):
    """(start0, end, family, strand, ...) of the confident copies of one run -> collapsed tokens (decision AR6: multi-family runs)"""
    return collapse([Token(kind, c[2], c[3] if c[3] in ('+', '-') else '', int(c[0]), int(c[1]), '', '', 1) for c in copies])


def measure_segments(segs, rng, T=TH):
    """order_recurrence on the longest gap-free segment of a locus (the others are counted, not tested); adds segment bookkeeping"""
    if not segs: return dict(order_recurrence([], rng, T), segments=0, tokens_all=0)
    best = max(segs, key=len); r = order_recurrence([label(t) for t in best], rng, T); r.update(segments=len(segs), tokens_all=sum(len(s) for s in segs), tokens=best)
    return r


# ------------------------------------------------------------------------------------------------ planted controls
def plant_module(rng, k, copies, loss, sat='SAT'):
    """POS-: a module of k different interruptions, each followed by the satellite, copied `copies` times; each member is lost with
    probability `loss` in a copy"""
    x = [sat]
    for _ in range(copies):
        for m in range(k):
            if rng.random() >= loss: x += [f'E{m + 1}', sat]
    return x


def plant_random_order(rng, k, copies, loss, sat='SAT'):
    """NEG-: the same composition as plant_module, interruptions in random order (independent insertions of k element families)"""
    x = plant_module(rng, k, copies, loss, sat); pos = [i for i, v in enumerate(x) if v != sat]; lab = [x[i] for i in pos]; rng.shuffle(lab)
    for i, v in zip(pos, lab): x[i] = v
    return x


def plant_same_family(rng, n, sat='SAT'):
    """NEG- (decision AR2 / AR4 hard negative): ONE element family inserted n times independently: two labels alternate"""
    return [sat] + [v for _ in range(n) for v in ('E1', sat)]


GRID = dict(k=(3, 5, 8), copies=(3, 4, 6, 10), loss=(0.0, 0.1, 0.25)); QUICK_GRID = dict(k=(3, 5), copies=(4, 6), loss=(0.0, 0.1))
DESIGN = dict(k_min=3, copies_min=4, loss_max=0.10)        # PROPOSAL: the stated range of the method (cells that decide its validation)
ORDER_ROLE = {'POS-copied-module-order': {METHOD: 'POS'}, 'NEG-same-composition-random-order': {METHOD: 'NEG'}, 'NEG-one-family-independent-insertions': {METHOD: 'NEG'}}


def control_records(reps=20, quick=False, seed=1, T=TH):
    """planted cases as records of arch_planted.controls_table: case, cell = (size, '', '', '', variant), call, design, role. size = block copies"""
    g = QUICK_GRID if quick else GRID; rng = random.Random(seed * 7919 + 11); REC = []
    def rec(case, n, variant, x, design, role):
        r = order_recurrence(x, rng, T); called = int(bool(r['tested'] and r['passed']))
        REC.append(dict(case=case, cell=(n, '', '', '', variant), val={METHOD: r['p'] if r['p'] != '' else float('nan')}, call={METHOD: called}, design=design, role=role, arch_class='', degenerate=r['null_degenerate'] or 0, extra=dict(tested=int(r['tested']))))
    for k in g['k']:
        for n in g['copies']:
            for loss in g['loss']:
                v = f'{k} interruption types per block, {int(loss * 100)} % of members lost'; ok = k >= DESIGN['k_min'] and n >= DESIGN['copies_min'] and loss <= DESIGN['loss_max']
                for _ in range(reps):
                    rec('POS-copied-module-order', n, v, plant_module(rng, k, n, loss), ok, 'POS'); rec('NEG-same-composition-random-order', n, v, plant_random_order(rng, k, n, loss), True, 'NEG')
    for n in sorted({k * c for k in g['k'] for c in g['copies']}):
        for _ in range(reps): rec('NEG-one-family-independent-insertions', n, 'one interruption family', plant_same_family(rng, n), True, 'NEG')
    return REC


# ------------------------------------------------------------------------------------------------ CLI
def selftest():
    rng = random.Random(3); T = TH
    for _ in range(60):                                                    # the numpy score equals the traceback score
        x = [rng.choice('ABCDEFG') for _ in range(rng.randint(2, 40))]; assert abs(sw(x)[0] - sw_score(x)) < 1e-9, x
    assert sw_score(['A']) == 0.0 and sw(['A', 'B', 'C'])[0] == 0.0
    t = [Token('TE', 'x', '+', 0, 10, '', '', 1), Token('TE', 'x', '+', 10, 25, '', '', 1), Token('SAT', 's', '', 25, 90, '', '', 1), Token('TE', 'x', '-', 90, 99, '', '', 1)]
    c = collapse(t); assert [label(z) for z in c] == ['TE:x+', 'SAT:s', 'TE:x-'] and c[0].n == 2 and c[0].end == 25
    r = order_recurrence(plant_module(rng, 5, 6, 0.0), rng); assert r['tested'] and r['passed'] and r['null'] == 'slot' and r['n_pair_labels'] >= 3, r          # POS-
    r = order_recurrence(plant_module(rng, 5, 6, 0.1), rng); assert r['tested'] and r['passed'], r                                                               # POS- with lost members
    r = order_recurrence(plant_same_family(rng, 20), rng); assert not r['tested'] and not r['passed'] and r['null_degenerate'] == 1 and 'degenerate' in r['reason'], r   # NEG- AR2 / AR4 hard negative
    assert not order_recurrence(['A', 'B', 'A'], rng)['tested'] and not order_recurrence(['A'] * 9, rng)['tested']
    calls = sum(order_recurrence(plant_random_order(rng, 5, 6, 0.0), rng)['passed'] for _ in range(40)); assert calls <= 2, calls                               # NEG- random order
    y, how = shuffled(list('ABCDEFABCDEF'), rng); assert how == 'free' and sorted(y) == sorted('ABCDEFABCDEF') and all(a != b for a, b in zip(y, y[1:]))
    feats = [dict(level='fine', kind='RUN_SAT', sublabel='S1', strand='+', start0=0, end=100), dict(level='fine', kind='TE', sublabel='T1', strand='-', start0=100, end=150), dict(level='fine', kind='GAP', sublabel='', strand='', start0=150, end=160),
             dict(level='fine', kind='RUN_SAT', sublabel='S1', strand='+', start0=160, end=200), dict(level='coarse', kind='RUN_SAT', sublabel='S1', strand='+', start0=0, end=200)]
    segs = tokens_from_features(feats); assert [len(s) for s in segs] == [2, 1] and label(segs[0][1]) == 'TE:T1-'                                                # nothing joined across the gap
    assert [label(z) for z in tokens_from_copies([(0, 10, 'F1', '+'), (10, 20, 'F1', '+'), (20, 30, 'F2', '-')])] == ['family:F1+', 'family:F2-']
    seqs = {k: ('ACGT' * 10 if k % 2 == 0 else 'TTGA' * 10) for k in range(12)}; x = list('ABABABABABAB')
    mid, off, p, n = slot_test(lambda k: seqs[k], x, [(0, 2), (1, 3), (2, 4)], rng, n=20); assert mid == 100.0 and n == 3
    REC = control_records(reps=4, quick=True, seed=2); pos = [r for r in REC if r['role'] == 'POS' and r['design']]; neg = [r for r in REC if r['role'] == 'NEG']
    assert sum(r['call'][METHOD] for r in pos) / len(pos) >= 0.8 and sum(r['call'][METHOD] for r in neg) / len(neg) <= 0.05, (sum(r['call'][METHOD] for r in pos), len(pos), sum(r['call'][METHOD] for r in neg), len(neg))
    assert control_records(reps=2, quick=True, seed=5)[3]['call'] == control_records(reps=2, quick=True, seed=5)[3]['call']                                     # deterministic
    print(f'module_order: self-test passed (planted strings; quick grid: POS- in range {sum(r["call"][METHOD] for r in pos)}/{len(pos)}, NEG- {sum(r["call"][METHOD] for r in neg)}/{len(neg)})')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--tokens'); ap.add_argument('--out'); ap.add_argument('--shuffles', type=int, default=TH['N_SHUFFLE']); ap.add_argument('--seed', type=int, default=3)
    a = ap.parse_args()
    if not a.tokens: return selftest()
    G = collections.defaultdict(list)
    for r in csv.DictReader(open(a.tokens, newline='', encoding='utf-8'), delimiter='\t'):
        G[r['group']].append(Token(r.get('kind') or 'token', r['name'], r.get('strand') or '', int(r['start0']), int(r['end']), '', r['group'], 1))
    cols = ['group', 'n_tokens', 'n_labels', 'tested', 'passed', 'score', 'null_median', 'p', 'n_draws', 'null', 'null_degenerate', 'n_pairs', 'n_pair_labels', 'copy1', 'copy2', 'lost1', 'lost2', 'reason']
    with (open(a.out, 'w', newline='', encoding='utf-8') if a.out else sys.stdout) as fh:
        w = csv.DictWriter(fh, cols, delimiter='\t', lineterminator='\n', extrasaction='ignore'); w.writeheader()
        for g in sorted(G):
            r = order_recurrence([label(t) for t in collapse(G[g])], random.Random(f'{a.seed}|{g}'), n_shuffle=a.shuffles); w.writerow(dict(r, group=g))


if __name__ == '__main__': main()
