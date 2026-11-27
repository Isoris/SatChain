#!/usr/bin/env python3
"""array_levels.py (2026-11-17, round 2): the nested LEVELS inside a satellite locus, strand-aware, and its composition as frequencies.

ANNOTATION LAYER on top of array_architecture.py: reads <dir>/loci.tsv and <dir>/features.tsv, writes level tables into the same <dir>.
Every locus is read along the + strand of its dominant satellite (a '-' locus is reverse-complemented: order reversed, strands flipped),
so strands are relative to the satellite and a unit string means the same thing on every chromosome.

LEVELS
  0 monomer copies        (03_monomer_copies.tsv; not rewritten)
  1 runs                  one family / subfamily, strand (+, -, or * = mixed when the minority strand holds >= MIXED_MIN of the bp).
                          A catalogue run whose confident copies are a string of DIFFERENT monomer classes (share of adjacent copy pairs
                          that repeat the same class on the same strand <= TILED_MAX, >= TILED_MIN_COPIES copies) is not a tandem block:
                          it is a unique segment that recurs once per unit and was tiled by step 03. It is kept, labelled 'tiled
                          segment', and moved to level 2 (it is a part of the spacer, not a satellite block).
  2 parts                 the ordered, oriented pieces between two runs: TE fragments (EDTA id + class), RTE LINE and ~6-kb insert
                          (BLAST hits), ncRNA genes, runs of other arrays, tiled segments, assembly gaps, unannotated stretches
                          >= MIN_UNANN bp.
  3 composite unit        from one anchor run to the next (anchor = run of the dominant family; when a locus has no tandem run at all,
                          the most frequent tiled segment). Its grammar = the ordered string of level-1 and level-2 tokens,
                          e.g. `MacSat03.V1+ | TE_00003409- RTE- TE_00003409- TE_00004794+`.
  4 unit types            unit strings clustered (token edit distance / longer length, average linkage, cut TYPE_CUT); T1 = most
                          frequent. Order of the types along the locus, lag match shares, second-order period (units of units) when
                          the type sequence repeats at a lag >= 2 (match >= ORDER_MIN) but not at lag 1.
  5 class + subtype       letter of array_architecture.py unchanged; subtype added:
                            mb  multi-block unit: >= 2 different TANDEM satellite families in a fixed order in >= MB_MIN of the units
                            lu  long-unit tandem repeat: no tandem run at all; the composite unit itself is the repeated monomer
                            te  one satellite block + a spacer carrying TE / RTE / insert parts
                            sp  one satellite block + an unannotated spacer
                            rs  (class I) recurrent spacer with irregular block lengths;  irr (class I) no recurrent spacer
COMPOSITION AS FREQUENCY (per locus and per unit type)
  frequency of a part type = occurrences per unit; carrying share = share of units with it at least once. CORE = part types carried
  by >= CORE_MIN of the units, written in the order of the modal unit string; accessory = the rest. Core conservation = share of units
  whose string reduced to the core tokens equals the core string. bp composition = share of the locus bp and of the unit bp (median,
  IQR) per part type. PERIOD: for the start positions x of a part type, strength R(P) = |mean exp(2 pi i x / P)| over a grid of periods;
  core period = the peak of R inside the band of largest P with R >= 0.9 max R; null = the same number of starts placed at random in the locus (N draws, z score).
  A part type belongs to the unit when its offset from the anchor start is constant (median, IQR) and its R at the anchor period is high.
PROFILE PARTS (optional, <dir>/profile_parts.tsv of array_profiles.py; MEASURED or PREDICTED, never annotation): an unannotated stretch
is replaced by its de novo type pieces (U01, U02 ...; 'unannot' when the type is below resolution), and every deviation feature that no
annotated part explains (dev:CpG-high, dev:period-lost ...) enters the grammar as a part of its own. Core / accessory frequencies then
include them. `unannotated_bp_before` / `untyped_bp_after` say how much of the locus was unannotated and how much is still untyped.
NULL for the grammar: the parts of a locus are shuffled among its units (unit sizes kept); z of the mean pairwise edit distance.
usage: python -E -P array_levels.py <architecture dir> [--perm 200]
"""
import sys, os, csv, argparse, collections, math, random, datetime, itertools
import numpy as np
csv.field_size_limit(1 << 30)
TH = dict(MIXED_MIN=0.25, TILED_MAX=0.34, TILED_MIN_COPIES=3, HOR_MIN_PASSES=1.5, MIN_UNANN=500, TYPE_CUT=0.34, CORE_MIN=0.80, MB_MIN=0.5, ORDER_MIN=0.8, MIN_UNITS=4, PERIOD_MIN_N=4, PERIOD_MIN_R=0.5)
SWEEP = dict(CORE_MIN=(0.6, 0.7, 0.8, 0.9, 0.95), TYPE_CUT=(0.2, 0.34, 0.5), TILED_MAX=(0.2, 0.34, 0.5))
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def wr(path, rows, cols=None):
    if cols is None:                                                    # union of the keys, in order of first appearance (rows may differ)
        cols = []
        for r in rows:
            for k in r:
                if k not in cols: cols.append(k)
        cols = cols or ['empty']
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in rows: w.writerow([r.get(c, '') for c in cols])
def flip(s): return {'+': '-', '-': '+'}.get(s, s)
def det(f): return dict(x.split('=', 1) for x in f['detail'].split(';') if '=' in x)
def fnum(x, d=None):
    try: return float(x)
    except (TypeError, ValueError): return d
def lev(a, b):
    if a == b: return 0
    pr = list(range(len(b) + 1))
    for i, x in enumerate(a, 1):
        cu = [i]
        for j, y in enumerate(b, 1): cu.append(min(pr[j] + 1, cu[-1] + 1, pr[j - 1] + (x != y)))
        pr = cu
    return pr[-1]
def ndist(a, b): return lev(a, b) / max(1, len(a), len(b))
def iqr(v): return (float(np.percentile(v, 25)), float(np.percentile(v, 75))) if len(v) else (0.0, 0.0)


NOSTRAND = ('GAP', 'UNANN', 'DEV', 'UTYPE')


def load_parts(D):
    """profile parts per (genome, locus) or {} when array_profiles.py has not been run"""
    p = os.path.join(D, 'profile_parts.tsv'); out = collections.defaultdict(list)
    if os.path.exists(p):
        for r in rd(p): out[(r['genome'], r['locus_id'])].append(r)
    return out


def add_extras(items, extra, T):
    ut = sorted(((int(e['start0']), int(e['end']), e) for e in extra if e['kind'] == 'UTYPE'), key=lambda z: z[0]); out = []
    for x in items:
        if x['kind'] != 'UNANN': out.append(x); continue
        ov = [(max(a, x['a']), min(b, x['b']), e) for a, b, e in ut if a < x['b'] and b > x['a']]
        if not ov: out.append(x); continue
        for a, b, e in ov:
            typed = e['name'] != 'unannot'
            y = dict(kind='UTYPE' if typed else 'UNANN', name=e['name'], cls=e['feature_class'] if typed else 'unannotated stretch (' + e['feature_class'] + ')', a=a, b=b, s='.')
            if 'int' in x: y['int'] = x['int']
            out.append(y)
    for e in extra:
        if e['kind'] == 'DEV' and e.get('in_grammar') == '1': out.append(dict(kind='DEV', name=e['name'], cls=e['feature_class'], a=int(e['start0']), b=int(e['end']), s='.'))
    out.sort(key=lambda x: (x['a'], 0 if x['kind'] in ('RUN', 'GENE') else 1, x['b']))
    return out


def build_items(feats, T, extra=()):
    """feature rows of one locus (chromosome order) -> items with kind / token; runs reclassified (tiled segment, mixed strand)"""
    items = []; cur = None
    def tiled(d, copies):                                                # one pass over different families = a unique segment tiled by step 03
        ts = fnum(d.get('tandem_share')); nf = fnum(d.get('n_classes'), 1.0) or 1.0
        return ts is not None and copies >= T['TILED_MIN_COPIES'] and ts <= T['TILED_MAX'] and copies / nf < T['HOR_MIN_PASSES']
    def hor(d, copies):                                                  # the same string of families repeated: a tandem run of a higher-order unit
        ts = fnum(d.get('tandem_share')); nf = fnum(d.get('n_classes'), 1.0) or 1.0
        return ts is not None and copies >= T['TILED_MIN_COPIES'] and ts <= T['TILED_MAX'] and copies / nf >= T['HOR_MIN_PASSES']
    for f in feats:
        a, b = int(f['start0']), int(f['end']); k = f['kind']
        if k in ('RUN_SAT', 'RUN_GENE'):
            if cur: close_int(items, cur, T); cur = None
            d = det(f); mn = fnum(f['minority_strand_share'], 0.0); st = '*' if (mn >= T['MIXED_MIN'] and f['strand'] in '+-') else f['strand']
            copies = int(fnum(d.get('copies'), 0))
            if k == 'RUN_SAT' and tiled(d, copies): items.append(dict(kind='SEG', name=f['sublabel'], cls='tiled segment (non-tandem tiling of ' + str(d.get('n_classes', '?')) + ' monomer classes)', a=a, b=b, s=f['strand'], run=f, fam=f['sublabel']))
            else: items.append(dict(kind='GENE' if k == 'RUN_GENE' else 'RUN', name=f['label'], cls='gene-array run' if k == 'RUN_GENE' else ('tandem run of a higher-order unit (' + str(d.get('n_classes')) + ' families per unit)' if hor(d, copies) else 'satellite run'),
                                    a=a, b=b, s=st, run=f, fam=f['sublabel'], hor=int(k == 'RUN_SAT' and hor(d, copies))))
        elif k == 'INT':
            if cur: close_int(items, cur, T)
            cur = dict(a=a, b=b, parts=[], cls=f['label'])
        elif f['level'] == 'fine' and cur is not None:
            if k == 'TE': cur['parts'].append(dict(kind='TE', name=f['sublabel'] or f['label'], cls=f['label'], a=a, b=b, s=f['strand']))
            elif k == 'RTE': cur['parts'].append(dict(kind='RTE', name='RTE', cls='RTE LINE (BLAST hit)', a=a, b=b, s=f['strand']))
            elif k == 'INS': cur['parts'].append(dict(kind='INS', name='insert', cls='~6-kb insert (BLAST hit)', a=a, b=b, s=f['strand']))
            elif k == 'NCRNA': cur['parts'].append(dict(kind='NCRNA', name='gene:' + f['label'], cls='ncRNA gene', a=a, b=b, s=f['strand']))
            elif k == 'GAP': cur['parts'].append(dict(kind='GAP', name='GAP', cls='assembly gap', a=a, b=b, s='.'))
            elif k == 'SATN':
                d = det(f); copies = int(fnum(d.get('copies'), 0)); mn = fnum(d.get('minority'), 0.0)
                if tiled(d, copies): cur['parts'].append(dict(kind='SEG', name=f['sublabel'], cls='tiled segment (run of another array)', a=a, b=b, s=f['strand'], fam=f['sublabel']))
                else: cur['parts'].append(dict(kind='SATN', name='sat:' + f['label'], cls='satellite run of another array', a=a, b=b, s='*' if mn >= T['MIXED_MIN'] else f['strand'], fam=f['sublabel']))
    if cur: close_int(items, cur, T)
    if extra: items = add_extras(items, extra, T)
    for x in items:
        x['tok'] = ('seg:' + x['name'] if x['kind'] == 'SEG' else x['name']) + ('' if x['kind'] in NOSTRAND else x['s'])
    return items


def close_int(items, cur, T):
    parts = sorted(cur['parts'], key=lambda p: (p['a'], p['b'])); pos = cur['a']; out = []
    for p in parts:
        if p['a'] - pos >= T['MIN_UNANN']: out.append(dict(kind='UNANN', name='unannot', cls='unannotated stretch', a=pos, b=p['a'], s='.'))
        out.append(p); pos = max(pos, p['b'])
    if cur['b'] - pos >= T['MIN_UNANN'] or (not parts and cur['b'] > cur['a']): out.append(dict(kind='UNANN', name='unannot', cls='unannotated stretch', a=pos, b=cur['b'], s='.'))
    for p in out: p['int'] = (cur['a'], cur['b'])
    items.extend(out)


def orient(items, major, lo, hi):
    """read along the + strand of the dominant satellite; x = distance from the start of the reading"""
    out = []
    for x in (reversed(items) if major == '-' else items):
        y = dict(x); y['rs'] = flip(x['s']) if major == '-' else x['s']; y['x'] = (hi - x['b']) if major == '-' else (x['a'] - lo); y['bp'] = x['b'] - x['a']
        y['tok'] = ('seg:' + x['name'] if x['kind'] == 'SEG' else x['name']) + ('' if x['kind'] in NOSTRAND else y['rs']); out.append(y)
    return out


def units_of(it):
    """anchor = dominant family among tandem runs (bp); else the most frequent tiled segment. unit = anchor .. next anchor"""
    fam = collections.Counter(); n = collections.Counter()
    for x in it:
        if x['kind'] in ('RUN', 'GENE'): fam[x['fam']] += x['bp']
    mode = 'run'
    if fam: anchor = fam.most_common(1)[0][0]; isa = lambda x: x['kind'] in ('RUN', 'GENE') and x['fam'] == anchor
    else:
        for x in it:
            if x['kind'] == 'SEG': n[x['tok']] += 1; fam[x['tok']] += x['bp']
        if not n: return None, 'none', []
        anchor = sorted(n, key=lambda k: (-n[k], -fam[k], k))[0]; isa = lambda x: x['kind'] == 'SEG' and x['tok'] == anchor; mode = 'tiled segment'
    idx = [i for i, x in enumerate(it) if isa(x)]; U = []
    for a, b in zip(idx, idx[1:]):
        its = it[a:b]; U.append(dict(items=its, x0=its[0]['x'], bp=it[b]['x'] - its[0]['x'], gap=any(x['kind'] == 'GAP' for x in its)))
    return anchor, mode, U


GEOM_TOL = 0.25


def geometry_key(u):
    """geometry of a unit = its ordered tokens (strand relative to the satellite) with the length of every part in bins of GEOM_TOL
    (two parts are in the same bin when their lengths differ by less than about 25 %); the length of the satellite blocks is left out,
    because it is the part that varies"""
    return tuple((x['tok'], 'run' if x['kind'] in ('RUN', 'GENE') else int(round(math.log(max(x['bp'], 1)) / math.log(1 + GEOM_TOL)))) for x in u['items'])


def geometry_types(units):
    """g1, g2 ... by frequency; returns per-unit label ('' for gap units) and {label: (key, n)}"""
    cnt = collections.Counter(geometry_key(u) for u in units if not u['gap']); order = sorted(cnt.items(), key=lambda z: (-z[1], str(z[0]))); name = {k: 'g%d' % (i + 1) for i, (k, _) in enumerate(order)}
    return [('' if u['gap'] else name[geometry_key(u)]) for u in units], {name[k]: (k, n) for k, n in order}


def geometry_text(key):
    return ' '.join(t if b == 'run' else '%s[~%s bp]' % (t, format(int(round((1 + GEOM_TOL) ** b)), ',')) for t, b in key)


def ustring(u):
    s = []
    for x in u['items']: s.append(('| ' if x['kind'] in ('RUN', 'GENE') and s else '') + x['tok'] + (' |' if x['kind'] in ('RUN', 'GENE') else ''))
    return ' '.join(s).replace('| |', '|').strip()


def cluster(strings, cut):
    """distinct token lists -> cluster id per string (average linkage on normalised edit distance)"""
    keys = sorted(set(strings));
    if len(keys) == 1: return {keys[0]: 1}
    from scipy.cluster.hierarchy import linkage, fcluster
    d = [ndist(a, b) for a, b in itertools.combinations(keys, 2)]
    lab = fcluster(linkage(np.array(d), 'average'), cut, 'distance'); return dict(zip(keys, lab))


def rstrength(x, grid):
    x = np.asarray(x, dtype=float)[:, None]; return np.abs(np.exp(2j * np.pi * x / grid[None, :]).mean(axis=0))


def period(xs, span, rng, nperm):
    """core period of start positions: largest P with R >= 0.9 max; z against random positions"""
    if len(xs) < TH['PERIOD_MIN_N'] or span <= 0: return None
    xs = np.asarray(sorted(xs), dtype=float); d = np.diff(xs); lo = max(200.0, float(np.min(d[d > 0])) * 0.5 if (d > 0).any() else 200.0); hi = max(lo * 1.5, (xs[-1] - xs[0]) / 2.0)
    grid = np.exp(np.linspace(math.log(lo), math.log(hi), 400)); R = rstrength(xs, grid); mx = float(R.max()); ok = R >= 0.9 * mx; j = int(np.max(np.nonzero(ok)[0])); i0 = j
    while i0 > 0 and ok[i0 - 1]: i0 -= 1                               # 2026-11-17 fix: the peak inside the last band above the cut (the upper edge of the band was biased high by up to 1 / 4N)
    i = i0 + int(np.argmax(R[i0:j + 1])); P = float(grid[i])
    null = [float(rstrength(np.sort(np.array([rng.uniform(xs[0], xs[-1]) for _ in xs])), grid).max()) for _ in range(min(nperm, 40))]
    return dict(P=P, R=float(R[i]), z=(float(R[i]) - float(np.mean(null))) / (float(np.std(null)) or 1.0), null=float(np.mean(null)), med_step=float(np.median(d)))


def analyse(m, feats, T, rng, nperm, full=True, extra=()):
    lo, hi = int(m['start0']), int(m['end']); raw = build_items(feats, T, extra); it = orient(raw, m['strand_major'], lo, hi)
    anchor, mode, U = units_of(it); good = [u for u in U if not u['gap']]
    res = dict(items=it, anchor=anchor, mode=mode, units=U, good=good)
    for u in U: u['toks'] = tuple(x['tok'] for x in u['items']); u['str'] = ustring(u); u['type'] = 'gap'
    # level 4: types
    if good:
        cl = cluster([u['toks'] for u in good], T['TYPE_CUT']); cnt = collections.Counter(cl[u['toks']] for u in good); order = {c: i + 1 for i, (c, _) in enumerate(sorted(cnt.items(), key=lambda z: (-z[1], z[0])))}
        for u in U: u['type'] = ('T%d' % order[cl[u['toks']]]) if (not u['gap'] and u['toks'] in cl) else 'gap'
    types = collections.defaultdict(list)
    for u in good: types[u['type']].append(u)
    res['types'] = types
    # grammar conservation
    strs = [u['toks'] for u in good]; sc = collections.Counter(strs); res['modal'] = sc.most_common(1)[0][0] if sc else (); res['modal_share'] = sc.most_common(1)[0][1] / len(strs) if strs else 0.0
    res['n_strings'] = len(sc); res['modal_type_share'] = max((len(v) for v in types.values()), default=0) / len(good) if good else 0.0
    def meand(S):
        if len(S) < 2: return 0.0
        pairs = list(itertools.combinations(range(len(S)), 2))
        if len(pairs) > 1500: pairs = rng.sample(pairs, 1500)
        memo = {}; tot = 0.0
        for i, j in pairs:
            k = (S[i], S[j]) if S[i] <= S[j] else (S[j], S[i])
            if k not in memo: memo[k] = ndist(*k)
            tot += memo[k]
        return tot / len(pairs)
    res['edit'] = meand(strs); res['edit_null'] = ''; res['edit_z'] = ''; res['core_null'] = ''
    # frequency composition and core
    def comp(us):
        n = len(us); occ = collections.Counter(); car = collections.Counter(); bp = collections.defaultdict(list); meta = {}; off = collections.defaultdict(list)
        for u in us:
            c = collections.Counter(); b = collections.Counter()
            for x in u['items']: c[x['tok']] += 1; b[x['tok']] += x['bp']; meta[x['tok']] = x; off[x['tok']].append(x['x'] - u['x0'])
            for k, v in c.items(): occ[k] += v; car[k] += 1
            for k in b: bp[k].append(b[k] / max(1, u['bp']))
        return n, occ, car, bp, meta, off
    def core_of(us, cmin):
        n, occ, car, bp, meta, off = comp(us)
        if not n: return (), 0.0, 0
        mult = {k: max(1, int(round(float(np.median([sum(1 for x in u['items'] if x['tok'] == k) for u in us if any(x['tok'] == k for x in u['items'])]))))) for k in car if car[k] / n >= cmin}
        def red(toks):
            left = dict(mult); out = []
            for t in toks:
                if left.get(t, 0) > 0: out.append(t); left[t] -= 1
            return tuple(out)
        rc_ = collections.Counter(red(u['toks']) for u in us); core, k = rc_.most_common(1)[0]; return core, k / n, len(mult)
    res['comp'] = comp(good); res['core'], res['core_cons'], res['core_ntypes'] = core_of(good, T['CORE_MIN']) if good else ((), 0.0, 0)
    res['core_by_type'] = {t: core_of(v, T['CORE_MIN']) for t, v in types.items()}; res['core_of'] = core_of
    if full and len(good) >= T['MIN_UNITS']:
        nd = []; nc = []
        for _ in range(nperm):
            pool = [x for u in good for x in u['items'][1:]]; rng.shuffle(pool); S = []; fake = []; i = 0
            for u in good: k = len(u['items']) - 1; its = [u['items'][0]] + pool[i:i + k]; i += k; S.append(tuple(x['tok'] for x in its)); fake.append(dict(items=its, toks=S[-1], bp=u['bp'], x0=u['x0']))
            nd.append(meand(S)); nc.append(core_of(fake, T['CORE_MIN'])[1])
        res['edit_null'] = float(np.mean(nd)); res['edit_z'] = (res['edit'] - float(np.mean(nd))) / (float(np.std(nd)) or 1.0); res['core_null'] = float(np.mean(nc))
    # order of the types
    seq = [u['type'] for u in U]; res['seq'] = seq; g = [t for t in seq if t != 'gap']; lag = {}
    for L in range(1, 7):
        pr = [(seq[i], seq[i + L]) for i in range(len(seq) - L) if 'gap' not in (seq[i], seq[i + L])]; lag[L] = sum(a == b for a, b in pr) / len(pr) if pr else None
    res['lag'] = lag; res['p2'] = ''; res['p2_p'] = ''
    if len(set(g)) > 1 and lag[1] is not None and lag[1] < 0.5:
        best = [(L, v) for L, v in lag.items() if L >= 2 and v is not None and v >= T['ORDER_MIN'] and len(g) >= 3 * L]
        if best:
            L, v = best[0]; cntn = 0
            for _ in range(nperm):
                sh = g[:]; rng.shuffle(sh); pr = [(sh[i], sh[i + L]) for i in range(len(sh) - L)]; cntn += (sum(a == b for a, b in pr) / len(pr)) >= v
            res['p2'] = L; res['p2_p'] = (1 + cntn) / (nperm + 1)
    runs_fseq = collections.Counter(tuple(x['tok'] for x in u['items'] if x['kind'] in ('RUN', 'GENE')) for u in good)
    res['runseq'] = runs_fseq.most_common(1)[0] if runs_fseq else ((), 0)
    return res


def subtype(m, r, T):
    cl = m['arch_class']; n = len(r['good'])
    if r['mode'] == 'tiled segment' and n >= T['MIN_UNITS']: return 'lu', 'long-unit tandem repeat (no tandem run; the composite unit is the monomer)'
    rs, k = r['runseq']; fams = {t.rstrip('+-*.') for t in rs}
    if n >= T['MIN_UNITS'] and len(fams) >= 2 and k / n >= T['MB_MIN']: return 'mb', 'multi-block unit (two or more tandem satellite families in a fixed order)'
    if cl == 'I': return ('rs', 'recurrent spacer, irregular block lengths') if m['recurrent_spacer'] == '1' else ('irr', 'no recurrent spacer')
    if cl == 'P':
        kinds = {x['kind'] for u in r['good'] for x in u['items'] if x['tok'] in r['core']}
        return ('te', 'one satellite block + spacer with TE / RTE / insert parts') if kinds & {'TE', 'RTE', 'INS'} else ('sp', 'one satellite block + unannotated or segment spacer')
    return '', ''


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('dir'); ap.add_argument('--perm', type=int, default=200); ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args(); D = a.dir; rng = random.Random(a.seed)
    LOC = rd(os.path.join(D, 'loci.tsv')); FE = collections.defaultdict(list); cenflag = {(m['genome'], m['locus_id']): m['candidate_centromere_array'] for m in LOC}
    for f in rd(os.path.join(D, 'features.tsv')): FE[(f['genome'], f['locus_id'])].append(f)
    for v in FE.values(): v.sort(key=lambda f: int(f['order']))
    L1, L2, L3, L4, L4o, L5, FQ, PER, CORES = [], [], [], [], [], [], [], [], []
    RES = {}; EX = load_parts(D); print('profile parts:', sum(len(v) for v in EX.values()), 'for', len(EX), 'loci' if EX else '(array_profiles.py not run: annotation-only grammar)', flush=True)
    for m in LOC:
        k = (m['genome'], m['locus_id']); r = analyse(m, FE[k], TH, rng, a.perm, extra=EX.get(k, ())); RES[k] = r; r0 = build_items(FE[k], TH); G, lid, c = m['genome'], m['locus_id'], m['chrom']; span = int(m['span_bp']); base = dict(genome=G, locus_id=lid, chrom=c, arch_class=m['arch_class'])
        st, stn = subtype(m, r, TH); r['subtype'] = st
        ui = {}
        for n, u in enumerate(r['units'], 1):
            for x in u['items']: ui[id(x)] = (n, u['type'] if 'type' in u else '')
        for i, x in enumerate(r['items'], 1):
            row = dict(base, order_in_reading=i, kind=x['kind'], name=x['name'], feature_class=x['cls'], token=x['tok'], start0=x['a'], end=x['b'], bp=x['bp'], strand_on_chromosome=x['s'], strand_relative_to_satellite=x['rs'],
                       position_in_reading_bp=x['x'], unit_index=ui.get(id(x), ('', ''))[0], unit_type=ui.get(id(x), ('', ''))[1])
            if x['kind'] in ('RUN', 'GENE') or (x['kind'] == 'SEG' and 'run' in x):
                d = det(x['run']); L1.append(dict(row, level1_call=('tandem run of a higher-order unit' if x.get('hor') else {'RUN': 'tandem satellite run', 'GENE': 'gene-array run', 'SEG': 'tiled segment, not tandem (moved to level 2)'}[x['kind']]), family=x['fam'], subfamily=x['run']['label'], letter=d.get('letter', ''),
                                                 copies=d.get('copies', ''), tandem_share=d.get('tandem_share', ''), n_monomer_classes=d.get('n_classes', ''), minority_strand_share=x['run']['minority_strand_share'], is_anchor=int(x['kind'] != 'SEG' and x['fam'] == r['anchor'])))
            if x['kind'] not in ('RUN', 'GENE'): L2.append(dict(row, interruption=f"{x['int'][0]}-{x['int'][1]}" if 'int' in x else 'run slot'))
        for n, u in enumerate(r['units'], 1):
            L3.append(dict(base, unit_index=n, unit_type=u['type'] if 'type' in u else '', position_in_reading_bp=u['x0'], unit_bp=u['bp'], n_items=len(u['items']), n_parts=sum(1 for x in u['items'] if x['kind'] not in ('RUN', 'GENE')),
                           n_tandem_runs=sum(1 for x in u['items'] if x['kind'] in ('RUN', 'GENE')), has_gap=int(u['gap']), has_RTE=int(any(x['kind'] == 'RTE' for x in u['items'])), has_insert=int(any(x['kind'] == 'INS' for x in u['items'])),
                           is_modal_string=int(u['toks'] == r['modal']), edit_distance_to_modal=round(ndist(u['toks'], r['modal']), 3) if r['modal'] else '', grammar=u['str']))
        good = r['good']; ng = len(good)
        for t, us in sorted(r['types'].items(), key=lambda z: int(z[0][1:])):
            sc = collections.Counter(u['str'] for u in us); core, cons, nct = r['core_by_type'][t]; ub = [u['bp'] for u in us]
            L4.append(dict(base, unit_type=t, n_units=len(us), share_of_units=round(len(us) / ng, 3), unit_bp_median=int(np.median(ub)), unit_bp_IQR='%d-%d' % iqr(ub), n_distinct_strings=len(sc), modal_string=sc.most_common(1)[0][0],
                           modal_string_share=round(sc.most_common(1)[0][1] / len(us), 3), core_string=' '.join(core), core_conservation=round(cons, 3), units_with_RTE=sum(any(x['kind'] == 'RTE' for x in u['items']) for u in us),
                           units_with_insert=sum(any(x['kind'] == 'INS' for x in u['items']) for u in us), tandem_run_families=';'.join(sorted({x['fam'] for u in us for x in u['items'] if x['kind'] in ('RUN', 'GENE')}))))
        seq = r['seq']; rl = [len(list(g)) for kk, g in itertools.groupby(seq) if kk != 'gap']
        L4o.append(dict(base, n_units=len(seq), n_types=len(r['types']), type_sequence=' '.join(seq), longest_same_type_stretch=max(rl) if rl else 0, **{f'match_lag{L}': ('' if v is None else round(v, 3)) for L, v in r['lag'].items()},
                        second_order_period_units=r['p2'], second_order_p=r['p2_p']))
        # frequency composition
        n, occ, car, bpu, meta, off = r['comp']; tot_bp = collections.Counter()
        for x in r['items']: tot_bp[x['tok']] += x['bp']
        ax = [u['x0'] for u in r['units']] + ([r['units'][-1]['x0'] + r['units'][-1]['bp']] if r['units'] else []); pa = period(ax, span, rng, a.perm) if ax else None
        for tok in sorted(set(tot_bp) | set(occ), key=lambda t: -tot_bp[t]):
            x = meta.get(tok) or next(y for y in r['items'] if y['tok'] == tok); v = bpu.get(tok, []); o = off.get(tok, []); q = iqr(v); oq = iqr(o)
            xs = [y['x'] for y in r['items'] if y['tok'] == tok]; pp = period(xs, span, rng, a.perm)
            ra = float(rstrength(xs, np.array([pa['P']]))[0]) if (pa and len(xs) >= TH['PERIOD_MIN_N']) else ''
            FQ.append(dict(base, part=tok, kind=x['kind'], feature_class=x['cls'], strand_relative_to_satellite=x['rs'], occurrences_in_locus=sum(1 for y in r['items'] if y['tok'] == tok), n_units=n, occurrences_per_unit=round(occ[tok] / n, 3) if n else '',
                           share_of_units_carrying=round(car[tok] / n, 3) if n else '', core_or_accessory=('core' if n and car[tok] / n >= TH['CORE_MIN'] else 'accessory') if n else '', bp_in_locus=tot_bp[tok], share_of_locus_bp=round(tot_bp[tok] / span, 4),
                           share_of_unit_bp_median=round(float(np.median(v)), 4) if v else '', share_of_unit_bp_IQR=('%.3f-%.3f' % q) if v else '', offset_from_unit_start_median_bp=int(np.median(o)) if o else '', offset_IQR_bp=('%d-%d' % oq) if o else '',
                           own_period_bp=int(pp['P']) if pp else '', own_period_strength_R=round(pp['R'], 3) if pp else '', own_period_null_R=round(pp['null'], 3) if pp else '', own_period_z=round(pp['z'], 2) if pp else '',
                           median_step_bp=int(pp['med_step']) if pp else '', strength_R_at_unit_period=round(ra, 3) if ra != '' else '',
                           same_unit=('yes' if (o and n and car[tok] / n >= TH['CORE_MIN'] and (oq[1] - oq[0]) <= 0.25 * max(1.0, float(np.median([u['bp'] for u in good])))) else 'no') if n else ''))
        cov = sum(tot_bp.values()); PER.append(dict(base, anchor=r['anchor'] or '', n_unit_starts=len(ax), unit_period_bp=int(pa['P']) if pa else '', unit_period_strength_R=round(pa['R'], 3) if pa else '', null_R=round(pa['null'], 3) if pa else '',
                                                    z=round(pa['z'], 2) if pa else '', median_unit_bp=int(np.median([u['bp'] for u in good])) if good else '', periodic=int(bool(pa) and pa['R'] >= TH['PERIOD_MIN_R'] and pa['z'] >= 3)))
        ub = [u['bp'] for u in good]; ncore_run = sum(1 for t in r['core'] if any(x['tok'] == t and x['kind'] in ('RUN', 'GENE') for x in r['items']))
        L5.append(dict(base, class_name=m['class_name'], subtype=st, class_subtype=m['arch_class'] + ('.' + st if st else ''), subtype_name=stn, candidate_centromere_array=m['candidate_centromere_array'], margin=m['margin'], borderline=m['borderline'],
                       span_bp=span, dominant_family=m['dominant_family'], unit_anchor=r['anchor'] or '', anchor_kind=r['mode'],
                       L1_tandem_runs=sum(1 for x in r['items'] if x['kind'] in ('RUN', 'GENE')), L1_tiled_segments=sum(1 for x in r['items'] if x['kind'] == 'SEG'), L1_mixed_strand_runs=sum(1 for x in r['items'] if x['kind'] == 'RUN' and x['s'] == '*'), L1_higher_order_runs=sum(1 for x in r['items'] if x.get('hor')),
                       L1_run_families=len({x['fam'] for x in r['items'] if x['kind'] in ('RUN', 'GENE')}), unannotated_bp_before=sum(x['b'] - x['a'] for x in r0 if x['kind'] == 'UNANN'),
                       untyped_bp_after=sum(x['bp'] for x in r['items'] if x['kind'] == 'UNANN'), denovo_typed_bp=sum(x['bp'] for x in r['items'] if x['kind'] == 'UTYPE'),
                       deviation_parts_in_grammar=sum(1 for x in r['items'] if x['kind'] == 'DEV'), L2_parts=sum(1 for x in r['items'] if x['kind'] not in ('RUN', 'GENE')), L2_part_types=len({x['tok'] for x in r['items'] if x['kind'] not in ('RUN', 'GENE')}),
                       L2_parts_per_unit_median=float(np.median([sum(1 for x in u['items'] if x['kind'] not in ('RUN', 'GENE')) for u in good])) if good else '', L3_units=len(r['units']), L3_units_without_gap=ng,
                       L3_unit_bp_median=int(np.median(ub)) if ub else '', L3_unit_bp_IQR=('%d-%d' % iqr(ub)) if ub else '', period_unit_regularity=m['unit_regularity'], period_interruption_regularity=m['interruption_regularity'],
                       same_sequence_share=m['same_sequence_share'], L3_distinct_strings=r['n_strings'], grammar_modal_string_share=round(r['modal_share'], 3), grammar_mean_edit_distance=round(r['edit'], 3),
                       grammar_null_edit_distance=round(r['edit_null'], 3) if r['edit_null'] != '' else '', grammar_z=round(r['edit_z'], 2) if r['edit_z'] != '' else '', L4_unit_types=len(r['types']), L4_modal_type_share=round(r['modal_type_share'], 3),
                       L4_type_sequence=' '.join(r['seq']) if len(r['seq']) <= 70 else ' '.join(r['seq'][:70]) + ' ...', L4_second_order_period_units=r['p2'], core_string=' '.join(r['core']), core_part_types=r['core_ntypes'], core_tokens=len(r['core']),
                       core_conservation=round(r['core_cons'], 3), core_conservation_null=round(r['core_null'], 3) if r['core_null'] != '' else '', modal_unit_string=' '.join(r['modal']),
                       modal_run_sequence=' '.join(r['runseq'][0]), modal_run_sequence_share=round(r['runseq'][1] / ng, 3) if ng else '', unit_period_bp=PER[-1]['unit_period_bp'], unit_period_strength_R=PER[-1]['unit_period_strength_R'], unit_period_z=PER[-1]['z']))
    wr(os.path.join(D, 'level1_runs.tsv'), L1); wr(os.path.join(D, 'level2_parts.tsv'), L2); wr(os.path.join(D, 'level3_units.tsv'), L3); wr(os.path.join(D, 'level4_unit_types.tsv'), L4); wr(os.path.join(D, 'level4_type_order.tsv'), L4o)
    wr(os.path.join(D, 'level5_loci.tsv'), L5); wr(os.path.join(D, 'composition_frequency.tsv'), FQ); wr(os.path.join(D, 'unit_period.tsv'), PER)
    # P / I decision table, sorted by the period regularity
    PI = [r for r in L5 if r['arch_class'] in ('P', 'I') and r['L3_units_without_gap'] >= 3]
    PI.sort(key=lambda r: (r['genome'], -int(r['candidate_centromere_array']), -float(r['period_unit_regularity'] or 0)))
    cols = ['genome', 'chrom', 'locus_id', 'candidate_centromere_array', 'arch_class', 'class_subtype', 'margin', 'borderline', 'dominant_family', 'L3_units_without_gap', 'L3_unit_bp_median', 'period_unit_regularity', 'unit_period_strength_R', 'unit_period_z',
            'period_interruption_regularity', 'same_sequence_share', 'grammar_modal_string_share', 'L4_modal_type_share', 'grammar_mean_edit_distance', 'grammar_null_edit_distance', 'grammar_z', 'core_conservation', 'core_conservation_null', 'core_tokens', 'L4_unit_types', 'core_string']
    wr(os.path.join(D, 'P_I_decision_table.tsv'), PI, cols)
    # cross-locus core strings
    by = collections.defaultdict(list)
    for r in L5:
        if r['core_string'] and r['L3_units_without_gap'] >= TH['MIN_UNITS']: by[(r['genome'], r['core_string'])].append(r)
    X = [dict(genome=g, core_string=s, n_loci=len(v), n_chromosomes=len({r['chrom'] for r in v}), n_candidate_centromere_arrays=sum(int(r['candidate_centromere_array']) for r in v), classes=';'.join(f'{k}:{n}' for k, n in collections.Counter(r['class_subtype'] for r in v).most_common()),
              units_total=sum(r['L3_units_without_gap'] for r in v), chromosomes=';'.join(sorted({r['chrom'].split('_')[-1] for r in v})), loci=';'.join(r['locus_id'] for r in v)) for (g, s), v in by.items()]
    X.sort(key=lambda r: (r['genome'], -r['n_loci'], -r['units_total'])); wr(os.path.join(D, 'core_units_across_loci.tsv'), X)
    S = []
    for g in sorted({r['genome'] for r in L5}):
        for cl in sorted({r['class_subtype'] for r in L5 if r['genome'] == g}):
            v = [r for r in L5 if r['genome'] == g and r['class_subtype'] == cl]; w = [r for r in v if r['L3_units_without_gap'] >= TH['MIN_UNITS']]
            S.append(dict(genome=g, class_subtype=cl, n_loci=len(v), n_candidate_centromere_arrays=sum(int(r['candidate_centromere_array']) for r in v), loci_with_4_or_more_units=len(w), core_tokens_median=float(np.median([r['core_tokens'] for r in w])) if w else '',
                          core_conservation_median=round(float(np.median([r['core_conservation'] for r in w])), 3) if w else '', core_conservation_null_median=round(float(np.median([r['core_conservation_null'] for r in w if r['core_conservation_null'] != ''])), 3) if w else '',
                          grammar_modal_share_median=round(float(np.median([r['grammar_modal_string_share'] for r in w])), 3) if w else '', unit_types_median=float(np.median([r['L4_unit_types'] for r in w])) if w else '',
                          unit_period_R_median=round(float(np.median([r['unit_period_strength_R'] for r in w if r['unit_period_strength_R'] != ''])), 3) if w else ''))
    wr(os.path.join(D, 'class_core_summary.tsv'), S)
    # sweep of the level thresholds (discriminators: core conservation against the shuffled-parts null; stability of types / subtype)
    SW = []; base_sub = {k: r['subtype'] for k, r in RES.items()}; base_nt = {k: len(r['types']) for k, r in RES.items()}
    sel = [m for m in LOC if len(RES[(m['genome'], m['locus_id'])]['good']) >= TH['MIN_UNITS']]
    for p, vals in SWEEP.items():
        for v in vals:
            T = dict(TH); T[p] = v; cs = []; cn = []; ct = []; sub_same = 0; nt_same = 0; cores = collections.Counter()
            for m in sel:
                k = (m['genome'], m['locus_id']); r = analyse(m, FE[k], T, rng, 10, extra=EX.get(k, ())); st, _ = subtype(m, r, T)
                if r['good']: cs.append(r['core_cons']); ct.append(len(r['core']))
                if r['core_null'] != '': cn.append(r['core_null'])
                sub_same += st == base_sub[k]; nt_same += len(r['types']) == base_nt[k]
                if r['core']: cores[(m['genome'], r['core'])] += 1
            SW.append(dict(parameter=p, value=v, is_default=int(v == TH[p]), n_loci=len(sel), core_tokens_mean=round(float(np.mean(ct)), 2), core_conservation_mean=round(float(np.mean(cs)), 3), core_conservation_null_mean=round(float(np.mean(cn)), 3) if cn else '',
                           conservation_minus_null=round(float(np.mean(cs)) - float(np.mean(cn)), 3) if cn else '', core_strings_shared_by_2_or_more_loci=sum(1 for n in cores.values() if n >= 2), subtype_stability=round(sub_same / len(sel), 3),
                           unit_type_count_stability=round(nt_same / len(sel), 3)))
    wr(os.path.join(D, 'levels_sweep.tsv'), SW)
    if EX:                                                             # which MEASURED parts (deviation features, de novo types) recur
        by = collections.defaultdict(list)
        for f in FQ:
            if f['kind'] in ('DEV', 'UTYPE') and f['n_units'] not in ('', 0) and int(f['n_units']) >= TH['MIN_UNITS']: by[(f['genome'], f['part'])].append(f)
        NR = []
        for (g, tok), v in by.items():
            rec = [f for f in v if float(f['share_of_units_carrying']) >= 0.5]; core = [f for f in v if f['core_or_accessory'] == 'core']
            NR.append(dict(genome=g, part=tok, kind='deviation feature (measured)' if tok.startswith('dev:') else 'de novo type (measured)', loci_with_part=len(v), loci_recurrent_in_half_of_units=len(rec), loci_core=len(core),
                           chromosomes_recurrent=len({f['chrom'] for f in rec}), candidate_centromere_loci_recurrent=sum(1 for f in rec if cenflag.get((g, f['locus_id'])) == '1'),
                           classes_recurrent=';'.join(f'{k}:{n}' for k, n in collections.Counter(f['arch_class'] for f in rec).most_common()), occurrences_per_unit_median=round(float(np.median([float(f['occurrences_per_unit']) for f in rec])), 2) if rec else '',
                           bp_total=sum(int(f['bp_in_locus']) for f in v), same_phase_loci=sum(1 for f in rec if f['same_unit'] == 'yes'), loci=';'.join(f['locus_id'] for f in rec[:25])))
        NR.sort(key=lambda r: (r['genome'], -r['loci_recurrent_in_half_of_units'], -r['bp_total'])); wr(os.path.join(D, 'new_parts_recurrence.tsv'), NR)
    wr(os.path.join(D, 'levels_thresholds.tsv'), [dict(threshold=k, value=v, swept=';'.join(map(str, SWEEP.get(k, ())))) for k, v in TH.items()])
    c = collections.Counter((r['genome'], r['class_subtype']) for r in L5 if r['candidate_centromere_array'] == '1'); print('candidate centromere arrays by class.subtype:', dict(c))
    print('all loci:', dict(collections.Counter((r['genome'], r['class_subtype']) for r in L5)))
    print('done ->', D, datetime.datetime.now().strftime('%H:%M'))


if __name__ == '__main__':
    main()
