"""h3_common.py (2026-11-21 H3 RERUN copy for compounds_v4 step 7: source = compounds_v4 genome-wide tables, ground truth = compounds_v4
test run; outputs to extras/compounds_v4/H3_rerun/RESULTS. Original: lane H3_grape_modules). Shared helpers for the H3 scripts: load compound-scan tables (v3 when its
REPORT.txt + genome tables exist, else v2; the Mac_SAT01513 ground-truth blocks always from the v3 test run), cut compounds into module
copies (v3 junction modules when a block has >= 2 boundaries, else the anchor cut of compound_scan: cut before every token of the anchor
element that gives the best mean pairwise token-alignment score), describe each module copy as UNITS (one element copy + the (motif)n
tract after it, up to the next element copy), align module copies by element order (global token alignment, match +2 / mismatch -2 /
gap -1, the scanner's scores) with traceback.
Read-only on all inputs; nothing outside the lane folder is written."""
import sys, os, csv, collections, random, math
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
csv.field_size_limit(1 << 30)
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
LANE = f'{V9}/extras/compounds_v4/H3_rerun'; RES = f'{LANE}/RESULTS'
V2, V3 = f'{V9}/extras/compounds_v2', f'{V9}/extras/compounds_v4'; V3T = f'{V3}/test_Mac_SAT01513'   # rerun: V3 = compounds_v4
ESV = f'{V9}/extras/e_survey_2026-11-20'
FASTA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'
TAB = '\t'


def source_dir(G):
    """rerun: always compounds_v4 (v4 reference rule)"""
    return V3, 'compounds_v4'


def rows(p): return io.rows(p)


def nw_trace(a, b, MA=2, MI=-2, GP=-1):
    """global alignment of two label lists; returns (score, list of (i or None, j or None))"""
    n, m = len(a), len(b)
    S = [[0] * (m + 1) for _ in range(n + 1)]; T = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1): S[i][0] = i * GP; T[i][0] = 1
    for j in range(1, m + 1): S[0][j] = j * GP; T[0][j] = 2
    for i in range(1, n + 1):
        ai = a[i - 1]; Si, Sp, Ti = S[i], S[i - 1], T[i]
        for j in range(1, m + 1):
            d = Sp[j - 1] + (MA if ai == b[j - 1] else MI); u = Sp[j] + GP; l = Si[j - 1] + GP
            if d >= u and d >= l: Si[j] = d; Ti[j] = 0
            elif u >= l: Si[j] = u; Ti[j] = 1
            else: Si[j] = l; Ti[j] = 2
    i, j, path = n, m, []
    while i > 0 or j > 0:
        t = T[i][j]
        if i > 0 and j > 0 and t == 0: path.append((i - 1, j - 1)); i -= 1; j -= 1
        elif i > 0 and (j == 0 or t == 1): path.append((i - 1, None)); i -= 1
        else: path.append((None, j - 1)); j -= 1
    return S[n][m], path[::-1]


def nw_score(a, b, MA=2, MI=-2, GP=-1):
    m = len(b); prev = [j * GP for j in range(m + 1)]
    for i in range(1, len(a) + 1):
        cur = [i * GP] + [0] * m; ai = a[i - 1]
        for j in range(1, m + 1):
            d = prev[j - 1] + (MA if ai == b[j - 1] else MI); u = prev[j] + GP; l = cur[j - 1] + GP
            cur[j] = d if d >= u and d >= l else (u if u >= l else l)
        prev = cur
    return prev[m]


def collinearity(x):
    """compound_scan's anchor search: best mean pairwise token-alignment score per token over anchors with >= 3 tokens"""
    best = (-1e9, None, None)
    for anc, k in collections.Counter(x).items():
        if k < 3: continue
        idx = [i for i, e in enumerate(x) if e == anc]; parts = list(zip(idx, idx[1:] + [len(x)]))
        sc = [nw_score(x[a:b], x[c:d]) / ((b - a + d - c) / 2) for i, (a, b) in enumerate(parts) for (c, d) in parts[i + 1:]]
        if sc and sum(sc) / len(sc) > best[0]: best = (sum(sc) / len(sc), anc, idx)
    return best


def tokens(copies):
    tok = []
    for c in copies:
        if tok and tok[-1][0] == c['el']: tok[-1][1].append(c)
        else: tok.append([c['el'], [c]])
    return tok


def load_genome(G, src=None, status_only=True):
    """returns dict: elements{name: row}, copies_by_block{"motif:block": [copy dicts sorted]}, blocks{bid: compound row}, tests[list], bounds{bid: [(s,e)]}"""
    d, label = source_dir(G) if src is None else (src, src)
    el = {r['element']: r for r in rows(f'{d}/{G}_elements.tsv')}
    keep = {k for k, r in el.items() if r['status'] == 'element'} if status_only else set(el)
    cb = collections.defaultdict(list)
    with open(f'{d}/{G}_element_copies.tsv') as fh:
        for r in csv.DictReader(fh, delimiter=TAB):
            if r['element'] not in keep: continue
            cb[r['motif'] + ':' + r['block']].append(dict(el=r['element'].split('_')[-1], name=r['element'], motif=r['motif'], chrom=r['chrom'], start0=int(r['start0']), end=int(r['end']),
                                       strand=r['flank_strand'], var=r['variants_position_ref>alt (negative = motif side before the element, >length = after)'],
                                       seq=r['sequence_motif_reading'], div=float(r['divergence_pct'] or 0)))
    for v in cb.values(): v.sort(key=lambda c: c['start0'])
    blocks = {r['motif'] + ':' + r['block']: r for r in rows(f'{d}/{G}_compounds.tsv')}  # block ids restart per motif
    tests = rows(f'{d}/{G}_tests.tsv')
    bounds = collections.defaultdict(list)
    for r in rows(f'{d}/{G}_module_boundaries.tsv'): bounds[r['motif'] + ':' + r['block']].append((int(r['start0']), int(r['end'])))
    regions = rows(f'{d}/{G}_regions.tsv')
    return dict(G=G, src=label, dir=d, elements=el, copies=cb, blocks=blocks, tests=tests, bounds=bounds, regions=regions)


def period(motif): return len(motif)


def build_modules(copies, block_end, bounds=None, anchor=None):
    """copies = element copies of one block (genome order). Returns (method, anchor, modules) with module = dict(start0, end, units[], open_end)
    unit = dict(el, start0, end, el_bp, tract_bp (None = open end), copy)"""
    mods = []
    if bounds and len(bounds) >= 2:
        bs = sorted(bounds); cuts = [copies[0]['start0'] if copies else 0] + [b[1] for b in bs]; ends = [b[0] for b in bs] + [block_end]
        method, anc = 'junction', 'junction'
        for k, (s, e) in enumerate(zip(cuts, ends)):
            mem = [c for c in copies if s <= c['start0'] < e]
            if mem: mods.append(dict(start0=s, end=e, mem=mem, open_end=(k == len(cuts) - 1), open_start=(k == 0)))
    else:
        tok = tokens(copies); x = [t[0] for t in tok]
        if anchor is None:
            sc, anc, aidx = collinearity(x)
        else:
            anc = anchor; aidx = [i for i, e in enumerate(x) if e == anc]
        if not anc or len(aidx) < 3: return None
        method = 'anchor'
        for k, a in enumerate(aidx):
            b = aidx[k + 1] if k + 1 < len(aidx) else len(tok)
            mem = [c for t in tok[a:b] for c in t[1]]
            s = mem[0]['start0']; e = tok[b][1][0]['start0'] if b < len(tok) else mem[-1]['end']
            mods.append(dict(start0=s, end=e, mem=mem, open_end=(b >= len(tok)), open_start=False))
    for m in mods:
        us = []
        for i, c in enumerate(m['mem']):
            nxt = m['mem'][i + 1]['start0'] if i + 1 < len(m['mem']) else (None if m['open_end'] else m['end'])
            us.append(dict(el=c['el'], start0=c['start0'], end=c['end'], el_bp=c['end'] - c['start0'], tract_bp=(nxt - c['end']) if nxt is not None else None, copy=c))
        m['units'] = us; m['labels'] = [u['el'] for u in us]; m['length'] = m['end'] - m['start0']
    return method, anc, mods


def compare_modules(A, B, p, large_frac=0.5, a_open=(False, False), b_open=(False, False), min_large=3):
    """event and bp partition between two module copies (unit lists). Scales:
    tract  = matched units (same element) whose following (motif)n tract differs by >= 1 motif unit (p bp);
    unit1  = a single-unit gain/loss (gap run of 1 unit) or an element swap (different elements aligned);
    unitk  = gap run of >= 2 units but < large_frac of the shorter module's units;
    module = gap run of >= max(min_large, large_frac x units of the shorter module) units (module-sized gain/loss);
    edge   = gap run at the start/end of the alignment when the OTHER copy is an open (truncated) edge module: not counted."""
    la, lb = [u['el'] for u in A], [u['el'] for u in B]; sc, path = nw_trace(la, lb)
    nmin = min(len(A), len(B)); thr = max(min_large, math.ceil(large_frac * nmin))
    ev = collections.Counter(); bp = collections.Counter(); tract_d = []
    k = 0
    while k < len(path):
        i, j = path[k]
        if i is not None and j is not None:
            ua, ub = A[i], B[j]
            if ua['el'] == lb[j]:
                bp['element_length'] += abs(ua['el_bp'] - ub['el_bp'])
                if ua['tract_bp'] is not None and ub['tract_bp'] is not None:
                    dd = ub['tract_bp'] - ua['tract_bp']; tract_d.append(dd / p)
                    if abs(dd) >= p: ev['tract'] += 1; bp['tract'] += abs(dd)
            else:
                ev['unit1'] += 1; bp['unit1'] += abs((ua['el_bp'] + (ua['tract_bp'] or 0)) - (ub['el_bp'] + (ub['tract_bp'] or 0)))
            k += 1; continue
        side = 0 if j is None else 1; run = []; k0 = k
        while k < len(path) and (path[k][1] is None if side == 0 else path[k][0] is None):
            run.append(path[k][side]); k += 1
        us = [(A if side == 0 else B)[q] for q in run]; b_ = sum(u['el_bp'] + (u['tract_bp'] or 0) for u in us)
        sc_ = 'unit1' if len(run) == 1 else ('module' if len(run) >= thr else 'unitk')
        other = b_open if side == 0 else a_open
        if (k0 == 0 and other[0]) or (k == len(path) and other[1]): sc_ = 'edge'
        ev[sc_] += 1; bp[sc_] += b_
    matched = sum(1 for i, j in path if i is not None and j is not None and la[i] == lb[j])
    return dict(score=sc, path=path, events=ev, bp=bp, tract_diffs=tract_d, matched=matched, columns=len(path))


def read_occ_flank():
    """E-survey occurrences with a flank group: {(genome, chrom): sorted list of (start0, end, element, flank_group)}"""
    import gzip
    out = collections.defaultdict(list)
    with gzip.open(f'{ESV}/occurrences.tsv.gz', 'rt') as fh:
        rd = csv.DictReader(fh, delimiter=TAB)
        for r in rd:
            fg = r.get('flank_group') or ''
            if not fg: continue
            out[(r['genome'], r['chrom'])].append((int(r['start0']), int(r['end']), r['element'], fg))
    for v in out.values(): v.sort()
    return out


def flank_of(occ, G, chrom, s, e):
    import bisect
    L = occ.get((G, chrom));
    if not L: return None
    k = bisect.bisect_left(L, (s - 60,))
    best = None
    while k < len(L) and L[k][0] < e:
        a, b, el, fg = L[k]
        ov = min(b, e) - max(a, s)
        if ov > 0 and (best is None or ov > best[0]): best = (ov, el, fg)
        k += 1
    return None if best is None else (best[1], best[2])
