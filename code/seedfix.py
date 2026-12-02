"""seedfix.py (2026-12-01, lane L10 pilot; in SatChain v5.0 since 2026-12-03, lane L25). Three changes of step 03, called from
03_monomer_copies.py, which imports step03_defaults.py first: its switch values = the selected configuration L. The fallback values
written below are the OFF values of the pilot (all off = the tables of freeze 2) and act only when this module is used without step 03.

  SATCHAIN_TRACTS=1        ELEMENTARY TRACTS AT SEED TIME. Before the seed window is chosen the array is scanned for tracts of a 1-6 bp
                           motif (s[i] == s[i+p]; match +1, mismatch -3, a tract ends when the score falls XDROP below its best: an isolated
                           substitution stays inside, >= ~4 foreign bases end it; score >= T_MINSCORE). Tracts separated by an
                           interruption <= GAP_MAX bp that is not longer than the longer of the two tracts are chained into a REGION. A
                           region is kept when it is at least min(seed period, REGION_CAP) bp long (it spans a whole expected unit, so a
                           unit built there would be motif + interruption) and >= REGION_SHARE of it is tract. Kept regions are replaced by
                           N for everything step 03 does (seed, library, StringDecomposer, k-mer rescue, hidden multiples): no consensus
                           can absorb a tract or the interruption next to it. After the last pass the region comes back as its own tiles:
                             T01..  one tile per tract (class = motif, any length: (CA)35 and (CA)26 are two tiles of one class)
                             I00    one tile per interruption between two tracts of a region (unclassified; no consensus, identity nan)
                           StringDecomposer tiles lying >= 50 % in a region are dropped, the others are cut at the region edge
                           (WARN_tract_trimmed, identity recomputed). Tracts outside kept regions (short tracts inside complex units) are
                           left to StringDecomposer as before. Nothing here classifies interruptions or builds composite units.
  SATCHAIN_SEED_ADMIT=tested   DETECTOR SEEDS AS CANDIDATES. Seeds passing the two freeze-2 filters are no longer added to the library
                           directly. After the k-mer rescue they go through the same propose / test / accept loop as k-mer candidates
                           (kmer_rescue.rescue with cands=..., library frozen, consensus rebuilt from placed copies, support >= MIN_CLASS
                           copies >= 80 %, novel bp >= max(5 x unit, 300), margin >= 2, novel >= 3 x lost, harmonic rejection) plus one
                           check from the 2026-11-20 evidence rule: mean over placed copies of (identity to the unit - identity to the
                           tandem of its best 1-6 bp motif) >= GAIN_MIN points. direct (default) = freeze 2.
  SATCHAIN_TRIAL_BPW=1     --seed-multiples keeps the trial with the best bp-weighted identity (was: mean over copies, which favours
                           many short copies). Not exercised by the run-of-record command (no --seed-multiples).
The checkpoint fingerprint of the pilot copy also covers these switches, F1 / F3 / split switches and the seed table."""
import os, collections
import numpy as np
import edlib

TRACTS = os.environ.get('SATCHAIN_TRACTS', '0') == '1'
SEED_ADMIT = os.environ.get('SATCHAIN_SEED_ADMIT', 'direct')
TRIAL_BPW = os.environ.get('SATCHAIN_TRIAL_BPW', '0') == '1'
PMAX, MATCH = 6, 1
MISM = int(os.environ.get('SATCHAIN_TRACT_MISM', '-3'))      # -3 = conservative; -2 returns more of a degenerate tract (sweep 2026-12-01)
XDROP = int(os.environ.get('SATCHAIN_TRACT_XDROP', '9'))
T_MINSCORE = int(os.environ.get('SATCHAIN_TRACT_MINSCORE', '12'))
GAP_MAX = int(os.environ.get('SATCHAIN_TRACT_GAP', '30'))
REGION_CAP = int(os.environ.get('SATCHAIN_TRACT_REGION_CAP', '100'))
REGION_SHARE = float(os.environ.get('SATCHAIN_TRACT_REGION_SHARE', '0.6'))
GAIN_MIN = float(os.environ.get('SATCHAIN_SEED_GAIN', '10'))
STATUS_COLS = ['tract_regions', 'tract_region_bp', 'tract_tiles', 'interruption_tiles', 'tracts_outside_regions', 'sd_tiles_dropped_in_regions',
               'sd_tiles_trimmed_at_regions', 'seeds_tested', 'seeds_accepted']
ENV_KEYS = ['SATCHAIN_SD_FAST','SATCHAIN_TRACT_MISM', 'SATCHAIN_TRACT_XDROP', 'SATCHAIN_TRACT_MASK_MIN_SHARE', 'SATCHAIN_SEED_DEVREC', 'SATCHAIN_TRACT_ACCEPT', 'SATCHAIN_TRACTS', 'SATCHAIN_SEED_ADMIT', 'SATCHAIN_TRIAL_BPW', 'SATCHAIN_TRACT_MINSCORE', 'SATCHAIN_TRACT_GAP',
            'SATCHAIN_TRACT_REGION_CAP', 'SATCHAIN_TRACT_REGION_SHARE', 'SATCHAIN_SEED_GAIN', 'SATCHAIN_F1', 'SATCHAIN_F3',
            'SATCHAIN_SPLIT_EVIDENCE', 'SATCHAIN_SPLIT_MINSUB']
COMP = str.maketrans('ACGTN', 'TGCAN')


def _rc(s): return s.translate(COMP)[::-1]


def find_tracts(seq):
    """-> sorted [(start, end, period)] of non-overlapping tracts; the higher-scoring tract wins an overlap (ties: shorter period)"""
    a = np.frombuffer(seq.upper().encode(), dtype=np.uint8); n = len(a); cand = []
    for p in range(1, PMAX + 1):
        if n <= p + T_MINSCORE: break
        sc = np.where((a[:-p] == a[p:]) & (a[:-p] != 78), MATCH, MISM).tolist(); N = len(sc); i = 0
        while i < N:
            if sc[i] < 0: i += 1; continue
            cur = best = 0; be = i; j = i
            while j < N:
                cur += sc[j]
                if cur > best: best = cur; be = j
                if best - cur >= XDROP: break
                j += 1
            if best >= T_MINSCORE: cand.append((best, p, i, be + 1 + p))
            i = be + 1
    cov = np.zeros(n, bool); res = []
    for sco, p, s, e in sorted(cand, key=lambda t: (-t[0], t[1])):
        free = ~cov[s:e]
        if free.all(): res.append((s, e, p)); cov[s:e] = True; continue
        idx = np.flatnonzero(free)
        if not len(idx): continue
        brk = np.flatnonzero(np.diff(idx) > 1); st = np.r_[idx[0], idx[brk + 1]]; en = np.r_[idx[brk], idx[-1]] + 1
        for x, y in zip(st.tolist(), en.tolist()):
            if y - x >= T_MINSCORE + p: res.append((s + x, s + y, p)); cov[s + x:s + y] = True
    return sorted(res)


def motif_of(q, p):
    """majority base per phase -> motif reduced to its shortest root; canonical = smallest rotation over both strands"""
    m = ''.join(collections.Counter(q[k::p]).most_common(1)[0][0] for k in range(p))
    for d in range(1, p):
        if p % d == 0 and m == m[:d] * (p // d): m = m[:d]; break
    r = _rc(m)
    return min([m[i:] + m[:i] for i in range(len(m))] + [r[i:] + r[:i] for i in range(len(r))])


def _tandem_fit(q, motif):
    """best identity (0..1) of q to a tandem of the motif of the same length, over rotations -> (identity, tandem)"""
    best = (-1.0, ''); L = len(q)
    for i in range(len(motif)):
        r = motif[i:] + motif[:i]; t = (r * (L // len(r) + 2))[:L]
        v = 1 - edlib.align(q, t, mode='NW', task='distance')['editDistance'] / max(1, L)
        if v > best[0]: best = (v, t)
    return best


MASK_MIN_SHARE = float(os.environ.get('SATCHAIN_TRACT_MASK_MIN_SHARE', '0'))    # 0 = always mask (as before)
ACCEPT = os.environ.get('SATCHAIN_TRACT_ACCEPT', 'v1')        # v1 = chain >= min(step-02 period, cap); v3 = per recurrent structure, no period
LP_DELTA = 0.10; FLANK_W = 24; FLANK_CORE = 14; FLANK_EDITS = 3; STRUCT_MIN = 4; LONE_MIN = 20; PIECE_MIN = 12; REP_MAX = 100; EXACT_MAX = 1500


def longer_segments(q, p):
    """-> [(a, b, L)] stretches of the tract q whose deviations from the motif recur every L bp (L = multiple of p, <= 60): identity at
    lag L minus identity at lag p >= LP_DELTA over a window of max(60, 6 L) bp. Those stretches are longer-period units, not tract."""
    n = len(q); b = np.frombuffer(q.encode(), dtype=np.uint8); seg = []
    if n < 6 * p: return seg
    mp = (b[:-p] == b[p:]).astype(np.int32)
    for L in range(2 * p, min(60, n // 3) + 1, p):
        W = max(60, 6 * L)
        if n - L < W: continue
        mL = (b[:-L] == b[L:]).astype(np.int32); m = n - L
        d = np.concatenate(([0], np.cumsum(mL[:m] - mp[:m]))); win = (d[W:] - d[:-W]) / W
        hot = np.where(win >= LP_DELTA)[0]
        if not len(hot): continue
        for r_ in np.split(hot, np.where(np.diff(hot) > 1)[0] + 1):
            a0, a1 = int(r_[0]), int(r_[-1]) + W
            dev = np.where((mp[a0:min(a1, m)] == 0) & (mL[a0:min(a1, m)] == 1))[0]
            if len(dev) < 3: continue
            s0 = max(0, a0 + int(dev[0]) - L + p); s1 = min(n, a0 + int(dev[-1]) + L + p)
            if s1 - s0 >= 3 * L: seg.append((s0, s1, L))
    seg.sort(key=lambda x: (-(x[1] - x[0]), x[2])); keep = []
    for x in seg:
        if all(min(x[1], k[1]) - max(x[0], k[0]) <= 0 for k in keep): keep.append(x)
    return sorted(keep)


def _near(core, window):
    return len(core) == FLANK_CORE and len(window) >= FLANK_CORE and edlib.align(core, window, mode='HW', task='distance', k=FLANK_EDITS)['editDistance'] != -1


def accept_v3(full):
    """acceptance per recurrent structure, no step-02 period -> (kept chains [[(s, e, p)]], ledger [(s, e, p, fate)], number of pieces)
    1 longer-period stretches are cut out of tracts; 2 tracts whose 24-bp flanks match on both sides form a structure (>= 4 members);
    a structure with tract share (tract bp / distance to the next tract) < REGION_SHARE is a part of a longer recurring unit: embedded,
    not cut out; 3 chains of the other tracts kept at share >= REGION_SHARE; 4 a tract alone kept at >= LONE_MIN bp.
    Structures are built against cluster representatives (the REP_MAX largest and the REP_MAX latest), so the cost stays about linear."""
    import bisect
    full = full.upper(); rows = []; T = []
    for t in find_tracts(full):
        pos = t[0]
        for a, b, L in longer_segments(full[t[0]:t[1]], t[2]):
            rows.append((t[0] + a, t[0] + b, t[2], f'longer_period_unit_{L}bp'))
            if t[0] + a - pos >= PIECE_MIN: T.append((pos, t[0] + a, t[2]))
            pos = t[0] + b
        if t[1] - pos >= PIECE_MIN: T.append((pos, t[1], t[2]))
    T.sort(); n = len(T)
    LW = [full[max(0, t[0] - FLANK_W):t[0]] for t in T]; RW = [full[t[1]:t[1] + FLANK_W] for t in T]
    LC = [w[-FLANK_CORE:] for w in LW]; RC = [w[:FLANK_CORE] for w in RW]
    reps = []; mem = {}
    def same(i, r): return (_near(LC[i], LW[r]) or _near(LC[r], LW[i])) and (_near(RC[i], RW[r]) or _near(RC[r], RW[i]))
    if n <= EXACT_MAX:                                              # exact: every pair, single linkage
        par = list(range(n))
        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for i in range(n):
            for r in range(i + 1, n):
                if find(i) != find(r) and same(i, r): par[find(i)] = find(r)
        for i in range(n): mem.setdefault(find(i), []).append(i)
    else:                                                           # very many tracts: against cluster representatives only
        for i in range(n):
            cand = reps if len(reps) <= 2 * REP_MAX else sorted(reps[:-REP_MAX], key=lambda r: -len(mem[r]))[:REP_MAX] + reps[-REP_MAX:]
            for r in cand:
                if same(i, r): mem[r].append(i); break
            else: reps.append(i); mem[i] = [i]
    fate = {}; structural = set()
    for r, mm in mem.items():
        if len(mm) < STRUCT_MIN: continue
        tb = sum(T[i][1] - T[i][0] for i in mm); span = sum((T[i + 1][0] if i + 1 < n else T[i][1]) - T[i][0] for i in mm); share = tb / max(1, span)
        if share < REGION_SHARE:
            for i in mm: fate[i] = f'embedded_in_recurring_unit(structure of {len(mm)}, tract share {share:.2f})'
        else: structural.update(mm)
    emb = sorted(T[k][0] for k in fate); chains = []; cur = []
    for i in range(n):
        if i in fate: continue
        t = T[i]
        if cur:
            u = T[cur[-1]]; gap = t[0] - u[1]; j = bisect.bisect_left(emb, u[1])
            if gap <= GAP_MAX and gap <= max(t[1] - t[0], u[1] - u[0]) and not (j < len(emb) and emb[j] < t[0]): cur.append(i); continue
            chains.append(cur)
        cur = [i]
    if cur: chains.append(cur)
    kept = []
    for ch in chains:
        a, b = T[ch[0]][0], T[ch[-1]][1]; tb = sum(T[i][1] - T[i][0] for i in ch)
        if len(ch) >= 2: f = 'kept' if tb >= REGION_SHARE * (b - a) else 'chain_low_share'
        else: f = 'kept' if b - a >= LONE_MIN else 'lone_below_min'
        # v4: a tract is cut out only where tracts are the structure (recurrent structure, chain of >= STRUCT_MIN tracts, or a region
        # of >= REGION_CAP bp); an isolated short tract stays inside its unit and is only recorded in the ledger
        if f == 'kept' and ACCEPT == 'v4' and not (len(ch) >= STRUCT_MIN or b - a >= REGION_CAP or any(i in structural for i in ch)): f = 'isolated_tract_not_cut'
        if f == 'kept': kept.append([T[i] for i in ch])
        for i in ch: fate[i] = f
    rows += [(T[i][0], T[i][1], T[i][2], fate[i]) for i in range(n)]
    return kept, sorted(rows), n


def tract_regions(full, per):
    """-> dict(masked = full with kept regions as N, regions = [(a, b, tiles)], tiles = [(start, end, kind, motif, strand, identity)],
    status = counts for 03_array_status.tsv). Coordinates are array-relative, end exclusive."""
    ledger = None
    if ACCEPT in ('v3', 'v4'):
        chains, ledger, nT = accept_v3(full); T = [None] * nT
    else:
        T = find_tracts(full); chains = []; cur = []
        for t in T:
            if cur:
                gap = t[0] - cur[-1][1]
                if gap <= GAP_MAX and gap <= max(t[1] - t[0], cur[-1][1] - cur[-1][0]): cur.append(t); continue
                chains.append(cur)
            cur = [t]
        if cur: chains.append(cur)
    regions = []; nin = 0; need = min(per, REGION_CAP)
    for ch in chains:
        a, b = ch[0][0], ch[-1][1]; tb = sum(e - s for s, e, p in ch)
        if ACCEPT not in ('v3', 'v4') and (b - a < need or tb < REGION_SHARE * (b - a)): continue
        tiles = []; prev = None
        for s, e, p in ch:
            if prev is not None and s > prev: tiles.append((prev, s, 'I', '', '+', float('nan')))
            q = full[s:e].upper(); m = motif_of(q, p); fp = _tandem_fit(q, m)[0]; fm = _tandem_fit(_rc(q), m)[0]
            tiles.append((s, e, 'T', m, '+' if fp >= fm else '-', 100.0 * max(fp, fm))); prev = e
        regions.append((a, b, tiles)); nin += len(ch)
    masked = full; rb = sum(b - a for a, b, _ in regions)
    # mask before the decomposition only when tracts are a real share of the array; a few tracts in a large complex satellite are laid
    # over the finished tiling instead (splice), so that the decomposition of the array is not disturbed (Mac_SAT01278: 148 bp of 355 kb)
    if regions and rb >= MASK_MIN_SHARE * max(1, len(full)):
        buf = bytearray(full.encode())
        for a, b, _ in regions: buf[a:b] = b'N' * (b - a)
        masked = buf.decode()
    st = dict(tract_regions=len(regions), tract_region_bp=sum(b - a for a, b, _ in regions),
              tract_tiles=sum(1 for r in regions for t in r[2] if t[2] == 'T'), interruption_tiles=sum(1 for r in regions for t in r[2] if t[2] == 'I'),
              tracts_outside_regions=len(T) - nin, sd_tiles_dropped_in_regions=0, sd_tiles_trimmed_at_regions=0)
    return dict(masked=masked, regions=regions, status=st, ledger=ledger)


def splice(M, aid, full, dec, libd, tr):
    """dec = final cleaned StringDecomposer tiles on the masked array -> tiles with the kept regions re-inserted as T / I tiles.
    -> dict(dec, trimmed = {(start, inclusive end)} of tiles cut at a region edge, classes = [(T class, motif), ('I00', 'N')])"""
    n = len(full); inreg = np.zeros(n, bool)
    for a, b, _ in tr['regions']: inreg[a:b] = True
    out = []; trimmed = set(); ndrop = 0
    for f in dec:
        s, e = int(f[2]), int(f[3]) + 1; ov = int(inreg[s:e].sum())
        if ov == 0: out.append(f); continue
        if ov >= 0.5 * (e - s): ndrop += 1; continue
        free = np.flatnonzero(~inreg[s:e]); brk = np.flatnonzero(np.diff(free) > 1)
        st = np.r_[free[0], free[brk + 1]]; en = np.r_[free[brk], free[-1]] + 1; k = int(np.argmax(en - st)); x, y = int(st[k]), int(en[k])
        f = list(f); f[2] = str(s + x); f[3] = str(s + y - 1); cls = f[1].rstrip("'"); piece = full[s + x:s + y]
        if f[1].endswith("'"): piece = M.rc(piece)
        cons = libd[cls]; ref = cons * (len(piece) // len(cons) + 2)
        f[4] = f"{100.0 * (1 - edlib.align(piece, ref, mode='HW', task='distance')['editDistance'] / max(1, len(piece))):.2f}"
        trimmed.add((s + x, s + y - 1)); out.append(f)
    bp = collections.Counter()
    for a, b, tiles in tr['regions']:
        for s, e, kind, m, sd, idn in tiles:
            if kind == 'T': bp[m] += e - s
    name = {m: f'T{k:02d}' for k, (m, _) in enumerate(sorted(bp.items(), key=lambda kv: (-kv[1], kv[0])), 1)}; ni = 0
    for a, b, tiles in tr['regions']:
        for s, e, kind, m, sd, idn in tiles:
            if kind == 'T': out.append([aid, name[m] + ("'" if sd == '-' else ''), str(s), str(e - 1), f'{idn:.2f}', 'None', 'None'])
            else: ni += 1; out.append([aid, 'I00', str(s), str(e - 1), 'nan', 'None', 'None'])
    out.sort(key=lambda f: (int(f[2]), int(f[3])))
    tr['status'].update(sd_tiles_dropped_in_regions=ndrop, sd_tiles_trimmed_at_regions=len(trimmed))
    classes = [(nm, m) for m, nm in sorted(name.items(), key=lambda kv: kv[1])] + ([('I00', 'N')] if ni else [])
    return dict(dec=out, trimmed=trimmed, classes=classes)


def tile_cons(cls, cons, oriented):
    """sequence a T / I tile is aligned to in the copy table: T = the motif tandem of the tile's length, I = the tile itself"""
    if cls[0] == 'I': return oriented
    return _tandem_fit(oriented.upper(), cons)[1]


def test_seeds(M, aid, full, fa, tmp, library, dec, units):
    """detector seeds as candidates D01.. against the library after the k-mer rescue; any error keeps the tiling (decision in the status)"""
    import kmer_rescue
    cands = [dict(peak_bp=len(u), peak_pairs='', anchor_pairs='', windows='', win_len_median='', seq=u) for u in units]
    try:
        kr = kmer_rescue.rescue(M, aid, full, fa, tmp, library, dec, 'all', cands=cands, prefix='D', need_abs=True, gain_min=GAIN_MIN, rebuild=False)
    except Exception as ex:
        return dict(library=library, dec=dec, stats=None, cand_rows=[], lib_rows=[], n_candidates=len(units),
                    accepted=['error:' + type(ex).__name__ + ':' + str(ex).replace('\t', ' ').replace('\n', ' ')[:60]], explained_final='NA')
    kr['lib_rows'] = [r for r in kr['lib_rows'] if str(r[0]).startswith('D')]
    return kr
