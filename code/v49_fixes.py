"""v49_fixes.py (SatChain v4.9, 2026-11-17): two optional corrections of step 03, called by 03_monomer_copies.py (module passed as M,
as for kmer_rescue.py). Both are OFF by default; with both off step 03 never imports this file.

  --edge-fix          BATCH-EDGE COPIES. StringDecomposer aligns a sequence in batches of 5,000 bp that overlap by 500 bp (batch k =
                      [k x 5,000, k x 5,000 + 5,500)). The first and the last tile of a batch are cut at the batch limit, not at a
                      unit boundary, and each batch settles on its own frame (and class, when the library holds the same unit in
                      two phases). The CB01 clean-up removes the duplicates of the overlap zone; it cannot rebuild a tile that
                      neither batch holds whole (every unit longer than the 500-bp overlap) or reconcile two frames.
                      edge_fix() re-decomposes one window per batch edge. The window runs from the START of a whole tile left of
                      the edge to the END of a whole tile right of the overlap zone (one further tile on each side when there is
                      one), is aligned as ONE batch (all windows of the array in one StringDecomposer call), and its tiles replace
                      the main tiles of that stretch. Because the window starts and ends on tile boundaries of the main tiling the
                      splice is exact and nothing outside it changes. Windows of neighbouring edges that meet (units of several
                      kb) are joined; a window longer than EDGE_WIN_MAX, or an edge without anchor tiles, is left as it was
                      (edge_unsynced). A window of a different length than a 3-tile toy (measured peak 8 bytes per base x library
                      base, both strands) needs proportionally more memory than a default batch: EDGE_WIN_MAX 12,000 = 2.2 x.
  --split-multiples   HIDDEN MULTIPLES. Every class consensus of the final library is tested for being n x a shorter period
                      (period_scan / call_period, copied from satutils_contrib/p1_utils.py: adjacent sub-unit identity A_n >= T_MULT
                      0.80, largest n = 2..8, sub-unit >= 8 bp; 'clear' = A_n >= 0.85, else 'weak'). A unit called n x p is labelled
                      from its copies (slot specificity >= F_SLOT 0.5 on >= 20 complete copies; with fewer copies the sub-unit
                      consensus identity < T_PLAIN 0.85) as
                        plain multiple            sub-units interchangeable  -> ONE sub-unit entry  <class>s0
                        higher-order unit         all n sub-units distinct   -> n slot entries      <class>s1 .. <class>sn
                        nested higher-order unit  n / k copies of k slots    -> k slot entries      <class>s1 .. <class>sk
                      and its library entry is replaced by these sub-unit entries (an entry that is the same class as an entry
                      already in the library, >= CLASS_ID circular identity and length within LEN_TOL, is merged into it). One more
                      StringDecomposer pass with the reduced library gives the tiling. The reduction of an array is kept only when
                      the bases explained at >= 80 % identity do not fall by more than GUARD_LOSS (2 %); otherwise the array keeps
                      its unit-level tiling (decision rejected_guard). Step 02 and the array calls are not touched.
                      SUB-UNIT FLOOR (2026-11-20, env SATCHAIN_SPLIT_MINSUB; default 0 = off since 2026-11-21, replaced by the evidence rule; 100 bp was tried): a call is applied only when its
                      sub-unit (unit length / n) is >= the floor, i.e. a satellite monomer by the satDNA definition. Calls with
                      shorter sub-units keep the parent unit and are written to 03_unit_reduction.tsv with decision
                      not_reduced_below_floor (the period call is kept as an annotation, not applied). Reason: in v4.9 with no
                      floor ~1,700 (Gar) / ~2,700 (Mac) reductions gave sub-units < 100 bp, mostly (AC)n-type pieces of 8-10 bp
                      that fragmented runs and filled the simple-sequence families; ~20 per genome gave sub-units >= 100 bp.
                      The higher-order information is kept in two tables: 03_unit_reduction.tsv (one row per reduced class: n, label,
                      order, boundaries, slot classes, the original unit consensus) and 03_subunit_slots.tsv (one row per sub-unit
                      copy: parent class, slot, and the higher-order unit copy it belongs to = a run of touching tiles on one strand
                      whose slots follow each other; complete when all k slots are present).

Functions copied unchanged in logic from V/code/satutils_contrib/p1_utils.py (2026-11-17): nw_id, cuts, adj_id, period_scan,
call_period, slot_matrix, cigar_map, split_copy; the slot test and order() follow V/code/p1_copies.py / p1_merge.py."""
import os, collections
import numpy as np
import edlib

# ---- batch edges
SD_BATCH, SD_OVERLAP = 5000, 500
EDGE_WIN_MAX = 12000
EDGE_COLS = ['edge_zones', 'edge_spliced', 'edge_changed', 'edge_unsynced', 'edge_error']
# ---- multiples
NS = range(2, 9); PMIN = 8          # p1_utils scans sub-units from 7 bp; here 8, the shortest unit the definitions step keeps (denovo_v3.py: length_bp >= 8)
T_MULT, CLEAR_MARGIN, F_SLOT, T_PLAIN, MINT, CAPF = 0.80, 0.05, 0.5, 0.85, 20, 300
GOOD_ID = 80.0
SUB_MIN = int(os.environ.get('SATCHAIN_SPLIT_MINSUB', '0'))     # optional length floor (2026-11-20: 100 bp was tried, then replaced by the evidence rule; 0 = off)
# 2026-11-20 evidence rule (author): a sub-unit class whose sequence is >= PRIM_FLAG explained by a 1-6 bp primitive motif is only FLAGGED;
# it is promoted when its genomic copies match the sub-unit consensus >= GAIN_MIN percentage points better than the best tandem of the
# primitive motif of the same length (reproducible information beyond the motif), on >= MINT tested copies; otherwise the parent is kept
# (decision not_reduced_primitive). SATCHAIN_SPLIT_EVIDENCE=0 switches the rule off (v4.9 behaviour).
PRIM_FLAG, GAIN_MIN = 0.85, 10.0
EVIDENCE = os.environ.get('SATCHAIN_SPLIT_EVIDENCE', '1') == '1'
GUARD_LOSS = 0.02
RED_STATUS = ['units_reduced', 'reduction', 'explained_bp_before_reduction', 'explained_bp_after_reduction']
RED_COLS = ['array_id', 'chrom', 'start_0based', 'end', 'parent_class', 'parent_unit_bp', 'parent_copies', 'n_subunits', 'subunit_bp',
            'A_n', 'confidence', 'unit_label', 'hor_order', 'label_evidence', 'slot_test_copies', 'slot_specificity_max',
            'slot_identity_min', 'slot_identity_mean', 'boundaries', 'subunit_classes', 'decision', 'parent_consensus',
            'primitive_share', 'primitive_motif', 'primitive_flag', 'info_gain_pts', 'evidence_copies']
SLOT_COLS = ['array_id', 'monomer_id', 'monomer_class', 'parent_class', 'parent_unit_bp', 'n_subunits', 'hor_order', 'unit_label',
             'slot', 'hor_unit_id', 'hor_unit_slots', 'hor_unit_complete']


# ================================================================ batch edges
def edge_fix(M, fa, library, tmp, tag, dec, st=None):
    """safe entry of _edge_fix: any error leaves the tiling as it was and is written to st['edge_error'] (status column)"""
    st = st if st is not None else {}
    try:
        out = _edge_fix(M, fa, library, tmp, tag, dec, st); st['edge_error'] = 'no'; return out
    except Exception as ex:
        z = st.get('edge_zones', 'NA')
        st.update(edge_zones=z, edge_spliced=0, edge_changed=0, edge_unsynced=z, edge_error=(type(ex).__name__ + ':' + str(ex).replace('\t', ' ').replace('\n', ' ')[:80]))
        return dec


def _edge_fix(M, fa, library, tmp, tag, dec, st):
    """dec = cleaned tiles (M.ordered_valid_calls) of the array in fa decomposed with library -> the same list with the stretch
    around every batch edge replaced by the tiles of a one-batch window that starts and ends on tile boundaries. st receives
    EDGE_COLS: edge_zones (batch edges of the array), edge_spliced (zones re-decomposed and spliced), edge_changed (spliced zones
    whose tiles changed), edge_unsynced (zones left as they were: no anchor tiles, or the window would exceed EDGE_WIN_MAX)."""
    import bisect
    with open(fa) as fh:
        fh.readline(); full = fh.readline().strip()
    n = len(full); edges = list(range(SD_BATCH, n, SD_BATCH))
    st.update(edge_zones=len(edges), edge_spliced=0, edge_changed=0, edge_unsynced=0)
    if not edges or not dec: return dec
    S = [int(f[2]) for f in dec]; E = [int(f[3]) + 1 for f in dec]; wins = []          # tiles are sorted and do not overlap
    for e in edges:
        # left anchor: start of a tile that ends before the batch edge and starts after the previous overlap zone (so it is a whole
        # tile of the batch on the left); one tile of run-in when the tile before it qualifies and touches it
        i = bisect.bisect_right(E, e) - 1; lo = e - SD_BATCH + SD_OVERLAP if e > SD_BATCH else -1
        # right anchor: end of a tile that starts after the overlap zone and ends before the next batch starts (a whole tile of the
        # batch on the right, not its cut first or last tile); one tile of run-out in the same way
        j = bisect.bisect_right(S, e + SD_OVERLAP); hi = min(n, e + SD_BATCH)
        if i < 0 or S[i] <= lo or j >= len(dec) or E[j] > hi: st['edge_unsynced'] += 1; continue
        if i >= 1 and S[i - 1] > lo and E[i - 1] == S[i]: i -= 1
        if j + 1 < len(dec) and E[j + 1] <= hi and S[j + 1] == E[j]: j += 1
        a, b = S[i], E[j]
        if wins and a < wins[-1][1]:                       # windows of neighbouring edges meet (long units): one window for both
            a0, b0, k0 = wins[-1]
            if b - a0 <= EDGE_WIN_MAX: wins[-1] = (a0, b, k0 + 1); continue
            st['edge_unsynced'] += 1; continue
        if b - a > EDGE_WIN_MAX: st['edge_unsynced'] += 1; continue
        wins.append((a, b, 1))
    if not wins: return dec
    wf = os.path.join(tmp, f'edgewin_{tag}.fa'); mf = os.path.join(tmp, f'edgelib_{tag}.fa')
    with open(wf, 'w') as fh:
        for i, (a, b, k) in enumerate(wins): fh.write(f'>w{i}\n{full[a:b]}\n')
    with open(mf, 'w') as fh:
        for nm, s in library: fh.write(f'>{nm}\n{s}\n')
    rows = M.run_sd(wf, mf, os.path.join(tmp, f'edgesd_{tag}'), second_best=True, batch=max(b - a for a, b, k in wins) + 10)
    byw = collections.defaultdict(list)
    for f in rows:
        i = int(f[0][1:]); a = wins[i][0]; f = list(f); f[2] = str(int(f[2]) + a); f[3] = str(int(f[3]) + a); byw[i].append(f)
    keep = []; new = []; p = 0
    for i, (a, b, k) in enumerate(wins):
        try: wt = M.ordered_valid_calls(byw.get(i, []), n, {})
        except ValueError: wt = []
        if not wt or int(wt[0][2]) < a or int(wt[-1][3]) + 1 > b: st['edge_unsynced'] += k; continue
        x = bisect.bisect_left(S, a); y = bisect.bisect_right(E, b)        # main tiles x .. y - 1 lie inside [a, b)
        keep += dec[p:x]; p = y; st['edge_spliced'] += k
        if [(f[1], f[2], f[3]) for f in wt] != [(f[1], f[2], f[3]) for f in dec[x:y]]: st['edge_changed'] += k
        keep += wt
    keep += dec[p:]
    return keep


# ================================================================ multiples (p1_utils copies)
def nw_id(a, b):
    """identity (0..1) of two sequences aligned end to end: 1 - edits / length of the longer"""
    if not a or not b: return 0.0
    return 1 - edlib.align(a, b, mode='NW', task='distance')['editDistance'] / max(len(a), len(b))


def cuts(s, n, tol=0.15):
    """two candidate cuts of unit s into n sub-units (even, and anchored: sub-unit 1 searched again near each expected boundary)"""
    L = len(s); p = L / n; even = [int(round(k * p)) for k in range(n)] + [L]
    w = max(2, int(round(tol * p))); q = s[:max(6, int(round(p)))]; st = [0]
    for k in range(1, n):
        lo = max(st[-1] + 1, int(round(k * p)) - w); hi = min(L, int(round(k * p)) + w + len(q))
        if hi - lo < 4: st.append(even[k]); continue
        a = edlib.align(q, s[lo:hi], mode='HW', task='locations')
        b = lo + a['locations'][0][0] if a['editDistance'] >= 0 and a['locations'] else even[k]
        st.append(min(max(b, st[-1] + 1), L - (n - k)))
    return even, st + [L]


def adj_id(s, b):
    """adjacent sub-unit identity A_n (0..1) of unit s cut at boundaries b (cyclic neighbour pairs; one pair when n = 2)"""
    n = len(b) - 1; seg = [s[b[k]:b[k + 1]] for k in range(n)]
    pairs = [(0, 1)] if n == 2 else [(k, (k + 1) % n) for k in range(n)]
    return float(np.mean([nw_id(seg[i], seg[j]) for i, j in pairs]))


def period_scan(s, ns=NS, pmin=PMIN):
    """unit s -> {n: (A_n, boundaries)} for n in ns with len(s) / n >= pmin; the better of the even and the anchored cut"""
    out = {}
    for n in ns:
        if len(s) / n < pmin: break
        ev, an = cuts(s, n); a = adj_id(s, ev); b = adj_id(s, an) if an != ev else a
        out[n] = (b, an) if b > a else (a, ev)
    return out


def call_period(scan, t_mult=T_MULT):
    """the shortest period: the LARGEST n whose A_n >= t_mult -> n (1 = not a multiple). (The chance cap of p1_utils is below 0.80
    in every sub-unit-length stratum of both genomes, thresholds_null.tsv, so it is not carried here.)"""
    best = 1
    for n, (a, _b) in scan.items():
        if a >= t_mult and n > best: best = n
    return best


def cigar_map(q, ref, mode='NW'):
    """align q to ref -> (ref start, m, edits): m[x] = index in q of the base aligned to ref position start + x"""
    a = edlib.align(q, ref, mode=mode, task='path'); st = a['locations'][0][0]; m = []; i = 0; num = ''
    for ch in a['cigar']:
        if ch.isdigit(): num += ch; continue
        k = int(num); num = ''
        if ch in '=X':
            for _ in range(k): m.append(i); i += 1
        elif ch == 'I': i += k
        elif ch == 'D': m += [i] * k
    m.append(i)
    return st, m, a['editDistance']


def split_copy(copy, unit, b):
    """one complete copy of a multiple unit -> its n sub-unit sequences (consensus boundaries carried over by the alignment);
    None for a sub-unit the copy does not hold"""
    st, m, _ = cigar_map(copy, unit, 'NW'); out = []
    for i in range(len(b) - 1):
        x, y = m[b[i] - st], m[b[i + 1] - st]
        out.append(copy[x:y] if y > x else None)
    return out


def order(n, distinct):
    """order of the higher-order unit: the smallest divisor k of n such that no two sub-units k slots apart are distinct"""
    for k in range(1, n):
        if n % k == 0 and not any(distinct[i][(i + k) % n] for i in range(n)): return k
    return n


def _ed(a, b): return edlib.align(a, b, mode='NW', task='distance')['editDistance']


def _medoid(seqs):
    return seqs[int(np.argmin([sum(_ed(x, y) for y in seqs) for x in seqs]))]


def _sample(x, k):
    return x if len(x) <= k else [x[i] for i in np.linspace(0, len(x) - 1, k).astype(int)]


def call_unit(M, cons, copies):
    """cons = class consensus, copies = its complete copies (>= 80 % identity, on the strand of the consensus).
    -> None (not a multiple) or dict(n, A_n, confidence, b, seg, k, label, evidence, tested, smax, idmin, idmean, subs)"""
    if 'N' in cons: return None
    sc = period_scan(cons); n = call_period(sc)
    if n == 1: return None
    a, b = sc[n]; seg = [cons[b[i]:b[i + 1]] for i in range(n)]
    ids = {(i, j): nw_id(seg[i], seg[j]) for i in range(n) for j in range(i + 1, n)}
    P = collections.defaultdict(lambda: [0, 0]); tested = 0; subs = [[] for _ in range(n)]
    for q in _sample(copies, CAPF):
        sp = split_copy(q, cons, b)
        if not all(sp): continue
        tested += 1
        for i in range(n): subs[i].append(sp[i])
        dm = [[_ed(sp[i], seg[j]) for j in range(n)] for i in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                P[(i, j)][0] += dm[i][i] < dm[i][j]; P[(i, j)][1] += dm[j][j] < dm[j][i]
    distinct = [[False] * n for _ in range(n)]; S = []
    for (i, j), v in ids.items():
        if tested >= MINT:
            s_ = max(0.0, (P[(i, j)][0] + P[(i, j)][1]) / tested - 1); S.append(s_); d = seg[i] != seg[j] and s_ >= F_SLOT
        else: d = v < T_PLAIN
        distinct[i][j] = distinct[j][i] = d
    k = order(n, distinct)
    return dict(n=n, A_n=a, confidence='clear' if a - T_MULT >= CLEAR_MARGIN else 'weak', b=b, seg=seg, k=k,
                label='plain multiple' if k == 1 else 'higher-order unit' if k == n else 'nested higher-order unit',
                evidence='copies' if tested >= MINT else 'consensus only', tested=tested, smax=(max(S) if S else float('nan')),
                idmin=min(ids.values()), idmean=float(np.mean(list(ids.values()))), subs=subs)


def prim_share(s):
    """share of positions explained by the best tandem of a 1-6 bp motif (s[i] == s[i+p]) -> (share, motif)"""
    s = s.upper(); best = (0.0, '')
    for p in range(1, 7):
        if len(s) <= p: continue
        sh = sum(1 for i in range(len(s) - p) if s[i] == s[i + p]) / (len(s) - p)
        if sh > best[0]:
            km = collections.Counter(s[i:i + p] for i in range(len(s) - p + 1)); best = (sh, km.most_common(1)[0][0])
    return best


def _prim_id(q, motif):
    """best identity of copy q to a tandem of the motif (any rotation) of the same length"""
    if not motif: return 0.0
    rots = {motif[i:] + motif[:i] for i in range(len(motif))}; L = len(q)
    return max(1 - _ed(q, (r * (L // len(r) + 2))[:L]) / max(1, L) for r in rots)


def evidence(call):
    """2026-11-20 evidence rule for one unit call -> dict(share, motif, flag, gain, ncop, ok). Classes as the reduction would make them
    (k groups of slots); share = mean primitive share of their sequences; when flagged, gain = mean over sampled genomic sub-unit copies of
    (identity to its class sequence - identity to the primitive-motif tandem), in percentage points."""
    k, n = call['k'], call['n']; shares, motifs, gains, ncop = [], [], [], 0
    for j in range(k):
        grp = [i for i in range(n) if i % k == j]; segs = [call['seg'][i] for i in grp]
        cs = segs[0] if len(segs) == 1 else _medoid(segs); sh, mo = prim_share(cs); shares.append(sh); motifs.append(mo)
        cp = _sample([x for i in grp for x in call['subs'][i] if x], 100); ncop += len(cp)
        for q in cp: gains.append(100 * ((1 - _ed(q, cs) / max(len(q), len(cs))) - _prim_id(q, mo)))
    share = float(np.mean(shares)); flag = share >= PRIM_FLAG; gain = float(np.mean(gains)) if gains else float('nan')
    ok = (not flag) or (ncop >= MINT and gain >= GAIN_MIN)
    return dict(share=share, motif=collections.Counter(motifs).most_common(1)[0][0], flag=flag, gain=gain, ncop=ncop, ok=ok)


def _explained(dec, n):
    x = np.zeros(n, bool)
    for f in dec:
        if float(f[4]) >= GOOD_ID: x[int(f[2]):int(f[3]) + 1] = True
    return x


def reduce_multiples(M, aid, full, fa, tmp, library, dec, mode='all'):
    """safe entry of _reduce_multiples: any error keeps the unit-level tiling of the array (decision 'error:<type>')"""
    try: return _reduce_multiples(M, aid, full, fa, tmp, library, dec, mode)
    except Exception as ex:
        return dict(applied=False, library=library, dec=dec, stats=None, rows=[], slotinfo={}, n_reduced=0,
                    decision='error:' + type(ex).__name__ + ':' + str(ex).replace('\t', ' ').replace('\n', ' ')[:80], explained_before='NA', explained_after='NA')


def _reduce_multiples(M, aid, full, fa, tmp, library, dec, mode='all'):
    """library / dec = final library and cleaned tiles of one array. mode 'all' = every unit called n x p is reduced, 'clear' = only
    calls with A_n >= T_MULT + CLEAR_MARGIN. -> dict(applied, library, dec, stats, rows (RED_COLS without the 4 array columns),
    slotinfo {class: (parent, parent bp, n, k, label, slot)}, n_reduced, decision, explained_before, explained_after)"""
    n = len(full); libd = dict(library); cps = collections.defaultdict(list); ncopy = collections.Counter()
    for f in dec:
        c = f[1].rstrip("'"); s, e = int(f[2]), int(f[3]) + 1; ncopy[c] += 1
        if float(f[4]) >= GOOD_ID and abs((e - s) - len(libd[c])) <= M.LEN_TOL * len(libd[c]):
            cps[c].append(M.rc(full[s:e]) if f[1].endswith("'") else full[s:e])
    calls = {}
    for nm, cons in library:
        r = call_unit(M, cons, cps[nm])
        if r is not None: calls[nm] = r
    res = dict(applied=False, library=library, dec=dec, stats=None, rows=[], slotinfo={}, n_reduced=0, decision='none',
               explained_before='NA', explained_after='NA')
    below = {nm for nm in calls if SUB_MIN and len(libd[nm]) / calls[nm]['n'] < SUB_MIN}
    ev = {nm: evidence(calls[nm]) for nm in calls} if EVIDENCE else {}
    prim = {nm for nm in calls if EVIDENCE and not ev[nm]['ok']}
    use = [nm for nm in calls if nm not in below and nm not in prim and (mode == 'all' or calls[nm]['confidence'] == 'clear')]
    skip = lambda nm: 'not_reduced_below_floor' if nm in below else 'not_reduced_primitive' if nm in prim else 'not_reduced_weak'
    newlib = [(nm, s) for nm, s in library if nm not in use]; slotinfo = {}; names = {}
    def match(seq, pool):
        best = (0.0, None)
        for onm, os_ in pool:
            if abs(len(seq) - len(os_)) > M.LEN_TOL * max(len(seq), len(os_)): continue
            pid, cov, _ = M.circ_match(seq, os_)
            if pid >= M.CLASS_ID and cov >= M.CLASS_COV and pid > best[0]: best = (pid, onm)
        return best[1]
    for nm in use:
        r = calls[nm]; k = r['k']; nn = r['n']; pool = list(newlib); ent = []
        for j in range(k):
            grp = [i for i in range(nn) if i % k == j]; segs = [r['seg'][i] for i in grp]
            if len(grp) == 1: s = segs[0]
            else:
                ref = _medoid(segs); mem = _sample([x for i in grp for x in r['subs'][i]], M.CLUSTER_SAMPLE)
                mem = [x for x in mem if abs(len(x) - len(ref)) <= M.LEN_TOL * len(ref)]
                s = M.consensus_of(mem, ref) if len(mem) >= M.MIN_CLASS else ref
            cn = f'{nm}s{j + 1 if k > 1 else 0}'; hit = match(s, pool)             # siblings are never merged with each other
            if hit: ent.append(f'{j + 1 if k > 1 else 0}>{hit}')
            else:
                newlib.append((cn, s)); ent.append(cn); slotinfo[cn] = (nm, len(libd[nm]), nn, k, r['label'], j + 1 if k > 1 else 0)
        names[nm] = ent
    def evcols(nm):
        if nm not in ev: return ['NA'] * 5
        e = ev[nm]; g = 'NA' if e['gain'] != e['gain'] else round(e['gain'], 1)
        return [round(e['share'], 3), e['motif'], 'yes' if e['flag'] else 'no', g, e['ncop']]
    def row(nm, decision):
        r = calls[nm]
        return [nm, len(libd[nm]), ncopy[nm], r['n'], round(len(libd[nm]) / r['n'], 1), round(r['A_n'], 3), r['confidence'], r['label'],
                r['k'], r['evidence'], r['tested'], ('NA' if r['smax'] != r['smax'] else round(r['smax'], 3)), round(r['idmin'], 3),
                round(r['idmean'], 3), ','.join(map(str, r['b'])), ','.join(names.get(nm, [])) or 'NA', decision, libd[nm]] + evcols(nm)
    if not use:
        res['rows'] = [row(nm, skip(nm)) for nm in calls]; return res
    mf = os.path.join(tmp, 'lib_reduced.fa')
    with open(mf, 'w') as fh:
        for nm, s in newlib: fh.write(f'>{nm}\n{s}\n')
    st2 = {}
    dec2 = M.ordered_valid_calls(M.run_sd(fa, mf, os.path.join(tmp, 'sd_reduced'), second_best=True), n, st2)
    if getattr(M, 'EDGE_FIX', False): dec2 = edge_fix(M, fa, newlib, tmp, 'red', dec2, st2)
    x1 = int(_explained(dec, n).sum()); x2 = int(_explained(dec2, n).sum()); ok = x2 >= x1 * (1 - GUARD_LOSS)
    res.update(n_reduced=len(use), explained_before=x1, explained_after=x2, decision='applied' if ok else 'rejected_guard',
               rows=[row(nm, ('applied' if ok else 'rejected_guard') if nm in use else skip(nm)) for nm in calls])
    if ok: res.update(applied=True, library=newlib, dec=dec2, stats=st2, slotinfo=slotinfo)
    return res


def slot_rows(aid, tiles, slotinfo):
    """tiles = [(monomer_id, class, start, end (exclusive), strand)] of one array in order -> rows of 03_subunit_slots.tsv (SLOT_COLS).
    A higher-order unit copy = consecutive tiles of one parent on one strand that touch (gap <= 5 bp) and whose slots follow each
    other (+1 on the + strand, -1 on the - strand); complete = all k slots."""
    rows = []; unit = []; nunit = 0
    def close():
        nonlocal unit, nunit
        if not unit: return
        nunit += 1; k = unit[0][1][3]; sl = [x[1][5] for x in unit]
        comp = 'yes' if len(sl) == k and sorted(sl) == list(range(1, k + 1)) else 'no'
        for (mid, cls, s, e, sd), inf in unit:
            rows.append([aid, mid, cls, inf[0], inf[1], inf[2], inf[3], inf[4], inf[5], f'{aid}_H{nunit:05d}', ','.join(map(str, sl)), comp])
        unit = []
    for t in tiles:
        inf = slotinfo.get(t[1])
        if inf is None: close(); continue
        if inf[3] == 1:
            close(); rows.append([aid, t[0], t[1], inf[0], inf[1], inf[2], inf[3], inf[4], 'NA', 'NA', 'NA', 'NA']); continue
        if unit:
            (pm, pc, ps, pe, psd), pinf = unit[-1]
            if not (pinf[0] == inf[0] and psd == t[4] and t[2] - pe <= 5 and inf[5] == pinf[5] + (1 if t[4] == '+' else -1)): close()
        unit.append((t, inf))
    close()
    return rows
