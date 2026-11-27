"""p9_utils.py (2026-11-17, contributor: pattern 9 'regimes of variation'). Functions only; no project paths.
WHERE does the variation of a satellite family sit, and how fast do new changes arrive?
  hierarchical_partition   per position of the monomer: variation between subfamilies / between arrays within a subfamily / between
                           versions within an array (cross-validated) / recurrent but unstructured / single copies
  label_positions          position label from the partition (invariant, single-copy only, rare, ancestral, array-specific,
                           within-array structured, unlinked, mixed)
  regime_call              family regime from the summed partition
  group_label_share        how much of the between-array variation follows a label of the arrays (candidate centromere / arm, chromosome)
  rarefied_single_copy_rate  single-copy changes per copy and position at a common number of copies (exact, hypergeometric)
  single_copy_events       the single-copy changes of an array as (copy, position, from, to, 5' base, 3' base)
  spectrum_summary         12 types per available base, transitions / transversions, GC>AT vs AT>GC, CpG effect
  mh_rate_ratio            stratified (Mantel-Haenszel) rate ratio with a bootstrap interval over strata
  order_call               one answer per array on the ORDER of versions (one version / shuffled-like / domains / alternating /
                           repeating motif), tested against shuffled and first-order Markov strings
  detector_row             a row with the common detector columns first
Base codes: 0 A, 1 C, 2 G, 3 T, 4 no base. M = copies x positions (int8), as satutils.seq.project gives."""
import collections
import numpy as np
BS = 'ACGT'; DET = ['detector', 'genome', 'locus', 'chrom', 'start0', 'end', 'item', 'count', 'frequency', 'confidence', 'evidence']
def detector_row(detector, genome, locus, chrom='NA', start0='NA', end='NA', item='NA', count='NA', frequency='NA', confidence='NA', evidence=None, **own):
    """row (dict) with the common detector columns first (detector, genome, locus, chrom, start0, end, item, count, frequency, confidence,
    evidence as 'key=value;key=value'), then the caller's own columns."""
    ev = ';'.join(f'{k}={v}' for k, v in (evidence or {}).items()) or 'NA'
    r = dict(detector=detector, genome=genome, locus=locus, chrom=chrom, start0=start0, end=end, item=item, count=count, frequency=frequency, confidence=confidence, evidence=ev); r.update(own); return r
def onehot(M):
    """copies x (positions * 4) float32 indicator of the base states (column 4*j + b); a copy without a base at j has four zeros"""
    n, L = M.shape; OH = np.zeros((n, L * 4), np.float32)
    for b in range(4): OH[:, b::4] = (M == b)
    return OH
def ss_groups(OH, lab, k):
    """within-group sum of squares on base states (sum over the four bases of n*p*(1-p)), per group and position (k x L), and the
    count table (k x L x 4). OH = onehot(M); lab = group index of every copy (0..k-1)."""
    from scipy.sparse import csr_matrix
    n = len(lab); S = csr_matrix((np.ones(n, np.float32), (np.asarray(lab), np.arange(n))), shape=(k, n)); C = np.asarray(S @ OH, dtype=np.float64).reshape(k, -1, 4); m = C.sum(2)
    return m - (C ** 2).sum(2) / np.maximum(m, 1), C
def ss_counts(C):
    """sum of squares on base states from a count table (..., 4)"""
    m = C.sum(-1); return m - (C ** 2).sum(-1) / np.maximum(m, 1)
def cv_versions(X, min_second=0.05, min_share=0.02, max_diff=0.15, linked=False, absorb=True):
    """versions of one array in three ways for a cross-validated partition: from all variable positions, from the even-ranked ones
    (fold A) and from the odd-ranked ones (fold B) (satutils.versions.call_versions on the column subsets; thresholds are those of
    call_versions: min_second 0.05, min_share 0.02, max_diff 0.15, absorb True = a haplotype one position from a 3x larger one is
    counted with it). A position of fold A is then judged with the versions of fold B and the reverse, so a position never helps
    to define the versions that explain it. Returns (labels_all, labels_A, labels_B, positions_A, positions_B); -1 = unplaced."""
    from satutils.versions import call_versions
    from satutils.positions import variable_positions
    n = len(X); z = np.zeros(n, int); pos = np.array(variable_positions(X, min_second), int)
    if len(pos) == 0 or n < 6: return z, z, z, pos[:0], pos[:0]
    kw = dict(min_second=min_second, min_share=min_share, max_diff=max_diff, linked=linked, absorb=absorb)
    la = call_versions(X, **kw)[0]; pa, pb = pos[0::2], pos[1::2]
    lA = call_versions(X[:, pa], **kw)[0] if len(pa) else z; lB = call_versions(X[:, pb], **kw)[0] if len(pb) else z
    return la, lA, lB, pa, pb
def hierarchical_partition(X, sub, arr, n_perm=0, seed=0, version_kw=None, min_cov=0.8):
    """AMOVA-like partition of the variation of every position of the monomer, on base states.
    X = copies x positions; sub, arr = subfamily and array of every copy (any hashable; a group = one (subfamily, array) pair).
    Levels and sums of squares per position (SS = sum over bases of n*p*(1-p) inside the groups of a level):
      between subfamilies            SS_total - SS_within_subfamilies
      between arrays in a subfamily  SS_within_subfamilies - SS_within_groups
      between versions in an array   SS_within_groups - SS_within_versions; versions are called inside each group (cv_versions) and a
                                     position is judged with versions defined WITHOUT it (other fold), unplaced copies = one more group
      single copies                  SS_within_versions - the same after removing bases carried by exactly one copy of the whole sample
      recurrent, unstructured        what is left (a base carried by >= 2 copies that no level explains: unlinked variants, repeated
                                     changes, errors, versions that could not be resolved)
    'adj_*' = the level's SS minus (its degrees of freedom x residual mean square) (>= 0), as share of SS_total; the recurrent share
    takes what the adjustment gives back, so the five shares of a position sum to 1 (NaN where SS_total = 0).
    n_perm > 0: p_arr = copies permuted between the arrays of their subfamily; p_ver = copies permuted between the versions of their
    array ((1 + number of permutations with SS >= observed) / (1 + n_perm)); null means are returned for the family totals.
    Positions with a base in < min_cov (0.8) of the copies are 'valid' = False.
    Give every array a fair weight by capping the copies per array BEFORE the call (the caller's cap; record it).
    Returns dict of per-position arrays (n, sst, ss_sub, ss_arr, ss_ver, ss_single, ss_rec, adj_sub, adj_arr, adj_ver, adj_single,
    adj_rec, p_arr, p_ver, valid, major (base code), minor_freq, nonmajor (copies), single_cells, groups_polymorphic, groups_fixed_other)
    plus 'groups' (list of (sub, arr)), 'group_n', 'group_sub', 'C2' (groups x positions x 4), 'k' (subfamilies, groups, versions),
    'null_arr_mean', 'null_ver_mean' (family sums), 'unplaced' (share of copies), 'n_versions' per group."""
    rng = np.random.default_rng(seed); N, L = X.shape; kw = version_kw or {}
    subs = sorted(set(sub)); si = {s: i for i, s in enumerate(subs)}; ls = np.array([si[s] for s in sub])
    gk = sorted(set(zip(sub, arr))); gi = {g: i for i, g in enumerate(gk)}; lg = np.array([gi[g] for g in zip(sub, arr)]); G = len(gk); gsub = np.array([si[g[0]] for g in gk])
    OH = onehot(X); tot = OH.sum(0, dtype=np.float64); T = tot.reshape(L, 4); n = T.sum(1); sst = n - (T ** 2).sum(1) / np.maximum(n, 1)
    w1 = ss_groups(OH, ls, len(subs))[0].sum(0); w2g, C2 = ss_groups(OH, lg, G); w2 = w2g.sum(0)
    labs = [np.zeros(N, int) for _ in range(3)]; owner = [[], [], []]; sel = np.zeros((G, L), np.int8); unp = 0; nv = []
    for g in range(G):
        idx = np.where(lg == g)[0]; la, lA, lB, pa, pb = cv_versions(X[idx], **kw); unp += int((la < 0).sum()); nv.append(int(la.max()) + 1)
        sel[g, pa] = 2; sel[g, pb] = 1                       # a fold-A position is judged with the fold-B versions (set 2), and the reverse
        for t, l in enumerate((la, lA, lB)):
            l = np.where(l < 0, l.max() + 1, l); labs[t][idx] = l + len(owner[t]); owner[t] += [g] * (int(l.max()) + 1)
    owner = [np.array(o) for o in owner]
    def w3(O, labs_):
        out = np.zeros((G, L))
        for t in range(3):
            s = ss_groups(O, labs_[t], len(owner[t]))[0]; a = np.zeros((G, L)); np.add.at(a, owner[t], s); out += np.where(sel == t, a, 0)
        return out.sum(0)
    v3 = w3(OH, labs); single_col = (tot == 1); OHs = OH * (~single_col)[None, :].astype(np.float32); v3s = w3(OHs, labs); del OHs
    k1, k2, k3 = len(subs), G, len(owner[0]); ms = v3 / np.maximum(n - k3, 1)
    b_sub, b_arr, b_ver, b_sing = sst - w1, w1 - w2, w2 - v3, v3 - v3s
    with np.errstate(invalid='ignore', divide='ignore'):
        a_sub = np.maximum(0, b_sub - (k1 - 1) * ms) / sst; a_arr = np.maximum(0, b_arr - (k2 - k1) * ms) / sst; a_ver = np.maximum(0, b_ver - (k3 - k2) * ms) / sst
        a_sing = np.maximum(0, b_sing) / sst; a_rec = np.maximum(0, 1 - a_sub - a_arr - a_ver - a_sing)
    p_arr = np.full(L, np.nan); p_ver = np.full(L, np.nan); na_m = nv_m = float('nan')
    if n_perm:
        ge_a = np.zeros(L); ge_v = np.zeros(L); na = []; nvv = []
        for _ in range(n_perm):
            if k2 > k1:
                lp = lg.copy()
                for s in range(k1):
                    i = np.where(ls == s)[0]; lp[i] = lg[rng.permutation(i)]
                x = w1 - ss_groups(OH, lp, G)[0].sum(0); ge_a += x >= b_arr - 1e-9; na.append(x.sum())
            lp3 = [l.copy() for l in labs]
            for g in range(G):
                i = np.where(lg == g)[0]; q = rng.permutation(i)
                for t in range(3): lp3[t][i] = labs[t][q]
            x = w2 - w3(OH, lp3); ge_v += x >= b_ver - 1e-9; nvv.append(x.sum())
        if na: p_arr = (1 + ge_a) / (1 + n_perm); na_m = float(np.mean(na))
        p_ver = (1 + ge_v) / (1 + n_perm); nv_m = float(np.mean(nvv))
    major = T.argmax(1); nonmaj = n - T.max(1); s2 = np.sort(C2, 2); gp = (s2[:, :, -2] >= 2).sum(0); gf = ((C2.argmax(2) != major[None, :]) & (C2.sum(2) > 0)).sum(0)
    return dict(n=n, sst=sst, ss_sub=b_sub, ss_arr=b_arr, ss_ver=b_ver, ss_single=b_sing, ss_rec=v3s, adj_sub=a_sub, adj_arr=a_arr, adj_ver=a_ver, adj_single=a_sing, adj_rec=a_rec,
                p_arr=p_arr, p_ver=p_ver, valid=n >= min_cov * N, major=major, minor_freq=nonmaj / np.maximum(n, 1), nonmajor=nonmaj, single_cells=single_col.reshape(L, 4).sum(1),
                groups_polymorphic=gp, groups_fixed_other=gf, groups=gk, group_n=np.bincount(lg, minlength=G), group_sub=gsub, C2=C2, k=(k1, k2, k3), null_arr_mean=na_m, null_ver_mean=nv_m,
                unplaced=unp / max(N, 1), n_versions=nv)
LABELS = ['invariant', 'single-copy only', 'rare', 'ancestral', 'array-specific', 'within-array structured', 'unlinked', 'mixed', 'not read']
def label_positions(part, min_var=0.02, t_dom=0.5):
    """label of every position from hierarchical_partition. Thresholds: min_var (0.02) = share of copies not carrying the main base
    from which a position counts as variable; t_dom (0.5) = share of the position's variation one level must hold to name it.
      not read                 base in too few copies
      invariant                every copy carries the same base
      single-copy only         every other base is carried by exactly one copy (new changes or errors)
      rare                     some other base in >= 2 copies but below min_var (small inherited variant or repeated change: not decided)
      ancestral                >= t_dom between subfamilies
      array-specific           >= t_dom between arrays of a subfamily
      within-array structured  >= t_dom between versions inside arrays
      unlinked                 >= t_dom recurrent but unstructured
      mixed                    variable, no level reaches t_dom"""
    out = []; names = ['ancestral', 'array-specific', 'within-array structured', 'unlinked']
    for j in range(len(part['n'])):
        if not part['valid'][j]: out.append('not read'); continue
        if part['nonmajor'][j] == 0: out.append('invariant'); continue
        if part['nonmajor'][j] == part['single_cells'][j]: out.append('single-copy only'); continue
        if part['minor_freq'][j] < min_var: out.append('rare'); continue
        v = [part['adj_sub'][j], part['adj_arr'][j], part['adj_ver'][j], part['adj_rec'][j]]; b = int(np.argmax(v)); out.append(names[b] if v[b] >= t_dom else 'mixed')
    return out
def family_shares(part):
    """shares of the family's summed variation (valid positions): dict sub, arr, ver, rec, single (sum 1), from the adjusted SS"""
    v = part['valid'] & (part['sst'] > 0); s = part['sst'][v]; tot = s.sum()
    if tot <= 0: return dict(sub=float('nan'), arr=float('nan'), ver=float('nan'), rec=float('nan'), single=float('nan'))
    return {k: float((part['adj_' + k][v] * s).sum() / tot) for k in ('sub', 'arr', 'ver', 'rec', 'single')}
def regime_call(sh, n_groups, r_dom=0.5):
    """family regime from family_shares. r_dom (0.5) = share that names the regime.
      single array: versions / unlinked / single copies   one group only: no between-array level to estimate; named by the largest within part
      subfamily-structured   between subfamilies + between arrays >= r_dom and the subfamily part is the larger
      array-private          between subfamilies + between arrays >= r_dom and the array part is the larger
      within-array versions  versions >= r_dom (variation shared across arrays as versions that sit together in arrays)
      unlinked               recurrent unstructured >= r_dom
      new changes            single copies >= r_dom
      mixed                  none of these"""
    if sh['sub'] != sh['sub']: return 'no variation'
    w = {'versions': sh['ver'], 'unlinked': sh['rec'], 'single copies': sh['single']}
    if n_groups < 2: return 'single array: ' + max(w, key=w.get)
    if sh['sub'] + sh['arr'] >= r_dom: return 'subfamily-structured' if sh['sub'] > sh['arr'] else 'array-private'
    if sh['ver'] >= r_dom: return 'within-array versions'
    if sh['rec'] >= r_dom: return 'unlinked'
    if sh['single'] >= r_dom: return 'new changes'
    return 'mixed'
def group_label_share(C2, group_sub, group_label, n_perm=200, seed=0):
    """how much of the between-array (within subfamily) sum of squares follows a label of the arrays (e.g. candidate centromere / arm,
    chromosome). C2 = groups x positions x 4 counts, group_sub = subfamily index per group, group_label = label per group. Only
    subfamilies holding >= 2 different labels are informative. Null: labels permuted between the groups of a subfamily.
    Returns dict(between_arrays_ss, label_ss, share, null_mean_share, excess_share, p, informative_groups)."""
    rng = np.random.default_rng(seed); gs = np.asarray(group_sub); gl = np.asarray(group_label); inf = [s for s in set(gs.tolist()) if len(set(gl[gs == s].tolist())) >= 2]
    keep = np.isin(gs, inf)
    if not keep.any(): return dict(between_arrays_ss=0.0, label_ss=float('nan'), share=float('nan'), null_mean_share=float('nan'), excess_share=float('nan'), p=float('nan'), informative_groups=0)
    C = C2[keep]; gs = gs[keep]; gl = gl[keep]
    def within(keys):
        d = {}
        for i, k in enumerate(keys): d[k] = d[k] + C[i] if k in d else C[i].copy()
        return sum(ss_counts(v).sum() for v in d.values())
    w1 = within(list(gs.tolist())); w2 = sum(ss_counts(c).sum() for c in C); obs = w1 - within(list(zip(gs.tolist(), gl.tolist()))); nul = []
    for _ in range(n_perm):
        p = gl.copy()
        for s in inf:
            i = np.where(gs == s)[0]; p[i] = gl[rng.permutation(i)]
        nul.append(w1 - within(list(zip(gs.tolist(), p.tolist()))))
    ba = w1 - w2; nul = np.array(nul)
    return dict(between_arrays_ss=float(ba), label_ss=float(obs), share=float(obs / ba) if ba > 0 else float('nan'), null_mean_share=float(nul.mean() / ba) if ba > 0 else float('nan'),
                excess_share=float((obs - nul.mean()) / ba) if ba > 0 else float('nan'), p=float((1 + (nul >= obs - 1e-9).sum()) / (1 + n_perm)), informative_groups=int(keep.sum()))
def rarefied_single_copy_rate(C, depths=(50, 100, 200, 400), valid=None):
    """single-copy changes per copy and position, made comparable between arrays of different size.
    C = positions x 4 count table of ONE array (or one version of one array). A single-copy change at depth m = a base, not the main
    base of the position, carried by exactly one of m copies drawn without replacement; its expected number is exact:
    sum over positions and non-main bases of hypergeom.pmf(1; n, c, m) (c = copies with that base, n = copies with a base).
    The count splits into bases unique in the whole array (c = 1; each contributes m / n) and rare shared bases (c >= 2), whose
    contribution falls as m grows: a rate that keeps falling with m is rare shared variants, a flat one is single copies.
    Returns dict: n (median copies with a base), positions, full_events (c = 1), full_rate (per copy and position, depth = all copies),
    rate_<m> and unique_part_<m> (the c = 1 part) for every depth m (NaN when < 80 % of the positions have >= m copies)."""
    from scipy.stats import hypergeom
    C = np.asarray(C, float)
    if valid is not None: C = C[np.asarray(valid, bool)]
    n = C.sum(1); ok = n > 0; C = C[ok]; n = n[ok]; mj = C.argmax(1); Cm = C.copy(); Cm[np.arange(len(C)), mj] = 0
    k1 = float((Cm == 1).sum()); out = dict(n=float(np.median(n)) if len(n) else 0.0, positions=int(len(n)), full_events=int(k1), full_rate=k1 / n.sum() if len(n) else float('nan'))
    for m in depths:
        use = n >= m
        if not len(n) or use.sum() < 0.8 * len(n): out[f'rate_{m}'] = float('nan'); out[f'unique_part_{m}'] = float('nan'); continue
        cc = Cm[use]; nn = np.repeat(n[use][:, None], 4, 1); p = np.where(cc > 0, hypergeom.pmf(1, nn, cc, m), 0.0)
        out[f'rate_{m}'] = float(p.sum() / (m * use.sum())); out[f'unique_part_{m}'] = float(((cc == 1) * m / nn).sum() / (m * use.sum()))
    return out
def single_copy_events(X, ref=None):
    """the single-copy changes of one array: bases carried by exactly one copy and different from the reference base of the copy at
    that position. ref = None: the array's main base; or a copies x positions array (e.g. the consensus of each copy's version).
    Returns (list of (copy index, position, from base, to base, base before, base after) (codes; 4 where the copy has no
    neighbouring base), per-copy number of such changes)."""
    n, L = X.shape; C = np.stack([(X == b).sum(0) for b in range(4)], 1); mj = C.argmax(1); ev = []; per = np.zeros(n, int)
    for b in range(4):
        for j in np.where(C[:, b] == 1)[0]:
            i = int(np.where(X[:, j] == b)[0][0]); fr = int(mj[j] if ref is None else ref[i, j])
            if fr == b or fr > 3: continue
            ev.append((i, int(j), fr, b, int(X[i, j - 1]) if j else 4, int(X[i, j + 1]) if j + 1 < L else 4)); per[i] += 1
    return ev, per
TYPES = [(a, b) for a in range(4) for b in range(4) if a != b]; TS = {(0, 2), (2, 0), (1, 3), (3, 1)}
def spectrum_summary(cnt, avail, cpg_events=None, cpg_avail=None, noncpg_avail=None):
    """cnt = {(from, to): events} (codes), avail = opportunity per from-base (length 4: copy-positions, or positions).
    Returns dict: rate_<X>><Y> for the 12 types (events per available base), events, ts_tv (count ratio; 0.5 expected when all 12
    types are equally likely), gc_to_at / at_to_gc (rates per available G+C / A+T: C>A, C>T, G>A, G>T vs A>C, A>G, T>C, T>G) and
    their ratio 'gc_at_bias', equilibrium_gc = at_to_gc / (at_to_gc + gc_to_at); cpg_effect = rate of C>T + G>A at CpG sites over
    the rate at C or G outside CpG (when cpg_events, cpg_avail, noncpg_avail are given)."""
    cnt = {k: float(cnt.get(k, 0)) for k in TYPES}; av = np.asarray(avail, float); o = {}
    for a, b in TYPES: o[f'rate_{BS[a]}>{BS[b]}'] = cnt[(a, b)] / av[a] if av[a] > 0 else float('nan')
    ts = sum(v for k, v in cnt.items() if k in TS); tv = sum(v for k, v in cnt.items() if k not in TS); o['events'] = ts + tv; o['ts_tv'] = ts / tv if tv else float('nan')
    g2a = (cnt[(1, 0)] + cnt[(1, 3)] + cnt[(2, 0)] + cnt[(2, 3)]) / (av[1] + av[2]) if av[1] + av[2] > 0 else float('nan')
    a2g = (cnt[(0, 1)] + cnt[(0, 2)] + cnt[(3, 1)] + cnt[(3, 2)]) / (av[0] + av[3]) if av[0] + av[3] > 0 else float('nan')
    o['gc_to_at'] = g2a; o['at_to_gc'] = a2g; o['gc_at_bias'] = g2a / a2g if a2g else float('nan'); o['equilibrium_gc'] = a2g / (a2g + g2a) if a2g + g2a > 0 else float('nan')
    if cpg_events is not None and cpg_avail and noncpg_avail:
        non = cnt[(1, 3)] + cnt[(2, 0)] - cpg_events; o['cpg_effect'] = (cpg_events / cpg_avail) / (non / noncpg_avail) if non > 0 else float('nan')
    return o
def mh_rate_ratio(ea, xa, eb, xb, n_boot=2000, seed=0):
    """stratified rate ratio A / B (Mantel-Haenszel): ea, eb = events, xa, xb = exposure (copy-positions or copies) per stratum (e.g.
    per array). RR = sum(ea * xb / (xa + xb)) / sum(eb * xa / (xa + xb)). Interval = 2.5-97.5 % of a bootstrap over strata (n_boot
    2000). Returns dict(rr, lo, hi, strata, events_a, events_b)."""
    ea, xa, eb, xb = (np.asarray(v, float) for v in (ea, xa, eb, xb)); ok = (xa > 0) & (xb > 0); ea, xa, eb, xb = ea[ok], xa[ok], eb[ok], xb[ok]
    if not len(ea): return dict(rr=float('nan'), lo=float('nan'), hi=float('nan'), strata=0, events_a=0, events_b=0)
    num = ea * xb / (xa + xb); den = eb * xa / (xa + xb); rr = num.sum() / den.sum() if den.sum() > 0 else float('nan'); rng = np.random.default_rng(seed); bs = []
    for _ in range(n_boot):
        i = rng.integers(0, len(ea), len(ea)); d = den[i].sum()
        if d > 0: bs.append(num[i].sum() / d)
    lo, hi = (np.percentile(bs, [2.5, 97.5]) if len(bs) > 20 and len(ea) > 1 else (float('nan'), float('nan')))
    return dict(rr=float(rr), lo=float(lo), hi=float(hi), strata=int(len(ea)), events_a=int(ea.sum()), events_b=int(eb.sum()))
def _runs(x):
    return int(1 + (x[1:] != x[:-1]).sum()) if len(x) else 0
def _prominence(x, top):
    p = np.array([float((x[:-k] == x[k:]).mean()) for k in range(1, top + 1)])
    if len(p) < 3: return 0.0, 0, p
    pr = p[1:-1] - 0.5 * (p[:-2] + p[2:]); b = int(pr.argmax()); return float(pr[b]), b + 2, p
def order_call(s, n_null=100, seed=3, max_lag=30, z_cut=3.0, one_version=0.95, min_placed=0.5, prom_min=0.05, cov_margin=0.02, min_copies=30, motif_len=14):
    """ONE answer per array on the order of its monomer versions. s = the array as a string of versions in genome order ('x' =
    unplaced copy; dropped before testing). Three tests, each against the same copies in shuffled order (n_null shuffles):
      runs      number of runs of one version; z < -z_cut (3) = DOMAINS (the same version stays together), z > z_cut = neighbours
                differ more than chance (alternating)
      period    share of copies with the same version k copies further on, as a PEAK: value at lag k minus the mean of lags k-1 and
                k+1 (a domain gives a smooth decay and no peak); periodic when the best peak is above every shuffled string and
                >= prom_min (0.05)
      motifs    share of the array inside words of 2..motif_len versions repeated head to tail >= 3 times
                (satutils.versions.tandem_motifs); present when above the 95th percentile of the shuffled strings + cov_margin (0.02);
                the same against strings drawn from the array's own first-order Markov chain (keeps who follows whom, so
                'beyond_markov' = order longer than pairs)
    Answer: 'too few copies' (< min_copies placed), 'unresolved' (< min_placed of the copies placed), 'one version' (largest
    >= one_version), else 'domains + repeating motif', 'repeating motif', 'domains', 'alternating', 'shuffled-like'.
    Returns dict(call, copies, placed_share, versions, top_share, runs_z, period, period_peak, period_null_max, motif_share,
    motif_null95, motif_markov95, beyond_markov, top_motifs, same_next, chance)."""
    from satutils.versions import tandem_motifs, canonical_rotation
    rng = np.random.default_rng(seed); t = s.replace('x', ''); n = len(t); cnt = collections.Counter(t)
    o = dict(call='', copies=len(s), placed_share=round(n / max(len(s), 1), 3), versions=len(cnt), top_share=round(max(cnt.values()) / n, 3) if n else 0.0, runs_z=float('nan'), period=0, period_peak=float('nan'),
             period_null_max=float('nan'), motif_share=float('nan'), motif_null95=float('nan'), motif_markov95=float('nan'), beyond_markov='NA', top_motifs='none', same_next=float('nan'), chance=float('nan'))
    if n < min_copies: o['call'] = 'too few copies'; return o
    if n < min_placed * len(s): o['call'] = 'unresolved'; return o
    if o['top_share'] >= one_version or len(cnt) < 2: o['call'] = 'one version'; return o
    x = np.frombuffer(t.encode(), dtype='S1'); top = max(3, min(max_lag, n // 4)); r0 = _runs(x); pk, per, prof = _prominence(x, top); mot, cov = tandem_motifs(t, motif_len)
    nr = []; npk = []; ncov = []
    for _ in range(n_null):
        y = rng.permutation(x); nr.append(_runs(y)); npk.append(_prominence(y, top)[0]); ncov.append(tandem_motifs(y.tobytes().decode(), motif_len)[1])
    al = sorted(cnt); ix = {c: i for i, c in enumerate(al)}; q = np.array([ix[c] for c in t]); Tm = np.ones((len(al), len(al))) * 1e-9
    np.add.at(Tm, (q[:-1], q[1:]), 1); Tm = np.cumsum(Tm / Tm.sum(1, keepdims=True), 1); mcov = []
    for _ in range(n_null):
        u = rng.random(n); z = np.empty(n, int); z[0] = q[rng.integers(n)]
        for i in range(1, n): z[i] = min(int(np.searchsorted(Tm[z[i - 1]], u[i])), len(al) - 1)
        mcov.append(tandem_motifs(''.join(al[i] for i in z), motif_len)[1])
    sd = float(np.std(nr)) or 1.0; zr = (r0 - float(np.mean(nr))) / sd; wc = collections.Counter()
    for i, m, r, w in mot: wc[canonical_rotation(w)] += m * r
    periodic = pk > max(npk) and pk >= prom_min; motif = cov > np.percentile(ncov, 95) + cov_margin; dom = zr < -z_cut
    o.update(runs_z=round(zr, 2), period=per if periodic else 0, period_peak=round(pk, 3), period_null_max=round(max(npk), 3), motif_share=round(cov, 3), motif_null95=round(float(np.percentile(ncov, 95)), 3),
             motif_markov95=round(float(np.percentile(mcov, 95)), 3), beyond_markov='yes' if cov > np.percentile(mcov, 95) + cov_margin else 'no', top_motifs=';'.join(f'{w}x{v // len(w)}' for w, v in wc.most_common(4)) or 'none',
             same_next=round(float(prof[0]), 3), chance=round(sum((v / n) ** 2 for v in cnt.values()), 3))
    o['call'] = 'domains + repeating motif' if dom and (periodic or motif) else 'repeating motif' if periodic or motif else 'domains' if dom else 'alternating' if zr > z_cut else 'shuffled-like'
    return o
if __name__ == '__main__':
    import os, sys
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    rng = np.random.default_rng(1); L = 60; base = rng.integers(0, 4, L).astype(np.int8)
    def mut(s, pos, k=1): s = s.copy(); s[pos] = (s[pos] + k) % 4; return s
    # 2 subfamilies (differ at 0-4), 3 arrays each (array-specific position 10 + array), 2 versions per array (20-23 linked),
    # position 40 changes in 30 % of the copies without any structure, single copies changed at 45-56
    X = []; sub = []; arr = []; u = 0
    for si in range(2):
        for ai in range(3):
            a0 = mut(mut(base, list(range(5))) if si else base, [10 + ai + 3 * si])
            for c in range(120):
                r = mut(a0, [20, 21, 22, 23]) if c % 3 == 0 else a0.copy()
                if rng.random() < 0.3: r = mut(r, [40])
                X.append(r); sub.append(f'V{si}'); arr.append(f'a{si}{ai}')
    X = np.array(X, np.int8)
    for j in (45, 46, 47): X[7 * j, j] = (X[7 * j, j] + 2) % 4
    P = hierarchical_partition(X, sub, arr, n_perm=20); lab = label_positions(P)
    assert (lab[0], lab[10], lab[20], lab[40], lab[30], lab[45]) == ('ancestral', 'array-specific', 'within-array structured', 'unlinked', 'invariant', 'single-copy only'), (lab[0], lab[10], lab[20], lab[40], lab[30], lab[45])
    assert P['p_arr'][10] < 0.06 and P['p_ver'][21] < 0.06 and P['p_ver'][40] > 0.05
    sh = family_shares(P); assert abs(sum(sh.values()) - 1) < 1e-6; print('partition test ok', {k: round(v, 3) for k, v in sh.items()}, regime_call(sh, 6))
    C = np.zeros((10, 4)); C[:, 0] = 200; C[0, 1] = 1; C[1, 2] = 1; C[2, 3] = 20            # two unique bases and one shared variant in 10 positions
    r = rarefied_single_copy_rate(C, (50, 100)); assert r['full_events'] == 2 and r['rate_50'] > r['rate_100'] > r['full_rate'] and abs(r['unique_part_50'] - (1 / 201 + 1 / 201) / 10) < 1e-9
    print('rarefaction test ok', {k: round(v, 6) for k, v in r.items()})
    assert order_call('ABC' * 60)['call'] == 'repeating motif' and order_call('A' * 90 + 'B' * 90)['call'] == 'domains' and order_call(''.join(rng.choice(list('AB'), 300)))['call'] == 'shuffled-like'; print('order test ok')
    m = mh_rate_ratio([20, 40], [100, 200], [10, 20], [100, 200]); assert abs(m['rr'] - 2) < 1e-9; print('rate ratio test ok')
    ev, per = single_copy_events(np.array([[0, 1, 2]] * 5 + [[0, 3, 2]], np.int8)); assert ev == [(5, 1, 1, 3, 0, 2)]; print('events test ok')
    g = group_label_share(P['C2'], P['group_sub'], ['x', 'y', 'y', 'x', 'x', 'y'], n_perm=50); assert 0 <= g['share'] <= 1; print('label share test ok', round(g['share'], 3), g['p'])
