"""p4_relate_definitions.py (2026-11-17, pattern 4): indel events against the definitions (subfamily V, letter L, variant a / b).
Reads <P4>/<tag>/<G>/aln/<family>.pkl (p4_align_events.py) and the definitions directory.
1. LINKED POSITIONS, CLASSIFIED. Every linked ('diagnostic') position of the definition (old projection = satutils.seq.project, which
   drops inserted bases; family level: diagnostic_positions.tsv; letter level: recomputed with the rule of copy_variants.py) gets one class:
     inside_deletion        the position lies inside a called deletion whose carriers are the copies that differ there (r2 >= R2EV)
     next_to_indel          <= W bp from a called event with the same carriers (r2 >= R2EV): depends on how the gap is placed
     shift_only             no longer variable when the copy is aligned with affine gaps (the column was made by a shifted alignment)
     with_indel_elsewhere   a substitution whose copies also carry a called event > W bp away (same lineage, real substitution)
     substitution           none of these
   The first three are INDEL-DRIVEN. W is swept (table position_event_distance.tsv gives the distance of every linked pair).
2. GROUPS WITHOUT INDEL-DRIVEN COLUMNS. The positional split of denovo_final.py (top level: average linkage on the share of differing
   linked positions, k 2..12, finest k within 0.02 of the best silhouette, silhouette >= 0.30, >= 3 linked positions and > 2 x the
   permuted null, groups >= 2 % of copies) is repeated (a) on the old projection, (b) on the insertion-keeping alignment, (c) on (b)
   with the indel-driven columns removed. Result per family: kept (a split is left in (c) and one of its cuts, k 2..12, reproduces the
   subfamilies: adjusted Rand index >= ARIMIN = 0.7), changed (a split is left but no cut reproduces them, although a cut of (a) did
   and >= 1 linked position is indel-driven), changed by the alignment alone (same, but no indel-driven position), not comparable
   (no cut of (a) reproduced the class-level groups either), or lost (no split left). The same for the variants inside letters (rule of copy_variants.py: k 2..6, silhouette >= 0.5,
   groups >= 5 %).
3. LENGTH VARIANTS. For every pair of sibling groups (subfamilies of a family, letters of a subfamily, variants of a letter; >= MING
   sampled copies each): called events carried by >= FIX of one group and <= 1 - FIX of the other (fixed differences), their net
   length, the median copy lengths, and the substitution differences between the two group consensuses outside indel-driven columns.
   A pair is a LENGTH VARIANT pair when a fixed event is >= max(3 bp, 2 % of the unit) long, or when the median copy lengths differ
   by that much and >= FIX of the copies of one group but <= 1 - FIX of the other lie beyond the half-way length (insertions of
   variable size at one place are several events, none of them fixed); 'length only' when the consensuses
   differ at <= SUBMAX other positions, else 'length + substitutions'.
Outputs in <P4>/<tag>/<G>/: diagnostic_positions_classified.tsv, position_event_distance.tsv, subfamily_recluster.tsv,
variant_recluster.tsv, group_pairs.tsv
usage: p4_relate_definitions.py <G> <denovo_final dir of G> <tag>"""
import sys, os, csv, collections, pickle, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p4_common as C
from satutils import seq as SQ, positions as PO
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_score, adjusted_rand_score
G, D, TAG = sys.argv[1:4]; O = f'{C.OUT}/{TAG}/{G}'
R2EV = 0.5; W = 10; WS = (0, 2, 5, 10, 20, 50); ARIMIN = 0.7; MING = 8; FIX = 0.8; SUBMAX = 1; MINCOP = 100; MINL = 60
fams, seqs, cop, var = C.load_defs(D)
dpo = collections.defaultdict(list)
for r in C.rd(f'{D}/diagnostic_positions.tsv'): dpo[r['family']].append(int(r['rep_position_1based']) - 1)
lvar = {r['letter']: r for r in C.rd(f'{D}/letter_variants.tsv')}
def split(M, keep, kmax, minsil, minor, null):
    """the positional split rule. Returns dict(status, silhouette, k, labels (0 = minor), n_linked)"""
    n = M.shape[0]; out = dict(status='no linked positions', silhouette='NA', k=1, labels=np.ones(n, int), n_linked=len(keep), null=null, cuts={})
    if len(keep) < 3 or len(keep) <= 2 * null: return out
    K = M[:, keep]; ok = K < 4; Dm = np.zeros((n, n), np.float32)
    for i in range(n):
        both = ok[i] & ok; Dm[i] = ((K[i] != K) & both).sum(1) / np.maximum(both.sum(1), 1)
    Dm = (Dm + Dm.T) / 2; np.fill_diagonal(Dm, 0); Z = linkage(squareform(Dm, checks=False), 'average'); sc = []
    for k in range(2, kmax + 1):
        lab = fcluster(Z, k, 'maxclust')
        if len(set(lab)) > 1: sc.append((float(silhouette_score(Dm, lab, metric='precomputed')), k, lab)); out['cuts'][k] = lab
    del Dm, Z
    if not sc: return out
    b = max(sc, key=lambda x: x[0]); b = max((x for x in sc if x[0] >= b[0] - 0.02), key=lambda x: x[1]); out['silhouette'] = round(b[0], 3)
    size = collections.Counter(b[2]); major = [a for a, v in size.most_common() if v >= max(minor * n, 5)]
    if b[0] < minsil or len(major) < 2: out['status'] = 'silhouette below threshold'; return out
    nm = {a: i + 1 for i, a in enumerate(major)}; out.update(status='split', k=len(major), labels=np.array([nm.get(a, 0) for a in b[2]])); return out
def classify(Mn, E, events, cols, L, w):
    """class of each column in cols on the rows given; returns {col: (class, event name, r2, distance)}"""
    n = Mn.shape[0]; res = {}; cand = set(PO.variable_positions(Mn))
    Ef = E.astype(np.float32); se = Ef.sum(0); ve = se / n * (1 - se / n)
    for c in cols:
        col = Mn[:, c]; cb = np.bincount(col[col < 5], minlength=5); maj = cb.argmax(); a = (col != maj).astype(np.float32); sa = a.sum(); va = sa / n * (1 - sa / n)
        best = (0.0, None, 10 ** 9)
        if va > 0 and E.shape[1]:
            cov = (a @ Ef) / n - sa / n * se / n
            with np.errstate(invalid='ignore', divide='ignore'): r2 = np.where(ve > 0, cov ** 2 / (va * ve), 0.0)
            for j in np.where(r2 >= R2EV)[0]:
                e = events[j]; l = int(e['length_bp'])
                if e['kind'] == 'deletion': r = int(e['deleted_from']) - 1; d = 0 if r <= c < r + l else min(abs(c - r), abs(c - (r + l - 1)))
                else: r = int(e['after_position']); d = min(abs(c - (r - 1)), abs(c - r))
                d = min(d, L - d)
                if d < best[2] or (d == best[2] and r2[j] > best[0]): best = (float(r2[j]), e, d)
        r2b, e, d = best
        if e is not None and d == 0 and e['kind'] == 'deletion': k = 'inside_deletion'
        elif e is not None and d <= w: k = 'next_to_indel'
        elif c not in cand: k = 'shift_only'
        elif e is not None: k = 'with_indel_elsewhere'
        else: k = 'substitution'
        res[c] = (k, e['event'] if e is not None else '', round(r2b, 3), d if e is not None else '')
    return res
DRIVEN = ('inside_deletion', 'next_to_indel', 'shift_only')
def analyse(Mo, Mn, E, events, L, kmax, minsil, minor, keep_old=None):
    """old split, new split, clean split (indel-driven columns removed), and the classification of the old linked positions"""
    nul_o = len(PO.permuted_null(Mo, lambda m: PO.linked_positions(m)[1], seed=11))
    if keep_old is None: keep_old = PO.linked_positions(Mo)[1]
    cn, kn = PO.linked_positions(Mn); nul_n = len(PO.permuted_null(Mn, lambda m: PO.linked_positions(m)[1], seed=11))
    cl_old = classify(Mn, E, events, keep_old, L, W); cl_new = classify(Mn, E, events, cn, L, W)
    Mc = Mn.copy(); drv = [c for c in cn if cl_new[c][0] in DRIVEN]; Mc[:, drv] = 4
    for e in events:                                            # columns inside any called deletion are not counted as substitutions either
        if e['kind'] == 'deletion' and float(e['carrier_share']) >= 0.05: Mc[:, int(e['deleted_from']) - 1:int(e['deleted_to'])] = 4
    kc = PO.linked_positions(Mc)[1]; nul_c = len(PO.permuted_null(Mc, lambda m: PO.linked_positions(m)[1], seed=11))
    return dict(old=split(Mo, keep_old, kmax, minsil, minor, nul_o), new=split(Mn, kn, kmax, minsil, minor, nul_n), clean=split(Mc, kc, kmax, minsil, minor, nul_c), cl_old=cl_old, driven_new=len(drv), Mc=Mc)
def cons(M):
    return np.array([np.bincount(col[col < 4], minlength=4).argmax() if (col < 4).any() else 4 for col in M.T])
DP = []; DIST = []; SF = []; VR = []; GP = []; t0 = time.time()
for nf, f in enumerate(sorted(cop, key=lambda f: -int(fams[f]['confident_bp'])), 1):
    p = f'{O}/aln/{f}.pkl'
    if not os.path.exists(p): continue
    d = pickle.load(open(p, 'rb')); ref = d['ref']; L = len(ref); Mn = d['M']; E = d['E']; events = d['events']; meta = d['meta']; rows = cop[f]; n = len(rows)
    Mo = np.array([SQ.project(ref, C.clean(r['sequence'])) for r in rows])
    sub = np.array([m['subfamily'] for m in meta]); let = np.array([m['subfamily'] + '.' + m['letter'] for m in meta]); vr = np.array([m['variant'] for m in meta]); ln = np.array([m['copy_length_bp'] for m in meta])
    nsub = len(set(sub)); thr = max(3, 0.02 * L)
    # ---- 1 + 2 at the family level
    if n >= MINCOP:
        A = analyse(Mo, Mn, E, events, L, 12, 0.30, 0.02, keep_old=dpo.get(f) or None)
        for c, (k, en, r2, dd) in sorted(A['cl_old'].items()):
            DP.append(dict(genome=G, family=f, level='family (subfamily positions)', group=f, unit_bp=L, position=c + 1, **{'class': k}, indel_driven=int(k in DRIVEN), event=en, r2_with_event=r2, distance_bp=dd))
            if en: DIST.append(dict(genome=G, family=f, level='family', unit_bp=L, position=c + 1, event=en, r2=r2, distance_bp=dd, event_length_bp=en.replace('-', '+').split('+')[1]))
        st = 'no subfamilies before'
        bk = max(((adjusted_rand_score(sub, lab), k) for k, lab in A['clean']['cuts'].items()), default=(0.0, 0)) if A['clean']['status'] == 'split' else ('NA', 'NA')
        ari_c, best_k = bk
        ari_o = adjusted_rand_score(sub, A['old']['labels']) if A['old']['status'] == 'split' else 'NA'
        ari_oc = adjusted_rand_score(A['old']['labels'], A['clean']['labels']) if (A['old']['status'] == 'split' and A['clean']['status'] == 'split') else 'NA'
        base = max((adjusted_rand_score(sub, lab) for lab in A['old']['cuts'].values()), default=0.0); ndr = sum(k in DRIVEN for k, *_ in A['cl_old'].values())
        if nsub >= 2:
            if A['clean']['status'] != 'split': st = 'lost'
            elif ari_c >= ARIMIN: st = 'kept'
            elif base < ARIMIN: st = 'not comparable (copy groups did not match the class-level subfamilies before either)'
            elif ndr == 0: st = 'changed by the alignment alone (no indel-driven column)'
            else: st = 'changed'
        elif A['clean']['status'] == 'split': st = 'no subfamilies before; copy-level split present'
        cl = collections.Counter(k for k, *_ in A['cl_old'].values())
        SF.append(dict(genome=G, family=f, unit_bp=L, copies=n, subfamilies=nsub, linked_positions_definition=len(A['cl_old']), **{'positions_' + k: cl.get(k, 0) for k in ('inside_deletion', 'next_to_indel', 'shift_only', 'with_indel_elsewhere', 'substitution')},
                       indel_driven_positions=sum(cl.get(k, 0) for k in DRIVEN), indel_driven_share=round(sum(cl.get(k, 0) for k in DRIVEN) / max(1, len(A['cl_old'])), 3),
                       old_split=A['old']['status'], old_k=A['old']['k'], old_silhouette=A['old']['silhouette'], new_alignment_split=A['new']['status'], new_alignment_k=A['new']['k'], new_alignment_silhouette=A['new']['silhouette'], new_alignment_linked=A['new']['n_linked'],
                       clean_split=A['clean']['status'], clean_k=A['clean']['k'], clean_silhouette=A['clean']['silhouette'], clean_linked=A['clean']['n_linked'], clean_null=A['clean']['null'],
                       ari_subfamily_vs_old_split=ari_o if ari_o == 'NA' else round(ari_o, 3), ari_subfamily_vs_clean_split=ari_c if ari_c == 'NA' else round(ari_c, 3), ari_old_vs_clean_split=ari_oc if ari_oc == 'NA' else round(ari_oc, 3), clean_cut_that_matches_best=best_k, ari_subfamily_vs_best_old_cut=round(base, 3), subfamily_call=st))
        Mc = A['Mc']; del A
    else:
        Mc = Mn.copy()
    # ---- 2 at the letter level (variants)
    for l in sorted(set(let)):
        key = f'{f}.{l}'; idx = np.where(let == l)[0]
        if len(idx) < MINL or key not in lvar: continue
        had = lvar[key]['status'] == 'variants'
        A = analyse(Mo[idx], Mn[idx], E[idx], events, L, 6, 0.5, 0.05)
        for c, (k, en, r2, dd) in sorted(A['cl_old'].items()):
            DP.append(dict(genome=G, family=f, level='letter (variant positions)', group=key, unit_bp=L, position=c + 1, **{'class': k}, indel_driven=int(k in DRIVEN), event=en, r2_with_event=r2, distance_bp=dd))
            if en: DIST.append(dict(genome=G, family=f, level='letter', unit_bp=L, position=c + 1, event=en, r2=r2, distance_bp=dd, event_length_bp=en.replace('-', '+').split('+')[1]))
        v = vr[idx]; pure = np.array([('|' not in x) and x not in ('-', 'minor') for x in v])
        ari = round(max((adjusted_rand_score(v[pure], lab[pure]) for lab in A['clean']['cuts'].values()), default=0.0), 3) if (had and A['clean']['status'] == 'split' and pure.sum() > 10) else 'NA'
        base = round(max((adjusted_rand_score(v[pure], lab[pure]) for lab in A['old']['cuts'].values()), default=0.0), 3) if pure.sum() > 10 else 0.0; ndr = sum(k in DRIVEN for k, *_ in A['cl_old'].values())
        if had:
            if A['clean']['status'] != 'split': st = 'lost'
            elif ari != 'NA' and ari >= ARIMIN: st = 'kept'
            elif base < ARIMIN: st = 'not comparable (variants not reproduced on the old projection either)'
            elif ndr == 0: st = 'changed by the alignment alone (no indel-driven column)'
            else: st = 'changed'
        else: st = 'no variants before; split present without indel columns' if A['clean']['status'] == 'split' else 'no variants before'
        cl = collections.Counter(k for k, *_ in A['cl_old'].values())
        VR.append(dict(genome=G, family=f, letter=key, unit_bp=L, copies=len(idx), variants_before=lvar[key]['n_variants'] if had else 1, linked_positions_old=len(A['cl_old']), indel_driven_positions=sum(cl.get(k, 0) for k in DRIVEN),
                       **{'positions_' + k: cl.get(k, 0) for k in ('inside_deletion', 'next_to_indel', 'shift_only', 'with_indel_elsewhere', 'substitution')},
                       old_split=A['old']['status'], old_k=A['old']['k'], old_silhouette=A['old']['silhouette'], clean_split=A['clean']['status'], clean_k=A['clean']['k'], clean_silhouette=A['clean']['silhouette'], clean_linked=A['clean']['n_linked'],
                       ari_variants_vs_clean_split=ari, ari_variants_vs_best_old_cut=base, variant_call=st))
        del A
    # ---- 3 sibling pairs
    def pairs(level, parent, labels, idx):
        gs = [(g, idx[labels[idx] == g]) for g in sorted(set(labels[idx]))]; gs = [(g, i) for g, i in gs if len(i) >= MING and '|' not in g and g not in ('-', 'minor')]
        gs.sort(key=lambda x: -len(x[1]))
        for a in range(len(gs)):
            for b in range(a + 1, len(gs)):
                (g1, i1), (g2, i2) = gs[a], gs[b]; fx = []
                for j, e in enumerate(events):
                    f1 = E[i1, j].mean(); f2 = E[i2, j].mean()
                    if (f1 >= FIX and f2 <= 1 - FIX) or (f2 >= FIX and f1 <= 1 - FIX): fx.append((e, 1 if f2 > f1 else -1))
                net = sum(s * int(e['length_bp']) * (1 if e['kind'] == 'insertion' else -1) for e, s in fx); big = [e for e, s in fx if int(e['length_bp']) >= thr]
                c1 = cons(Mc[i1]); c2 = cons(Mc[i2]); sd = int(((c1 != c2) & (c1 < 4) & (c2 < 4)).sum()); m1, m2 = int(np.median(ln[i1])), int(np.median(ln[i2]))
                dm = m2 - m1; sep = False
                if abs(dm) >= thr:                # second route: the two length distributions are apart although no single event is fixed
                    far2 = np.mean((ln[i2] - m1) * np.sign(dm) >= abs(dm) / 2); far1 = np.mean((ln[i1] - m1) * np.sign(dm) >= abs(dm) / 2); sep = bool(far2 >= FIX and far1 <= 1 - FIX)
                route = 'fixed event' if big else ('lengths apart, no single fixed event' if sep else 'none')
                cat = ('length only' if sd <= SUBMAX else 'length + substitutions') if (big or sep) else ('substitutions only' if sd > 0 else 'no fixed difference')
                GP.append(dict(genome=G, family=f, level=level, parent=parent, group_1=g1, group_2=g2, is_main_pair=int(a == 0), copies_1=len(i1), copies_2=len(i2), unit_bp=L, median_length_1=m1, median_length_2=m2, median_length_difference=m2 - m1,
                               fixed_events=';'.join(e['event'] for e, s in fx) or 'none', fixed_length_events=';'.join(f"{e['event']}[{e['type']}]" for e in big) or 'none', net_length_of_fixed_events_bp=net,
                               substitution_differences=sd, length_variant_pair=int(bool(big) or sep), category=cat, length_evidence=route))
    allidx = np.arange(n)
    pairs('subfamily', f, np.array([f + '.' + s for s in sub]), allidx)
    for s in sorted(set(sub)): pairs('letter', f + '.' + s, np.array([f + '.' + x for x in let]), np.where(sub == s)[0])
    for l in sorted(set(let)): pairs('variant', f + '.' + l, np.array([f + '.' + l + '.' + x if ('|' not in x and x not in ('-', 'minor')) else x for x in vr]), np.where(let == l)[0])
    print(f'[{G} {nf}] {f} n={n} {time.time() - t0:.0f}s', flush=True)
C.wr(f'{O}/diagnostic_positions_classified.tsv', DP); C.wr(f'{O}/position_event_distance.tsv', DIST); C.wr(f'{O}/subfamily_recluster.tsv', SF); C.wr(f'{O}/variant_recluster.tsv', VR); C.wr(f'{O}/group_pairs.tsv', GP)
print(G, 'subfamily calls', collections.Counter(r['subfamily_call'] for r in SF)); print(G, 'variant calls', collections.Counter(r['variant_call'] for r in VR))
print(G, 'pairs', collections.Counter((r['level'], r['category']) for r in GP))
