"""denovo_final.py (2026-11-17): the three-level de novo definition settled with the author on 2026-11-17, built from sequence only
(no library, no BLAST, no annotation; annotation layers are separate scripts and never feed this one).
  FAMILY      = denovo_v3.py family (circular identity, average linkage, chance-adjusted cut 75 %) split by its own gap cut
                (family_gap_cut.py: middle of the widest flat stretch of the family's tree between 75 and 88 %, when >= 3 points wide
                and not the first stretch). Piece 1 keeps the family name; further pieces are numbered from 20001 (by confident bp).
  SUBFAMILY   = positional variant group, <family>.V<n>: copies of the family (step-03 identity >= 85, complete; sampled across ALL its
                arrays, <= CAPA per array, <= NS per family) are projected onto the family representative (one column per position);
                diagnostic positions = minor base >= 10 %, gaps < 20 %, r2 >= 0.3 with >= 2 other such positions; copies are clustered on
                them (average linkage on the share of differing diagnostic positions), k = 2..12: the finest partition whose silhouette is
                within KTOL (0.02) of the best one (the silhouette of nested subfamilies is flat over k). Groups are kept
                when: >= MINCOP copies, >= 3 diagnostic positions and more than twice the permuted-column null, silhouette >= MINSIL
                (>= 0.5 'clear', else 'weak'). Otherwise the family has one subfamily (V1). Clusters < 2 % of the copies = 'minor'.
                A recursive split (MAXDEPTH > 1) was tried on 2026-11-17 and goes down to single-array lineages (GarSat03: 18 groups,
                most of one array and one letter), so MAXDEPTH = 1: one split per family. Each CLASS goes to the group holding most of
                its own sampled copies (>= 5 copies; else the group whose diagnostic consensus is nearest to the class consensus), so
                all levels are per class and nest exactly. A split is used only when >= MINPUR (80 %) of the copies sit in their
                class's main group; otherwise the groups cut across classes (variants alternating inside arrays, HOR-like) and are
                not subfamilies. The leaves are the subfamilies.
  LETTER      = inside a subfamily, average linkage on circular identity of the class consensuses, cut max(90, chance threshold):
                <family>.V<n>.L<nn>.
Simple-repeat families (<G>SatMicro_*, <G>SatLowC_*) have one subfamily and one letter. Unsupported classes stay 'unsupported'.
Outputs in <out>/ (same file formats as denovo_v3.py, read by denovo_apply_v3.py, letter_homogeneity.py, msa_top_families.py):
  classes_families.tsv (+ subfamily, family_75), families.tsv, subfamilies.tsv, letters.tsv, letters_book.fa, family_representatives.fa,
  diagnostic_positions.tsv, sampled_copies.tsv, support.tsv / thresholds.tsv (copied), summary.txt
LENGTH FIRST (2026-11-17, switch SATCHAIN_LENGTHFIRST=1; default 0 = the rules above, outputs unchanged). Functions in
satutils_contrib/lengthfirst_utils.py (which joins p4_utils, the rules of p4_relate_definitions.py and p1_utils). With the switch on:
  a. copies are placed on the representative with the insertion-keeping affine alignment (p4_utils.orient / gaps): nothing is dropped
     and the unit start is right for copies with a long insertion or deletion. SATCHAIN_ANCHOR is not used in this mode.
  b. indel events are called per family first (same gap in >= SATCHAIN_LF_MINCAR (5) copies and >= 2 % of the copies). A called event
     >= max(3 bp, 2 % of the unit) is a LENGTH EVENT and is ONE character (carried / not carried, weight 1), added as one column.
     Masked before linked positions are searched: variable columns inside a called deletion or within SATCHAIN_LF_W (10) bp of a called
     event carried by the copies that differ there (r2 >= 0.5), and all columns inside a called deletion carried by >= 5 % of the copies.
     (Columns variable only under the unit-cost alignment are not variable in the affine alignment, so they are not candidates.)
  c. the split (same rule as above) runs on substitution columns + event characters. Every pair of resulting groups is labelled:
     substitutions only / length + substitutions / length only / same sequence, shifted / no fixed difference. Groups of the last
     three kinds are NOT subfamilies: they are joined with their sister (repeated until no such pair is left) and written to
     subfamily_pairs.tsv; length forms (length classes of the copies of each subfamily) go to length_forms.tsv and to subfamilies.tsv;
     shifted readings (unit = n sub-units, one group = the other read k sub-units later; also tested on the groups that the split
     would make before masking) go to shifted_readings.tsv.
  d. letters and all existing tables keep their columns; new columns are added at the end (families.tsv, subfamilies.tsv,
     diagnostic_positions.tsv, sampled_copies.tsv). An event character in diagnostic_positions.tsv has the position of its event.
RESTRICTED LENGTH FIRST (2026-11-18, SATCHAIN_LENGTHFIRST=2): as 1, but the copy matrix stays the old projection (project); the affine
alignment only calls the indel events and measures copy lengths; columns variable only under the old projection (shift-only) are masked
too. Steps b, c, d and the output tables are the same as for 1.
usage: denovo_final.py <G> <denovo_v3 dir of G> <gapcut dir of G> <out dir> [workers=4]"""
import sys, os, csv, random, collections, shutil, time
import numpy as np, edlib
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
NS = 3000; CAPA = 150; MINCOP = 100; MINF = 0.10; R2 = 0.30; GAPMAX = 0.20; MINSIL = 0.30; MINORF = 0.02; MINPUR = 0.80; MAXDEPTH = int(os.environ.get('SATCHAIN_SUBDEPTH', '2')); KTOL = 0.02; SUBSIL = 0.40; SUBMINOR = 0.02; ANCHOR = os.environ.get('SATCHAIN_ANCHOR', '1') == '1'
LFMODE = os.environ.get('SATCHAIN_LENGTHFIRST', '0'); assert LFMODE in ('0', '1', '2'), 'SATCHAIN_LENGTHFIRST must be 0, 1 or 2'; LENGTHFIRST = LFMODE in ('1', '2'); LFW = int(os.environ.get('SATCHAIN_LF_W', '10')); LFMINCAR = int(os.environ.get('SATCHAIN_LF_MINCAR', '5')); LFMINSHARE = float(os.environ.get('SATCHAIN_LF_MINSHARE', '0.02'))
if LENGTHFIRST: from satutils_contrib import lengthfirst_utils as LFU
COMP = str.maketrans('ACGTN', 'TGCAN'); rc = lambda s: s.translate(COMP)[::-1]; B = {c: i for i, c in enumerate('ACGT')}
def project(ref, s):
    best = None
    for q in (s, rc(s)):
        a = edlib.align(ref[:min(len(ref), len(q))], q + q, mode='HW', task='locations')
        if a['editDistance'] >= 0 and (best is None or a['editDistance'] < best[0]): best = (a['editDistance'], q, a['locations'][0][0] % len(q))
    _, q, k = best; q = q[k:] + q[:k]
    cig = edlib.align(q, ref, mode='NW', task='path')['cigar']; row = np.full(len(ref), 4, np.int8); i = j = 0; num = ''
    for ch in cig:
        if ch.isdigit(): num += ch; continue
        n = int(num); num = ''
        if ch in '=X':
            for _ in range(n): row[j] = B.get(q[i], 4); i += 1; j += 1
        elif ch == 'I': i += n
        elif ch == 'D': j += n
    return row
def project_anchored(ref, s, nxt, prv):
    """2026-11-17 copy-end repair. The copy is not rotated on itself: the family representative (the ruler) is searched as a whole unit
    in the copy followed by the next unit of the genome (or, for the other orientation, the copy and the unit before it), so both ends
    of the unit come from real neighbouring sequence and the ruler decides where the unit starts. Returns (row, unit sequence as cut by
    the ruler, start of the unit inside the step-03 copy, 1) or the circular projection (row, s, -1, 0) when no neighbour touches the
    copy or the anchored match is poor (> 30 % edits)."""
    Lr = len(ref); best = None
    for tgt in ((s + nxt[:Lr]) if nxt else None, (rc(s) + rc(prv[-Lr:])) if prv else None):
        if not tgt: continue
        a = edlib.align(ref, tgt, mode='HW', task='path')
        if a['editDistance'] < 0 or a['locations'][0][0] >= len(s): continue
        if best is None or a['editDistance'] < best[0]: best = (a['editDistance'], tgt, a['locations'][0][0], a['locations'][0][1], a['cigar'])
    if best is None or best[0] > 0.3 * Lr: return project(ref, s), s, -1, 0
    _, tgt, st, en, cig = best; row = np.full(Lr, 4, np.int8); i = st; j = 0; num = ''
    for ch in cig:
        if ch.isdigit(): num += ch; continue
        n = int(num); num = ''
        if ch in '=X':
            for _ in range(n): row[j] = B.get(tgt[i], 4); i += 1; j += 1
        elif ch == 'I': j += n               # base of the ruler missing in the copy
        elif ch == 'D': i += n               # extra base in the copy
    return row, tgt[st:en + 1], st, 1
def diag(M):
    n, L = M.shape; cand = []; ind = []
    for c in range(L):
        col = M[:, c]; ok = col < 4
        if ok.mean() < 1 - GAPMAX: continue
        cnt = np.bincount(col[ok], minlength=4); o = np.argsort(-cnt)
        if cnt[o[1]] / ok.sum() >= MINF: cand.append(c); ind.append(np.where(ok, (col == o[1]).astype(np.float32), np.nan))
    if len(cand) < 3: return cand, []
    X = np.array(ind); ok = ~np.isnan(X); X0 = np.where(ok, X, 0); r2 = np.zeros((len(cand), len(cand)))
    for a in range(len(cand)):
        both = ok[a] & ok; nb = both.sum(1).astype(float); nb[nb < 30] = np.nan
        sa = (X0[a] * both).sum(1); sb = (X0 * both).sum(1); sab = (X0[a] * X0 * both).sum(1)
        cov = sab / nb - sa / nb * sb / nb; va = sa / nb * (1 - sa / nb); vb = sb / nb * (1 - sb / nb)
        with np.errstate(invalid='ignore', divide='ignore'): r2[a] = np.where((va > 0) & (vb > 0), cov ** 2 / (va * vb), 0)
        r2[a, a] = 0
    r2 = np.nan_to_num(r2)
    return cand, [cand[a] for a in range(len(cand)) if (r2[a] >= R2).sum() >= 2]
def lengthfirst_finish(P, r, cleaf, leaf, ckey):
    """LENGTH FIRST, after the split of one family (P = lengthfirst_utils.prepare output; r = result of the split; cleaf = class ->
    group; leaf = group of every copy; ckey = class of every copy). Labels every pair of groups (copies taken by their class's group),
    joins the groups that are not separated by substitutions (length only / same sequence, shifted / no fixed difference) with
    their larger sister and repeats until no such pair is left; cleaf and leaf are changed in place. Returns (r, record) where r
    is 'split' or the reason why one subfamily is left, and record holds the pair labels, the length forms per group, the shifted
    readings and per-copy lengths / events."""
    import itertools
    n = len(ckey); L = P['L']; nsub, bnd = LFU.subunits(P['ref']); final_of = {}; reasons = []; pairs = []; shifted = []
    def groups():
        g = collections.defaultdict(list)
        for i, k in enumerate(ckey): g[cleaf[k]].append(i)
        return g
    rnd = 0
    while r == 'split':
        rnd += 1; g = groups(); paths = sorted(set(cleaf.values()), key=lambda p: (-len(g[p]), p)); par = {p: p for p in paths}; hit = False
        def find(p):
            while par[p] != p: p = par[p]
            return p
        for p in pairs: p['final'] = 0
        for a, b in itertools.combinations(paths, 2):
            lab = LFU.pair_label(P, g[a], g[b])
            if nsub > 1 and min(len(g[a]), len(g[b])) >= LFU.MING:
                ph = LFU.phase_pair(P['ref'], bnd, P['M'][g[a]], P['M'][g[b]])
                if ph['artefact']:
                    lab['category'] = 'same sequence, shifted'
                    shifted.append(dict(group=a, copies_1=len(g[a]), copies_2=len(g[b]), n_sub_units=nsub, sub_unit_bp=round(L / nsub, 1), shift_sub_units=ph['k'], differences_in_place=ph['D0'],
                                        differences_when_shifted=ph['Dk'], positions_compared=ph['compared'], found_in='groups of the split', action='joined with the sister group (not a subfamily)'))
            mg = lab['category'] in LFU.MERGE
            pairs.append(dict(round=rnd, final=1, group_1=a, group_2=b, action=('joined: ' + lab['category']) if mg else 'two subfamilies', **lab))
            if mg:
                reasons.append(lab['category'])
                if find(a) != find(b): par[find(b)] = find(a); hit = True
        if not hit: break
        mp = {p: find(p) for p in paths}
        for p in list(final_of): final_of[p] = mp.get(final_of[p], final_of[p])
        for p in paths: final_of.setdefault(p, mp[p])
        for k in cleaf: cleaf[k] = mp[cleaf[k]]
        for i in range(n):
            if leaf[i] in mp: leaf[i] = mp[leaf[i]]
        if len(set(cleaf.values())) < 2:
            rs = set(reasons); r = {'length only': 'groups differ by length only', 'same sequence, shifted': 'groups are one sequence read shifted', 'no fixed difference': 'groups have no fixed difference'}[reasons[0]] if len(rs) == 1 else 'groups not separated by substitutions'
    g = groups(); forms = {p: LFU.length_forms(P, ix) for p, ix in g.items()}
    if nsub > 1:                                   # check on the groups that the split would make BEFORE masking (they are not used)
        Mr = P['M']; keep = diag(Mr)[1]; rg = np.random.default_rng(11); Mp = Mr.copy()
        for c in range(Mr.shape[1]): Mp[:, c] = rg.permutation(Mp[:, c])
        G_ = LFU.positional_groups(Mr, keep, len(diag(Mp)[1]), 12, MINSIL, MINORF)
        if G_['status'] == 'split':
            ids = [a for a in sorted(set(G_['labels'])) if a > 0]
            for a, b in itertools.combinations(ids, 2):
                ia = np.where(G_['labels'] == a)[0]; ib = np.where(G_['labels'] == b)[0]
                if min(len(ia), len(ib)) < LFU.MING: continue
                ph = LFU.phase_pair(P['ref'], bnd, Mr[ia], Mr[ib])
                if ph['artefact']:
                    shifted.append(dict(group=collections.Counter(cleaf[ckey[i]] for i in list(ia) + list(ib)).most_common(1)[0][0], copies_1=len(ia), copies_2=len(ib), n_sub_units=nsub, sub_unit_bp=round(L / nsub, 1), shift_sub_units=ph['k'],
                                        differences_in_place=ph['D0'], differences_when_shifted=ph['Dk'], positions_compared=ph['compared'], found_in='groups of the split before masking',
                                        action='no subfamily: these groups are not made once the columns next to indels are masked'))
    le = P['length_events']; ev = P['events']
    rec = dict(pairs=pairs, shifted=shifted, forms=forms, final_of=final_of, events_called=len(ev), length_events=len(le), masked=len(P['masked']), n_sub_units=nsub, joined=len({p for p, q in final_of.items() if p != q}),
               chars={L + x: (ev[j]['name'], max(1, ev[j]['r'] + (1 if ev[j]['kind'] == 'D' else 0))) for x, j in enumerate(le)}, copy_len=[int(x) for x in P['lengths']],
               copy_events=[';'.join(ev[j]['name'] for j in le if P['E'][i, j]) or 'none' for i in range(n)])
    return r, rec
def subfam(args):
    """one family: recursive positional split. Returns (family, info, class -> leaf path, copy leaf paths, top diagnostic positions)"""
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    from sklearn.metrics import silhouette_score
    F, refseq, cseq, ckey, classes, nxts, prvs = args; n = len(cseq)
    info = dict(copies=n, variable=0, diagnostic=0, null=0, k=1, silhouette=float('nan'), status='one subfamily (too few copies)', agreement=float('nan'), depth=0, k_scores='NA')
    one = {k: () for k in classes}
    if n < MINCOP: return F, info, one, [()] * n, []
    P = None
    if LFMODE == '2': P = LFU.prepare_restricted(refseq, cseq, project, LFW, LFMINCAR, LFMINSHARE); M = P['Mx']      # restricted: old projection
    elif LENGTHFIRST: P = LFU.prepare(refseq, cseq, LFW, LFMINCAR, LFMINSHARE); M = P['Mx']
    elif ANCHOR:
        pa = [project_anchored(refseq, s, a, b) for s, a, b in zip(cseq, nxts, prvs)]; M = np.array([x[0] for x in pa])
        info['units'] = [x[1] for x in pa]; info['shift'] = [x[2] for x in pa]; info['anchored'] = sum(x[3] for x in pa)
    else: M = np.array([project(refseq, s) for s in cseq])
    crow = {k: LFU.class_row(P, sq) for k, sq in classes.items()} if P else {k: project(refseq, sq) for k, sq in classes.items()}
    cidx = collections.defaultdict(list)
    for i, k in enumerate(ckey): cidx[k].append(i)
    leaf = [()] * n; cleaf = dict(one); top = {}; pur = []
    def split(idx, cls, path):
        """idx: copy indices of this node; cls: classes of this node. Returns True when the node was split."""
        if len(idx) < MINCOP or len(cls) < 2 or len(path) >= MAXDEPTH: return 'too few copies'
        Ms = M[idx]; cand, keep = diag(Ms)
        rg = np.random.default_rng(11 + len(path)); Mp = Ms.copy()
        for c in range(Ms.shape[1]): Mp[:, c] = rg.permutation(Mp[:, c])
        nul = len(diag(Mp)[1])
        if not path: top.update(variable=len(cand), diagnostic=len(keep), null=nul, keep=keep)
        if len(keep) < 3 or len(keep) <= 2 * nul: return 'no linked positions'
        K = Ms[:, keep]; ok = K < 4; m = len(idx); Dm = np.zeros((m, m), np.float32)
        for i in range(m):
            both = ok[i] & ok; Dm[i] = ((K[i] != K) & both).sum(1) / np.maximum(both.sum(1), 1)
        Dm = (Dm + Dm.T) / 2; np.fill_diagonal(Dm, 0); Z = linkage(squareform(Dm, checks=False), 'average'); best = None; sc = []
        for k in range(2, 13):
            lab = fcluster(Z, k, 'maxclust')
            if len(set(lab)) < 2: continue
            s = silhouette_score(Dm, lab, metric='precomputed'); sc.append((float(s), k, lab))
            if best is None or s > best[0]: best = (s, k, lab)
        if best: best = max((x for x in sc if x[0] >= best[0] - KTOL), key=lambda x: x[1])      # finest partition within KTOL of the best silhouette
        if not path and best: top['silhouette'] = round(float(best[0]), 3); top['k_scores'] = ';'.join(f'{k}:{v:.2f}' for v, k, _ in sc)
        if best is None or best[0] < (SUBSIL if path else MINSIL): return 'silhouette below threshold'
        s, k, lab = best; size = collections.Counter(lab); major = [a for a, v in size.items() if v >= max((SUBMINOR if path else MINORF) * n, 5)]
        if not path: top['raw'] = [int(a) for a in lab]
        if len(major) < 2: return 'silhouette below threshold'
        cons = {a: np.array([np.bincount(col[col < 4], minlength=4).argmax() if (col < 4).any() else 4 for col in K[lab == a].T]) for a in major}
        pos = {i: x for x, i in enumerate(idx)}; assign = {}; good = tot = 0
        for key in cls:
            mine = collections.Counter(int(lab[pos[i]]) for i in cidx.get(key, ()) if i in pos); w = sum(mine.values())
            if w: tot += w; good += mine.most_common(1)[0][1]
            mj = [(v, a) for a, v in mine.items() if a in cons]
            if w >= 5 and mj and max(mj)[0] >= 0.5 * w: assign[key] = max(mj)[1]
            else:
                row = crow[key][keep]; okc = row < 4
                d = {a: (((row != c) & okc & (c < 4)).sum() / max(1, (okc & (c < 4)).sum()), -size[a]) for a, c in cons.items()}
                assign[key] = int(min(d, key=d.get))
        purity = good / tot if tot else 0.0
        if purity < MINPUR: return 'groups cut across classes'
        pur.append((purity, tot))
        if len(set(assign.values())) < 2: return 'one group holds all classes'
        for a in major:
            sub_idx = [i for i, l in zip(idx, lab) if l == a]; sub_cls = [key for key, v in assign.items() if v == a]; p2 = path + (int(a),)
            for i in sub_idx: leaf[i] = p2
            for key in sub_cls: cleaf[key] = p2
            if sub_cls: split(sub_idx, sub_cls, p2)
        for i, l in zip(idx, lab):
            if l not in cons: leaf[i] = path + (-1,)
        return 'split'
    r = split(list(range(n)), list(classes), ())
    info.update({k: v for k, v in top.items() if k != 'keep'}); info.setdefault('raw', [0] * n)
    if P: r, info['lf'] = lengthfirst_finish(P, r, cleaf, leaf, ckey)
    if r != 'split': info['status'] = f'one subfamily ({r})'
    else:
        s = info['silhouette']; nl = len(set(cleaf.values()))
        info.update(k=nl, status='clear' if s >= 0.5 else 'weak', agreement=round(sum(p * t for p, t in pur) / sum(t for _, t in pur), 3), depth=max(len(v) for v in cleaf.values()))
    return F, info, cleaf, leaf, top.get('keep', [])
def sdirs(G, R):
    """the step-03 folders (existing set, new set) of a genome, from the genome config (sc5: the prefix of the genome) and no longer a
    fixed 'fClaHyb_<G>' (2026-11-29, RUN1: any configured genome); a genome that is not in the config keeps the old pattern"""
    import os, sys
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path: sys.path.insert(0, here)      # the driver runs python -P: the script folder is not on the path
    import sc5
    try: return sc5.out_dir(G, R), sc5.new_dir(G, R)
    except (KeyError, FileNotFoundError): return f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'
if __name__ == '__main__':
    from scipy.cluster.hierarchy import linkage, fcluster
    G, D75, GC, OUT = sys.argv[1:5]; W = int(sys.argv[5]) if len(sys.argv) > 5 else 4; os.makedirs(OUT, exist_ok=True); t0 = time.time()
    log = open(f'{OUT}/summary.txt', 'w')
    def say(*a):
        m = ' '.join(str(x) for x in a); print(m, flush=True); log.write(m + '\n'); log.flush()
    for f in ('support.tsv', 'thresholds.tsv'): shutil.copy2(f'{D75}/{f}', f'{OUT}/{f}')
    T = {r['length_stratum']: float(r['family_threshold']) for r in csv.DictReader(open(f'{D75}/thresholds.tsv'), delimiter='\t')}
    Tof = lambda L: T.get(ft.stratum(L), 75.0)
    seq = {(r['array_id'], r['monomer_class']): r['sequence'] for r in csv.DictReader(open(f'{D75}/support.tsv'), delimiter='\t')}
    cls = list(csv.DictReader(open(f'{D75}/classes_families.tsv'), delimiter='\t'))
    key = lambda r: (r['array_id'], r['monomer_class'])
    # ---------- 1. families: denovo_v3 family + its gap cut
    piece = {(r['array_id'], r['monomer_class']): r['piece'] for r in csv.DictReader(open(f'{GC}/class_pieces.tsv'), delimiter='\t')}
    gap = {r['family']: r for r in csv.DictReader(open(f'{GC}/family_gap_cut.tsv'), delimiter='\t')}
    pbp = collections.Counter()
    for r in cls:
        p = piece.get(key(r))
        if p and not p.endswith('.P1'): pbp[p] += int(r['good_bp'])
    newname = {p: f'{G}Sat{20001 + i}' for i, (p, _) in enumerate(sorted(pbp.items(), key=lambda x: (-x[1], x[0])))}
    fam = {}; parent = {}
    for r in cls:
        if r['family'] == 'unsupported': continue
        p = piece.get(key(r)); f = newname[p] if p in newname else r['family']; fam[key(r)] = f; parent[f] = r['family']
    rec = {key(r): r for r in cls if r['family'] != 'unsupported'}; gbp = {k: int(r['good_bp']) for k, r in rec.items()}
    mem = collections.defaultdict(list)
    for k, f in fam.items(): mem[f].append(k)
    rep = {f: max(m, key=lambda k: (gbp[k], k)) for f, m in mem.items()}
    stype = {f: rec[m[0]]['sequence_type'] for f, m in mem.items()}
    say(f'{G}: {len(set(parent.values()))} families at 75 % -> {len(mem)} after the gap cut ({len(newname)} new pieces from {len({parent[f] for f in newname.values()})} families)')
    # ---------- 2. copies of the multi-class complex families, sampled across all arrays
    multi = {f for f, m in mem.items() if len(m) > 1 and stype[f] == 'complex'}; want = {k for f in multi for k in mem[f]}
    rng = random.Random(7); res = collections.defaultdict(list); seen = collections.Counter(); meta = {}
    for d in sdirs(G, R):
        with open(d + '/03_monomer_copies.tsv', newline='') as fh:
            rd = csv.reader(fh, delimiter='\t'); h = next(rd); ia, ic, ii, ico, isq, ich, ist = (h.index(x) for x in ('array_id', 'monomer_class', 'best_alignment_identity', 'complete_or_truncated', 'sequence', 'chrom', 'genomic_start_0based'))
            ien, isd = h.index('genomic_end'), h.index('strand'); prev = None      # prev = [array, strand, start, end, stored sequence, item or None]
            for r in rd:
                sq_u = r[isq].upper(); cur = [r[ia], r[isd], r[ist], r[ien], sq_u, None]
                if prev and prev[0] == cur[0] and prev[1] == cur[1] and prev[3] == cur[2]:      # the two copies touch in the genome
                    # stored sequences follow the unit orientation: on '+' the next unit is the genomic next copy, on '-' the genomic previous one
                    if prev[5] is not None: prev[5][4 if cur[1] == '+' else 5] = sq_u
                    touch = prev[4]
                else: touch = None
                prev = cur
                k = (r[ia], r[ic])
                if k not in want or r[ico] != 'complete': continue
                try:
                    if float(r[ii]) < 85: continue
                except ValueError: continue
                b = (fam[k], r[ia]); seen[b] += 1; item = [k, sq_u, r[ich], r[ist], None, None]      # [4] = next unit, [5] = previous unit (unit orientation)
                if touch: item[5 if cur[1] == '+' else 4] = touch
                cur[5] = item
                if len(res[b]) < CAPA: res[b].append(item)
                else:
                    j = rng.randrange(seen[b])
                    if j < CAPA: res[b][j] = item
    byf = collections.defaultdict(list)
    for (f, a), items in res.items(): rng.shuffle(items); byf[f].append(items)
    jobs = []; sample = {}
    for f in sorted(multi, key=lambda f: (-sum(gbp[k] for k in mem[f]), f if LENGTHFIRST else "")):   # length first: ties by name (the old order of ties followed the hash seed)
        arrs = byf.get(f, []); pick = []; i = 0
        while len(pick) < NS and any(i < len(a) for a in arrs):
            for a in arrs:
                if i < len(a) and len(pick) < NS: pick.append(a[i])
            i += 1
        sample[f] = pick
        jobs.append((f, seq[rep[f]], [p[1] for p in pick], [p[0] for p in pick], {k: seq[k] for k in mem[f]}, [p[4] for p in pick], [p[5] for p in pick]))
    say(f'  {len(multi)} multi-class complex families; copies sampled {sum(len(v) for v in sample.values()):,} ({(time.time() - t0) / 60:.1f} min)')
    INFO = {}; CL = {}; CLAB = {}; DP = {}
    with Pool(W) as pool:
        for f, info, cl, lab, keep in pool.imap_unordered(subfam, jobs, chunksize=1): INFO[f] = info; CL[f] = cl; CLAB[f] = lab; DP[f] = keep
    # ---------- 3. subfamily names (V1.. by confident bp of the classes), letters inside subfamilies
    sub = {}; vname = {}
    for f, m in mem.items():
        cl = CL.get(f, {k: () for k in m}); b = collections.Counter()
        for k in m: b[cl[k]] += gbp[k]
        order = {a: i for i, (a, _) in enumerate(sorted(b.items(), key=lambda x: (-x[1], x[0])), 1)}; vname[f] = order
        for k in m: sub[k] = f'{f}.V{order[cl[k]]}'
    smem = collections.defaultdict(list)
    for k, s in sub.items(): smem[s].append(k)
    let = {}
    for s, m in smem.items():
        if len(m) == 1 or stype[fam[m[0]]] != 'complex':
            for k in m: let[k] = (s, 1)
            continue
        m = sorted(m); n = len(m); D = np.zeros((n, n))
        for i in range(n):
            for j in range(i + 1, n): D[i, j] = D[j, i] = max(0.0, ft.pair_id(seq[m[i]], seq[m[j]], 0))
        np.fill_diagonal(D, 100); cut = 100 - max(90.0, float(np.median([Tof(len(seq[k])) for k in m])))
        ll = fcluster(linkage((100 - D)[np.triu_indices(n, 1)], method='average'), cut, 'distance'); b = collections.Counter()
        for k, a in zip(m, ll): b[a] += gbp[k]
        order = {a: i for i, (a, _) in enumerate(sorted(b.items(), key=lambda x: (-x[1], x[0])), 1)}
        for k, a in zip(m, ll): let[k] = (s, order[a])
    lname = {k: f'{s}.L{i:02d}' for k, (s, i) in let.items()}; lmem = collections.defaultdict(list)
    for k, l in lname.items(): lmem[l].append(k)
    # ---------- 4. tables
    idrep = {}
    for f, m in mem.items():
        for k in m: idrep[k] = 100.0 if k == rep[f] or stype[f] != 'complex' else max(0.0, ft.pair_id(seq[k], seq[rep[f]], 0))
    gc = lambda s: round(100 * (s.count('G') + s.count('C')) / len(s), 1); arrs_of = lambda m: len({k[0] for k in m})
    with open(f'{OUT}/classes_families.tsv', 'w', newline='\n') as fh:
        h = list(cls[0]); h2 = h + ['subfamily', 'family_75']; fh.write('\t'.join(h2) + '\n')
        for r in cls:
            k = key(r)
            if k not in fam: fh.write('\t'.join(r[c] for c in h) + '\tunsupported\tunsupported\n'); continue
            x = dict(r); x['family'] = fam[k]; x['letter'] = lname[k]; x['identity_to_representative'] = 'NA' if stype[fam[k]] != 'complex' else f'{idrep[k]:.1f}'
            fh.write('\t'.join(x[c] for c in h) + f'\t{sub[k]}\t{r["family"]}\n')
    fstat = {}
    with open(f'{OUT}/families.tsv', 'w', newline='\n') as fh, open(f'{OUT}/family_representatives.fa', 'w', newline='\n') as fa:
        fh.write('family\tsequence_type\tname_source\tconfident_bp\tn_classes\tn_arrays\tn_subfamilies\tn_letters\tmean_confidence\tstatus\trepresentative\trep_length_bp\trep_GC_percent\tmin_length_bp\tmax_length_bp\t'
                 'cohesion_mean_identity\tcohesion_min_identity\tfamily_threshold\tfamily_75\tgap_cut\tgap_stretch\tpositional_status\tcopies_sampled\tdiagnostic_positions\tpermuted_null\tsilhouette\tclass_copy_agreement\tsilhouette_by_k'
                 + ('\tindel_events_called\tlength_events_called\tlength_event_characters_linked\tcolumns_masked\tgroups_joined\tn_sub_units' if LENGTHFIRST else '') + '\n')
        for f in sorted(mem, key=lambda f: (-sum(gbp[k] for k in mem[f]), f)):
            m = mem[f]; r_ = rep[f]; L = [len(seq[k]) for k in m]; bp = sum(gbp[k] for k in m); p = parent[f]; g = gap.get(p)
            if stype[f] != 'complex': coh = ('NA', 'NA', 'NA', 'simple repeat')
            elif len(m) == 1: coh = ('NA', 'NA', f'{Tof(L[0]):.0f}', 'single class')
            else:
                v = [idrep[k] for k in m if k != r_]; th = float(np.median([Tof(x) for x in L])); coh = (f'{np.mean(v):.1f}', f'{np.min(v):.1f}', f'{th:.0f}', 'coherent' if np.mean(v) >= th else 'loose')
            src = 'motif' if stype[f] != 'complex' else f'gap cut of {p}' if f != p else ('v4.5 reciprocal best' if int(f.replace(G + 'Sat', '') or 0) < 10000 else 'new')
            i = INFO.get(f, dict(copies=0, diagnostic=0, null=0, silhouette=float('nan'), status='one subfamily (single class)' if stype[f] == 'complex' else 'simple repeat', agreement=float('nan')))
            nz = lambda x: 'NA' if x != x else x
            fh.write(f'{f}\t{stype[f]}\t{src}\t{bp}\t{len(m)}\t{arrs_of(m)}\t{len({sub[k] for k in m})}\t{len({lname[k] for k in m})}\t{coh[0]}\t{coh[3]}\t{r_[0]}|{r_[1]}\t{len(seq[r_])}\t{gc(seq[r_])}\t{min(L)}\t{max(L)}\t'
                     f'{coh[0]}\t{coh[1]}\t{coh[2]}\t{p}\t{g["cut"] if g and g["decision"] == "split" else "whole"}\t{(g["stretch_from"] + "-" + g["stretch_to"]) if g and g["decision"] == "split" else "NA"}\t'
                     f'{i["status"]}\t{i["copies"]}\t{i["diagnostic"]}\t{i["null"]}\t{nz(i["silhouette"])}\t{nz(i["agreement"])}\t{i.get("k_scores", "NA")}'
                     + ((('\t' + '\t'.join(str(x) for x in (i['lf']['events_called'], i['lf']['length_events'], sum(c in i['lf']['chars'] for c in DP.get(f, [])), i['lf']['masked'], i['lf']['joined'], i['lf']['n_sub_units']))) if 'lf' in i else '\tNA' * 6) if LENGTHFIRST else '') + '\n')
            fa.write(f'>{f} representative={r_[0]}|{r_[1]} confident_bp={bp} n_classes={len(m)} status={coh[3].replace(" ", "_")}\n{seq[r_]}\n')
            fstat[f] = (bp, coh[3], i['status'])
    with open(f'{OUT}/subfamilies.tsv', 'w', newline='\n') as fh:
        fh.write('subfamily\tfamily\tconfident_bp\tshare_of_family_bp\tn_classes\tn_arrays\tn_letters\trepresentative\trep_length_bp\tidentity_to_family_representative' + ('\tseparated_from_sisters_by\tn_length_forms\tlength_forms' if LENGTHFIRST else '') + '\n')
        def lfsub(s, f):
            """LENGTH FIRST columns of one subfamily: what separates it from each sister; its length forms"""
            lf = INFO.get(f, {}).get('lf')
            if not lf: return '\tNA\tNA\tNA'
            p = {f'{f}.V{i}': a for a, i in vname[f].items()}[s]; sis = []
            for x in lf['pairs']:
                if x['final'] and x['action'] == 'two subfamilies' and p in (x['group_1'], x['group_2']):
                    o = x['group_2'] if p == x['group_1'] else x['group_1']; sis.append((vname[f][o], f"V{vname[f][o]}: {x['category']}"))
            fo = lf['forms'].get(p, [])
            return ('\t' + ('; '.join(t for _, t in sorted(sis)) or 'only subfamily') + f'\t{len(fo) or "NA"}\t'
                    + ('; '.join(f"{x['form_length_bp']} bp ({x['copies']} copies" + ('' if x['difference_to_main_form'] == 'main form' else ', ' + x['difference_to_main_form']) + ')' for x in fo) or 'NA'))
        for s in sorted(smem, key=lambda s: (-sum(gbp[k] for k in smem[s]), s)):
            m = smem[s]; f = fam[m[0]]; r_ = max(m, key=lambda k: (gbp[k], k)); bp = sum(gbp[k] for k in m)
            fh.write(f'{s}\t{f}\t{bp}\t{bp / max(1, fstat[f][0]):.3f}\t{len(m)}\t{arrs_of(m)}\t{len({lname[k] for k in m})}\t{r_[0]}|{r_[1]}\t{len(seq[r_])}\t{"NA" if stype[f] != "complex" else format(idrep[r_], ".1f")}' + (lfsub(s, f) if LENGTHFIRST else '') + '\n')
    with open(f'{OUT}/letters.tsv', 'w', newline='\n') as fh, open(f'{OUT}/letters_book.fa', 'w', newline='\n') as fa:
        fh.write('letter\tsubfamily\tfamily\tconfident_bp\tn_classes\tn_arrays\trepresentative\trep_length_bp\trep_GC_percent\n')
        for l in sorted(lmem, key=lambda l: (-sum(gbp[k] for k in lmem[l]), l)):
            m = lmem[l]; r_ = max(m, key=lambda k: (gbp[k], k)); bp = sum(gbp[k] for k in m)
            fh.write(f'{l}\t{sub[r_]}\t{fam[r_]}\t{bp}\t{len(m)}\t{arrs_of(m)}\t{r_[0]}|{r_[1]}\t{len(seq[r_])}\t{gc(seq[r_])}\n')
            fa.write(f'>{l} representative={r_[0]}|{r_[1]} confident_bp={bp}\n{seq[r_]}\n')
    with open(f'{OUT}/diagnostic_positions.tsv', 'w', newline='\n') as fh:
        fh.write('family\trep_position_1based' + ('\tcharacter' if LENGTHFIRST else '') + '\n')
        for f in sorted(DP):
            if LENGTHFIRST:
                ch_ = INFO[f]['lf']['chars'] if 'lf' in INFO[f] else {}
                [fh.write(f'{f}\t{ch_[c][1]}\tlength event {ch_[c][0]}\n' if c in ch_ else f'{f}\t{c + 1}\tsubstitution\n') for c in DP[f]]
            else: [fh.write(f'{f}\t{c + 1}\n') for c in DP[f]]
    with open(f'{OUT}/sampled_copies.tsv', 'w', newline='\n') as fh:
        fh.write('family\tarray_id\tmonomer_class\tchrom\tstart0\tcopy_variant_group\tclass_subfamily\tcopy_cluster_raw\tletter\tsequence\tunit_start_in_step03_copy' + ('\tcopy_length_bp\tlength_events_carried' if LENGTHFIRST else '') + '\n')
        for f, pick in sample.items():
            if len(pick) < MINCOP: continue
            un = INFO[f].get('units') or [p_[1] for p_ in pick]; sh = INFO[f].get('shift') or [-1] * len(pick)
            xl = [f'\t{a}\t{b}' for a, b in zip(INFO[f]['lf']['copy_len'], INFO[f]['lf']['copy_events'])] if LENGTHFIRST else [''] * len(pick)
            for (k, sq_, ch, st, *_), a, rw, u_, s_, x_ in zip(pick, CLAB[f], INFO[f].get('raw', [0] * len(pick)), un, sh, xl): fh.write(f'{f}\t{k[0]}\t{k[1]}\t{ch}\t{st}\t{("V" + str(vname[f][a])) if a in vname[f] else "minor" if -1 in a else "unplaced"}\t{sub[k].split(".")[-1]}\t{rw}\t{lname[k].split(".")[-1]}\t{u_}\t{s_}{x_}\n')
    if LENGTHFIRST:
        LFI = {f: i['lf'] for f, i in INFO.items() if 'lf' in i}; forder = sorted(LFI, key=lambda f: (-fstat[f][0], f)); vn = lambda f, p: f'{f}.V{vname[f][p]}'
        nform = njoin = nshift = 0; jc = collections.Counter()
        with open(f'{OUT}/length_forms.tsv', 'w', newline='\n') as fh:
            fh.write('family\tsubfamily\tform_length_bp\tcopies\tevent_name\tshare_of_subfamily_copies\tdifference_to_main_form_bp\tlength_events_carried\tunit_bp\tlength_range_bp\tform_kind\n')
            for f in forder:
                for p, fo in sorted(LFI[f]['forms'].items(), key=lambda x: vname[f].get(x[0], 0)):
                    if len(fo) < 2 or p not in vname[f]: continue
                    nform += 1
                    for x in fo: fh.write(f"{f}\t{vn(f, p)}\t{x['form_length_bp']}\t{x['copies']}\t{x['difference_to_main_form']}\t{x['share']}\t{x['difference_to_main_bp']}\t{x['events_carried']}\t{len(seq[rep[f]])}\t{x['length_range_bp']}\t{x['kind']}\n")
        with open(f'{OUT}/subfamily_pairs.tsv', 'w', newline='\n') as fh:
            cols = ('copies_1', 'copies_2', 'median_length_1', 'median_length_2', 'fixed_length_events', 'fixed_events', 'net_length_of_fixed_events_bp', 'substitution_differences', 'length_evidence', 'round')
            fh.write('family\tsubfamily_1\tsubfamily_2\tseparated_by\taction\t' + '\t'.join(cols) + '\n')
            for f in forder:
                fo = LFI[f]['final_of']
                for x in LFI[f]['pairs']:
                    jn = x['action'] != 'two subfamilies'
                    if not (jn or x['final']): continue
                    a = vn(f, fo.get(x['group_1'], x['group_1'])); b = vn(f, fo.get(x['group_2'], x['group_2'])); njoin += jn; jc.update([x['category']] if jn else [])
                    fh.write(f"{f}\t{a}\t{b + (' (joined group)' if jn else '')}\t{x['category']}\t{x['action']}\t" + '\t'.join(str(x[c]) for c in cols) + '\n')
        with open(f'{OUT}/shifted_readings.tsv', 'w', newline='\n') as fh:
            cols = ('n_sub_units', 'sub_unit_bp', 'shift_sub_units', 'copies_1', 'copies_2', 'differences_in_place', 'differences_when_shifted', 'positions_compared', 'found_in', 'action')
            fh.write('family\tsubfamily\t' + '\t'.join(cols) + '\n')
            for f in forder:
                fo = LFI[f]['final_of']
                for x in LFI[f]['shifted']: nshift += 1; fh.write(f"{f}\t{vn(f, fo.get(x['group'], x['group']))}\t" + '\t'.join(str(x[c]) for c in cols) + '\n')
    # ---------- 5. summary
    tot = sum(gbp.values()); cx = [f for f in mem if stype[f] == 'complex']; st = collections.Counter(INFO[f]['status'] for f in multi); sb = collections.Counter()
    for f in multi: sb[INFO[f]['status']] += fstat[f][0]
    say(f'  families {len(mem)} ({len(cx)} complex, {len(mem) - len(cx)} simple-repeat); subfamilies {len(smem)}; letters {len(lmem)}')
    if LENGTHFIRST:
        say(f'  LENGTH FIRST (SATCHAIN_LENGTHFIRST={LFMODE}{" restricted: old projection" if LFMODE == "2" else ""}; neighbourhood {LFW} bp, called event >= {LFMINCAR} copies and >= {LFMINSHARE:.0%}; subfamily depth {MAXDEPTH}; SATCHAIN_ANCHOR not used): {len(LFI)} families tested, '
            f'{sum(1 for x in LFI.values() if x["length_events"])} with called length events ({sum(x["length_events"] for x in LFI.values())} events), {sum(x["masked"] for x in LFI.values())} columns masked')
        say(f'  groups joined with their sister (not subfamilies): {njoin} pairs ({"; ".join(f"{k}: {v}" for k, v in jc.most_common()) or "none"}); subfamilies with >= 2 length forms: {nform}; shifted readings recorded: {nshift}')
    say('  positional status of the multi-class families: ' + '; '.join(f'{k}: {v} ({100 * sb[k] / tot:.1f} % of confident bp)' for k, v in st.most_common()))
    ag = [INFO[f]['agreement'] for f in multi if INFO[f]['status'] in ('clear', 'weak') and INFO[f]['agreement'] == INFO[f]['agreement']]
    if ag: say(f'  class vs own copies agreement (families with groups): median {np.median(ag):.3f}, min {np.min(ag):.3f}')
    for f in sorted(cx, key=lambda f: -fstat[f][0])[:14]:
        i = INFO.get(f); nsub = len({sub[k] for k in mem[f]})
        say(f'   {f}: {fstat[f][0] / 1e6:.2f} Mb, {len(mem[f])} classes, {nsub} subfamilies, {len({lname[k] for k in mem[f]})} letters' + (f'; {i["status"]}, {i["diagnostic"]} diagnostic positions (null {i["null"]}), silhouette {i["silhouette"]}, agreement {i["agreement"]}' if i else ''))
    say(f'done, {(time.time() - t0) / 60:.1f} min')
