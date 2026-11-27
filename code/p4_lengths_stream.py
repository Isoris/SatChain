"""p4_lengths_stream.py (2026-11-17, pattern 4): UNIT LENGTH AS DATA. Streams 03_monomer_copies.tsv (out/ and new03_<G>; one row at a
time, only lengths are kept) and gives, per complex family of <defs>/classes_families.tsv, the distribution of copy lengths over ALL
confident copies (complete, step-03 identity >= MINID), by subfamily, letter and array.
LENGTH CLASS = a mode of the family's copy-length distribution: modes are taken from the most frequent length downwards; a mode opens a
class when it lies >= TOL = max(TOLBP bp, TOLPCT % of the mode) from every class already open and the lengths within TOL / 2 of it hold
>= MINSHARE of the copies (and >= MINN copies). Copies go to the nearest class within TOL, else 'other'. A family is MULTIMODAL with
>= 2 classes. Thresholds swept (TOLPCT 1 / 2 / 5 %, MINSHARE 1 / 2 / 5 / 10 %) with two discriminators:
  adjacency   copies of a minority class followed in the genome by a copy of the same class (lag 1; and lag 2), against the number
              expected when the classes are shuffled inside each array. Real length variants are inherited in blocks (ratio > 1) or
              alternate as parts of a higher-order unit (lag 1 < 1 and lag 2 > 1); noise gives 1 at both lags.
  definition  share of copies whose length class is the main class of their letter / array (how much the definitions already hold).
Outputs in <P4>/<tag>/<G>/: length_families.tsv, length_by_group.tsv, length_hist.tsv, length_sweep.tsv
usage: p4_lengths_stream.py <G> <denovo_final dir of G> <tag>"""
import sys, os, csv, collections, array
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p4_common as C
G, D, TAG = sys.argv[1:4]; MINID = 80.0; TOLBP = 3; TOLPCT = 2.0; MINSHARE = 0.05; MINN = 8; MINFAM = 30
O = f'{C.OUT}/{TAG}/{G}'; os.makedirs(O, exist_ok=True)
cls = {}; cid = {}; cinfo = []
for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t'):
    if r['sequence_type'] != 'complex': continue
    cid[(r['array_id'], r['monomer_class'])] = len(cinfo); cinfo.append((r['family'], r['subfamily'], r['letter']))
gallery = set()
for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'): gallery.add(r['family'])
# ---- stream: per array the copies in genome order: length, class index, monomer index (to know which copies touch)
A = {}
for d in (f'{C.V}/out/fClaHyb_{G}_satellites', f'{C.V}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd)
        ia, ic, ii, ico, il, im, ist, ien = (h.index(x) for x in ('array_id', 'monomer_class', 'best_alignment_identity', 'complete_or_truncated', 'observed_length_bp', 'monomer_index', 'genomic_start_0based', 'genomic_end'))
        for r in rd:
            k = cid.get((r[ia], r[ic]))
            if k is None or r[ico] != 'complete': continue
            try:
                if float(r[ii]) < MINID: continue
                ln = int(r[il]); s0 = int(r[ist]); e0 = int(r[ien])
            except ValueError: continue
            a = A.get(r[ia])
            if a is None: a = A[r[ia]] = (array.array('H'), array.array('L'), array.array('L'), array.array('L'))
            a[0].append(min(ln, 65535)); a[1].append(k); a[2].append(s0); a[3].append(e0)
print(G, 'arrays', len(A), 'copies', sum(len(a[0]) for a in A.values()), flush=True)
# ---- per family: arrays of (length, letter index, array index, touching-next flag)
F = collections.defaultdict(list)
for aid, (ln, kk, s0, e0) in A.items():
    ln = np.frombuffer(ln, np.uint16).astype(np.int32); kk = np.frombuffer(kk, np.uint32 if array.array('L').itemsize == 4 else np.uint64).astype(np.int64)
    s0 = np.frombuffer(s0, np.uint32 if array.array('L').itemsize == 4 else np.uint64).astype(np.int64); e0 = np.frombuffer(e0, np.uint32 if array.array('L').itemsize == 4 else np.uint64).astype(np.int64)
    o = np.argsort(s0, kind='stable'); ln, kk, s0, e0 = ln[o], kk[o], s0[o], e0[o]; fam = np.array([cinfo[k][0] for k in kk])
    for f in set(fam):
        m = fam == f; F[f].append((aid, ln[m], kk[m], s0[m], e0[m]))
del A
def classes(L, tolpct, minshare): return C.length_classes(L, TOLBP, tolpct, minshare, MINN)
def assign(L, modes, tolpct): return C.assign_length_class(L, modes, TOLBP, tolpct)
def adjacency(parts, lab, lag): return C.adjacency_of_classes([(p[3], p[4]) for p in parts], lab, lag)
def purity(g, lab):
    """share of copies in the main class of their group, and Cramer's V of group x class"""
    ug, gi = np.unique(g, return_inverse=True); ul, li = np.unique(lab, return_inverse=True); T = np.zeros((len(ug), len(ul))); np.add.at(T, (gi, li), 1)
    N = T.sum(); pur = T.max(1).sum() / N
    if min(T.shape) < 2: return round(float(pur), 4), 'NA'
    E = T.sum(1, keepdims=True) * T.sum(0, keepdims=True) / N; chi = ((T - E) ** 2 / np.where(E > 0, E, 1)).sum()
    return round(float(pur), 4), round(float(np.sqrt(chi / (N * (min(T.shape) - 1)))), 3)
RAT = [(1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2), (1, 4), (4, 1), (3, 4), (4, 3)]
FR = []; GR = []; HI = []; SW = collections.defaultdict(lambda: [0, 0, 0.0, 0.0, 0.0, 0.0, 0, 0])
for f in sorted(F, key=lambda f: -sum(len(p[1]) for p in F[f])):
    parts = F[f]; L = np.concatenate([p[1] for p in parts]); N = len(L)
    if N < MINFAM: continue
    kk = np.concatenate([p[2] for p in parts]); sub = np.array([cinfo[k][1] for k in kk]); let = np.array([cinfo[k][2] for k in kk]); arr = np.concatenate([[p[0]] * len(p[1]) for p in parts])
    for tp in (1.0, 2.0, 5.0):
        for ms in (0.01, 0.02, 0.05, 0.10):
            md = classes(L, tp, ms); lb = assign(L, md, tp); s = SW[(tp, ms)]; s[0] += 1; s[6] += f in gallery
            if len(md) >= 2:
                s[1] += 1; s[7] += f in gallery; o1, e1 = adjacency(parts, lb, 1); o2, e2 = adjacency(parts, lb, 2); s[2] += o1; s[3] += e1; s[4] += o2; s[5] += e2
    md = classes(L, TOLPCT, MINSHARE); lb = assign(L, md, TOLPCT); sh = [float((lb == j).mean()) for j in range(len(md))]
    o1, e1 = adjacency(parts, lb, 1); o2, e2 = adjacency(parts, lb, 2); q = np.percentile(L, [25, 50, 75])
    rat = []
    for j, m in enumerate(md[1:], 1):
        for a, b in RAT:
            if abs(m * b / a - md[0]) <= 0.03 * md[0]: rat.append(f'{m}={a}/{b}x{md[0]}'); break
    cl = np.where(lb >= 0, lb, len(md)); pl = purity(let, cl); pa = purity(arr, cl); ps = purity(sub, cl)
    mixed = 0; na = 0
    p = 0
    for aid, ln, *_ in parts:
        x = lb[p:p + len(ln)]; p += len(ln)
        if len(ln) >= 20: na += 1; mixed += int(sum((x == j).mean() >= 0.05 for j in range(len(md))) >= 2)
    FR.append(dict(genome=G, family=f, in_gallery=int(f in gallery), copies=N, arrays=len(parts), subfamilies=len(set(sub)), letters=len(set(let)), modal_length=md[0], median_length=int(q[1]), q25=int(q[0]), q75=int(q[2]),
                   min_length=int(L.min()), max_length=int(L.max()), length_classes=len(md), multimodal=int(len(md) >= 2), class_modes=';'.join(str(m) for m in md), class_shares=';'.join(f'{x:.3f}' for x in sh),
                   share_other=round(float((lb < 0).mean()), 4), class_differences_bp=';'.join(str(m - md[0]) for m in md[1:]) or 'NA', simple_ratio_to_main=';'.join(rat) or 'none',
                   main_class_share=round(sh[0], 4), purity_by_subfamily=ps[0], cramers_v_subfamily=ps[1], purity_by_letter=pl[0], cramers_v_letter=pl[1], purity_by_array=pa[0], cramers_v_array=pa[1],
                   arrays_20plus=na, arrays_with_two_classes=mixed, adjacent_same_minor_obs=int(o1), adjacent_same_minor_exp=round(e1, 2), adjacency_ratio_lag1=round(o1 / e1, 3) if e1 > 0 else 'NA',
                   lag2_same_minor_obs=int(o2), lag2_same_minor_exp=round(e2, 2), adjacency_ratio_lag2=round(o2 / e2, 3) if e2 > 0 else 'NA'))
    for level, g in (('subfamily', sub), ('letter', let), ('array', arr)):
        for u in sorted(set(g)):
            m = g == u; x = L[m]
            if len(x) < MINN: continue
            qq = np.percentile(x, [25, 50, 75]); c = collections.Counter(x.tolist()).most_common(1)[0]
            GR.append(dict(genome=G, family=f, level=level, group=u, copies=len(x), median_length=int(qq[1]), q25=int(qq[0]), q75=int(qq[2]), modal_length=c[0], modal_share=round(c[1] / len(x), 3),
                           class_shares=';'.join(f'{md[j]}:{(lb[m] == j).mean():.3f}' for j in range(len(md))), main_class_of_group=md[int(np.argmax([(lb[m] == j).sum() for j in range(len(md))]))]))
    if f in gallery or len(md) >= 2:
        for level, g in (('all', np.array(['all'] * N)), ('subfamily', sub), ('letter', let)):
            for u in sorted(set(g)):
                for v, c in sorted(collections.Counter(L[g == u].tolist()).items()): HI.append(dict(genome=G, family=f, level=level, group=u, length_bp=v, copies=c))
C.wr(f'{O}/length_families.tsv', FR); C.wr(f'{O}/length_by_group.tsv', GR); C.wr(f'{O}/length_hist.tsv', HI)
C.wr(f'{O}/length_sweep.tsv', [dict(genome=G, tol_percent=tp, min_share=ms, families=s[0], multimodal=s[1], gallery_families=s[6], gallery_multimodal=s[7], adjacent_same_minor_obs=int(s[2]), adjacent_same_minor_exp=round(s[3], 1),
                                   adjacency_ratio_lag1=round(s[2] / s[3], 3) if s[3] else 'NA', lag2_obs=int(s[4]), lag2_exp=round(s[5], 1), adjacency_ratio_lag2=round(s[4] / s[5], 3) if s[5] else 'NA') for (tp, ms), s in sorted(SW.items())])
mm = [r for r in FR if r['multimodal']]; gm = [r for r in mm if r['in_gallery']]
print(f'{G}: {len(FR)} complex families with >= {MINFAM} confident copies; multimodal {len(mm)}; gallery families {sum(r["in_gallery"] for r in FR)}, multimodal {len(gm)}')
