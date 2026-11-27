"""copy_variants.py (2026-11-17): fourth level of resolution, below the letter: VARIANTS of the copies inside one letter, with the edit
distance between them (author, 2026-11-17: "add one more level of resolution that is edit distance"; seen in the gallery: MacSat168 has
two versions of its 641-bp monomer mixed in one array, which classes and letters cannot separate because they differ by ~2.5 %).
Family > subfamily > letter are per CLASS (denovo_final.py). A variant is per COPY: classes of step 03 mix the variants.
Per letter with >= MINL sampled copies (denovo_final sampled_copies.tsv): copies projected onto the family representative; diagnostic
positions inside the letter (minor base >= 10 %, gaps < 20 %, r2 >= 0.3 with >= 2 others; permuted-column null); copies clustered on them
(average linkage), k = 2..6, finest partition within 0.02 of the best silhouette; kept when >= 3 linked positions (> 2x null) and
silhouette >= 0.5. Variants holding < 5 % of the copies are 'minor'. Names <letter>.a, .b, ... by size.
Per variant pair: EDIT DISTANCE between the variant consensuses = positions of the representative where the majority states differ
(substitutions and gaps counted apart), and as % of the unit. Per letter: how the variants are spread over arrays.
Outputs <dir>/letter_variants.tsv (one row per letter tested), variant_pairs.tsv, copy_variants.tsv (sampled copies)
usage: copy_variants.py <G> <denovo_final dir of G>"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
from sklearn.metrics import silhouette_score
csv.field_size_limit(1 << 30)
G, D = sys.argv[1:3]; MINL = 60; MINSIL = 0.5; MINV = 0.05; MOSGAIN = 2
fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
seqs = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
byl = collections.defaultdict(list)
for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'): byl[(r['family'], f"{r['family']}.{r['class_subfamily']}.{r['letter']}")].append(r)
L = []; P = []; C = []
for (f, l), rows in sorted(byl.items(), key=lambda kv: -len(kv[1])):
    n = len(rows)
    if n < MINL: continue
    ref = seqs[fams[f]['representative']]; M = np.array([df.project(ref, r['sequence']) for r in rows]); cand, keep = df.diag(M)
    rg = np.random.default_rng(5); Mp = M.copy()
    for c in range(M.shape[1]): Mp[:, c] = rg.permutation(Mp[:, c])
    nul = len(df.diag(Mp)[1]); rec = dict(letter=l, family=f, copies=n, arrays=len({r['array_id'] for r in rows}), unit_bp=len(ref), variable_positions=len(cand), linked_positions=len(keep), permuted_null=nul,
                                          silhouette='NA', n_variants=1, variant_shares='1.00', status='one variant (no linked positions)', max_edit_distance='NA', max_edit_distance_percent='NA', arrays_with_two_or_more_variants='NA')
    rec['mosaic_copies'] = 0; lab = np.ones(n, int)
    if len(keep) >= 3 and len(keep) > 2 * nul:
        K = M[:, keep]; ok = K < 4; Dm = np.zeros((n, n), np.float32)
        for i in range(n):
            both = ok[i] & ok; Dm[i] = ((K[i] != K) & both).sum(1) / np.maximum(both.sum(1), 1)
        Dm = (Dm + Dm.T) / 2; np.fill_diagonal(Dm, 0); Z = linkage(squareform(Dm, checks=False), 'average'); sc = []
        for k in range(2, 7):
            lb = fcluster(Z, k, 'maxclust')
            if len(set(lb)) > 1: sc.append((float(silhouette_score(Dm, lb, metric='precomputed')), k, lb))
        if sc:
            b = max(sc, key=lambda x: x[0]); b = max((x for x in sc if x[0] >= b[0] - 0.02), key=lambda x: x[1]); rec['silhouette'] = round(b[0], 3)
            size = collections.Counter(b[2]); major = [a for a, v in size.most_common() if v >= MINV * n]
            if b[0] >= MINSIL and len(major) >= 2:
                nm = {a: 'abcdefghij'[i] for i, a in enumerate(major[:10])}; lab = b[2]
                cons = {nm[a]: np.array([np.bincount(col, minlength=5).argmax() for col in M[lab == a].T]) for a in nm}
                mx = 0
                for i, x in enumerate(sorted(cons)):
                    for y in sorted(cons)[i + 1:]:
                        d = cons[x] != cons[y]; gp = d & ((cons[x] == 4) | (cons[y] == 4)); sb = int(d.sum() - gp.sum()); mx = max(mx, int(d.sum()))
                        P.append(dict(letter=l, variant_1=f'{l}.{x}', variant_2=f'{l}.{y}', substitutions=sb, gap_positions=int(gp.sum()), edit_distance=int(d.sum()), percent_of_unit=round(100 * d.sum() / len(ref), 2),
                                      positions_1based=';'.join(str(int(p) + 1) for p in np.where(d)[0][:60])))
                pa = collections.defaultdict(set)
                for r, a in zip(rows, lab):
                    if a in nm: pa[r['array_id']].add(nm[a])
                rec.update(n_variants=len(nm), variant_shares=';'.join(f'{nm[a]}:{size[a] / n:.2f}' for a in major[:10]), status='variants', max_edit_distance=mx, max_edit_distance_percent=round(100 * mx / len(ref), 2),
                           arrays_with_two_or_more_variants=f'{sum(1 for v in pa.values() if len(v) > 1)} of {len(pa)}')
                # 2026-11-17 right-hand-side rule (author): a copy can follow one variant on the left of the monomer and another on the
                # right (mosaic). Per copy, on the linked positions: mismatches to the best single variant vs the best two-part model
                # (variant X up to a breakpoint, variant Y after it). Mosaic when the two-part model saves >= MOSGAIN mismatches,
                # leaves <= 1 mismatch, and each side has >= 2 positions where X and Y differ. Name X|Y; breakpoint between two positions.
                vs = sorted(cons); Kc = np.array([cons[x][keep] for x in vs]); nmos = 0
                for r, a, row in zip(rows, lab, M[:, keep]):
                    okc = row < 4; mm = ((Kc != row) & okc & (Kc < 4)).astype(int); single = mm.sum(1); best1 = int(single.min()); name = nm.get(a, 'minor'); bp_ = 'NA'
                    pre = np.cumsum(mm, 1); best = None
                    for j in range(2, len(keep) - 1):
                        lft = pre[:, j - 1]; rgt = single - lft; x = int(lft.argmin()); y = int(rgt.argmin())
                        if x == y: continue
                        dxy = Kc[x] != Kc[y]
                        if dxy[:j].sum() < 2 or dxy[j:].sum() < 2: continue
                        tot = int(lft[x] + rgt[y])
                        if best is None or tot < best[0]: best = (tot, x, y, j)
                    if best and best1 - best[0] >= MOSGAIN and best[0] <= 1:
                        name = f'{vs[best[1]]}|{vs[best[2]]}'; bp_ = f'{keep[best[3] - 1] + 1}-{keep[best[3]] + 1}'; nmos += 1
                    C.append((f, l, r['array_id'], r['monomer_class'], r['chrom'], r['start0'], f'{l}.{name}', bp_))
                rec['mosaic_copies'] = nmos
            else: rec['status'] = 'one variant (silhouette below 0.5)'
    L.append(rec)
def wr(p, rows):
    if not rows: open(p, 'w').close(); return
    with open(p, 'w', newline='\n') as fh:
        fh.write('\t'.join(rows[0]) + '\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in rows]
wr(f'{D}/letter_variants.tsv', L); wr(f'{D}/variant_pairs.tsv', P)
with open(f'{D}/copy_variants.tsv', 'w', newline='\n') as fh:
    fh.write('family\tletter\tarray_id\tmonomer_class\tchrom\tstart0\tvariant\tmosaic_breakpoint_between\n'); [fh.write('\t'.join(c) + '\n') for c in C]
v = [r for r in L if r['status'] == 'variants']; mixed = [r for r in v if not r['arrays_with_two_or_more_variants'].startswith('0 ')]
print(f'== {G}: {len(L)} letters tested (>= {MINL} sampled copies); {len(v)} have copy-level variants; in {len(mixed)} of them at least one array carries two or more variants')
ed = [r['max_edit_distance_percent'] for r in v]
if ed: print(f'   edit distance between variants of a letter (largest pair): median {np.median(ed):.1f} % of the unit, range {min(ed):.1f}-{max(ed):.1f} %')
print(f"   mosaic copies (left side one variant, right side another): {sum(r['mosaic_copies'] for r in v)} of {sum(r['copies'] for r in v)} copies in letters with variants; letters with at least one: {sum(1 for r in v if r['mosaic_copies'])}")
for r in sorted(v, key=lambda r: -r['copies'])[:8]: print('  ', r['letter'], r['copies'], 'copies', r['arrays'], 'arrays | variants', r['variant_shares'], '| silhouette', r['silhouette'], '| edit distance', r['max_edit_distance'], f"({r['max_edit_distance_percent']} %)", '| mixed arrays', r['arrays_with_two_or_more_variants'])
