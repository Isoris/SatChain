"""loss_crosstab.py (2026-11-17, M095): base-level cross table of the pipeline levels of one genome. Every base of every chromosome gets one
code per level; the joint counts are the bp ledger (no double counting where candidate intervals overlap).
Levels (code):
  m02   0 outside every candidate interval, 1 existing 02 interval, 2 new (58c) interval, 3 both
  tile  0 no step-03 tile, 1 J (identity < 65), 2 W (65-80, or truncated), 3 C (complete, >= 80): the symbols of 56_path_hmm.py
  sup   class of the best tile at the base: 0 no tile, 1 unsupported class, 2 micro, 3 low complexity, 4 complex family
  good  tile identity >= 80 (the 'confident bp' of the definitions, complete or not)
  h50 / h95  inside a 56 run at posterior 0.5 / 0.95;  val  inside a val56 q0.9 run
  cat   0 no catalogue run, 1 satellite run unit >= 100 bp, 2 satellite run unit < 100 bp (mini), 3 gene array, 4 unresolved
  tand  step-57/58 tandem candidate region: 0 none, 1 tier p99, 2 tier p99.9 (label-free signal, independent of 03 / 56 / 59)
When tiles of overlapping arrays cover the same base the better tile wins (C > W > J, then supported > unsupported).
out: work/crosstab_<G>.npy (shape DIMS), work/crosstab_<G>_bychrom.npz. usage: loss_crosstab.py <G>"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
G = sys.argv[1]
DIMS = (4, 4, 5, 2, 2, 2, 2, 5, 3); NAMES = ('m02', 'tile', 'sup', 'good', 'h50', 'h95', 'val', 'cat', 'tand')
F = fai(G); A = a02(G); T = load_tiles(G)
cf = {r['array_id'] + '|' + r['monomer_class']: r for r in rd(f'{V}/denovo_final_2026-11-17/{G}/classes_families.tsv')}
stype = {'unsupported': 1, 'micro': 2, 'lowcomplexity': 3, 'complex': 4}
cls_sup = np.array([stype[cf[k]['sequence_type']] if k in cf else 1 for k in T['cls_names']], np.uint8)
arr_chrom = np.array([A[a][0] for a in T['arr_ids']]); tchrom = arr_chrom[T['arr']]
sym = np.where(T['complete'] & (T['ident'] >= 80), 3, np.where(T['ident'] >= 65, 2, 1)).astype(np.uint8)
tsup = cls_sup[T['cls']]; good = T['ident'] >= 80
rank = sym.astype(np.int32) * 10 + tsup          # paint order
H = {}
for nm, p in (('h50', f'{RUN}/hmm56_{G}/56_runs_post0.5.bed'), ('h95', f'{RUN}/hmm56_{G}/56_runs_post0.95.bed'), ('val', f'{RUN}/hmm56_{G}/56_runs_validated_q0.9.bed')):
    H[nm] = bychrom(bed(p, 3))
cat = collections.defaultdict(list)
for r in catalogue(G):
    ec = r['element_class']; code = 3 if ec.startswith('gene_array') else 4 if ec == 'unresolved' else 1 if r['unit_class'] == 'satellite' else 2
    cat[r['chrom']].append((int(r['start0']), int(r['end']), code))
tand = {1: bychrom(bed(f'{V}/cal58_{G}/58_candidates_p0.99.bed', 3)), 2: bychrom(bed(f'{V}/cal58_{G}/58_candidates_p0.999.bed', 3))}
mult = [np.uint16(x) for x in np.cumprod((1,) + DIMS[:-1])]
tot = np.zeros(int(np.prod(DIMS)), np.int64); per = {}
for c, (L, *_r) in F.items():
    key = np.zeros(L, np.uint16)
    lay = np.zeros(L, np.uint8)
    for a, (ch, s, e, p, st) in A.items():
        if ch == c: lay[s:e] |= (1 if st == 'existing' else 2)
    key += lay.astype(np.uint16) * mult[0]
    ix = np.where(tchrom == c)[0]; ix = ix[np.argsort(rank[ix], kind='stable')]
    ts = np.zeros(L, np.uint8); su = np.zeros(L, np.uint8); gd = np.zeros(L, np.uint8)
    S = T['start'][ix]; E = T['end'][ix]; sy = sym[ix]; sp = tsup[ix]; go = good[ix]
    for i in range(len(ix)):
        s, e = S[i], E[i]; ts[s:e] = sy[i]; su[s:e] = sp[i]; gd[s:e] = go[i]
    key += ts.astype(np.uint16) * mult[1] + su.astype(np.uint16) * mult[2] + gd.astype(np.uint16) * mult[3]
    for k, nm in ((4, 'h50'), (5, 'h95'), (6, 'val')):
        lay[:] = 0
        for s, e in H[nm].get(c, []): lay[s:e] = 1
        key += lay.astype(np.uint16) * mult[k]
    lay[:] = 0
    for s, e, code in cat.get(c, []): lay[s:e] = code
    key += lay.astype(np.uint16) * mult[7]
    lay[:] = 0
    for t in (1, 2):
        for s, e in tand[t].get(c, []): lay[s:min(e, L)] = t
    key += lay.astype(np.uint16) * mult[8]
    cnt = np.bincount(key, minlength=len(tot)).astype(np.int64); tot += cnt; per[c] = cnt
    del key, lay, ts, su, gd
X = tot.reshape(DIMS[::-1]).transpose(*range(len(DIMS) - 1, -1, -1))     # index X[m02, tile, sup, good, h50, h95, val, cat, tand]
np.save(f'{WORK}/crosstab_{G}.npy', X)
np.savez_compressed(f'{WORK}/crosstab_{G}_bychrom.npz', **{c: v.reshape(DIMS[::-1]).transpose(*range(len(DIMS) - 1, -1, -1)) for c, v in per.items()})
print(G, 'genome bp', X.sum(), '| in 02', X[1:].sum(), '| tiles', X[:, 1:].sum(), '| C', X[:, 3].sum(), '| h95', X[:, :, :, :, :, 1].sum(), '| val', X[:, :, :, :, :, :, 1].sum(), '| cat', X[:, :, :, :, :, :, :, 1:].sum(),
      '| tand p99.9', X[..., 2].sum())
