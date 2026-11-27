"""loss_layers.py (2026-11-17, M095): interval layers of every pipeline level of one genome, one pickle (used by the tests, the recovered
layer and the gallery). Layers = {name: {chrom: merged [[s, e]]}} plus per-run / per-tile tables.
  i02e / i02n            candidate intervals (existing 02, new 58c)
  tC / tW / tJ           step-03 tiles by the 56 symbol (C complete >= 80; W 65-80 or truncated; J < 65)
  kC / kP / kK           tiles by class kind (C = clustered class, P = pooled low-identity class (--pool-low), K = k-mer rescue unit)
  sup_complex / sup_simple / unsup_good     tiles >= 80 % identical of supported complex families / simple repeats / unsupported classes
  h50 / h95 / val        56 runs at posterior 0.5 / 0.95, val56 q0.9 runs
  cat_sat / cat_mini / cat_gene / cat_unres  catalogue runs by label of record;  cat = all
  drop_val (h95 runs failing val56 q0.9) / drop59 (59_dropped_runs) / drop_h (h50 bp outside h95)
  tand999 / tand99       58 candidate regions (label-free tandem signal)
  cen31                  step-31 candidate centromere intervals
out: work/layers_<G>.pkl. usage: loss_layers.py <G>"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
G = sys.argv[1]; A = a02(G); T = load_tiles(G)
cf = {r['array_id'] + '|' + r['monomer_class']: r for r in rd(f'{V}/denovo_final_2026-11-17/{G}/classes_families.tsv')}
stype = {'unsupported': 1, 'micro': 2, 'lowcomplexity': 3, 'complex': 4}
cls_sup = np.array([stype[cf[k]['sequence_type']] if k in cf else 1 for k in T['cls_names']], np.uint8)
arr_chrom = np.array([A[a][0] for a in T['arr_ids']]); tchrom = arr_chrom[T['arr']]
sym = np.where(T['complete'] & (T['ident'] >= 80), 3, np.where(T['ident'] >= 65, 2, 1)); tsup = cls_sup[T['cls']]; good = T['ident'] >= 80
kind = np.array([k.split('|')[1][0] for k in T['cls_names']])[T['cls']]
Lr = {}


def tl(mask):
    d = {}
    for c in np.unique(tchrom[mask]):
        m = mask & (tchrom == c); d[c] = union(zip(T['start'][m].tolist(), T['end'][m].tolist()))
    return d


Lr['i02e'] = {c: union(v) for c, v in bychrom([(x[0], x[1], x[2]) for x in A.values() if x[4] == 'existing']).items()}
Lr['i02n'] = {c: union(v) for c, v in bychrom([(x[0], x[1], x[2]) for x in A.values() if x[4] == 'new']).items()}
for nm, m in (('tC', sym == 3), ('tW', sym == 2), ('tJ', sym == 1), ('kC', kind == 'C'), ('kP', kind == 'P'), ('kK', kind == 'K'),
              ('sup_complex', good & (tsup == 4)), ('sup_simple', good & ((tsup == 2) | (tsup == 3))), ('unsup_good', good & (tsup == 1))):
    Lr[nm] = tl(m)
for nm, p in (('h50', f'{RUN}/hmm56_{G}/56_runs_post0.5.bed'), ('h95', f'{RUN}/hmm56_{G}/56_runs_post0.95.bed'), ('val', f'{RUN}/hmm56_{G}/56_runs_validated_q0.9.bed'),
              ('tand999', f'{V}/cal58_{G}/58_candidates_p0.999.bed'), ('tand99', f'{V}/cal58_{G}/58_candidates_p0.99.bed')):
    Lr[nm] = {c: union(v) for c, v in bychrom(bed(p, 3)).items()}
C = catalogue(G); d = collections.defaultdict(lambda: collections.defaultdict(list))
for r in C:
    ec = r['element_class']; k = 'cat_gene' if ec.startswith('gene_array') else 'cat_unres' if ec == 'unresolved' else 'cat_sat' if r['unit_class'] == 'satellite' else 'cat_mini'
    d[k][r['chrom']].append([int(r['start0']), int(r['end'])]); d['cat'][r['chrom']].append([int(r['start0']), int(r['end'])])
for k in d: Lr[k] = {c: union(v) for c, v in d[k].items()}
Lr['drop_val'] = {c: union(v) for c, v in bychrom([(r['chrom'], int(r['start0']), int(r['end'])) for r in rd(f'{RUN}/hmm56_{G}/val56_runs_{G}.tsv') if r['kept_q0.9'] == 'no']).items()}
Lr['drop59'] = {c: union(v) for c, v in bychrom([(r['chrom'], int(r['start0']), int(r['end'])) for r in rd(f'{RUN}/cat59/59_dropped_runs_{G}.tsv')]).items()}
Lr['drop_h'] = {c: subtract(v, Lr['h95'].get(c, [])) for c, v in Lr['h50'].items()}
Lr['cen31'] = {c: union(v) for c, v in bychrom([(r['chrom'], int(r['cen_start_0based']), int(r['cen_end'])) for r in rd(f'{V}/out/fClaHyb_{G}_satellites/31_centromere_summary.tsv')]).items()}
pickle.dump(Lr, open(f'{WORK}/layers_{G}.pkl', 'wb'))
for k, v in Lr.items(): print(G, k, sum(len(x) for x in v.values()), 'intervals', round(sum(ubp(x) for x in v.values()) / 1e6, 3), 'Mb')
