"""loss_test_genes.py (2026-11-17, M095): annotated small-RNA genes (the classes of 59b: 5S, tRNA, snRNA U1-U6, miR-430, ...) against every
pipeline level: at which level does each gene drop out, and which tandem gene clusters lie outside the catalogue.
A gene is 'inside' a level when >= 50 % of its bp is covered. Drop-out level of a gene = the first level that does not hold it:
  outside_02 -> no_C_tile (tiled only W / J = the library of its interval does not contain the gene unit) -> not_in_HMM_run (C tiles but
  posterior < 0.95 or < 4 C) -> failed_val56 -> not_in_catalogue (59 overlap / trim) -> in_catalogue (gene array / satellite / unresolved).
Tandem gene cluster (audit parameters, swept): >= NMIN genes of one class, neighbours <= DMAX bp apart. Discriminators that do not depend on
NMIN / DMAX: spacing regularity (share of clusters whose spacing CV < 0.2) and share of cluster bp inside the label-free tandem signal
(58 p99.9 regions); positive control = recall of the catalogue gene-array bp by the clusters of the same class.
out: genes_by_level_<G>.tsv, gene_clusters_sweep_<G>.tsv, gene_clusters_<G>.tsv (NMIN 5, DMAX 5000; every cluster with its catalogue share)
usage: loss_test_genes.py <G>"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
G = sys.argv[1]; Lr = pickle.load(open(f'{WORK}/layers_{G}.pkl', 'rb')); idx, glen = gene_tracks(G)
Lr['i02'] = {c: union(Lr['i02e'].get(c, []) + Lr['i02n'].get(c, [])) for c in set(Lr['i02e']) | set(Lr['i02n'])}
Lr['tile'] = {c: union(Lr['tC'].get(c, []) + Lr['tW'].get(c, []) + Lr['tJ'].get(c, [])) for c in set(Lr['tC']) | set(Lr['tW']) | set(Lr['tJ'])}
CV = {k: Cover(v) for k, v in Lr.items()}
ORDER = ['outside_02', 'no_C_tile', 'not_in_HMM_run', 'failed_val56', 'not_in_catalogue', 'in_catalogue:gene_array', 'in_catalogue:satellite', 'in_catalogue:unresolved']


def level(c, s, e):
    h = lambda k: CV[k].cov(c, s, e) >= 0.5 * (e - s)
    if h('cat_gene'): return 'in_catalogue:gene_array'
    if h('cat_unres'): return 'in_catalogue:unresolved'
    if h('cat'): return 'in_catalogue:satellite'
    if not h('i02'): return 'outside_02'
    if not h('tC'): return 'no_C_tile'
    if not h('h95'): return 'not_in_HMM_run'
    if not h('val'): return 'failed_val56'
    return 'not_in_catalogue'


feat = {}; rows = []
for lab, d in sorted(idx.items()):
    v = [(c, s, e) for c in sorted(d) for s, e in d[c]]; lv = [level(*x) for x in v]; feat[lab] = list(zip(v, lv))
    n = collections.Counter(lv); bych = collections.defaultdict(collections.Counter)
    for (c, s, e), l in zip(v, lv): bych[c][l] += 1
    rows.append([lab, len(v), glen[lab]] + [n[k] for k in ORDER] + [round(sum(n[k] for k in ORDER[5:]) / max(1, len(v)), 3)] +
                ['; '.join(f'{c}:{sum(x[k] for k in ORDER[:5])}' for c, x in sorted(bych.items(), key=lambda kv: -sum(kv[1][k] for k in ORDER[:5]))[:4] if sum(x[k] for k in ORDER[:5]))])
with open(f'{AUD}/genes_by_level_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('gene_class\tn_genes\tmedian_gene_bp\t' + '\t'.join(ORDER) + '\tshare_in_catalogue\ttop_chromosomes_outside_catalogue\n')
    for r in rows: fh.write('\t'.join(map(str, r)) + '\n'); print(G, *r[:12])


def clusters(v, nmin, dmax):
    out = []; cur = []
    for (c, s, e), l in v:
        if cur and (c != cur[-1][0][0] or s - cur[-1][0][2] > dmax):
            if len(cur) >= nmin: out.append(cur)
            cur = []
        cur.append(((c, s, e), l))
    if len(cur) >= nmin: out.append(cur)
    return out


def describe(cl):
    c = cl[0][0][0]; s = cl[0][0][1]; e = cl[-1][0][2]; st = np.array([x[0][1] for x in cl]); sp = np.diff(st)
    return dict(chrom=c, start0=s, end=e, bp=e - s, n_genes=len(cl), spacing_median=int(np.median(sp)), spacing_min=int(sp.min()), spacing_max=int(sp.max()),
                spacing_cv=round(float(sp.std() / max(1, sp.mean())), 3), cat_share=round(CV['cat'].cov(c, s, e) / (e - s), 3), cat_gene_share=round(CV['cat_gene'].cov(c, s, e) / (e - s), 3),
                tand_share=round(CV['tand999'].cov(c, s, e) / (e - s), 3), in02_share=round(CV['i02'].cov(c, s, e) / (e - s), 3), tC_share=round(CV['tC'].cov(c, s, e) / (e - s), 3),
                h95_share=round(CV['h95'].cov(c, s, e) / (e - s), 3), genes_outside_catalogue=sum(1 for x in cl if not x[1].startswith('in_catalogue')),
                levels='; '.join(f'{k}:{n}' for k, n in collections.Counter(x[1] for x in cl).most_common()))


with open(f'{AUD}/gene_clusters_sweep_{G}.tsv', 'w', newline='\n') as fh:
    fh.write('NMIN\tDMAX\tn_clusters\tcluster_Mb\tgenes_in_clusters\tshare_regular_spacing_cv_lt_0.2\tshare_bp_in_tandem_signal_p99.9\trecall_catalogue_gene_array_bp\tclusters_mostly_outside_catalogue\tMb_outside_catalogue\n')
    gene_bp = CV['cat_gene'].bp()
    for nmin in (3, 5, 10):
        for dmax in (2000, 5000, 20000):
            D = [describe(cl) for lab, v in feat.items() for cl in clusters(v, nmin, dmax)]
            cov = Cover(bychrom([(d['chrom'], d['start0'], d['end']) for d in D])); rec = sum(cov.cov(c, s, e) for c, v in CV['cat_gene'].d.items() for s, e in v) / max(1, gene_bp)
            out = [d for d in D if d['cat_share'] < 0.5]
            fh.write(f"{nmin}\t{dmax}\t{len(D)}\t{sum(d['bp'] for d in D) / 1e6:.3f}\t{sum(d['n_genes'] for d in D)}\t{np.mean([d['spacing_cv'] < 0.2 for d in D]):.3f}\t"
                     f"{sum(d['bp'] * d['tand_share'] for d in D) / max(1, sum(d['bp'] for d in D)):.3f}\t{rec:.3f}\t{len(out)}\t{sum(d['bp'] * (1 - d['cat_share']) for d in D) / 1e6:.3f}\n")
NMIN, DMAX = 5, 5000
with open(f'{AUD}/gene_clusters_{G}.tsv', 'w', newline='\n') as fh:
    D = []
    for lab, v in feat.items():
        for cl in clusters(v, NMIN, DMAX): d = describe(cl); d['gene_class'] = lab; D.append(d)
    D.sort(key=lambda d: -d['bp'] * (1 - d['cat_share']))
    cols = ['gene_class', 'chrom', 'start0', 'end', 'bp', 'n_genes', 'spacing_median', 'spacing_min', 'spacing_max', 'spacing_cv', 'cat_share', 'cat_gene_share', 'genes_outside_catalogue', 'in02_share', 'tC_share', 'h95_share', 'tand_share', 'levels']
    fh.write('\t'.join(cols) + '\n')
    for d in D: fh.write('\t'.join(str(d[k]) for k in cols) + '\n')
    for d in D[:8]: print(G, 'cluster', *(d[k] for k in cols[:17]))
