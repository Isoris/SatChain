"""cut_curve.py (2026-11-17): is there a natural family cut? For the supported complex classes of denovo_v3 (same support filter and
simple-repeat removal), average linkage (rule of denovo_v3.py, circular identity both strands) is built once per connected component of
the pairs >= LOW %, and cut at every identity from LOW to 99 %. Curves:
  A  number of families vs cut (units >= 80 bp, where chance identity is negligible; < 80 bp shown separately, not chance-corrected)
  B  merge identities of the tree (the identity at which two groups join), histogram: a natural cut = a valley; slope of A
  C  how many pieces the largest 75 % families fall into as the cut rises (bp share of the largest piece)
Outputs <out>/cut_curve_<G>.tsv, cut_merges_<G>.tsv, cut_curve.pdf / .png (450 dpi).
usage: cut_curve.py <denovo_v3 dir (75 %)> <out dir> [workers=4]"""
import sys, os, csv, collections, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft, denovo_v3 as dv
from scipy.cluster.hierarchy import linkage, fcluster
csv.field_size_limit(1 << 30)
D75, OUT = sys.argv[1:3]; W = int(sys.argv[3]) if len(sys.argv) > 3 else 4; os.makedirs(OUT, exist_ok=True)
LOW = 60.0; CUTS = np.arange(60, 99.5, 0.5); MINC = 8
def build(G):
    sup = [r for r in csv.DictReader(open(f'{D75}/{G}/support.tsv'), delimiter='\t')
           if int(r['good_copies']) >= MINC and int(r['length_bp']) >= 8 and float(r['N_share']) <= 0.10 and dv.simple(r['sequence'])[0] == 'complex']
    fam75 = {(r['array_id'], r['monomer_class']): r['family'] for r in csv.DictReader(open(f'{D75}/{G}/classes_families.tsv'), delimiter='\t')}
    sup.sort(key=lambda r: len(r['sequence'])); seqs = [r['sequence'] for r in sup]; n = len(seqs)
    gbp = np.array([int(r['good_bp']) for r in sup], np.int64); lens = np.array([len(s) for s in seqs]); f75 = [fam75[(r['array_id'], r['monomer_class'])] for r in sup]
    t0 = time.time()
    with Pool(W, initializer=ft.init, initargs=(seqs,)) as pool:
        ft.init(seqs)
        links = [x for r in pool.imap_unordered(dv.row_links, range(n), chunksize=20) for x in r]
        par = list(range(n))
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for i, j, v in links:
            if v >= LOW: par[f(i)] = f(j)
        comp = collections.defaultdict(list)
        for i in range(n): comp[f(i)].append(i)
        lab = {c: np.zeros(n, np.int64) for c in range(len(CUTS))}; merges = []; nxt = 0
        for m in sorted(comp.values(), key=len, reverse=True):
            k = len(m)
            if k == 1:
                for c in lab: lab[c][m[0]] = nxt
                nxt += 1; continue
            D = np.zeros((k, k), np.float32)
            it = pool.imap_unordered(dv.full_row, [(i, m) for i in range(k - 1)], chunksize=8) if k > 200 else map(dv.full_row, [(i, m) for i in range(k - 1)])
            for i, row in it: D[i, i + 1:] = row; D[i + 1:, i] = row
            np.fill_diagonal(D, 100)
            Z = linkage((100 - D)[np.triu_indices(k, 1)].astype(np.float64), method='average')
            for h in Z[:, 2]: merges.append((100 - h, int(lens[m].max() >= 80)))
            for c, cut in enumerate(CUTS):
                fl = fcluster(Z, 100 - cut, 'distance')
                for x, a in enumerate(fl): lab[c][m[x]] = nxt + a
            nxt += k + 1
    print(G, n, 'classes', len(links), 'links', f'{(time.time() - t0) / 60:.1f} min', flush=True)
    long_ = lens >= 80; rows = []
    big = [f for f, _ in collections.Counter({f: 0 for f in f75}).items()]
    bpf = collections.Counter()
    for i in range(n): bpf[f75[i]] += gbp[i]
    top = [f for f, _ in bpf.most_common(4)]
    for c, cut in enumerate(CUTS):
        L = lab[c]; r = dict(cut=float(cut))
        for nm, sel in (('ge80', long_), ('lt80', ~long_)):
            ids = L[sel]; r[f'families_{nm}'] = len(set(ids.tolist()))
            b = collections.Counter()
            for x, w in zip(ids, gbp[sel]): b[x] += w
            p = np.array(list(b.values()), float); p /= p.sum(); r[f'effective_families_{nm}'] = float(np.exp(-(p * np.log(p)).sum()))
        for t in top:
            ix = [i for i in range(n) if f75[i] == t]; b = collections.Counter()
            for i in ix: b[L[i]] += gbp[i]
            r[f'pieces_{t}'] = len(b); r[f'largest_share_{t}'] = max(b.values()) / sum(b.values())
        rows.append(r)
    with open(f'{OUT}/cut_curve_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('\t'.join(rows[0]) + '\n'); [fh.write('\t'.join(f'{v:.4f}' if isinstance(v, float) else str(v) for v in r.values()) + '\n') for r in rows]
    with open(f'{OUT}/cut_merges_{G}.tsv', 'w', newline='\n') as fh:
        fh.write('merge_identity\tunit_ge80\n'); [fh.write(f'{a:.2f}\t{b}\n') for a, b in merges]
    return rows, merges, top
if __name__ == '__main__':
    res = {G: build(G) for G in ('Gar', 'Mac')}
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(2, 3, figsize=(7.2, 4.9)); C1, C2 = '#2C6E9B', '#B5651D'; PC = ['#2C6E9B', '#B5651D', '#5B8C3A', '#8E4C8E']
    for g, G in enumerate(('Gar', 'Mac')):
        rows, merges, top = res[G]; x = [r['cut'] for r in rows]
        a = ax[g, 0]; y = np.array([r['families_ge80'] for r in rows]); y2 = np.array([r['families_lt80'] for r in rows])
        a.plot(x, y, color=C1, lw=1.6, label='units >= 80 bp (families)'); a.plot(x, [r['effective_families_ge80'] for r in rows], color=C1, lw=1.2, ls='--', label='units >= 80 bp (effective, bp-weighted)')
        a.plot(x, y2, color=C2, lw=1.2, label='units < 80 bp (not chance-corrected)')
        a.set_yscale('log'); a.set_xlabel('family cut (% identity)'); a.set_ylabel('number of families'); a.set_title(f'{G}  A. families vs cut', loc='left', fontweight='bold', fontsize=7.5)
        b = ax[g, 1]; h = [m for m, l in merges if l]; bins = np.arange(60, 100.5, 1)
        b.hist(h, bins=bins, color=C1, alpha=0.85, label='tree merges, units >= 80 bp'); b.set_xlabel('identity at which two groups join (%)'); b.set_ylabel('merges per 1 % bin')
        b.set_title(f'{G}  B. where the tree joins groups', loc='left', fontweight='bold', fontsize=7.5)
        c = ax[g, 2]
        for t, col in zip(top, PC):
            c.plot(x, [r[f'pieces_{t}'] for r in rows], color=col, lw=1.4, label=f'{t}: pieces')
        c.set_yscale('log'); c.set_xlabel('family cut (% identity)'); c.set_ylabel('pieces of the 75 % family'); c.set_title(f'{G}  C. largest families split', loc='left', fontweight='bold', fontsize=7.5)
        for p in (a, b, c):
            for v, ls in ((75, ':'), (80, '-.')): p.axvline(v, color='#555555', lw=0.8, ls=ls)
            p.set_xlim(60, 99)
        a.legend(frameon=False, fontsize=5.6, loc='upper left'); b.legend(frameon=False, fontsize=5.6, loc='upper left'); c.legend(frameon=False, fontsize=5.6, loc='upper left')
    fig.text(0.01, 0.005, 'Grey vertical lines: dotted = 75 % (current cut), dash-dot = 80 % (usual satDNA family rule). Supported complex classes of denovo_v3 (>= 8 copies >= 80 % identical; simple repeats removed);\n'
             'average linkage on circular identity (both strands), built per component of pairs >= 60 %.\nSatChain v4.8 fresh run 2026-11-15, code/cut_curve.py, 2026-11-17.', fontsize=5, color='#444444')
    fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.savefig(f'{OUT}/cut_curve.pdf'); fig.savefig(f'{OUT}/cut_curve.png', dpi=450); print('figure written')
