"""family_gap_cut.py (2026-11-17): one cut per family, in the middle of its widest flat stretch (author, 2026-11-17: "each family needs a
different cut"; "cut in the middle of stretches").
For every multi-class complex family of denovo_v3 (75 %): average linkage (rule of denovo_v3.py: identity adjusted by the chance threshold
of the longer unit, A = identity - (T - 75)) on its member classes. The joins of that tree are sorted by identity; between two consecutive
joins the family's pieces do not change (a flat stretch of panel C). Candidate stretches: from 75 % (the family floor) up to the first join,
then between consecutive joins, as long as the middle of the stretch is <= HI (88 %, below the 90 % letter level).
  chosen stretch = the widest; the cut = its middle; margin = half its width (distance to the nearest join on either side)
  split only when the chosen stretch is not the first one (the first one keeps the family whole) and its width >= MINW (3 points)
Outputs <out>/<G>/family_gap_cut.tsv (per family: chosen cut, width, margin, pieces, bp share of the largest piece, all stretches) and
<out>/<G>/class_pieces.tsv (class -> piece within its family at the chosen cut), <out>/family_gap_cut.pdf/.png (450 dpi).
usage: family_gap_cut.py <denovo_v3 dir (75 %)> <out dir> [workers=4]"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, collections
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft, denovo_v3 as dv
from scipy.cluster.hierarchy import linkage, fcluster
csv.field_size_limit(1 << 30)
D75, OUT = sys.argv[1:3]; W = int(sys.argv[3]) if len(sys.argv) > 3 else 4
BASE = 75.0; HI = 88.0; MINW = 3.0; GRID = np.arange(75, 99.5, 0.5)
def run(G):
    os.makedirs(f'{OUT}/{G}', exist_ok=True)
    T = {r['length_stratum']: float(r['family_threshold']) for r in csv.DictReader(open(f'{D75}/{G}/thresholds.tsv'), delimiter='\t')}
    Tof = lambda L: T.get(ft.stratum(L), BASE)
    seq = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D75}/{G}/support.tsv'), delimiter='\t')}
    mem = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D75}/{G}/classes_families.tsv'), delimiter='\t'):
        if r['sequence_type'] == 'complex': mem[r['family']].append(r)
    fams = sorted([f for f, m in mem.items() if len(m) > 1], key=lambda f: -sum(int(r['good_bp']) for r in mem[f]))
    names = sorted({r['array_id'] + '|' + r['monomer_class'] for f in fams for r in mem[f]}, key=lambda k: (len(seq[k]), k)); ix = {k: i for i, k in enumerate(names)}   # v5.0: ties by name (was the hash order of a set)
    seqs = [seq[k] for k in names]; res = []; pieces_rows = []; curves = {}
    with Pool(W, initializer=ft.init, initargs=(seqs,)) as pool:
        ft.init(seqs)
        for f in fams:
            m = sorted(mem[f], key=lambda r: ix[r['array_id'] + '|' + r['monomer_class']]); idx = [ix[r['array_id'] + '|' + r['monomer_class']] for r in m]; k = len(idx)
            D = np.zeros((k, k), np.float32)
            it = pool.imap_unordered(dv.full_row, [(i, idx) for i in range(k - 1)], chunksize=4) if k > 60 else map(dv.full_row, [(i, idx) for i in range(k - 1)])
            for i, row in it: D[i, i + 1:] = row; D[i + 1:, i] = row
            np.fill_diagonal(D, 100); L = np.array([len(seqs[i]) for i in idx])
            tm = np.maximum.outer(L, L); tm = np.vectorize(Tof)(tm).astype(np.float32); A = D - (tm - BASE); np.fill_diagonal(A, 100)
            Z = linkage((100 - A)[np.triu_indices(k, 1)].astype(np.float64), method='average')
            joins = np.sort(100 - Z[:, 2]); joins = joins[joins >= BASE - 1e-6]
            pts = [BASE] + [float(j) for j in joins]; st = []
            for a, b in zip(pts, pts[1:]):
                if (a + b) / 2 <= HI and b > a: st.append((round(b - a, 2), a, b))
            gbp = np.array([int(r['good_bp']) for r in m], float); tot = gbp.sum()
            if not st: best = (0.0, BASE, BASE); first = True
            else:
                best = max(st, key=lambda s: (s[0], -s[1])); first = best[1] == BASE
            split = (not first) and best[0] >= MINW; cut = (best[1] + best[2]) / 2 if split else BASE
            fl = fcluster(Z, 100 - cut, 'distance') if split else np.ones(k, int)
            pb = collections.Counter()
            for x, a in enumerate(fl): pb[a] += gbp[x]
            order = {a: n for n, (a, _) in enumerate(pb.most_common(), 1)}
            for x, r in enumerate(m): pieces_rows.append((r['array_id'], r['monomer_class'], f, f'{f}.P{order[fl[x]]}', int(gbp[x])))
            res.append(dict(family=f, n_classes=k, confident_bp=int(tot), decision='split' if split else 'whole', cut=round(cut, 2), stretch_from=round(best[1], 2), stretch_to=round(best[2], 2),
                            stretch_width=best[0], margin=round(best[0] / 2, 2), pieces=len(pb), largest_piece_share=round(max(pb.values()) / tot, 3),
                            piece_bp_shares=';'.join(f'{v / tot:.3f}' for _, v in pb.most_common()), widest_stretches=';'.join(f'{s[1]:.1f}-{s[2]:.1f}' for s in sorted(st, reverse=True)[:4])))
            if len(curves) < 8: curves[f] = ([1 + int((joins < c).sum()) for c in GRID], cut, split, best)
    with open(f'{OUT}/{G}/family_gap_cut.tsv', 'w', newline='\n') as fh:
        fh.write('\t'.join(res[0]) + '\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in res]
    with open(f'{OUT}/{G}/class_pieces.tsv', 'w', newline='\n') as fh:
        fh.write('array_id\tmonomer_class\tfamily_75\tpiece\tgood_bp\n'); [fh.write('\t'.join(map(str, r)) + '\n') for r in pieces_rows]
    sp = [r for r in res if r['decision'] == 'split']; allbp = sum(r['confident_bp'] for r in res)
    print(f'== {G}: {len(res)} multi-class families; split {len(sp)} ({100 * sum(r["confident_bp"] for r in sp) / allbp:.1f} % of their bp), whole {len(res) - len(sp)}')
    for r in res[:15]: print('  ', r['family'], r['n_classes'], f"{r['confident_bp'] / 1e6:.2f} Mb", r['decision'], 'cut', r['cut'], 'stretch', r['stretch_from'], '-', r['stretch_to'], 'pieces', r['pieces'], 'largest', r['largest_piece_share'], '| stretches', r['widest_stretches'])
    return curves
if __name__ == '__main__':
    GEN = sc5.genomes(); cv = {G: run(G) for G in GEN}
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, ax = plt.subplots(max(2, len(GEN)), 8, figsize=(7.2, 1.8 * max(2, len(GEN))), sharex=True)
    for g, G in enumerate(GEN):
        for j, (f, (y, cut, split, best)) in enumerate(cv[G].items()):
            a = ax[g, j]; a.step(GRID, y, where='post', color='#2C6E9B', lw=1.2)
            a.axvspan(best[1], best[2], color='#F2C14E' if split else '#BBBBBB', alpha=0.45, lw=0)
            a.axvline(cut, color='#C0392B' if split else '#555555', lw=1); a.set_yscale('log'); a.set_xlim(75, 95)
            a.set_title(f'{f}\n{"cut " + format(cut, ".1f") + " %" if split else "whole"}', fontsize=5.8)
            a.tick_params(labelsize=5); a.set_xticks([75, 85, 95])
            if j == 0: a.set_ylabel(f'{G}\npieces', fontsize=6)
    fig.text(0.5, 0.075, 'family cut (% identity, chance-adjusted)', ha='center', fontsize=6.5)
    fig.text(0.01, 0.005, 'Blue: pieces of the family vs cut. Shaded: its widest flat stretch below 88 % (yellow = split there, grey = first stretch, family kept whole); red line = chosen cut (middle of the stretch);'
             '\ndark grey line = 75 % (family kept whole). Split only when the widest stretch is >= 3 points wide and is not the first one. Eight largest multi-class families per genome. code/family_gap_cut.py, 2026-11-17.', fontsize=4.8, color='#444444')
    fig.tight_layout(rect=(0, 0.09, 1, 1)); fig.savefig(f'{OUT}/family_gap_cut.pdf'); fig.savefig(f'{OUT}/family_gap_cut.png', dpi=450); print('figure written')
