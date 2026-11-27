"""fig_period_dotplot.py (2026-11-16): a clearer view of the repeat period than the ungapped shift curve (fig_period_check.py), which
loses register at every small insertion or deletion. (1) Self dot plot of a 6-kb window from the middle of each array: a dot where the
same 14-mer occurs at positions x and y; a tandem repeat of period P draws parallel diagonals P bp apart, and insertions / deletions
only shift a diagonal sideways. (2) Step-03 tiles (copies) from the middle of the array: their lengths, and the gapped identity (edlib, global)
of each tile to the NEXT tile; identity of tiles of unrelated sequence would be about 50-55 %.
Arrays: Gar_SAT00741 (GarSat154), Gar_SAT01582 (GarSat62), Gar_SAT00462 (GarSat04, contrast).
Output: denovo_v3_2026-11-16/Gar/period_dotplot.pdf / .png (450 dpi), period_tiles.tsv"""
import csv, os, collections, numpy as np, edlib
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); FA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Gar/fClaHyb_Gar_genome/fClaHyb_Gar_LG.fa'
idx = {l.split('\t')[0]: [int(x) for x in l.split('\t')[1:5]] for l in open(FA + '.fai')}
def get(c, a, b):
    ln, off, lb, lby = idx[c]
    with open(FA, 'rb') as fh:
        fh.seek(off + (a // lb) * lby + a % lb); return fh.read((b // lb) * lby + b % lb - (a // lb) * lby - a % lb).replace(b'\n', b'').replace(b'\r', b'').decode().upper()
arr = {r['array_id']: r for r in csv.DictReader(open(f'{R}/out/fClaHyb_Gar_satellites/02_satellite_arrays.tsv'), delimiter='\t')}
SEL = [('Gar_SAT00741', 'GarSat154'), ('Gar_SAT01582', 'GarSat62'), ('Gar_SAT00462', 'GarSat04')]; want = {a for a, _ in SEL}; tiles = collections.defaultdict(list)
with open(f'{R}/out/fClaHyb_Gar_satellites/03_monomer_copies.tsv', newline='') as fh:
    rd = csv.reader(fh, delimiter='\t'); h = next(rd); ia, ig, ie, ic, ii, isq = [h.index(x) for x in ('array_id', 'genomic_start_0based', 'genomic_end', 'monomer_class', 'best_alignment_identity', 'sequence')]
    for r in rd:
        if r[ia] in want: tiles[r[ia]].append((int(r[ig]), int(r[ie]), r[ic], r[ii], r[isq]))
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42}); fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9)); W = 6000; K = 14; out = []
for ax, (aid, fam) in zip(axs, SEL):
    a = arr[aid]; mid = (int(a['start_0based']) + int(a['end'])) // 2; s = get(a['chrom'], mid - W // 2, mid + W // 2); pos = collections.defaultdict(list)
    for i in range(len(s) - K + 1): pos[s[i:i + K]].append(i)
    xs = []; ys = []
    for p in pos.values():
        if 1 < len(p) <= 200:
            for x in p:
                for y in p: xs.append(x); ys.append(y)
    ax.plot(xs, ys, ',', color='#1F2A44', alpha=0.6); ax.plot([0, W], [0, W], color='#C0392B', lw=0.4)
    ax.set_xlim(0, W); ax.set_ylim(W, 0); ax.set_aspect('equal'); ax.set_xticks(range(0, W + 1, 1000)); ax.set_yticks(range(0, W + 1, 1000)); ax.tick_params(labelsize=5.5)
    t = sorted(tiles[aid]); m = [x for x in t if mid - 20000 <= x[0] < mid + 20000]; ids = []
    for x, y in zip(m, m[1:]):
        if y[0] - x[1] <= 5 and x[4] and y[4]: ids.append(100 * (1 - edlib.align(x[4], y[4], mode='NW')['editDistance'] / max(len(x[4]), len(y[4]))))
    L = [x[1] - x[0] for x in m]; lc = collections.Counter(L).most_common(3)
    ax.set_title(f"{fam} ({aid.replace('Gar_', '')}), 6 kb\n{len(m)} tiles in 40 kb: median length {int(np.median(L))} bp;\nnext-tile identity median {np.median(ids):.0f} % (n = {len(ids)})", fontsize=6.5, loc='left')
    ax.set_xlabel('position in the window (bp)', fontsize=6.5)
    out.append((aid, fam, len(m), int(np.median(L)), int(np.percentile(L, 10)), int(np.percentile(L, 90)), str(lc), round(float(np.median(ids)), 1), round(float(np.percentile(ids, 10)), 1), len(ids)))
axs[0].set_ylabel('position in the window (bp)', fontsize=6.5)
fig.text(0.01, 0.01, 'Dot = the same 14-mer at both positions (red line = the sequence against itself). Parallel diagonals = tandem repeat; their spacing = the unit length. Script: code/fig_period_dotplot.py, 2026-11-16', fontsize=5.3, color='#444444')
fig.tight_layout(rect=(0, 0.03, 1, 1)); O = f'{R}/denovo_v3_2026-11-16/Gar'; fig.savefig(f'{O}/period_dotplot.pdf'); fig.savefig(f'{O}/period_dotplot.png', dpi=450)
with open(f'{O}/period_tiles.tsv', 'w', newline='\n') as fh:
    fh.write('array_id\tfamily\ttiles_in_40kb\ttile_length_median\ttile_length_p10\ttile_length_p90\tmost_common_lengths\tnext_tile_identity_median\tnext_tile_identity_p10\tn_pairs\n')
    for r in out: fh.write('\t'.join(str(x) for x in r) + '\n'); print(r)
