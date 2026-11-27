"""p5_gallery.py (2026-11-17, pattern 5): one page per locus, 30 representative loci (composite periodic P, interrupted irregular I,
continuous C / V; both genomes; candidate centromere arrays first; Mac_SAT01422 = MacSat168 first as the reference case).
Per page: A tiles of the main family in genome order with their frame-free divergence (core, flank inside the tile left out), segment
boundaries drawn as vertical lines coloured by boundary type; B the step-03 divergence (100 - identity) of the same tiles; C where in
the monomer the edits of end tiles and interior tiles fall (p5_posmap); D excess over the interior by rank from the end.
Every number drawn is in p5_copies_<G>.tsv / p5_segments_<G>.tsv / p5_posmap_<G>.tsv; the page summary is in gallery_loci.tsv.
Output <dir>/p5_gallery.pdf (+ gallery_png/<page>.png at 450 dpi for the first 6 pages), gallery_loci.tsv
usage: p5_gallery.py <dir>"""
import sys, os, csv, collections
import numpy as np
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.join(V, 'code')); sys.path.insert(0, os.path.join(V, 'code', 'satutils_contrib'))
from satutils import plot as sp
import p5_utils as pu
csv.field_size_limit(1 << 30)
D = sys.argv[1]; plt = sp.setup(); from matplotlib.backends.backend_pdf import PdfPages; from matplotlib.lines import Line2D
BCOL = dict(zip(pu.BOUNDARY_TYPES, ['#B07AA1', '#F28E2B', '#EDC948', '#BAB0AC', '#3B3B3B', '#59A14F', '#E15759', '#FF9DA7', '#9C755F', '#4E79A7']))
BLAB = {'strand_switch': 'strand switch', 'window_edge': 'step-03 tiling window edge', 'small_gap': 'small gap between tiles', 'catalogue_run_cut': 'catalogue run cut only', 'assembly_gap': 'assembly gap', 'family_change': 'change of family',
        'spacer_recurrent': 'recurrent spacer', 'spacer_repeated_twice': 'spacer seen twice', 'spacer_unique': 'non-recurrent insertion', 'array_edge': 'array edge (non-satellite sequence)'}
loci = {}
for r in csv.DictReader(open(f'{V}/architecture_run_2026-11-17/loci.tsv'), delimiter='\t'): loci[(r['genome'], r['locus_id'])] = r
pages = []; summ = []
for G in ('Mac', 'Gar'):
    cnt = collections.Counter(); ends = collections.Counter()
    with open(f'{D}/p5_copies_{G}.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: i for i, x in enumerate(h)}
        for r in rd:
            cnt[(r[I['array_id']], r[I['family']])] += 1
            if r[I['rank_end']] == '1' and int(r[I['seg_n']]) >= 4: ends[(r[I['array_id']], r[I['family']])] += 1
    best = {}
    for (a, f), n in cnt.items():
        if a not in best or n > cnt[(a, best[a])]: best[a] = f
    pick = ['Mac_SAT01422'] if G == 'Mac' else []
    for classes, k in ((('P',), 5), (('I',), 5), (('C', 'V'), 5)):
        c = [l for (g, l), r in loci.items() if g == G and r['arch_class'] in classes and l in best and cnt[(l, best[l])] >= 30 and l not in pick]
        c.sort(key=lambda l: (-int(loci[(G, l)]['candidate_centromere_array']), -ends[(l, best[l])], -cnt[(l, best[l])])); pick += c[:k]
    if len(pick) < 15:
        c = [l for (g, l), r in loci.items() if g == G and l in best and l not in pick and cnt[(l, best[l])] >= 30]; c.sort(key=lambda l: (-int(loci[(G, l)]['candidate_centromere_array']), -ends[(l, best[l])])); pick += c[:15 - len(pick)]
    pick = pick[:15]; want = {(a, best[a]) for a in pick}; T = collections.defaultdict(list)
    with open(f'{D}/p5_copies_{G}.tsv', newline='') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if (r['array_id'], r['family']) in want: T[r['array_id']].append(r)
    S = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{D}/p5_segments_{G}.tsv'), delimiter='\t'):
        if (r['array_id'], r['family']) in want: S[r['array_id']].append(r)
    P = collections.defaultdict(dict)
    for r in csv.DictReader(open(f'{D}/p5_posmap_{G}.tsv'), delimiter='\t'):
        if (r['array_id'], r['family']) in want: P[r['array_id']][r['category']] = (int(r['n_tiles']), np.array(r['edits_per_ref_position'].split(','), float))
    for a in pick: pages.append((G, a, best[a], loci[(G, a)], T[a], S[a], P[a]))
with PdfPages(f'{D}/p5_gallery.pdf') as pdf:
    os.makedirs(f'{D}/gallery_png', exist_ok=True)
    for pi, (G, a, f, lo, T, S, P) in enumerate(pages, 1):
        T.sort(key=lambda r: int(r['start0'])); n = len(T); x = np.arange(1, n + 1); cd = np.array([float(r['core_div_pct']) for r in T]); s3 = np.array([100 - float(r['step03_identity']) if r['step03_identity'] not in ('', 'nan') else np.nan for r in T])
        rk = np.array([int(r['rank_end']) for r in T]); side = np.array([r['nearer_end'] for r in T]); segn = np.array([int(r['seg_n']) for r in T]); we = np.array([r['window_edge_tile'] == '1' for r in T]); tl = np.array([int(r['tail5']) + int(r['tail3']) > 0 for r in T])
        cen = 'candidate centromere array' if lo['candidate_centromere_array'] == '1' else 'not a candidate centromere array'
        fig = sp.new_page(plt, f'{pi}. {a}  {f}  ({G})', f'{lo["chrom"]}:{int(lo["start0"]):,}-{int(lo["end"]):,}; architecture class {lo["arch_class"]} = {lo["class_name"]}; {cen}; unit {T[0]["ref_len"]} bp; {n:,} tiles of {f} in {len({r["segment_id"] for r in T}):,} segments')
        axA = fig.add_axes([0.06, 0.63, 0.9, 0.25]); axB = fig.add_axes([0.06, 0.38, 0.9, 0.19], sharex=axA); axC = fig.add_axes([0.06, 0.07, 0.52, 0.23]); axD = fig.add_axes([0.66, 0.07, 0.30, 0.23])
        # segment boundaries (genomic left side of each segment and right side of the last), coloured by type
        pos = {(r['segment_id']): [] for r in T}
        for i, r in enumerate(T): pos[r['segment_id']].append(i + 1)
        used = set(); nb = sum(len(v) > 0 for v in pos.values()); lw = 0.9 if nb < 150 else 0.35
        for s in S:
            if s['segment_id'] not in pos: continue
            p = pos[s['segment_id']]; xb = (p[0] - 0.5) if s['genomic_side'] == 'L' else (p[-1] + 0.5); off = 0.12 if s['genomic_side'] == 'L' else -0.12
            for ax in (axA, axB): ax.axvline(xb + off, color=BCOL[s['boundary']], lw=lw, alpha=0.9, zorder=1)
            used.add(s['boundary'])
        inter = rk >= 4; cat = [('interior tile (rank >= 4 from both ends)', inter, '#9AA3AD', 5, 'o'), ('rank 2-3 from an end', (rk > 1) & ~inter, '#76B7B2', 7, 'o'), ('upstream end tile (rank 1)', (rk == 1) & (side == 'up') & (segn > 1), '#1F4E9C', 14, '^'), ('downstream end tile (rank 1)', (rk == 1) & (side == 'down') & (segn > 1), '#C0392B', 14, 'v'), ('single-tile segment', segn == 1, '#000000', 6, 'x')]
        for ax, y, yl in ((axA, cd, 'DIFFERENCES FROM THE\nARRAY REFERENCE, %\n(frame-free, flank left out)'), (axB, s3, 'STEP-03 DIVERGENCE, %\n(100 - identity to own class)')):
            for lab, m, col, sz, mk in cat:
                if m.any(): ax.scatter(x[m], y[m], s=sz, c=col, marker=mk, linewidths=0.5 if mk == 'x' else 0, label=f'{lab} (n {int(m.sum()):,})', zorder=3, rasterized=n > 4000)
            if we.any(): ax.scatter(x[we], y[we], s=26, facecolors='none', edgecolors='#F28E2B', linewidths=0.8, label=f'tile on a step-03 window edge (n {int(we.sum())})', zorder=4)
            if tl.any(): ax.scatter(x[tl], y[tl], s=44, facecolors='none', edgecolors='#000000', linewidths=0.6, marker='s', label=f'flank inside the tile (n {int(tl.sum())})', zorder=4)
            ax.set_ylabel(yl, fontsize=6.5, fontweight='bold'); ax.set_ylim(-1, max(10, np.nanpercentile(y, 99.8) * 1.15)); ax.set_xlim(0, n + 1)
        h1, l1 = axA.get_legend_handles_labels(); h2 = [Line2D([0], [0], color=BCOL[b], lw=1.6) for b in pu.BOUNDARY_TYPES if b in used]; l2 = [f'boundary: {BLAB[b]} (n {sum(1 for s in S if s["boundary"] == b and s["segment_id"] in pos)})' for b in pu.BOUNDARY_TYPES if b in used]
        fig.legend(h1 + h2, l1 + l2, loc='upper left', bbox_to_anchor=(0.055, 0.915), ncol=4, frameon=False, fontsize=5.6, handlelength=1.6, columnspacing=1.0)
        axB.set_xlabel(f'X AXIS = TILES OF {f} IN GENOME ORDER (1 = first tile of the array); vertical lines = segment boundaries', fontsize=7, fontweight='bold'); plt.setp(axA.get_xticklabels(), visible=False)
        L = int(T[0]['ref_len']); w = max(1, L // 40); k = np.ones(w) / w; cols = {'interior': '#9AA3AD', 'up1': '#1F4E9C', 'down1': '#C0392B'}; labs = {'interior': 'interior tiles', 'up1': 'upstream end tiles (rank 1)', 'down1': 'downstream end tiles (rank 1)'}
        for c in ('interior', 'up1', 'down1'):
            if c in P and P[c][0] > 0:
                v = P[c][1] / P[c][0]; vv = np.convolve(np.r_[v[-w:], v, v[:w]], k, 'same')[w:-w]; axC.plot(np.arange(1, L + 1), 100 * vv, color=cols[c], lw=1.2 if c != 'interior' else 1.6, label=f'{labs[c]} (n {P[c][0]:,})')
        if not P: axC.text(0.5, 0.5, 'fewer than 30 tiles or 4 segment ends: no map', transform=axC.transAxes, ha='center')
        axC.set_xlabel(f'X AXIS = POSITION IN THE MONOMER (reference {T[0]["ref_class"]}, {L} bp)', fontsize=7, fontweight='bold'); axC.set_ylabel(f'TILES WITH AN EDIT\nAT THE POSITION, %\n(mean over {w} bp)', fontsize=6.5, fontweight='bold'); axC.legend(frameon=False, fontsize=6, loc='upper right'); axC.set_xlim(1, L)
        big = segn >= 8; base = np.nanmedian(cd[inter & big]) if (inter & big).any() else np.nan; row = [pi, G, a, f, lo['chrom'], lo['start0'], lo['end'], lo['arch_class'], lo['candidate_centromere_array'], L, n, len(pos), f'{base:.2f}']
        for sd, col, off in (('up', '#1F4E9C', -0.17), ('down', '#C0392B', 0.17)):
            ys = []
            for r_ in range(1, 7):
                m = big & (rk == r_) & (side == sd); ys.append(np.nanmean(cd[m]) - base if m.any() else np.nan); row += [int(m.sum()), f'{ys[-1]:.2f}']
            axD.bar(np.arange(1, 7) + off, ys, width=0.34, color=col, label=f'{sd}stream end')
        axD.axhline(0, color='#333333', lw=0.6); axD.set_xlabel('X AXIS = RANK FROM THE SEGMENT END (segments >= 8 tiles)', fontsize=7, fontweight='bold'); axD.set_ylabel('MEAN DIVERGENCE MINUS\nINTERIOR MEDIAN, points', fontsize=6.5, fontweight='bold'); axD.legend(frameon=False, fontsize=6)
        m1 = big & (rk == 1); row += [f'{np.nanmedian(s3[m1]) if m1.any() else np.nan:.2f}', f'{np.nanmedian(s3[inter & big]) if (inter & big).any() else np.nan:.2f}', int(we.sum()), int(tl.sum()), ';'.join(f'{b}:{sum(1 for s in S if s["boundary"] == b and s["segment_id"] in pos)}' for b in pu.BOUNDARY_TYPES if b in used)]
        summ.append(row); sp.provenance(fig, f'p5_copies_{G}.tsv, p5_segments_{G}.tsv, p5_posmap_{G}.tsv (run/cat59 of 2026-11-17, denovo_final_2026-11-17); code/p5_gallery.py, 2026-11-17. Exploratory.')
        pdf.savefig(fig, dpi=300)
        if pi <= 6 or pi == 16: fig.savefig(f'{D}/gallery_png/p{pi:02d}_{a}_{f}.png', dpi=450)
        plt.close(fig)
with open(f'{D}/gallery_loci.tsv', 'w', newline='\n') as fh:
    fh.write('page\tgenome\tarray_id\tfamily\tchrom\tstart0\tend\tarch_class\tcandidate_centromere_array\tunit_bp\tn_tiles\tn_segments\tinterior_median_core_div_pct\t' + '\t'.join(f'{sd}_rank{r}_{x}' for sd in ('up', 'down') for r in range(1, 7) for x in ('n', 'excess')) +
             '\tstep03_div_median_rank1\tstep03_div_median_interior\twindow_edge_tiles\ttiles_with_flank_inside\tboundaries\n')
    for r in summ: fh.write('\t'.join(map(str, r)) + '\n')
print('gallery pages', len(pages))
