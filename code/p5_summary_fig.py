"""p5_summary_fig.py (2026-11-17, pattern 5): check figure drawn only from the tables T1-T4 of p5_analyse.py.
A excess over the interior by rank from the end (T1); B rank-1 excess by boundary type and end (T2); C where in the tile the edits
fall (T3); D what the rank-1 excess is made of (T4). Output <dir>/p5_summary.pdf / .png (450 dpi). usage: p5_summary_fig.py <dir>"""
import sys, os, csv
import numpy as np
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); sys.path.insert(0, os.path.join(V, 'code')); sys.path.insert(0, os.path.join(V, 'code', 'satutils_contrib'))
from satutils import plot as sp
import p5_utils as pu
D = sys.argv[1]; plt = sp.setup(); rd = lambda n: list(csv.DictReader(open(f'{D}/{n}.tsv'), delimiter='\t'))
T1, T2, T3, T4 = rd('T1_by_rank'), rd('T2_by_boundary'), rd('T3_position_in_tile'), rd('T4_decomposition')
UP, DN = '#1F4E9C', '#C0392B'; fig = sp.new_page(plt, 'Run-end copies: what happens to monomers next to a boundary', 'Segments of >= 8 touching tiles of one complex family in one catalogue run; interior = rank >= 4 from both ends; frame-free alignment on the array reference. Both genomes.')
for gi, G in enumerate(('Gar', 'Mac')):
    ax = fig.add_axes([0.05 + gi * 0.24, 0.56, 0.19, 0.28])
    for sd, col in (('up', UP), ('down', DN)):
        r = [x for x in T1 if x['genome'] == G and x['end'] == sd]; xs = [int(x['rank']) for x in r]
        ax.plot(xs, [float(x['core_div_minus_interior_median_mean']) for x in r], '-o', color=col, ms=3, label=f'{sd}stream end, frame-free (core)')
        ax.plot(xs, [float(x['step03_div_minus_interior_median_mean']) for x in r], '--s', color=col, ms=3, alpha=0.6, label=f'{sd}stream end, step-03 divergence')
    ax.axhline(0, color='#333', lw=0.6); ax.set_title(f'A. {G}: excess by rank from the end', loc='left', fontsize=8, fontweight='bold'); ax.set_xlabel('X AXIS = RANK FROM THE SEGMENT END', fontsize=6.5, fontweight='bold'); ax.set_ylabel('MEAN DIVERGENCE MINUS INTERIOR\nMEDIAN OF THE SEGMENT, points', fontsize=6.5, fontweight='bold')
    if gi == 0: ax.legend(frameon=False, fontsize=5.5)
    ax = fig.add_axes([0.56 + gi * 0.22, 0.56, 0.19, 0.28]); bts = [b for b in pu.BOUNDARY_TYPES if any(x['genome'] == G and x['boundary_type'] == b and x['rank'] == '1' for x in T2)]
    for k, (sd, col) in enumerate((('up', UP), ('down', DN))):
        for i, b in enumerate(bts):
            x = next((x for x in T2 if x['genome'] == G and x['boundary_type'] == b and x['rank'] == '1' and x['end'] == sd), None)
            if x: ax.barh(i + (k - 0.5) * 0.38, float(x['core_div_excess_mean']), height=0.36, color=col, label=f'{sd}stream end' if i == 0 else None); ax.text(max(float(x['core_div_excess_mean']), 0) + 0.1, i + (k - 0.5) * 0.38, f'n {x["n_tiles"]}', fontsize=4.5, va='center')
    ax.set_yticks(range(len(bts))); ax.set_yticklabels([b.replace('_', ' ') for b in bts], fontsize=5.5); ax.invert_yaxis(); ax.axvline(0, color='#333', lw=0.6)
    ax.set_title(f'B. {G}: end tile (rank 1) by boundary type', loc='left', fontsize=8, fontweight='bold'); ax.set_xlabel('X AXIS = MEAN EXCESS OVER THE INTERIOR,\npoints of frame-free divergence (core)', fontsize=6.5, fontweight='bold')
    if gi == 0: ax.legend(frameon=False, fontsize=5.5, loc='upper right')
    ax = fig.add_axes([0.05 + gi * 0.24, 0.10, 0.19, 0.30])
    for lab, col, ls in (('interior', '#9AA3AD', '-'), ('up rank 1', UP, '-'), ('down rank 1', DN, '-'), ('window-edge tile, rank >= 2', '#F28E2B', '--')):
        x = next((x for x in T3 if x['genome'] == G and x['tiles'] == lab and x['boundary_type'] == 'all boundary types'), None)
        if x: ax.plot(range(1, 11), [float(x[f'edits_per_100bp_tenth{i}']) for i in range(1, 11)], ls, color=col, marker='o', ms=3, label=f'{lab} (n {int(x["n_tiles"]):,})')
    ax.set_title(f'C. {G}: where in the tile the edits fall', loc='left', fontsize=8, fontweight='bold'); ax.set_xlabel("X AXIS = TENTH OF THE TILE, 5' (1) TO 3' (10)\nupstream boundary touches tenth 1, downstream tenth 10", fontsize=6.5, fontweight='bold'); ax.set_ylabel('EDITS PER 100 bp (flank inside the tile included)', fontsize=6.5, fontweight='bold'); ax.legend(frameon=False, fontsize=5.5)
    ax = fig.add_axes([0.56 + gi * 0.22, 0.10, 0.19, 0.30]); comp = [('flank_inside_boundary_side', 'flank inside the tile (boundary / tiling placement)', '#3B3B3B'), ('excess_interior_variant_states', 'states of an interior variant', '#76B7B2'), ('excess_states_shared_with_same_rank_other_segments', 'states shared with the same-rank tile of other segments', '#E15759'),
                                                                 ('excess_rare_elsewhere', 'rare states seen elsewhere in the array', '#EDC948'), ('excess_private', 'private states', '#B07AA1')]
    xs = [];
    for sd in ('up', 'down'):
        for r_ in ('1', '2', '3'):
            x = next((x for x in T4 if x['genome'] == G and x['boundary_type_or_measure'] == 'ALL' and x['end'] == sd and x['rank'] == r_), None); xs.append((f'{sd}\nrank {r_}', x))
    for i, (lab, x) in enumerate(xs):
        if not x: continue
        bp = bn = 0
        for key, cl, col in comp:
            v = float(x[key]); ax.bar(i, v, bottom=bp if v >= 0 else bn + v, color=col, width=0.7, label=cl if i == 0 else None)
            if v >= 0: bp += v
            else: bn += v
    ax.set_xticks(range(len(xs))); ax.set_xticklabels([l for l, _ in xs], fontsize=5.5); ax.axhline(0, color='#333', lw=0.6); ax.set_title(f'D. {G}: what the excess is made of', loc='left', fontsize=8, fontweight='bold'); ax.set_ylabel('EXCESS EDITS PER 100 bp OF TILE', fontsize=6.5, fontweight='bold')
    if gi == 0: ax.legend(frameon=False, fontsize=5, loc='upper center', bbox_to_anchor=(1.1, -0.16), ncol=3)
sp.provenance(fig, 'T1_by_rank.tsv, T2_by_boundary.tsv, T3_position_in_tile.tsv, T4_decomposition.tsv (p5_extract.py + p5_analyse.py on run/cat59, 2026-11-17); code/p5_summary_fig.py. Exploratory.')
fig.savefig(f'{D}/p5_summary.pdf'); fig.savefig(f'{D}/p5_summary.png', dpi=450); print('figure written')
