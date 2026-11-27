"""split_effect_figure.py (2026-11-20, diagnostic; from acn_split_figure.py): what --split-multiples did to one array, v4.8 against v4.9.
Long units: panel B gives sub-unit lengths and their pairwise identity instead of the sequence; panel C runs to 1.3 x the parent unit.
One array (default Mac_SAT01513): (A) the runs of record of v4.8 and v4.9 over a window, coloured by family; (B) the 35-bp unit consensus
of class C02 as step 03 cut it into 4 sub-units of about 9 bp (--split-multiples clear); (C) a self-similarity profile of the genome
sequence of the window: share of positions identical to the base `lag` bases further on, lag 1-90: a true 35-bp unit gives a peak at 35,
pure (AC)n gives peaks at every even lag. usage: acn_split_figure.py [array] [window start0] [window bp]"""
import sys, os, csv
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
A = sys.argv[1] if len(sys.argv) > 1 else 'Mac_SAT01513'; G = A.split('_')[0]
V8 = 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15'; V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/ACn_split_check'
rd = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
r8 = sorted((r for r in rd(f'{V8}/run/cat59/59_catalogue_{G}.tsv') if r['array_id'] == A), key=lambda r: int(r['start0']))
r9 = sorted((r for r in rd(f'{V9}/run/cat59/59_catalogue_{G}.tsv') if r['array_id'] == A), key=lambda r: int(r['start0']))
chrom = (r9 or r8)[0]['chrom']
W0 = int(sys.argv[2]) if len(sys.argv) > 2 else min(int(r['start0']) for r in r8 + r9); WL = int(sys.argv[3]) if len(sys.argv) > 3 else 12000; W1 = W0 + WL
red = sorted([r for r in rd(f'{V9}/out/fClaHyb_{G}_satellites/03_unit_reduction.tsv') if r['array_id'] == A and r['decision'] == 'applied'], key=lambda r: -int(r['parent_copies']))[:3]   # the 3 classes with most copies
fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'); s = fa.get(chrom, W0, W1)
MAXLAG = max(90, int(1.3 * max([float(r['parent_unit_bp']) for r in red] or [60]))); x = np.frombuffer(s.encode(), dtype='S1'); lags = np.arange(1, MAXLAG + 1); prof = [float((x[:-k] == x[k:]).mean()) for k in lags]
plt = plot.setup(); fig = plt.figure(figsize=(11.69, 8.0)); gs = fig.add_gridspec(3, 1, height_ratios=[1.3, 1.1, 1.4], hspace=0.6)
ax = fig.add_subplot(gs[0]); fams = sorted({r['family'] for r in r8 + r9}); pal = plt.cm.tab10.colors; col = {f: pal[i % 10] for i, f in enumerate(fams)}
for y, (lab, R) in enumerate((('v4.8 runs', r8), ('v4.9 runs', r9))):
    for r in R:
        a, b = int(r['start0']), int(r['end'])
        if b < W0 or a > W1: continue
        ax.add_patch(plt.Rectangle((max(a, W0) / 1e3, 1 - y - 0.35), (min(b, W1) - max(a, W0)) / 1e3, 0.7, color=col[r['family']], lw=0))
    n = sum(1 for r in R if int(r['end']) > W0 and int(r['start0']) < W1); ax.text(W0 / 1e3, 1 - y + 0.42, f'{lab}: {n} runs in this window', fontsize=8, fontweight='bold')
ax.set_xlim(W0 / 1e3, W1 / 1e3); ax.set_ylim(-0.6, 1.8); ax.set_yticks([1, 0]); ax.set_yticklabels(['v4.8', 'v4.9'])
ax.set_xlabel(f'X AXIS = POSITION ON {chrom} (kb)', fontsize=8, fontweight='bold')
ax.legend(handles=[plt.matplotlib.patches.Patch(color=col[f], label=f) for f in fams], fontsize=7, frameon=False, ncol=4, loc='upper right', bbox_to_anchor=(1, 1.45))
ax.set_title(f'A  Runs of record in array {A}: the same stretch, v4.8 against v4.9', loc='left', fontsize=9, fontweight='bold')
ax2 = fig.add_subplot(gs[1]); ax2.axis('off'); y = 0.95
ax2.set_title('B  What step 03 split (the 3 classes with most copies)'[:0] + 'B  What step 03 split, the 3 classes with most copies (--split-multiples clear; 03_unit_reduction.tsv)', loc='left', fontsize=9, fontweight='bold')
for r in red:
    b = [int(v) for v in r['boundaries'].split(',')]; pc = r['parent_consensus']
    parts = ' | '.join(pc[b[i]:b[i + 1]] for i in range(len(b) - 1))
    ax2.text(0.0, y, f"class {r['parent_class']}: unit {r['parent_unit_bp']} bp, {r['parent_copies']} copies -> {r['n_subunits']} x {r['subunit_bp']} bp (adjacent sub-unit identity A_n = {r['A_n']}, call '{r['confidence']}', '{r['unit_label']}')",
             fontsize=8, transform=ax2.transAxes); y -= 0.17
    if len(pc) <= 80:
        ax2.text(0.02, y, f'unit:      {pc}', fontsize=8, family='monospace', transform=ax2.transAxes); y -= 0.15
        ax2.text(0.02, y, f'sub-units: {parts}', fontsize=8, family='monospace', transform=ax2.transAxes); y -= 0.22
    else:
        import edlib; sub = [pc[b[i]:b[i + 1]] for i in range(len(b) - 1)]
        idt = ['%d-%d %.0f %%' % (i + 1, j + 1, 100 * (1 - edlib.align(sub[i], sub[j], mode='NW')['editDistance'] / max(len(sub[i]), len(sub[j])))) for i in range(len(sub)) for j in range(i + 1, len(sub))]
        ax2.text(0.02, y, f"sub-units: {', '.join(str(len(q)) + ' bp' for q in sub)}; identity between sub-units: {'; '.join(idt)}", fontsize=8, transform=ax2.transAxes); y -= 0.22
ax3 = fig.add_subplot(gs[2]); ax3.bar(lags, prof, color='#9AA5B1', width=1.0)
for r in red: ax3.axvline(float(r['subunit_bp']), color='#C2410C', lw=1, ls=':')
for r in red: ax3.axvline(float(r['parent_unit_bp']), color='#1F4E79', lw=1, ls='--')
ax3.set_xlabel('X AXIS = LAG (bp): compare each base with the base this many bases further on', fontsize=8, fontweight='bold'); ax3.set_ylabel('share of identical bases')
ax3.set_title(f'C  Self-similarity of the genome sequence in the window ({WL:,} bp): dashed blue = the unit step 03 had, dotted orange = the sub-unit it was split into', loc='left', fontsize=9, fontweight='bold')
fig.suptitle(f'What --split-multiples did in array {A} ({chrom}), v4.8 against v4.9', fontsize=12, fontweight='bold', x=0.02, ha='left')
plot.provenance(fig, f'catalogues run/cat59 of v4.8 and v4.9; 03_unit_reduction.tsv of v4.9; genome fClaHyb_{G}_LG.fa; code/split_effect_figure.py, 2026-11-20. Diagnostic.')
fig.savefig(f'{OUT}/{A}_split_effect.png', dpi=plot.DPI); fig.savefig(f'{OUT}/{A}_split_effect.pdf'); print('written', OUT, '| window', chrom, W0, W1, '| runs v4.8', len(r8), 'v4.9', len(r9))
