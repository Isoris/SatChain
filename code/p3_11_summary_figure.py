"""p3_11_summary_figure.py (2026-11-17, pattern 3): one summary figure of the history of the composite unit.
A, B  what each spacer shares with a reference spacer (best reference of each genome; 200-bp windows, GT-rich windows left out):
      rows = loci of both genomes, columns = windows along the reference spacer, colour = identity where found.
C     where the satellite stops and resumes around the spacer, per locus, in the common monomer frame.
D     divergence levels: copies inside a locus, satellite flanks of the same units, loci against each other, dispersed copies.
E     the stepwise history (history_steps.tsv).
Every number drawn is in a table: window_hits.tsv + window_flags.tsv, backbone_windows_best_reference.tsv, junction_frames.tsv,
ages_per_locus.tsv, part_copy_summary.tsv, history_steps.tsv.  Output: summary_P3_history.pdf / .png (450 dpi).
usage: p3_11_summary_figure.py"""
import sys, os, textwrap
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
plt = plt_setup()
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
LF = [r for r in rd(f'{OUT}/locus_forms.tsv') if r['main_form'] == '1' and r['status'] == 'ok' and int(r['n_units']) >= 3]; info = {f"{r['locus']}|F1": r for r in LF}
THR = [float(l.split('threshold =')[1]) for l in open(f'{OUT}/log_p3_09.txt') if 'threshold =' in l][0]
FL = {(r['ref'], r['window_start']): r['flagged'] for r in rd(f'{OUT}/window_flags.tsv')}; H = [h for h in rd(f'{OUT}/window_hits.tsv') if FL[(h['ref'], h['window_start'])] == '0']
BR = rd(f'{OUT}/backbone_windows_best_reference.tsv'); JF = rd(f'{OUT}/junction_frames.tsv'); AG = rd(f'{OUT}/ages_per_locus.tsv')
def sub(r): s = r['subfamily']; return s.split('.', 1)[-1] if 'Sat03.' in s else s.replace('.V1', '')
order = sorted(info, key=lambda n: (info[n]['genome'] != 'Mac', not info[n]['subfamily'].startswith(('MacSat03', 'GarSat03')), info[n]['subfamily'], info[n]['chrom']))
fig = plt.figure(figsize=(8.27, 11.69)); cmap = plt.get_cmap('viridis')
ANN = {'RTE': ('#6c3483', 'window lies in the RTE body (earlier consensus)'), 'TE': ('#aeb6bf', 'other part of the EDTA entry TE_00003409'), 'NEW': ('#f7dc6f', 'in neither reference')}
for q, G in enumerate(GEN):
    br = [b for b in BR if b['genome'] == G]; ref = br[0]['ref']; ws = [b['window_start'] for b in br]; ax = fig.add_axes([0.10, 0.80 - q * 0.205, 0.80, 0.145])
    M = np.full((len(order), len(ws)), np.nan); hh = {(h['target'], h['window_start']): h for h in H if h['ref'] == ref}
    for i, n in enumerate(order):
        for j, w in enumerate(ws):
            if n == ref: M[i, j] = 1.0
            else:
                h = hh.get((n, w))
                if h and h['found'] == '1': M[i, j] = float(h['identity'])
    im = ax.imshow(M, aspect='auto', cmap=cmap, vmin=THR, vmax=1.0, interpolation='nearest')
    ax.set_yticks(range(len(order))); ax.set_yticklabels([f"{info[n]['genome']} {info[n]['chrom'][-4:]} {sub(info[n])}" + (' (reference)' if n == ref else '') for n in order], fontsize=3.6)
    ax.set_xticks(range(0, len(ws), 2)); ax.set_xticklabels([f'{int(w) / 1000:.1f}' for w in ws[::2]], fontsize=4, rotation=90)
    nm = sum(1 for n in order if info[n]['genome'] == 'Mac'); ax.axhline(nm - 0.5, color='white', lw=1.2)
    for j, b in enumerate(br):
        k = 'RTE' if b['RTE_body'] else 'TE' if b['TE_00003409'] else 'NEW'; ax.add_patch(Rectangle((j - 0.5, -2.2), 1, 1.3, color=ANN[k][0], clip_on=False, lw=0))
    ax.set_xlabel(f'X AXIS = POSITION ALONG THE REFERENCE SPACER (kb), {info[ref]["genome"]} {info[ref]["chrom"][-4:]} {sub(info[ref])}; one column = one 200-bp window', fontsize=6, fontweight='bold')
    ax.set_title(f"{'AB'[q]}  What the spacers share with the {G} reference spacer (white = window not found; identity > {THR:.2f} = above 99.9 % of shuffled windows)", fontsize=7, loc='left', fontweight='bold', pad=11)
    cb = fig.colorbar(im, cax=fig.add_axes([0.915, 0.80 - q * 0.205, 0.012, 0.145])); cb.set_label('COLOUR = IDENTITY OF THE WINDOW', fontsize=5.5); cb.ax.tick_params(labelsize=5)
    for sp in ax.spines.values(): sp.set_visible(False)
    if q == 0: ax.legend([Rectangle((0, 0), 1, 1, color=v[0]) for v in ANN.values()], [v[1] for v in ANN.values()], fontsize=5, frameon=False, ncol=3, loc='lower left', bbox_to_anchor=(0.0, 1.16), title='strip above each map (what the reference window is):', title_fontsize=5)
# C junctions
ax = fig.add_axes([0.10, 0.375, 0.36, 0.165]); jj = [j for j in JF if j['stop_master'] != '']; jo = sorted(jj, key=lambda j: (j['genome'] != 'Mac', j['subfamily'], j['chrom']))
for y, j in enumerate(jo):
    a, b = int(j['stop_master']), int(j['resume_master']); ax.plot([a, b], [y, y], color='#d5d8dc', lw=0.5, zorder=1); ax.scatter([a], [y], s=8, color='#8E2C48', zorder=2, lw=0); ax.scatter([b], [y], s=8, color='#2C6E9B', zorder=2, lw=0)
ax.set_yticks(range(len(jo))); ax.set_yticklabels([f"{j['genome']} {j['chrom'][-4:]} {sub(j)}" for j in jo], fontsize=3.6); ax.invert_yaxis(); ax.set_xlim(0, 232)
ax.set_xlabel('X AXIS = POSITION IN THE MONOMER, COMMON FRAME (1 to 231)', fontsize=6, fontweight='bold'); ncl = len({j.get('junction_class') for j in jo})
ax.set_title(f'C  Where the satellite stops and resumes: {ncl} different junctions in {len(jo)} loci', fontsize=7, loc='left', fontweight='bold')
ax.legend(handles=[Line2D([], [], marker='o', ls='', color='#8E2C48', ms=3, label='last satellite base before the spacer (stop)'), Line2D([], [], marker='o', ls='', color='#2C6E9B', ms=3, label='first satellite base after the spacer (resume)')], fontsize=5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.15), ncol=2)
# D divergence levels
ax = fig.add_axes([0.56, 0.375, 0.40, 0.165]); cats = [('spacer_within_neighbours', 'spacers of\nneighbouring units,\nsame locus'), ('spacer_within_others', 'spacers of\ndistant units,\nsame locus'), ('flank_within_neighbours', 'satellite flanks of\nneighbouring units'),
                                                     ('monomer_adjacent_in_flank', 'consecutive\nmonomers in\nthe array'), ('monomer_nearest_locus', 'monomer vs\nnearest\nother locus'), ('spacer_nearest_locus', 'spacer vs\nnearest\nother locus')]
col = {'Mac': '#1f618d', 'Gar': '#ca6f1e'}; rg = np.random.default_rng(3)
for k, (c, lab) in enumerate(cats):
    for G in GEN:
        v = [float(r[c]) for r in AG if r['genome'] == G and r[c] not in ('', 'nan') and float(r[c]) > 0]; x = k + (-0.17 if G == 'Mac' else 0.17) + rg.uniform(-0.07, 0.07, len(v))
        ax.scatter(x, v, s=5, color=col[G], alpha=0.75, lw=0)
        if v: ax.plot([k + (-0.3 if G == 'Mac' else 0.04), k + (-0.04 if G == 'Mac' else 0.3)], [np.median(v)] * 2, color=col[G], lw=1.2)
cp = f'{OUT}/part_copy_summary.tsv'; ncat = len(cats)
if os.path.exists(cp):
    cs = [c for c in rd(cp) if c['where'] == 'dispersed' and c['identity_median'] not in ('', None) and int(c['copies']) >= 3]
    for G in GEN:
        v = [1 - float(c['identity_median']) for c in cs if c['genome'] == G]
        if v:
            x = ncat + (-0.17 if G == 'Mac' else 0.17) + rg.uniform(-0.07, 0.07, len(v)); ax.scatter(x, v, s=5, color=col[G], alpha=0.75, lw=0, marker='^'); ax.plot([ncat + (-0.3 if G == 'Mac' else 0.04), ncat + (-0.04 if G == 'Mac' else 0.3)], [np.median(v)] * 2, color=col[G], lw=1.2)
    cats = cats + [('disp', 'dispersed copies\nof spacer parts\n(one point per part)')]
ax.set_yscale('log'); ax.set_xticks(range(len(cats))); ax.set_xticklabels([l for _, l in cats], fontsize=4.3); ax.set_ylabel('Y = DIVERGENCE (1 - identity), log scale', fontsize=6, fontweight='bold')
ax.set_title('D  How different the copies are: inside a locus, between loci, elsewhere', fontsize=7, loc='left', fontweight='bold')
ax.legend(handles=[Line2D([], [], marker='o', ls='', color=col['Mac'], ms=3, label='Mac: one point per locus (line = median)'), Line2D([], [], marker='o', ls='', color=col['Gar'], ms=3, label='Gar: one point per locus (line = median)')], fontsize=5, frameon=False, loc='lower right')
# E history
hp = f'{OUT}/history_steps.tsv'
if os.path.exists(hp):
    hs = rd(hp); y = 0.305; fig.text(0.04, y + 0.012, 'E  Stepwise history (full evidence and what would falsify each step: history_steps.tsv)', fontsize=7, fontweight='bold')
    lc = {'observation': '#1e8449', 'structural inference': '#b9770e', 'candidate history': '#922b21'}
    for h in hs:
        txt = textwrap.wrap(f"{h['order']}. {h['event']}", 175); fig.text(0.04, y, '\n'.join(txt), fontsize=4.9, va='top'); fig.text(0.965, y, h['level'], fontsize=4.9, va='top', ha='right', color=lc.get(h['level'], 'black'), fontweight='bold'); y -= 0.0082 * len(txt) + 0.0035
fig.text(0.99, 0.006, 'pattern 3 (one spacer backbone): Mac and Gar composite loci of the 03 satellites; spacer = non-satellite part of the main length form; code/p3_11_summary_figure.py, 2026-11-17; patterns_2026-11-17/P3_spacer_backbone/', fontsize=4.5, color='#555555', ha='right')
fig.savefig(f'{OUT}/summary_P3_history.pdf'); fig.savefig(f'{OUT}/summary_P3_history.png', dpi=450); print('written')
