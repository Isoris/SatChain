"""h2_analyse_readable.py (2026-11-21): readable redraw of the two h2_analyse.py figures (author: larger text, shorter bars).
No analysis is rerun: every value is read from the tables h2_analyse.py / h2_measure.py already wrote in RESULTS/
(<G>_windows.tsv, H2_abundance_windows.tsv, H2_abundance_perchrom.tsv, H2_architecture_pairs.tsv, H2_architecture_summary.tsv).
Same window filter (>= 50 kb ACGT) as h2_analyse.py. Outputs RESULTS/fig1_abundance_a_readable.png (hexbins), fig1_abundance_b_readable.png
(rho per measure), fig2_architecture_a_readable.png (violins), fig2_architecture_b_readable.png (paired differences).
usage: python -E -P h2_analyse_readable.py   (no arguments)"""
import sys, os
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; R = f'{V9}/extras/hypotheses_2026-11-21/H2_insulator_abundance/RESULTS'
GEN = [g for g in ('Gar', 'Mac') if os.path.exists(f'{R}/{g}_loci.tsv')]
FS = dict(title=13, label=12, tick=11, text=10, sup=15)
plt = plot.setup(); from matplotlib.lines import Line2D; from matplotlib.patches import Patch
COL = dict(poor='#4E79A7', neg='#BAB0AC', rich='#E15759', pos='#59A14F')
PROV = 'h2_analyse_readable.py 2026-11-21; values read from RESULTS tables of h2_measure.py + h2_analyse.py'
rng = np.random.default_rng(3)
def itl(G): return r'$\it{C.}$ $\it{' + ('gariepinus' if G == 'Gar' else 'macrocephalus') + '}$'
def ptitle(ax, t): ax.set_title(t, loc='left', fontsize=FS['title'], fontweight='bold')
def sup(fig, t): fig.suptitle(t, fontsize=FS['sup'], fontweight='bold', x=0.02, ha='left')
def fnum(v):
    try: return float(v)
    except (TypeError, ValueError): return np.nan
XS = [('det_micro_bp', 'detector micro bp', 'micro bp'), ('det_mini_bp', 'detector mini bp', 'mini bp'), ('det_mini_outside_blocks_bp', 'detector mini bp outside compound blocks', 'mini bp\noutside\nblocks'),
      ('det_micro_outside_regions_bp', 'detector micro bp outside SatChain regions', 'micro bp\noutside\nregions'), ('motif_tract_bp', 'SatChain-region motif tract bp', 'motif\ntract bp')]
AW = io.rows(f'{R}/H2_abundance_windows.tsv'); AC_ = io.rows(f'{R}/H2_abundance_perchrom.tsv')
PAIRS = io.rows(f'{R}/H2_architecture_pairs.tsv'); SUMM = io.rows(f'{R}/H2_architecture_summary.tsv')

# ---------- fig1 a: hexbins ----------
fig = plt.figure(figsize=(10, 9.5)); L = 'ABCD'; k = 0
for gi, G in enumerate(GEN):
    W = [w for w in io.rows(f'{R}/{G}_windows.tsv') if int(w['acgt_bp']) >= 50000]
    E = np.array([int(w['E_copies']) for w in W], float)
    for xi, (key, lab, short) in enumerate(XS[:2]):
        X = np.array([int(w[key]) for w in W], float)
        ax = fig.add_axes([0.09 + 0.47 * xi, 0.55 - 0.44 * gi, 0.3, 0.32])
        hb = ax.hexbin(np.log10(X + 1), np.log10(E + 1), gridsize=35, bins='log', cmap='Greys', mincnt=1)
        cb = fig.colorbar(hb, ax=ax, fraction=0.07, pad=0.03); cb.set_label('windows (log)', fontsize=FS['text']); cb.ax.tick_params(labelsize=FS['text'])
        ax.tick_params(labelsize=FS['tick']); ax.set_xlabel(f'log10({short} + 1)', fontsize=FS['label']); ax.set_ylabel('log10(E copies + 1)', fontsize=FS['label'])
        r = next(a for a in AW if a['genome'] == G and a['x'] == lab)
        ax.text(0.04, 0.95, f"rho {float(r['rho']):.2f}", transform=ax.transAxes, fontsize=FS['tick'], fontweight='bold', va='top')
        ptitle(ax, f'{L[k]}  {itl(G)}, {short}'); k += 1
fig.text(0.03, 0.025, 'one hexagon = 100-kb windows (>= 50 kb ACGT); grey level = number of windows; micro / mini bp = detector scan; rho = Spearman', fontsize=FS['text'], color='#333333')
lo_ok = all(float(a['rho_ci_lo_chrom_boot']) > 0 for a in AW if a['x'] in ('detector micro bp', 'detector mini bp'))
sup(fig, 'E copies rise with micro / mini bp per window' if lo_ok else 'E copies vs micro / mini bp per window')
plot.provenance(fig, PROV); fig.savefig(f'{R}/fig1_abundance_a_readable.png', dpi=plot.DPI); plt.close(fig)

# ---------- fig1 b: rho per measure ----------
fig = plt.figure(figsize=(10, 9.5))
for gi, G in enumerate(GEN):
    ax = fig.add_axes([0.1, 0.56 - 0.41 * gi, 0.6, 0.31]); rr = {a['x']: a for a in AW if a['genome'] == G}
    for xi, (key, lab, short) in enumerate(XS):
        a = rr[lab]; lo, hi = [float(v) for v in a['NEG_shift_rho_95'].split('..')]; rho = float(a['rho'])
        ax.add_patch(plt.Rectangle((xi - 0.35, lo), 0.7, hi - lo, color=COL['neg'], alpha=0.7, lw=0))
        ax.bar(xi, rho, width=0.5, color=COL['rich'], alpha=0.85)
        ax.errorbar(xi, rho, yerr=[[rho - float(a['rho_ci_lo_chrom_boot'])], [float(a['rho_ci_hi_chrom_boot']) - rho]], color='k', lw=1, capsize=3)
        pc = np.array([fnum(c['rho']) for c in AC_ if c['genome'] == G and c['x'] == lab]); pc = pc[np.isfinite(pc)]
        ax.scatter(xi + rng.uniform(-0.15, 0.15, len(pc)), pc, s=9, color='#3B3B3B', zorder=3)
        ax.scatter([xi + 0.33], [float(a['POS_synthetic_E_from_mini_rho'])], marker='D', s=40, color=COL['pos'], zorder=4)
        ax.text(xi, -0.08, f'{rho:.2f}', ha='center', va='top', fontsize=FS['text'], fontweight='bold', color=COL['rich'])
    ax.axhline(0, color='k', lw=0.6); ax.set_ylim(-0.25, 1.05); ax.set_xlim(-0.6, len(XS) - 0.4)
    ax.set_xticks(range(len(XS))); ax.set_xticklabels([x[2] for x in XS], fontsize=FS['tick']); ax.tick_params(axis='y', labelsize=FS['tick'])
    ax.set_ylabel('Spearman rho', fontsize=FS['label']); ptitle(ax, f'{"AB"[gi]}  {itl(G)}, {int(rr[XS[0][1]]["windows"]):,} windows')
lx = fig.add_axes([0.73, 0.4, 0.26, 0.45]); lx.axis('off')
lx.legend(handles=[Patch(color=COL['rich'], alpha=0.85, label='genome-wide rho'), Line2D([], [], color='k', lw=1, label='95 % CI (chromosome\nblock bootstrap)'),
                   Line2D([], [], marker='o', ls='', color='#3B3B3B', ms=4, label='per-chromosome rho'), Patch(color=COL['neg'], alpha=0.7, label='NEG- circular shift\nof E (95 % range)'),
                   Line2D([], [], marker='D', ls='', color=COL['pos'], ms=7, label='POS- synthetic E\n~ mini bp')], fontsize=FS['text'], frameon=False, loc='upper left')
lx.text(0.0, 0.2, 'rho of E copies per 100-kb window\nwith each measure;\nbold number = genome-wide rho\nblocks = compound blocks\nregions = SatChain regions', fontsize=FS['text'], va='top', transform=lx.transAxes)
abv = sum(1 for a in AW if float(a['rho_ci_lo_chrom_boot']) > float(a['NEG_shift_rho_95'].split('..')[1]))
sup(fig, f'rho above NEG- range in {abv} of {len(AW)} tests')
plot.provenance(fig, PROV); fig.savefig(f'{R}/fig1_abundance_b_readable.png', dpi=plot.DPI); plt.close(fig)

# ---------- fig2 a: violins ----------
sets = GEN + ['POS-null', 'POS-suppress']; names = {**{g: itl(g) for g in GEN}, 'POS-null': 'POS-null\n(simulated)', 'POS-suppress': 'POS-suppress\n(simulated)'}
MET = (('all', 'all tracts', 'median tract bp (all tracts)'), ('nonE', 'nonE-adjacent tracts', 'median tract bp (nonE-adjacent)'), ('substrate', 'substrate', 'median substrate bp'))
fig = plt.figure(figsize=(10, 9.5))
for mi, (nm, lab, _) in enumerate(MET):
    ax = fig.add_axes([0.1, 0.665 - 0.27 * mi, 0.87, 0.2]); pos = 0; ticks = []
    for s in sets:
        rr = [r for r in PAIRS if r['set'] == s]
        for w, col in (('poor', COL['poor']), ('poorNEG', COL['neg']), ('rich', COL['rich'])):
            v = np.array([fnum(r[f'{nm}_{w}']) for r in rr]); v = v[np.isfinite(v)]
            if len(v) > 2:
                vp = ax.violinplot([np.log10(v)], positions=[pos], widths=0.8, showmedians=True)
                for b in vp['bodies']: b.set_facecolor(col); b.set_alpha(0.75)
                for kk in ('cmedians', 'cmins', 'cmaxes', 'cbars'): vp[kk].set_color('k'); vp[kk].set_linewidth(0.8)
            pos += 1
        ticks.append((pos - 2, names[s])); pos += 0.8
    ax.set_xticks([t[0] for t in ticks]); ax.set_xticklabels([t[1] for t in ticks] if mi == 2 else [], fontsize=FS['tick'])
    ax.tick_params(axis='y', labelsize=FS['tick']); ax.set_ylabel('log10 bp', fontsize=FS['label'])
    for t in ticks: ax.axvline(t[0] + 1.9, color='#DDDDDD', lw=0.8) if t is not ticks[-1] else None
    ptitle(ax, f'{"ABC"[mi]}  {lab}')
fig.legend(handles=[Patch(color=COL['poor'], label='E-poor locus (0 E)'), Patch(color=COL['neg'], label='NEG- E-poor + random E breaks'), Patch(color=COL['rich'], label='E-rich locus (>= 3 E)')],
           fontsize=FS['text'], loc='upper left', ncol=3, frameon=False, bbox_to_anchor=(0.08, 0.95))
fig.text(0.03, 0.025, 'value = median uninterrupted (motif)n tract length per locus; pairs matched on motif and motif-tract bp; POS- = simulated (AC)n loci', fontsize=FS['text'], color='#333333')
short = [x for x in SUMM if x['set'] in GEN and x['group'] == 'all' and x['contrast'] == 'REAL rich-poor' and x['metric'] in [m[2] for m in MET]]
nsh = sum(1 for x in short if float(x['ci95_hi']) < 0)
sup(fig, f'E-rich loci: shorter tracts in {nsh} of {len(short)} real comparisons')
plot.provenance(fig, PROV); fig.savefig(f'{R}/fig2_architecture_a_readable.png', dpi=plot.DPI); plt.close(fig)

# ---------- fig2 b: paired differences ----------
fig = plt.figure(figsize=(10, 9.5)); ax = fig.add_axes([0.2, 0.1, 0.55, 0.79]); y = 0.9; yt = []; gl = []
mlab = {'median tract bp (nonE-adjacent)': 'nonE-adjacent', 'median tract bp (all tracts)': 'all tracts', 'median substrate bp': 'substrate'}
for s in sets:
    y0 = y
    for nm in ('median tract bp (nonE-adjacent)', 'median tract bp (all tracts)', 'median substrate bp'):
        for con, col in (('REAL rich-poor', COL['rich']), ('NEG- random E in poor - poor', COL['neg']), ('EXCESS rich - poorNEG', '#3B3B3B')):
            r = [x for x in SUMM if x['set'] == s and x['group'] == 'all' and x['metric'] == nm and x['contrast'] == con]
            if not r: continue
            r = r[0]; m = float(r['median_diff_bp'])
            ax.errorbar(m, y, xerr=[[m - float(r['ci95_lo'])], [float(r['ci95_hi']) - m]], fmt='o', color=col, ms=6, lw=1.4)
            y += 1
        yt.append((y - 2, mlab[nm])); y += 0.5
    gl.append((y0 - 1.0, names[s].replace('\n', ' '))); y += 1.5
ax.axvline(0, color='k', lw=0.7); ax.set_yticks([t[0] for t in yt]); ax.set_yticklabels([t[1] for t in yt], fontsize=FS['tick'])
ax.tick_params(axis='x', labelsize=FS['tick'])
for yy, g in gl: ax.text(0.01, yy, g, transform=ax.get_yaxis_transform(), fontsize=FS['label'], fontweight='bold', ha='left', va='center')
ax.set_ylim(y - 1.2, -1.0)
ax.set_xlabel('paired difference of median tract (bp)', fontsize=FS['label']); ptitle(ax, 'A  Paired differences')
fig.legend(handles=[Line2D([], [], marker='o', ls='', color=COL['rich'], ms=7, label='REAL: E-rich\nminus E-poor'), Line2D([], [], marker='o', ls='', color=COL['neg'], ms=7, label='NEG-: E-poor + random E\nminus E-poor'),
                    Line2D([], [], marker='o', ls='', color='#3B3B3B', ms=7, label='EXCESS: E-rich minus\nE-poor + random E')], fontsize=FS['text'], loc='upper left', bbox_to_anchor=(0.77, 0.89), frameon=False, labelspacing=1.2)
fig.text(0.78, 0.55, 'dot = median of pairs\nbar = bootstrap 95 % CI\nEXCESS < 0 = shorter than\nrandom breaks predict', fontsize=FS['text'], va='top')
exc = [x for x in SUMM if x['set'] in GEN and x['group'] == 'all' and x['contrast'] == 'EXCESS rich - poorNEG' and x['metric'] in mlab]
sup(fig, f'EXCESS below 0 in {sum(1 for x in exc if float(x["ci95_hi"]) < 0)} of {len(exc)} real comparisons')
plot.provenance(fig, PROV); fig.savefig(f'{R}/fig2_architecture_b_readable.png', dpi=plot.DPI); plt.close(fig)
print('figures done', flush=True)
