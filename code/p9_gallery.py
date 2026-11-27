"""p9_gallery.py (2026-11-17, pattern 9; draws only what is in the P9 tables: positions_<G>.tsv, families_<G>.tsv, arrays_rates_<G>.tsv,
spectrum.tsv, order_arrays_<G>.tsv). One page per family (families with >= MINPAGE copies used): the monomer with every position
coloured by its label, the partition as stacked bars along the monomer, the single-copy rate of every array, the family partition in
every sensitivity run, and the regime. One summary figure per genome (PDF + PNG 450 dpi).
Outputs (P9 folder): gallery/P9_gallery_<G>.pdf, gallery/P9_gallery_<G>_p1.png, P9_summary_<G>.pdf / .png
usage: p9_gallery.py"""
import os, csv, collections
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); P9 = f'{R}/patterns_2026-11-17/P9_variation_regimes'; os.makedirs(P9 + '/gallery', exist_ok=True); MINPAGE = 100
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'ps.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 0.6})
INK = '#0b0b0b'; INK2 = '#52514e'
LEV = [('sub', 'between subfamilies', '#2a78d6'), ('arr', 'between arrays of a subfamily', '#eb6834'), ('ver', 'between versions inside an array', '#1baf7a'), ('rec', 'recurrent, unstructured', '#eda100'), ('single', 'single copies', '#e87ba4')]
POSCOL = {'sub': 'share_between_subfamilies', 'arr': 'share_between_arrays', 'ver': 'share_between_versions', 'rec': 'share_recurrent_unstructured', 'single': 'share_single_copies'}
LAB = [('invariant', '#eceae6'), ('single-copy only', '#e87ba4'), ('rare', '#b9b2e8'), ('ancestral', '#2a78d6'), ('array-specific', '#eb6834'), ('within-array structured', '#1baf7a'), ('unlinked', '#eda100'), ('mixed', '#8a8984'), ('not read', '#ffffff')]
LCOL = dict(LAB); PLACE = {'candidate centromere': '#6250d6', 'arm': '#8a8984'}
PROV = 'P9 variation regimes, 2026-11-17; definitions denovo_final_2026-11-17b; copies: complete, step-03 identity >= 85; partition: <= 300 copies per array, arrays >= 20 copies; code/p9_partition.py, p9_rates.py, p9_gallery.py'
def rows(p): return list(csv.DictReader(open(p), delimiter='\t')) if os.path.exists(p) else []
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return float('nan')
def shares(s): return {k: fl(v) for k, v in (x.split(':') for x in s.split(';'))} if s and s != 'NA' else None
def stack(ax, y, sh, h=0.7):
    x = 0
    for k, _, c in LEV:
        v = sh.get(k, 0); v = 0 if v != v else v; ax.add_patch(Rectangle((x, y - h / 2), v, h, facecolor=c, edgecolor='white', linewidth=0.6)); x += v
for G in ('Gar', 'Mac'):
    fam = rows(f'{P9}/families_{G}.tsv'); pos = collections.defaultdict(list); arr = collections.defaultdict(list)
    for r in rows(f'{P9}/positions_{G}.tsv'): pos[r['family']].append(r)
    for r in rows(f'{P9}/arrays_rates_{G}.tsv'): arr[r['family']].append(r)
    order = collections.defaultdict(collections.Counter)
    for r in rows(f'{P9}/order_arrays_{G}.tsv'): order[r['family']][r['answer']] += 1
    fam = [f for f in fam if int(f['copies_used']) >= MINPAGE]
    with PdfPages(f'{P9}/gallery/P9_gallery_{G}.pdf') as pdf:
        for pn, f in enumerate(fam, 1):
            F = f['family']; pp = pos[F]; L = len(pp); fig = plt.figure(figsize=(11.69, 8.27)); sh = {k: fl(f['share_' + k]) for k, _, _ in LEV}
            fig.text(0.03, 0.965, f'{F}: where the variation sits', fontsize=15, fontweight='bold', color=INK, va='center')
            fig.text(0.97, 0.965, f'regime: {f["regime"]}', fontsize=13, fontweight='bold', color=INK, va='center', ha='right')
            fig.text(0.03, 0.935, f'{G}; unit {f["unit_bp"]} bp; {f["copies_used"]} copies used of {f["copies_stored"]} (<= {f["cap_per_array"]} per array); {f["arrays"]} arrays, {f["subfamilies"]} subfamilies, {f["groups"]} (subfamily, array) groups; '
                     f'{f["versions_total"]} versions inside arrays (median {f["versions_per_group_median"]} per group, {fl(f["unplaced_share"]):.0%} of copies unplaced); mean diversity per position {f["mean_diversity_per_position"]}', fontsize=7.5, color=INK2, va='center')
            # A: the monomer, label colours
            W = 113 if L > 113 else L; nr = int(np.ceil(L / W)); axA = fig.add_axes([0.03, 0.70, 0.94, 0.20]); axA.set_xlim(0, W); axA.set_ylim(nr, 0); axA.axis('off'); fs = 5.2 if nr <= 6 else 0
            for j, r in enumerate(pp):
                x, y = j % W, j // W; axA.add_patch(Rectangle((x, y + 0.08), 1, 0.84, facecolor=LCOL.get(r['label'], '#ffffff'), edgecolor='#d8d6d0' if r['label'] in ('not read', 'invariant') else 'white', linewidth=0.3))
                if fs: axA.text(x + 0.5, y + 0.5, r['main_base'], ha='center', va='center', fontsize=fs, color=INK, family='DejaVu Sans Mono')
            for y in range(nr): axA.text(-0.4, y + 0.5, str(y * W + 1), ha='right', va='center', fontsize=5, color=INK2)
            fig.text(0.03, 0.908, 'A  The monomer (main base of every position), coloured by the label of the position' + ('' if fs else ' (letters not drawn: unit too long; see positions table)'), fontsize=8.5, fontweight='bold', color=INK)
            cnt = collections.Counter(r['label'] for r in pp)
            fig.legend(handles=[Patch(facecolor=c, edgecolor='#b0aea8', linewidth=0.4, label=f'{l} ({cnt.get(l, 0)})') for l, c in LAB], loc='upper left', bbox_to_anchor=(0.03, 0.695), ncol=9, frameon=False, fontsize=6.5, handlelength=1.1, columnspacing=1.0)
            # B: stacked bars along the monomer
            axB = fig.add_axes([0.06, 0.435, 0.91, 0.19]); x = np.arange(1, L + 1); n = np.array([max(fl(r['copies_read']), 1) for r in pp]); div = np.array([fl(r['ss_total']) for r in pp]) / n; bot = np.zeros(L)
            for k, nm, c in LEV:
                v = np.nan_to_num(np.array([fl(r[POSCOL[k]]) for r in pp])) * np.nan_to_num(div); axB.bar(x, v, bottom=bot, width=1.0, color=c, linewidth=0); bot += v
            axB.set_xlim(0.5, L + 0.5); axB.set_xlabel('position in the monomer (family representative)', fontsize=7); axB.set_ylabel('diversity of the position\n(1 - sum of squared base shares)', fontsize=7); axB.tick_params(length=2, colors=INK2); axB.grid(axis='y', color='#e4e2dc', linewidth=0.4); axB.set_axisbelow(True)
            fig.text(0.03, 0.64, 'B  How the variation of every position divides (bar height = diversity of the position)', fontsize=8.5, fontweight='bold', color=INK)
            fig.legend(handles=[Patch(color=c, label=nm) for _, nm, c in LEV], loc='upper left', bbox_to_anchor=(0.50, 0.652), ncol=5, frameon=False, fontsize=6.5, handlelength=1.1, columnspacing=1.0)
            # C: per-array single-copy rates
            axC = fig.add_axes([0.06, 0.10, 0.50, 0.25]); aa = sorted(arr[F], key=lambda r: (r['chrom'], int(r['start0']))); dep = 100 if sum(1 for r in aa if r['rate_at_100_copies'] != 'NA') >= max(1, len(aa) // 2) else 50
            aa = [r for r in aa if r[f'rate_at_{dep}_copies'] != 'NA']
            if aa:
                y = np.array([fl(r[f'rate_at_{dep}_copies']) for r in aa]) * 1000; axC.vlines(range(len(aa)), 0, y, color='#d8d6d0', linewidth=0.8)
                axC.scatter(range(len(aa)), y, s=22, c=[PLACE[r['place']] for r in aa], edgecolors='white', linewidths=0.6, zorder=3)
                axC.set_xticks(range(len(aa))); axC.set_xticklabels([f"{r['chrom'].split('_')[-1]} {r['subfamily'].split('.')[-1]}\n{r['copies']}" for r in aa], fontsize=max(3.2, min(6, 150 / max(1, len(aa)))), rotation=90 if len(aa) > 8 else 0)
                axC.set_ylim(0, max(y.max() * 1.15, 0.05)); axC.set_xlim(-0.7, len(aa) - 0.3); axC.legend(handles=[Line2D([], [], marker='o', ls='', color=c, label=l + ' array') for l, c in PLACE.items()], frameon=False, fontsize=6.5, loc='upper right')
                med = float(np.median(y)); axC.text(0.01, 0.97, f'median {med:.2f}, range {y.min():.2f}-{y.max():.2f} per 1,000 copies and position', transform=axC.transAxes, fontsize=6.5, color=INK2, va='top')
            else: axC.text(0.5, 0.5, 'no array with >= 50 copies', transform=axC.transAxes, ha='center', color=INK2)
            axC.set_ylabel(f'single-copy changes per 1,000 copies\nand position, at {dep} copies', fontsize=7); axC.tick_params(length=2, colors=INK2); axC.grid(axis='y', color='#e4e2dc', linewidth=0.4); axC.set_axisbelow(True)
            fig.text(0.03, 0.375, f'C  New changes: single-copy changes of every array, at a common number of copies ({dep}); x = chromosome, subfamily, copies', fontsize=8.5, fontweight='bold', color=INK)
            # D: family partition in every run
            axD = fig.add_axes([0.70, 0.17, 0.27, 0.18]); runs = [('this page (cap 300)', sh)] + [(nm, shares(f.get(k))) for nm, k in (('cap 100', 'cap100_shares'), ('cap 1,000', 'cap1000_shares'), ('half 1 of the copies', 'half1_shares'), ('half 2 of the copies', 'half2_shares'), ('applied subfamilies', 'applied_definitions_shares'))]
            runs = [(a, b) for a, b in runs if b]
            for i, (nm, s_) in enumerate(runs): stack(axD, i, s_)
            axD.set_yticks(range(len(runs))); axD.set_yticklabels([a for a, _ in runs], fontsize=6.5); axD.set_ylim(len(runs) - 0.4, -0.6); axD.set_xlim(0, 1); axD.set_xlabel('share of the family variation', fontsize=7); axD.tick_params(length=2, colors=INK2)
            fig.text(0.62, 0.375, 'D  The family as a whole, in every run (colours as in B)', fontsize=8.5, fontweight='bold', color=INK)
            oc = order[F]; txt = [' '.join(f'{nm.split(",")[0]} {sh[k]:.2f};' for k, nm, _ in LEV), f'regime in all runs: {f["regime_runs"]}'[:150],
                                  f'candidate centromere groups {f["groups_in_candidate_centromere"]} of {f["groups"]}; between-array variation following place: excess {f["cen_excess_share"]} (p {f["cen_p"]}); chromosome: excess {f["chrom_excess_share"]} (p {f["chrom_p"]})',
                                  'order of versions, arrays: ' + ('; '.join(f'{k} {v}' for k, v in oc.most_common()) if oc else 'no array with >= 60 copies')]
            for i, t in enumerate(txt): fig.text(0.62, 0.115 - i * 0.02, t, fontsize=6.2, color=INK2)
            fig.text(0.97, 0.012, PROV, fontsize=5.2, color=INK2, ha='right'); fig.text(0.03, 0.012, f'page {pn}', fontsize=5.5, color=INK2); pdf.savefig(fig)
            if pn == 1: fig.savefig(f'{P9}/gallery/P9_gallery_{G}_p1.png', dpi=450)
            plt.close(fig)
    # ---------------- summary figure
    fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.03, 0.965, f'{G}: regimes of variation, new changes and order of versions', fontsize=15, fontweight='bold', color=INK, va='center')
    top = sorted(fam, key=lambda f: -int(f['copies_stored']))[:32]; top.sort(key=lambda f: (f['regime'], -int(f['copies_stored']))); ax = fig.add_axes([0.20, 0.07, 0.22, 0.83])
    for i, f in enumerate(top): stack(ax, i, {k: fl(f['share_' + k]) for k, _, _ in LEV}, 0.74)
    ax.set_yticks(range(len(top))); ax.set_yticklabels([f"{f['family']}  {f['regime']}  n={f['copies_used']}" for f in top], fontsize=5.6); ax.set_ylim(len(top) - 0.4, -0.6); ax.set_xlim(0, 1); ax.set_xlabel('share of the family variation', fontsize=7); ax.tick_params(length=2, colors=INK2)
    fig.text(0.03, 0.925, 'A  Partition of the 32 families with most copies (grouped by regime)', fontsize=8.5, fontweight='bold', color=INK)
    fig.legend(handles=[Patch(color=c, label=nm) for _, nm, c in LEV], loc='lower left', bbox_to_anchor=(0.03, 0.005), ncol=5, frameon=False, fontsize=6.5, handlelength=1.1)
    # B regimes count
    ax = fig.add_axes([0.60, 0.72, 0.37, 0.18]); rc = collections.Counter(f['regime'] for f in rows(f'{P9}/families_{G}.tsv')); ks = [k for k, _ in rc.most_common()]; ax.barh(range(len(ks)), [rc[k] for k in ks], color='#2a78d6', height=0.62)
    for i, k in enumerate(ks): ax.text(rc[k] + 0.5, i, str(rc[k]), va='center', fontsize=6.5, color=INK)
    ax.set_yticks(range(len(ks))); ax.set_yticklabels(ks, fontsize=6.5); ax.invert_yaxis(); ax.set_xlabel('families (>= 100 copies)', fontsize=7); ax.tick_params(length=2, colors=INK2); fig.text(0.47, 0.925, 'B  Regime of every family', fontsize=8.5, fontweight='bold', color=INK)
    # C rates by place, main families
    ax = fig.add_axes([0.52, 0.42, 0.20, 0.22]); ar = [r for r in rows(f'{P9}/arrays_rates_{G}.tsv') if r['rate_at_100_copies'] != 'NA']; big = [k for k, _ in collections.Counter(r['family'] for r in ar).most_common(6)]; rng = np.random.default_rng(1)
    for i, F in enumerate(big):
        for r in ar:
            if r['family'] == F: ax.scatter(i + rng.uniform(-0.22, 0.22), fl(r['rate_at_100_copies']) * 1000, s=14, color=PLACE[r['place']], edgecolors='white', linewidths=0.4)
    ax.set_xticks(range(len(big))); ax.set_xticklabels(big, rotation=40, ha='right', fontsize=6); ax.set_ylabel('single-copy changes per 1,000\ncopies and position, at 100 copies', fontsize=6.5); ax.tick_params(length=2, colors=INK2); ax.grid(axis='y', color='#e4e2dc', linewidth=0.4); ax.set_axisbelow(True); ax.set_ylim(bottom=0)
    ax.legend(handles=[Line2D([], [], marker='o', ls='', color=c, label=l + ' array') for l, c in PLACE.items()], frameon=False, fontsize=6, loc='upper right'); fig.text(0.47, 0.665, 'C  New changes per array (one dot = one array)', fontsize=8.5, fontweight='bold', color=INK)
    # D rarefaction
    ax = fig.add_axes([0.79, 0.42, 0.18, 0.22]); deps = [50, 100, 200, 400, 800]; full = [r for r in ar if r['rate_at_800_copies'] != 'NA']
    for r in full: ax.plot(deps, [fl(r[f'rate_at_{d}_copies']) * 1000 for d in deps], color='#c9c7c0', linewidth=0.6)
    if full:
        ax.plot(deps, [np.median([fl(r[f'rate_at_{d}_copies']) for r in full]) * 1000 for d in deps], color='#2a78d6', linewidth=2, marker='o', ms=4, label=f'median of {len(full)} arrays'); ax.plot(deps, [np.median([fl(r[f'unique_part_at_{d}']) for r in full]) * 1000 for d in deps], color='#eb6834', linewidth=2, marker='o', ms=4, label='part unique in the whole array')
        ax.plot([], [], color='#c9c7c0', linewidth=0.8, label='single arrays'); ax.legend(frameon=False, fontsize=5.8, loc='upper right')
    ax.set_xscale('log'); ax.set_xticks(deps); ax.set_xticklabels([str(d) for d in deps]); ax.set_xlabel('copies drawn from the array', fontsize=7); ax.set_ylabel('per 1,000 copies and position', fontsize=6.5); ax.tick_params(length=2, colors=INK2); ax.set_ylim(bottom=0)
    fig.text(0.76, 0.665, 'D  The rate depends on the copies drawn', fontsize=8.5, fontweight='bold', color=INK)
    # E spectrum
    ax = fig.add_axes([0.52, 0.09, 0.26, 0.22]); sp = [r for r in rows(f'{P9}/spectrum.tsv') if r['genome'] == G and r['scope'] == 'all']; types = [f'{a}>{b}' for a in 'ACGT' for b in 'ACGT' if a != b]
    cls = [('new: single copy in its array', '#e87ba4', 'new (single copies)'), ('rare shared in an array (2 copies to 5 %)', '#1baf7a', 'rare shared in an array'), ('letter-tree branches (rooted, direction from the other species)', '#2a78d6', 'letter-tree branches')]
    for i, (cl, c, nm) in enumerate(cls):
        r = next((x for x in sp if x['change_class'] == cl), None)
        if not r: continue
        v = np.array([fl(r['rate_' + t]) for t in types]); v = v / np.nansum(v); ax.bar(np.arange(12) + (i - 1) * 0.27, v, width=0.25, color=c, label=f"{nm} (n={fl(r['events']):.0f}; ts/tv {fl(r['ts_tv']):.2f})")
    ax.set_xticks(range(12)); ax.set_xticklabels(types, fontsize=6, rotation=40); ax.set_ylabel('share of the summed per-base rates', fontsize=6.5); ax.legend(frameon=False, fontsize=5.8, loc='upper left', bbox_to_anchor=(0, 1.22)); ax.tick_params(length=2, colors=INK2)
    fig.text(0.47, 0.375, 'E  Spectrum: new changes against inherited ones', fontsize=8.5, fontweight='bold', color=INK)
    # F order
    ax = fig.add_axes([0.87, 0.09, 0.10, 0.22]); oc = collections.Counter(r['answer'] for r in rows(f'{P9}/order_arrays_{G}.tsv')); ks = [k for k, _ in oc.most_common()]; ax.barh(range(len(ks)), [oc[k] for k in ks], color='#2a78d6', height=0.62)
    for i, k in enumerate(ks): ax.text(oc[k] + 0.5, i, str(oc[k]), va='center', fontsize=6.5, color=INK)
    ax.set_yticks(range(len(ks))); ax.set_yticklabels(ks, fontsize=6); ax.invert_yaxis(); ax.set_xlabel('arrays (>= 60 copies)', fontsize=7); ax.tick_params(length=2, colors=INK2); fig.text(0.80, 0.375, 'F  Order of versions', fontsize=8.5, fontweight='bold', color=INK)
    fig.text(0.97, 0.012, PROV, fontsize=5.2, color=INK2, ha='right'); fig.savefig(f'{P9}/P9_summary_{G}.pdf'); fig.savefig(f'{P9}/P9_summary_{G}.png', dpi=450); plt.close(fig); print(G, 'gallery pages', len(fam))
