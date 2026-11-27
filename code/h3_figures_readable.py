"""h3_figures_readable.py (2026-11-21, lane H3_grape_modules): readable redraw of h3_figures.py (author: larger text, shorter bars).
Same RESULTS/step1-3 tables, same cases, same centre-star alignment of the module copies; only layout, sizes and wording changed.
Outputs RESULTS/figures/: fig1_grape_<G>_<case>_readable.png (one per case), fig2_scales_readable.png, fig3_shared_readable.png,
fig4_substrate_readable.png. usage: h3_figures_readable.py (no arguments)"""
import sys, os, collections, statistics as st, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h3_common as C
from satutils import plot
plt = plot.setup()
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
R = C.RES; FIG = f'{C.RES}/figures'
FS = dict(title=12, label=11, tick=10, text=10, sup=14)   # rerun 2026-11-21: author's smaller readable style
PROV = 'H3_grape_modules, code/h3_figures_readable.py, 2026-11-21; tables RESULTS/step1-3 (as h3_figures.py)'
def itl(G): return r'$\it{C.}$ $\it{' + ('gariepinus' if G == 'Gar' else 'macrocephalus') + '}$'
def ptitle(ax, t): ax.set_title(t, loc='left', fontsize=FS['title'], fontweight='bold')
def sup(fig, t, y=0.98): fig.suptitle(t, fontsize=FS['sup'], fontweight='bold', x=0.02, ha='left', y=y)
SCN = {'tract': '(i) tract length (>= 1 motif unit)', 'unit1': '(ii) one E-unit gain/loss or swap', 'unitk': '(ii) 2+ units, < half module', 'module': '(iii) module-sized gain/loss'}
SCC = {'tract': '#4E79A7', 'unit1': '#F28E2B', 'unitk': '#EDC948', 'module': '#E15759'}


def vblack(vp):
    for k in ('cmedians', 'cmins', 'cmaxes', 'cbars'):
        if k in vp: vp[k].set_color('black'); vp[k].set_linewidth(0.8)


def star(rows_):  # unchanged from h3_figures.py
    n = len(rows_); sc = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n): sc[i][j] = sc[j][i] = C.nw_score(rows_[i], rows_[j])
    c = max(range(n), key=lambda i: sum(sc[i]))
    paths = {r: C.nw_trace(rows_[c], rows_[r])[1] for r in range(n) if r != c}
    m = len(rows_[c]); width = [0] * (m + 1); ins = {}
    for r, p in paths.items():
        cur = collections.defaultdict(list); k = 0
        for a, b in p:
            if a is None: cur[k].append(b)
            else: k = a + 1
        ins[r] = cur
        for k, v in cur.items(): width[k] = max(width[k], len(v))
    cols = []
    for k in range(m + 1):
        for w in range(width[k]):
            col = {c: None}
            for r in paths: v = ins[r].get(k, []); col[r] = v[w] if w < len(v) else None
            cols.append(col)
        if k < m:
            col = {c: k}
            for r, p in paths.items(): col[r] = next((b for a, b in p if a == k), None)
            cols.append(col)
    return c, cols


def grape(mods, ax, colours):
    labs = [m['element_order'].split() for m in mods]
    tr = [[None if x == '' else int(x) for x in m['tract_bp_after_each_unit'].split(' ')] for m in mods]
    eb = [[int(x) for x in m['element_bp'].split()] for m in mods]
    c, cols = star(labs)
    W = []
    for col in cols:
        w = 0
        for r, u in col.items():
            if u is not None: w = max(w, eb[r][u] + (tr[r][u] or 0))
        W.append(max(w, 12))
    X = [0]
    for w in W: X.append(X[-1] + w)
    n = len(mods); yl = []
    for r in range(n):
        y = n - 1 - r
        for k, col in enumerate(cols):
            u = col[r]; x = X[k]
            if u is None:
                ax.scatter([x + 6], [y], s=70, facecolors='none', edgecolors='#9A9A9A', linewidths=1, zorder=3); continue
            t = tr[r][u] or 0
            ax.plot([x, x + eb[r][u] + t], [y, y], color='#6B6B6B', lw=2.2, solid_capstyle='butt', zorder=1)
            ax.scatter([x + eb[r][u] / 2], [y], s=95, color=colours[labs[r][u]], edgecolors='white', linewidths=0.5, zorder=3)
        m = mods[r]; k = int(m['module']) + 1 if m['module'].isdigit() else m['module']
        yl.append((y, f"copy {k}, {int(m['length_bp']):,} bp" + (' (centre)' if r == c else '') + (' (open end)' if m['open_end'] == '1' else '')))
    ax.set_xlim(-X[-1] * 0.01, X[-1] * 1.01); ax.set_ylim(-0.7, n - 0.3)
    ax.set_yticks([a for a, b in yl]); ax.set_yticklabels([b for a, b in yl], fontsize=FS['tick'])
    ax.tick_params(axis='x', labelsize=FS['tick']); ax.set_xlabel('aligned position (bp)', fontsize=FS['label'])
    return mods[c]


def fig1():
    mods = C.rows(f'{R}/step1_modules.tsv'); comp = C.rows(f'{R}/step1_compounds.tsv')
    by = collections.defaultdict(list)
    for m in mods: by[(m['genome'], m['block'])].append(m)
    cases = [(('Mac', 'GT15'), 'Mac_SAT01513 E1 array', 'E1 junction array, v4 junction modules, C_mac_LG22 369.0-373.5 kb'),
             (('Mac', 'GT72'), 'Mac_SAT01513 423.9-kb compound', 'module compound, v4 joint candidates, anchor cut, C_mac_LG22 423.9-426.7 kb')]
    for G in ['Gar', 'Mac']:
        cand = [r for r in comp if r['genome'] == G and not r['block'].startswith('GT') and r['P_order'] and float(r['units_per_module_median']) >= 6]
        cand.sort(key=lambda r: (float(r['P_order']), -int(r['module_copies'])))
        for r in cand[:2]:
            cases.append(((G, r['block']), f"{G} {r['block']}, order P {r['P_order']}",
                          f"(motif {r['motif']})n compound {r['block']}, {r['chrom']}:{int(r['start0']):,}-{int(r['end']):,}; anchor {r['anchor']}"))
    for key, short in ((('Gar', 'AG:242'), 'Gar AG:242 (= v2 AG:258)'), (('Mac', 'AC:10564'), 'Mac AC:10564 (= v2 AC 11090)'), (('Mac', 'AC:10565'), 'Mac AC:10565 (= v2 AC 11091)')):   # rerun: priority loci
        if key in by and key not in [c[0] for c in cases]: cases.append((key, short, f'priority locus {key[1]} (compounds_v4 block id)'))
    for key, short, where in cases:
        ms = sorted(by[key], key=lambda m: int(m['module']))[:12]
        els = sorted({e for m in ms for e in m['element_order'].split()}, key=lambda e: int(e[1:]) if e[1:].isdigit() else 0)
        pal = plot.PALETTE * 3; colours = {e: pal[i] for i, e in enumerate(els)}
        G = key[0]; n = len(ms); nleg = len(els) + 3; legrows = math.ceil(nleg / 5)
        H = min(9.5, 3.6 + 0.55 * n + 0.25 * legrows); fig = plt.figure(figsize=(10, H))
        bot = (0.95 + 0.25 * legrows + 0.55) / H; top = 1 - 1.05 / H
        ax = fig.add_axes([0.27, bot, 0.71, top - bot]); grape(ms, ax, colours)
        ptitle(ax, f'A  {itl(G)}, {n} module copies')
        h = [Line2D([], [], marker='o', ls='', color=colours[e], ms=9, label=e) for e in els] + [Line2D([], [], color='#6B6B6B', lw=2.2, label='(motif)n stalk'),
             Line2D([], [], marker='o', ls='', mfc='none', mec='#9A9A9A', ms=9, label='unit absent')]
        fig.legend(handles=h, loc='lower left', ncol=5, fontsize=FS['text'], frameon=False, bbox_to_anchor=(0.03, 0.62 / H), title='grape = element copy', title_fontsize=FS['text'],
                   alignment='left')
        fig.text(0.03, 0.2 / H, f'{where}\nstalk = element + (motif)n tract after it, to scale; copies aligned by element order (centre-star)', fontsize=FS['text'], color='#333333')
        sup(fig, f'Grape tree: {short}' + (' (ground truth)' if key[1].startswith('GT') else ''), y=1 - 0.3 / H)
        plot.provenance(fig, PROV); fig.savefig(f'{FIG}/fig1_grape_{G}_{key[1].replace(":", "_")}_readable.png', dpi=plot.DPI); plt.close(fig)


def fig2():
    comp = C.rows(f'{R}/step1_compounds.tsv'); ctl = C.rows(f'{R}/step1_controls.tsv'); SC = ['tract', 'unit1', 'unitk', 'module']
    groups = []
    for G in ['Gar', 'Mac']:
        groups.append((f'{G} all', [r for r in comp if r['genome'] == G and not r['block'].startswith('GT')]))
        groups.append((f'{G} order P < 0.05', [r for r in comp if r['genome'] == G and not r['block'].startswith('GT') and r['P_order'] and float(r['P_order']) < 0.05]))
    groups.append(('ground truth E1 array', [r for r in comp if r['block'] == 'GT15'])); groups.append(('ground truth 423.9 kb', [r for r in comp if r['block'] == 'GT72']))
    for k in ['NEG-shuffled', 'POS-tract', 'POS-unit', 'POS-module']: groups.append((k.replace('NEG-', 'NEG- ').replace('POS-', 'POS- '), [r for r in ctl if r['control'] == k]))
    fig = plt.figure(figsize=(10, 9.5))
    for pi, (kind, ttl) in enumerate([('event_share', 'events'), ('bp_share', 'bp')]):
        ax = fig.add_axes([0.25 + pi * 0.33, 0.44, 0.27, 0.47])
        for gi, (g, rs) in enumerate(groups):
            vals = [[float(r[f'{kind}_{s}']) for r in rs if r[f'{kind}_{s}'] != ''] for s in SC]; mns = [st.mean(v) if v else 0 for v in vals]; tot = sum(mns) or 1; left = 0
            for s, v in zip(SC, mns):
                ax.barh(gi, v / tot, left=left, color=SCC[s], edgecolor='white', lw=1, height=0.72); left += v / tot
            if pi: ax.text(1.03, gi, f'{len(rs)}', va='center', fontsize=FS['text'], fontweight='bold')
        ax.set_yticks(range(len(groups))); ax.set_yticklabels([g for g, _ in groups] if pi == 0 else [], fontsize=FS['tick']); ax.invert_yaxis()
        ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(['0', '0.5', '1']); ax.tick_params(axis='x', labelsize=FS['tick'])
        ax.set_xlabel(f'share of {ttl}', fontsize=FS['label']); ptitle(ax, f'{"AB"[pi]}  {ttl.capitalize() if ttl != "bp" else "bp"} by scale')
    fig.text(0.92, 0.915, 'n', fontsize=FS['text'], fontweight='bold')
    ax = fig.add_axes([0.1, 0.08, 0.4, 0.25])
    for gi, G in enumerate(['Gar', 'Mac']):
        rs = [r for r in comp if r['genome'] == G and not r['block'].startswith('GT')]
        a = [float(r['matched_unit_fraction']) for r in rs]; b = [float(r['NEG_shuffled_matched_unit_fraction_mean10']) for r in rs]
        v = ax.violinplot([a, b], positions=[gi * 2.5, gi * 2.5 + 1], showmedians=True, widths=0.8); vblack(v)
        for body, col in zip(v['bodies'], ['#59A14F', '#BAB0AC']): body.set_facecolor(col); body.set_alpha(0.8)
    ax.set_xticks([0, 1, 2.5, 3.5]); ax.set_xticklabels(['Gar\nreal', 'Gar\nNEG-', 'Mac\nreal', 'Mac\nNEG-'], fontsize=FS['tick']); ax.tick_params(axis='y', labelsize=FS['tick'])
    ax.set_ylabel('matched-unit fraction', fontsize=FS['label']); ptitle(ax, 'C  Matched units')
    lx = fig.add_axes([0.56, 0.05, 0.42, 0.29]); lx.axis('off')
    lx.legend(handles=[Patch(color=SCC[s], label=SCN[s]) for s in SC] + [Patch(color='#59A14F', label='real module copies'), Patch(color='#BAB0AC', label='NEG- unit order shuffled')],
              fontsize=FS['text'], frameon=False, loc='upper left')
    lx.text(0.0, 0.08, 'A, B: mean share per compound, adjacent module copies\n(parsimony on the element-order alignment)\nGar = C. gariepinus, Mac = C. macrocephalus', fontsize=FS['text'] - 1, va='top', transform=lx.transAxes)
    gar = [r for r in comp if r['genome'] in ('Gar', 'Mac') and not r['block'].startswith('GT')]
    tshare = st.mean(float(r['event_share_tract']) for r in gar if r['event_share_tract'] != '')
    sup(fig, f'Tract-length changes: mean {100 * tshare:.0f} % of events per compound')
    plot.provenance(fig, PROV); fig.savefig(f'{FIG}/fig2_scales_readable.png', dpi=plot.DPI); plt.close(fig)


def fig3():
    T = C.rows(f'{R}/step2_tests.tsv'); S = C.rows(f'{R}/step2_slot_pairs_summary.tsv')
    fig = plt.figure(figsize=(10, 9.5))
    ax = fig.add_axes([0.1, 0.6, 0.62, 0.31]); lab = []
    for i, r in enumerate(T):
        m, sd, o = float(r['NEG_shuffled_mean']), float(r['NEG_sd']), int(r['words_at_2plus_loci'])
        ax.errorbar(i, m, yerr=2 * sd, fmt='s', color='#BAB0AC', ms=9, capsize=4, lw=1.5); ax.plot(i, o, 'o', color='#E15759', ms=10)
        ax.text(i + 0.14, o, f"{o}\nP {float(r['P']):.2f}", fontsize=FS['text'], fontweight='bold', va='center'); lab.append(f"{r['genome']}\n{r['word_elements']}-element")
    ax.set_xticks(range(len(T))); ax.set_xticklabels(lab, fontsize=FS['tick']); ax.set_yscale('log'); ax.set_xlim(-0.4, len(T) - 0.3); ax.tick_params(axis='y', labelsize=FS['tick'])
    ax.set_ylabel('words at >= 2 loci', fontsize=FS['label']); ptitle(ax, 'A  Shared element words')
    ax = fig.add_axes([0.1, 0.12, 0.62, 0.33]); ms = ['same_flank_group', 'identical_fingerprint_element_columns_only', 'jaccard_element_columns_only']; k = 0; tl = []
    TLN = {'same_flank_group': 'same flank\ngroup', 'identical_fingerprint_element_columns_only': 'identical\nfingerprint', 'jaccard_element_columns_only': 'fingerprint\nJaccard'}
    for G in ['Gar', 'Mac']:
        for m in ms:
            r = next(x for x in S if x['genome'] == G and x['measure'] == m)
            if r['real'] in ('', 'nan') or r['NEG_random_same_element_other_locus_mean'] == '' or int(r['pairs_with_measure']) < 10: continue
            neg, sd = float(r['NEG_random_same_element_other_locus_mean']), float(r['NEG_sd'] or 0)
            ax.bar(k - 0.2, float(r['real']), 0.38, color='#4E79A7'); ax.bar(k + 0.2, neg, 0.38, color='#BAB0AC', yerr=2 * sd, capsize=3)
            ax.text(k, max(float(r['real']), neg + 2 * sd) + 0.015, f"P {float(r['P_one_sided']):.3f}", ha='center', fontsize=FS['text'], fontweight='bold')
            tl.append(f"{G} {TLN[m]}"); k += 1
    ax.set_xticks(range(k)); ax.set_xticklabels(tl, fontsize=FS['tick']); ax.tick_params(axis='y', labelsize=FS['tick']); ax.set_ylim(0, 0.52)
    ax.set_ylabel('share or mean', fontsize=FS['label']); ptitle(ax, 'B  Corresponding slots')
    lx = fig.add_axes([0.75, 0.12, 0.24, 0.79]); lx.axis('off')
    leg1 = lx.legend(handles=[Line2D([], [], marker='o', ls='', color='#E15759', ms=9, label='observed'), Line2D([], [], marker='s', ls='', color='#BAB0AC', ms=9, label='NEG- shuffled order\n(mean +- 2 SD)')],
              fontsize=FS['text'], frameon=False, loc='upper left', title='A', title_fontsize=FS['text'], alignment='left')
    lx.add_artist(leg1)
    lx.text(0.0, 0.8, 'word = 3 or 4 consecutive\ndistinct element tokens\nlocus = blocks within 1 Mb\nNEG- = token order shuffled\nwithin each block (200)', fontsize=FS['text'], va='top')
    lx.legend(handles=[Patch(color='#4E79A7', label='slot copies at\ntwo loci'), Patch(color='#BAB0AC', label='NEG- random copy,\nsame element,\nother locus')],
                   fontsize=FS['text'], frameon=False, loc='upper left', bbox_to_anchor=(0, 0.45), title='B', title_fontsize=FS['text'], alignment='left')
    lx.text(0.0, 0.18, 'Gar same flank group:\n< 10 comparable slot\npairs (not shown)', fontsize=FS['text'], va='top')
    nsig = sum(1 for r in T if float(r['P']) < 0.05)
    sup(fig, f'Shared words at NEG- level ({nsig} of {len(T)} tests P < 0.05)')
    plot.provenance(fig, PROV); fig.savefig(f'{FIG}/fig3_shared_readable.png', dpi=plot.DPI); plt.close(fig)


def fig4():
    P = C.rows(f'{R}/step3_pairs.tsv')
    comps = ['real', 'NEG-unit-shuffle', 'NEG-genome', 'POS-dup', 'POS-dup-tract']; cc = {'real': '#4E79A7', 'NEG-unit-shuffle': '#BAB0AC', 'NEG-genome': '#8C6D31', 'POS-dup': '#59A14F', 'POS-dup-tract': '#8CD17D'}
    levels = [('exact_AC', 'exact,\n(motif)n only'), ('w95_AC', '>= 95 %,\n(motif)n only'), ('exact_E', 'exact,\nE-anchored'), ('w95_E', '>= 95 %,\nE-anchored'), ('w95_any', '>= 95 %,\nany (module)')]
    fig = plt.figure(figsize=(10, 9.5)); ax = fig.add_axes([0.1, 0.27, 0.88, 0.64]); win = 0
    for li, (m, nm) in enumerate(levels):
        med = {}
        for ci, cmp_ in enumerate(comps):
            v = [max(1, float(r[m])) for r in P if r['comparison'] == cmp_ and not r['block'].startswith('GT')]
            x = li * 6 + ci
            if v:
                vp = ax.violinplot([[math.log10(a) for a in v]], positions=[x], widths=0.85, showmedians=True); vblack(vp)
                for b in vp['bodies']: b.set_facecolor(cc[cmp_]); b.set_alpha(0.85)
                med[cmp_] = st.median(v)
            g = [max(1, float(r[m])) for r in P if r['comparison'] == cmp_ and r['block'].startswith('GT')]
            ax.plot([x] * len(g), [math.log10(a) for a in g], 'D', color='black', ms=5, mfc='white', zorder=4)
        win += all(med.get('real', 0) > med.get(n_, 1e9) for n_ in ('NEG-unit-shuffle', 'NEG-genome'))
    ax.set_xticks([li * 6 + 2 for li in range(len(levels))]); ax.set_xticklabels([nm for _, nm in levels], fontsize=FS['tick'])
    ax.set_yticks([0, 1, 2, 3]); ax.set_yticklabels(['1', '10', '100', '1,000'], fontsize=FS['tick'])
    ax.set_ylabel('longest shared segment (bp, log)', fontsize=FS['label']); ptitle(ax, 'A  Longest shared segment per level')
    LN = {'real': 'real adjacent module copies', 'NEG-unit-shuffle': 'NEG- copy B units shuffled', 'NEG-genome': 'NEG- same-length window, other chromosome',
          'POS-dup': 'POS- duplicated module (1 % subst.)', 'POS-dup-tract': 'POS- duplicate + 30 % tracts +-1 unit'}
    h = [Patch(color=cc[c], label=LN[c]) for c in comps] + [Line2D([], [], marker='D', ls='', mfc='white', color='black', ms=7, label='ground truth Mac_SAT01513 pairs')]
    fig.legend(handles=h, loc='lower left', ncol=2, fontsize=FS['text'], frameon=False, bbox_to_anchor=(0.03, 0.08))
    fig.text(0.03, 0.04, 'violins = genome-wide compounds (Gar + Mac); horizontal line = median; exact or >= 95 % identity window; 5 comparisons per level', fontsize=FS['text'] - 1, color='#333333')
    sup(fig, f'Real median above both NEG- at {win} of {len(levels)} levels')
    plot.provenance(fig, PROV); fig.savefig(f'{FIG}/fig4_substrate_readable.png', dpi=plot.DPI); plt.close(fig)


if __name__ == '__main__':
    fig1(); fig2(); fig3(); fig4(); print('figures in', FIG)
