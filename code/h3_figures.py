"""h3_figures.py (2026-11-21, lane H3_grape_modules). Figures from RESULTS/step1-3 tables (no new analysis).
 fig1_grape_<case>.png (+ fig1_grape_trees.pdf, one page per case): module copies one under another, aligned by element order
   (centre-star alignment of the unit strings, centre = copy with the best summed token-alignment score); each element copy = a grape
   (colour = element, legend), the (motif)n tract after it = the stalk, drawn to scale (bp) from the grape; open grey circle = unit absent
   in this copy. Cases: GT15 (E1 junction array), GT72 (module compound 423.9 kb), the 2 compounds per genome with the lowest P_order among
   those with >= 6 units per module.
 fig2_scales.png  : step 1 mean share of events and of bp per scale, real compounds vs NEG-/POS- controls; matched-unit fraction real vs NEG-.
 fig3_shared.png  : step 2 shared 3- and 4-element words vs NEG- shuffled; slot-pair similarity vs NEG-.
 fig4_substrate.png: step 3 longest shared segment per level (AC only / E-anchored / module coverage), real vs NEG-/POS-.
PNG 450 dpi via satutils.plot."""
import sys, os, collections, statistics as st, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h3_common as C
from satutils import plot
plt = plot.setup()
from matplotlib.patches import Patch, Circle
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
R = C.RES; FIG = f'{C.RES}/figures'; os.makedirs(FIG, exist_ok=True)
PROV = 'H3_grape_modules, code/h3_figures.py, 2026-11-21; inputs compounds_v2 + compounds_v3/test_Mac_SAT01513 + e_survey_2026-11-20'
SP = {'Gar': r'$\it{C.\ gariepinus}$ (Gar)', 'Mac': r'$\it{C.\ macrocephalus}$ (Mac)'}
SCN = {'tract': '(i) tract length (>= 1 motif unit)', 'unit1': '(ii) single E-unit gain/loss or swap', 'unitk': '(ii) 2+ units, < half module', 'module': '(iii) module-sized gain/loss'}
SCC = {'tract': '#4E79A7', 'unit1': '#F28E2B', 'unitk': '#EDC948', 'module': '#E15759'}


def vblack(vp):
    for k in ('cmedians', 'cmins', 'cmaxes', 'cbars'):
        if k in vp: vp[k].set_color('black'); vp[k].set_linewidth(0.7)


def star(rows_):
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
    cols = []  # list of dict row -> unit index or None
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


def grape(case, title, mods, ax, colours):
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
    n = len(mods)
    for r in range(n):
        y = n - 1 - r
        for k, col in enumerate(cols):
            u = col[r]; x = X[k]
            if u is None:
                ax.scatter([x + 6], [y], s=40, facecolors='none', edgecolors='#9A9A9A', linewidths=0.7, zorder=3); continue
            t = tr[r][u] or 0
            ax.plot([x, x + eb[r][u] + t], [y, y], color='#6B6B6B', lw=1.4, solid_capstyle='butt', zorder=1)
            ax.scatter([x + eb[r][u] / 2], [y], s=46, color=colours[labs[r][u]], edgecolors='white', linewidths=0.4, zorder=3)
        m = mods[r]
        ax.text(-X[-1] * 0.01, y, f"module copy {int(m['module']) + 1 if m['module'].isdigit() else m['module']}: {m['chrom']}:{int(m['start0']):,}-{int(m['end']):,} ({int(m['length_bp']):,} bp)" +
                (' (centre)' if r == c else '') + (' (open end)' if m['open_end'] == '1' else ''), ha='right', va='center', fontsize=6)
    ax.set_xlim(-X[-1] * 0.45, X[-1] * 1.01); ax.set_ylim(-0.8, n - 0.3); ax.set_yticks([])
    ax.set_aspect('auto'); ax.spines['left'].set_visible(False)
    ax.set_xlabel('X AXIS = ALIGNED UNIT COLUMNS (each column as wide as its longest element + tract, bp; stalks to scale)', fontsize=7, fontweight='bold')
    ax.set_title(title, fontsize=9, loc='left')


def fig1():
    mods = C.rows(f'{R}/step1_modules.tsv'); comp = C.rows(f'{R}/step1_compounds.tsv')
    by = collections.defaultdict(list)
    for m in mods: by[(m['genome'], m['block'])].append(m)
    cases = [(('Mac', 'GT15'), 'Mac_SAT01513 E1 junction array (v3 junction modules), C_mac_LG22 369.0-373.5 kb'),
             (('Mac', 'GT72'), 'Mac_SAT01513 module compound (v3 joint candidates, anchor cut), C_mac_LG22 423.9-426.7 kb')]
    for G in ['Gar', 'Mac']:
        cand = [r for r in comp if r['genome'] == G and not r['block'].startswith('GT') and r['P_order'] and float(r['units_per_module_median']) >= 6]
        cand.sort(key=lambda r: (float(r['P_order']), -int(r['module_copies'])))
        for r in cand[:2]:
            cases.append(((G, r['block']), f"{G} (motif {r['motif']})n compound {r['block']} {r['chrom']}:{int(r['start0']):,}-{int(r['end']):,}; anchor {r['anchor']}, order P {r['P_order']}"))
    pdf = PdfPages(f'{FIG}/fig1_grape_trees.pdf')
    for key, title in cases:
        ms = sorted(by[key], key=lambda m: int(m['module']))[:12]
        els = sorted({e for m in ms for e in m['element_order'].split()}, key=lambda e: int(e[1:]) if e[1:].isdigit() else 0)
        pal = plot.PALETTE * 3; colours = {e: pal[i] for i, e in enumerate(els)}
        G = key[0]
        fig = plot.new_page(plt, f'Grape tree: {G} {key[1]}' + (' (ground truth)' if key[1].startswith('GT') else ''), f'{SP[G]}; elements (grapes) on the (AC)n / (motif)n stalk; module copies aligned by element order (centre-star)')
        ax = fig.add_axes([0.05, 0.14, 0.92, 0.74]); grape(key, title, ms, ax, colours)
        h = [Line2D([], [], marker='o', ls='', color=colours[e], label=f'element {e} (grape)') for e in els] + [Line2D([], [], color='#6B6B6B', lw=1.4, label='element + (motif)n tract after it (bp, to scale)'),
             Line2D([], [], marker='o', ls='', mfc='none', mec='#9A9A9A', label='unit absent in this module copy')]
        fig.legend(handles=h, loc='lower center', ncol=min(8, len(h)), fontsize=6, frameon=False, bbox_to_anchor=(0.5, 0.03))
        plot.provenance(fig, PROV); fig.savefig(f'{FIG}/fig1_grape_{G}_{key[1].replace(":", "_")}.png', dpi=450); pdf.savefig(fig); plt.close(fig)
    pdf.close()


def fig2():
    comp = C.rows(f'{R}/step1_compounds.tsv'); ctl = C.rows(f'{R}/step1_controls.tsv'); SC = ['tract', 'unit1', 'unitk', 'module']
    groups = []
    for G in ['Gar', 'Mac']:
        groups.append((f'{G} all', [r for r in comp if r['genome'] == G and not r['block'].startswith('GT')]))
        groups.append((f'{G} order P<0.05', [r for r in comp if r['genome'] == G and not r['block'].startswith('GT') and r['P_order'] and float(r['P_order']) < 0.05]))
    groups.append(('GT E1 array', [r for r in comp if r['block'] == 'GT15'])); groups.append(('GT 423.9-kb module', [r for r in comp if r['block'] == 'GT72']))
    for k in ['NEG-shuffled', 'POS-tract', 'POS-unit', 'POS-module']: groups.append((k, [r for r in ctl if r['control'] == k]))
    fig = plot.new_page(plt, 'Step 1: scale of differences between module copies', 'mean share per compound (adjacent module copies; parsimony on the element-order alignment); Gar = C. gariepinus, Mac = C. macrocephalus')
    for pi, (kind, ttl) in enumerate([('event_share', 'EVENTS'), ('bp_share', 'BP')]):
        ax = fig.add_axes([0.13 + pi * 0.29, 0.2, 0.25, 0.65])
        for gi, (g, rs) in enumerate(groups):
            vals = [[float(r[f'{kind}_{s}']) for r in rs if r[f'{kind}_{s}'] != ''] for s in SC]; mns = [st.mean(v) if v else 0 for v in vals]; tot = sum(mns) or 1; left = 0
            for s, v in zip(SC, mns):
                ax.barh(gi, v / tot, left=left, color=SCC[s], edgecolor='white', lw=1); left += v / tot
            ax.text(1.01, gi, f'n {len(rs)}', va='center', fontsize=5.5)
        ax.set_yticks(range(len(groups))); ax.set_yticklabels([g for g, _ in groups] if pi == 0 else [''] * len(groups), fontsize=6.5); ax.invert_yaxis()
        ax.set_xlim(0, 1); plot.axis_labels(ax, f'SHARE OF {ttl} BY SCALE (mean over compounds)', 'COMPOUND SET / CONTROL')
        if pi: ax.set_ylabel('')
    ax = fig.add_axes([0.77, 0.2, 0.2, 0.65])
    for gi, G in enumerate(['Gar', 'Mac']):
        rs = [r for r in comp if r['genome'] == G and not r['block'].startswith('GT')]
        a = [float(r['matched_unit_fraction']) for r in rs]; b = [float(r['NEG_shuffled_matched_unit_fraction_mean10']) for r in rs]
        v = ax.violinplot([a, b], positions=[gi * 2.5, gi * 2.5 + 1], showmedians=True, widths=0.8); vblack(v)
        for body, col in zip(v['bodies'], ['#59A14F', '#BAB0AC']): body.set_facecolor(col); body.set_alpha(0.8)
    ax.set_xticks([0, 1, 2.5, 3.5]); ax.set_xticklabels(['Gar real', 'Gar NEG-\nshuffled', 'Mac real', 'Mac NEG-\nshuffled'], fontsize=6)
    plot.axis_labels(ax, 'COMPOUNDS', 'MATCHED-UNIT FRACTION OF THE ALIGNMENT')
    h = [Patch(color=SCC[s], label=SCN[s]) for s in SC] + [Patch(color='#59A14F', label='real module copies'), Patch(color='#BAB0AC', label='NEG- unit order shuffled within copies')]
    fig.legend(handles=h, loc='lower center', ncol=3, fontsize=6.5, frameon=False, bbox_to_anchor=(0.5, 0.035)); plot.provenance(fig, PROV); fig.savefig(f'{FIG}/fig2_scales.png', dpi=450); plt.close(fig)


def fig3():
    T = C.rows(f'{R}/step2_tests.tsv'); S = C.rows(f'{R}/step2_slot_pairs_summary.tsv')
    fig = plot.new_page(plt, 'Step 2: shared ordered element architectures across loci', 'words = 3 or 4 consecutive distinct element tokens; locus = blocks within 1 Mb; NEG- = token order shuffled within each block (200)')
    ax = fig.add_axes([0.07, 0.2, 0.38, 0.65]); lab = []
    for i, r in enumerate(T):
        m, sd, o = float(r['NEG_shuffled_mean']), float(r['NEG_sd']), int(r['words_at_2plus_loci'])
        ax.errorbar(i, m, yerr=2 * sd, fmt='s', color='#BAB0AC', ms=6, capsize=3); ax.plot(i, o, 'o', color='#E15759', ms=7)
        ax.text(i + 0.12, o, f"obs/NEG {r['obs_over_NEG']}, P {float(r['P']):.3f}", fontsize=5.5, va='center'); lab.append(f"{r['genome']} {r['word_elements']}-element words")
    ax.set_xticks(range(len(T))); ax.set_xticklabels(lab, fontsize=6); ax.set_yscale('log'); ax.set_xlim(-0.5, len(T) - 0.2)
    plot.axis_labels(ax, 'GENOME / WORD LENGTH', 'WORDS FOUND AT >= 2 LOCI (log)')
    ax = fig.add_axes([0.55, 0.2, 0.4, 0.65]); ms = ['same_flank_group', 'identical_fingerprint_element_columns_only', 'jaccard_element_columns_only']; k = 0; tl = []
    for G in ['Gar', 'Mac']:
        for m in ms:
            r = next(x for x in S if x['genome'] == G and x['measure'] == m)
            if r['real'] in ('', 'nan') or r['NEG_random_same_element_other_locus_mean'] == '' or int(r['pairs_with_measure']) < 10: continue
            ax.bar(k - 0.2, float(r['real']), 0.38, color='#4E79A7'); ax.bar(k + 0.2, float(r['NEG_random_same_element_other_locus_mean']), 0.38, color='#BAB0AC',
                                                                               yerr=2 * float(r['NEG_sd'] or 0), capsize=2)
            ax.text(k, float(r['real']) + 0.02, f"n {r['pairs_with_measure']}\nP {float(r['P_one_sided']):.3f}", ha='center', fontsize=5.5)
            tl.append(f"{G} {m.replace('_element_columns_only', ' (element cols)').replace('_', ' ')}"); k += 1
    ax.set_xticks(range(k)); ax.set_xticklabels(tl, rotation=30, ha='right', fontsize=6)
    ax.text(0.01, 0.98, 'E-survey flank groups: Gar has < 10 comparable slot pairs (not shown)', transform=ax.transAxes, fontsize=5.5, va='top')
    plot.axis_labels(ax, 'GENOME / MEASURE (corresponding slots of a shared word)', 'SHARE OR MEAN')
    h = [Line2D([], [], marker='o', ls='', color='#E15759', label='observed'), Line2D([], [], marker='s', ls='', color='#BAB0AC', label='NEG- shuffled order (mean +- 2 SD)'),
         Patch(color='#4E79A7', label='corresponding slot copies at two loci'), Patch(color='#BAB0AC', label='NEG- random copy of the same element at another locus')]
    fig.legend(handles=h, loc='lower center', ncol=4, fontsize=6.5, frameon=False, bbox_to_anchor=(0.5, 0.035)); plot.provenance(fig, PROV); fig.savefig(f'{FIG}/fig3_shared.png', dpi=450); plt.close(fig)


def fig4():
    P = C.rows(f'{R}/step3_pairs.tsv')
    comps = ['real', 'NEG-unit-shuffle', 'NEG-genome', 'POS-dup', 'POS-dup-tract']; cc = {'real': '#4E79A7', 'NEG-unit-shuffle': '#BAB0AC', 'NEG-genome': '#8C6D31', 'POS-dup': '#59A14F', 'POS-dup-tract': '#8CD17D'}
    levels = [('exact_AC', 'longest exact, (AC)n/(motif)n only'), ('w95_AC', '>= 95 %, (motif)n only'), ('exact_E', 'longest exact, E-anchored'), ('w95_E', '>= 95 %, E-anchored'), ('w95_any', '>= 95 %, any (module level)')]
    fig = plot.new_page(plt, 'Step 3: alignment-substrate hierarchy between adjacent module copies', 'longest shared segment per level; violins = genome-wide compounds (Gar + Mac); diamonds = Mac_SAT01513 ground truth (GT15 E1 array, GT72 module compound)')
    ax = fig.add_axes([0.07, 0.22, 0.88, 0.63])
    for li, (m, nm) in enumerate(levels):
        for ci, cmp_ in enumerate(comps):
            v = [max(1, float(r[m])) for r in P if r['comparison'] == cmp_ and not r['block'].startswith('GT')]
            x = li * 6 + ci
            if v:
                vp = ax.violinplot([[math.log10(a) for a in v]], positions=[x], widths=0.85, showmedians=True); vblack(vp)
                for b in vp['bodies']: b.set_facecolor(cc[cmp_]); b.set_alpha(0.85)
            g = [max(1, float(r[m])) for r in P if r['comparison'] == cmp_ and r['block'].startswith('GT')]
            ax.plot([x] * len(g), [math.log10(a) for a in g], 'D', color='black', ms=3, mfc='white', zorder=4)
    ax.set_xticks([li * 6 + 2 for li in range(len(levels))]); ax.set_xticklabels([nm for _, nm in levels], fontsize=7)
    ax.set_yticks([0, 1, 2, 3]); ax.set_yticklabels(['1', '10', '100', '1,000'])
    plot.axis_labels(ax, 'LEVEL (exact or >= 95 % identity window; 5 comparisons each)', 'LONGEST SHARED SEGMENT (bp, log)')
    h = [Patch(color=cc[c], label={'real': 'real adjacent module copies', 'NEG-unit-shuffle': 'NEG- copy B units shuffled (same composition)', 'NEG-genome': 'NEG- same-length (motif)n compound window, other chromosome',
                                    'POS-dup': 'POS- synthetic duplicated module (1 % subst.)', 'POS-dup-tract': 'POS- duplicate + 30 % tracts +-1 unit'}[c]) for c in comps] + \
        [Line2D([], [], marker='D', ls='', mfc='white', color='black', label='ground truth Mac_SAT01513 pairs')]
    fig.legend(handles=h, loc='lower center', ncol=3, fontsize=6.5, frameon=False, bbox_to_anchor=(0.5, 0.035)); plot.provenance(fig, PROV); fig.savefig(f'{FIG}/fig4_substrate.png', dpi=450); plt.close(fig)


if __name__ == '__main__':
    fig1(); fig2(); fig3(); fig4(); print('figures in', FIG)
