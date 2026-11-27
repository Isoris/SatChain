"""e_survey_figures_readable.py (2026-11-21): readable redraw of e_survey_figures.py (author: larger text, shorter bars).
Same tables, same values; only layout, sizes and wording changed. Each crowded figure is split into two files:
 fig1_contexts_vs_NEG_a_readable.png (Mac_SAT01513 elements), _b_readable.png (top library elements per genome)
 fig2_E1_E15_genome_map_a_readable.png (E1), _b_readable.png (15-bp element); one panel per genome
 fig3_flank_controls_a_readable.png (k-mer flank test), _b_readable.png (unmasked flank identity + POS- scan recall)
usage: e_survey_figures_readable.py (no arguments)"""
import sys, gzip, csv
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/e_survey_2026-11-20/'
plt = plot.setup()
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
FS = dict(title=13, label=12, tick=11, text=10, sup=15)
CTX = ['own_compound', 'other_compound_same_motif', 'compound_other_motif', 'simple_seq_same_motif', 'simple_seq_other_motif', 'satellite_or_other_tandem', 'TE', 'gene_exon', 'gene_intron', 'none']
LAB = {'own_compound': 'own compound', 'other_compound_same_motif': 'other compound, same motif', 'compound_other_motif': 'compound, other motif',
       'simple_seq_same_motif': 'simple sequence, same motif', 'simple_seq_other_motif': 'simple sequence, other motif', 'satellite_or_other_tandem': 'satellite / other tandem',
       'TE': 'TE (EDTA)', 'gene_exon': 'gene exon (LiftOn)', 'gene_intron': 'gene intron (LiftOn)', 'none': 'none of these'}
COL = dict(zip(CTX, ['#E15759', '#F28E2B', '#EDC948', '#B07AA1', '#D37295', '#76B7B2', '#59A14F', '#4E79A7', '#A0CBE8', '#BAB0AC']))
GC = {'Gar': '#4E79A7', 'Mac': '#E15759'}
def itl(G): return r'$\it{C.}$ $\it{' + ('gariepinus' if G == 'Gar' else 'macrocephalus') + '}$'
def cx(c): return 'TE' if c.startswith('TE:') else c
def nm(e): return '15-bp element' if e == 'SAT01513_E3/5/6' else e.replace('SAT01513_', '')
def ptitle(ax, t): ax.set_title(t, loc='left', fontsize=FS['title'], fontweight='bold')
def sup(fig, t): fig.suptitle(t, fontsize=FS['sup'], fontweight='bold', x=0.02, ha='left')
PROV = 'e_survey_figures_readable.py 2026-11-21; inputs e_survey_2026-11-20 tables (same as e_survey_figures.py)'


def fig1_page(names, idx, tag, rowname):
    fig = plt.figure(figsize=(10, 9.5)); n = len(names); y = np.arange(n)[::-1]
    for gi, G in enumerate(('Gar', 'Mac')):
        ax = fig.add_axes([0.2 + gi * 0.27, 0.27, 0.19, 0.63])
        for yi, e in zip(y, names):
            r = idx[(e, G)]; tot = int(r['occurrences']); left = 0
            for k in CTX:
                v = int(r['n_' + k]) / tot if tot else 0
                if v: ax.barh(yi, v, left=left, color=COL[k], height=0.7, edgecolor='white', linewidth=0.5); left += v
            ax.text(1.03, yi, f'{tot:,}', va='center', fontsize=FS['text'], fontweight='bold')
        ax.set_ylim(-0.6, n - 0.4); ax.set_xlim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(['0', '0.5', '1'])
        ax.tick_params(labelsize=FS['tick']); ax.set_yticks(y); ax.set_yticklabels([nm(e) for e in names] if gi == 0 else [], fontsize=FS['tick'])
        ax.set_xlabel('share of hits', fontsize=FS['label']); ptitle(ax, f'{"AB"[gi]}  {itl(G)}')
    ax = fig.add_axes([0.76, 0.27, 0.21, 0.63]); above = 0
    for G, mk in (('Gar', 'o'), ('Mac', 's')):
        ob = [int(idx[(e, G)]['occurrences']) + 0.5 for e in names]; ex = [float(idx[(e, G)]['NEG_shuffle_expected_total']) + 0.5 for e in names]
        off = 0.17 if G == 'Gar' else -0.17
        ax.scatter(ob, y + off, marker=mk, s=40, color=GC[G], zorder=3); ax.scatter(ex, y + off, marker=mk, s=40, facecolor='white', edgecolor=GC[G], zorder=3)
        for a, b, yy in zip(ob, ex, y + off): ax.plot([a, b], [yy, yy], color=GC[G], lw=1)
    ax.set_xscale('log'); ax.set_yticks(y); ax.set_yticklabels([]); ax.set_ylim(-0.6, n - 0.4); ax.tick_params(labelsize=FS['tick'])
    ax.set_xlabel('hits + 0.5 (log)', fontsize=FS['label']); ptitle(ax, 'C  hits vs NEG-')
    h = [Patch(color=COL[k], label=LAB[k]) for k in CTX]
    h += [Line2D([], [], marker='o', ls='', color=GC['Gar'], ms=7, label='observed, Gar'), Line2D([], [], marker='o', ls='', mfc='white', color=GC['Gar'], ms=7, label='NEG- shuffled, Gar'),
          Line2D([], [], marker='s', ls='', color=GC['Mac'], ms=7, label='observed, Mac'), Line2D([], [], marker='s', ls='', mfc='white', color=GC['Mac'], ms=7, label='NEG- shuffled, Mac')]
    fig.legend(handles=h, loc='lower left', ncol=3, fontsize=FS['text'], frameon=False, bbox_to_anchor=(0.03, 0.04), columnspacing=1.2)
    fig.text(0.03, 0.025, 'bold number = hits in that genome; NEG- = mean of 3 shuffled elements; Gar = C. gariepinus, Mac = C. macrocephalus', fontsize=FS['text'] - 1, color='#333333')
    nab = sum(1 for e in names if all(int(idx[(e, G)]['occurrences']) > 2 * float(idx[(e, G)]['NEG_shuffle_expected_total']) for G in ('Gar', 'Mac')))
    sup(fig, f'{rowname}: {nab} of {n} exceed 2x NEG- in both genomes')
    plot.provenance(fig, PROV); fig.savefig(OUT + f'fig1_contexts_vs_NEG_{tag}_readable.png', dpi=plot.DPI); plt.close(fig)


def fig1(S):
    sel = [r for r in S if r['source'] == 'Mac_SAT01513']
    names_a = list(dict.fromkeys(r['element'] for r in sel)); names_b = []
    for G in ('Gar', 'Mac'):
        lib = [r for r in S if r['library_genome'] == G and r['source'] != 'Mac_SAT01513' and r['genome'] == G]
        lib.sort(key=lambda r: -int(r['occurrences'])); names_b += [r['element'] for r in lib[:8] if r['element'] not in names_a + names_b]
    idx = {(r['element'], r['genome']): r for r in S}
    fig1_page(names_a, idx, 'a', 'Mac_SAT01513 elements'); fig1_page(names_b, idx, 'b', 'Top library elements')


def fig2(occ):
    for tag, e in (('a', 'SAT01513_E1'), ('b', 'SAT01513_E3/5/6')):
        os_ = [o for o in occ if o['element'] == e]
        fig = plt.figure(figsize=(10, 9.5))
        nch = 0
        for gi, G in enumerate(('Gar', 'Mac')):
            og = [o for o in os_ if o['genome'] == G]; chs = sorted({o['chrom'] for o in og}); nch += len(chs)
            yl = {c: i for i, c in enumerate(chs[::-1])}
            ax = fig.add_axes([0.1 + gi * 0.47, 0.2, 0.4, 0.69])
            for o in og:
                k = cx(o['primary_context']); filled = o['flank_partners'] not in ('0', '')
                ax.scatter(int(o['start0']) / 1e6, yl[o['chrom']] + (0.17 if o['strand'] == '+' else -0.17), s=34, marker='o',
                           facecolor=COL[k] if filled else 'white', edgecolor=COL[k], linewidth=1.1, zorder=3)
            ax.set_yticks(range(len(chs))); ax.set_yticklabels([c.split('_')[-1] for c in chs[::-1]], fontsize=FS['tick'] if len(chs) <= 22 else 9)
            ax.set_ylim(-0.7, len(chs) - 0.3); ax.grid(axis='y', color='#EEEEEE', lw=0.6); ax.tick_params(axis='x', labelsize=FS['tick'])
            ax.set_xlabel('position (Mb)', fontsize=FS['label']); ptitle(ax, f'{"AB"[gi]}  {itl(G)}, {len(og)} hits')
            own = [o for o in og if o['own_compound'] == 'True']
            if own:
                o0 = own[0]; ax.annotate(f'{len(own)} copies in\nMac_SAT01513', (int(o0['start0']) / 1e6, yl[o0['chrom']]), xytext=(40, 22), textcoords='offset points', bbox=dict(facecolor='white', edgecolor='#E15759', lw=0.6, pad=2),
                                         fontsize=FS['text'], fontweight='bold', color='#E15759', arrowprops=dict(arrowstyle='-', color='#E15759', lw=0.8))
        used = sorted({cx(o['primary_context']) for o in os_}, key=CTX.index)
        h = [Patch(color=COL[k], label=LAB[k]) for k in used] + [Line2D([], [], marker='o', ls='', color='#555555', ms=7, label='flank partner found'),
                                                                Line2D([], [], marker='o', ls='', mfc='white', color='#555555', ms=7, label='no flank partner')]
        fig.legend(handles=h, loc='lower left', ncol=4, fontsize=FS['text'], frameon=False, bbox_to_anchor=(0.03, 0.045))
        fig.text(0.03, 0.025, 'upper dot = + strand, lower dot = - strand; flank partner = >= 8 shared 12-mers outside simple sequence and element copies', fontsize=FS['text'] - 1, color='#333333')
        sup(fig, f'{nm(e)}: {len(os_)} hits on {nch} chromosomes')
        plot.provenance(fig, PROV); fig.savefig(OUT + f'fig2_E1_E15_genome_map_{tag}_readable.png', dpi=plot.DPI); plt.close(fig)


def fig3(occ, out):
    neg = io.rows(OUT + 'tmp/neg_random_positions.tsv'); pos = [r for G in ('Gar', 'Mac') for r in io.rows(OUT + f'tmp/pos_segdup_{G}.tsv')]
    rec = io.rows(OUT + 'controls_scan_POS_recall.tsv')
    # ---- a: k-mer flank test ----
    fig = plt.figure(figsize=(10, 9.5)); ax = fig.add_axes([0.12, 0.25, 0.85, 0.6])
    e1 = [int(o['max_shared_12mers_strict']) for o in occ if o['element'] == 'SAT01513_E1' and o['own_compound'] == 'True' and o['flank_analysed'] == 'True']
    sets = [('NEG- random\npositions', [int(r['max_shared_12mers']) for r in neg], '#BAB0AC'),
            ('real hits outside\ntandem regions', out, '#4E79A7'),
            ('POS- E1 copies in\nMac_SAT01513', e1, '#E15759'),
            ('POS- segmental\nduplications', [int(r['shared_12mers']) for r in pos], '#59A14F')]
    sh = []
    for i, (lab, v, c) in enumerate(sets):
        v = np.array(v) if len(v) else np.zeros(1)
        parts = ax.violinplot([np.log10(v + 1)], positions=[i], widths=0.8, showextrema=False)
        for b in parts['bodies']: b.set_facecolor(c); b.set_alpha(0.75)
        ax.scatter(np.full(len(v), i) + np.random.uniform(-0.25, 0.25, len(v)), np.log10(v + 1), s=2, color='#333333', alpha=0.35, rasterized=True)
        sh.append(np.mean(v >= 8) * 100)
        ax.text(i, 2.68, f'n = {len(v):,}\n{sh[-1]:.1f} % >= 8', ha='center', fontsize=FS['tick'], fontweight='bold')
    ax.axhline(np.log10(9), ls='--', color='black', lw=1)
    ax.text(3.45, np.log10(9) + 0.03, 'threshold 8', fontsize=FS['text'], ha='right', va='bottom')
    ax.set_xticks(range(len(sets))); ax.set_xticklabels([s[0] for s in sets], fontsize=FS['tick'])
    ax.set_yticks(np.log10(np.array([0, 1, 3, 8, 30, 100, 300]) + 1)); ax.set_yticklabels(['0', '1', '3', '8', '30', '100', '300'], fontsize=FS['tick']); ax.set_ylim(-0.05, 3.0)
    ax.set_ylabel('max shared 12-mers (log)', fontsize=FS['label']); ptitle(ax, 'A  k-mer flank test')
    fig.text(0.03, 0.09, 'value per position = most 12-mers shared with any other position (same side)\nsimple sequence and element copies masked; dashed line = edge threshold (8)\n'
             'segmental duplications = BISER pairs, 90-99.9 % identity; NEG- = random positions, matched masked fraction', fontsize=FS['text'], va='bottom')
    sup(fig, f'Flank test: {sh[3]:.0f} % of POS- duplications, {sh[0]:.1f} % of NEG- pass')
    plot.provenance(fig, PROV); fig.savefig(OUT + 'fig3_flank_controls_a_readable.png', dpi=plot.DPI); plt.close(fig)
    # ---- b: unmasked flank identity + POS- scan recall ----
    fig = plt.figure(figsize=(10, 9.5))
    own = io.rows(OUT + 'controls_flank_identity_own_copies.tsv')
    els_ = [r['element'] for r in own if r['control'] == 'POS-own_copies']
    pv = {r['element']: float(r['share_best_score_ge_0.90']) for r in own if r['control'] == 'POS-own_copies'}
    nv = {r['element']: float(r['share_best_score_ge_0.90']) for r in own if r['control'].startswith('NEG')}
    axb = fig.add_axes([0.16, 0.2, 0.25, 0.7]); yb = np.arange(len(els_))[::-1]
    axb.barh(yb + 0.18, [pv[e] for e in els_], height=0.36, color='#E15759')
    axb.barh(yb - 0.18, [nv[e] for e in els_], height=0.36, color='#BAB0AC')
    axb.set_yticks(yb); axb.set_yticklabels([nm(e) for e in els_], fontsize=FS['tick']); axb.set_xlim(0, 1); axb.set_xticks([0, 0.5, 1]); axb.tick_params(labelsize=FS['tick'])
    axb.set_ylim(-0.6, len(els_) - 0.4); axb.set_xlabel('share with partner >= 0.90', fontsize=FS['label']); ptitle(axb, 'A  Unmasked flanks')
    ax2 = fig.add_axes([0.66, 0.2, 0.31, 0.7])
    rec = [r for r in rec if int(r['called_copies']) > 0]; rec.sort(key=lambda r: float(r['share'])); nrec = len(rec)
    rec = rec[:20] + ([] if len(rec) <= 30 else rec[-10:]) if len(rec) > 30 else rec
    yy = np.arange(len(rec))
    ax2.barh(yy, [float(r['share']) for r in rec], color=['#E15759' if r['element'].startswith('SAT') else '#4E79A7' for r in rec], height=0.7)
    ax2.set_yticks(yy); ax2.set_yticklabels([f"{nm(r['element'])} ({r['called_copies']})" for r in rec], fontsize=9.5); ax2.set_xlim(0, 1); ax2.set_xticks([0, 0.5, 1])
    ax2.set_ylim(-0.6, len(rec) - 0.4); ax2.tick_params(axis='x', labelsize=FS['tick']); ax2.set_xlabel('share of called copies found', fontsize=FS['label']); ptitle(ax2, 'B  POS- scan recall')
    h = [Patch(color='#E15759', label='POS- element copies in Mac_SAT01513'), Patch(color='#BAB0AC', label='NEG- random positions, other (AC)n compounds'),
         Patch(color='#E15759', label='B: Mac_SAT01513 element'), Patch(color='#4E79A7', label='B: library element')]
    fig.legend(handles=h, loc='lower left', ncol=2, fontsize=FS['text'], frameon=False, bbox_to_anchor=(0.03, 0.045))
    fig.text(0.03, 0.025, 'A: best partner identity of 200-bp flanks, nothing masked. B: called copies in brackets; ' + ('20 lowest + 10 highest recall shown' if nrec > 30 else 'all elements shown'), fontsize=FS['text'] - 1, color='#333333')
    beat = sum(1 for e in els_ if pv[e] > nv[e])
    sup(fig, f'{beat} of {len(els_)} elements share unmasked flanks above NEG-')
    plot.provenance(fig, PROV); fig.savefig(OUT + 'fig3_flank_controls_b_readable.png', dpi=plot.DPI); plt.close(fig)


if __name__ == '__main__':
    S = io.rows(OUT + 'element_summary.tsv'); occ = []; out = []
    with gzip.open(OUT + 'occurrences.tsv.gz', 'rt') as fh:
        for o in csv.DictReader(fh, delimiter='\t'):
            if o['element'] in ('SAT01513_E1', 'SAT01513_E3/5/6'): occ.append(o)
            if o['in_tandem_region'] == 'False' and o['flank_analysed'] == 'True': out.append(int(o['max_shared_12mers_strict']))
    np.random.seed(3); fig1(S); fig2(occ); fig3(occ, out); print('figures done')
