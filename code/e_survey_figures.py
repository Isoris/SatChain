"""e_survey_figures.py  (2026-11-20, E-element survey)
Three PNG figures (plot.DPI) for the genome-wide E-element survey:
 fig1_contexts_vs_NEG.png  - per element and genome: share of occurrences by context + observed vs NEG- shuffled count
 fig2_E1_E15_genome_map.png - every occurrence of E1 and the merged 15-bp element in both genomes, coloured by context,
                              filled marker = shares flank homology with another occurrence
 fig3_flank_controls.png   - flank-homology metric: NEG- random matched positions, POS- segmental duplications,
                              POS- E1 inside its array, real occurrences outside tandem regions; POS- scan recall"""
import sys, gzip, csv
from collections import Counter, defaultdict
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/e_survey_2026-11-20/'
plt = plot.setup()
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
CTX = ['own_compound', 'other_compound_same_motif', 'compound_other_motif', 'simple_seq_same_motif', 'simple_seq_other_motif', 'satellite_or_other_tandem', 'TE', 'gene_exon', 'gene_intron', 'none']
LAB = {'own_compound': 'own compound', 'other_compound_same_motif': 'other compound, same motif', 'compound_other_motif': 'compound of another motif',
       'simple_seq_same_motif': 'same-motif simple sequence (no compound)', 'simple_seq_other_motif': 'other simple-sequence motif', 'satellite_or_other_tandem': 'satellite / other tandem',
       'TE': 'transposable element (EDTA)', 'gene_exon': 'gene exon (LiftOn)', 'gene_intron': 'gene intron (LiftOn)', 'none': 'none of these'}
COL = dict(zip(CTX, ['#E15759', '#F28E2B', '#EDC948', '#B07AA1', '#D37295', '#76B7B2', '#59A14F', '#4E79A7', '#A0CBE8', '#BAB0AC']))
GN = {'Gar': 'C. gariepinus (Gar)', 'Mac': 'C. macrocephalus (Mac)'}
def itl(G): return f'$\\it{{C.\\ {"gariepinus" if G == "Gar" else "macrocephalus"}}}$ ({G})'
def cx(c): return 'TE' if c.startswith('TE:') else c
PRETTY = {'SAT01513_E3/5/6': 'SAT01513 15-bp element (E3/E5/E6)'}
def nm(e): return PRETTY.get(e, e.replace('SAT01513_', 'SAT01513 '))
def fig1(S, prov):
    sel = [r for r in S if r['source'] == 'Mac_SAT01513']
    names = list(dict.fromkeys(r['element'] for r in sel))
    for G in ('Gar', 'Mac'):
        lib = [r for r in S if r['library_genome'] == G and r['source'] != 'Mac_SAT01513' and r['genome'] == G]
        lib.sort(key=lambda r: -int(r['occurrences'])); names += [r['element'] for r in lib[:8] if r['element'] not in names]
    idx = {(r['element'], r['genome']): r for r in S}
    fig = plot.new_page(plt, 'Where each element occurs in both genomes, and how often a shuffled element matches by chance',
                        'Left: share of occurrences by context (n at right). Right: found vs NEG- (mean of 3 shuffles). Rows: Mac_SAT01513 elements, then top-8 library elements per genome.', size=(11.69, 9.5))
    n = len(names); y = np.arange(n)[::-1]
    for gi, G in enumerate(('Gar', 'Mac')):
        ax = fig.add_axes([0.2 + gi * 0.27, 0.15, 0.22, 0.74])
        for yi, e in zip(y, names):
            r = idx[(e, G)]; tot = int(r['occurrences']); left = 0
            for k in CTX:
                v = int(r['n_' + k]) / tot if tot else 0
                if v: ax.barh(yi, v, left=left, color=COL[k], height=0.75, edgecolor='white', linewidth=0.4); left += v
            ax.text(1.01, yi, f'n={tot}', va='center', fontsize=5.5)
        ax.set_ylim(-0.6, n - 0.4); ax.set_xlim(0, 1); ax.set_title(itl(G), fontsize=9)
        ax.set_yticks(y); ax.set_yticklabels([nm(e) for e in names] if gi == 0 else [], fontsize=6)
        plot.axis_labels(ax, 'SHARE OF OCCURRENCES', 'ELEMENT')
        if gi: ax.set_ylabel('')
    ax = fig.add_axes([0.78, 0.15, 0.18, 0.74])
    for G, mk, c in (('Gar', 'o', '#4E79A7'), ('Mac', 's', '#E15759')):
        ob = [int(idx[(e, G)]['occurrences']) + 0.5 for e in names]; ex = [float(idx[(e, G)]['NEG_shuffle_expected_total']) + 0.5 for e in names]
        off = -0.15 if G == 'Gar' else 0.15
        ax.scatter(ob, y + off, marker=mk, s=14, color=c, zorder=3); ax.scatter(ex, y + off, marker=mk, s=14, facecolor='white', edgecolor=c, zorder=3)
        for a, b, yy in zip(ob, ex, y + off): ax.plot([a, b], [yy, yy], color=c, lw=0.6)
    ax.set_xscale('log'); ax.set_yticks(y); ax.set_yticklabels([]); ax.set_ylim(-0.6, n - 0.4)
    plot.axis_labels(ax, 'OCCURRENCES + 0.5 (LOG)', ''); ax.set_ylabel('')
    h = [Patch(color=COL[k], label=LAB[k]) for k in CTX]
    h += [Line2D([], [], marker='o', ls='', color='#4E79A7', label='observed, C. gariepinus'), Line2D([], [], marker='o', ls='', mfc='white', color='#4E79A7', label='NEG- shuffled, C. gariepinus'),
          Line2D([], [], marker='s', ls='', color='#E15759', label='observed, C. macrocephalus'), Line2D([], [], marker='s', ls='', mfc='white', color='#E15759', label='NEG- shuffled, C. macrocephalus')]
    fig.legend(handles=h, loc='lower center', ncol=5, fontsize=6, frameon=False, bbox_to_anchor=(0.5, 0.025))
    plot.provenance(fig, prov); fig.savefig(OUT + 'fig1_contexts_vs_NEG.png', dpi=plot.DPI); plt.close(fig)
def fig2(occ, prov):
    fig = plot.new_page(plt, 'E1 and the 15-bp element: every genomic occurrence in both assemblies',
                        'Colour = context; filled = shares flank homology (>= 8 shared 12-mers outside simple sequence and element copies) with another occurrence; open = no flank partner.', size=(11.69, 8.27))
    for pi, e in enumerate(('SAT01513_E1', 'SAT01513_E3/5/6')):
        os_ = [o for o in occ if o['element'] == e]
        chs = sorted({(o['genome'], o['chrom']) for o in os_})
        yl = {c: i for i, c in enumerate(chs[::-1])}
        ax = fig.add_axes([0.12 + pi * 0.45, 0.17, 0.38, 0.69])
        for o in os_:
            k = cx(o['primary_context']); filled = o['flank_partners'] not in ('0', '')
            ax.scatter(int(o['start0']) / 1e6, yl[(o['genome'], o['chrom'])] + (0.15 if o['strand'] == '+' else -0.15), s=12, marker='o',
                       facecolor=COL[k] if filled else 'white', edgecolor=COL[k], linewidth=0.8, zorder=3)
        ax.set_yticks(range(len(chs))); ax.set_yticklabels([f'{g} {c}' for g, c in chs[::-1]], fontsize=6)
        ax.set_title(f'{nm(e)}  (n = {len(os_)}; upper dot row = + strand, lower = - strand)', fontsize=8)
        ax.grid(axis='y', color='#EEEEEE', lw=0.5)
        own = [o for o in os_ if o['own_compound'] == 'True']
        if own:
            o0 = own[0]; ax.annotate(f'{len(own)} copies in Mac_SAT01513 (overlapping dots)', (int(o0['start0']) / 1e6, yl[(o0['genome'], o0['chrom'])]), xytext=(15, 6), textcoords='offset points', fontsize=6, color='#E15759', arrowprops=dict(arrowstyle='-', color='#E15759', lw=0.5))
        plot.axis_labels(ax, 'POSITION ON CHROMOSOME (Mb)', 'GENOME AND CHROMOSOME')
    used = sorted({cx(o['primary_context']) for o in occ if o['element'] in ('SAT01513_E1', 'SAT01513_E3/5/6')}, key=CTX.index)
    h = [Patch(color=COL[k], label=LAB[k]) for k in used] + [Line2D([], [], marker='o', ls='', color='#555555', label='flank partner found'), Line2D([], [], marker='o', ls='', mfc='white', color='#555555', label='no flank partner')]
    fig.legend(handles=h, loc='lower center', ncol=6, fontsize=6.5, frameon=False, bbox_to_anchor=(0.5, 0.03))
    plot.provenance(fig, prov); fig.savefig(OUT + 'fig2_E1_E15_genome_map.png', dpi=plot.DPI); plt.close(fig)
def fig3(occ, out, prov):
    neg = io.rows(OUT + 'tmp/neg_random_positions.tsv'); pos = [r for G in ('Gar', 'Mac') for r in io.rows(OUT + f'tmp/pos_segdup_{G}.tsv')]
    rec = io.rows(OUT + 'controls_scan_POS_recall.tsv')
    fig = plot.new_page(plt, 'Controls: does the flank-homology test separate shared ancestry from chance?',
                        'A: value per position = most 12-mers shared with any other position (same side). Dashed line = edge threshold (8). B: best partner identity of 200-bp flanks, nothing masked.', size=(11.69, 8.27))
    ax = fig.add_axes([0.06, 0.2, 0.4, 0.64])
    e1 = [int(o['max_shared_12mers_strict']) for o in occ if o['element'] == 'SAT01513_E1' and o['own_compound'] == 'True' and o['flank_analysed'] == 'True']
    sets = [('NEG- random positions\n(matched masked fraction)', [int(r['max_shared_12mers']) for r in neg], '#BAB0AC'),
            ('real occurrences\noutside tandem regions', out, '#4E79A7'),
            ('POS- E1 copies inside\nMac_SAT01513', e1, '#E15759'),
            ('POS- segmental duplication\npairs (BISER, 90-99.9% id.)', [int(r['shared_12mers']) for r in pos], '#59A14F')]
    for i, (lab, v, c) in enumerate(sets):
        v = np.array(v) if len(v) else np.zeros(1)
        parts = ax.violinplot([np.log10(v + 1)], positions=[i], widths=0.8, showextrema=False)
        for b in parts['bodies']: b.set_facecolor(c); b.set_alpha(0.75)
        ax.scatter(np.full(len(v), i) + np.random.uniform(-0.25, 0.25, len(v)), np.log10(v + 1), s=1.5, color='#333333', alpha=0.4)
        ax.text(i, 2.62, f'n={len(v)}\n>=8: {np.mean(v >= 8) * 100:.1f}%', ha='center', fontsize=6.5)
    ax.axhline(np.log10(9), ls='--', color='black', lw=0.8)
    ax.set_xticks(range(len(sets))); ax.set_xticklabels([s[0] for s in sets], fontsize=6.5)
    ax.set_yticks(np.log10(np.array([0, 1, 3, 8, 30, 100, 300]) + 1)); ax.set_yticklabels(['0', '1', '3', '8', '30', '100', '300']); ax.set_ylim(-0.05, 3.0)
    plot.axis_labels(ax, 'POSITION SET', 'MAX SHARED 12-MERS (LOG SCALE)')
    ax.legend(handles=[Patch(color=c, label=l.replace('\n', ' ')) for l, v, c in sets], fontsize=6, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=2)
    ax.set_title('A. k-mer flank test (simple sequence and element copies masked)', fontsize=8)
    own = io.rows(OUT + 'controls_flank_identity_own_copies.tsv')
    els_ = [r['element'] for r in own if r['control'] == 'POS-own_copies']
    pv = {r['element']: float(r['share_best_score_ge_0.90']) for r in own if r['control'] == 'POS-own_copies'}
    nv = {r['element']: float(r['share_best_score_ge_0.90']) for r in own if r['control'].startswith('NEG')}
    axb = fig.add_axes([0.55, 0.2, 0.14, 0.64]); yb = np.arange(len(els_))[::-1]
    axb.barh(yb + 0.18, [pv[e] for e in els_], height=0.35, color='#E15759')
    axb.barh(yb - 0.18, [nv[e] for e in els_], height=0.35, color='#BAB0AC')
    axb.set_yticks(yb); axb.set_yticklabels([nm(e).replace('SAT01513 15-bp element (E3/E5/E6)', '15-bp element').replace('SAT01513 ', '') for e in els_], fontsize=6); axb.set_xlim(0, 1)
    axb.set_title('B. unmasked flank identity,\ncopies inside Mac_SAT01513', fontsize=8)
    plot.axis_labels(axb, 'SHARE WITH PARTNER >= 0.90', ''); axb.set_ylabel('')
    axb.legend(handles=[Patch(color='#E15759', label='POS- element copies in Mac_SAT01513'), Patch(color='#BAB0AC', label='NEG- random positions, other (AC)n compounds')], fontsize=6, frameon=False, loc='upper center', bbox_to_anchor=(0.4, -0.1))
    ax2 = fig.add_axes([0.84, 0.2, 0.14, 0.64])
    rec = [r for r in rec if int(r['called_copies']) > 0]; rec.sort(key=lambda r: float(r['share']))
    rec = rec[:20] + ([] if len(rec) <= 30 else rec[-10:]) if len(rec) > 30 else rec
    yy = np.arange(len(rec))
    ax2.barh(yy, [float(r['share']) for r in rec], color=['#E15759' if r['element'].startswith('SAT') else '#4E79A7' for r in rec], height=0.7)
    ax2.set_yticks(yy); ax2.set_yticklabels([f"{nm(r['element']).replace('SAT01513 15-bp element (E3/E5/E6)', 'SAT01513 15-bp')} ({r['called_copies']})" for r in rec], fontsize=5); ax2.set_xlim(0, 1)
    ax2.set_title('C. POS- scan recall of called copies', fontsize=8)
    plot.axis_labels(ax2, 'SHARE FOUND', ''); ax2.set_ylabel('')
    ax2.legend(handles=[Patch(color='#E15759', label='Mac_SAT01513 element'), Patch(color='#4E79A7', label='library element (called copies in brackets)')], fontsize=6, frameon=False, loc='upper center', bbox_to_anchor=(0.3, -0.1))
    plot.provenance(fig, prov); fig.savefig(OUT + 'fig3_flank_controls.png', dpi=plot.DPI); plt.close(fig)
if __name__ == '__main__':
    S = io.rows(OUT + 'element_summary.tsv'); occ = []; out = []
    with gzip.open(OUT + 'occurrences.tsv.gz', 'rt') as fh:
        for o in csv.DictReader(fh, delimiter='\t'):
            if o['element'] in ('SAT01513_E1', 'SAT01513_E3/5/6'): occ.append(o)
            if o['in_tandem_region'] == 'False' and o['flank_analysed'] == 'True': out.append(int(o['max_shared_12mers_strict']))
    prov = 'e_survey_figures.py 2026-11-20 | inputs: e_survey_scan.py hits, v4.9 cat59 runs, step-02 arrays, detector_scan, compounds library, EDTA TEanno, LiftOn genes'
    np.random.seed(3); fig1(S, prov); fig2(occ, prov); fig3(occ, out, prov); print('figures done')
