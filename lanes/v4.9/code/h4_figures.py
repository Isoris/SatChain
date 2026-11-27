"""h4_figures.py (2026-11-21; H4 lane 'E-family x repeat-substrate association', figures). Reads h4_analyse.py tables in
extras/hypotheses_2026-11-21/H4_E_substrate/RESULTS and draws three readable figures (canvas <= 10 x 9.5 in; ticks 10 pt, axis
labels 11, panel titles 12, figure title 14; key sentences under the panels; every colour in a legend; species italic):
  fig1_residuals.png                 family x substrate standardized residuals (main families), both genomes
  fig2_background_controls.png       substrate shares vs NEG- / genome backgrounds; POS- recovery; Gar vs Mac shares
  fig3_multi_substrate_architecture.png  substrates per family, variant test, architecture tests vs NEG-
usage: python -E -P h4_figures.py   (no arguments)"""
import sys, os
import numpy as np
import pandas as pd
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; R = f'{V9}/extras/hypotheses_2026-11-21/H4_E_substrate/RESULTS'
SPI = {'Gar': r'$\it{C.\ gariepinus}$', 'Mac': r'$\it{C.\ macrocephalus}$'}
plt = plot.setup()
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
plt.rcParams.update({'font.size': 10, 'xtick.labelsize': 10, 'ytick.labelsize': 10, 'axes.labelsize': 11, 'axes.titlesize': 12})
SUBCOL = {'(AC)n': '#4E79A7', '(AG)n': '#F28E2B', '(AT)n': '#59A14F', '(A)n': '#B07AA1', '(C)n': '#9C755F', '(CG)n': '#EDC948',
          '(AAT)n': '#76B7B2', '(ACAT)n': '#FF9DA7', '(ACTC)n': '#D37295', '(AGAT)n': '#8CD17D', '(AAAT)n': '#86BCB6', '(ACAG)n': '#A0CBE8',
          'other motif': '#BAB0AC', 'minisatellite': '#E15759', 'complex': '#8C6D31', 'none': '#E9EBEE'}
EXTRA = ['#3B3B3B', '#FFBE7D', '#499894', '#79706E', '#D4A6C8', '#B6992D']


def col(s, i=[0]):
    if s not in SUBCOL: SUBCOL[s] = EXTRA[len([k for k in SUBCOL if k not in ('none',)]) % len(EXTRA)]
    return SUBCOL[s]


def key(fig, lines, y=0.012):
    fig.text(0.02, y, '\n'.join(lines), fontsize=9.5, va='bottom', ha='left', wrap=True)


def fig1():
    C = pd.read_csv(f'{R}/H4_family_substrate_cells.tsv', sep='\t'); C = C[C.set == 'main']
    fig, axs = plt.subplots(1, 2, figsize=(10, 9.5)); fig.subplots_adjust(left=0.2, right=0.9, top=0.9, bottom=0.24, wspace=0.75)
    vmax = 8
    for ax, G in zip(axs, ['Gar', 'Mac']):
        c = C[C.genome == G]
        fam = c.groupby('element').family_loci.first().sort_values(ascending=False)
        fam = fam[fam >= 30].head(32)
        cols = [x for x in c.substrate.unique() if (c[c.substrate == x].observed_loci.sum() >= 15)]
        c = c[c.element.isin(fam.index) & c.substrate.isin(cols)]
        M = c.pivot(index='element', columns='substrate', values='std_residual').reindex(index=fam.index, columns=cols)
        Q = c.pivot(index='element', columns='substrate', values='q_NEGshuffle').reindex(index=fam.index, columns=cols)
        Q2 = c.pivot(index='element', columns='substrate', values='q_NEGmatched').reindex(index=fam.index, columns=cols)
        O = c.pivot(index='element', columns='substrate', values='obs_over_NEGmatched').reindex(index=fam.index, columns=cols)
        im = ax.imshow(np.clip(M.values, -vmax, vmax), cmap='RdBu_r', vmin=-vmax, vmax=vmax, aspect='auto')
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if Q.values[i, j] < 0.05 and M.values[i, j] > 0:
                    mk = '*' if not (Q2.values[i, j] < 0.05 and O.values[i, j] > 1) else '**'
                    ax.text(j, i, mk, ha='center', va='center', fontsize=9, color='black')
        ax.set_yticks(range(len(fam))); ax.set_yticklabels([f'{e} ({n})' for e, n in fam.items()], fontsize=8.5)
        ax.set_xticks(range(len(cols))); ax.set_xticklabels(cols, rotation=60, ha='right')
        ax.set_title(SPI[G], fontsize=12); ax.set_xlabel('flank substrate (E excluded)')
    axs[0].set_ylabel('E family (independent loci)')
    cb = fig.add_axes([0.92, 0.45, 0.015, 0.3]); fig.colorbar(im, cax=cb); cb.set_ylabel('standardized residual vs NEG- shuffled labels', fontsize=10)
    fig.suptitle('E families sit on different flank substrates', fontsize=14, fontweight='bold', y=0.97)
    key(fig, ['Cells: adjusted residual of independent loci (> 10 kb apart) against NEG- = family labels shuffled among loci (1000x).',
              'Red = more loci than expected; blue = fewer. * = q < 0.05 vs NEG- shuffled; ** = also above NEG- matched random positions (q < 0.05).',
              'Rows: families with >= 30 loci, low-information families excluded (separate table). Columns: substrates with >= 15 loci in the panel.',
              'Substrate = primitive motif of the adjacent tract, else minisatellite unit, else complex, else none (200 bp each side).'])
    fig.savefig(f'{R}/fig1_residuals.png', dpi=plot.DPI); plt.close(fig)


def fig2():
    S = pd.read_csv(f'{R}/H4_substrate_shares_vs_background.tsv', sep='\t')
    P = pd.read_csv(f'{R}/H4_POS_synthetic_recovery.tsv', sep='\t')
    GM = pd.read_csv(f'{R}/H4_Gar_vs_Mac.tsv', sep='\t')
    L = {G: pd.read_csv(f'{R}/H4_{G}_loci.tsv.gz', sep='\t') for G in ['Gar', 'Mac']}
    fig = plt.figure(figsize=(10, 9.5)); gs = fig.add_gridspec(2, 2, left=0.27, right=0.97, top=0.9, bottom=0.2, hspace=0.75, wspace=0.55, height_ratios=[1.1, 1])
    ax = fig.add_subplot(gs[0, :])
    MAIN = ['(AC)n', '(AG)n', '(AT)n', '(ACAG)n', '(ACTC)n']
    def fold(v):
        v = v.copy(); oth = v[[i for i in v.index if i.startswith('(') and i not in MAIN]].sum() + v.get('other motif', 0)
        v = v[[i for i in v.index if i in MAIN or i in ('minisatellite', 'complex', 'none')]]; v['other motif'] = oth; return v
    subs = MAIN + ['other motif', 'minisatellite', 'complex', 'none']
    bars = []; labels = []
    for G in ['Gar', 'Mac']:
        s = S[S.genome == G].set_index('substrate')
        Lg = L[G]
        rows = [('E loci, main families', s.E_loci_nonlowinfo_share), ('E loci, low-information', Lg[Lg.low_info].sub2.value_counts(normalize=True)),
                ('NEG- matched positions', s.NEGmatched_expected_share), ('NEG- random positions', s.NEGpool_unmatched_share)]
        for nm, v in rows: bars.append(fold(v).reindex(subs).fillna(0).values); labels.append(f'{G}: {nm}')
    bars = np.array(bars); y = np.arange(len(bars))[::-1]; left = np.zeros(len(bars))
    for j, sname in enumerate(subs):
        ax.barh(y, bars[:, j], left=left, color=col(sname), edgecolor='white', linewidth=0.3, label=sname); left += bars[:, j]
    ax.set_yticks(y); ax.set_yticklabels(labels); ax.set_xlim(0, 1); ax.set_xlabel('share of loci or positions')
    ax.set_title('A  Flank substrates vs NEG- backgrounds', loc='left')
    ax.legend(ncol=5, fontsize=9, frameon=False, bbox_to_anchor=(0.4, -0.2), loc='upper center')
    ax2 = fig.add_subplot(gs[1, 0])
    P = P.sort_values('mean'); ax2.barh(range(len(P)), P['mean'] * 100, color='#59A14F'); ax2.set_yticks(range(len(P)))
    ax2.set_yticklabels(['POS- ' + b.replace('primitive multiple (ACACACACACACACACACAT)n', 'primitive multiple 20 bp') for b in P.background], fontsize=9); ax2.set_xlim(0, 100); ax2.set_xlabel('replicates with correct class (%)')
    for i, v in enumerate(P['mean']): ax2.text(min(v * 100 + 1, 88), i, f'{v * 100:.0f}', va='center', fontsize=9)
    ax2.set_title('B  POS- synthetic insertions', loc='left')
    ax3 = fig.add_subplot(gs[1, 1])
    g = GM[~GM.low_information]
    sig = g.q < 0.05
    ax3.scatter(g.Gar_AC_share[~sig], g.Mac_AC_share[~sig], s=18, color='#BAB0AC', label='q >= 0.05 (Gar vs Mac)')
    ax3.scatter(g.Gar_AC_share[sig], g.Mac_AC_share[sig], s=22, color='#E15759', label='q < 0.05 (Gar vs Mac)')
    ax3.plot([0, 1], [0, 1], color='#555555', lw=0.8, ls='--')
    ax3.set_xlabel(f'(AC)n share of loci, {SPI["Gar"]}'); ax3.set_ylabel(f'(AC)n share, {SPI["Mac"]}', labelpad=2); ax3.set_xlim(-0.02, 1.02); ax3.set_ylim(-0.02, 1.02)
    ax3.legend(fontsize=8.5, frameon=False, loc='lower right'); ax3.set_title('C  Shared elements', loc='left')
    fig.suptitle('Flank substrates against matched backgrounds', fontsize=14, fontweight='bold', y=0.97)
    key(fig, ['A: substrate shares of independent E loci and of NEG- random positions (matched: same chromosome and simple-sequence density;',
              '   random: uniform over density classes). B: POS- = 8 elements inserted into synthetic backgrounds (3 % substitutions, edges +-3 bp),',
              '   40 replicates each; the primitive-multiple background must NOT be called a minisatellite. C: one dot per element with >= 10 loci',
              '   in both genomes (low-information excluded); dashed line = same share; red = substrate profiles differ (chi2, BH q < 0.05).'], y=0.01)
    fig.savefig(f'{R}/fig2_background_controls.png', dpi=plot.DPI); plt.close(fig)


def fig3():
    M = pd.read_csv(f'{R}/H4_multi_substrate_families.tsv', sep='\t')
    A = pd.read_csv(f'{R}/H4_architecture_substrate_tests.tsv', sep='\t')
    fig = plt.figure(figsize=(10, 9.5)); gs = fig.add_gridspec(2, 2, left=0.2, right=0.93, top=0.9, bottom=0.25, hspace=0.5, wspace=0.95)
    ax = fig.add_subplot(gs[0, 0])
    xs = np.arange(0, 7); w = 0.2; cc = {('Gar', False): '#4E79A7', ('Mac', False): '#F28E2B', ('Gar', True): '#A0CBE8', ('Mac', True): '#FFBE7D'}
    for k, ((G, li), cl) in enumerate(cc.items()):
        m = M[(M.genome == G) & (M.low_information == li) & (M.loci >= 3)]
        h = np.array([(m.substrates_ge3_loci.clip(upper=6) == x).sum() for x in xs])
        ax.bar(xs + (k - 1.5) * w, h, w, color=cl, label=f'{G}, {"low-information" if li else "main"} families')
    ax.set_xticks(xs); ax.set_xticklabels([str(x) if x < 6 else '6+' for x in xs]); ax.set_xlabel('substrates with >= 3 independent loci'); ax.set_ylabel('E families')
    ax.yaxis.get_major_locator().set_params(integer=True); ax.legend(fontsize=8.5, frameon=False, loc='upper center', bbox_to_anchor=(0.45, -0.17), ncol=2); ax.set_title('A  Substrates per family', loc='left')
    ax2 = fig.add_subplot(gs[0, 1])
    v = M[M.P_variant_NEGperm.notna() & ~M.low_information].copy() if 'P_variant_NEGperm' in M else M.iloc[:0]
    v = v.sort_values('variant_between_minus_within_edits', ascending=False).head(16)
    colors = ['#E15759' if q < 0.05 else '#BAB0AC' for q in v.q_variant]
    ax2.barh(range(len(v)), v.variant_between_minus_within_edits, color=colors); ax2.set_yticks(range(len(v)))
    ax2.set_yticklabels([f'{e} ({G})' for e, G in zip(v.element, v.genome)], fontsize=8.5); ax2.invert_yaxis()
    ax2.axvline(0, color='#555555', lw=0.8); ax2.set_xlabel('between - within substrate (edits)')
    ax2.legend(handles=[Patch(color='#E15759', label='q < 0.05 vs NEG- permuted'), Patch(color='#BAB0AC', label='q >= 0.05')], fontsize=8.5, frameon=False, loc='upper center', bbox_to_anchor=(0.4, -0.17), ncol=2)
    ax2.set_title('B  E variants by substrate', loc='left')
    a = A[A.source.str.startswith('E-survey')]; b = A[A.source.str.startswith('compounds_v3')]
    def dots(ax, lab, obs, neg, pv, xlabel, title):
        y = np.arange(len(lab))[::-1]
        ax.scatter(obs, y, color='#4E79A7', s=45, label='observed', zorder=3)
        ax.scatter(neg, y, color='#BAB0AC', marker='D', s=35, label='NEG- mean (substrate labels permuted)', zorder=3)
        for yy, p in zip(y, pv): ax.text(1.02, yy, f'P {p:.2g}', transform=ax.get_yaxis_transform(), va='center', fontsize=9)
        ax.set_yticks(y); ax.set_yticklabels(lab); ax.set_xlabel(xlabel); ax.set_title(title, loc='left'); ax.set_ylim(-0.7, len(lab) - 0.3)
    ax3 = fig.add_subplot(gs[1, 0]); lab = []; obs = []; neg = []; pv = []
    for r in a.itertuples():
        lab.append(f'{r.genome} chains, {r.word_tokens} tokens'); obs.append(r.words_on_2plus_substrates); neg.append(r.NEGsubstrate_multi_mean); pv.append(min(r.P_multi_low, r.P_multi_high))
    for r in b.itertuples():
        lab.append(f'{r.genome} v3 blocks, {r.word_tokens} tokens'); obs.append(r.words_on_2plus_substrates); neg.append(r.NEG_multi_mean); pv.append(min(r.P_multi_high, r.P_multi_low))
    dots(ax3, lab, obs, neg, pv, 'words on >= 2 substrates', 'C  Words on several substrates')
    ax4 = fig.add_subplot(gs[1, 1]); lab = []; obs = []; neg = []; pv = []
    for r in a.itertuples():
        lab.append(f'{r.genome} chains, {r.word_tokens} tokens'); obs.append(r.mean_substrate_purity * 100); neg.append(r.NEGsubstrate_purity_mean * 100); pv.append(r.P_purity_high)
    dots(ax4, lab, obs, neg, pv, 'top-substrate share of word loci (%)', 'D  Substrate purity of words'); ax4.set_xlim(0, 100)
    ax4.legend(fontsize=9, frameon=False, loc='upper center', bbox_to_anchor=(0.3, -0.25))
    fig.suptitle('Several substrates per family; words keep their substrate', fontsize=14, fontweight='bold', y=0.97)
    key(fig, ['A: number of substrates (motif or minisatellite unit family) carrying >= 3 independent loci of a family. B: edit distance between',
              '   E copies from different substrates minus within one substrate; > 0 = variants differ by substrate (500 label permutations).',
              '   C-D: ordered E-family words (family + relative strand, words at >= 2 loci > 10 kb apart) from genome-wide E chains (gap <= 300 bp)',
              '   and from compounds_v3 blocks (substrate = block motif). NEG- = substrate labels permuted among chains (50x) or block motifs among',
              '   blocks (200x); P = smaller tail (C) or upper tail (D). D: mean share of the most common substrate over words with >= 3 loci.'], y=0.01)
    fig.savefig(f'{R}/fig3_multi_substrate_architecture.png', dpi=plot.DPI); plt.close(fig)


if __name__ == '__main__':
    fig1(); fig2(); fig3()
