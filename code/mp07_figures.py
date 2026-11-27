#!/usr/bin/env python
"""mp07_figures.py - FIGURES_mssp_2026-11-23.pdf + 450-dpi PNGs (one page per figure; ~10 in canvas; 11-13 pt; direct labels; every colour labelled; NEG- / POS- prefixes).
Run with no arguments after mp06:  python code/mp07_figures.py"""
import os, sys, json, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mp_common import *
D = '2026-11-23'
plt.rcParams.update({'font.size': 12, 'axes.titlesize': 13, 'axes.labelsize': 12, 'font.family': 'DejaVu Sans'})
CLS = ['P', 'C', 'I', 'S', 'R', 'G', 'V']
COL = {'P': '#1b6ca8', 'C': '#4aa3df', 'I': '#d9822b', 'S': '#b23a48', 'R': '#6b8f3a', 'G': '#7a5195', 'V': '#8c8c8c'}
CNAME = {'P': 'P periodic', 'C': 'C composite', 'I': 'I interrupted irregular', 'S': 'S scattered', 'R': 'R regular', 'G': 'G gene array', 'V': 'V variable'}
rd = lambda n, **k: pd.read_csv(os.path.join(RES, n), sep='\t', **k)


def calibration_note(prof, raw):
    """Plain-text calibration note computed from the stored controls and profile (nothing hard-coded)."""
    import textwrap
    pl = raw[raw.control == 'POS-planted-local']; neg = raw[raw.control == 'NEG-unplanted']
    n_called = int(pl.called_local.sum()); dr = prof.groupby('arch_class').dispersed_recurrence.mean()
    txt = (f'Calibration note (GT26 / RC01 = limited, exploratory): the local-recurrence call fired in {n_called} of {len(pl)} POS-planted-local backgrounds (5-30% divergence) '
           f'and in {int(prof.local_recurrence.sum())} of {len(prof)} observed loci. NEG- order-2 Markov copies already have median local coverage {neg.local_cov.median():.2f} '
           f'against {pl.local_cov.median():.2f} for planted arrays, so the local call has no demonstrated sensitivity here and its columns are descriptive only. '
           f'The dispersed call detects repeats up to about 10% divergence, is also triggered by tandem copies, and is called in {dr.min()*100:.0f}-{dr.max()*100:.0f}% of loci per class, '
           f'so it does not separate classes. Absence of a call = not distinguishable from the tested null models. Cause of the local failure is under audit; no replacement null chosen yet.')
    return chr(10).join(textwrap.wrap(txt, 150))


def save(fig, pdf, name, note=None):
    if note:
        fig.tight_layout(rect=[0, 0.14, 1, 1]); fig.text(0.01, 0.01, note, ha='left', va='bottom', fontsize=8.5)
    else: fig.tight_layout()
    pdf.savefig(fig, dpi=150); fig.savefig(os.path.join(RES, f'FIG_{name}_{D}.png'), dpi=450); plt.close(fig)


def main():
    prof = rd(f'RECURRENCE_PROFILE_{D}.tsv'); ctrl = rd(f'CONTROLS_POS_NEG_recurrence_{D}.tsv'); nulls = rd(f'MSSP_NULLS_SUMMARY_{D}.tsv')
    red = rd(f'INDEX_REDUNDANCY_{D}.tsv'); sub = rd(f'I_S_SUBTYPES_{D}.tsv'); stats = rd(f'I_S_SUBTYPES_STATS_{D}.tsv')
    edges = rd(f'MSSP_GRAPH_edges_{D}.tsv'); nodes = rd(f'MSSP_GRAPH_nodes_{D}.tsv')
    N = pd.read_pickle(os.path.join(RES, '_neg.pkl')); N = N[N.null == 'markov2']
    raw = rd(f'CONTROLS_RAW_recurrence_{D}.tsv'); NOTE = calibration_note(prof, raw)
    open(os.path.join(RES, f'CALIBRATION_NOTE_recurrence_{D}.txt'), 'w').write(NOTE + chr(10))
    pdf = PdfPages(os.path.join(RES, f'FIGURES_mssp_{D}.pdf'))
    # 1 recurrence by class
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 6.2))
    for a, (col, ttl, nullcol) in zip(ax, [('local_cov', 'Local: share of locus in periodic subregions', 'local_cov'), ('block_cov', 'Dispersed: share of locus in recurrent blocks', 'block_cov'),
                                           ('unexplained_sequence_fraction', 'Unexplained: share in neither', None)]):
        data = [prof[prof.arch_class == c][col].dropna().to_numpy() for c in CLS]
        parts = a.violinplot(data, showmedians=True, widths=0.8)
        for pc, c in zip(parts['bodies'], CLS): pc.set_facecolor(COL[c]); pc.set_alpha(0.75)
        a.set_xticks(range(1, 8)); a.set_xticklabels(CLS); a.set_title(ttl, fontsize=11); a.set_ylim(-0.02, 1.02)
        if nullcol: a.axhline(float(N[nullcol].median()), color='k', ls='--', lw=1); a.text(7.4, float(N[nullcol].median()) + 0.02, 'NEG- median', ha='right', fontsize=10)
    ax[0].set_ylabel('share of locus bp')
    fig.suptitle('Recurrence profile by existing class (one violin = loci of that class; line = order-2 Markov NEG- copies)', fontsize=12)
    fig.text(0.5, 0.155, 'P periodic, C composite, I interrupted irregular, S scattered, R regular, G gene array, V variable. Unit of replication = locus.', ha='center', fontsize=10)
    save(fig, pdf, 'recurrence_by_class', NOTE)
    # 2 controls
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 5.8), sharey=True)
    pl = ctrl[ctrl.control == 'POS-planted-local']; ax[0].plot(pl.divergence * 100, pl.local_called, 'o-', color='#1b6ca8', lw=2)
    ax[0].text(30, 0.12, 'POS-planted-local array:' + chr(10) + '0 of 60 called at every divergence', color='#1b6ca8', ha='right', fontsize=10)
    nn = ctrl[ctrl.control == 'NEG-unplanted']; ax[0].plot([0], nn.local_called, 's', color='k'); ax[0].text(1, nn.local_called.iloc[0] + 0.05, f'NEG-unplanted false-positive rate {nn.local_called.iloc[0]:.2f}', fontsize=10)
    ax[0].set_title('Local recurrence called'); ax[0].set_xlabel('planted divergence (%)'); ax[0].set_ylabel('share of backgrounds called (P <= 0.05, no q)')
    for key, c, lab, dy in (('POS-planted-dispersed-direct', '#d9822b', 'POS-planted-dispersed, direct copies', 0.045), ('POS-planted-dispersed-inverted', '#b23a48', 'POS-planted-dispersed, inverted copies', -0.075),
                            ('POS-planted-local', '#1b6ca8', 'POS-planted-local array (scored as dispersed)', 0)):
        pl = ctrl[ctrl.control == key]; ax[1].plot(pl.divergence * 100, pl.dispersed_called, 'o-' if dy else 's--', color=c, lw=2, ms=6 if dy else 4)
        if dy: ax[1].text(5.5, 0.97 + dy, lab, color=c, ha='left', fontsize=10)
        else: ax[1].text(30, 0.30, 'POS-planted-local array' + chr(10) + '(scored as dispersed)', color=c, ha='right', fontsize=10)
    ax[1].plot([0], nn.dispersed_called, 's', color='k'); ax[1].text(1, nn.dispersed_called.iloc[0] + 0.12, f'NEG-unplanted false-positive rate {nn.dispersed_called.iloc[0]:.2f}', fontsize=10)
    ax[1].set_title('Dispersed recurrence called'); ax[1].set_xlabel('planted divergence (%)'); ax[0].set_ylim(-0.03, 1.08)
    fig.suptitle('Sensitivity and false positives of the recurrence search (60 backgrounds per point)', fontsize=12)
    save(fig, pdf, 'controls', NOTE)
    # 3 index significance
    t = nulls.copy(); t['label'] = t['index'] + ' vs ' + t.null_model.str.split(' ').str[0] + ' (' + t.scope.str.replace('Gar', 'Gar').str.replace('cross', 'cross-genome') + ')'
    t = t[t.pairs_tested > 0]
    fig, ax = plt.subplots(figsize=(10.5, 7.5)); tt = t.sort_values('share_sig'); y = np.arange(len(tt))
    ax.barh(y, tt.share_sig.astype(float), color='#4aa3df'); ax.set_yticks(y); ax.set_yticklabels(tt.label, fontsize=9)
    for yi, (s, n) in enumerate(zip(tt.share_sig.astype(float), tt.pairs_tested)): ax.text(s + 0.005, yi, f'{s:.2f}  (n = {int(n)} pairs)', va='center', fontsize=9)
    ax.set_xlabel('share of tested locus pairs with q <= 0.05'); ax.set_xlim(0, max(0.2, float(tt.share_sig.astype(float).max()) * 1.35))
    ax.set_title('Each index against its null model (screened pairs only; unit of replication = locus pair)')
    save(fig, pdf, 'index_vs_null')
    # 4 redundancy
    r = red[red.scope.str.startswith('between')]; ix = sorted(set(r.index_a) | set(r.index_b)); M = pd.DataFrame(np.eye(len(ix)), index=ix, columns=ix)
    for _, q in r.iterrows(): M.loc[q.index_a, q.index_b] = M.loc[q.index_b, q.index_a] = q.spearman
    fig, ax = plt.subplots(figsize=(8.5, 7.5)); im = ax.imshow(M.to_numpy(), cmap='RdBu_r', vmin=-1, vmax=1)
    ax.set_xticks(range(len(ix))); ax.set_xticklabels(ix, rotation=45, ha='right'); ax.set_yticks(range(len(ix))); ax.set_yticklabels(ix)
    for i in range(len(ix)):
        for j in range(len(ix)): ax.text(j, i, f'{M.iloc[i, j]:.2f}', ha='center', va='center', fontsize=9)
    fig.colorbar(im, ax=ax, label='Spearman rho'); ax.set_title('Index redundancy (between-locus pairs, within genomes)')
    save(fig, pdf, 'redundancy')
    # 5 I/S subtypes
    from sklearn.decomposition import PCA
    P = prof.set_index('locus_id'); s = sub.merge(P.reset_index()[['locus_id', 'local_cov', 'block_cov', 'unexplained_sequence_fraction', 'n_block_families', 'n_local_subregions']], on='locus_id')
    Z = s[['local_cov', 'block_cov', 'unexplained_sequence_fraction']].copy(); Z['nf'] = np.log1p(s.n_block_families); Z['ns'] = np.log1p(s.n_local_subregions)
    Z = (Z - Z.mean()) / Z.std(); pc = PCA(2).fit_transform(Z.fillna(0))
    fig, ax = plt.subplots(figsize=(10, 6.5))
    for c in ('I', 'S'):
        m = (s.arch_class == c).to_numpy(); ax.scatter(pc[m, 0], pc[m, 1], s=28, color=COL[c], alpha=0.8, label=CNAME[c])
    ax.legend(loc='upper right'); ax.set_xlabel('PC1 of the recurrence profile'); ax.set_ylabel('PC2')
    ax.set_title('I and S loci in recurrence-profile space'); ax.text(0.01, 0.01, sub.statement.iloc[0], transform=ax.transAxes, fontsize=10, va='bottom', wrap=True)
    save(fig, pdf, 'IS_subtypes')
    # 6 graph
    import networkx as nx
    E = edges[edges.edge_type == 'locus-locus']; Gx = nx.Graph(); Gx.add_nodes_from(nodes.node); Gx.add_edges_from(zip(E.A, E.B))
    deg = dict(Gx.degree()); keep = [n for n in Gx.nodes if deg[n] > 0]; H = Gx.subgraph(keep)
    fig, ax = plt.subplots(figsize=(10.5, 8))
    if len(keep):
        pos = nx.spring_layout(H, seed=3, k=0.35, iterations=80); cmap = nodes.set_index('node').arch_class
        nx.draw_networkx_edges(H, pos, ax=ax, alpha=0.12, width=0.5)
        for c in CLS:
            ns = [n for n in keep if cmap[n] == c]
            if ns: nx.draw_networkx_nodes(H, pos, nodelist=ns, node_color=COL[c], node_size=22, ax=ax, label=CNAME[c])
        ax.legend(loc='lower left', fontsize=10)
    ax.set_axis_off(); ax.set_title(f'Loci linked by >= 2 significant indices (q <= 0.05): {len(keep)} loci, {len(E)} edges')
    ax.text(0.5, 0.02, 'An empty significance-filtered graph is not evidence of no relationship; the weighted matrices are in MSSP_BETWEEN_*.', transform=ax.transAxes, ha='center', fontsize=10)
    save(fig, pdf, 'graph')
    pdf.close(); print('figures written')


if __name__ == '__main__':
    main()
