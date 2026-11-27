"""satutils.plot: the house rules of gallery pages in one place (author rules: text stays selectable, every colour labelled, a
provenance line, plain axis labels such as 'X AXIS = POSITION IN THE MONOMER', PNG >= 450 dpi, one page per item)."""
import os, sys
import numpy as np
PALETTE = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#76B7B2', '#EDC948', '#9C755F', '#FF9DA7', '#8CD17D', '#86BCB6', '#D37295', '#3B3B3B', '#A0CBE8', '#FFBE7D', '#8C6D31', '#BAB0AC']
A4_LANDSCAPE = (11.69, 8.27); DPI = 450
def nucleotide_colours(same='#E9EBEE', gap='#FFFFFF'):
    """[A, C, G, T, no base, same-as-consensus] in the colours of satDNA Figure 2 panel B (satellite_style.NUC) when available"""
    try:
        sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); import satellite_style as ST; nuc = [ST.NUC[c] for c in 'ACGT']
    except Exception: nuc = ['#2E8B57', '#3B5BDB', '#CD8B6E', '#C0392B']
    return nuc + [gap, same]
def setup():
    """matplotlib without a display, Arial, text kept as text in PDFs"""
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False}); return plt
def new_page(plt, title, subtitle='', size=A4_LANDSCAPE):
    fig = plt.figure(figsize=size); fig.text(0.03, 0.96, title, fontsize=16, fontweight='bold', va='center')
    if subtitle: fig.text(0.03, 0.925, subtitle, fontsize=8, va='center')
    return fig
def provenance(fig, text):
    """one grey line at the bottom right: inputs, script, date"""
    fig.text(0.97, 0.01, text, fontsize=5.5, color='#555555', ha='right')
def side_bar(fig, rect, values, title, palette=PALETTE, inner_labels=False, min_share=0.012):
    """a narrow colour bar (one cell per row) for a categorical value; returns legend handles. Colours only separate categories:
    always give the legend or inner labels."""
    from matplotlib.colors import ListedColormap; from matplotlib.patches import Patch
    u = sorted(set(values), key=lambda v: (len(str(v)), str(v))); ui = {v: i for i, v in enumerate(u)}; cols = (palette * (len(u) // len(palette) + 1))[:max(1, len(u))]
    ax = fig.add_axes(rect); ax.imshow(np.array([[ui[v]] for v in values]), aspect='auto', interpolation='nearest', cmap=ListedColormap(cols), vmin=-0.5, vmax=max(1, len(u)) - 0.5)
    ax.set_xticks([]); ax.set_yticks([]); ax.text(0.5, 1.008, title, transform=ax.transAxes, rotation=90, ha='center', va='bottom', fontsize=6)
    if inner_labels:
        n = len(values); start = 0
        for i in range(1, n + 1):
            if i == n or values[i] != values[start]:
                if i - start >= min_share * n: ax.text(0, (start + i - 1) / 2, str(values[start]), ha='center', va='center', fontsize=4.2, color='white', fontweight='bold')
                start = i
    return [Patch(color=cols[ui[v]], label=str(v)) for v in u]
def axis_labels(ax, x='POSITION IN THE MONOMER', y='COPIES'):
    ax.set_xlabel(f'X AXIS = {x}', fontsize=8, fontweight='bold'); ax.set_ylabel(f'Y AXIS = {y}', fontsize=8, fontweight='bold')
