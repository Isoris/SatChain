"""n03_seqres_figures.py (2026-12-18, lane WL139 / WL08_SEQRES): figures drawn from the tables of stage n03_seqres (nothing is computed from sequence here).
  FIG_SR1_kmer_curves        exact k-mer conservation against the own reference by element length class (entry means), with the entries at each k
  FIG_SR2_position_maps      copies changed at every position of the genome window for the named entries
  FIG_SR3_zone_split         copies with zero divergence in the scan but another reading: what differs; and changed columns per zone
usage: python -B -P -X utf8 code/n_series/n03_seqres_figures.py --dir <WL08_SEQRES> [--entries Mac_AC_E117 Gar_AC_E21 Gar_AC_E9] [--dpi 600]"""
import argparse, collections, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from n_series.common import read_tsv

BLUE, ORANGE, AQUA, INK, MUTED, GRID = '#257de0', '#f47230', '#00b894', '#191919', '#666666', '#e4e4e4'
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Arial', 'DejaVu Sans'], 'font.size': 11, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42})


def save(fig, d, name, dpi):
    for ext in ('png', 'pdf'): fig.savefig(f'{d}/{name}.{ext}', dpi=dpi, bbox_inches='tight', pad_inches=0.08, facecolor='white')
    plt.close(fig)


def curves(d, dpi):
    R = [r for r in read_tsv(f'{d}/SR_kmer_curves.tsv') if r['stratum_type'] == 'length_class' and r['haplotype'] == 'both' and r['comparator'] == 'reference']; cl = sorted({r['stratum'] for r in R})
    fig, ax = plt.subplots(2, len(cl), figsize=(2.5 * len(cl), 5), sharey='row', gridspec_kw=dict(height_ratios=[3, 1.1], hspace=0.42, wspace=0.12), squeeze=False)
    for i, c in enumerate(cl):
        x = sorted((r for r in R if r['stratum'] == c), key=lambda r: int(r['k'])); k = [int(r['k']) for r in x]; a = ax[0][i]
        for col, lab, colr, st in (('nonpositional_share_entry_mean', 'shared anywhere', ORANGE, '--'), ('positional_share_entry_mean', 'same position', BLUE, '-')):
            a.plot(k, [100 * float(r[col]) for r in x], color=colr, ls=st, lw=2, label=lab)
        a.set_title(f"{int(c[:2])}-{int(c[3:])} bp" if '-' in c else c.replace('>=', '≥ ') + ' bp', fontsize=12, color=INK); a.set_ylim(0, 100); b = ax[1][i]
        b.bar(k, [int(r['entries']) for r in x], color='#b9bec6', width=0.8); b.set_xlabel('k (bp)'); b.set_xlim(0.3, max(k) + 0.7); a.set_xlim(0.3, max(k) + 0.7); a.tick_params(labelbottom=False, length=0); a.tick_params(axis='y', length=3); [z.xaxis.set_major_locator(MaxNLocator(5, integer=True)) for z in (a, b)]; b.annotate(f"k = 1: {int(x[0]['entries']):,} entries,\n{int(x[0]['copies']):,} copies", (0.5, 1.07), xycoords='axes fraction', ha='center', va='bottom', fontsize=9, color=MUTED)
        for z in (a, b): z.grid(axis='y', color=GRID, lw=0.7); z.set_axisbelow(True)
    ax[0][0].set_ylabel('k-mers of the reference\nkept in a copy (%)'); ax[1][0].set_ylabel('entries'); m = max(int(r['entries']) for r in R); [b.set_ylim(0, m * 1.05) for b in ax[1]]; ax[0][-1].legend(frameon=False, loc='upper right', fontsize=10, handlelength=1.8)
    save(fig, d, 'FIG_SR1_kmer_curves', dpi)


def maps(d, ids, dpi):
    E = {r['entry_id']: r for r in read_tsv(f'{d}/SR_entries.tsv')}; W = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
    for r in read_tsv(f'{d}/SR_window_changes.tsv.gz'):
        if r['entry_id'] in ids: W[r['entry_id']][int(r['position'])][r['type']] += int(r['copies'])
    fig, ax = plt.subplots(len(ids), 1, figsize=(10, 2.75 * len(ids)), gridspec_kw=dict(hspace=0.62), squeeze=False)
    for a, eid in zip(ax[:, 0], ids):
        e = E[eid]; L = int(e['reference_bp']); n = int(e['copies']); R = e['left_flank'] + e['reference_sequence'] + e['right_flank']; pos = [p for p in range(-6, L + 7) if p]; x = {p: i for i, p in enumerate(pos)}; bot = [0.0] * len(pos)
        a.axvspan(5.5, 5.5 + L, color='#eef4fc', zorder=0)
        for ty, lab, c in (('sub', 'substitution', BLUE), ('del', 'deletion', ORANGE), ('ins', 'insertion after the base', AQUA)):
            h = [100 * W[eid][p][ty] / n for p in pos]; a.bar(range(len(pos)), h, bottom=bot, color=c, width=0.78, edgecolor='white', lw=0.6, label=lab, zorder=2); bot = [u + v for u, v in zip(bot, h)]
        for p in pos:
            t = sum(W[eid][p].values())
            if t >= 0.05 * n: a.annotate(str(t), (x[p], bot[x[p]]), ha='center', va='bottom', fontsize=9, color=INK, xytext=(0, 1), textcoords='offset points')
        a.set_xticks(range(len(pos)), list(R), fontsize=11, family='monospace'); a.tick_params(axis='x', length=0); a.set_xlim(-0.6, len(pos) - 0.4); a.set_ylim(0, max(10, max(bot) * 1.2)); a.set_ylabel('changes per 100 copies'); a.set_title(f'{eid}, {n} copies', fontsize=12, loc='left', color=INK); a.grid(axis='y', color=GRID, lw=0.7); a.set_axisbelow(True)
        for s, (u, v) in {'host before': (-0.5, 5.5), f'element, {L} bp': (5.5, 5.5 + L), 'host after': (5.5 + L, 11.5 + L)}.items(): a.annotate(s, ((u + v) / 2, 0), xycoords=('data', 'axes fraction'), xytext=(0, -27), textcoords='offset points', ha='center', fontsize=10, color=MUTED)
    h, l = ax[0][0].get_legend_handles_labels(); fig.legend(h, l, frameon=False, ncol=3, loc='upper right', bbox_to_anchor=(0.905, 0.925), fontsize=10)
    save(fig, d, 'FIG_SR2_position_maps', dpi)


def zones(d, dpi):
    Q = read_tsv(f'{d}/SR_q01_split.tsv'); Z = read_tsv(f'{d}/SR_zones.tsv'); G = ['Gar', 'Mac']; col = dict(Gar=BLUE, Mac=ORANGE)
    K = [('junction_change_downstream', 'changed base after the element'), ('junction_change_upstream', 'changed base before it'), ('junction_change_both', 'changed on both sides'), ('element_change', 'change inside, missed by the scan'), ('beyond_junction', 'change beyond 6 bp'), ('cut_only', 'only the cut differs')]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.3), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.5))
    S = {g: {k: sum(int(r['q01_' + k]) for r in Q if r['haplotype'] == g) for k, _ in K} for g in G}; T = {g: sum(S[g].values()) for g in G}; z = {}
    for g in G:
        r = [x for x in Z if x['haplotype'] == g]; n = sum(int(x['copies']) for x in r); z[g] = [100 * sum(int(x['upstream']) for x in r) / (6 * n), 100 * sum(int(x['element']) for x in r) / sum(int(x['copies']) * int(x['reference_bp']) for x in r), 100 * sum(int(x['downstream']) for x in r) / (6 * n), 100 * sum(int(x['spacer_edits']) for x in r) / max(1, sum(int(x['spacer_bp']) for x in r))]
    for a, names, val, fmt in ((ax[0], [n for _, n in K], {g: [100 * S[g][k] / T[g] for k, _ in K] for g in G}, None), (ax[1], ['6 bp before', 'element', '6 bp after', 'spacer'], z, '{:.1f}')):
        for j, g in enumerate(G):
            y = [i + (j - 0.5) * 0.38 for i in range(len(names))]; a.barh(y, val[g], height=0.34, color=col[g], label=g)
            for i, (yy, v) in enumerate(zip(y, val[g])): a.annotate(f'{S[g][K[i][0]]:,}' if fmt is None else fmt.format(v), (v, yy), xytext=(3, 0), textcoords='offset points', va='center', fontsize=9.5, color=INK)
        a.set_yticks(range(len(names)), names); a.invert_yaxis(); a.grid(axis='x', color=GRID, lw=0.7); a.set_axisbelow(True); a.tick_params(axis='y', length=0); a.set_xlim(0, max(max(v) for v in val.values()) * 1.18)
    ax[0].set_xlabel('share of these copies (%)'); ax[0].set_title('Zero divergence in the scan, other reading', fontsize=12, loc='left'); ax[1].set_xlabel('changes per 100 bp'); ax[1].set_title('Changes by zone', fontsize=12, loc='left')
    ax[0].legend(frameon=False, loc='lower right', fontsize=10.5, labels=[f'{g}, {T[g]:,} copies' for g in G]); ax[1].legend(frameon=False, loc='lower right', fontsize=10.5)
    save(fig, d, 'FIG_SR3_zone_split', dpi)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('--dir', required=True); ap.add_argument('--entries', nargs='+', default=['Mac_AC_E117', 'Gar_AC_E21', 'Gar_AC_E9']); ap.add_argument('--dpi', type=int, default=600); a = ap.parse_args(); d = a.dir.replace('\\', '/')
    curves(d, a.dpi); maps(d, a.entries, a.dpi); zones(d, a.dpi); print('figures ->', d)
