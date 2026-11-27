#!/usr/bin/env python3
"""tei_figures.py (2026-11-22): figures of the TE identity check -> FIGURES_TE_identity_check_2026-11-22.pdf (+ one PNG per page, 450 dpi).
Pages 1-3 (one per family; canvas 10 x 9.5 in): (a) consensus map: (motif)n mask (20-bp windows, primitive share > 0.8), perfect 1-6 bp
tracts >= 12 bp, ORFs >= 100 aa; (b) genome RepeatMasker hits stacked on consensus positions by hit class; (c) lag self-identity of the
consensus (1-200 bp) with NEG- = 20 dinucleotide-shuffled consensuses (mean, min-max band) and POS- = a synthetic (AC)n 100 bp tract inside
random sequence of the same length; (d) violins of copy primitive tract share per hit class.
Page 4: LG08 / LG25 shared-word loci: (a, b) 12-mer dot plots of the +/-500 bp windows raw and (motif)n-masked, (c) masked SW score of
OBS vs NEG- (random (AC)n-rich pairs) and POS- (mutated self copies) per window scale. usage: python -E -P tei_figures.py
"""
import sys, os, gzip, json, random, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tei_common import *
from tei_measure import dishuffle
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

plt.rcParams.update({'font.size': 10, 'axes.labelsize': 11, 'axes.titlesize': 12, 'xtick.labelsize': 10, 'ytick.labelsize': 10,
                     'legend.fontsize': 9, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
W = f'{OUT}/work'
SP = {'Gar': r'$\it{C.\ gariepinus}$ (Gar)', 'Mac': r'$\it{C.\ macrocephalus}$ (Mac)'}
COL = {'tract_only': '#d1495b', 'TE_body': '#00798c', 'mixed_short': '#edae49'}
LAB = {'tract_only': 'hit >= 90 % in consensus (motif)n mask or copy >= 80 % masked', 'TE_body': 'hit with >= 50 bp outside the tract (TE body)',
       'mixed_short': 'other (< 50 bp outside tract)'}
FAMS = [('Mac', 'TE_00002102_LTR', 'LTR/unknown'), ('Gar', 'TE_00000306', 'Unknown'), ('Mac', 'TE_00000235', 'Unknown')]


def rd_tsv(p):
    op = gzip.open if p.endswith('.gz') else open
    with op(p, 'rt') as fh:
        h = fh.readline().rstrip('\n').split('\t')
        return [dict(zip(h, l.rstrip('\n').split('\t'))) for l in fh]


def family_page(pdf, G, fam, cls, cons, summ, n):
    s = cons['sequence']; L = len(s); rng = random.Random(3)
    hits = rd_tsv(f'{W}/tei_hits_{G}_{fam}_2026-11-22.tsv.gz')
    orfs = [r for r in rd_tsv(f'{W}/tei_orfs_2026-11-22.tsv') if r['family'] == fam and r['genome'] == G]
    fig = plt.figure(figsize=(10, 9.5)); gs = fig.add_gridspec(3, 2, height_ratios=[0.8, 1.3, 1.3], hspace=0.8, wspace=0.3, left=0.14, right=0.97, top=0.9, bottom=0.08)
    fig.suptitle(f'{n}. {SP[G]}  EDTA {fam}  ({cls}, consensus {L} bp)', fontsize=14, y=0.985)
    # a consensus map
    ax = fig.add_subplot(gs[0, :])
    wm = win_mask(s); u, per, bk, bm = prim_tracts(s)
    def spans(m, y, h, c):
        i = 0
        while i < L:
            if m[i]:
                j = i
                while j < L and m[j]: j += 1
                ax.add_patch(plt.Rectangle((i, y), j - i, h, color=c, lw=0)); i = j
            else: i += 1
    ax.add_patch(plt.Rectangle((0, 2.1), L, 0.6, color='#cccccc', lw=0))
    spans(wm, 2.1, 0.6, COL['tract_only']); spans(u, 1.1, 0.6, '#8d1b2b')
    for o in orfs:
        a, b = int(o['nt_start0']), int(o['nt_end'])
        if o['strand'] == '-': a, b = L - b, L - a
        ax.add_patch(plt.Rectangle((a, 0.1), b - a, 0.6, color='#3a3a8c' if float(o['aa_entropy_bits']) >= 3.5 else '#9a9ad6', lw=0))
    ax.set_xlim(0, L); ax.set_ylim(0, 2.9); ax.set_yticks([0.4, 1.4, 2.4])
    ax.set_yticklabels(['ORFs >= 100 aa', 'perfect tracts', '(motif)n mask'])
    ax.set_xlabel('consensus position (bp)')
    ax.set_title(f'a  consensus map: (motif)n mask {cons["window_mask_share"]}, best motif ({cons["best_motif"]})n, '
                 f'dinucleotide entropy {cons["dinuc_entropy"]} bits', loc='left')
    ax.legend(handles=[Patch(color='#cccccc', label='consensus, no (motif)n'), Patch(color=COL['tract_only'], label='(motif)n mask (20-bp window > 0.8)'),
                       Patch(color='#8d1b2b', label='perfect 1-6 bp tract'), Patch(color='#3a3a8c', label='ORF, aa entropy >= 3.5 bits'),
                       Patch(color='#9a9ad6', label='ORF, low-complexity peptide (< 3.5 bits)')],
              ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.5), frameon=False, fontsize=8)
    # b coverage
    ax = fig.add_subplot(gs[1, :])
    cov = summ['cons_cov_by_class']; x = list(range(1, L + 1)); base = [0] * L
    for k in ('tract_only', 'mixed_short', 'TE_body'):
        top = [base[i] + cov[k][i] for i in range(L)]
        ax.fill_between(x, base, top, color=COL[k], lw=0, label=f'{LAB[k]} (n = {summ["hit_classes"].get(k, 0):,})'); base = top
    ax.set_xlim(0, L); ax.set_xlabel('consensus position (bp)'); ax.set_ylabel('genome hits covering the position')
    ax.set_title(f'b  where the {summ["rm_hits"]:,} genome hits (RepeatMasker, EDTA run) fall on the consensus', loc='left')
    ax.legend(loc='upper left', frameon=False)
    # c lag profile
    ax = fig.add_subplot(gs[2, 0])
    lag = lag_profile(s, 200)
    negs = [lag_profile(dishuffle(s, rng), 200) for _ in range(20)]
    mean = [sum(v[i] for v in negs) / 20 for i in range(200)]
    lo = [min(v[i] for v in negs) for i in range(200)]; hi = [max(v[i] for v in negs) for i in range(200)]
    rnd = ''.join(rng.choice('ACGT') for _ in range(L)); p0 = max(0, L // 2 - 50)
    pos = rnd[:p0] + ('AC' * 50)[:min(100, L)] + rnd[p0 + 100:]
    ax.fill_between(range(1, 201), lo, hi, color='#bbbbbb', label='NEG- dinucleotide-shuffled consensus (20; min-max)')
    ax.plot(range(1, 201), mean, color='#777777', lw=1)
    ax.plot(range(1, 201), lag_profile(pos[:L], 200), color='#edae49', lw=1, label='POS- random + 100 bp (AC)n, same length')
    ax.plot(range(1, 201), lag, color='black', lw=1.3, label=f'{fam} consensus')
    ax.set_xlabel('lag (bp)'); ax.set_ylabel('identity s[i] = s[i + lag]'); ax.set_ylim(0, 1)
    ax.set_title('c  lag self-identity of the consensus', loc='left'); ax.legend(frameon=False, loc='upper right', fontsize=8)
    # d violins
    ax = fig.add_subplot(gs[2, 1]); data = []; labs = []; cols = []
    for k in ('tract_only', 'mixed_short', 'TE_body'):
        v = [float(h['copy_prim_tract_share']) for h in hits if h['hit_class'] == k]
        if len(v) >= 2: data.append(v); labs.append(f'{k.replace("_", " ")}\n(n = {len(v):,})'); cols.append(COL[k])
    if data:
        vp = ax.violinplot(data, showmedians=True)
        for b, c in zip(vp['bodies'], cols): b.set_facecolor(c); b.set_alpha(0.75)
        ax.set_xticks(range(1, len(data) + 1)); ax.set_xticklabels(labs)
    ax.set_ylabel('copy share in perfect 1-6 bp tracts'); ax.set_ylim(-0.02, 1.02)
    ax.set_title('d  how much of each genome hit is (motif)n', loc='left')
    pdf.savefig(fig); fig.savefig(f'{OUT}/FIGURES_TE_identity_check_2026-11-22_p{n}.png', dpi=450); plt.close(fig)


def dots(ax, a, b, k=12, title=''):
    idx = collections.defaultdict(list)
    for j in range(len(b) - k + 1):
        w = b[j:j + k]
        if 'N' in w or 'X' in w: continue
        idx[w].append(j)
    xs, ys, xr, yr = [], [], [], []
    rb = rc(b)
    idr = collections.defaultdict(list)
    for j in range(len(rb) - k + 1):
        w = rb[j:j + k]
        if 'N' in w or 'X' in w: continue
        idr[w].append(len(b) - j - k)
    for i in range(len(a) - k + 1):
        w = a[i:i + k]
        if 'N' in w or 'X' in w: continue
        for j in idx.get(w, ()): xs.append(i); ys.append(j)
        for j in idr.get(w, ()): xr.append(i); yr.append(j)
    ax.scatter(xs, ys, s=1, color='#00798c', lw=0, label='same strand 12-mer'); ax.scatter(xr, yr, s=1, color='#d1495b', lw=0, label='reverse strand 12-mer')
    ax.set_xlim(0, len(a)); ax.set_ylim(0, len(b)); ax.set_title(title, loc='left')
    ax.set_xlabel('C_mac_LG08 window position (bp)'); ax.set_ylabel('C_mac_LG25 window position (bp)')
    return len(xs) + len(xr)


def lg_page(pdf, n):
    seqs = read_fa(f'{W}/tei_lg08_lg25_seqs_2026-11-22.fa')
    rows = rd_tsv(f'{W}/tei_lg08_lg25_2026-11-22.tsv')
    fig = plt.figure(figsize=(10, 9.5)); gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.3, bottom=0.17, top=0.9)
    fig.suptitle(f'{n}. {SP["Mac"]}  shared word AC:E9 E3 E31 at LG08 30.997 Mb and LG25 39.558 Mb', fontsize=14, y=0.985)
    raw = {}; msk = {}
    for k, v in seqs.items():
        pass
    f = open(f'{W}/tei_lg08_lg25_seqs_2026-11-22.fa').read().split('>')[1:]
    for blk in f:
        h, sq = blk.split('\n', 1); sq = sq.replace('\n', ''); key = h.split()[0]
        raw[key] = sq.upper(); msk[key] = ''.join('N' if c.islower() else c for c in sq)
    nr = dots(fig.add_subplot(gs[0, 0]), raw['LG08_pm500'], raw['LG25_pm500'], title='a  raw sequence, loci +/- 500 bp')
    ax = fig.add_subplot(gs[0, 1])
    nm = dots(ax, msk['LG08_pm500'], msk['LG25_pm500'].replace('N', 'X'), title='b  after (motif)n masking')
    ax.legend(frameon=False, loc='upper left', markerscale=6)
    sub = gs[1, :].subgridspec(1, 3, wspace=0.35)
    scales = ['core', 'pm500', 'pm2000']; slab = {'core': 'locus span (fully masked)', 'pm500': 'locus +/- 500 bp', 'pm2000': 'locus +/- 2 kb'}
    sets = [('NEG-_random_ACrich_pair', 'NEG- random\n(AC)n pairs', '#999999'), ('POS-_selfcopy_30pct', 'POS- self\n30 % subst.', '#f2d59b'),
            ('POS-_selfcopy_20pct', 'POS- self\n20 % subst.', '#edae49'), ('POS-_selfcopy_10pct', 'POS- self\n10 % subst.', '#b5751a')]
    for si, sc in enumerate(scales):
        ax = fig.add_subplot(sub[0, si])
        for i, (st_, lab, c) in enumerate(sets):
            v = [float(r['masked_score']) for r in rows if r['scale'] == sc and r['set'] == st_]
            if max(v) > min(v):
                vp = ax.violinplot([v], positions=[i], showmedians=True, widths=0.8)
                for bd in vp['bodies']: bd.set_facecolor(c); bd.set_edgecolor('black'); bd.set_alpha(0.85)
                for kk in ('cmedians', 'cmins', 'cmaxes', 'cbars'): vp[kk].set_color('black'); vp[kk].set_linewidth(0.8)
            else:
                ax.scatter([i], [v[0]], color=c, edgecolor='black', s=30)
        o = [r for r in rows if r['scale'] == sc and r['set'] == 'OBS_LG08_vs_LG25'][0]
        ax.scatter([4], [float(o['masked_score'])], color='#00798c', s=70, zorder=3, marker='D')
        ax.annotate(f"{o['masked_aln_len']} bp, id {o['masked_ident']}\n{o['P_vs_NEG'].split(' (')[0]}", (4, float(o['masked_score'])),
                    xytext=(-80, 18), textcoords='offset points', fontsize=8)
        ax.set_xticks(range(5)); ax.set_xticklabels([l for _, l, _ in sets] + ['observed\nLG08 vs LG25'], rotation=90, fontsize=9)
        ax.set_ylim(bottom=0); ax.set_title(slab[sc], loc='left', fontsize=11)
        if si == 0: ax.set_ylabel('best local alignment score\n(masked; SW 2/-3/5/2)')
    fig.text(0.5, 0.555, 'c  shared non-(motif)n sequence between the two loci vs NEG- (300 random (AC)n-rich pairs) and POS- (mutated self copies, 5 each)',
             ha='center', fontsize=10)
    pdf.savefig(fig); fig.savefig(f'{OUT}/FIGURES_TE_identity_check_2026-11-22_p{n}.png', dpi=450); plt.close(fig)


def main():
    cons = {(r['genome'], r['family']): r for r in rd_tsv(f'{W}/tei_consensus_2026-11-22.tsv')}
    summ = json.load(open(f'{W}/tei_measure_2026-11-22.json'))['families']
    with PdfPages(f'{OUT}/FIGURES_TE_identity_check_2026-11-22.pdf') as pdf:
        for i, (G, fam, cls) in enumerate(FAMS, 1):
            family_page(pdf, G, fam, cls, cons[(G, fam)], summ[f'{G}|{fam}'], i)
        lg_page(pdf, 4)
    print('figures done')


if __name__ == '__main__':
    main()
