"""loss_figures.py (2026-11-17, M095): figures of the pipeline loss audit.
  flow <G>      one-page flow figure: bp at every pipeline level, losses branching off, every colour labelled in place
                -> loss_flow_<G>.pdf / .png (450 dpi)
  gallery <G>   PDF gallery: one page per chromosome, one row per pipeline level (where does the signal drop out), then one zoom page per
                top recoverable item (top20_recoverable_<G>.tsv) -> loss_gallery_<G>_chromosomes.pdf, loss_gallery_<G>_top20.pdf (+ png of the first chromosome page and of the zooms)
Text stays text (pdf.fonttype 42); the bars are rasterised inside the PDF (200 dpi) to keep the files small.
usage: loss_figures.py flow|gallery <G>"""
import sys, os, json, pickle, bisect
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from loss_common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams.update({'pdf.fonttype': 42, 'ps.fonttype': 42, 'font.family': 'Arial', 'font.size': 8})
MODE, G = sys.argv[1:3]
RCOL = {'gene_array_candidate': '#d73027', 'gene_cluster': '#fdae61', 'residual_tandem': '#4575b4', 'unsupported_periodic': '#74add1', 'orphan_stretch': '#1a9850', 'long_period_repeat': '#762a83', 'minority_block': '#8c510a'}
RNAME = {'gene_array_candidate': 'gene array candidate', 'gene_cluster': 'gene cluster (irregular)', 'residual_tandem': 'tandem sub-array, other period', 'unsupported_periodic': 'periodic unit of an unsupported class',
         'orphan_stretch': 'short stretch of a supported family', 'long_period_repeat': 'long-period repeat', 'minority_block': 'other family inside a run'}

if MODE == 'flow':
    F = json.load(open(f'{WORK}/flow_{G}.json')); RS = {r['layer']: r for r in rd(f'{AUD}/recovered_summary_{G}.tsv')}
    X = np.load(f'{WORK}/crosstab_{G}.npy').astype(np.int64); Z = X.sum((1, 2, 3, 4, 5, 6))     # m02, cat, tand
    levels = [
        ('58  label-free tandem regions\n(k-mer recurrence, tier p99.9)', [('inside a catalogue run', int(Z[:, 1:, 2].sum()), '#2b5c8a'), ('in a candidate interval,\nno catalogue run', int(Z[1:, 0, 2].sum()), '#e08214'),
                                                                              ('outside every candidate\ninterval (58b / 58c)', int(Z[0, 0, 2].sum()), '#b2182b')]),
        ('02  candidate intervals\n(existing + new), by 03 tile', [('C tiles: complete, >= 80 %', F['tileC'], '#2b5c8a'), ('W tiles: 65-80 % or truncated', F['tileW'], '#fdb863'), ('J tiles: < 65 % (background)', F['tileJ'], '#bdbdbd'),
                                                                     ('no tile', F['notile'], '#636363')]),
        ('definitions: tiles >= 80 %\nby class support', [('supported, complex families', F['good_complex'], '#2b5c8a'), ('supported,\nsimple repeats', F['good_simple'], '#80b1d3'), ('unsupported classes\n(< 8 good copies)', F['good_unsup'], '#b2182b')]),
        ('56  C tiles vs HMM runs\n(posterior 0.95, >= 4 C)', [('C tiles inside runs', F['C_in_h95'], '#2b5c8a'), ('C tiles outside runs', F['C_out_h95'], '#b2182b')]),
        ('val56  HMM runs (0.95)\nvs sequence check q0.9', [('validated', F['val'], '#2b5c8a'), ('failed', F['val_drop'], '#b2182b'), ('posterior 0.5-0.95 only', F['h50'] - F['h95'] if F['h50'] > F['h95'] else 0, '#e08214')]),
        ('59  catalogue runs\nby label of record', [('satellite, unit >= 100 bp', F.get('cat_satellite|satellite', 0), '#2b5c8a'), ('satellite, unit < 100 bp (mini):\nnot in satellite Mb, never candidate centromeric', F.get('cat_satellite|mini', 0), '#80b1d3'),
                                                     ('gene arrays:\ncentromere flags na', F.get('cat_gene_array', 0), '#c51b7d'), ('unresolved', F.get('cat_unresolved', 0), '#8c6d31')]),
        ('recovered layer (this audit)\nbp not in the catalogue', [(RNAME[k].replace(' (', '\n(').replace(', ', ',\n'), int(RS[k]['bp_not_in_catalogue']), RCOL[k]) for k in ('gene_cluster', 'long_period_repeat', 'residual_tandem', 'gene_array_candidate', 'unsupported_periodic', 'orphan_stretch') if k in RS]),
    ]
    DARK = ('#2b5c8a', '#b2182b', '#636363', '#c51b7d', '#762a83', '#4575b4', '#d73027', '#8c6d31', '#1a9850')
    fig, ax = plt.subplots(figsize=(11.69, 8.27)); n = len(levels); mx = max(sum(v for _, v, _ in segs) for _, segs in levels)
    for i, (nm, segs) in enumerate(levels):
        y = n - 1 - i; x = 0; tot = sum(v for _, v, _ in segs)
        scale = 1.0 if i < 6 else mx * 0.5 / max(1, tot)          # the recovered layer is small: drawn on its own scale (stated)
        narrow = []
        for j, (lab, v, col) in enumerate(segs):
            w = v * scale / 1e6; ax.barh(y, w, left=x, height=0.34, color=col, edgecolor='white', linewidth=0.8)
            if w > 0.17 * mx / 1e6: ax.text(x + w / 2, y, f'{lab}\n{v / 1e6:.2f} Mb', ha='center', va='center', fontsize=6.8, color='white' if col in DARK else 'black')
            else: narrow.append((x + w / 2, lab.replace('\n', ' '), v, col))
            x += w
        lx = -1e9
        for k_, (xc, lab, v, col) in enumerate(narrow):
            lx = max(xc + 0.012 * mx / 1e6, lx + 0.045 * mx / 1e6); yt = y + 0.24 + 0.105 * (len(narrow) - 1 - k_)
            ax.annotate(f'{lab}: {v / 1e6:.2f} Mb', (xc, y + 0.17), (lx, yt), fontsize=6.3, color=col if col != '#bdbdbd' else '#666666', ha='left', va='bottom', arrowprops=dict(arrowstyle='-', color=col, lw=0.6))
        ax.text(-0.012 * mx / 1e6, y, nm, ha='right', va='center', fontsize=8, fontweight='bold')
        ax.text(x + 0.008 * mx / 1e6, y - 0.10, f'total {tot / 1e6:.2f} Mb' + ('' if i < 6 else f'  (own scale: bar x{scale:.0f})'), ha='left', va='center', fontsize=6.5, color='#444444')
    ax.set_ylim(-0.6, n - 0.2); ax.set_xlim(0, mx / 1e6 * 1.13); ax.set_yticks([]); ax.set_xlabel('Mb of genome sequence (union bp; rows 1-6 on one scale)')
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    gname = 'C. gariepinus haplotype (Gar)' if G == 'Gar' else 'C. macrocephalus haplotype (Mac)'
    fig.suptitle(f'SatChain v4.8: where sequence leaves the pipeline, level by level: {gname}', x=0.02, ha='left', fontsize=12, fontweight='bold')
    fig.text(0.02, 0.925, 'Each row is one level; dark blue = carried to the next level, other colours = dropped, set apart or relabelled there (rule and code line: loss_ledger_' + G + '.tsv). Genome ' + f"{F['genome'] / 1e6:.0f} Mb.", fontsize=8)
    fig.text(0.02, 0.012, 'Provenance: ' + PROV + '; code/loss_crosstab.py, loss_ledger.py, loss_recover.py, loss_figures.py', fontsize=6, color='#555555')
    fig.subplots_adjust(left=0.21, right=0.97, top=0.9, bottom=0.08)
    fig.savefig(f'{AUD}/loss_flow_{G}.pdf'); fig.savefig(f'{AUD}/loss_flow_{G}.png', dpi=450); print('flow', G)
    sys.exit()

# ---------------- gallery
Lr = pickle.load(open(f'{WORK}/layers_{G}.pkl', 'rb')); FA_ = fai(G); A = a02(G); T = load_tiles(G)
cf = {r['array_id'] + '|' + r['monomer_class']: r for r in rd(f'{V}/denovo_final_2026-11-17/{G}/classes_families.tsv')}
names = T['cls_names']; fl_ = [cf[k]['family'] if k in cf else 'unsupported' for k in names]; FN = ['unsupported'] + sorted(set(fl_) - {'unsupported'}); fi_ = {f: i for i, f in enumerate(FN)}
cls_fam = np.array([fi_[f] for f in fl_], np.int32); chl = list(FA_); ci_ = {c: i for i, c in enumerate(chl)}
tchrom = np.array([ci_[A[a][0]] for a in T['arr_ids']], np.int16)[T['arr']]; good = T['ident'] >= 80; tfam = cls_fam[T['cls']]
T = {'start': T['start'], 'end': T['end']}; del cf, fl_, names
import gc; gc.collect()
idx, glen = gene_tracks(G)
genes = {'5S rRNA': idx.get('5S_rRNA', {}), 'tRNA': idx.get('tRNA', {}), 'miR-430': idx.get('miR-430', {})}
sn = collections.defaultdict(list)
for k, d in idx.items():
    if k.startswith('snRNA'):
        for c, v in d.items(): sn[c] += v
genes['snRNA'] = {c: union(v) for c, v in sn.items()}
REC = collections.defaultdict(lambda: collections.defaultdict(list))
for r in rd(f'{AUD}/recovered_layer_{G}.tsv'): REC[r['layer']][r['chrom']].append([int(r['start0']), int(r['end'])])
FAMC = ['#1f77b4', '#d62728', '#2ca02c', '#9467bd', '#ff7f0e', '#17becf']


def clip(iv, x0, x1, minw):
    if not iv: return []
    st = [x[0] for x in iv]; i = max(0, bisect.bisect_left(st, x0) - 1); out = []
    while i < len(iv) and iv[i][0] < x1:
        s, e = iv[i]; i += 1
        if e <= x0: continue
        s = max(s, x0); e = min(e, x1); e = max(e, s + minw)
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return [(a_ / 1e6, (b_ - a_) / 1e6) for a_, b_ in out]


def page(pdf, c, x0, x1, title, sub, png=None, mark=None):
    fig = plt.figure(figsize=(11.69, 8.27)); ax = fig.add_axes([0.20, 0.09, 0.56, 0.78]); minw = (x1 - x0) / 1400
    mi = np.where((tchrom == ci_[c]) & good & (T['start'] < x1) & (T['end'] > x0) & (tfam != 0))[0]; tf = tfam[mi]; ts = T['start'][mi]; te = T['end'][mi]
    fbv = np.bincount(tf, weights=(te - ts), minlength=len(FN)); topi = [int(i_) for i_ in np.argsort(-fbv)[:5] if fbv[i_] > 0]; topf = [FN[i_] for i_ in topi]
    famiv = {FN[i_]: union(zip(ts[tf == i_].tolist(), te[tf == i_].tolist())) for i_ in topi}
    oth = ~np.isin(tf, topi); famiv['other families'] = union(zip(ts[oth].tolist(), te[oth].tolist()))
    rows = [('58 tandem signal\n(label-free, p99.9)', [('58 candidate region', Lr['tand999'].get(c, []), '#7a7a7a')]),
            ('02 candidate intervals', [('existing 02 interval', Lr['i02e'].get(c, []), '#9e9ac8'), ('new 58c interval', Lr['i02n'].get(c, []), '#54278f')]),
            ('03 tiles, J', [('J: identity < 65 %', Lr['tJ'].get(c, []), '#bdbdbd')]),
            ('03 tiles, W', [('W: 65-80 % or truncated', Lr['tW'].get(c, []), '#fdb863')]),
            ('03 tiles, C', [('C: complete, >= 80 %', Lr['tC'].get(c, []), '#1b7837')]),
            ('definitions: tiles >= 80 %\nby class support', [('supported, complex family', Lr['sup_complex'].get(c, []), '#2b5c8a'), ('supported, simple repeat', Lr['sup_simple'].get(c, []), '#80b1d3'), ('unsupported class', Lr['unsup_good'].get(c, []), '#b2182b')]),
            ('families (tiles >= 80 %,\ntop 5 in this window)', [(f_, famiv[f_], FAMC[i]) for i, f_ in enumerate(topf)] + [('other families', famiv['other families'], '#999999')]),
            ('56 HMM runs', [('posterior >= 0.5', Lr['h50'].get(c, []), '#a6bddb'), ('posterior >= 0.95', Lr['h95'].get(c, []), '#045a8d')]),
            ('dropped runs', [('failed val56 (q0.9)', Lr['drop_val'].get(c, []), '#e31a1c'), ('dropped by 59 (overlap)', Lr['drop59'].get(c, []), '#000000')]),
            ('59 catalogue runs', [('satellite, unit >= 100 bp', Lr.get('cat_sat', {}).get(c, []), '#08306b'), ('satellite, unit < 100 bp', Lr.get('cat_mini', {}).get(c, []), '#6baed6'), ('gene array', Lr.get('cat_gene', {}).get(c, []), '#c51b7d'),
                                   ('unresolved', Lr.get('cat_unres', {}).get(c, []), '#8c6d31')]),
            ('annotated genes', [('5S rRNA', genes['5S rRNA'].get(c, []), '#c51b7d'), ('tRNA', genes['tRNA'].get(c, []), '#4d9221'), ('snRNA (U1-U6)', genes['snRNA'].get(c, []), '#e08214'), ('miR-430', genes['miR-430'].get(c, []), '#542788')]),
            ('RECOVERED layer\n(this audit)', [(RNAME[k], union(REC[k].get(c, [])), RCOL[k]) for k in RCOL])]
    wt = [max(1.0, len(segs) / 2.6) for _, segs in rows]; n = sum(wt); top_ = n
    for i, (nm, segs) in enumerate(rows):
        H = wt[i]; y = top_ - H / 2; top_ -= H; h = 0.82 * H / len(segs) if len(segs) > 1 else 0.6
        ax.axhspan(y - 0.5 * H + 0.04, y + 0.5 * H - 0.04, color='#f6f6f6' if i % 2 == 0 else 'white', zorder=0)
        for j, (lab, iv, col) in enumerate(segs):
            yy = y + 0.41 * H - (j + 1) * h if len(segs) > 1 else y - 0.3
            bars = clip(iv, x0, x1, minw)
            if bars: ax.broken_barh(bars, (yy, h * 0.92), facecolors=col, edgecolor='none', rasterized=True, zorder=2)
            nb = sum(min(e, x1) - max(s, x0) for s, e in iv if e > x0 and s < x1)
            ax.text(1.012, yy + h * 0.46, f'{lab}  ({nb / 1e3:,.0f} kb)', transform=ax.get_yaxis_transform(), fontsize=6.6, color=col if col != '#bdbdbd' else '#7a7a7a', va='center', ha='left', clip_on=False)
        ax.text(-0.012, y, nm, transform=ax.get_yaxis_transform(), fontsize=7.6, fontweight='bold', va='center', ha='right')
    for s, e in Lr['cen31'].get(c, []):
        if e > x0 and s < x1:
            ax.axvspan(max(s, x0) / 1e6, min(e, x1) / 1e6, color='#ffd92f', alpha=0.25, zorder=1); ax.text((max(s, x0) + min(e, x1)) / 2e6, n + 0.05, 'candidate centromere interval (step 31)', fontsize=6.5, ha='center', va='bottom', color='#8a6d00')
    if mark:
        for xm in mark: ax.axvline(xm / 1e6, color='#d73027', lw=0.7, ls=(0, (4, 3)), zorder=3)
        ax.text((mark[0] + mark[1]) / 2e6, n + 0.32, 'item (between the dashed red lines)', fontsize=6.5, ha='center', va='bottom', color='#d73027')
    ax.set_xlim(x0 / 1e6, x1 / 1e6); ax.set_ylim(-0.15, n + 0.7); ax.set_yticks([]); ax.set_xlabel(f'{c} position (Mb)')
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    fig.text(0.02, 0.955, title, fontsize=12.5, fontweight='bold'); fig.text(0.02, 0.925, sub, fontsize=8)
    fig.text(0.02, 0.012, 'Provenance: ' + PROV + '; code/loss_figures.py. Bars narrower than 1 / 1,400 of the window are widened to stay visible; kb = bp of the row in this window.', fontsize=5.8, color='#555555')
    pdf.savefig(fig, dpi=200)
    if png: fig.savefig(png, dpi=450)
    plt.close(fig); gc.collect()


chroms = [c for c in FA_ if 'LG' in c]
with PdfPages(f'{AUD}/loss_gallery_{G}_chromosomes.pdf') as pdf:
    for i, c in enumerate(chroms):
        L = FA_[c][0]
        page(pdf, c, 0, L, f'{G}  {c}: every pipeline level on one chromosome ({L / 1e6:.1f} Mb)',
             'Read down a column: a place that has bars in the upper rows (tandem signal, C tiles, supported classes) and none in "59 catalogue runs" is where signal dropped out; the last row is what the audit recovers.',
             png=f'{AUD}/gallery_png/{G}_{c}.png' if i == 0 else None)
    d = pdf.infodict(); d['Title'] = f'SatChain v4.8 pipeline loss audit gallery {G}: chromosomes'; d['Subject'] = PROV
top = list(rd(f'{AUD}/top20_recoverable_{G}.tsv'))
with PdfPages(f'{AUD}/loss_gallery_{G}_top20.pdf') as pdf:
    for k, r in enumerate(top, 1):
        s, e = int(r['start0']), int(r['end']); pad = max(int(0.35 * (e - s)), 3000); x0 = max(0, s - pad); x1 = min(FA_[r['chrom']][0], e + pad)
        page(pdf, r['chrom'], x0, x1, f"{G} top recoverable item {k}: {RNAME[r['layer']]}: {r['proposed_label']}",
             f"{r['chrom']}:{s:,}-{e:,} ({e - s:,} bp). Lost at: {r['lost_at']}. Evidence: {r['evidence'][:150]}", png=f"{AUD}/gallery_png/{G}_top{k:02d}.png" if k in (1, 5, 9, 12, 15) else None, mark=(s, e))
    d = pdf.infodict(); d['Title'] = f'SatChain v4.8 pipeline loss audit gallery {G}: top 20 recoverable items'; d['Subject'] = PROV
print('gallery', G, len(chroms), 'chromosome pages +', len(top), 'zoom pages')
