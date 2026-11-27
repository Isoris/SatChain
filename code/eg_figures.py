"""eg_figures.py (2026-11-22): Figure A (genome-wide E map + per-family summary) and Figure B (SAT-E association graph, controls).
EXPLORATORY (v4 catalogue). Inputs = RESULTS tables of eg_build.py / eg_graph.py. Output: FIGURES_E_genome_map_graph_2026-11-22.pdf
and one PNG per page (450 dpi) in png/. Style after code/pilot_figure.py (house palette, text 10-14 pt, provenance line).
usage: python -I eg_figures.py (no arguments)"""
import sys, os, collections, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eg_common import *
import numpy as np
plt = setup_plot()
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch, Rectangle
from matplotlib.lines import Line2D

PNG = f'{LANE}/png'; os.makedirs(PNG, exist_ok=True)
PDF = f'{LANE}/FIGURES_E_genome_map_graph_2026-11-22.pdf'
DPI = 450; W = 10.0; HP = 13.0
FS = dict(title=14, label=12, tick=10.5, text=10.5)
T = read_tsv(f'{RES}/E_GENOME_TABLE_2026-11-22.tsv')
FAM = read_tsv(f'{RES}/E_family_summary.tsv')
EF = read_tsv(f'{RES}/graph_edges_SATfamily_E.tsv')
NEG = read_tsv(f'{RES}/controls_NEG_permutation_values.tsv')
POS = read_tsv(f'{RES}/controls_POS_planted.tsv')
SIZES = read_tsv(f'{RES}/graph_sizes.tsv')
ARR = read_tsv(f'{RES}/SAT_arrays_v49_spans.tsv')
famd = {f['E_family']: f for f in FAM}

# ---------- coloured families: per species top informative (not motif_like) element families by supported copies, plus the MSA-pilot
# families of the Mac_SAT01513 figures (E1 = Mac_AC_E71 keeps the orange-red of the existing profiles, E3/E5/E6 = Mac_AC_E90 the green).
FIXED = {'Mac_AC_E71': '#C2410C', 'Mac_AC_E90': '#2E8B57'}
PAL = ['#4E79A7', '#B07AA1', '#EDC948', '#76B7B2', '#9C755F', '#FF9DA7', '#1F4E79', '#D37295', '#8CD17D', '#F28E2B', '#86BCB6', '#8C6D31']
COL, NPER = dict(FIXED), 6
can = lambda s: min(s, rc(s))
for G in GENOMES:
    x = sorted([f for f in FAM if f['species'] == G and f['E_status'] == 'element' and f['model_confidence'] != 'motif_like'],
               key=lambda f: -int(f['supported_copies']))
    chosen = [f['E_family'] for f in x if f['E_family'] in FIXED]
    for f in x:
        if len(chosen) >= NPER: break
        if f['E_family'] not in chosen: chosen.append(f['E_family'])
    for f in chosen:
        if f not in COL: COL[f] = PAL[len([c for c in COL if c not in FIXED])]
# same colour for the same reference sequence (either strand) in the other species
byseq = collections.defaultdict(list)
for f in FAM:
    if f['E_status'] == 'element' and f['E_reference']: byseq[can(f['E_reference'])].append(f['E_family'])
SHARED = {}
for k, fs in byseq.items():
    c = [f for f in fs if f in COL]
    for f in fs:
        if c and f not in COL: COL[f] = COL[c[0]]; SHARED[f] = c[0]
MOTIF_COL, OTHER_COL, ARR_COL, ARR0_COL, LG_COL = '#9DB4C0', '#8A8A8A', '#4A4A4A', '#C4C4C4', '#E8E8E8'
STAMPTXT = 'EXPLORATORY - v4 catalogue, pending v4.9b + validated models'


def stamp(fig, prov):
    fig.text(0.5, 0.988, STAMPTXT, ha='center', va='top', fontsize=10, color='#B22222', fontweight='bold')
    fig.text(0.98, 0.006, prov, fontsize=7.5, color='#555555', ha='right', va='bottom')


def short(f):
    return f.split('_', 1)[1]          # Mac_AC_E71 -> AC_E71


pages = []


def save(fig, name):
    fig.savefig(f'{PNG}/{name}.png', dpi=DPI); pdf.savefig(fig); plt.close(fig); pages.append(name)


pdf = PdfPages(PDF)
# ================= Figure A: genome-wide map, one page per species
for pi, G in enumerate(GENOMES):
    lens = [(l.split(TAB)[0], int(l.split(TAB)[1])) for l in open(FAI.format(G=G)) if '_LG' in l.split(TAB)[0]]
    TG = [t for t in T if t['species'] == G]
    here = [f for f in COL if any(t['E_family'] == f for t in TG)]
    here.sort(key=lambda f: -int(famd[f]['supported_copies']))
    withE = {t['SAT_array'] for t in TG}
    fig = plt.figure(figsize=(W, HP))
    fig.text(0.03, 0.965, f'A{pi + 1}  E copies along the chromosomes', fontsize=FS['title'] + 1, fontweight='bold', va='center')
    fig.text(0.03, 0.945, sp_it(G) + f'  ({G}; {len(TG):,} E copies, {sum(1 for t in TG if t["supported"] == "yes"):,} with identity >= 80 %)',
             fontsize=FS['label'], va='center')
    ax = fig.add_axes([0.085, 0.2, 0.62, 0.715])
    gx = fig.add_axes([0.725, 0.2, 0.26, 0.715])
    n = len(lens); maxL = max(L for c, L in lens) / 1e6
    grid = np.zeros((n, len(here)), dtype=int)
    for i, (c, L) in enumerate(lens):
        y = i
        ax.add_patch(Rectangle((0, y - 0.09), L / 1e6, 0.18, color=LG_COL, lw=0, zorder=1))
        for a in ARR:
            if a['species'] == G and a['LG'] == c:
                s0, e0 = int(a['start0']) / 1e6, int(a['end']) / 1e6
                ax.add_patch(Rectangle((s0, y - 0.09), max(e0 - s0, 0.08), 0.18, color=ARR_COL if a['SAT_array'] in withE else ARR0_COL, lw=0, zorder=2 if a['SAT_array'] in withE else 1.5))
        rows = [t for t in TG if t['LG'] == c]
        other = [int(t['E_start']) / 1e6 for t in rows if t['E_family'] not in COL and t['model_confidence'] != 'motif_like']
        mot = [int(t['E_start']) / 1e6 for t in rows if t['E_family'] not in COL and t['model_confidence'] == 'motif_like']
        ax.vlines(other, y + 0.12, y + 0.27, color=OTHER_COL, lw=0.5, zorder=3)
        ax.vlines(mot, y + 0.12, y + 0.27, color=MOTIF_COL, lw=0.5, zorder=3)
        for j, f in enumerate(here):                       # most copies first, rarest drawn last (on top)
            xs = [int(t['E_start']) / 1e6 for t in rows if t['E_family'] == f and t['supported'] == 'yes']
            grid[i, j] = len(xs)
            if xs: ax.vlines(xs, y - 0.42, y - 0.12, color=COL[f], lw=1.0, zorder=4 + j)
    ax.set_ylim(n - 0.4, -0.7); ax.set_xlim(-0.3, maxL + 0.5)
    ax.set_yticks(range(n)); ax.set_yticklabels([c.split('_')[-1] for c, L in lens], fontsize=FS['tick'])
    ax.tick_params(axis='y', length=0); ax.spines['left'].set_visible(False)
    ax.set_xlabel('position on the chromosome (Mb)', fontsize=FS['label']); ax.tick_params(axis='x', labelsize=FS['tick'])
    ax.xaxis.set_major_locator(plt.MultipleLocator(10))
    # count grid: supported copies per chromosome and coloured family
    gx.set_xlim(-0.5, len(here) - 0.5); gx.set_ylim(n - 0.4, -0.7); gx.axis('off')
    for j, f in enumerate(here):
        gx.text(j, -0.75, short(f).replace('_', ' '), rotation=90, ha='center', va='bottom', fontsize=FS['tick'] - 0.5, color=COL[f], fontweight='bold')
        mx = max(1, grid[:, j].max())
        for i in range(n):
            v = grid[i, j]
            if v:
                gx.add_patch(Rectangle((j - 0.45, i - 0.4), 0.9, 0.8, color=COL[f], alpha=0.25 + 0.75 * math.log10(v + 1) / math.log10(mx + 1), lw=0))
                gx.text(j, i, str(v), ha='center', va='center', fontsize=FS['tick'] - 2, color='black')
            else:
                gx.text(j, i, '.', ha='center', va='center', fontsize=FS['tick'] - 2, color='#AAAAAA')
    fig.text(0.855, 0.185, 'supported copies per chromosome\n(identity >= 80 %; shade = log copies)', ha='center', va='top', fontsize=FS['text'] - 1.5)
    h = []
    for f in here:
        r = famd[f]; extra = f'; same sequence as {short(SHARED[f])}' if f in SHARED else ''
        h.append(Patch(color=COL[f], label=f"{short(f)}  {r['E_reference'][:22]}{'...' if len(r['E_reference']) > 22 else ''}  ({r['supported_copies']}{extra})"))
    h += [Patch(color=OTHER_COL, label='other E families (ticks below the bar)'), Patch(color=MOTIF_COL, label='motif-like E families (ticks below the bar)'),
          Patch(color=ARR_COL, label='v4.9 satellite array with E copies'), Patch(color=ARR0_COL, label='v4.9 satellite array without E copies'),
          Patch(color=LG_COL, label='chromosome')]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.03, 0.012), ncol=2, fontsize=FS['text'] - 1, frameon=False,
               title='coloured ticks above each bar = E family (reference sequence, supported copies)', title_fontsize=FS['text'],
               alignment='left', columnspacing=1.2, handlelength=1.2)
    stamp(fig, 'RESULTS/E_GENOME_TABLE_2026-11-22.tsv (compounds_v4 E copies; cat59 arrays); code/eg_figures.py; 2026-11-22')
    save(fig, f'A{pi + 1}_E_map_{G}')

# ================= Figure A: per-family summary (top 25 element families per species)
CLS = {'restricted': '#E15759', 'dispersed': '#4E79A7', 'few_copies': '#BAB0AC'}
CLSN = {'restricted': 'restricted: copies on <= 2 chromosomes', 'dispersed': 'dispersed: copies on >= 3 chromosomes',
        'few_copies': 'few copies: < 6 supported copies'}
for pi, G in enumerate(GENOMES):
    x = sorted([f for f in FAM if f['species'] == G and f['E_status'] == 'element'], key=lambda f: -int(f['supported_copies']))
    top = x[:25]
    fig = plt.figure(figsize=(W, HP))
    fig.text(0.03, 0.965, f'A{pi + 3}  Per-family summary', fontsize=FS['title'] + 1, fontweight='bold', va='center')
    cc = collections.Counter(f['distribution_class'] for f in x)
    cci = collections.Counter(f['distribution_class'] for f in x if f['model_confidence'] != 'motif_like')
    fig.text(0.03, 0.945, sp_it(G) + f'  - {len(x)} E families above chance: ' + ', '.join(f'{k.replace("_", " ")} {cc[k]}' for k in ('restricted', 'dispersed', 'few_copies'))
             + '  (not motif-like: ' + ', '.join(f'{cci[k]}' for k in ('restricted', 'dispersed', 'few_copies')) + ')', fontsize=FS['text'], va='center')
    cols = [('supported_copies', 'supported copies', True), ('arrays_2plus_supported', 'arrays\n(>= 2 copies)', False), ('LGs_2plus_supported', 'chromosomes\n(>= 2 copies)', False)]
    lefts = [0.43, 0.63, 0.81]; wds = [0.17, 0.15, 0.15]
    yy = np.arange(len(top))
    lab = fig.add_axes([0.02, 0.14, 0.40, 0.75]); lab.axis('off'); lab.set_ylim(len(top) - 0.5, -0.5); lab.set_xlim(0, 1)
    for i, f in enumerate(top):
        ml = f['model_confidence']
        tag = {'motif_like': '  [motif-like]', 'pilot_core': '  [pilot core]', 'validated_v1': '  [validated]'}.get(ml, '')
        lab.text(0.0, i, short(f['E_family']), fontsize=FS['text'], va='center', fontweight='bold', color=COL.get(f['E_family'], '#222222'))
        lab.text(0.30, i, f['E_reference'][:24] + ('...' if len(f['E_reference']) > 24 else '') + tag, fontsize=FS['text'] - 1.5, va='center', family='Consolas')
    for (k, t, logx), l0, w0 in zip(cols, lefts, wds):
        ax = fig.add_axes([l0, 0.14, w0, 0.75])
        v = [int(f[k]) for f in top]
        for i, f in enumerate(top):
            ml = f['model_confidence'] == 'motif_like'
            ax.barh(i, v[i], color=CLS[f['distribution_class']], height=0.7, hatch='///' if ml else None, edgecolor='white' if ml else None, lw=0)
            ax.text(v[i], i, f' {v[i]}', va='center', fontsize=FS['text'] - 1.5)
        ax.set_ylim(len(top) - 0.5, -0.5); ax.set_yticks([])
        if logx: ax.set_xscale('log'); ax.set_xlim(10, max(v) * 4)
        else: ax.set_xlim(0, max(v) * 1.3 if max(v) else 1)
        ax.set_title(t, fontsize=FS['label'], fontweight='bold'); ax.tick_params(axis='x', labelsize=FS['tick'])
    h = [Patch(color=CLS[k], label=CLSN[k]) for k in ('restricted', 'dispersed', 'few_copies')] + [Patch(facecolor='#999999', hatch='///', edgecolor='white', label='hatched = motif-like E family')]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.03, 0.02), ncol=2, fontsize=FS['text'], frameon=False)
    fig.text(0.03, 0.088, '25 E families with most supported copies (identity >= 80 %); name colour = colour on the map page; full list RESULTS/E_family_summary.tsv',
             fontsize=FS['text'] - 1.5, color='#333333')
    stamp(fig, 'RESULTS/E_family_summary.tsv; code/eg_figures.py; 2026-11-22')
    save(fig, f'A{pi + 3}_family_summary_{G}')

# ================= Figure B: family-level bipartite graph (main view)
SEQPAL = ['#4E79A7', '#F28E2B', '#59A14F', '#B07AA1', '#76B7B2', '#EDC948', '#9C755F', '#FF9DA7']
NSHOW = 40
for pi, G in enumerate(GENOMES):
    E = [e for e in EF if e['species'] == G]
    tot_e = collections.Counter();
    for e in E: tot_e[e['E_family']] += int(e['weight_supported_copies'])
    showE = [f for f, _ in tot_e.most_common(NSHOW)]
    sats = collections.Counter()
    for e in E: sats[e['SAT_node']] += int(e['weight_supported_copies'])
    seqc = {e['SAT_node']: e['SAT_seq_cluster'] for e in E}
    S = sorted(sats, key=lambda s: (seqc[s] == 'none', seqc[s], -sats[s]))
    ys = {s: i * (NSHOW - 1) / max(1, len(S) - 1) for i, s in enumerate(S)}
    bary = {}
    for f in showE:
        ws = [(ys[e['SAT_node']], int(e['weight_supported_copies'])) for e in E if e['E_family'] == f]
        bary[f] = sum(a * b for a, b in ws) / sum(b for a, b in ws)
    showE.sort(key=lambda f: bary[f]); ye = {f: i for i, f in enumerate(showE)}
    seqs = sorted({seqc[s] for s in S}, key=lambda s: (s == 'none', s)); sc = {s: (SEQPAL[i % len(SEQPAL)] if s != 'none' else '#3B6E6E') for i, s in enumerate(seqs)}
    fig = plt.figure(figsize=(W, HP))
    fig.text(0.03, 0.965, f'B{pi + 1}  SAT family - E family graph', fontsize=FS['title'] + 1, fontweight='bold', va='center')
    sz = next(r for r in SIZES if r['species'] == G and r['level'] == 'family')
    fig.text(0.03, 0.945, sp_it(G) + f"  - all: {sz['SAT_nodes']} SAT + {sz['E_nodes']} E nodes, {sz['edges']} edges ({sz['edges_motif_like']} motif-like);"
             f" without motif-like: {sz['SAT_nodes_informative']} + {sz['E_nodes_informative']} nodes, {sz['edges_informative']} edges", fontsize=FS['text'], va='center')
    ax = fig.add_axes([0.25, 0.14, 0.47, 0.78]); ax.axis('off')
    ax.set_xlim(0, 1); ax.set_ylim(NSHOW - 0.5, -0.8)
    maxw = max(int(e['weight_supported_copies']) for e in E)
    hidden = 0
    for e in sorted(E, key=lambda e: e['motif_like_edge'] == 'no'):
        if e['E_family'] not in ye: hidden += 1; continue
        w = int(e['weight_supported_copies']); lw = 0.4 + 3.2 * math.log10(w) / math.log10(maxw)
        if e['motif_like_edge'] == 'yes': ax.plot([0.03, 0.97], [ys[e['SAT_node']], ye[e['E_family']]], color='#B8B8B8', lw=max(0.5, lw * 0.5), ls=(0, (3, 2)), zorder=1)
        else: ax.plot([0.03, 0.97], [ys[e['SAT_node']], ye[e['E_family']]], color=sc[seqc[e['SAT_node']]], lw=lw, alpha=0.55, zorder=2)
    for s in S:
        ax.scatter([0.03], [ys[s]], s=40 + 260 * math.sqrt(sats[s] / max(sats.values())), color=sc[seqc[s]], zorder=3, edgecolors='white')
        fig.text(0.245, 0.14 + 0.78 * (NSHOW - 0.5 - ys[s]) / (NSHOW - 0.5 + 0.8), s, ha='right', va='center', fontsize=FS['text'])
    for f in showE:
        ml = famd[f]['model_confidence'] == 'motif_like'
        ax.scatter([0.97], [ye[f]], s=55, marker='s', color=COL.get(f, MOTIF_COL if ml else '#444444'), zorder=3, edgecolors='white')
        fig.text(0.725, 0.14 + 0.78 * (NSHOW - 0.5 - ye[f]) / (NSHOW - 0.5 + 0.8),
                 f"{short(f)}  {famd[f]['E_reference'][:14]}{'..' if len(famd[f]['E_reference']) > 14 else ''}{'  (motif-like)' if ml else ''}",
                 ha='left', va='center', fontsize=FS['text'] - 1, color='#222222')
    ax.text(0.03, -0.75, 'SAT families', ha='center', fontsize=FS['label'], fontweight='bold')
    ax.text(0.97, -0.75, f'E families ({NSHOW} largest)', ha='center', fontsize=FS['label'], fontweight='bold')
    h = [Line2D([], [], color=sc[s], lw=3, marker='o', ms=8, label=f'SAT sequence family {s}' if s != 'none' else 'SAT family without sequence family') for s in seqs]
    h += [Line2D([], [], color='#A8A8A8', lw=2, ls=(0, (3, 2)), label='edge from a motif-like E family'),
          Line2D([], [], color='#444444', marker='s', ls='', ms=8, label='E family (coloured = map colour)'),
          Line2D([], [], color=MOTIF_COL, marker='s', ls='', ms=8, label='motif-like E family')]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.02, 0.005), ncol=3, fontsize=FS['text'] - 1.5, frameon=False, columnspacing=1.0, handlelength=1.8)
    fig.text(0.03, 0.118, va='top', s= f'edge = E family with >= 2 supported copies (identity >= 80 %) in runs of that SAT family; width = log copies;\n'
             f'{hidden} edges to smaller E families not drawn (RESULTS/graph_edges_SATfamily_E.tsv). Edges show E-family occurrence only.\n'
             'SAT node colour = cat59 sequence family (its own graph is not merged here).', fontsize=FS['text'] - 2, color='#333333')
    stamp(fig, 'RESULTS/graph_edges_SATfamily_E.tsv; code/eg_figures.py; 2026-11-22')
    save(fig, f'B{pi + 1}_SATfamily_E_graph_{G}')

# ================= Figure B: graph sizes + controls
fig = plt.figure(figsize=(W, HP))
fig.text(0.03, 0.965, 'B3  Array graphs: size, NEG- and POS- controls', fontsize=FS['title'] + 1, fontweight='bold', va='center')
fig.text(0.03, 0.945, 'array graphs = arrays linked by shared E families (composition) or shared ordered E pairs (order)', fontsize=FS['text'], va='center')
gs = fig.add_gridspec(3, 2, left=0.1, right=0.97, top=0.9, bottom=0.15, hspace=0.75, wspace=0.35)
for k, G in enumerate(GENOMES):
    ax = fig.add_subplot(gs[0, k])
    levels = [('array', 'SAT array - E\nedges'), ('array-array composition', 'shared E\narray pairs'), ('array-array order', 'shared ordered\npair array pairs')]
    vals_all, vals_inf = [], []
    for lv, _ in levels:
        if lv == 'array':
            r = next(r for r in SIZES if r['species'] == G and r['level'] == 'array'); vals_all.append(int(r['edges'])); vals_inf.append(int(r['edges_informative']))
        else:
            vals_all.append(int(next(r for r in SIZES if r['species'] == G and r['level'] == f'{lv} (all)')['edges']))
            vals_inf.append(int(next(r for r in SIZES if r['species'] == G and r['level'] == f'{lv} (informative)')['edges']))
    x = np.arange(len(levels))
    ax.bar(x - 0.2, vals_all, 0.38, color='#A8A8A8'); ax.bar(x + 0.2, vals_inf, 0.38, color='#4E79A7')
    for i in range(len(levels)):
        ax.text(x[i] - 0.2, vals_all[i], f'{vals_all[i]:,}', ha='center', va='bottom', fontsize=FS['text'] - 2.5, rotation=90)
        ax.text(x[i] + 0.2, vals_inf[i], f'{vals_inf[i]:,}', ha='center', va='bottom', fontsize=FS['text'] - 2.5, rotation=90)
    ax.set_yscale('log'); ax.set_ylim(100, max(vals_all) * 40)
    ax.set_xticks(x); ax.set_xticklabels([l for _, l in levels], fontsize=FS['tick'] - 1)
    ax.set_title(sp_it(G) + ': edges', fontsize=FS['label'], loc='left'); ax.tick_params(axis='y', labelsize=FS['tick'])
    # NEG violins
    bx = fig.add_subplot(gs[1, k])
    groups = [('all', 'NEG-permuted'), ('all', 'NEG-permuted-within-motif'), ('informative', 'NEG-permuted'), ('informative', 'NEG-permuted-within-motif')]
    data, obs = [], []
    for fv, cn in groups:
        r = [n for n in NEG if n['species'] == G and n['families'] == fv and n['control'] == cn]
        data.append([int(n['shared_pairs']) / 1e3 for n in r]); obs.append(int(r[0]['observed']) / 1e3)
    vp = bx.violinplot(data, positions=range(4), showmedians=True, widths=0.7)
    for b in vp['bodies']: b.set_facecolor('#BAB0AC'); b.set_alpha(0.85)
    for kk in ('cmedians', 'cmins', 'cmaxes', 'cbars'): vp[kk].set_color('#555555'); vp[kk].set_linewidth(0.8)
    bx.plot(range(4), obs, 'o', color='#E15759', ms=9, zorder=4)
    bx.set_xticks(range(4)); bx.set_xticklabels(['NEG-permuted\nall E', 'NEG-within-\nmotif, all E', 'NEG-permuted\nnot motif-like', 'NEG-within-\nmotif, not\nmotif-like'], fontsize=FS['tick'] - 1.5)
    bx.set_ylabel('array pairs sharing\nan E family (x1000)', fontsize=FS['label'] - 1); bx.tick_params(axis='y', labelsize=FS['tick'])
    bx.set_title(sp_it(G) + ': observed vs NEG-', fontsize=FS['label'], loc='left')
    lo = min(min(min(d) for d in data), min(obs)); hi = max(max(max(d) for d in data), max(obs)); bx.set_ylim(0, hi * 1.15)
    # POS
    cx = fig.add_subplot(gs[2, k])
    pr = [p for p in POS if p['species'] == G and p['families'] == 'informative']
    labs = {'POS-planted': 'POS-planted\n2 copies', 'POS-planted-3': 'POS-planted\n3 copies', 'POS-planted-order': 'POS-planted\nordered pair'}
    v = [float(p['pairs_recovered_share']) * 100 for p in pr]
    cx.bar(range(len(pr)), v, 0.6, color='#59A14F')
    for i, val in enumerate(v): cx.text(i, val + 2, f'{val:.0f} %', ha='center', fontsize=FS['text'] - 1)
    cx.set_xticks(range(len(pr))); cx.set_xticklabels([labs[p['control']] for p in pr], fontsize=FS['tick'] - 1)
    cx.set_ylim(0, 115); cx.set_ylabel('planted array pairs\nrecovered (%)', fontsize=FS['label'] - 1); cx.tick_params(axis='y', labelsize=FS['tick'])
    cx.set_title(sp_it(G) + ': POS- recovery (20 arrays)', fontsize=FS['label'], loc='left')
h = [Patch(color='#A8A8A8', label='all E families'), Patch(color='#4E79A7', label='motif-like E families excluded'),
     Patch(color='#BAB0AC', label='NEG- 100 label permutations'), Line2D([], [], marker='o', ls='', color='#E15759', ms=9, label='observed'),
     Patch(color='#59A14F', label='POS- planted family, recovered pairs')]
fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.03, 0.06), ncol=3, fontsize=FS['text'] - 0.5, frameon=False)
fig.text(0.03, 0.02, 'NEG-: E labels of supported copies shuffled across arrays (per-array counts and per-family totals kept).\nPOS-: copy identities drawn from real copies, '
         'so a planted array is lost when < 2 copies reach 80 %.\nPanels C / D (not redrawn): extras/ACn_split_check/Mac_SAT01513_compound_profiles.png and Mac_SAT01513_variants_423921.png.',
         fontsize=FS['text'] - 2.5, color='#333333')
stamp(fig, 'RESULTS/graph_sizes.tsv, controls_NEG_permutation_values.tsv, controls_POS_planted.tsv; code/eg_figures.py; 2026-11-22')
save(fig, 'B3_array_graphs_controls')
pdf.close()
print('pages', pages)
write_tsv(f'{RES}/figure_family_colours.tsv', [dict(E_family=f, colour=c, same_sequence_as=SHARED.get(f, '')) for f, c in COL.items()], ['E_family', 'colour', 'same_sequence_as'],
          [f'{STAMP}. Colours of Figure A / B; Mac_AC_E71 (= prototype E1) and Mac_AC_E90 (= prototype E3/E5/E6) keep the Mac_SAT01513 profile colours.'])
