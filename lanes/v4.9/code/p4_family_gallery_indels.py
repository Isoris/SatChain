"""p4_family_gallery_indels.py (2026-11-17, pattern 4): family gallery page that SHOWS LENGTH VARIATION (does not replace
family_gallery.py; new PDFs). One page per family with sampled copies, largest first; names are selectable text.
  centre   rows = sampled copies, columns = ALL positions of the representative PLUS insertion columns (one block per place where a
           called insertion sits, as wide as the longest called insertion there). A base equal to the most common base of its column
           is pale; a different base, and every inserted base, has its base colour; a base of the representative that the copy lacks
           (deletion) is dark; 'nothing inserted here' is white.
  top      indel track: every called event as a bar at its columns, coloured by type, with its name (I<position>+<bp>, D<first>-<bp>)
  left     subfamily, letter, variant bars (as family_gallery.py; colours fixed by name: V1 / L01 / a have the same colour on every page)
  right    length of each copy (bp, bar per row, line = representative), length class (classes of ALL copies, p4_lengths_stream.py), array
  text     events table, unit length by subfamily and letter (all copies), definition check (p4_relate_definitions.py), how to read
Rows are sorted by subfamily, letter, variant, then the large events carried, then copy length.
Every number on the page is in a table of <P4>/<tag>/<G>/ (events.tsv, copies.tsv, length_by_group.tsv, subfamily_recluster.tsv,
variant_recluster.tsv, group_pairs.tsv); the page layout is in gallery/page_index_<G>.tsv.
Outputs <P4>/<tag>/<G>/gallery/family_gallery_indels_<G>.pdf and gallery/png/<family>.png (300 dpi for the first NPNG pages, then 150; 450 dpi
needed > 500 MB of memory; the PDF is the product, text selectable).
usage: p4_family_gallery_indels.py <G> <denovo_final dir of G> <tag> [max families | family names ...]"""
import sys, os, collections, pickle, gc
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p4_common as C
from satutils import plot as SP
G, D, TAG = sys.argv[1:4]; ARGS = sys.argv[4:]; NMAX = int(ARGS[0]) if ARGS and ARGS[0].isdigit() else 10 ** 6; ONLY = set(a for a in ARGS if not a.isdigit()); NPNG = 30; MAXEV = 12
O = f'{C.OUT}/{TAG}/{G}'; OG = O + '/gallery'; os.makedirs(OG + '/png', exist_ok=True)
plt = SP.setup(); plt.rcParams.update({'axes.spines.top': True, 'axes.spines.right': True})
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch, Rectangle
from matplotlib.backends.backend_pdf import PdfPages
nuc = SP.nucleotide_colours()                      # A C G T, no base, same
COL = nuc[:4] + ['#2B2B2B', '#E9EBEE', '#FFFFFF', '#9AA0A6']      # 0-3 base | 4 deleted | 5 same as most common | 6 nothing inserted | 7 N
LAB = ['A', 'C', 'G', 'T', 'base of the representative missing in the copy (deletion)', 'same as the most common base of the column', 'insertion column: nothing inserted in this copy', 'N']
TCOL = {'tandem_segment': '#D1495B', 'subunit_multiple': '#7B2D8E', 'direct_repeat': '#EDAE49', 'slippage': '#66A182', 'other': '#5C6B7A'}
TLAB = {'tandem_segment': 'tandem segment (duplicated / lost next to its copy)', 'subunit_multiple': 'multiple of a sub-unit', 'direct_repeat': 'between short direct repeats', 'slippage': 'slippage of a 1-6-bp motif', 'other': 'other insertion / deletion'}
PAL = SP.PALETTE; GREY = {'-': '#DDDDDD', 'minor': '#8A8A8A', 'unplaced': '#8A8A8A', 'other': '#8A8A8A'}
def fixed_colour(v, kind):
    """colour fixed by name so that V1 / L01 / a mean the same colour on every page"""
    t = v.split('.')[-1]
    if t in GREY: return GREY[t]
    if '|' in t: return '#3B3B3B'
    if kind == 'variant': return PAL[(ord(t[0]) - ord('a')) % len(PAL)]
    if kind in ('subfamily', 'letter'):
        try: return PAL[(int(t[1:]) - 1) % len(PAL)]
        except ValueError: return '#8A8A8A'
    return None
def bar(fig, rect, vals, title, kind, names=False, inner=False, minshare=0.03):
    u = list(dict.fromkeys(vals)); cols = [fixed_colour(v, kind) or PAL[i % len(PAL)] for i, v in enumerate(u)]; ui = {v: i for i, v in enumerate(u)}
    ax = fig.add_axes(rect); ax.imshow(np.array([[ui[v]] for v in vals]), aspect='auto', interpolation='nearest', cmap=ListedColormap(cols), vmin=-0.5, vmax=max(1, len(u)) - 0.5)
    ax.set_xticks([]); ax.set_yticks([]); ax.text(0.5, 1.006, title, transform=ax.transAxes, rotation=90, ha='center', va='bottom', fontsize=6)
    n = len(vals); start = 0; last = -1
    for i in range(1, n + 1):
        if i == n or vals[i] != vals[start]:
            mid = (start + i - 1) / 2
            if names and i - start >= minshare * n and mid - last >= 0.022 * n: ax.text(-0.7, mid, vals[start], ha='right', va='center', fontsize=6.3); last = mid
            t = vals[start].split('.')[-1]
            if inner and i - start >= 0.014 * n and t != '-': ax.text(0, mid, t, ha='center', va='center', fontsize=4.2, color='white', fontweight='bold')
            start = i
    return ax
def nice_step(L, target=12):
    raw = L / target; mag = 10 ** np.floor(np.log10(max(raw, 1)))
    for m in (1, 2, 5, 10):
        if raw <= m * mag: return int(max(1, m * mag))
    return int(10 * mag)
fams = {r['family']: r for r in C.rd(f'{D}/families.tsv')}
LF = {r['family']: r for r in C.rd(f'{O}/length_families.tsv')}
LG = collections.defaultdict(list)
for r in C.rd(f'{O}/length_by_group.tsv'): LG[(r['family'], r['level'])].append(r)
SFR = {r['family']: r for r in C.rd(f'{O}/subfamily_recluster.tsv')}
VRR = collections.defaultdict(list)
for r in C.rd(f'{O}/variant_recluster.tsv'): VRR[r['family']].append(r)
GPR = collections.defaultdict(list)
for r in C.rd(f'{O}/group_pairs.tsv'):
    if r['length_variant_pair'] == '1': GPR[r['family']].append(r)
order = [f for f in sorted(fams, key=lambda f: -int(fams[f]['confident_bp'])) if os.path.exists(f'{O}/aln/{f}.pkl') and (not ONLY or f in ONLY)][:NMAX]
IDX = []
pdfname = f'{OG}/family_gallery_indels_{G}.pdf' if not ONLY and NMAX >= 10 ** 6 else f'{OG}/test_{G}.pdf'
with PdfPages(pdfname) as pdf:
    for n_, f in enumerate(order, 1):
        d = pickle.load(open(f'{O}/aln/{f}.pkl', 'rb')); ref = d['ref']; L = len(ref); M = d['M']; E = d['E']; ev = d['events']; meta = d['meta']; ins = d['ins']; n = len(meta); F = fams[f]; thr = max(3, 0.02 * L)
        lens = np.array([m['copy_length_bp'] for m in meta])
        # ---- column system: representative positions + one insertion block per insertion place
        site = collections.defaultdict(int)
        for j, e in enumerate(ev):
            if e['kind'] == 'insertion':
                r = int(e['after_position']); w = int(np.percentile([len(s) for s in ins[j].values()], 95)) if ins.get(j) else int(e['length_bp']); site[r] = max(site[r], w, int(e['length_bp']))
        col_of = np.zeros(L + 1, int); blk = {}; c = 0
        for p in range(L + 1):
            if site.get(p): blk[p] = (c, site[p]); c += site[p]
            col_of[p] = c; c += 1
        NC = c - 1                                 # col_of[L] is one past the last representative column
        maj = np.array([np.bincount(col[col < 4], minlength=4).argmax() if (col < 4).any() else 0 for col in M.T])
        K = np.full((n, NC), 6, np.int8); body = np.where(M == 5, 7, np.where(M == 4, 4, np.where(M == maj[None, :], 5, M))); K[:, col_of[:L]] = body
        for j, e in enumerate(ev):
            if e['kind'] != 'insertion': continue
            b0, w = blk[int(e['after_position'])]
            for x, s in ins[j].items():
                s = s[:w]; K[x, b0:b0 + len(s)] = [C.B.get(ch, 7) for ch in s]
        # ---- row order
        bigj = [j for j, e in enumerate(ev) if int(e['length_bp']) >= thr]
        sig = [tuple(int(E[x, j]) for j in bigj) for x in range(n)]
        key = lambda i: (int(meta[i]['subfamily'][1:]) if meta[i]['subfamily'][1:].isdigit() else 99, meta[i]['letter'], meta[i]['variant'], tuple(-v for v in sig[i]), lens[i], meta[i]['array_id'])
        o = sorted(range(n), key=key); K = K[o]
        fig = plt.figure(figsize=SP.A4_LANDSCAPE)
        fig.text(0.03, 0.962, f, fontsize=19, fontweight='bold', va='center')
        nle = len(bigj); ncar = int((E[:, bigj].any(1)).sum()) if bigj else 0; priv = int(sum(m['inserted_bp'] for m in meta) - sum(len(s) for j in ins for s in ins[j].values()))
        fig.text(0.03, 0.932, f"{int(F['confident_bp']) / 1e6:.2f} Mb   {F['n_arrays']} arrays   {F['n_subfamilies']} subfamilies   {F['n_letters']} letters   representative {L} bp   "
                 f"copies drawn {n}: length median {int(np.median(lens))} bp (range {lens.min()}-{lens.max()})", fontsize=8.5, va='center')
        fig.text(0.03, 0.910, f"called indel events {len(ev)} ({sum(e['kind'] == 'insertion' for e in ev)} insertions, {sum(e['kind'] == 'deletion' for e in ev)} deletions; >= {C.MINCAR} copies and >= {100 * C.MINSHARE:.0f} %)   "
                 f"length events (>= max(3 bp, 2 % of unit)) {nle}, carried by {ncar} copies ({100 * ncar / n:.0f} %)   inserted bases not drawn (rare insertions) {max(priv, 0)}", fontsize=7, va='center', color='#333333')
        x0, y0, Wd, H = 0.150, 0.150, 0.455, 0.585
        ax = fig.add_axes([x0, y0, Wd, H]); ax.imshow(K, aspect='auto', interpolation='nearest', cmap=ListedColormap(COL), vmin=-0.5, vmax=7.5)
        ax.set_yticks([]); st = nice_step(L); tp = [1] + list(range(st, L + 1, st)); tp = [p for p in tp if p == 1 or p - 1 >= st * 0.6]
        ax.set_xticks([col_of[p - 1] for p in tp]); ax.set_xticklabels([str(p) for p in tp], fontsize=6.5)
        nb = sum(w for _, w in blk.values())
        ax.set_xlabel(f'X AXIS = POSITION IN THE MONOMER (all {L} positions of the representative' + (f' + {nb} insertion columns in {len(blk)} blocks)' if blk else '; no insertion columns)'), fontsize=7, fontweight='bold')
        fig.text(x0, y0 + H + 0.143, f'Y AXIS = COPIES OF THE MONOMER: one row = one copy taken from the genome ({n} copies)', fontsize=7, fontweight='bold', va='bottom')
        # ---- indel track
        at = fig.add_axes([x0, y0 + H + 0.008, Wd, 0.128], sharex=ax); at.set_ylim(0, 6); at.set_yticks([]); at.tick_params(axis='x', bottom=False, labelbottom=False)
        for sp in ('top', 'right', 'left'): at.spines[sp].set_visible(False)
        at.text(-0.008, 0.80, 'indel events' + chr(10) + '(name, % of copies)', transform=at.transAxes, ha='right', va='center', fontsize=6)
        for p, (b0, w) in blk.items():
            at.axvspan(b0 - 0.5, b0 + w - 0.5, color='#FFF3C4', lw=0)
            if w >= 0.012 * NC: at.text(b0 + w / 2 - 0.5, 0.05, f'+{w}', ha='center', va='bottom', fontsize=4.5, color='#7A5B00')
        show = sorted(range(len(ev)), key=lambda j: (-(int(ev[j]['length_bp']) >= thr), -int(ev[j]['carriers']) if int(ev[j]['length_bp']) < thr else -int(ev[j]['length_bp'])))
        lanes = [[] for _ in range(5)]; cw = NC / (Wd * SP.A4_LANDSCAPE[0] * 72 / 5.2 * 1.75)      # columns per character of a 5.2-pt label
        named = 0
        for j in show:
            e = ev[j]; l = int(e['length_bp'])
            if e['kind'] == 'deletion': a = col_of[int(e['deleted_from']) - 1]; b = col_of[int(e['deleted_to']) - 1]
            else: b0, w = blk[int(e['after_position'])]; a = b0; b = b0 + l - 1
            lab = f"{e['event']} ({100 * float(e['carrier_share']):.0f} %)"; half = max((b - a + 1) / 2, len(lab) * cw / 2) + 0.5 * cw; mid = (a + b) / 2
            mid = min(max(mid, half - 0.5), NC - 0.5 - half) if 2 * half < NC else NC / 2; placed = False
            for li, lane in enumerate(lanes):
                if named < MAXEV + 6 and all(mid + half <= s or mid - half >= t for s, t in lane):
                    lane.append((mid - half, mid + half)); yb = 0.75 + li * 1.02
                    at.add_patch(Rectangle((a - 0.5, yb), b - a + 1, 0.30, color=TCOL[e['type']], lw=0)); at.text(mid, yb + 0.34, lab, ha='center', va='bottom', fontsize=5.2); placed = True; named += 1; break
            if not placed: at.add_patch(Rectangle((a - 0.5, 0.30), max(b - a + 1, NC / 600), 0.22, color=TCOL[e['type']], lw=0, alpha=0.8))
        if len(ev) > named: at.text(-0.008, 0.56, f'+ {len(ev) - named} events as unnamed' + chr(10) + 'marks in the lowest row', transform=at.transAxes, ha='right', va='center', fontsize=5, color='#555555')
        # ---- left bars
        bar(fig, [0.084, y0, 0.018, H], [f + '.' + meta[i]['subfamily'] for i in o], 'subfamily', 'subfamily', names=True)
        bar(fig, [0.106, y0, 0.018, H], [meta[i]['letter'] for i in o], 'letter', 'letter', inner=True)
        bar(fig, [0.128, y0, 0.018, H], [meta[i]['letter'] + '.' + meta[i]['variant'] for i in o], 'variant', 'variant', inner=True)
        # ---- right: copy length, length class, array
        al = fig.add_axes([0.612, y0, 0.052, H]); yy = np.arange(n); lo = min(lens.min(), L); hi = max(lens.max(), L); pad = max(2, 0.06 * (hi - lo))
        al.fill_betweenx(np.r_[yy - 0.5, n - 0.5], lo - pad, np.r_[lens[o], lens[o][-1]], step='post', color='#4A6FA5', lw=0); al.axvline(L, color='#C0392B', lw=0.7, ls='--')
        al.set_ylim(n - 0.5, -0.5); al.set_xlim(lo - pad, hi + pad); al.set_yticks([]); xt = sorted({int(lo), L, int(hi)}); xt = [v for v in xt if v == L or abs(v - L) >= 0.25 * (hi - lo + 1)]
        al.set_xticks(xt); al.set_xticklabels([str(v) for v in xt], fontsize=5.5, rotation=90); al.set_xlabel('copy length (bp)' + chr(10) + 'red line = representative', fontsize=5.5)
        al.text(0.5, 1.006, 'length of the copy', transform=al.transAxes, ha='center', va='bottom', fontsize=6)
        modes = [int(x) for x in LF[f]['class_modes'].split(';')] if f in LF else C.length_classes(lens)
        lc = C.assign_length_class(lens[o], modes); lcv = [f'{modes[j]} bp' if j >= 0 else 'other' for j in lc]
        ulc = list(dict.fromkeys([f'{m} bp' for m in modes] + ['other']))
        axc = fig.add_axes([0.668, y0, 0.012, H]); cmapc = [PAL[(i + 3) % len(PAL)] for i in range(len(modes))] + ['#8A8A8A']
        axc.imshow(np.array([[ulc.index(v)] for v in lcv]), aspect='auto', interpolation='nearest', cmap=ListedColormap(cmapc), vmin=-0.5, vmax=len(cmapc) - 0.5); axc.set_xticks([]); axc.set_yticks([])
        axc.text(0.5, 1.006, 'length class', transform=axc.transAxes, rotation=90, ha='center', va='bottom', fontsize=6)
        bar(fig, [0.684, y0, 0.012, H], [meta[i]['array_id'] for i in o], 'array', 'array')
        # ---- legends under the matrix
        fig.legend(handles=[Patch(facecolor=COL[i], edgecolor='#888888', lw=0.3, label=LAB[i]) for i in (0, 1, 2, 3, 5, 4, 6, 7)], loc='lower left', bbox_to_anchor=(0.028, 0.066), ncol=8, frameon=False, fontsize=5.6, handlelength=1, columnspacing=0.9, title='Matrix: A, C, G, T are drawn in colour where the copy differs from the most common base of the column, and for every inserted base', title_fontsize=5.6, alignment='left')
        used = [t for t in TCOL if any(e['type'] == t for e in ev)] or ['other']
        fig.legend(handles=[Patch(color=TCOL[t], label=TLAB[t]) for t in used] + [Patch(color='#FFF3C4', label='insertion columns (+n = width)')] + sorted([Patch(color=cmapc[i], label=f'length class {u}') for i, u in enumerate(ulc) if u in set(lcv)], key=lambda h: h.get_label() != 'length class other')[:12 - 1 - len(used)],
                   loc='lower left', bbox_to_anchor=(0.028, 0.017), ncol=6, frameon=False, fontsize=5.6, handlelength=1, columnspacing=0.9, title='Indel track (event type) and length class bar; array bar: colours only separate neighbouring arrays', title_fontsize=5.6, alignment='left')
        # ---- text tables (selectable)
        X = 0.712; y = 0.885; dy = 0.0152; fs = 5.9
        def line(t, bold=False, col='black', size=fs, mono=True):
            global y
            if mono: t = t[:63]
            fig.text(X, y, t, fontsize=size, family='monospace' if mono else None, fontweight='bold' if bold else None, color=col); y -= dy * (1.35 if not mono else 1)
        line('Indel events (called)', bold=True, size=8.5, mono=False)
        line(f"{'name':<11s}{'type':<17s}{'copies':>6s}{'%':>5s}{'arrays':>7s}{'V':>3s}", col='#555555')
        for j in show[:MAXEV]:
            e = ev[j]; line(f"{e['event']:<11s}{e['type']:<17s}{e['carriers']:>6d}{100 * float(e['carrier_share']):>5.0f}{e['carrier_arrays']:>7d}{e['carrier_subfamilies']:>3d}")
        if len(ev) > MAXEV: line(f'... {len(ev) - MAXEV} more (events.tsv)', col='#555555')
        if not ev: line('none', col='#555555')
        y -= 0.008; line('Unit length, all confident copies (bp)', bold=True, size=8.5, mono=False)
        if f in LF:
            r = LF[f]; line(f"family: {r['copies']} copies in {r['arrays']} arrays; {r['length_classes']} length classes:"); line('  ' + ', '.join(f'{m} ({100 * float(s):.0f} %)' for m, s in zip(r['class_modes'].split(';'), r['class_shares'].split(';'))))
            line(f"{'group':<24s}{'copies':>7s}{'median':>7s}{'q25-q75':>10s}", col='#555555')
            for lev, cap in (('subfamily', 5), ('letter', 6)):
                gr = sorted(LG.get((f, lev), []), key=lambda r: -int(r['copies']))
                for r in gr[:cap]: line(f"{r['group'][-24:]:<24s}{r['copies']:>7s}{r['median_length']:>7s}{(r['q25'] + '-' + r['q75']):>10s}")
                if len(gr) > cap: line(f'... {len(gr) - cap} more {lev} groups (length_by_group.tsv)', col='#555555')
        else: line('fewer than 30 confident copies in step 03', col='#555555')
        y -= 0.008; line('Definition check', bold=True, size=8.5, mono=False)
        if f in SFR:
            r = SFR[f]; line(f"subfamily positions: {r['indel_driven_positions']} of {r['linked_positions_definition']} indel-driven")
            line(f"subfamilies without them: {r['subfamily_call']}"[:62])
        vr_ = VRR.get(f, []); had = [r for r in vr_ if not r['variant_call'].startswith('no variants')]
        if had: line(f"variants in {len(had)} letters: kept {sum(r['variant_call'] == 'kept' for r in had)}, changed {sum(r['variant_call'] == 'changed' for r in had)}, lost {sum(r['variant_call'] == 'lost' for r in had)}, other {sum(r['variant_call'] not in ('kept', 'changed', 'lost') for r in had)}")
        gp = GPR.get(f, [])
        if gp:
            line(f'length-variant pairs of groups: {len(gp)}')
            for r in gp[:max(0, min(4, int((y - 0.235) / dy)))]: line(f"{r['group_1'].replace(f + '.', '')} / {r['group_2'].replace(f + '.', '')}: {r['median_length_1']} / {r['median_length_2']} bp, {r['category']}"[:62])
        else: line('no pair of groups differs by a fixed length event')
        fig.add_artist(Rectangle((X - 0.006, 0.050), 0.276, 0.172, fill=False, ec='#888888', lw=0.6, transform=fig.transFigure))
        fig.text(X, 0.207, 'How to read this page', fontsize=8, fontweight='bold', va='center')
        fig.text(X, 0.056, 'Row = one copy of the monomer. Column = one position.' + chr(10) + 'Pale = the copy has the usual base there.' + chr(10) + 'Colour = another base (A, C, G, T).' + chr(10)
                 + 'Dark = bases missing in the copy (deletion).' + chr(10) + 'Yellow-marked columns = extra bases (insertion);' + chr(10) + 'white there = this copy has no extra bases.' + chr(10)
                 + 'Top track = each event, named by place and size.' + chr(10) + 'Blue bars at the right = length of each copy.' + chr(10) + 'A dark or coloured block shared by a group' + chr(10) + '= that group is a length variant.', fontsize=6.3, linespacing=1.32, va='bottom')
        SP.provenance(fig, f'{G} family {n_} of {len(order)} (by confident bp). Copies of {os.path.basename(os.path.dirname(D))} sampled_copies.tsv, affine alignment with left-normalised gaps (satutils_contrib/p4_utils.py); '
                           f'tables in patterns_2026-11-17/P4_length_variants/{TAG}/{G}/. code/p4_family_gallery_indels.py, 2026-11-17.')
        pdf.savefig(fig)
        fig.savefig(f'{OG}/png/{f}.png', dpi=300 if (n_ <= NPNG or ONLY) else 150)
        fig.clf(); gc.collect()
        plt.close(fig)
        IDX.append(dict(genome=G, page=n_, family=f, unit_bp=L, copies_drawn=n, columns=NC, insertion_blocks=len(blk), insertion_columns=nb, called_events=len(ev), events_named_on_track=named, length_events=nle, copies_with_length_event=ncar, rare_inserted_bases_not_drawn=max(priv, 0), length_classes=';'.join(str(m) for m in modes)))
        if n_ % 10 == 0: print(n_, 'pages', flush=True)
if not ONLY and NMAX >= 10 ** 6: C.wr(f'{OG}/page_index_{G}.tsv', IDX)
print('written', pdfname, len(order), 'families')
