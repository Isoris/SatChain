#!/usr/bin/env python3
"""multiscale_fig.py (2026-11-23): run / chromosome / genome views of satellite arrays from ONE versioned feature table
(RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz, built by mst_build_table.py; v4.9 coordinates; v4.9b pending).

usage (python -I; run from anywhere):
  multiscale_fig.py --species Mac --scope run --id Mac_SAT00626            locus (array) id, or a run id (Mac_E02721)
  multiscale_fig.py --species Mac --scope run --id Mac_SAT01513 --window 365000-380000
  multiscale_fig.py --species Mac --scope chromosome --lg LG08 [--id Mac_SAT00626]
  multiscale_fig.py --species Mac --scope genome
options: --window a-b (detail window of the run zoom, bp), --perm 300, --seed 1, --min-count 5, --z 3, --levels fine coarse, --out DIR
Outputs (default figures/multiscale/<species>_<scope>_<id or lg>/): overview PNG (chromosome or genome), run zoom PNG (run scope),
network_coarse / network_fine PNG, and one <figure>.manifest.tsv per PNG (inputs + md5, script version, seed, coordinates, command).
Networks: tokens / edges / nulls of feature_association_graph.py (imported unchanged) on the loci of the scope; see
RESULTS/NULLS_feature_association_2026-11-23.txt. A null is evaluated only with >= 30 tokens and >= 1 edge with observed >= min-count.
Genome scope permutes all loci of both genomes in the original order, so it reproduces assoc_edges_*.tsv exactly (checked).
E calls = provisional v4 catalogue labelled by status; EDTA labels provisional with the 2026-11-22 TE identity check applied."""
import os, sys, argparse, collections, math, random, datetime, csv
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from mst_common import *
sys.path.insert(0, f'{V9}/code')
import feature_association_graph as FAG
plt = setup_plot()
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
SCRIPT_VERSION = 'multiscale_fig.py ' + VERSION


# ----------------------------------------------------------------------------------------------------------------- data
def load_table():
    T = collections.defaultdict(list)
    for r in read_tsv(TABLE):
        r['start0'] = int(r['start0']); r['end'] = int(r['end']); T[(r['species'], r['layer'])].append(r)
    return T


def on(rows, c, a, b): return [r for r in rows if r['chrom'] == c and r['end'] > a and r['start0'] < b]


def run_colour(r):
    if r['group'] == 'named family': return COL['Sat03'] if is_sat03(r['family']) else COL['named family']
    return COL.get(r['group'], COL['named family'])


def stamp(fig, extra=''):
    fig.text(0.995, 0.004, f'{STAMP} | {SCRIPT_VERSION} | {datetime.date.today()}' + (f' | {extra}' if extra else ''), ha='right', va='bottom', fontsize=7, color='#555')


def manifest(png, args, coords, extra=None):
    inputs = [TABLE, f'{ARCH}/features.tsv', f'{ARCH}/loci.tsv', f'{V9}/code/feature_association_graph.py', os.path.abspath(__file__), f'{HERE}/mst_common.py']
    rows = [dict(key='figure', value=png), dict(key='script_version', value=SCRIPT_VERSION), dict(key='command', value='python -I ' + ' '.join([os.path.basename(__file__)] + sys.argv[1:])),
            dict(key='seed', value=args.seed), dict(key='permutations', value=args.perm), dict(key='coordinates', value=coords), dict(key='coordinate_version', value=STAMP),
            dict(key='date', value=str(datetime.datetime.now())[:19])]
    for p in inputs: rows.append(dict(key='input_md5', value=f'{MD5.setdefault(p, md5(p))}  {p}'))
    for k, v in (extra or {}).items(): rows.append(dict(key=k, value=v))
    write_tsv(png[:-4] + '.manifest.tsv', rows, ['key', 'value'])
MD5 = {}


# ----------------------------------------------------------------------------------------------------------------- overview
def chrom_overview(T, G, c, hl, path, args):
    L = Fasta(FA.replace('{G}', G)).length(c); X = 1e6
    runs = on(T[(G, 'RUN')], c, 0, L); loci = on(T[(G, 'LOCUS')], c, 0, L)
    fig, ax = plt.subplots(figsize=(10, 6.2)); fig.subplots_adjust(left=0.25, right=0.97, top=0.86, bottom=0.30)
    lanes = {'RTE LINE hit': 9, 'SAT runs (+ up / - down)': 7.6, 'AC / AG low-complexity runs': 6.2, 'E calls by status': 4.6, '~6-kb insert hit': 3.2, 'assembly gap': 2.2, 'classified loci (class)': 1.0}
    mw = L / X * 0.0012                                                     # minimum drawn width (so short features stay visible)
    def bar(a, b, y, h, col, **k): ax.add_patch(Rectangle((a / X, y - h / 2), max((b - a) / X, mw), h, color=col, lw=0, **k))
    if hl:
        ax.axvspan(hl[0] / X, hl[1] / X, color=COL['highlight'], zorder=0)
        ax.text((hl[0] + hl[1]) / 2 / X, 10.0, f'selected: {hl[2]}', ha='center', va='bottom', fontsize=10, fontweight='bold')
    for r in on(T[(G, 'RTE')], c, 0, L): bar(r['start0'], r['end'], lanes['RTE LINE hit'], 0.6, COL['RTE'])
    for r in runs:
        y = lanes['SAT runs (+ up / - down)'] + (0.3 if r['strand'] != '-' else -0.3)
        if r['group'] in ('named family', 'gene array'): bar(r['start0'], r['end'], y, 0.55, run_colour(r))
        else: bar(r['start0'], r['end'], lanes['AC / AG low-complexity runs'], 0.8, run_colour(r))
    for i, s in enumerate(E_STATUS_ORDER):
        for r in on(T[(G, 'E')], c, 0, L):
            if r['status'] == s: bar(r['start0'], r['end'], lanes['E calls by status'] + 0.45 - i * 0.3, 0.22, E_STATUS_COL[s])
    for r in on(T[(G, 'INS')], c, 0, L): bar(r['start0'], r['end'], lanes['~6-kb insert hit'], 0.6, COL['INS'])
    for r in on(T[(G, 'GAP')], c, 0, L): ax.plot([(r['start0'] + r['end']) / 2 / X], [lanes['assembly gap']], marker='v', color=COL['GAP'], ms=6)
    lastx = -1e9; lvl = 0
    for m in sorted(loci, key=lambda r: r['start0']):
        bar(m['start0'], m['end'], lanes['classified loci (class)'], 0.5, '#5d6d7e')
        x = (m['start0'] + m['end']) / 2 / X; lvl = (lvl + 1) % 2 if x - lastx < L / X * 0.025 else 0; lastx = x
        ax.text(x, lanes['classified loci (class)'] - 0.45 - 0.42 * lvl, m['status'], ha='center', va='top', fontsize=9, fontweight='bold')
    ax.set_yticks(list(lanes.values())); ax.set_yticklabels(list(lanes.keys()), fontsize=10)
    ax.set_xlim(0, L / X); ax.set_ylim(-0.5, 10.6); ax.set_xlabel(f'{c} position (Mb)')
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.tick_params(axis='y', length=0)
    fig.text(0.02, 0.965, f'{SPI[G]}: {c.split("_")[-1]} overview (physical bp)', fontsize=13, fontweight='bold', va='top')
    fig.text(0.02, 0.925, f'all catalogue runs ({len(runs)}) and classified loci ({len(loci)}); architecture class letter under each classified locus', fontsize=10, va='top')
    h = [Patch(color=COL['Sat03'], label=f'{G}Sat03 run'), Patch(color=COL['named family'], label='other named SAT family run'), Patch(color=COL['gene array'], label='gene-array run'),
         Patch(color=COL['AC-rich low-complexity'], label='AC-rich low-complexity run'), Patch(color=COL['AG-rich low-complexity'], label='AG-rich low-complexity run'),
         Patch(color=COL['other micro / low-complexity'], label='other micro / low-complexity run'), Patch(color=COL['RTE'], label='RTE LINE BLAST hit'),
         Patch(color=COL['INS'], label='~6-kb insert BLAST hit'), Line2D([], [], marker='v', ls='', color=COL['GAP'], label='assembly gap (FASTA N)'),
         Patch(color='#5d6d7e', label='classified locus'), Patch(color=COL['highlight'], label='selected locus')]
    h += [Patch(color=E_STATUS_COL[s], label=f'E (provisional v4): {s.replace("E: ", "")}') for s in E_STATUS_ORDER]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.02, 0.025), ncol=3, fontsize=8.6, frameon=False)
    stamp(fig, 'classes P C V I S R G: architecture_v49 (Gar gap-derived classes: see COORDINATE_CHECKS)' if G == 'Gar' else 'classes P C V I S R G: architecture_v49')
    fig.savefig(path, dpi=450); plt.close(fig)
    manifest(path, args, f'{G} {c}:0-{L}' + (f' highlight {hl[2]} {hl[0]}-{hl[1]}' if hl else ''))


def genome_overview(T, G, path, args):
    fa = Fasta(FA.replace('{G}', G)); chroms = sorted([c for c in fa.idx if 'LG' in c], key=lgkey); X = 1e6; Lmax = max(fa.length(c) for c in chroms)
    fig, ax = plt.subplots(figsize=(10, 13)); fig.subplots_adjust(left=0.08, right=0.97, top=0.93, bottom=0.12)
    mw = Lmax / X * 0.0012; cen = {}
    for m in T[(G, 'LOCUS')]:
        if 'candidate_centromere_array=1' in m['detail']: cen[m['chrom']] = m
    def bar(a, b, y, h, col): ax.add_patch(Rectangle((a / X, y - h / 2), max((b - a) / X, mw), h, color=col, lw=0))
    for i, c in enumerate(chroms):
        y0 = -i * 1.0; L = fa.length(c)
        ax.add_patch(Rectangle((0, y0 - 0.06), L / X, 0.12, color='#eceae4', lw=0))
        for r in on(T[(G, 'RTE')], c, 0, L): bar(r['start0'], r['end'], y0 + 0.3, 0.14, COL['RTE'])
        for r in on(T[(G, 'RUN')], c, 0, L): bar(r['start0'], r['end'], y0 + (0.1 if r['group'] in ('named family', 'gene array') else -0.1), 0.18, run_colour(r))
        for r in on(T[(G, 'INS')], c, 0, L): bar(r['start0'], r['end'], y0 - 0.3, 0.14, COL['INS'])
        for r in on(T[(G, 'GAP')], c, 0, L): ax.plot([(r['start0'] + r['end']) / 2 / X], [y0 - 0.3], marker='v', ms=3.5, color=COL['GAP'])
        m = cen.get(c)
        if m:
            ax.text((m['end']) / X + Lmax / X * 0.006, y0 + 0.12, m['status'], fontsize=9, fontweight='bold', va='center')
    ax.set_yticks([-i for i in range(len(chroms))]); ax.set_yticklabels([c.split('_')[-1] for c in chroms], fontsize=9.5)
    ax.set_xlim(0, Lmax / X * 1.03); ax.set_ylim(-len(chroms) + 0.4, 0.6); ax.set_xlabel('position (Mb)')
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.tick_params(axis='y', length=0)
    fig.text(0.02, 0.975, f'{SPI[G]}: genome overview of satellite runs, RTE LINE and ~6-kb insert hits', fontsize=13, fontweight='bold', va='top')
    fig.text(0.02, 0.952, 'per chromosome: RTE hits above, named SAT runs on the axis (upper), AC / AG low-complexity runs (lower), insert hits and gaps below;'
             '\nletter = architecture class of the candidate centromere array (largest locus in the synteny-inferred interval; not called a centromere)', fontsize=9.5, va='top')
    h = [Patch(color=COL['Sat03'], label=f'{G}Sat03 run'), Patch(color=COL['named family'], label='other named SAT family run'), Patch(color=COL['gene array'], label='gene-array run'),
         Patch(color=COL['AC-rich low-complexity'], label='AC-rich low-complexity run'), Patch(color=COL['AG-rich low-complexity'], label='AG-rich low-complexity run'),
         Patch(color=COL['other micro / low-complexity'], label='other micro / low-complexity run'), Patch(color=COL['RTE'], label='RTE LINE BLAST hit'),
         Patch(color=COL['INS'], label='~6-kb insert BLAST hit'), Line2D([], [], marker='v', ls='', color=COL['GAP'], label='assembly gap (FASTA N)'), Patch(color='#eceae4', label='chromosome')]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.02, 0.02), ncol=3, fontsize=9, frameon=False)
    stamp(fig, 'E calls omitted at genome scale (see chromosome views)')
    fig.savefig(path, dpi=450); plt.close(fig)
    manifest(path, args, f'{G} all chromosomes')


# ----------------------------------------------------------------------------------------------------------------- run zoom
def zoom_panel(ax, T, G, c, a, b, detail, title):
    X = 1e3; W = b - a; mw = W / X * 0.0015
    lanes = {'RTE LINE hit': 9.4, '~6-kb insert hit': 8.65, 'SAT runs (+ up / - down)': 7.55, 'monomer copies (+ / -)': 6.4, 'EDTA TE (checked)': 5.45,
             '(motif)n tracts (sequence scan)': 3.9, 'E calls by status': 2.7, 'assembly gap': 1.8}
    if not detail: lanes.pop('monomer copies (+ / -)')
    def bar(s, e, y, h, col, **k): ax.add_patch(Rectangle((s / X, y - h / 2), max((e - s) / X, mw), h, color=col, lw=0, **k))
    for lay, nm in (('RTE', 'RTE LINE hit'), ('INS', '~6-kb insert hit')):
        for r in on(T[(G, lay)], c, a, b):
            s, e = max(a, r['start0']), min(b, r['end']); bar(s, e, lanes[nm], 0.45, COL[lay])
            if detail or e - s > W * 0.03:
                ax.text((s + e) / 2 / X, lanes[nm], '>' if r['strand'] == '+' else '<', color='white', ha='center', va='center', fontsize=9, fontweight='bold')
    nl = 0
    for r in on(T[(G, 'RUN')], c, a, b):
        s, e = max(a, r['start0']), min(b, r['end']); y = lanes['SAT runs (+ up / - down)'] + (0.28 if r['strand'] != '-' else -0.28)
        bar(s, e, y, 0.5, run_colour(r))
        if detail and (e - s) > W * 0.06 and nl < 14:
            nl += 1; ax.text((s + e) / 2 / X, y + (0.3 if r['strand'] != '-' else -0.27), f"{r['label']} {r['strand']}", ha='center', va='bottom' if r['strand'] != '-' else 'top', fontsize=8.5)
    if detail:
        for r in on(T[(G, 'MONO')], c, a, b):
            y = lanes['monomer copies (+ / -)'] + (0.2 if r['strand'] == '+' else -0.2)
            col = COL['Sat03'] if is_sat03(r['family']) else COL['mono_other']
            ax.add_patch(Rectangle((r['start0'] / X, y - 0.16), (r['end'] - r['start0']) / X, 0.32, facecolor=col, edgecolor='white' if r['end'] - r['start0'] >= 60 else 'none', lw=0.3))
    for r in on(T[(G, 'TE')], c, a, b):
        s, e = max(a, r['start0']), min(b, r['end'])
        if r['status'].startswith('relabelled'): bar(s, e, lanes['EDTA TE (checked)'], 0.45, COL['AC'], hatch='////', alpha=0.6)
        elif r['status'].startswith('composite'): bar(s, e, lanes['EDTA TE (checked)'], 0.45, COL['TEcomp'], hatch='xx')
        else: bar(s, e, lanes['EDTA TE (checked)'], 0.45, COL['TE'])
    tr = on(T[(G, 'ACSEQ')], c, a, b); lab = sorted([r for r in tr if r['end'] - r['start0'] >= 30], key=lambda r: -(r['end'] - r['start0']))[:10]
    for r in tr: bar(r['start0'], r['end'], lanes['(motif)n tracts (sequence scan)'], 0.45, COL.get(r['family'], COL['AT']))
    if detail:
        lab = sorted(lab, key=lambda r: r['start0']); placed = collections.defaultdict(list)   # level -> [(x0, x1)]
        axw = ax.get_position().width * ax.figure.get_figwidth()
        for r in lab:
            n = r['detail'].split('n_units=')[1].split(';')[0]; mot = r['family'] if r['strand'] != '-' else {'AC': 'GT', 'AG': 'CT'}.get(r['family'], r['family'])
            t = f'({mot}){float(n):g}'; x = (r['start0'] + r['end']) / 2 / X; hw = len(t) * 8 * 0.6 / 72 / axw * (W / X) / 2 * 1.15
            k = next(k for k in range(10) if all(x + hw < p0 or x - hw > p1 for p0, p1 in placed[k]))
            if k > 2: continue                                               # no room: label dropped (tract still drawn)
            placed[k].append((x - hw, x + hw))
            ax.text(x, lanes['(motif)n tracts (sequence scan)'] + 0.3 + 0.3 * k, t, ha='center', va='bottom', fontsize=8)
    for i, s in enumerate(E_STATUS_ORDER):
        for r in on(T[(G, 'E')], c, a, b):
            if r['status'] == s: bar(r['start0'], r['end'], lanes['E calls by status'] + 0.36 - i * 0.24, 0.18, E_STATUS_COL[s])
    for r in on(T[(G, 'GAP')], c, a, b): bar(max(a, r['start0']), min(b, r['end']), lanes['assembly gap'], 0.45, 'white', hatch='xxx', ec=COL['GAP'])
    ax.set_yticks(list(lanes.values())); ax.set_yticklabels(list(lanes.keys()), fontsize=9.5)
    ax.set_xlim(a / X, b / X); ax.set_ylim(1.3, 10.0); ax.set_xlabel(f'{c} position (kb)'); ax.set_title(title, loc='left', fontsize=11.5)
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.tick_params(axis='y', length=0)
    ax.ticklabel_format(axis='x', style='plain', useOffset=False)


def run_zoom(T, G, locus, run, window, path, args):
    c = locus['chrom']; lo, hi = locus['start0'], locus['end']
    runs = sorted([r for r in T[(G, 'RUN')] if r['locus_id'] == locus['label']], key=lambda r: r['start0'])
    if window: a, b = window
    elif run: a, b = run['start0'] - 2000, run['end'] + 2000
    else:
        dom = [r for r in runs if r['family'] == locus['family']]
        a, b = dom[0]['start0'] - 1000, (dom[1]['end'] if len(dom) > 1 else dom[0]['end']) + 1000
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 11.5), gridspec_kw=dict(height_ratios=[1, 1.25])); fig.subplots_adjust(left=0.22, right=0.97, top=0.865, bottom=0.17, hspace=0.36)
    pad = max(2000, (hi - lo) * 0.01)
    zoom_panel(ax1, T, G, c, lo - pad, hi + pad, False, f'(a) whole locus {locus["label"]}, class {locus["status"]} ({(hi - lo) / 1e3:.0f} kb); shaded = detail window')
    ax1.axvspan(a / 1e3, b / 1e3, color=COL['highlight'], zorder=0)
    zoom_panel(ax2, T, G, c, a, b, True, f'(b) detail {c}:{a:,}-{b:,} ({(b - a) / 1e3:.1f} kb)' + (f', run {run["run_id"]}' if run else ''))
    fig.text(0.02, 0.975, f'{SPI[G]}: run zoom of {locus["label"]} ({c.split("_")[-1]}, {locus["family"]}-dominated, class {locus["status"]})', fontsize=13, fontweight='bold', va='top')
    fig.text(0.02, 0.945, 'run strand = family-oriented (runs of classified loci) or catalogue reverse fraction; monomer copies = confident copies (identity >= 80 %),'
             '\nstrand oriented on the family representative; (motif)n labels = (motif) and repeat count n on the + strand (GT / CT = reverse of AC / AG)', fontsize=9, va='top')
    h = [Patch(color=COL['Sat03'], label=f'{G}Sat03 run / monomer'), Patch(color=COL['named family'], label='other named SAT run'), Patch(color=COL['mono_other'], label='other monomer copy'),
         Patch(color=COL['AC-rich low-complexity'], label='AC-rich run / (AC)n tract'), Patch(color=COL['AG-rich low-complexity'], label='AG-rich run / (AG)n tract'),
         Patch(color=COL['other micro / low-complexity'], label='other micro run / (AT)n, (CG)n'), Patch(color=COL['RTE'], label='RTE LINE hit (> + / < -)'),
         Patch(color=COL['INS'], label='~6-kb insert hit (> + / < -)'), Patch(color=COL['TE'], label='EDTA TE (provisional)'),
         Patch(facecolor=COL['AC'], hatch='////', alpha=0.6, label='EDTA TE_00002102_LTR hit = (AC)n tract only'), Patch(facecolor=COL['TEcomp'], hatch='xx', label='composite (ACAG)n/(AG)n unit'),
         Patch(facecolor='white', hatch='xxx', edgecolor=COL['GAP'], label='assembly gap (FASTA N)')]
    h += [Patch(color=E_STATUS_COL[s], label=f'E (provisional v4): {s.replace("E: ", "")}') for s in E_STATUS_ORDER]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.02, 0.015), ncol=3, fontsize=8.4, frameon=False)
    stamp(fig)
    fig.savefig(path, dpi=450); plt.close(fig)
    manifest(path, args, f'{G} {c}:{lo}-{hi} locus {locus["label"]}; detail {a}-{b}')


# ----------------------------------------------------------------------------------------------------------------- networks
def network(G, loci_keys, level, args, path, scope_txt, all_order=False):
    LOC = {(r['genome'], r['locus_id']): r for r in FAG.rd(f'{ARCH}/loci.tsv')}
    F = collections.defaultdict(list)
    for r in FAG.rd(f'{ARCH}/features.tsv'): F[(r['genome'], r['locus_id'])].append(r)
    Tk = {}
    for k, rows in F.items():
        if not all_order and k not in loci_keys: continue
        rows.sort(key=lambda r: int(r['order'])); t = FAG.orient(FAG.tokens(rows, level), LOC[k]['strand_major'])
        if len(t) >= 2: Tk[k] = t
    sel = [k for k in Tk if k in loci_keys]
    O = collections.Counter()
    for k in sel: O.update(FAG.edges(Tk[k]))
    ntok = sum(len(Tk[k]) for k in sel)
    evaluable = ntok >= 30 and any(n >= args.min_count for n in O.values())
    Z = {}
    if evaluable:
        rng = random.Random(args.seed); eid = {e: i for i, e in enumerate(O)}
        NO = np.zeros((len(O), args.perm), dtype=np.int32); NS = np.zeros((len(O), args.perm), dtype=np.int32); selset = set(sel)
        for k, t in Tk.items():                                          # same loop and rng use as feature_association_graph.py
            ri = [i for i, x in enumerate(t) if x[3]]; oi = [i for i, x in enumerate(t) if not x[3]]
            for j in range(args.perm):
                p = list(t); rr = [t[i] for i in ri]; oo = [t[i] for i in oi]; rng.shuffle(rr); rng.shuffle(oo)
                for i, x in zip(ri, rr): p[i] = x
                for i, x in zip(oi, oo): p[i] = x
                q = [x if x[3] or x[2] == '.' or rng.random() < 0.5 else (x[0], x[1], FAG.flip(x[2]), x[3]) for x in t]
                if k not in selset: continue
                for arr, seq in ((NO, p), (NS, q)):
                    for e, n in FAG.edges(seq).items():
                        i = eid.get(e)
                        if i is not None: arr[i, j] += n
        for e, i in eid.items():
            n = O[e]; res = []
            for nm, v in (('order', NO[i].astype(float)), ('strand', NS[i].astype(float))):
                z = (n - v.mean()) / v.std() if v.std() > 0 else (0.0 if n == v.mean() else float('inf')); res.append((nm, z))
            Z[e] = res
    rows = []
    for e, n in O.most_common():
        zs = dict(Z.get(e, [])); over = [nm for nm, z in Z.get(e, []) if n >= args.min_count and z >= args.z]
        rows.append(dict(level=level, genome=G, scope=scope_txt, edge=f'{e[1]}{e[2]} -> {e[4]}{e[5]}', from_kind=e[0], to_kind=e[3], observed=n,
                         z_order=round(zs['order'], 2) if 'order' in zs and math.isfinite(zs['order']) else ('inf' if 'order' in zs else 'not evaluated'),
                         z_strand=round(zs['strand'], 2) if 'strand' in zs and math.isfinite(zs['strand']) else ('inf' if 'strand' in zs else 'not evaluated'), over_represented=';'.join(over)))
    write_tsv(path[:-4] + '_edges.tsv', rows, comments=[f'{STAMP}; {scope_txt}; tokens {ntok}; loci {len(sel)}; null evaluated: {evaluable}; perm {args.perm}; seed {args.seed}'])
    draw_net(G, rows, level, args, path, scope_txt, ntok, len(sel), evaluable)
    manifest(path, args, f'{G} {scope_txt}', {'n_loci': len(sel), 'n_tokens': ntok, 'n_edges': len(rows), 'null_evaluated': evaluable,
                                              'permutation_scope': 'per locus, null counts summed over the loci of the scope' + ('; rng stream over all loci of both genomes (original order)' if all_order else '')})
    return rows


def draw_net(G, rows, level, args, path, scope_txt, ntok, nloc, evaluable):
    import networkx as nx
    top = 30; srt = sorted(rows, key=lambda r: (-r['observed'], r['edge']))
    E = [r for r in srt if r['observed'] >= 2][:top]                      # count-1 adjacencies are listed in the _edges.tsv, not drawn
    if len(E) < 6: E = srt[:12]
    g = nx.DiGraph(); kinds = {}
    for r in E:
        u, v = r['edge'].split(' -> '); kinds[u] = r['from_kind']; kinds[v] = r['to_kind']; g.add_edge(u, v, n=r['observed'], over=r['over_represented'])
    nodes_all = set()
    for r in rows: u, v = r['edge'].split(' -> '); nodes_all |= {u, v}
    fig, ax = plt.subplots(figsize=(10, 8.6)); fig.subplots_adjust(left=0.02, right=0.98, top=0.86, bottom=0.2); ax.axis('off')
    for W in (24.0, 34.0, 46.0, 60.0):
        pos = {}; cen = {}; x0 = y0 = rowh = 0.0
        comps = sorted(nx.weakly_connected_components(g), key=lambda c: (-len(c), sorted(c)[0]))
        for cs in comps:
            n = len(cs); rad = 0.9 + (0.42 if n >= 8 else 0.3) * n; wc = 2 * rad + 5.2
            if x0 + wc > W and x0 > 0: x0 = 0.0; y0 -= rowh + 2.0; rowh = 0.0
            cx, cy = x0 + wc / 2, y0 - rad; und = g.to_undirected(); order = sorted(cs)
            walk = [max(order, key=lambda v: und.degree(v))]; left = set(order) - set(walk)
            while left:
                nb = [(und[walk[-1]][v].get('n', 0), v) for v in und[walk[-1]] if v in left]
                nxt = max(nb)[1] if nb else sorted(left)[0]; walk.append(nxt); left.discard(nxt)
            hub = walk[0]
            dg = sorted((und.degree(v) for v in cs), reverse=True)
            if n >= 5 and dg[0] >= 0.6 * (n - 1) and dg[1] <= 0.5 * dg[0]:                  # star-like component: hub in the centre, the rest on a circle
                pos[hub] = (cx, cy); cen[hub] = (cx, cy + 1.0); rest = walk[1:]
                for i, v in enumerate(rest):
                    ang = math.pi / 2 - 2 * math.pi * i / len(rest); pos[v] = (cx + rad * math.cos(ang), cy + rad * math.sin(ang)); cen[v] = (cx, cy)
            else:
                for i, v in enumerate(walk):
                    ang = math.pi / 2 - 2 * math.pi * i / max(1, n); pos[v] = (cx + rad * math.cos(ang), cy + rad * math.sin(ang)); cen[v] = (cx, cy)
            x0 += wc; rowh = max(rowh, 2 * rad)
        ys_ = [p_[1] for p_ in pos.values()]; xs_ = [p_[0] for p_ in pos.values()]
        if not pos or (max(ys_) - min(ys_) + 2) <= 0.62 * (max(xs_) - min(xs_) + 4.4): break
    mx = max([d['n'] for *_, d in g.edges(data=True)] or [1])
    for u, v, d in g.edges(data=True):
        col = '#c0392b' if 'strand' in d['over'] else ('#1f4e9c' if 'order' in d['over'] else '#b5b5b5'); w = 0.8 + 4.0 * math.log1p(d['n']) / math.log1p(mx)
        if u == v:
            x, y = pos[u]; dx, dy = x - cen[u][0], y - cen[u][1]; nr = math.hypot(dx, dy) or 1; dx, dy = dx / nr, dy / nr
            ax.add_patch(plt.Circle((x - 0.17 * dx, y - 0.17 * dy), 0.17, fill=False, color=col, lw=w)); ax.text(x - 0.45 * dx, y - 0.45 * dy, str(d['n']), fontsize=8.5, color=col, ha='center', va='center')
        else:
            ax.annotate('', xy=pos[v], xytext=pos[u], arrowprops=dict(arrowstyle='-|>', color=col, lw=w, shrinkA=10, shrinkB=10, mutation_scale=10 + 2 * w, connectionstyle='arc3,rad=0.25'))
            (x1, y1), (x2, y2) = pos[u], pos[v]; cxp, cyp = (x1 + x2) / 2 + 0.25 * (y2 - y1), (y1 + y2) / 2 - 0.25 * (x2 - x1)
            m = (0.25 * x1 + 0.5 * cxp + 0.25 * x2, 0.25 * y1 + 0.5 * cyp + 0.25 * y2)   # label on the arc midpoint (arc3 rad 0.18): reciprocal edges on opposite sides
            ax.text(*m, str(d['n']), fontsize=8.5, color=col, ha='center', va='center', bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=0.85))
    for v in g.nodes:
        ax.scatter(*pos[v], s=140, color=FAG.KCOL[kinds[v]], edgecolor='white', lw=0.8, zorder=3)
        dx, dy = pos[v][0] - cen[v][0], pos[v][1] - cen[v][1]; nr = math.hypot(dx, dy) or 1; dx, dy = dx / nr, dy / nr
        ax.text(pos[v][0] + 0.16 * dx, pos[v][1] + 0.16 * dy, v, fontsize=9, ha='left' if dx > 0.3 else ('right' if dx < -0.3 else 'center'),
                va='bottom' if dy > 0.3 else ('top' if dy < -0.3 else 'center'), zorder=5, bbox=dict(boxstyle='round,pad=0.1', fc='white', ec='none', alpha=0.85))
    if pos:
        xs = [p[0] for p in pos.values()]; ys = [p[1] for p in pos.values()]; ax.set_xlim(min(xs) - 4.5, max(xs) + 4.5); ax.set_ylim(min(ys) - 1.0, max(ys) + 0.8)
    ax.set_aspect('equal', adjustable='datalim')
    fig.text(0.02, 0.975, f'{SPI[G]}: {level} adjacency network, {scope_txt}', fontsize=13, fontweight='bold', va='top')
    ntest = sum(1 for r in rows if r['observed'] >= args.min_count)
    sub = (f'{nloc} {"locus" if nloc == 1 else "loci"} with >= 2 tokens, {ntok} tokens, {len(nodes_all)} nodes, {len(rows)} distinct edges ({sum(r["observed"] for r in rows)} adjacencies); drawn: top {len(E)} edges, {g.number_of_nodes()} nodes'
           + '\n' + (f'nulls evaluated: {args.perm} permutations per locus, summed over the scope (seed {args.seed}); {ntest} edges with count >= {args.min_count}; no multiple-testing correction'
                     if evaluable else 'null not evaluated (< 30 tokens or no edge with count >= min-count): numbers are raw adjacency counts only'))
    fig.text(0.02, 0.935, sub, fontsize=9.5, va='top')
    kinds_used = sorted(set(kinds.values()))
    h = [Line2D([], [], marker='o', ls='', color=FAG.KCOL[k], ms=9, label=('interruption: class | top TE family' if (k == 'int' and level == 'coarse') else FAG.KNAME[k])) for k in kinds_used]
    if evaluable:
        h += [Line2D([], [], color='#c0392b', lw=3, label=f'over-represented vs strand null (z >= {args.z:g}, count >= {args.min_count}; may also pass order null)'),
              Line2D([], [], color='#1f4e9c', lw=3, label=f'over-represented vs order null only (z >= {args.z:g}, count >= {args.min_count})'),
              Line2D([], [], color='#b5b5b5', lw=3, label='not over-represented; number = adjacency count, width ~ log count')]
    else:
        h += [Line2D([], [], color='#b5b5b5', lw=3, label='adjacency (null not evaluated); number = count, width ~ log count')]
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.02, 0.05), ncol=2, fontsize=8.8, frameon=False)
    fig.text(0.02, 0.022, 'each locus read along the + strand of its dominant satellite; + / - = feature strand in that reading; adjacency only (no bp distance);' + chr(10) + 'drawn = top 30 edges with count >= 2 (top 12 by count when fewer than 6 such edges); every edge with its z in the _edges.tsv next to this PNG', fontsize=8, color='#555')
    stamp(fig)
    fig.savefig(path, dpi=450); plt.close(fig)


# ----------------------------------------------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('--species', required=True, choices=['Mac', 'Gar'])
    ap.add_argument('--scope', required=True, choices=['run', 'chromosome', 'genome']); ap.add_argument('--id', default=''); ap.add_argument('--lg', default='')
    ap.add_argument('--window', default=''); ap.add_argument('--perm', type=int, default=300); ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--min-count', type=int, default=5); ap.add_argument('--z', type=float, default=3.0); ap.add_argument('--levels', nargs='+', default=['coarse', 'fine'])
    ap.add_argument('--out', default='')
    a = ap.parse_args(); G = a.species; T = load_table()
    loci = {r['label']: r for r in T[(G, 'LOCUS')]}
    locus = run = None
    if a.id:
        if a.id in loci: locus = loci[a.id]
        else:
            run = next((r for r in T[(G, 'RUN')] if r['run_id'] == a.id), None)
            if run is None: sys.exit(f'unknown id {a.id}')
            locus = loci.get(run['locus_id'])
            if locus is None: sys.exit(f'run {a.id} belongs to unclassified array {run["locus_id"]}: no locus view')
    tag = {'run': a.id, 'chromosome': (a.lg or '') + (f'_{a.id}' if a.id else ''), 'genome': 'all'}[a.scope]
    out = a.out or f'{FIG}/multiscale/{G}_{a.scope}_{tag}'; os.makedirs(out, exist_ok=True)
    win = tuple(int(x) for x in a.window.split('-')) if a.window else None
    made = []
    if a.scope == 'run':
        if locus is None: sys.exit('--scope run needs --id')
        p = f'{out}/{G}_{a.id}_chromosome_overview.png'; chrom_overview(T, G, locus['chrom'], (locus['start0'], locus['end'], locus['label']), p, a); made.append(p)
        p = f'{out}/{G}_{a.id}_run_zoom.png'; run_zoom(T, G, locus, run, win, p, a); made.append(p)
        keys = {(G, locus['label'])}; sc = f'locus {locus["label"]} ({locus["chrom"].split("_")[-1]})'
    elif a.scope == 'chromosome':
        c = next((x for x in Fasta(FA.replace('{G}', G)).idx if x.endswith('_' + a.lg)), None)
        if c is None: sys.exit(f'unknown LG {a.lg}')
        p = f'{out}/{G}_{a.lg}_chromosome_overview.png'; chrom_overview(T, G, c, (locus['start0'], locus['end'], locus['label']) if locus else None, p, a); made.append(p)
        keys = {(G, r['label']) for r in T[(G, 'LOCUS')] if r['chrom'] == c}; sc = f'chromosome {a.lg} ({len(keys)} classified loci)'
    else:
        p = f'{out}/{G}_genome_overview.png'; genome_overview(T, G, p, a); made.append(p)
        keys = {(G, r['label']) for r in T[(G, 'LOCUS')]}; sc = f'genome ({len(keys)} classified loci)'
    for lev in a.levels:
        p = f'{out}/{G}_{a.scope}_{tag}_network_{lev}.png'; network(G, keys, lev, a, p, sc, all_order=(a.scope == 'genome')); made.append(p)
    for p in made: print(p)


if __name__ == '__main__':
    main()
