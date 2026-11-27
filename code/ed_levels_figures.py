#!/usr/bin/env python3
"""ed_levels_figures.py (2026-11-19): Extended Data figures that show the SatChain satellite-DNA classification level by level,
from the small to the large scale (as satellite DNA is annotated: monomer -> larger units -> spacers / TE):

  ED_LEV1  inside the monomer: length forms, indel events, linked positions, position labels (scale ladder)
  ED_LEV2  base changes: inherited (letter-tree branches) and new (single-copy) changes, spectrum, edge excess, no depth-free rate
  ED_LEV3  family -> subfamily -> letter -> variant: counts, family cut, gap cut, positional test, one worked family, letter tree
           (then the existing ED MON1 and MON2: monomer classes of one array)
  ED_LEV4  higher-order units and hidden multiples: n-mers, plain multiples, nulls, bp, origin, MacSat168 slots, GarSat273 phase
  ED_LEV5  composite unit and junction: unit = satellite block + spacer, core / accessory parts, junctions, spacer vs flank
           divergence, spacer sharing by subfamily, the copied block of the MacSat168 array
           (then the existing ED SPC1)
  ED_LEV6  array architecture: four axes, classes with one example strip each, loci per class, largest satellite DNA region per
           chromosome, the P / I decision, Gar vs Mac contrast of the 03 satellite
           (then the existing ED RTE1)

Every number is drawn from the tables of a SatChain run tree; nothing is typed in by hand except the example names (overridable).
Tables and columns are looked up by name (glob under --root, newest dated folder first; columns by header), so the same script runs
on another run tree (e.g. --root F:\\data\\satellite_FISH\\satchain_v4.9_2026-11-18) once its tables exist. A missing input leaves a
labelled empty panel instead of stopping the figure.

usage (no argument needed):  python -E -P ed_levels_figures.py
      [--root DIR] [--out DIR] [--only LEV1,LEV4] [--dpi 450] [--set key=path ...] [--label "SatChain v4.8 (provisional)"]
      [--p_example LOCUS] [--hor_family MacSat168] [--plain_family GarSat273] [--worked_family MacSat03] [--ladder_array Gar_SAT01307]
--set overrides one input (keys: see INPUTS; use {G} for the genome). Outputs ED_LEVn.png (450 dpi) + .pdf, ED_levels_overview.png,
inputs_used.tsv. Read-only on the run tree. Windows Python; one process; peak RAM about 400 MB."""
import os, sys, glob, re, argparse, datetime, collections, math, io
import numpy as np, pandas as pd
import matplotlib
import matplotlib.ticker
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch, Polygon
from matplotlib.lines import Line2D
from matplotlib.colors import ListedColormap

TODAY = datetime.date.today().isoformat()
HERE = os.path.dirname(os.path.abspath(__file__))
DEF_ROOT = os.path.dirname(HERE) if os.path.basename(HERE) == 'code' else r'F:\data\satellite_FISH\satchain_v4.8_fresh_2026-11-15'
DEF_OUT = r'F:\data\manuscript_ready\_repetitive\ED_levels_2026-11-19'
GEN = ['Gar', 'Mac']
BSL = chr(92)
SPN = {'Gar': r'$\it{C.\ gariepinus}$', 'Mac': r'$\it{C.\ macrocephalus}$'}

# ------------------------------------------------------------------ inputs (glob relative to --root; {G} = genome)
INPUTS = {
    # array level
    'axes_loci': 'architecture_run_*/axes_loci.tsv',
    'level1_runs': 'architecture_run_*/level1_runs.tsv',
    'level2_parts': 'architecture_run_*/level2_parts.tsv',
    'pi_table': 'architecture_run_*/P_I_decision_table.tsv',
    'axes_thresholds': 'architecture_run_*/axes_thresholds.tsv',
    'core_parts': 'architecture_run_*/detector_core_parts.tsv',
    # composite unit
    'p3_ages': 'patterns_*/P3_spacer_backbone/ages_per_locus.tsv',
    'p3_junctions': 'patterns_*/P3_spacer_backbone/junction_frames.tsv',
    'p3_pairs': 'patterns_*/P3_spacer_backbone/pair_window_sharing_filtered.tsv',
    'p3_states': 'patterns_*/P3_spacer_backbone/locus_states.tsv',
    'copied_block': 'exploratory_context_*/end_view/*_copied_block.tsv',
    # higher-order units
    'p1_scan': 'patterns_*/P1_hidden_multiples/scan_raw_{G}.tsv',
    'p1_null': 'patterns_*/P1_hidden_multiples/null_raw_{G}.tsv',
    'p1_category': 'patterns_*/P1_hidden_multiples/category_bp.tsv',
    'p1_origin': 'patterns_*/P1_hidden_multiples/pipeline_origin.tsv',
    'p1_calls': 'patterns_*/P1_hidden_multiples/calls_{G}.tsv',
    'p1_phase': 'patterns_*/P1_hidden_multiples/phase_array_*.tsv',
    'p1_phase_strings': 'patterns_*/P1_hidden_multiples/phase_array_*_strings.txt',
    'sub_positions': 'exploratory_context_*/array_view/*_subunit_positions.tsv',
    'sub_rows': 'exploratory_context_*/array_view/*_subunit_rows.tsv',
    # monomer hierarchy
    'families': 'denovo_final_*/{G}/families.tsv',
    'subfamilies': 'denovo_final_*/{G}/subfamilies.tsv',
    'letters': 'denovo_final_*/{G}/letters.tsv',
    'letter_variants': 'denovo_final_*/{G}/letter_variants.tsv',
    'classes_families': 'denovo_final_*/{G}/classes_families.tsv',
    'sampled_copies': 'denovo_final_*/{G}/sampled_copies.tsv',
    'copy_variants': 'denovo_final_*/{G}/copy_variants.tsv',
    'diag_positions': 'denovo_final_*/{G}/diagnostic_positions.tsv',
    'representatives': 'denovo_final_*/{G}/family_representatives.fa',
    'cut_curve': 'cut_curve_*/cut_curve_{G}.tsv',
    'gapcut': 'gapcut_*/{G}/family_gap_cut.tsv',
    'tree_tips': 'letter_trees_*/{G}/tips.tsv',
    'tree_nwk': 'letter_trees_*/{G}/{F}.nwk',
    # inside the monomer
    'p4_summary': 'patterns_*/P4_length_variants/summary_numbers.tsv',
    'p4_events': 'patterns_*/P4_length_variants/defs*/{G}/events.tsv',
    'p4_lenhist': 'patterns_*/P4_length_variants/defs*/{G}/length_hist.tsv',
    'p4_lenfam': 'patterns_*/P4_length_variants/defs*/{G}/length_families.tsv',
    'ladder': 'exploratory_context_*/scale_ladder/*_ladder.tsv',
    'ladder_pos': 'exploratory_context_*/scale_ladder/*_positions.tsv',
    # base changes
    'p9_spectrum': 'patterns_*/P9_variation_regimes/spectrum.tsv',
    'p9_tests': 'patterns_*/P9_variation_regimes/tests_location_sequence.tsv',
    'p9_rates': 'patterns_*/P9_variation_regimes/arrays_rates_{G}.tsv',
    'p5_rank': 'patterns_*/P5_run_end_copies/T1_by_rank.tsv',
    # second subfamily level (subfamily_level2.py) and orders of repetition
    'l2_nodes': 'subfamily_level2_*/{G}/nodes.tsv',
    'l2_classes': 'subfamily_level2_*/{G}/class_nodes.tsv',
    'l2_copies': 'subfamily_level2_*/{G}/copy_nodes.tsv',
    'composite_units': 'architecture_run_*/composite_units.tsv',
    'unit_blocks': 'architecture_run_*/unit_blocks.tsv',
    'unit_blocks_summary': 'architecture_run_*/unit_blocks_summary.tsv',
    'level4_type_order': 'architecture_run_*/level4_type_order.tsv',
    'p1_labels': 'patterns_*/P1_hidden_multiples/class_labels_{G}.tsv',
    'p9_order': 'patterns_*/P9_variation_regimes/order_arrays_{G}.tsv',
    'chrom_sizes': r'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.chrom.sizes',
}

A = None            # parsed arguments
USED = collections.defaultdict(list)     # figure -> [(key, path)]
CUR = ['']          # current figure id


def resolve(key, G='', F=''):
    pat = A.sets.get(key, INPUTS[key])
    pat = pat.replace('{G}', G).replace('{F}', F)
    if os.path.isabs(pat):
        hits = glob.glob(pat)
    else:
        hits = glob.glob(os.path.join(A.root, pat))
    hits = [h for h in hits if '.bak' not in h and os.path.isfile(h)]
    # a pattern part 'name_*' means a dated folder 'name_YYYY-MM-DD'; other folders that share the prefix (scratch, tests,
    # re-runs with a letter suffix) are used only when no exactly dated folder exists
    parts = pat.replace(BSL, '/').split('/')

    def dated(h):
        hp = h.replace(BSL, '/').split('/')[-len(parts):]
        for a_, b_ in zip(parts, hp):
            if a_.endswith('_*') and not re.fullmatch(re.escape(a_[:-1]) + r'\d{4}-\d{2}-\d{2}', b_):
                return False
        return True
    exact = [h for h in hits if dated(h)]
    hits = exact or hits
    if not hits:
        return None
    hits.sort(key=lambda p: (os.path.dirname(p), os.path.getmtime(p)), reverse=True)   # newest dated folder first
    if A.ladder_array and key in ('ladder', 'ladder_pos'):
        pref = [h for h in hits if A.ladder_array in os.path.basename(h)]
        hits = pref or hits
    if key in ('p1_phase', 'p1_phase_strings') and A.plain_family:
        pref = [h for h in hits if A.plain_family in os.path.basename(h)]
        hits = pref or hits
    if key in ('sub_positions', 'sub_rows', 'copied_block') and A.hor_family:
        pref = [h for h in hits if A.hor_family in os.path.basename(h)]
        hits = pref or hits
    p = hits[0]
    USED[CUR[0]].append((key + (f'[{G}]' if G else '') + (f'[{F}]' if F else ''), p))
    return p


def rd(key, G='', F='', **kw):
    p = resolve(key, G, F)
    if p is None:
        return None
    kw.setdefault('sep', '\t')
    kw.setdefault('low_memory', False)
    return pd.read_csv(p, **kw)


def C(df, *names):
    """first column of df whose name matches one of names (exact, then case-insensitive, then prefix)"""
    if df is None:
        return None
    for n in names:
        if n in df.columns:
            return n
    low = {c.lower(): c for c in df.columns}
    for n in names:
        if n.lower() in low:
            return low[n.lower()]
    for n in names:
        for c in df.columns:
            if c.lower().startswith(n.lower()):
                return c
    return None


# ------------------------------------------------------------------ style
INK, INK2, GRID, EDGE, LIGHT = '#1b1b1b', '#5b5b5b', '#d9d6cf', '#9a9890', '#e9edf0'
RED, BLUE, TEAL, AMBER = '#d9482f', '#2f7fc1', '#2a9d8f', '#e8a33a'
GCOL = {'Gar': '#2f7fc1', 'Mac': '#e8862a'}
GMARK = {'Gar': 'o', 'Mac': '^'}
NUC = {'A': '#2e8b57', 'C': '#3a5bd9', 'G': '#d4886a', 'T': '#c0392b', '-': '#d9dcde'}
CLASS_ORDER = ['composite, regular units', 'composite, uneven blocks', 'interrupted insertive', 'interrupted heterogeneous',
               'mixed families', 'continuous', 'continuous multi-variant', 'scattered', 'single run', 'gene array', 'unclassified']
CLASS_COL = {'composite, regular units': '#d9482f', 'composite, uneven blocks': '#f4a582', 'interrupted insertive': '#e377c2',
             'interrupted heterogeneous': '#8c564b', 'mixed families': '#bcbd22', 'continuous': '#2f7fc1',
             'continuous multi-variant': '#7fb8e6', 'scattered': '#8b64ae', 'single run': '#7f7f7f', 'gene array': '#1b9e77',
             'unclassified': '#d9d6cf'}
CLASS_LET = {'composite, regular units': 'P', 'composite, uneven blocks': 'I', 'interrupted insertive': 'I',
             'interrupted heterogeneous': 'I', 'mixed families': 'I', 'continuous': 'C', 'continuous multi-variant': 'V',
             'scattered': 'S', 'single run': 'R', 'gene array': 'G', 'unclassified': '-'}
CLASS_DEF = {'composite, regular units': 'recurrent spacer; >= 4 units, >= 70 % of unit lengths within 25 % of the median',
             'composite, uneven blocks': 'recurrent spacer; unit lengths uneven (< 70 % within 25 %)',
             'interrupted insertive': '1-3 interruptions between >= 5-kb runs of one family; not recurrent',
             'interrupted heterogeneous': '>= 4 interruptions, < 50 % share a sequence; runs 30-80 % of span',
             'mixed families': 'no family >= 90 % of the run sequence; no repeated unit',
             'continuous': 'runs >= 80 % of span; one subfamily (second < 10 %)',
             'continuous multi-variant': 'runs >= 80 % of span; second subfamily >= 10 % or several families',
             'scattered': '>= 3 runs covering < 30 % of span; no recurrent spacer',
             'single run': 'one run (assembly gaps do not split it)',
             'gene array': 'tandem RNA-gene runs (5S, tRNA, snRNA) >= 50 % of run sequence',
             'unclassified': 'meets no definition on at least one axis'}
W_IN, H_IN = 7.2, 9.0


def style():
    plt.rcParams.update({'font.family': 'Arial', 'font.size': 6.5, 'axes.labelsize': 6.5, 'axes.titlesize': 7, 'xtick.labelsize': 6,
                         'ytick.labelsize': 6, 'legend.fontsize': 6, 'axes.edgecolor': EDGE, 'axes.linewidth': 0.5,
                         'xtick.color': INK2, 'ytick.color': INK2, 'text.color': INK, 'axes.labelcolor': INK, 'pdf.fonttype': 42,
                         'ps.fonttype': 42, 'xtick.major.width': 0.5, 'ytick.major.width': 0.5, 'xtick.major.size': 2,
                         'ytick.major.size': 2, 'savefig.facecolor': 'white', 'legend.frameon': False, 'mathtext.default': 'regular',
                         'hatch.linewidth': 0.4})


def despine(ax, left=True):
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    if not left:
        ax.spines['left'].set_visible(False)


def new_fig(h=H_IN):
    return plt.figure(figsize=(W_IN, h))


def ax_at(fig, x0, y0, w, h, **kw):
    """axes in inches from the bottom-left corner of the figure"""
    W, H = fig.get_size_inches()
    return fig.add_axes([x0 / W, y0 / H, w / W, h / H], **kw)


def plabel(fig, ax, L, title, dx=0.32, dy=0.07):
    """bold panel letter + one plain title line above the axes (dx, dy in inches)"""
    W, H = fig.get_size_inches()
    b = ax.get_position()
    x = b.x0 - dx / W
    y = b.y1 + dy / H
    fig.text(x, y, L, fontsize=8.5, fontweight='bold', va='bottom', ha='left')
    fig.text(x + 0.16 / W, y + 0.004 / H, title, fontsize=7, va='bottom', ha='left')


def missing(ax, what):
    ax.text(0.5, 0.5, f'input not found:\n{what}', ha='center', va='center', fontsize=6, color=INK2, transform=ax.transAxes)
    ax.set_xticks([]); ax.set_yticks([])


def footer(fig, fid, extra=''):
    W, H = fig.get_size_inches()
    rel = []
    for k, p in USED[fid]:
        try:
            r = os.path.relpath(p, A.root)
        except ValueError:
            r = p
        rel.append(r.replace('\\', '/'))
    rel = [re.sub(r'(?<=/)(Gar|Mac)(?=/)', '<G>', re.sub(r'_(Gar|Mac)(?=[._])', '_<G>', r)) for r in rel]
    seen = []
    for r in rel:
        if r not in seen:
            seen.append(r)
    txt = (f'{A.label}. Sources (run tree {os.path.basename(A.root)}): ' + '; '.join(seen) +
           f'. Code: code/ed_levels_figures.py, {TODAY}.' + (' ' + extra if extra else ''))
    import textwrap
    fig.text(0.18 / W, 0.06 / H, '\n'.join(textwrap.wrap(txt, 210)), fontsize=4.6, color=INK2, va='bottom', ha='left')


def save(fig, name):
    os.makedirs(A.out, exist_ok=True)
    fig.savefig(os.path.join(A.out, name + '.png'), dpi=A.dpi)
    fig.savefig(os.path.join(A.out, name + '.pdf'))
    plt.close(fig)
    print('wrote', name, flush=True)


def lum(hexcol):
    h = hexcol.lstrip('#')
    r, g, b = (int(h[i:i + 2], 16) / 255 for i in (0, 2, 4))
    return 0.299 * r + 0.587 * g + 0.114 * b


def txtcol(c):
    return 'white' if lum(c) < 0.55 else INK


def sumnum(df, G, q):
    """value of one quantity in a (genome, quantity, value) summary table"""
    if df is None:
        return np.nan
    gc, qc, vc = C(df, 'genome'), C(df, 'quantity', 'name'), C(df, 'value')
    s = df[(df[gc] == G) & (df[qc] == q)]
    if s.empty:
        return np.nan
    try:
        return float(s[vc].iloc[0])
    except ValueError:
        return np.nan


# ================================================================== LEV1: inside the monomer and positions
def fig_monomer(fid):
    FH = 8.6
    fig = new_fig(FH)
    S = rd('p4_summary')
    yA, hA = 6.95, 1.3
    yD, hD = 4.85, 1.25
    # ---- A unit-length classes of the worked family
    fam = A.worked_family
    G0 = 'Mac' if fam.startswith('Mac') else 'Gar'
    ax = ax_at(fig, 0.55, yA, 1.75, hA)
    lh = rd('p4_lenhist', G0)
    lfm = rd('p4_lenfam', G0)
    if lh is None:
        missing(ax, 'length_hist.tsv')
    else:
        f, lv, gr, lb, cp = C(lh, 'family'), C(lh, 'level'), C(lh, 'group'), C(lh, 'length_bp'), C(lh, 'copies')
        d = lh[(lh[f] == fam) & (lh[lv] == 'all')]
        md = d.loc[d[cp].idxmax(), lb]
        d = d[(d[lb] >= md - 30) & (d[lb] <= md + 20)]
        ax.bar(d[lb], d[cp], width=0.9, color=TEAL, lw=0)
        modes = []
        if lfm is not None:
            r = lfm[lfm[C(lfm, 'family')] == fam]
            if len(r):
                r = r.iloc[0]
                modes = list(zip([int(x) for x in str(r[C(lfm, 'class_modes')]).split(';')], [float(x) for x in str(r[C(lfm, 'class_shares')]).split(';')]))
        hmap = dict(zip(d[lb], d[cp]))
        for k, (m, sh) in enumerate(modes[:4]):
            h = hmap.get(m, 1)
            ax.annotate(f'{m} bp\n{sh * 100:.0f} %', xy=(m, h * 1.2), xytext=(m + (0 if k == 0 else (-9 if m < modes[0][0] else 9)), h * (6 if k == 0 else 25)),
                        ha='center', fontsize=5.2, arrowprops=dict(arrowstyle='-', lw=0.4, color=INK2))
        ax.set_yscale('log')
        ax.set_ylim(0.8, d[cp].max() * 40)
        ax.set_xlabel('unit length of the copy (bp)')
        ax.set_ylabel('copies (log scale)')
        despine(ax)
    plabel(fig, ax, 'a', f'Length classes of {fam}', dx=0.5)
    # ---- B a length form: two sibling groups that differ by one indel
    ax = ax_at(fig, 2.85, yA, 1.75, hA)
    lf = A.length_form_family
    G1 = 'Mac' if lf.startswith('Mac') else 'Gar'
    lh1 = rd('p4_lenhist', G1)
    if lh1 is None:
        missing(ax, 'length_hist.tsv')
    else:
        f, lv, gr, lb, cp = C(lh1, 'family'), C(lh1, 'level'), C(lh1, 'group'), C(lh1, 'length_bp'), C(lh1, 'copies')
        d = lh1[(lh1[f] == lf) & (lh1[lv] == 'subfamily')]
        groups = sorted(d[gr].unique())
        cols = [TEAL, AMBER, BLUE, RED]
        for i, g in enumerate(groups[:4]):
            e = d[d[gr] == g]
            ax.bar(e[lb], e[cp], width=4, color=cols[i], lw=0, alpha=0.9, label=f'{g} (n = {int(e[cp].sum())})')
            m = e.loc[e[cp].idxmax(), lb]
            ax.text(m, e[cp].max() * 1.04, f'{int(m)} bp', ha='center', va='bottom', fontsize=5.5, color=cols[i])
        ax.set_xlabel('unit length of the copy (bp)')
        ax.set_ylabel('copies')
        ax.legend(loc='upper left', fontsize=5.3, handlelength=1)
        ax.set_ylim(0, d[cp].max() * 1.5 if len(d) else 1)
        despine(ax)
    plabel(fig, ax, 'b', 'A length form: one fixed deletion', dx=0.45)
    # ---- C called indel events by type
    ax = ax_at(fig, 5.25, yA, 1.75, hA)
    types = ['tandem_segment', 'subunit_multiple', 'direct_repeat', 'slippage', 'other']
    tlab = {'tandem_segment': 'tandem segment', 'subunit_multiple': 'sub-unit multiple', 'direct_repeat': 'between direct repeats',
            'slippage': 'slippage', 'other': 'other'}
    tcol = {'tandem_segment': '#c0392b', 'subunit_multiple': '#7b2d8e', 'direct_repeat': AMBER, 'slippage': '#5aa469', 'other': '#5d6d7e'}
    if S is None:
        missing(ax, 'summary_numbers.tsv')
    else:
        x = 0
        xt, xl = [], []
        mx = 0
        for G in GEN:
            for kind, lab in (('called events', 'all'), ('called length events', 'length')):
                b = 0
                for t in types:
                    v = sumnum(S, G, f'{kind}, type {t}')
                    v = 0 if np.isnan(v) else v
                    ax.bar(x, v, bottom=b, color=tcol[t], width=0.8, lw=0)
                    b += v
                ax.text(x, b + 6, f'{int(b)}', ha='center', va='bottom', fontsize=5.3)
                mx = max(mx, b)
                xt.append(x); xl.append(f'{G}\n{lab}')
                x += 1
            x += 0.4
        ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=5.3)
        ax.set_ylabel('called indel events')
        ax.set_ylim(0, mx * 1.75)
        ax.legend(handles=[Patch(color=tcol[t], label=tlab[t]) for t in types], fontsize=4.8, loc='upper left', handlelength=0.8,
                  ncol=2, columnspacing=0.6, bbox_to_anchor=(0.0, 1.03))
        despine(ax)
    plabel(fig, ax, 'c', 'Indel events by type', dx=0.45)
    # ---- D length of the called events
    ax = ax_at(fig, 0.55, yD, 1.75, hD)
    edges = [0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 1e9]
    labs = ['1', '2', '3-4', '5-8', '9-16', '17-32', '33-64', '65-128', '129-256', '>256']
    ok = False
    for G in GEN:
        ev = rd('p4_events', G)
        if ev is None:
            continue
        ok = True
        ce, lc = C(ev, 'called'), C(ev, 'length_bp')
        e = ev[ev[ce] == 1][lc].astype(float)
        h = np.histogram(e, bins=np.array(edges) + 0.5)[0]
        ax.plot(range(len(h)), h, '-o', ms=2.5, lw=1, color=GCOL[G], label=f'{G} (n = {len(e)})')
    if not ok:
        missing(ax, 'events.tsv')
    else:
        ax.set_xticks(range(len(labs))); ax.set_xticklabels(labs, rotation=45, ha='right', fontsize=5.2)
        ax.set_xlabel('event length (bp)', labelpad=1); ax.set_ylabel('called events')
        ax.legend(fontsize=5.3)
        despine(ax)
    plabel(fig, ax, 'd', 'Length of the called indel events', dx=0.45)
    # ---- E what the linked positions are
    ax = ax_at(fig, 2.85, yD, 1.75, hD)
    pcls = ['inside_deletion', 'next_to_indel', 'shift_only', 'with_indel_elsewhere', 'substitution']
    plab = {'inside_deletion': 'inside a deletion', 'next_to_indel': 'next to an indel', 'shift_only': 'alignment shift only',
            'with_indel_elsewhere': 'substitution, indel elsewhere', 'substitution': 'substitution'}
    pcol = {'inside_deletion': '#2b2b2b', 'next_to_indel': '#c0392b', 'shift_only': AMBER, 'with_indel_elsewhere': '#7ab8b0',
            'substitution': '#bab0ac'}
    if S is None:
        missing(ax, 'summary_numbers.tsv')
    else:
        xs = 0; xt, xl = [], []
        for lvq, lvl in (('linked positions, family (subfamily positions)', 'subfamily'),
                         ('linked positions, letter (variant positions)', 'variant')):
            for G in GEN:
                n = sumnum(S, G, lvq)
                b = 0
                for pc in pcls:
                    v = sumnum(S, G, f'{lvq}: {pc}')
                    v = 0 if np.isnan(v) else v / n * 100
                    ax.bar(xs, v, bottom=b, color=pcol[pc], width=0.75, lw=0)
                    b += v
                ax.text(xs, 101, f'n = {int(n)}', ha='center', va='bottom', fontsize=5)
                xt.append(xs); xl.append(f'{G}\n{lvl}')
                xs += 1
            xs += 0.3
        ax.set_xticks(xt); ax.set_xticklabels(xl, fontsize=5.3)
        ax.set_ylabel('% of linked positions')
        ax.set_ylim(0, 112)
        ax.legend(handles=[Patch(color=pcol[p], label=plab[p]) for p in pcls[::-1]], fontsize=5, loc='upper left',
                  bbox_to_anchor=(1.0, 1.0), handlelength=0.8, title='lower three = indel-driven', title_fontsize=5)
        despine(ax)
    plabel(fig, ax, 'e', 'What the linked positions are', dx=0.45)
    # ---- F sibling groups: length, substitutions or both
    yF, hF = 2.9, 0.95
    ax = ax_at(fig, 1.45, yF, 2.9, hF)
    cats = ['length only', 'length + substitutions', 'substitutions only', 'no fixed difference']
    ccol = {'length only': '#c0392b', 'length + substitutions': AMBER, 'substitutions only': '#bab0ac', 'no fixed difference': '#ffffff'}
    if S is None:
        missing(ax, 'summary_numbers.tsv')
    else:
        y = 0; yt, yl = [], []
        for lvl in ('subfamily', 'letter', 'variant'):
            for G in GEN:
                n = sumnum(S, G, f'{lvl} pairs compared')
                b = 0
                for c in cats:
                    v = sumnum(S, G, f'{lvl} pairs: {c}')
                    v = 0 if np.isnan(v) else v
                    ax.barh(y, v / n * 100, left=b, color=ccol[c], height=0.75, lw=0.3, edgecolor=EDGE if c == cats[-1] else ccol[c])
                    if v and v / n * 100 > 6:
                        ax.text(b + v / n * 50, y, f'{int(v)}', ha='center', va='center', fontsize=4.8, color=txtcol(ccol[c]))
                    b += v / n * 100
                yt.append(y); yl.append(f'{G} {lvl} pairs (n = {int(n)})')
                y += 1
            y += 0.4
        ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=5.2)
        ax.invert_yaxis()
        ax.set_xlim(0, 100); ax.set_xlabel('% of sibling pairs', labelpad=1)
        ax.legend(handles=[Patch(facecolor=ccol[c], edgecolor=EDGE, lw=0.3, label=c) for c in cats], fontsize=5.2, ncol=4,
                  loc='lower left', bbox_to_anchor=(-0.02, 1.0), handlelength=0.8, columnspacing=0.8)
        despine(ax)
    plabel(fig, ax, 'f', 'How sibling groups differ (fixed indel, substitutions)', dx=1.4, dy=0.22)
    # ---- F2 counts box
    ax = ax_at(fig, 4.85, yF, 2.15, hF)
    ax.axis('off'); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    if S is not None:
        rows = [('families tested (gallery)', 'families analysed (gallery families)'),
                ('called length events', 'called length events'),
                ('families with a length event', 'families with >= 1 called length event'),
                ('families with a length-variant pair', 'families with a length-variant pair at any level'),
                ('multimodal in unit length', 'gallery families multimodal in unit length')]
        ax.text(0.0, 1.0, 'quantity', fontsize=5.6, fontweight='bold', va='top')
        ax.text(0.8, 1.0, 'Gar', fontsize=5.6, fontweight='bold', va='top', ha='right')
        ax.text(1.0, 1.0, 'Mac', fontsize=5.6, fontweight='bold', va='top', ha='right')
        ax.plot([0, 1.0], [0.86, 0.86], color=INK, lw=0.5)
        for i, (lab, q) in enumerate(rows):
            yy = 0.8 - i * 0.16
            ax.text(0.0, yy, lab, fontsize=5.4, va='top')
            for G, xx in (('Gar', 0.8), ('Mac', 1.0)):
                v = sumnum(S, G, q)
                ax.text(xx, yy, '-' if np.isnan(v) else f'{int(v):,}', fontsize=5.4, va='top', ha='right')
        ax.plot([0, 1.0], [0.0, 0.0], color=INK, lw=0.5)
        ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    # ---- G scale ladder: the same copies against references of four scales
    lad, lp = rd('ladder'), rd('ladder_pos')
    names = [('family', 'family'), ('subfamily', 'subfamily'), ('letter', 'letter'), ('own', 'own versions')]
    hh, gap = 0.3, 0.05
    y0 = 0.75
    axs = [ax_at(fig, 0.55, y0 + (3 - i) * (hh + gap), 6.45, hh) for i in range(4)]
    arrname = ''
    if lp is None or lad is None:
        missing(axs[0], 'scale ladder tables')
    else:
        pos = lp[C(lp, 'position_1based')].values
        common = np.min(np.vstack([lp[C(lp, f'{s}_shared_local')].values for s, _ in names]), axis=0)
        sc = C(lad, 'scale'); rf = C(lad, 'reference'); mp = C(lad, 'mismatch_part_per_copy'); cpc = C(lad, 'common_part_per_copy')
        p20 = C(lad, 'positions_where_20pct_of_copies_differ')
        arrname = str(lad[C(lad, 'array')].iloc[0])
        for i, (s, lab) in enumerate(names):
            a = axs[i]
            v = lp[C(lp, f'{s}_shared_local')].values
            a.bar(pos, common, width=1, color='#9aa3ad', lw=0)
            a.bar(pos, v - common, bottom=common, width=1, color='#c2410c', lw=0)
            a.set_xlim(0.5, pos.max() + 0.5); a.set_ylim(0, 1.15)
            a.set_yticks([0, 0.5, 1]); a.tick_params(labelsize=5)
            r = lad[lad[sc].astype(str).str.contains(s)]
            info = ''
            if len(r):
                r = r.iloc[0]
                ref = re.sub(r'\s*\(.*\)', '', str(r[rf]))
                info = (f'reference = {ref}: {r[mp]:.1f} differences per copy added, '
                        f'{int(r[p20])} positions where >= 20 % of copies differ')
            a.text(0.005, 0.98, f'{lab}', transform=a.transAxes, fontsize=5.8, fontweight='bold', va='top')
            a.text(0.12, 0.98, info, transform=a.transAxes, fontsize=5.2, va='top', color=INK)
            despine(a)
            if i < 3:
                a.set_xticklabels([])
        axs[-1].set_xlabel('position in the monomer (bp)', labelpad=1)
        fig.text(0.15 / W_IN, (y0 + 2 * (hh + gap)) / FH, 'share of copies that differ', rotation=90, va='center', fontsize=5.8)
        axs[0].legend(handles=[Patch(color='#9aa3ad', label=f'left at every scale ({float(lad[cpc].iloc[0]):.2f} per copy)'),
                               Patch(color='#c2410c', label='added by the reference (scale mismatch)')],
                      fontsize=5.2, loc='lower right', bbox_to_anchor=(1.0, 1.0), ncol=2)
    plabel(fig, axs[0], 'g', f'Position labels: array {arrname} read against four scales (exploratory)', dx=0.45, dy=0.06)
    footer(fig, fid, 'Panel g uses the de novo definitions of the 17b re-run (denovo_final_2026-11-17b).')
    save(fig, fid)


# ================================================================== LEV2: base changes
def fig_basechange(fid):
    fig = new_fig(8.4)
    # ---- A schematic: inherited vs new change
    ax = ax_at(fig, 0.35, 6.35, 3.0, 1.55)
    ax.set_xlim(0, 10); ax.set_ylim(0, 6); ax.axis('off')
    # tree: outgroup + two letters
    ax.plot([0.4, 1.4], [3, 3], color=INK, lw=0.8)
    ax.plot([1.4, 1.4], [1.4, 4.6], color=INK, lw=0.8)
    ax.plot([1.4, 3.0], [4.6, 4.6], color=INK, lw=0.8); ax.plot([3.0, 3.0], [3.9, 5.3], color=INK, lw=0.8)
    for yy, lab in ((5.3, 'letter L01'), (3.9, 'letter L02')):
        ax.plot([3.0, 4.2], [yy, yy], color=INK, lw=0.8); ax.text(4.3, yy, lab, va='center', fontsize=5.8)
    ax.plot([1.4, 4.2], [1.4, 1.4], color=INK2, lw=0.8, ls='--'); ax.text(4.3, 1.4, 'other species (root)', va='center', fontsize=5.8)
    ax.plot([3.6], [5.3], marker='s', ms=4, color=RED)
    ax.text(3.6, 5.75, 'A>G', ha='center', fontsize=5.5, color=RED)
    ax.text(0.3, 0.3, 'inherited change: on a branch of the letter tree,\ndirection from the other species', fontsize=5.6, color=RED, va='bottom')
    # copies of one array
    for i in range(7):
        yy = 5.2 - i * 0.62
        ax.add_patch(Rectangle((6.3, yy - 0.2), 3.3, 0.4, color='#dfe3e6', lw=0))
    ax.plot([7.3], [5.2 - 3 * 0.62], marker='o', ms=3.5, color=BLUE)
    ax.text(6.3, 5.75, 'copies of one array', fontsize=5.8)
    ax.text(5.9, 0.3, 'new change: carried by one copy only\n(single-copy change)', fontsize=5.6, color=BLUE, va='bottom')
    plabel(fig, ax, 'a', 'Two kinds of base change', dx=0.0)
    # ---- B spectrum
    sp = rd('p9_spectrum')
    subs = ['A>C', 'A>G', 'A>T', 'C>A', 'C>G', 'C>T', 'G>A', 'G>C', 'G>T', 'T>A', 'T>C', 'T>G']
    classes = [('letter-tree branches, positions changed once only', 'inherited (letter-tree branches, positions changed once)', RED),
               ('new, strict: single copy in the family', 'new (single copy in the family)', BLUE),
               ('rare shared in an array', 'rare, shared in an array (2 copies to 5 %)', '#9aa3ad')]
    axs = [ax_at(fig, 4.05, 7.12 - i * 0.82, 2.95, 0.62) for i in range(2)]
    if sp is None:
        missing(axs[0], 'spectrum.tsv')
    else:
        gc, cc, scp = C(sp, 'genome'), C(sp, 'change_class'), C(sp, 'scope')
        for i, G in enumerate(GEN):
            a = axs[i]
            for j, (key, lab, col) in enumerate(classes):
                r = sp[(sp[gc] == G) & (sp[scp] == 'all') & (sp[cc].str.startswith(key))]
                if r.empty:
                    continue
                r = r.iloc[0]
                v = np.array([float(r[C(sp, 'rate_' + s)]) for s in subs])
                v = v / v.sum()
                a.bar(np.arange(12) + (j - 1) * 0.27, v, width=0.27, color=col, lw=0, label=lab)
            a.set_xticks(range(12)); a.set_xticklabels(subs if i == 1 else [], fontsize=5.3)
            a.set_ylabel('share', fontsize=5.8); a.set_ylim(0, 0.25)
            a.text(0.01, 0.97, G, transform=a.transAxes, fontsize=6, fontweight='bold', va='top')
            for k in (1, 5, 6, 10):
                a.axvspan(k - 0.45, k + 0.45, color='#f3efe6', zorder=-1, lw=0)
            despine(a)
        axs[1].set_xlabel('base change (ancestral > derived; shaded = transitions)')
        axs[0].legend(fontsize=5, loc='lower left', bbox_to_anchor=(0.0, 1.0), handlelength=0.8, ncol=1)
    plabel(fig, axs[0], 'b', 'Substitution spectrum (rates per base, normalised)', dx=0.35, dy=0.45)
    # ---- C ts/tv and GC->AT bias per change class
    ax1 = ax_at(fig, 0.95, 3.95, 1.4, 1.55)
    ax2 = ax_at(fig, 2.6, 3.95, 1.4, 1.55)
    cls_all = [('array main base differs from the family main base', 'array vs family\nmain base'),
               ('letter-tree branches (rooted', 'letter-tree\nbranches'),
               ('rare shared in an array', 'rare shared\nin an array'),
               ('new: single copy in its array', 'new, single copy\nin its array'),
               ('new, strict: single copy in the family', 'new, single copy\nin the family')]
    if sp is None:
        missing(ax1, 'spectrum.tsv')
    else:
        for a, (m, lo, hi), lab, ref in ((ax1, ('ts_tv', 'ts_tv_lo', 'ts_tv_hi'), 'transitions / transversions', 0.5),
                                         (ax2, ('gc_at_bias', 'gc_at_bias_lo', 'gc_at_bias_hi'), 'GC>AT / AT>GC rate ratio', 1.0)):
            for i, G in enumerate(GEN):
                for j, (key, l) in enumerate(cls_all):
                    r = sp[(sp[gc] == G) & (sp[scp] == 'all') & (sp[cc].str.startswith(key))]
                    if r.empty:
                        continue
                    r = r.iloc[0]
                    y = j + (i - 0.5) * 0.3
                    v = float(r[m])
                    l0, h0 = pd.to_numeric(r[lo], errors='coerce'), pd.to_numeric(r[hi], errors='coerce')
                    if not (np.isnan(l0) or np.isnan(h0)):
                        a.plot([l0, h0], [y, y], color=GCOL[G], lw=0.8)
                    a.plot(v, y, GMARK[G], ms=3, color=GCOL[G])
            a.axvline(ref, color=INK2, lw=0.5, ls=':')
            a.set_yticks(range(len(cls_all)))
            a.set_yticklabels([l for _, l in cls_all] if a is ax1 else [], fontsize=5.2)
            a.invert_yaxis()
            a.set_xlabel(lab)
            despine(a)
        ax2.legend(handles=[Line2D([], [], marker=GMARK[G], color=GCOL[G], lw=0.8, ms=3, label=G) for G in GEN], fontsize=5.5,
                   loc='upper right')
        ax1.text(0.5, -0.32, 'dotted: no bias (ts/tv 0.5 = 4 transitions of 12 changes, by chance)', transform=ax1.transAxes, fontsize=4.8,
                 color=INK2, ha='left')
    plabel(fig, ax1, 'c', 'Transitions and GC>AT bias by change class (95 % intervals)', dx=0.9)
    # ---- D location tests
    ax = ax_at(fig, 5.0, 3.95, 2.0, 1.55)
    t = rd('p9_tests')
    tests = [('outer 10 % / middle 50 % of the array, single-copy changes', 'outer 10 % / middle,\nnew changes'),
             ('outer 10 % / middle 50 % of the array, recurrent', 'outer 10 % / middle,\nrecurrent differences'),
             ('run-end copy / interior copy (>= 3 from an end), single-copy changes', 'run-end / interior copy,\nnew changes'),
             ('run-end copy / interior copy, recurrent', 'run-end / interior copy,\nrecurrent differences')]
    if t is None:
        missing(ax, 'tests_location_sequence.tsv')
    else:
        gc_, tc, scc, es, lo, hi = C(t, 'genome'), C(t, 'test'), C(t, 'scope'), C(t, 'estimate'), C(t, 'lo'), C(t, 'hi')
        for j, (key, lab) in enumerate(tests):
            for i, G in enumerate(GEN):
                r = t[(t[gc_] == G) & (t[scc] == 'all families') & (t[tc].str.startswith(key))]
                if r.empty:
                    continue
                r = r.iloc[0]
                y = j + (i - 0.5) * 0.3
                ax.plot([float(r[lo]), float(r[hi])], [y, y], color=GCOL[G], lw=0.8)
                ax.plot(float(r[es]), y, GMARK[G], ms=3, color=GCOL[G])
                ax.text(float(r[hi]) + 0.08, y, f'{float(r[es]):.2f}', va='center', fontsize=5)
        ax.axvline(1, color=INK2, lw=0.5, ls=':')
        ax.set_yticks(range(len(tests))); ax.set_yticklabels([l for _, l in tests], fontsize=5.2)
        ax.invert_yaxis(); ax.set_xlabel('rate ratio (Mantel-Haenszel over arrays)')
        ax.set_xlim(0.8, 4.0)
        despine(ax)
    plabel(fig, ax, 'd', 'Changes at the array and run ends', dx=1.05)
    # ---- E divergence by copy rank from the run end
    ax = ax_at(fig, 0.55, 0.75, 2.6, 2.2)
    p5 = rd('p5_rank')
    if p5 is None:
        missing(ax, 'T1_by_rank.tsv')
    else:
        gc_, ec, rc, dc = C(p5, 'genome'), C(p5, 'end'), C(p5, 'rank'), C(p5, 'core_div_median')
        for G in GEN:
            for end, ls in (('up', '-'), ('down', '--')):
                d = p5[(p5[gc_] == G) & (p5[ec] == end)].copy()
                d = d[pd.to_numeric(d[rc], errors='coerce').notna()]
                ax.plot(d[rc].astype(int), d[dc].astype(float), ls, marker=GMARK[G], ms=2.5, lw=0.9, color=GCOL[G],
                        label=f'{G}, {"first" if end == "up" else "last"} copies of the run')
            it = p5[(p5[gc_] == G) & (p5[rc].astype(str).str.startswith('interior'))]
            if len(it):
                ax.axhline(float(it[dc].iloc[0]), color=GCOL[G], lw=0.6, ls=':')
                ax.text(6.3, float(it[dc].iloc[0]) + 0.05, f'{G}, interior copies', fontsize=5, va='bottom', color=GCOL[G])
        ax.set_xlabel('copy rank from the run end (1 = outermost)')
        ax.set_ylabel('divergence of the copy core (%)')
        ax.set_xlim(0.7, 7.6)
        ax.legend(fontsize=5, loc='upper right', ncol=1)
        despine(ax)
    plabel(fig, ax, 'e', 'Divergence of copies by rank from the run end', dx=0.45)
    # ---- F rate depends on the number of copies compared
    ax = ax_at(fig, 4.25, 0.75, 2.75, 2.2)
    ok = False
    for G in GEN:
        r = rd('p9_rates', G)
        if r is None:
            continue
        ok = True
        ns = [n for n in (50, 100, 200, 400, 800) if C(r, f'rate_at_{n}_copies')]
        med, q1, q3, nn = [], [], [], []
        for n in ns:
            v = pd.to_numeric(r[C(r, f'rate_at_{n}_copies')], errors='coerce').dropna()
            med.append(v.median()); q1.append(v.quantile(0.25)); q3.append(v.quantile(0.75)); nn.append(len(v))
        x = np.array(ns) * (0.97 if G == 'Gar' else 1.03)
        ax.errorbar(x, med, yerr=[np.array(med) - q1, np.array(q3) - med], fmt=GMARK[G] + '-', ms=3, lw=0.9, color=GCOL[G],
                    capsize=1.5, elinewidth=0.6, label=f'{G} ({nn[0]} arrays at 50 copies, {nn[-1]} at {ns[-1]})')
    if not ok:
        missing(ax, 'arrays_rates_<G>.tsv')
    else:
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.set_xticks([50, 100, 200, 400, 800]); ax.set_xticklabels(['50', '100', '200', '400', '800'])
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xlabel('copies of the array compared (subsample size)')
        ax.set_ylabel('single-copy changes per copy\nand position (median, IQR)')
        ax.legend(fontsize=5.5, loc='upper right')
        despine(ax)
    plabel(fig, ax, 'f', 'The new-change rate depends on the copies compared', dx=0.6)
    footer(fig, fid)
    save(fig, fid)


# ================================================================== LEV3: family -> subfamily -> letter -> variant
def project(ref, s):
    import edlib
    rcmp = str.maketrans('ACGTN', 'TGCAN')
    best = None
    for q in (s, s.translate(rcmp)[::-1]):
        a = edlib.align(ref[:min(len(ref), len(q))], q + q, mode='HW', task='locations')
        if a['editDistance'] >= 0 and (best is None or a['editDistance'] < best[0]):
            best = (a['editDistance'], q, a['locations'][0][0] % len(q))
    _, q, k = best
    q = q[k:] + q[:k]
    cig = edlib.align(q, ref, mode='NW', task='path')['cigar']
    row = np.full(len(ref), '-', dtype='<U1')
    i = j = 0
    for n, op in re.findall(r'(\d+)([=XID])', cig):
        n = int(n)
        if op in '=X':
            row[j:j + n] = list(q[i:i + n]); i += n; j += n
        elif op == 'I':
            i += n
        elif op == 'D':
            j += n
    return row


def parse_newick(s):
    """returns (children dict, branch length dict, names dict, root id)"""
    s = s.strip().rstrip(';')
    ch, bl, nm = collections.defaultdict(list), {}, {}
    cnt = [0]
    pos = [0]

    def node():
        nid = cnt[0]; cnt[0] += 1
        if s[pos[0]] == '(':
            pos[0] += 1
            while True:
                c = node(); ch[nid].append(c)
                if s[pos[0]] == ',':
                    pos[0] += 1; continue
                if s[pos[0]] == ')':
                    pos[0] += 1; break
        m = re.match(r'([^:,();]*)(?::([-0-9.eE]+))?', s[pos[0]:])
        nm[nid] = m.group(1)
        bl[nid] = float(m.group(2)) if m.group(2) else 0.0
        pos[0] += m.end()
        return nid
    root = node()
    return ch, bl, nm, root


def fig_hierarchy(fid):
    fig = new_fig(9.0)
    fam = A.worked_family
    GW = 'Mac' if fam.startswith('Mac') else 'Gar'
    # ---- A the levels and their counts
    ax = ax_at(fig, 0.3, 7.15, 3.45, 1.45)
    ax.axis('off'); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    cnt = {}
    for G in GEN:
        f, s, l, lv, cf = rd('families', G), rd('subfamilies', G), rd('letters', G), rd('letter_variants', G), rd('classes_families', G)
        d = {}
        if f is not None:
            st = C(f, 'sequence_type')
            d['families'] = len(f); d['complex'] = int((f[st] == 'complex').sum()); d['simple'] = int((f[st] != 'complex').sum())
        if s is not None:
            d['subfamilies'] = len(s)
        if l is not None:
            d['letters'] = len(l)
        if lv is not None:
            stc, nv = C(lv, 'status'), C(lv, 'n_variants')
            v = lv[lv[stc] == 'variants']
            d['letters_with_variants'] = len(v); d['variants'] = int(v[nv].sum()); d['letters_tested'] = len(lv)
        if cf is not None:
            d['classes'] = len(cf); d['copies'] = int(cf[C(cf, 'copies')].sum())
        cnt[G] = d
    rows = [('Family', 'classes joined at 75 % circular identity (chance-\nadjusted for short units), then split at the\nfamily\'s own widest identity gap',
             'families', '{families:,}\n({complex:,} + {simple}\nsimple-repeat)'),
            ('Subfamily', 'copies sharing bases at linked positions (minor\nbase >= 10 %, r2 >= 0.3 with 2 others); silhouette >= 0.30', 'subfamilies', '{subfamilies:,}'),
            ('Letter', 'monomer classes of a subfamily joined at 90 % identity', 'letters', '{letters:,}'),
            ('Variant', 'per copy, inside a letter: linked positions,\nsilhouette >= 0.5, >= 5 % of the letter\'s copies', 'variants',
             '{variants} in {letters_with_variants} of\n{letters_tested} letters tested')]
    ax.text(0.0, 0.99, 'level', fontsize=6, fontweight='bold', va='top')
    ax.text(0.15, 0.99, 'how it is cut', fontsize=6, fontweight='bold', va='top')
    ax.text(0.86, 0.99, 'Gar', fontsize=6, fontweight='bold', va='top', ha='right')
    ax.text(1.06, 0.99, 'Mac', fontsize=6, fontweight='bold', va='top', ha='right')
    ax.plot([0, 1.07], [0.9, 0.9], color=INK, lw=0.6, clip_on=False)
    for i, (lab, rule, k, fmt) in enumerate(rows):
        yy = 0.85 - i * 0.205
        ax.text(0.0, yy, lab, fontsize=6, va='top', fontweight='bold')
        ax.text(0.15, yy, rule, fontsize=5.2, va='top', linespacing=1.15)
        for G, xx in (('Gar', 0.86), ('Mac', 1.06)):
            try:
                ax.text(xx, yy, fmt.format(**cnt[G]), fontsize=5.2, va='top', ha='right', linespacing=1.15)
            except (KeyError, ValueError):
                ax.text(xx, yy, '-', fontsize=5.4, va='top', ha='right')
    yy = 0.85 - 4 * 0.205
    ax.plot([0, 1.07], [yy + 0.02, yy + 0.02], color=GRID, lw=0.4, clip_on=False)
    ax.text(0.0, yy - 0.01, 'built from', fontsize=5.6, va='top')
    for G, xx in (('Gar', 0.86), ('Mac', 1.06)):
        if 'copies' in cnt[G]:
            ax.text(xx, yy - 0.01, f"{cnt[G]['copies'] / 1e6:.2f} M copies\n{cnt[G]['classes']:,} classes", fontsize=5.4, va='top', ha='right')
    ax.plot([0, 1.07], [yy - 0.17, yy - 0.17], color=INK, lw=0.6, clip_on=False)
    plabel(fig, ax, 'a', 'Levels of the de novo hierarchy, genome-wide', dx=0.0)
    # ---- B families vs cut
    ax = ax_at(fig, 4.6, 7.15, 2.4, 1.45)
    ok = False
    for G in GEN:
        c = rd('cut_curve', G)
        if c is None:
            continue
        ok = True
        cu = C(c, 'cut')
        ax.plot(c[cu], c[C(c, 'families_ge80')], '-', lw=1, color=GCOL[G], label=f'{G}, units >= 80 bp')
        ax.plot(c[cu], c[C(c, 'effective_families_ge80')], '--', lw=0.9, color=GCOL[G], label=f'{G}, bp-weighted (effective)')
    if not ok:
        missing(ax, 'cut_curve_<G>.tsv')
    else:
        ax.set_yscale('log')
        ax.axvline(75, color=INK2, lw=0.6, ls=':')
        ax.text(75.4, ax.get_ylim()[1] * 0.6, '75 %\n(cut used)', fontsize=5, va='top', color=INK2)
        ax.set_xlabel('family cut (% identity)'); ax.set_ylabel('number of families')
        ax.legend(fontsize=5, loc='center left', bbox_to_anchor=(0.0, 0.52), ncol=1)
        despine(ax)
    plabel(fig, ax, 'b', 'Families against the identity cut', dx=0.45)
    # ---- C gap cut: two families
    ex = [(G, fm) for G in GEN for fm in (A.gapcut_examples.split(',')) if fm.startswith(G)]
    axc = ax_at(fig, 0.55, 5.2, 2.85, 1.35)
    colors = [RED, BLUE, TEAL, AMBER]
    ok = False
    for k, (G, fm) in enumerate(ex):
        c = rd('cut_curve', G)
        g = rd('gapcut', G)
        if c is None or C(c, f'pieces_{fm}') is None:
            continue
        ok = True
        cu = C(c, 'cut')
        d = c[(c[cu] >= 75) & (c[cu] <= 95)]
        lab = fm
        if g is not None:
            r = g[g[C(g, 'family')] == fm]
            if len(r):
                r = r.iloc[0]
                dec = r[C(g, 'decision')]
                lab = f"{fm}: {'split at ' + format(float(r[C(g, 'cut')]), '.1f') + ' %' if dec == 'split' else 'kept whole'}"
                a0, a1 = float(r[C(g, 'stretch_from')]), float(r[C(g, 'stretch_to')])
                axc.axvspan(a0, a1, ymin=0, ymax=1, color=colors[k], alpha=0.15, lw=0)
                if dec == 'split':
                    axc.axvline(float(r[C(g, 'cut')]), color=colors[k], lw=0.8)
        axc.step(d[cu], d[C(c, f'pieces_{fm}')], where='post', color=colors[k], lw=1, label=lab)
    if not ok:
        missing(axc, 'cut_curve / family_gap_cut')
    else:
        axc.set_yscale('log'); axc.set_xlabel('family cut (% identity)'); axc.set_ylabel('pieces of the 75 % family')
        axc.legend(fontsize=5, loc='upper left')
        despine(axc)
    plabel(fig, axc, 'c', 'Gap cut: widest flat stretch (shaded) decides a split', dx=0.45)
    # ---- D positional status of the multi-class families
    ax = ax_at(fig, 4.6, 5.2, 2.4, 1.35)
    stat_order = ['clear', 'weak', 'one subfamily (groups cut across classes)', 'one subfamily (one group holds all classes)',
                  'one subfamily (no linked positions)', 'one subfamily (too few copies)', 'one subfamily (single class)', 'simple repeat']
    slab = {'clear': 'clear subfamilies', 'weak': 'weak subfamilies', 'one subfamily (groups cut across classes)': 'groups cut across classes',
            'one subfamily (one group holds all classes)': 'one group holds all classes', 'one subfamily (no linked positions)': 'no linked positions',
            'one subfamily (too few copies)': 'too few copies', 'one subfamily (single class)': 'single class', 'simple repeat': 'simple repeat'}
    scol = {'clear': RED, 'weak': '#f4a582', 'one subfamily (groups cut across classes)': AMBER,
            'one subfamily (one group holds all classes)': '#8c564b', 'one subfamily (no linked positions)': '#7fb8e6',
            'one subfamily (too few copies)': '#bab0ac', 'one subfamily (single class)': '#e3e0d8', 'simple repeat': '#5d6d7e'}
    ok = False
    for i, G in enumerate(GEN):
        f = rd('families', G)
        if f is None:
            continue
        ok = True
        ps, bp = C(f, 'positional_status'), C(f, 'confident_bp')
        tot = f[bp].sum()
        b = 0
        for s in stat_order:
            sub = f[f[ps] == s]
            v = sub[bp].sum() / tot * 100
            ax.barh(i, v, left=b, color=scol[s], height=0.6, lw=0)
            if v > 7:
                ax.text(b + v / 2, i, f'{len(sub):,}', ha='center', va='center', fontsize=5, color=txtcol(scol[s]))
            b += v
    if not ok:
        missing(ax, 'families.tsv')
    else:
        ax.set_yticks([0, 1]); ax.set_yticklabels(GEN); ax.set_ylim(1.45, -2.1)
        ax.set_xlim(0, 100); ax.set_xlabel('% of confident satellite bp (numbers = families)')
        ax.legend(handles=[Patch(color=scol[s], label=slab[s]) for s in stat_order], fontsize=4.8, ncol=3, loc='upper left',
                  bbox_to_anchor=(0.0, 1.0), handlelength=0.8, columnspacing=0.6)
        despine(ax)
    plabel(fig, ax, 'd', 'Subfamily test: positional status (bp share)', dx=0.35)
    # ---- E worked family: copies at the linked positions
    sc = rd('sampled_copies', GW)
    dpos = rd('diag_positions', GW)
    rep = None
    rp = resolve('representatives', GW)
    if rp:
        name = None
        for line in open(rp):
            line = line.strip()
            if line.startswith('>'):
                name = line[1:].split()[0]
            elif name == fam:
                rep = (rep or '') + line.upper()
    axm = ax_at(fig, 1.15, 1.0, 2.6, 3.3)
    axb = [ax_at(fig, 0.55 + i * 0.2, 1.0, 0.16, 3.3) for i in range(3)]
    if sc is None or dpos is None or rep is None:
        missing(axm, 'sampled_copies / diagnostic_positions / representatives')
    else:
        d = sc[sc[C(sc, 'family')] == fam].copy()
        cv = rd('copy_variants', GW)
        vmap = {}
        if cv is not None:
            cvf = cv[cv[C(cv, 'family')] == fam]
            vmap = {(a, int(b)): str(v).split('.')[-1] for a, b, v in zip(cvf[C(cv, 'chrom')], cvf[C(cv, 'start0')], cvf[C(cv, 'variant')])}
        d['variant'] = [vmap.get((a, int(b)), '') for a, b in zip(d[C(d, 'chrom')], d[C(d, 'start0')])]
        sfc = C(d, 'class_subfamily', 'subfamily')
        d['sf'] = d[sfc].astype(str)
        d['let'] = d[C(d, 'letter')].astype(str)
        d = d.sort_values(['sf', 'let', 'variant']).reset_index(drop=True)
        cols = sorted(int(x) - 1 for x in dpos[dpos[C(dpos, 'family')] == fam][C(dpos, 'rep_position_1based')])
        M = np.array([project(rep, s.upper())[cols] for s in d[C(d, 'sequence')]])
        code = {'A': 0, 'C': 1, 'G': 2, 'T': 3, '-': 4}
        I = np.vectorize(lambda x: code.get(x, 4))(M)
        axm.imshow(I, aspect='auto', interpolation='nearest', cmap=ListedColormap([NUC[b] for b in 'ACGT-']), vmin=-0.5, vmax=4.5)
        axm.set_xticks(range(len(cols))); axm.set_xticklabels([c + 1 for c in cols], rotation=90, fontsize=5.2)
        axm.set_yticks([])
        axm.set_xlabel(f'linked position on the {len(rep)}-bp representative')
        pal = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#76B7B2', '#EDC948', '#9C755F', '#BAB0AC', '#FF9DA7', '#3B3B3B', '#8CD17D']
        sfs = list(dict.fromkeys(d['sf']))
        sfcol = {s: pal[i % len(pal)] for i, s in enumerate(sfs)}
        for k, (col, a) in enumerate((('sf', axb[0]), ('let', axb[1]), ('variant', axb[2]))):
            vals = d[col].tolist()
            if col == 'sf':
                cmap = sfcol
            else:
                u = list(dict.fromkeys(vals))
                cmap = {v: (pal[(i + 3) % len(pal)] if v else '#ffffff') for i, v in enumerate(u)}
            a.imshow(np.array([[matplotlib.colors.to_rgb(cmap[v])] for v in vals]), aspect='auto', interpolation='nearest')
            a.set_xticks([]); a.set_yticks([])
            a.set_title(['subfamily', 'letter', 'variant'][k], fontsize=5.2, rotation=90, va='bottom')
            for s in a.spines.values():
                s.set_linewidth(0.3)
            # label blocks that are tall enough
            st = 0
            for v, grp in __import__('itertools').groupby(vals):
                n = len(list(grp))
                if v and n > len(vals) * (0.05 if col == 'sf' else 0.035):
                    lab = v.split('.')[-1] if col == 'sf' else v
                    a.text(0, st + n / 2, lab, rotation=90, ha='center', va='center', fontsize=4.6, color=txtcol(cmap[v]))
                st += n
        axm.legend(handles=[Patch(color=NUC[b], label=b if b != '-' else 'gap') for b in 'ACGT-'], fontsize=5.2, ncol=1,
                   loc='upper left', bbox_to_anchor=(1.0, 0.62), handlelength=0.8, title='base', title_fontsize=5.2)
        n_sf = len(sfs); n_let = d['let'].nunique()
        axm.text(1.02, 1.0, f'{len(d):,} sampled copies\n{n_sf} subfamilies\n{n_let} letters in the sample\n{len(cols)} linked positions\n\nvariant bar: blank =\nno variants called',
                 transform=axm.transAxes, fontsize=5.2, va='top')
        axb[0].set_ylabel('sampled copies (rows), sorted by subfamily, letter, variant', fontsize=5.5)
    plabel(fig, axb[0], 'e', f'One family read at its linked positions: {fam}', dx=0.25, dy=0.42)
    # ---- F letter tree rooted with the other species
    axt = ax_at(fig, 4.75, 1.0, 1.3, 3.3)
    tips = rd('tree_tips', GW)
    nwk = resolve('tree_nwk', GW, fam)
    let = rd('letters', GW)
    if tips is None or nwk is None or let is None:
        missing(axt, 'letter_trees tips / newick')
    else:
        ch, bl, nm, root = parse_newick(open(nwk).read())
        dep, ypos, order = {}, {}, []

        def lay(n, x):
            dep[n] = x + bl[n]
            if n in ch:
                ys = [lay(c, dep[n]) for c in ch[n]]
                ypos[n] = (min(ys) + max(ys)) / 2
            else:
                ypos[n] = len(order); order.append(n)
            return ypos[n]
        lay(root, 0)
        tp = tips[tips[C(tips, 'family')] == fam]
        lf = let[let[C(let, 'family')] == fam]
        bp2now = dict(zip(lf[C(lf, 'confident_bp')], zip(lf[C(lf, 'letter')], lf[C(lf, 'subfamily')])))
        old2now = {}
        for a_, b_ in zip(tp[C(tp, 'letter')], tp[C(tp, 'confident_bp')]):
            old2now[a_] = bp2now.get(b_, (None, None))
        sfs_now = sorted({v[1] for v in old2now.values() if v[1]}, key=lambda s: (len(s), s))
        pal = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#76B7B2']
        sfcol = {s: pal[i % len(pal)] for i, s in enumerate(sfs_now)}
        for n in dep:
            if n in ch:
                ys = [ypos[c] for c in ch[n]]
                axt.plot([dep[n], dep[n]], [min(ys), max(ys)], color=INK, lw=0.5)
                for c in ch[n]:
                    axt.plot([dep[n], dep[c]], [ypos[c], ypos[c]], color=INK, lw=0.5)
        unm = 0
        for n in order:
            name = nm[n]
            if name.startswith('OUT'):
                axt.text(dep[n] + 1, ypos[n], name.replace('OUT_', 'root: ').replace('OUT:', 'root: '), fontsize=4.6, va='center', color=INK2)
                continue
            now, sf = old2now.get(name, (None, None))
            col = sfcol.get(sf, '#bbbbbb')
            if now is None:
                unm += 1
            axt.plot(dep[n], ypos[n], 'o', ms=2.2, color=col)
            axt.text(dep[n] + 1, ypos[n], (now.replace(fam + '.', '') if now else name.replace(fam + '.', '') + '*'), fontsize=4.4, va='center')
        axt.set_ylim(len(order) - 0.5, -0.5); axt.set_yticks([])
        axt.set_xlabel('substitutions from the root')
        despine(axt, left=False)
        hd = [Line2D([], [], marker='o', ls='', ms=3, color=sfcol[s], label=s) for s in sfs_now]
        if unm:
            hd.append(Line2D([], [], marker='o', ls='', ms=3, color='#bbbbbb', label=f'* not in the final letter table ({unm})'))
        axt.legend(handles=hd, fontsize=4.8, loc='upper left', bbox_to_anchor=(0.98, 1.0), handlelength=0.6, title='subfamily',
                   title_fontsize=5.2)
    plabel(fig, axt, 'f', f'Letter tree of {fam}', dx=0.1, dy=0.42)
    footer(fig, fid)
    save(fig, fid)


# ================================================================== LEV4: higher-order units and hidden multiples
def fig_hor(fid):
    fig = new_fig(8.8)
    hf, pf = A.hor_family, A.plain_family
    # ---- A schematic
    ax = ax_at(fig, 0.3, 7.0, 3.3, 1.45)
    ax.set_xlim(0, 10); ax.set_ylim(0, 6.3); ax.axis('off')
    # plain multiple
    ax.text(0, 6.0, 'plain multiple: unit = n identical copies of a short monomer', fontsize=5.8, va='top')
    for i in range(6):
        ax.add_patch(Rectangle((0.2 + i * 0.75, 4.35), 0.72, 0.6, color=TEAL, lw=0))
        ax.text(0.2 + i * 0.75 + 0.36, 4.65, 'm', ha='center', va='center', fontsize=5.5, color='white')
    for i in range(3):
        ax.add_patch(Rectangle((0.2 + i * 1.5, 4.2), 1.47, 0.9, fill=False, ec=INK, lw=0.6))
    ax.text(4.9, 4.65, f'e.g. {pf}: 58 bp unit = 2 x 29 bp;\nfamily = the 29-bp monomer', fontsize=5.3, va='center')
    # HOR
    ax.text(0, 3.4, 'higher-order unit (n-mer): sub-units differ, always in the same order', fontsize=5.8, va='top')
    sc_ = ['#4E79A7', '#F28E2B', '#59A14F']
    for i in range(6):
        ax.add_patch(Rectangle((0.2 + i * 0.75, 1.75), 0.72, 0.6, color=sc_[i % 3], lw=0))
        ax.text(0.2 + i * 0.75 + 0.36, 2.05, str(i % 3 + 1), ha='center', va='center', fontsize=5.5, color='white')
    for i in range(2):
        ax.add_patch(Rectangle((0.2 + i * 2.25, 1.6), 2.22, 0.9, fill=False, ec=INK, lw=0.6))
    ax.text(4.9, 2.05, f'e.g. {hf}: 641 bp unit = 3-mer of a\n214-bp monomer; slots 1-2-3', fontsize=5.3, va='center')
    ax.text(0, 0.95, 'Why they arise: step 02 does not scan lags below 40 bp, so a shorter period is reported at its multiple;\n'
            'the class consensus is then a unit of n monomers.', fontsize=5.2, va='top', color=INK2)
    plabel(fig, ax, 'a', 'Two kinds of multiple unit', dx=0.0)
    # ---- B real vs nulls
    ax = ax_at(fig, 4.4, 7.0, 2.6, 1.45)
    ok = False
    bins = np.linspace(0.3, 1.0, 36)
    for G in GEN:
        sr, nr = rd('p1_scan', G), rd('p1_null', G)
        if sr is None:
            continue
        ok = True
        st = C(sr, 'sequence_type')
        acols = [c for c in sr.columns if re.fullmatch(r'A\d+', c)]
        s = sr[sr[st] == 'complex'][acols].apply(pd.to_numeric, errors='coerce').max(axis=1).dropna()
        h = np.histogram(s, bins=bins)[0] / len(s)
        ax.plot((bins[:-1] + bins[1:]) / 2, h, '-', lw=1, color=GCOL[G], label=f'{G} class consensuses (n = {len(s):,})')
        if nr is not None:
            nc, cl, rp, av = C(nr, 'null'), C(nr, 'class'), C(nr, 'replicate'), C(nr, 'A')
            nr = nr[nr[C(nr, 'sequence_type')] == 'complex']
            for nul, ls, lab in (('shuffle2', '--', 'dinucleotide shuffle'), ('shuffle1', ':', 'base shuffle')):
                m = nr[nr[nc] == nul].groupby([cl, rp])[av].max()
                h = np.histogram(m, bins=bins)[0] / max(1, len(m))
                ax.plot((bins[:-1] + bins[1:]) / 2, h, ls, lw=0.8, color=GCOL[G], label=f'{G} {lab}')
    if not ok:
        missing(ax, 'scan_raw / null_raw')
    else:
        ax.axvline(0.8, color=INK, lw=0.6)
        ax.text(0.81, ax.get_ylim()[1] * 0.42, 'call threshold\n0.80', fontsize=5, va='top')
        ax.set_xlabel('best identity between adjacent sub-units (n = 2-8)')
        ax.set_ylabel('share of sequences')
        ax.legend(fontsize=4.6, loc='upper right', bbox_to_anchor=(1.03, 1.05), frameon=True, facecolor='white', edgecolor='none', framealpha=1)
        despine(ax)
    plabel(fig, ax, 'b', 'Class consensuses against two shuffles', dx=0.45)
    # ---- C bp per category
    ax = ax_at(fig, 1.35, 4.75, 2.25, 1.5)
    cb = rd('p1_category')
    if cb is None:
        missing(ax, 'category_bp.tsv')
    else:
        gc_, lv, ca, ms_, bp, ni = C(cb, 'genome'), C(cb, 'level'), C(cb, 'category'), C(cb, 'monomer_status_or_action'), C(cb, 'confident_bp'), C(cb, 'n_items')
        cats = ['plain multiple', 'higher-order unit', 'nested higher-order unit']
        y = 0; yt, yl = [], []
        for G in GEN:
            for c in cats:
                b = 0
                for st, col in (('known monomer family', '#59a14f'), ('no monomer-level family', '#e15759')):
                    r = cb[(cb[gc_] == G) & (cb[lv] == 'class') & (cb[ca] == c) & (cb[ms_] == st)]
                    v = r[bp].sum() / 1e6; n = int(r[ni].sum())
                    ax.barh(y, v, left=b, color=col, height=0.7, lw=0)
                    if v > 0.12:
                        ax.text(b + v / 2, y, f'{v:.2f} Mb\n{n} classes', ha='center', va='center', fontsize=4.6, color='white')
                    b += v
                yt.append(y); yl.append(f'{G} {c}'.replace('nested higher-order unit', 'nested HOR'))
                y += 1
            y += 0.4
        ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=5.5); ax.invert_yaxis()
        ax.set_xlabel('confident bp in classes called multiples (Mb)')
        ax.legend(handles=[Patch(color='#59a14f', label='sub-units match a known monomer family'),
                           Patch(color='#e15759', label='no monomer-level family')], fontsize=5, loc='lower right')
        despine(ax)
    plabel(fig, ax, 'c', 'Sequence in multiple units', dx=1.2)
    # ---- D where it arises
    ax = ax_at(fig, 5.05, 4.75, 1.95, 1.5)
    po = rd('p1_origin')
    if po is None:
        missing(ax, 'pipeline_origin.tsv')
    else:
        gc_, oc, bp = C(po, 'genome'), C(po, 'origin_of_the_multiple_unit'), C(po, 'confident_bp')
        short = {'step 02: sub-unit below the 40-bp lag floor': 'step 02: sub-unit < 40-bp lag floor',
                 'class C within 0.70-1.30': 'class within 0.7-1.3 x period',
                 'k-mer rescue class': 'k-mer rescue class at a multiple',
                 'step 02: best lag is the multiple': 'step 02: best lag = multiple (>= 40 bp)',
                 'scan 57/58': 'scan 57/58 of new arrays',
                 'pooled low-identity': 'pooled low-identity class'}
        origins = list(dict.fromkeys(po[oc]))
        tot = po.groupby(oc)[bp].sum().sort_values(ascending=False)
        origins = list(tot.index)
        for i, o in enumerate(origins):
            for j, G in enumerate(GEN):
                r = po[(po[gc_] == G) & (po[oc] == o)]
                v = r[bp].sum() / 1e6
                ax.barh(i + (j - 0.5) * 0.38, v, height=0.36, color=GCOL[G], lw=0, label=G if i == 0 else None)
        lab = []
        for o in origins:
            l = o
            for k, v in short.items():
                if o.startswith(k):
                    l = v
            lab.append(l)
        ax.set_yticks(range(len(origins))); ax.set_yticklabels(lab, fontsize=5); ax.invert_yaxis()
        ax.set_xlabel('confident bp (Mb)')
        ax.legend(fontsize=5.5, loc='lower right')
        despine(ax)
    plabel(fig, ax, 'd', 'Where the multiple unit arises', dx=1.5)
    # ---- E MacSat168 slots
    ax = ax_at(fig, 0.75, 2.75, 6.25, 0.95)
    sp = rd('sub_positions')
    if sp is None:
        missing(ax, 'subunit_positions.tsv')
    else:
        pc = C(sp, 'subunit_position_1based')
        slots = sorted({int(m.group(1)) for c in sp.columns for m in [re.match(r'slot(\d+)_consensus', c)] if m})
        L = len(sp)
        maj = []
        for _, r in sp.iterrows():
            b = [r[f'slot{s}_consensus'] for s in slots]
            maj.append(collections.Counter(b).most_common(1)[0][0])
        nd = 0
        for k, s in enumerate(slots):
            y = len(slots) - 1 - k
            ax.add_patch(Rectangle((0.5, y - 0.4), L, 0.8, color='#e9edf0', lw=0))
            sep = C(sp, f'slot{s}_separates_variants')
            for i, r in sp.iterrows():
                b = str(r[f'slot{s}_consensus'])
                if b != maj[i]:
                    ax.add_patch(Rectangle((r[pc] - 0.5, y - 0.4), 1, 0.8, color=NUC.get(b, '#999999'), lw=0))
                    nd += 1
            ax.text(-2, y, f'slot {s}', ha='right', va='center', fontsize=5.8)
        dif = C(sp, 'slots_differ')
        nsd = int(pd.to_numeric(sp[dif], errors='coerce').fillna(0).astype(bool).sum()) if dif else 0
        ax.set_xlim(-14, L + 1); ax.set_ylim(-0.6, len(slots) - 0.4)
        ax.set_yticks([]); ax.set_xlabel(f'position in the sub-unit (1 to {L})', loc='left')
        despine(ax, left=False)
        calls = rd('p1_calls', 'Mac' if hf.startswith('Mac') else 'Gar')
        idt = ''
        if calls is not None:
            r = calls[(calls[C(calls, 'family')] == hf) & (calls[C(calls, 'is_family_representative')] == 1)]
            if len(r):
                r = r.iloc[0]
                idt = (f"representative unit {int(r[C(calls, 'unit_bp')])} bp = {int(r[C(calls, 'n')])} sub-units of "
                       f"{float(r[C(calls, 'subunit_bp')]):.0f} bp; identity " + ', '.join(f"{k} {float(v) * 100:.1f} %" for k, v in (x.split(':') for x in str(r[C(calls, 'slot_identities')]).split(';'))))
        ax.text(0, len(slots) - 0.35, idt + f'; {nsd} positions where the slots differ; coloured = base of a slot that differs from the other two',
                fontsize=5.2, va='bottom')
        ax.legend(handles=[Patch(color=NUC[b], label=b if b != '-' else 'gap') for b in 'ACGT-'] + [Patch(color='#e9edf0', label='same as the other slots')],
                  fontsize=5.2, ncol=6, loc='upper right', bbox_to_anchor=(1.0, -0.22), handlelength=0.8)
    plabel(fig, ax, 'e', f'Sub-units of the {hf} 3-mer keep their slot: slot consensuses compared position by position', dx=0.4, dy=0.22)
    # ---- F GarSat273 phase string
    ax = ax_at(fig, 0.75, 0.9, 6.25, 0.9)
    stp = resolve('p1_phase_strings')
    ph = rd('p1_phase')
    if stp is None:
        missing(ax, 'phase strings')
    else:
        lines = open(stp).read().split('\n')
        head = lines[0][1:] if lines and lines[0].startswith('>') else ''
        sq = ''.join(l.strip() for l in lines[1:] if l and not l.startswith('>'))
        sq = sq[:240]
        per = 80
        cmap = {'X': '#4E79A7', 'Y': '#F28E2B', '?': '#cccccc'}
        for i, ch_ in enumerate(sq):
            r_, c_ = divmod(i, per)
            ax.add_patch(Rectangle((c_, -r_ - 0.4), 0.95, 0.8, color=cmap.get(ch_, '#cccccc'), lw=0))
        ax.set_xlim(-0.5, per); ax.set_ylim(-(len(sq) - 1) // per - 0.6, 0.6)
        ax.set_yticks([]); ax.set_xlabel('consecutive 29-bp sub-unit copies along the array (80 per row)')
        despine(ax, left=False)
        info = ''
        if ph is not None and len(ph):
            r = ph.iloc[0]
            info = (f"{r[C(ph, 'array_id')]} ({str(r[C(ph, 'chrom')]).replace('C_gar_', '').replace('C_mac_', '')}): "
                    f"{int(r[C(ph, 'subunit_copies')])} sub-unit copies; touching pairs that alternate "
                    f"{int(r[C(ph, 'pairs_in_cyclic_order')])} of {int(r[C(ph, 'touching_neighbour_pairs')])} ({float(r[C(ph, 'share_cyclic')]) * 100:.0f} %)")
        ax.text(0, 0.75, info, fontsize=5.2, va='bottom')
        ax.legend(handles=[Patch(color=cmap['X'], label='sub-unit state X'), Patch(color=cmap['Y'], label='sub-unit state Y'),
                           Patch(color=cmap['?'], label='tie')], fontsize=5.2, ncol=3, loc='lower right', bbox_to_anchor=(1.0, 1.0))
    plabel(fig, ax, 'f', f'A plain multiple read as 29-bp sub-units: {pf} (first 240 sub-units)', dx=0.4, dy=0.22)
    footer(fig, fid)
    save(fig, fid)


# ================================================================== LEV5: composite unit and junction
def fig_unit(fid):
    fig = new_fig(9.0)
    # ---- A schematic
    ax = ax_at(fig, 0.3, 7.55, 6.7, 0.95)
    ax.set_xlim(0, 128); ax.set_ylim(0, 10); ax.axis('off')
    x = 1
    for u in range(3):
        for m in range(7):
            ax.add_patch(Rectangle((x + m * 2.0, 4.0), 1.9, 2.0, color=TEAL, lw=0))
        bx = x
        x += 14
        ax.add_patch(Rectangle((x, 4.6), 16, 0.8, color='#dcd7cc', lw=0))
        ax.add_patch(Rectangle((x + 3, 4.0), 5, 2.0, color='#7a7a7a', lw=0))
        ax.add_patch(Rectangle((x + 9.5, 4.0), 4.5, 2.0, color=AMBER, lw=0))
        if u == 1:
            ax.add_patch(Rectangle((x + 14.3, 4.0), 1.5, 2.0, facecolor='white', edgecolor='#7a7a7a', hatch='////', lw=0.4))
        if u == 0:
            ax.annotate('', xy=(bx, 7.4), xytext=(x + 16, 7.4), arrowprops=dict(arrowstyle='<->', lw=0.6, color=INK))
            ax.text(bx, 8.0, 'composite unit = satellite block + spacer (run start to next run start)', ha='left', fontsize=5.8)
            ax.text(bx + 6, 3.4, 'satellite block', ha='center', va='top', fontsize=5.4)
            ax.text(x + 8, 3.4, 'spacer', ha='center', va='top', fontsize=5.4)
            ax.plot([x, x], [2.0, 6.6], color=RED, lw=0.7); ax.plot([x + 16, x + 16], [2.0, 6.6], color=RED, lw=0.7)
            ax.text(x, 1.7, 'stop', color=RED, fontsize=5.2, ha='center', va='top')
            ax.text(x + 16, 1.7, 'resume', color=RED, fontsize=5.2, ha='center', va='top')
        x += 16.5
    ax.legend(handles=[Patch(color=TEAL, label='satellite monomer'), Patch(color='#7a7a7a', label='core part (>= 80 % of units)'),
                       Patch(color=AMBER, label='RTE LINE body (core where present)'),
                       Patch(facecolor='white', edgecolor='#7a7a7a', hatch='////', label='accessory part (< 80 % of units)'),
                       Line2D([], [], color=RED, lw=0.8, label='junction (stop / resume position in the monomer)')],
              fontsize=5.2, loc='center left', bbox_to_anchor=(0.735, 0.5), handlelength=1.2)
    plabel(fig, ax, 'a', 'Parts of a composite unit', dx=0.0, dy=0.0)
    # ---- B core and accessory parts of one array
    ax = ax_at(fig, 1.3, 5.45, 1.75, 1.55)
    cp = rd('core_parts')
    loc = A.unit_example
    if cp is None:
        missing(ax, 'detector_core_parts.tsv')
    else:
        d = cp[cp[C(cp, 'locus')] == loc].copy()
        d['share'] = pd.to_numeric(d[C(cp, 'confidence')], errors='coerce')
        d = d.sort_values('share', ascending=True).tail(10)
        ca = C(cp, 'core_or_accessory')
        nu = re.search(r'n_units=(\d+)', str(d[C(cp, 'evidence')].iloc[-1])) if len(d) else None
        for i, (_, r) in enumerate(d.iterrows()):
            it = str(r[C(cp, 'item')])
            col = TEAL if 'Sat' in it else (AMBER if it.startswith('RTE') else ('#7a7a7a' if r[ca] == 'core' else '#cfcac0'))
            ax.barh(i, r['share'] * 100, color=col, height=0.7, lw=0, hatch=None if r[ca] == 'core' else '////',
                    edgecolor='#7a7a7a' if r[ca] != 'core' else col)
        ax.set_yticks(range(len(d))); ax.set_yticklabels([str(v) for v in d[C(cp, 'item')]], fontsize=5)
        ax.axvline(80, color=INK, lw=0.6, ls='--'); ax.text(81, -0.9, '80 %', fontsize=5)
        ax.set_xlim(0, 105); ax.set_xlabel(f'% of the {nu.group(1) if nu else ""} units that carry the part')
        chrom = str(d[C(cp, 'chrom')].iloc[0]).replace('C_mac_', '').replace('C_gar_', '') if len(d) else ''
        despine(ax)
    plabel(fig, ax, 'b', f'Core and accessory parts, {loc} ({chrom})', dx=1.2)
    # ---- C spacer sharing between subfamily groups (Mac)
    ax = ax_at(fig, 4.75, 5.45, 1.55, 1.55)
    pr = rd('p3_pairs')
    if pr is None:
        missing(ax, 'pair_window_sharing_filtered.tsv')
    else:
        rg, tg, rs, ts, sh = C(pr, 'ref_genome'), C(pr, 'target_genome'), C(pr, 'ref_subfamily'), C(pr, 'target_subfamily'), C(pr, 'share')
        d = pr[(pr[rg] == 'Mac') & (pr[tg] == 'Mac')]
        m = d.groupby([rs, ts])[sh].median().unstack()
        order = [g for g in sorted(m.index, key=lambda s: (not s.startswith('MacSat03'), s)) if g in m.columns]
        cnt = d.groupby(rs)[C(pr, 'ref')].nunique()
        m = m.loc[order, order]
        im = ax.imshow(m.values, cmap='viridis', vmin=0, vmax=1)
        lab = [f"{o.replace('MacSat03.', '03.')} ({cnt.get(o, 0)})" for o in order]
        ax.set_xticks(range(len(order))); ax.set_xticklabels([o.replace('MacSat03.', '03.') if o.startswith('MacSat03') else o.replace('.V1', '') for o in order], rotation=45, ha='right', fontsize=5)
        ax.set_yticks(range(len(order))); ax.set_yticklabels(lab, fontsize=5)
        for i in range(len(order)):
            for j in range(len(order)):
                v = m.values[i, j]
                if not np.isnan(v):
                    ax.text(j, i, f'{v:.2f}', ha='center', va='center', fontsize=4.4, color='white' if v < 0.6 else INK)
        ax.set_xlabel('spacers searched (subfamily of the locus)', fontsize=5.5); ax.set_ylabel('reference spacer (subfamily, loci)', fontsize=5.5)
        cb = fig.colorbar(im, cax=ax_at(fig, 6.4, 5.45, 0.07, 1.55))
        cb.set_label('median share of 200-bp windows found', fontsize=5.5); cb.ax.tick_params(labelsize=5)
    plabel(fig, ax, 'c', 'Spacer types follow the monomer subfamilies (Mac)', dx=0.95)
    # ---- D junction positions
    ax = ax_at(fig, 0.85, 2.15, 2.75, 2.2)
    jf = rd('p3_junctions')
    if jf is None:
        missing(ax, 'junction_frames.tsv')
    else:
        gc_, sf = C(jf, 'genome'), C(jf, 'subfamily')
        s0, r0 = C(jf, 'stop_master', 'stop'), C(jf, 'resume_master', 'resume')
        d = jf.copy()
        d['g'] = pd.Categorical(d[gc_], ['Mac', 'Gar'])
        d = d.sort_values(['g', sf, s0]).reset_index(drop=True)
        for i, r in d.iterrows():
            ax.plot([r[s0], r[r0]], [i, i], color=GRID, lw=0.6)
            ax.plot(r[s0], i, 'o', ms=2.2, color='#8b1e3f')
            ax.plot(r[r0], i, 'o', ms=2.2, color='#1f6f8b')
        lab = [f"{r[gc_]} {str(r[C(jf, 'chrom')]).split('_')[-1]} {str(r[sf]).split('.')[-1]}" for _, r in d.iterrows()]
        ax.set_yticks(range(len(d))); ax.set_yticklabels(lab, fontsize=3.9)
        ax.set_ylim(len(d) - 0.5, -0.5)
        ax.set_xlabel('position in the monomer (common frame of the family)')
        ax.legend(handles=[Line2D([], [], marker='o', ls='', ms=3, color='#8b1e3f', label='last satellite base before the spacer (stop)'),
                           Line2D([], [], marker='o', ls='', ms=3, color='#1f6f8b', label='first satellite base after it (resume)')],
                  fontsize=5, loc='lower left', bbox_to_anchor=(-0.05, 1.0), ncol=2, columnspacing=0.6, handletextpad=0.2)
        d = d[d[s0].notna()]
        ncls = d[C(jf, 'junction_class')].nunique() if C(jf, 'junction_class') else len(d)
        despine(ax)
    plabel(fig, ax, 'd', f'Junctions: {ncls} different stop / resume pairs in {len(d) if jf is not None else 0} loci', dx=0.65, dy=0.22)
    # ---- E divergence: spacer vs flank vs between loci
    ax = ax_at(fig, 4.4, 2.15, 2.6, 2.2)
    ag = rd('p3_ages')
    cats = [('spacer_within_neighbours', 'spacers,\nneighbouring\nunits'), ('spacer_within_others', 'spacers,\ndistant\nunits'),
            ('flank_within_neighbours', 'satellite\nflanks,\nneighbours'), ('monomer_adjacent_in_flank', 'consecutive\nmonomers'),
            ('spacer_nearest_locus', 'spacer vs\nnearest\nother locus'), ('monomer_nearest_locus', 'monomer vs\nnearest\nother locus')]
    if ag is None:
        missing(ax, 'ages_per_locus.tsv')
    else:
        gc_ = C(ag, 'genome')
        rng = np.random.default_rng(1)
        for j, (c, l) in enumerate(cats):
            cc = C(ag, c)
            if cc is None:
                continue
            for k, G in enumerate(['Mac', 'Gar']):
                v = pd.to_numeric(ag[ag[gc_] == G][cc], errors='coerce').dropna()
                v = v[v > 0]
                xx = j + (k - 0.5) * 0.36
                ax.scatter(xx + rng.uniform(-0.09, 0.09, len(v)), v * 100, s=3, color=GCOL[G], marker=GMARK[G], lw=0, alpha=0.75)
                ax.plot([xx - 0.13, xx + 0.13], [v.median() * 100] * 2, color=GCOL[G], lw=1.3)
        ax.set_yscale('log'); ax.set_xticks(range(len(cats))); ax.set_xticklabels([l for _, l in cats], fontsize=4.8)
        ax.set_ylabel('divergence (% differences), one point per locus')
        ax.legend(handles=[Line2D([], [], marker=GMARK[G], ls='', ms=3, color=GCOL[G], label=f'{G} (bar = median)') for G in ['Mac', 'Gar']],
                  fontsize=5.2, loc='upper left')
        despine(ax)
    plabel(fig, ax, 'e', 'Spacers stay alike while the satellite flanks change', dx=0.45, dy=0.22)
    # ---- F copied block: MacSat168
    ax = ax_at(fig, 0.85, 0.6, 6.15, 0.7)
    cbk = rd('copied_block')
    if cbk is None:
        missing(ax, 'copied_block.tsv')
    else:
        sd, rn, sh = C(cbk, 'side'), C(cbk, 'run_number'), C(cbk, 'shared_with_reference_bp')
        for k, (side, col, lab) in enumerate((('start', '#4E79A7', 'reading away from the start of the run'),
                                               ('end', '#F28E2B', 'reading away from the end of the run'))):
            d = cbk[cbk[sd] == side]
            ax.bar(d[rn] + (k - 0.5) * 0.38, d[sh] / 1000, width=0.36, color=col, lw=0, label=lab)
            rr = d[C(cbk, 'reference_run')].iloc[0] if len(d) else None
            if rr is not None:
                ax.text(int(rr) + (k - 0.5) * 0.38, 16.8, 'ref', ha='center', fontsize=4.6, color=col)
        nn = cbk[cbk[sd] == 'start'][rn].max()
        n15 = int((cbk[cbk[sd] == 'start'][sh] >= 9000).sum())
        ax.set_xticks(range(1, int(nn) + 1)); ax.tick_params(axis='x', labelsize=5)
        ax.set_xlabel('run of the array in genome order'); ax.set_ylabel('kb identical\nto the reference', fontsize=5.5)
        ax.set_ylim(0, 25); ax.set_xlim(0.4, nn + 0.6); ax.set_yticks([0, 8, 16])
        ax.legend(fontsize=5.2, ncol=2, loc='upper right', bbox_to_anchor=(1.0, 1.12))
        despine(ax)
    fn = os.path.basename(resolve('copied_block') or '')
    plabel(fig, ax, 'f', f"A copied block in the {A.hor_family} array {'_'.join(fn.split('_')[:2])}: sequence shared with one reference run (exploratory)", dx=0.6, dy=0.08)
    footer(fig, fid)
    save(fig, fid)


# ================================================================== LEV6: array architecture
def draw_strip(ax, loc, runs, parts, span_max, colr, y0=0):
    """one locus as a strip: runs of the dominant family (class colour, upper half = + strand relative to the satellite),
    other families (slate), gene-array runs (hatched), RTE (amber tick above), ~6-kb insert (black tick below), assembly gaps (x)"""
    r = runs[runs[C(runs, 'locus_id')] == loc]
    p = parts[parts[C(parts, 'locus_id')] == loc] if parts is not None else None
    if r.empty:
        return
    s0 = min(r[C(runs, 'start0')].min(), p[C(parts, 'start0')].min() if p is not None and len(p) else 1e18)
    e0 = max(r[C(runs, 'end')].max(), p[C(parts, 'end')].max() if p is not None and len(p) else 0)
    ax.add_patch(Rectangle((0, y0 - 0.06), (e0 - s0) / 1e3, 0.12, color='#dcd7cc', lw=0))
    dom = r[C(runs, 'family')].value_counts().idxmax()
    for _, q in r.iterrows():
        a, b = (q[C(runs, 'start0')] - s0) / 1e3, (q[C(runs, 'end')] - s0) / 1e3
        up = str(q[C(runs, 'strand_relative_to_satellite')]) != '-'
        yy = y0 if up else y0 - 0.3
        kind = str(q[C(runs, 'kind')])
        if kind == 'GENE':
            ax.add_patch(Rectangle((a, yy), b - a, 0.3, facecolor='#e6f4ee', edgecolor=CLASS_COL['gene array'], hatch='//////', lw=0.3))
        else:
            col = colr if q[C(runs, 'family')] == dom else '#9aa5b4'
            ax.add_patch(Rectangle((a, yy), max(b - a, span_max / 900), 0.3, color=col, lw=0))
    if p is not None:
        kc = C(parts, 'kind')
        for _, q in p[p[kc].isin(['RTE', 'INS', 'GAP'])].iterrows():
            a = (q[C(parts, 'start0')] - s0) / 1e3
            if q[kc] == 'RTE':
                ax.plot([a, a], [y0 + 0.34, y0 + 0.46], color=AMBER, lw=0.6)
            elif q[kc] == 'INS':
                ax.plot([a, a], [y0 - 0.34, y0 - 0.46], color='#222222', lw=0.6)
            else:
                ax.plot(a, y0, marker='x', ms=2.5, color=INK, mew=0.6)
    return (e0 - s0) / 1e3, dom


def fig_arch(fid):
    fig = new_fig(9.0)
    ax_ = rd('axes_loci')
    runs = rd('level1_runs')
    parts = rd('level2_parts', usecols=lambda c: c in ('locus_id', 'kind', 'start0', 'end'))
    if ax_ is None:
        ax = ax_at(fig, 0.5, 4, 6, 3); missing(ax, 'axes_loci.tsv'); save(fig, fid); return
    nc, gc_, lc, sp_ = C(ax_, 'new_class'), C(ax_, 'genome'), C(ax_, 'locus_id'), C(ax_, 'span_bp')
    classes = [c for c in CLASS_ORDER if c in set(ax_[nc])]
    # ---- choose one example per class
    ex = {}
    over = dict(kv.split('=') for kv in A.arch_examples.split(';') if '=' in kv) if A.arch_examples else {}
    amb = C(ax_, 'ambiguous')
    for c in classes:
        if c in over and over[c] in set(ax_[lc]):
            ex[c] = over[c]; continue
        if c == 'composite, regular units' and A.p_example in set(ax_[lc]):
            ex[c] = A.p_example; continue
        d = ax_[(ax_[nc] == c)].copy()
        d['gapsum'] = sum(pd.to_numeric(d[C(ax_, g)], errors='coerce').fillna(0) for g in ('A_gap', 'B_gap', 'C_gap'))
        d['ok'] = (d[sp_] >= 30000) & (d[sp_] <= 400000) & (pd.to_numeric(d[amb], errors='coerce').fillna(0) == 0)
        d['cx'] = ~d[C(ax_, 'dominant_family')].astype(str).str.contains('Micro|LowC|Simple')
        d = d.sort_values(['ok', 'cx', 'gapsum', sp_], ascending=[False, False, False, False])
        ex[c] = d[lc].iloc[0]
    # ---- A + B: class rows with definition, example strip, counts
    n = len(classes)
    rowh = 0.34
    top = 8.45
    span_max = 400.0
    axS = ax_at(fig, 2.75, top - n * rowh, 2.75, n * rowh)
    axS.set_xlim(-5, span_max * 1.3); axS.set_ylim(-n + 0.35, 0.75); axS.set_yticks([])
    axD = ax_at(fig, 0.15, top - n * rowh, 2.55, n * rowh); axD.axis('off'); axD.set_xlim(0, 1); axD.set_ylim(-n + 0.35, 0.75)
    axN = ax_at(fig, 5.75, top - n * rowh, 1.25, n * rowh); axN.set_ylim(-n + 0.35, 0.75); axN.set_yticks([])
    cnt = ax_.groupby([nc, gc_]).size()
    mx = cnt.max()
    for i, c in enumerate(classes):
        y = -i
        col = CLASS_COL[c]
        axD.add_patch(Rectangle((0.0, y - 0.17), 0.07, 0.42, color=col, lw=0))
        axD.text(0.035, y + 0.04, CLASS_LET[c], ha='center', va='center', fontsize=6, fontweight='bold', color=txtcol(col))
        axD.text(0.1, y + 0.2, c, fontsize=6, va='center', fontweight='bold')
        axD.text(0.1, y - 0.07, CLASS_DEF[c], fontsize=4.8, va='center', color=INK2)
        res = draw_strip(axS, ex[c], runs, parts, span_max, col, y0=y) if runs is not None else None
        if res:
            L, dom = res
            g = ax_[ax_[lc] == ex[c]].iloc[0]
            axS.text(L + 4, y, f"{dom}, {str(g[C(ax_, 'chrom')]).split('_')[-1]}, {L:.0f} kb", fontsize=4.6, va='center',
                     color=INK2, clip_on=False)
        for k, G in enumerate(GEN):
            v = int(cnt.get((c, G), 0))
            yy = y + 0.12 - k * 0.27
            axN.barh(yy, v, height=0.22, color=col if G == 'Mac' else 'white', edgecolor=col, lw=0.6)
            axN.text(v + mx * 0.03, yy, f'{v}', va='center', fontsize=4.8)
    axS.set_xlabel('kb from the first element of the locus (upper half = strand of the satellite, lower = opposite)', fontsize=5.2)
    axS.set_xticks([0, 100, 200, 300, 400])
    despine(axS, left=False)
    axN.set_xlim(0, mx * 1.25); axN.set_xlabel('loci (>= 10 kb of runs)', fontsize=5.5)
    despine(axN, left=False)
    axN.legend(handles=[Patch(facecolor='white', edgecolor=INK, lw=0.6, label='Gar'), Patch(facecolor=INK2, label='Mac')], fontsize=5,
               loc='lower right')
    axS.legend(handles=[Patch(color=INK2, label='runs of the dominant family (class colour)'), Patch(color='#9aa5b4', label='other satellite family'),
                        Patch(facecolor='#e6f4ee', edgecolor=CLASS_COL['gene array'], hatch='//////', label='gene-array run'),
                        Patch(color='#dcd7cc', label='interruption'), Line2D([], [], color=AMBER, lw=1, label='RTE LINE (tick above)'),
                        Line2D([], [], color='#222222', lw=1, label='~6-kb insert (tick below)'),
                        Line2D([], [], marker='x', ls='', color=INK, ms=3, label='assembly gap')],
              fontsize=4.9, ncol=4, loc='lower left', bbox_to_anchor=(-0.95, 1.01), handlelength=1.0, columnspacing=0.8)
    plabel(fig, axD, 'a', 'Architecture classes: definition and one example locus each', dx=0.0, dy=0.38)
    plabel(fig, axN, 'b', 'Loci per class', dx=0.1, dy=0.38)
    # ---- C largest satellite DNA region per chromosome
    cc_ = C(ax_, 'candidate_centromere_array')
    cand = ax_[pd.to_numeric(ax_[cc_], errors='coerce') == 1]
    axC = ax_at(fig, 0.75, 3.3, 6.25, 0.62)
    chs = sorted({int(re.search(r'LG(\d+)', s).group(1)) for s in cand[C(ax_, 'chrom')]})
    axC.set_xlim(min(chs) - 0.6, max(chs) + 0.6); axC.set_ylim(-1.6, 0.6)
    for k, G in enumerate(['Mac', 'Gar']):
        d = cand[cand[gc_] == G]
        for _, r in d.iterrows():
            x = int(re.search(r'LG(\d+)', r[C(ax_, 'chrom')]).group(1))
            c = r[nc]; col = CLASS_COL.get(c, '#ccc')
            axC.add_patch(Rectangle((x - 0.45, -k - 0.42), 0.9, 0.84, color=col, lw=0))
            fam = str(r[C(ax_, 'dominant_family')]).replace('GarSat', '').replace('MacSat', '')
            axC.text(x, -k + 0.12, CLASS_LET.get(c, '?'), ha='center', va='center', fontsize=5.8, fontweight='bold', color=txtcol(col))
            axC.text(x, -k - 0.2, fam, ha='center', va='center', fontsize=3.8, color=txtcol(col))
    axC.set_yticks([0, -1]); axC.set_yticklabels(['Mac', 'Gar'], fontsize=6)
    axC.set_xticks(chs); axC.set_xticklabels([f'{c:02d}' for c in chs], fontsize=5)
    axC.set_xlabel('chromosome (LG); letter = class, number = dominant family (GarSat / MacSat number)', fontsize=5.5)
    despine(axC, left=False); axC.spines['bottom'].set_visible(False); axC.tick_params(axis='x', length=0)
    plabel(fig, axC, 'c', 'Class of the largest satellite DNA region of each chromosome (in the synteny-inferred interval)', dx=0.45)
    # ---- D P / I decision
    axP = ax_at(fig, 0.75, 0.75, 2.75, 1.95)
    pi = rd('pi_table')
    if pi is None:
        missing(axP, 'P_I_decision_table.tsv')
    else:
        xr, yr, st, gg = C(pi, 'period_unit_regularity'), C(pi, 'same_sequence_share'), C(pi, 'class_subtype'), C(pi, 'genome')
        smap = {'P': ('composite, regular units', 'P'), 'I.rs': ('composite, uneven blocks', 'I, recurrent spacer'),
                'I.irr': ('interrupted heterogeneous', 'I, irregular')}
        rng = np.random.default_rng(3)
        seen = set()
        for _, r in pi.iterrows():
            s = str(r[st]); key = 'P' if s.startswith('P') else s
            cl, lab = smap.get(key, ('unclassified', s))
            x = float(r[xr]) + rng.uniform(-0.012, 0.012); y = float(r[yr]) + rng.uniform(-0.012, 0.012)
            axP.scatter(x, y, s=10, marker=GMARK[r[gg]], color=CLASS_COL[cl], edgecolor='white', lw=0.3, zorder=3)
            seen.add((lab, cl))
        th = rd('axes_thresholds')
        preg, psame = 0.7, 0.5
        if th is not None:
            tv = dict(zip(th[C(th, 'threshold')], th[C(th, 'value')]))
            preg, psame = float(tv.get('P_MIN_REG', 0.7)), float(tv.get('P_MIN_SAME', 0.5))
        axP.axvline(preg, color=INK, lw=0.6, ls='--'); axP.axhline(psame, color=INK, lw=0.6, ls='--')
        axP.text(preg + 0.01, 0.02, f'{preg:.2f}', fontsize=5); axP.text(0.02, psame + 0.015, f'{psame:.2f}', fontsize=5)
        axP.text(0.99, 0.99, 'P', fontsize=8, fontweight='bold', ha='right', va='top', transform=axP.transAxes, color=CLASS_COL['composite, regular units'])
        axP.set_xlabel('unit regularity (share within 25 % of median length)')
        axP.set_ylabel('same-sequence share of interruptions')
        axP.set_xlim(-0.03, 1.05); axP.set_ylim(-0.03, 1.08)
        hd = [Line2D([], [], marker='o', ls='', ms=4, color=c_ and CLASS_COL[c_], label=l) for l, c_ in sorted(seen)]
        hd += [Line2D([], [], marker=GMARK[G], ls='', ms=4, color=INK2, label=G) for G in GEN]
        axP.legend(handles=hd, fontsize=5, loc='lower left', bbox_to_anchor=(0.0, 0.05))
        despine(axP)
    plabel(fig, axP, 'd', 'P or I: loci with >= 4 composite units', dx=0.62)
    # ---- E Gar vs Mac contrast of the 03 satellite
    axE = ax_at(fig, 4.45, 0.95, 2.55, 1.75)
    fams = A.lineage_families.split(',')
    for i, fm in enumerate(fams):
        d = ax_[ax_[C(ax_, 'dominant_family')] == fm]
        b = 0
        for c in CLASS_ORDER:
            v = int((d[nc] == c).sum())
            if v == 0:
                continue
            axE.barh(i, v, left=b, color=CLASS_COL[c], height=0.62, lw=0.3, edgecolor='white')
            axE.text(b + v / 2, i, f'{CLASS_LET[c]} {v}' if v >= 2 else f'{v}', ha='center', va='center', fontsize=5, color=txtcol(CLASS_COL[c]))
            b += v
        axE.text(b + 0.4, i, f'{len(d)} loci', va='center', fontsize=5.2)
    axE.set_yticks(range(len(fams))); axE.set_yticklabels(fams, fontsize=6); axE.invert_yaxis()
    axE.set_xlabel('loci dominated by the family')
    axE.set_xlim(0, max(1, max(int((ax_[C(ax_, 'dominant_family')] == f).sum()) for f in fams)) * 1.25)
    used = [c for c in CLASS_ORDER if ax_[ax_[C(ax_, 'dominant_family')].isin(fams)][nc].eq(c).any()]
    axE.text(0.0, -0.3, 'colours and letters = classes as keyed in a', transform=axE.transAxes, fontsize=5.2, color=INK2)
    despine(axE)
    plabel(fig, axE, 'e', 'The same satellite, two architectures', dx=0.6)
    footer(fig, fid, 'Classes from the four axes (axes_loci.tsv, array_axes.py); panel d from the P / I decision table (array_architecture.py rules).')
    save(fig, fid)


# ================================================================== LEV3B: below the subfamily (nested classification)
SFPAL = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#76B7B2', '#EDC948', '#9C755F']


def lighten(c, f):
    rgb = matplotlib.colors.to_rgb(c)
    return tuple(1 - (1 - x) * f for x in rgb)


def icicle(ax, G, fam, fs=5.0, rowlabels=True, show_bp=True):
    """partition of the family's confident bp: family / subfamily (applied, level 1) / level-2 group / letter / variant"""
    nodes, cn, lv = rd('l2_nodes', G), rd('l2_classes', G), rd('letter_variants', G)
    if nodes is None or cn is None:
        missing(ax, 'subfamily_level2 tables'); return None
    nd = nodes[nodes[C(nodes, 'family')] == fam]
    if nd.empty:
        missing(ax, f'{fam} not in nodes.tsv'); return None
    lvc, nc_, bpc, cpc = C(nd, 'level'), C(nd, 'node'), C(nd, 'confident_bp'), C(nd, 'copies')
    root = nd[nd[lvc] == 0].iloc[0]
    tot = float(root[bpc])
    H = 0.86
    Y = {0: 4, 1: 3, 2: 2, 'L': 1, 'V': 0}
    ax.set_xlim(0, 1); ax.set_ylim(-0.1, 4.95); ax.axis('off')

    def box(x, w, y, col, lab='', hatch=None, tc=None, rot=0, size=fs):
        ax.add_patch(Rectangle((x, y), w, H, facecolor=col, edgecolor='white', lw=0.4, hatch=hatch))
        if lab:
            ax.text(x + w / 2, y + H / 2, lab, ha='center', va='center', fontsize=size, color=tc or txtcol(matplotlib.colors.to_hex(col)), rotation=rot, clip_on=True)
    box(0, 1, Y[0], '#3b3b3b', f"{fam}   {tot / 1e6:.2f} Mb, {int(root[cpc]):,} sampled copies, {int(root[C(nd, 'classes')])} classes, {int(root[C(nd, 'letters')])} letters", size=fs + 0.4)
    vmap = {}
    if lv is not None:
        for _, r in lv[lv[C(lv, 'family')] == fam].iterrows():
            if str(r[C(lv, 'status')]) == 'variants':
                vmap[r[C(lv, 'letter')]] = [(a.split(':')[0], float(a.split(':')[1])) for a in str(r[C(lv, 'variant_shares')]).split(';') if ':' in a]
    x1 = 0.0
    l1 = nd[nd[lvc] == 1].sort_values(nc_)
    stats = dict(l1=len(l1), l2=0, letters=0, cut_letters=0, variants=0)
    cnf = cn[cn[C(cn, 'family')] == fam]
    for i, (_, r1) in enumerate(l1.iterrows()):
        col = SFPAL[i % len(SFPAL)]
        w1 = float(r1[bpc]) / tot
        short = str(r1[nc_]).replace(fam + '.', '')
        sil = r1[C(nd, 'silhouette')]
        lab = f"{short}\n{float(r1[bpc]) / 1e6:.2f} Mb\n{int(r1[cpc]):,} copies" if w1 > 0.12 else (f'{short}' if w1 > 0.025 else '')
        box(x1, w1, Y[1], col, lab)
        l2 = nd[(nd[lvc] == 2) & (nd[C(nd, 'parent')] == r1[nc_])].sort_values(nc_)
        keys = []
        if l2.empty:
            box(x1, w1, Y[2], lighten(col, 0.25), 'no 2nd split' if w1 > 0.09 else '', tc=INK2, size=fs - 0.4)
            keys.append((r1[nc_], x1, w1))
        else:
            x2 = x1
            for _, r2 in l2.iterrows():
                w2 = float(r2[bpc]) / tot
                expl = str(r2[C(nd, 'label')]) == 'exploratory'
                nm = str(r2[nc_]).replace(fam + '.', '')
                lab = (f"{nm}\n{int(r2[cpc]):,}" if w2 > 0.05 else (nm.split('.')[-1] if w2 > 0.012 else ''))
                box(x2, w2, Y[2], lighten(col, 0.6), lab, hatch='////' if expl else None, size=fs - 0.4)
                keys.append((r2[nc_], x2, w2)); x2 += w2
            stats['l2'] += len(l2)
        for key, xk, wk in keys:
            d = cnf[cnf[C(cnf, 'level2')] == key].groupby(C(cnf, 'letter'))[C(cnf, 'confident_bp')].sum().sort_values(ascending=False)
            s = d.sum() or 1
            xl = xk
            for j, (lt, b) in enumerate(d.items()):
                wl = wk * b / s
                box(xl, wl, Y['L'], lighten(col, 0.42 if j % 2 == 0 else 0.3), str(lt).split('.')[-1] if wl > 0.022 else '', rot=90 if wl < 0.04 else 0, size=fs - 0.8)
                vs = vmap.get(lt)
                if vs:
                    xv = xl
                    for k, (vn, sh) in enumerate(vs):
                        box(xv, wl * sh, Y['V'], lighten(col, 0.55 if k % 2 == 0 else 0.35), vn if wl * sh > 0.012 else '', size=fs - 0.8)
                        xv += wl * sh
                    stats['variants'] += len(vs)
                else:
                    box(xl, wl, Y['V'], '#f1f1f1', '')
                xl += wl
        x1 += w1
    lets = cnf.groupby(C(cnf, 'letter'))[C(cnf, 'level2')].nunique()
    stats['letters'] = len(lets); stats['cut_letters'] = int((lets > 1).sum())
    if rowlabels:
        for k, lab in ((0, 'family'), (1, 'subfamily\n(applied, level 1)'), (2, 'level 2'), ('L', 'letter (90 %)'), ('V', 'variant\n(per copy)')):
            ax.text(-0.01, Y[k] + H / 2, lab, ha='right', va='center', fontsize=fs + 0.3, clip_on=False)
    return stats


def matrix_panel(fig, x0, y0, w, h, G, fam, bars):
    """sampled copies (rows) at the family's linked positions; bars = list of (title, column) with columns sf, l2, let"""
    sc, dpos = rd('sampled_copies', G), rd('diag_positions', G)
    cnod = rd('l2_copies', G)
    rep = None
    rp = resolve('representatives', G)
    if rp:
        name = None
        for line in open(rp):
            line = line.strip()
            if line.startswith('>'):
                name = line[1:].split()[0]
            elif name == fam:
                rep = (rep or '') + line.upper()
    nb = len(bars)
    axb = [ax_at(fig, x0 + i * 0.2, y0, 0.16, h) for i in range(nb)]
    axm = ax_at(fig, x0 + nb * 0.2 + 0.05, y0, w - nb * 0.2 - 0.05, h)
    if sc is None or dpos is None or rep is None:
        missing(axm, 'sampled_copies / diagnostic_positions'); return axb, axm
    d = sc[sc[C(sc, 'family')] == fam].reset_index(drop=True)
    d['sf'] = d[C(d, 'class_subfamily', 'subfamily')].astype(str)
    d['let'] = d[C(d, 'letter')].astype(str)
    d['l2'] = d['sf']
    if cnod is not None:
        cc = cnod[cnod[C(cnod, 'family')] == fam]
        m = dict(zip(cc[C(cc, 'copy_index')], cc[C(cc, 'level2')]))
        d['l2'] = [str(m.get(i, '')).replace(fam + '.', '') for i in range(len(d))]
    d = d.sort_values(['sf', 'l2', 'let']).reset_index(drop=True)
    cols = sorted(int(x) - 1 for x in dpos[dpos[C(dpos, 'family')] == fam][C(dpos, 'rep_position_1based')])
    M = np.array([project(rep, s.upper())[cols] for s in d[C(d, 'sequence')]])
    code = {'A': 0, 'C': 1, 'G': 2, 'T': 3, '-': 4}
    I = np.vectorize(lambda x: code.get(x, 4))(M)
    axm.imshow(I, aspect='auto', interpolation='nearest', cmap=ListedColormap([NUC[b] for b in 'ACGT-']), vmin=-0.5, vmax=4.5)
    axm.set_xticks(range(len(cols))); axm.set_xticklabels([c + 1 for c in cols], rotation=90, fontsize=5)
    axm.set_yticks([])
    axm.set_xlabel(f'linked position on the {len(rep)}-bp representative', fontsize=6)
    sfs = list(dict.fromkeys(d['sf']))
    sfcol = {s: SFPAL[i % len(SFPAL)] for i, s in enumerate(sfs)}
    import itertools
    for (title, col), a in zip(bars, axb):
        vals = d[col].tolist()
        if col == 'sf':
            cmap = sfcol
        else:
            cmap = {}
            for s in sfs:
                u = list(dict.fromkeys(d.loc[d['sf'] == s, col]))
                for i, v in enumerate(u):
                    cmap.setdefault(v, lighten(sfcol[s], [0.85, 0.55, 0.35, 0.7, 0.45, 0.25][i % 6]))
        a.imshow(np.array([[matplotlib.colors.to_rgb(cmap[v])] for v in vals]), aspect='auto', interpolation='nearest')
        a.set_xticks([]); a.set_yticks([])
        a.set_title(title, fontsize=5.2, rotation=90, va='bottom')
        for s in a.spines.values():
            s.set_linewidth(0.3)
        st = 0
        for v, grp in itertools.groupby(vals):
            n = len(list(grp))
            if v and n > len(vals) * 0.04:
                lab = v.split('.')[-1] if col == 'let' else v
                a.text(0, st + n / 2, lab, rotation=90, ha='center', va='center', fontsize=4.4, color=txtcol(matplotlib.colors.to_hex(cmap[v])))
            st += n
    axm.legend(handles=[Patch(color=NUC[b], label=b if b != '-' else 'gap') for b in 'ACGT-'], fontsize=5, ncol=5, loc='lower right',
               bbox_to_anchor=(1.0, 1.0), handlelength=0.8, columnspacing=0.6)
    axb[0].set_ylabel(f'{len(d):,} sampled copies, sorted by subfamily, level 2, letter', fontsize=5.5)
    return axb, axm


def fig_nested(fid):
    fig = new_fig(9.0)
    fam = A.worked_family
    GW = 'Mac' if fam.startswith('Mac') else 'Gar'
    # ---- a icicle of the worked family
    ax = ax_at(fig, 1.05, 6.55, 5.95, 2.0)
    st = icicle(ax, GW, fam, fs=5.2)
    plabel(fig, ax, 'a', f'{fam} below the subfamily: width = confident satellite bp', dx=0.8)
    if st:
        ax.text(1.0, -0.12, f"level 2: {st['l2']} groups; {st['letters']} letters, {st['cut_letters']} of them split between level-2 groups; "
                f"{st['variants']} variants; hatched = level-2 split with silhouette < 0.50 (exploratory); blank variant row = no variants called",
                transform=ax.transAxes, ha='right', va='top', fontsize=4.8, color=INK2)
    # ---- b, c contrast families
    cons = [f for f in A.nested_contrast.split(',') if f]
    for k, cf_ in enumerate(cons[:2]):
        Gc = 'Mac' if cf_.startswith('Mac') else 'Gar'
        axc = ax_at(fig, 1.05 + k * 3.05, 4.55, 2.9, 1.35)
        icicle(axc, Gc, cf_, fs=4.6, rowlabels=(k == 0))
        plabel(fig, axc, 'bc'[k], f'{cf_} (contrast)', dx=0.05 if k else 0.8)
    # ---- d copies x linked positions with the level-2 bar
    axb, axm = matrix_panel(fig, 0.55, 0.95, 3.6, 2.95, GW, fam, [('subfamily', 'sf'), ('level 2', 'l2'), ('letter', 'let')])
    plabel(fig, axb[0], 'd', f'{fam} copies at the family\'s linked positions', dx=0.15, dy=0.4)
    # ---- e level-2 split genome-wide: silhouettes
    ax = ax_at(fig, 4.75, 2.6, 2.25, 1.3)
    ok = False
    scol = {'split': RED, 'silhouette below threshold': '#9aa3ad', 'groups cut across classes': AMBER, 'no linked positions': '#7fb8e6',
            'too few copies': '#d9d6cf', 'second group below 2 % of the copies': '#8c564b', 'one group holds all classes': '#bcbd22'}
    seen = set()
    summ = {}
    for i, G in enumerate(GEN):
        nd = rd('l2_nodes', G)
        if nd is None:
            continue
        ok = True
        l1 = nd[nd[C(nd, 'level')] == 1]
        l0 = nd[nd[C(nd, 'level')] == 0]
        rng = np.random.default_rng(5)
        for _, r in l1.iterrows():
            s = pd.to_numeric(r[C(nd, 'silhouette')], errors='coerce')
            stt = str(r[C(nd, 'status')])
            yv = s if not np.isnan(s) else 0.02
            ax.scatter(i + rng.uniform(-0.18, 0.18), yv, s=9, color=scol.get(stt, '#555555'), marker=GMARK[G], lw=0, zorder=3)
            seen.add(stt)
            if str(r[C(nd, 'node')]).startswith(fam + '.') and G == GW:
                pass
        summ[G] = (len(l0), len(l1), int((l1[C(nd, 'status')] == 'split').sum()), int((nd[C(nd, 'level')] == 2).sum()))
    if not ok:
        missing(ax, 'nodes.tsv')
    else:
        ax.axhline(0.40, color=INK, lw=0.6, ls='--'); ax.axhline(0.50, color=INK2, lw=0.5, ls=':')
        ax.text(-0.48, 0.40, 'SUBSIL 0.40', fontsize=4.8, va='bottom', ha='left'); ax.text(-0.48, 0.50, 'exploratory below 0.50', fontsize=4.8, va='bottom', ha='left', color=INK2)
        ax.set_xticks([0, 1]); ax.set_xticklabels([f'{G}\n{summ[G][2]} of {summ[G][1]} split again\ninto {summ[G][3]} groups' if G in summ else G for G in GEN], fontsize=5)
        ax.set_xlim(-0.5, 1.5); ax.set_ylim(0, 1.3); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
        ax.set_ylabel('silhouette of the level-2 split\n(one point per applied subfamily)', fontsize=5.5)
        ax.legend(handles=[Patch(color=scol[s], label=s.replace(' of the copies', '')) for s in scol if s in seen], fontsize=4.4, loc='upper center', ncol=2, handlelength=0.8, columnspacing=0.5)
        despine(ax)
    plabel(fig, ax, 'e', 'Second split inside the applied subfamilies', dx=0.6)
    # ---- f letters per subfamily
    ax = ax_at(fig, 4.75, 0.75, 2.25, 1.05)
    bins = [(1, 1, '1'), (2, 2, '2'), (3, 5, '3-5'), (6, 10, '6-10'), (11, 10 ** 6, '>10')]
    ok = False
    for i, G in enumerate(GEN):
        lt = rd('letters', G)
        if lt is None:
            continue
        ok = True
        n = lt.groupby(C(lt, 'subfamily')).size()
        sfx = rd('subfamilies', G)
        if sfx is not None:
            n = n.reindex(sfx[C(sfx, 'subfamily')]).fillna(0)
        v = [int(((n >= a) & (n <= b)).sum()) for a, b, _ in bins]
        xs = np.arange(len(bins)) + (i - 0.5) * 0.38
        ax.bar(xs, v, width=0.36, color=GCOL[G], lw=0, label=f'{G} ({len(n):,} subfamilies)')
        for x, y in zip(xs, v):
            ax.text(x, y * 1.15, f'{y:,}', ha='center', va='bottom', fontsize=4.4)
    if not ok:
        missing(ax, 'letters.tsv')
    else:
        ax.set_yscale('log'); ax.set_ylim(0.8, 2e4)
        ax.set_xticks(range(len(bins))); ax.set_xticklabels([b[2] for b in bins])
        ax.set_xlabel('letters per subfamily'); ax.set_ylabel('subfamilies (log)')
        ax.legend(fontsize=5, loc='upper right')
        despine(ax)
    plabel(fig, ax, 'f', 'How many letters a subfamily holds', dx=0.6)
    footer(fig, fid, 'Level 2 = fresh second split of the applied subfamilies (code/subfamily_level2.py; rule of denovo_final.py, SUBSIL 0.40, purity >= 0.80; no copy-end repair).')
    save(fig, fid)


# ================================================================== LEV7: orders of repetition, monomer to chromosome
def wq(vals, w, q):
    o = np.argsort(vals); v = np.asarray(vals)[o]; ww = np.asarray(w, float)[o]; c = np.cumsum(ww) / ww.sum()
    return float(np.interp(q, c, v))


def order_values(G, fam):
    """per order: (values bp, weights, count text, source tag) for one family"""
    out = collections.OrderedDict()
    ax_ = rd('axes_loci'); runs = rd('level1_runs'); cu = rd('composite_units'); ub = rd('unit_blocks'); l4 = rd('level4_type_order')
    loci = ax_[(ax_[C(ax_, 'genome')] == G) & (ax_[C(ax_, 'dominant_family')] == fam)] if ax_ is not None else None
    lid = set(loci[C(ax_, 'locus_id')]) if loci is not None else set()
    comp = set(loci[loci[C(ax_, 'new_class')].astype(str).str.startswith('composite')][C(ax_, 'locus_id')]) if loci is not None else set()
    # monomer
    lh = rd('p4_lenhist', G); cf = rd('classes_families', G)
    if lh is not None:
        d = lh[(lh[C(lh, 'family')] == fam) & (lh[C(lh, 'level')] == 'all')]
        nc = int(cf[cf[C(cf, 'family')] == fam][C(cf, 'good_copies')].sum()) if cf is not None else 0
        ncl = int((cf[C(cf, 'family')] == fam).sum()) if cf is not None else 0
        out['monomer (copy)'] = (d[C(d, 'length_bp')].values, d[C(d, 'copies')].values, f'{nc:,} copies, {ncl} classes', 'step 03; P4')
    # n-mer
    cl = rd('p1_labels', G)
    if cl is not None:
        d = cl[cl[C(cl, 'family')] == fam]
        m = d[d[C(cl, 'category')] != 'single unit']
        out['n-mer unit (hidden multiple)'] = (m[C(cl, 'unit_bp')].values, np.ones(len(m)), f'{len(m)} of {len(d)} classes', 'P1 n-mer test')
    # version motif (exploratory)
    oa = rd('p9_order', G)
    mono = None
    if 'monomer (copy)' in out and len(out['monomer (copy)'][0]):
        mono = wq(out['monomer (copy)'][0], out['monomer (copy)'][1], 0.5)
    if oa is not None and mono:
        d = oa[oa[C(oa, 'family')] == fam].drop_duplicates(C(oa, 'array'))
        rep = d[d[C(oa, 'answer')].astype(str).str.contains('repeating motif')]
        vals = []
        for t in rep[C(oa, 'top_motifs')].astype(str):
            mm = re.match(r'([A-Za-z|]+)x(\d+)', t.split(';')[0])
            if mm:
                vals.append(len(re.sub(r'[^A-Za-z]', '', mm.group(1))) * mono)
        out['version motif (exploratory)'] = (np.array(vals), np.ones(len(vals)), f'{len(rep)} of {len(d)} arrays', 'P9 (exploratory)')
    # satellite block = run
    if runs is not None:
        d = runs[(runs[C(runs, 'locus_id')].isin(lid)) & (runs[C(runs, 'kind')] == 'RUN') & (runs[C(runs, 'family')] == fam)]
        out['satellite block (run)'] = (d[C(runs, 'bp')].values, np.ones(len(d)), f'{len(d):,} runs', 'level 1 runs')
    # composite unit
    if cu is not None:
        d = cu[cu[C(cu, 'locus_id')].isin(comp) & (pd.to_numeric(cu[C(cu, 'has_gap')], errors='coerce') == 0)]
        out['composite unit (block + spacer)'] = (d[C(cu, 'unit_bp')].values, np.ones(len(d)), f'{len(d):,} units, {len(comp)} loci' if comp else 'none (no recurrent spacer)', 'level 3 units')
    # block of like units
    if ub is not None:
        d = ub[ub[C(ub, 'locus_id')].isin(comp) & (pd.to_numeric(ub[C(ub, 'n_units')], errors='coerce') >= 2)]
        bp = (d[C(ub, 'end')] - d[C(ub, 'start0')]).values
        out['block of like units'] = (bp, np.ones(len(bp)), f'{len(bp)} blocks (>= 2 units)' if comp else 'none (no units)', 'unit blocks')
    # second-order period
    if l4 is not None:
        d = l4[l4[C(l4, 'locus_id')].isin(comp)]
        hit = pd.to_numeric(d[C(l4, 'second_order_period_units')], errors='coerce').dropna()
        out['second-order period of units'] = (np.array([]) if hit.empty else hit.values * 13000, np.ones(len(hit)), f'{len(hit)} of {len(d)} loci' if comp else 'not tested (no units)', 'level 4 test')
    # array
    if loci is not None:
        cc = pd.to_numeric(loci[C(ax_, 'candidate_centromere_array')], errors='coerce').fillna(0).values
        out['array (locus)'] = (loci[C(ax_, 'span_bp')].values, np.ones(len(loci)), f'{len(loci)} loci ({int(cc.sum())} largest)', 'axes_loci', cc)
    # chromosome
    cs = rd('chrom_sizes', G)
    if cs is not None and loci is not None:
        cs.columns = ['chrom', 'bp'] + list(cs.columns[2:])
        chs = set(loci[C(ax_, 'chrom')])
        v = cs[cs['chrom'].isin(chs)]['bp'].values
        out['chromosome'] = (v, np.ones(len(v)), f'{len(v)} chromosomes', 'chrom.sizes')
    return out


def fig_orders(fid):
    fig = new_fig(9.0)
    fam, con = A.worked_family, A.orders_contrast
    GF = 'Mac' if fam.startswith('Mac') else 'Gar'
    GC = 'Mac' if con.startswith('Mac') else 'Gar'
    OF, OC = order_values(GF, fam), order_values(GC, con)
    names = list(OF.keys())
    for k in OC:
        if k not in names:
            names.append(k)
    # ---- a ladder on one log scale
    n = len(names)
    rowh = 0.3
    ax = ax_at(fig, 1.75, 8.55 - n * rowh, 3.0, n * rowh)
    ax.set_xscale('log'); ax.set_xlim(50, 2e8); ax.set_ylim(n - 0.5, -0.5)
    cF, cC = '#1f8a8a', '#2f7fc1'
    for i, k in enumerate(names):
        for O, col, off in ((OF, cF, -0.15), (OC, cC, 0.15)):
            if k not in O:
                continue
            vals, w = np.asarray(O[k][0], float), np.asarray(O[k][1], float)
            y = i + off
            if len(vals) == 0:
                ax.text(60, y, 'none', fontsize=5, va='center', color=col)
                continue
            q05, q25, q50, q75, q95 = (wq(vals, w, q) for q in (0.05, 0.25, 0.5, 0.75, 0.95))
            ax.plot([q05, q95], [y, y], color=col, lw=0.8)
            ax.add_patch(Rectangle((q25, y - 0.1), max(q75 - q25, q25 * 0.02), 0.2, color=col, lw=0, alpha=0.85))
            ax.plot([q50, q50], [y - 0.14, y + 0.14], color='white' if q75 > q25 * 1.1 else INK, lw=0.9)
            if len(O[k]) > 4:      # mark largest regions among arrays
                cc = np.asarray(O[k][4])
                ax.scatter(vals[cc == 1], np.full(int((cc == 1).sum()), y), s=4, color=INK, zorder=4, lw=0)
        ax.axhline(i + 0.5, color=GRID, lw=0.3)
    ax.set_yticks(range(n)); ax.set_yticklabels(names, fontsize=5.8)
    ax.set_xlabel('size of one copy of the order (bp, log scale; box = IQR, line = 5-95 %, tick = median)', fontsize=5.6)
    for xv, lab in ((1e2, '100 bp'), (1e3, '1 kb'), (1e4, '10 kb'), (1e5, '100 kb'), (1e6, '1 Mb'), (1e7, '10 Mb'), (1e8, '100 Mb')):
        ax.axvline(xv, color=GRID, lw=0.3, zorder=0)
    ax.set_xticks([1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8]); ax.set_xticklabels(['100 bp', '1 kb', '10 kb', '100 kb', '1 Mb', '10 Mb', '100 Mb'], fontsize=5.2)
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    despine(ax)
    axt = ax_at(fig, 4.85, 8.55 - n * rowh, 2.3, n * rowh); axt.axis('off'); axt.set_ylim(n - 0.5, -0.5); axt.set_xlim(0, 1)
    axt.text(0, -0.75, fam, fontsize=5.4, fontweight='bold', color=cF, va='center')
    axt.text(0.43, -0.75, con, fontsize=5.4, fontweight='bold', color=cC, va='center')
    axt.text(0.8, -0.75, 'source', fontsize=5.4, fontweight='bold', va='center')
    for i, k in enumerate(names):
        axt.text(0, i, OF[k][2] if k in OF else '-', fontsize=4.7, va='center', color=cF)
        axt.text(0.43, i, OC[k][2] if k in OC else '-', fontsize=4.7, va='center', color=cC)
        axt.text(0.8, i, (OF.get(k) or OC.get(k))[3], fontsize=4.4, va='center', color=INK2)
    ax.legend(handles=[Patch(color=cF, label=f'{fam}'), Patch(color=cC, label=f'{con} (contrast)'),
                       Line2D([], [], marker='o', ls='', ms=2.5, color=INK, label='largest satellite DNA region of a chromosome')],
              fontsize=5, ncol=3, loc='lower left', bbox_to_anchor=(-0.55, 1.0), handlelength=1)
    plabel(fig, ax, 'a', f'Orders of repetition from monomer to chromosome: {fam} and {con}', dx=1.6, dy=0.28)
    # ---- b zoom ladder for one locus of each family
    ax_ = rd('axes_loci'); runs = rd('level1_runs'); parts = rd('level2_parts', usecols=lambda c: c in ('locus_id', 'kind', 'start0', 'end', 'name', 'feature_class'))
    cu = rd('composite_units'); dpos = {G: rd('diag_positions', G) for G in GEN}
    from matplotlib.patches import ConnectionPatch
    for col_i, (G, fm, loc) in enumerate(((GF, fam, A.p_example), (GC, con, A.orders_contrast_locus))):
        x0 = 0.55 + col_i * 3.4
        W = 3.0
        rows = [ax_at(fig, x0, 4.58 - r * 0.6, W, 0.32) for r in range(4)]
        if ax_ is None or runs is None:
            missing(rows[0], 'architecture tables'); continue
        g = ax_[ax_[C(ax_, 'locus_id')] == loc]
        if g.empty:
            missing(rows[0], loc); continue
        g = g.iloc[0]
        chrom = g[C(ax_, 'chrom')]
        cs = rd('chrom_sizes', G)
        clen = None
        if cs is not None:
            cs.columns = ['chrom', 'bp'] + list(cs.columns[2:])
            hit = cs[cs['chrom'] == chrom]
            clen = int(hit['bp'].iloc[0]) if len(hit) else None
        r_ = runs[runs[C(runs, 'locus_id')] == loc]
        s0, e0 = int(r_[C(runs, 'start0')].min()), int(r_[C(runs, 'end')].max())
        # chromosome
        a = rows[0]
        if clen:
            a.add_patch(Rectangle((0, 0.3), clen / 1e6, 0.4, color='#dcd7cc', lw=0))
            a.add_patch(Rectangle((s0 / 1e6, 0.15), max((e0 - s0) / 1e6, clen / 1e6 * 0.006), 0.7, color=RED, lw=0))
            a.set_xlim(0, clen / 1e6)
        a.set_ylim(0, 1); a.set_yticks([]); despine(a, left=False); a.tick_params(labelsize=5)
        a.set_title(f"chromosome {str(chrom).split('_')[-1]} ({clen / 1e6:.1f} Mb)" if clen else str(chrom), fontsize=5.8, loc='left', pad=2)
        a.set_xlabel('Mb', fontsize=5, labelpad=0)
        # array
        a = rows[1]
        res = draw_strip(a, loc, runs, parts, (e0 - s0) / 1e3, CLASS_COL.get(g[C(ax_, 'new_class')], TEAL), y0=0)
        a.set_xlim(-2, (e0 - s0) / 1e3 + 2); a.set_ylim(-0.55, 0.55); a.set_yticks([]); despine(a, left=False); a.tick_params(labelsize=5)
        a.set_title(f"array {loc}: {g[C(ax_, 'new_class')]}, {(e0 - s0) / 1e3:.0f} kb", fontsize=5.8, loc='left', pad=2)
        a.set_xlabel('kb', fontsize=5, labelpad=0)
        con1 = ConnectionPatch(xyA=(s0 / 1e6, 0.15), coordsA=rows[0].transData, xyB=(-2, 0.55), coordsB=a.transData, color=INK2, lw=0.35, ls=(0, (2, 2)), alpha=0.7)
        con2 = ConnectionPatch(xyA=(e0 / 1e6, 0.15), coordsA=rows[0].transData, xyB=((e0 - s0) / 1e3 + 2, 0.55), coordsB=a.transData, color=INK2, lw=0.35, ls=(0, (2, 2)), alpha=0.7)
        if clen:
            fig.add_artist(con1); fig.add_artist(con2)
        # unit (composite) or run
        a = rows[2]
        u = cu[cu[C(cu, 'locus_id')] == loc] if cu is not None else None
        if u is not None and len(u) >= 4 and str(g[C(ax_, 'new_class')]).startswith('composite'):
            uu = u.iloc[min(len(u) - 1, len(u) // 2)]
            us, ue = int(uu[C(cu, 'unit_start0')]), int(uu[C(cu, 'unit_end')])
            ttl = f"one composite unit ({(ue - us) / 1e3:.1f} kb): satellite block + spacer"
        else:
            rr = r_[r_[C(runs, 'kind')] == 'RUN'].sort_values(C(runs, 'bp'))
            q = rr.iloc[len(rr) // 2]
            us, ue = int(q[C(runs, 'start0')]), int(q[C(runs, 'end')])
            ttl = f"one run ({(ue - us) / 1e3:.1f} kb): no spacer, no composite unit"
        rin = r_[(r_[C(runs, 'end')] > us) & (r_[C(runs, 'start0')] < ue)]
        for _, q in rin.iterrows():
            a.add_patch(Rectangle(((max(us, q[C(runs, 'start0')]) - us) / 1e3, 0.25), (min(ue, q[C(runs, 'end')]) - max(us, q[C(runs, 'start0')])) / 1e3, 0.5,
                                  color=CLASS_COL.get(g[C(ax_, 'new_class')], TEAL), lw=0))
        kcol = {'RTE': AMBER, 'TE': '#7a7a7a', 'INS': '#222222', 'UNANN': '#cfcac0', 'UTYPE': '#bab0ac', 'NCRNA': '#1b9e77', 'GAP': '#000000', 'DEV': '#d9d6cf', 'SEG': '#9aa5b4'}
        if parts is not None:
            pin = parts[(parts[C(parts, 'locus_id')] == loc) & (parts[C(parts, 'end')] > us) & (parts[C(parts, 'start0')] < ue)]
            for _, q in pin.iterrows():
                kk = str(q[C(parts, 'kind')])
                a.add_patch(Rectangle(((max(us, q[C(parts, 'start0')]) - us) / 1e3, 0.3 if kk != 'RTE' else 0.22), (min(ue, q[C(parts, 'end')]) - max(us, q[C(parts, 'start0')])) / 1e3,
                                      0.4 if kk != 'RTE' else 0.56, color=kcol.get(kk, '#bbbbbb'), lw=0))
        a.add_patch(Rectangle((0, 0.45), (ue - us) / 1e3, 0.1, color='#e9e6de', lw=0, zorder=0))
        a.set_xlim(0, (ue - us) / 1e3); a.set_ylim(0, 1); a.set_yticks([]); despine(a, left=False); a.tick_params(labelsize=5)
        a.set_title(ttl, fontsize=5.8, loc='left', pad=2); a.set_xlabel('kb', fontsize=5, labelpad=0)
        for xa, xb in ((us, 0), (ue, (ue - us) / 1e3)):
            fig.add_artist(ConnectionPatch(xyA=((xa - s0) / 1e3, -0.55), coordsA=rows[1].transData, xyB=(xb, 1.0), coordsB=a.transData, color=INK2, lw=0.35, ls=(0, (2, 2)), alpha=0.7))
        # monomer with its linked positions
        a = rows[3]
        rep = None
        rp = resolve('representatives', G)
        if rp:
            name = None
            for line in open(rp):
                line = line.strip()
                if line.startswith('>'):
                    name = line[1:].split()[0]
                elif name == fm:
                    rep = (rep or '') + line.upper()
        L = len(rep) if rep else 225
        a.add_patch(Rectangle((0, 0.3), L, 0.4, color=CLASS_COL.get(g[C(ax_, 'new_class')], TEAL), lw=0))
        dp = dpos.get(G)
        npos = 0
        if dp is not None:
            ps = dp[dp[C(dp, 'family')] == fm][C(dp, 'rep_position_1based')].astype(int).values
            npos = len(ps)
            for p in ps:
                a.plot([p, p], [0.15, 0.85], color=INK, lw=0.7)
        a.set_xlim(0, L); a.set_ylim(0, 1); a.set_yticks([]); despine(a, left=False); a.tick_params(labelsize=5)
        a.set_title(f'one monomer: {fm} representative, {L} bp; ticks = {npos} linked positions (subfamily level)', fontsize=5.8, loc='left', pad=2)
        a.set_xlabel('bp', fontsize=5, labelpad=0)
        if col_i == 0:
            plabel(fig, rows[0], 'b', 'The same orders on one locus of each family (zoom from chromosome to monomer)', dx=0.35, dy=0.45)
    fig.legend(handles=[Patch(color=RED, label='satellite (class colour)'), Patch(color='#7a7a7a', label='TE part of the spacer'), Patch(color=AMBER, label='RTE LINE'),
                        Patch(color='#cfcac0', label='unannotated / other spacer part'), Line2D([], [], color=INK, lw=0.8, label='linked position (monomer)')],
               loc='center', bbox_to_anchor=(0.5, 5.21 / 9.0), ncol=5, fontsize=5, handlelength=1.0, columnspacing=0.8)
    # ---- c second-order period test
    ttl_c = 'Units of units: second-order period test'
    ax = ax_at(fig, 0.75, 1.0, 3.0, 1.05)
    l4 = rd('level4_type_order')
    if l4 is None or ax_ is None:
        missing(ax, 'level4_type_order.tsv')
    else:
        lid = set(ax_[(ax_[C(ax_, 'dominant_family')] == fam) & ax_[C(ax_, 'new_class')].astype(str).str.startswith('composite')][C(ax_, 'locus_id')])
        d = l4[l4[C(l4, 'locus_id')].isin(lid)]
        lags = [L for L in range(1, 7) if C(l4, f'match_lag{L}')]
        nq = 0
        for _, r in d.iterrows():
            v = [pd.to_numeric(r[C(l4, f'match_lag{L}')], errors='coerce') for L in lags]
            one = int(pd.to_numeric(r[C(l4, 'n_types')], errors='coerce') or 0) <= 1
            ax.plot(lags, v, '-', lw=0.6, color='#9aa3ad' if one else cF, alpha=0.9, marker='o', ms=1.5)
            if not np.isnan(pd.to_numeric(r[C(l4, 'second_order_period_units')], errors='coerce')):
                nq += 1
        ax.add_patch(Rectangle((1.6, 0.8), 4.8, 0.25, color='#f3e1d9', lw=0, zorder=0))
        ax.add_patch(Rectangle((0.6, -0.05), 0.8, 0.55, color='#f3e1d9', lw=0, zorder=0))
        ax.text(4.0, 0.92, 'needed: match >= 0.8 at a lag >= 2 ...', fontsize=4.8, ha='center', va='center')
        ax.text(1.0, 0.22, '... and\n< 0.5 at\nlag 1', fontsize=4.6, ha='center', va='center')
        ax.set_xlim(0.6, 6.4); ax.set_ylim(-0.05, 1.05)
        ax.set_xlabel('lag (composite units)'); ax.set_ylabel('share of unit pairs of\nthe same unit type')
        ttl_c = f'Units of units: second-order period test ({nq} of {len(d)} loci)'
        ax.legend(handles=[Line2D([], [], color=cF, lw=0.8, label='locus with >= 2 unit types'), Line2D([], [], color='#9aa3ad', lw=0.8, label='one unit type only')],
                  fontsize=4.8, loc='lower left', bbox_to_anchor=(0.0, 1.0), ncol=2)
        despine(ax)
    plabel(fig, ax, 'c', ttl_c if l4 is not None else 'Units of units: second-order period test', dx=0.6, dy=0.25)
    # ---- d local blocks of like units
    ax = ax_at(fig, 4.75, 1.0, 2.25, 1.05)
    us_ = rd('unit_blocks_summary')
    if us_ is None or ax_ is None:
        missing(ax, 'unit_blocks_summary.tsv')
    else:
        lid = set(ax_[(ax_[C(ax_, 'dominant_family')] == fam) & ax_[C(ax_, 'new_class')].astype(str).str.startswith('composite')][C(ax_, 'locus_id')])
        d = us_[us_[C(us_, 'locus_id')].isin(lid)]
        lo = d[C(us_, 'local_order')].value_counts()
        cols = {'one kind of unit': '#9aa3ad', 'no local grouping detected': '#cfcac0', 'units of a kind are grouped locally': cF}
        for i, (k, v) in enumerate(lo.items()):
            ax.barh(i, v, color=cols.get(k, '#888888'), height=0.6, lw=0)
            ax.text(v + 0.3, i, str(v), va='center', fontsize=5)
        ax.set_yticks(range(len(lo))); ax.set_yticklabels(list(lo.index), fontsize=5); ax.invert_yaxis()
        ax.set_xlabel(f'{fam} composite loci')
        despine(ax)
    plabel(fig, ax, 'd', 'Local blocks of like units', dx=1.4, dy=0.25)
    footer(fig, fid)
    save(fig, fid)


# ================================================================== overview sheet
def overview(ids):
    from PIL import Image
    ims = []
    for i in ids:
        p = os.path.join(A.out, i + '.png')
        if os.path.exists(p):
            im = Image.open(p).convert('RGB')
            im.thumbnail((1100, 1500))
            ims.append((i, im))
    if not ims:
        return
    ncol = 3
    nrow = math.ceil(len(ims) / ncol)
    W, H = 1100, 1450
    sheet = Image.new('RGB', (ncol * W + 40, nrow * (H + 60) + 20), 'white')
    from PIL import ImageDraw
    dr = ImageDraw.Draw(sheet)
    for k, (i, im) in enumerate(ims):
        r, c = divmod(k, ncol)
        x, y = 20 + c * W, 20 + r * (H + 60)
        dr.text((x + 10, y), f'ED Fig. {i.replace("ED_", "")}', fill='black')
        sheet.paste(im, (x, y + 30))
    sheet.save(os.path.join(A.out, 'ED_levels_overview.png'))
    print('wrote ED_levels_overview.png', flush=True)


FIGS = {'LEV1': ('ED_LEV1', fig_monomer), 'LEV2': ('ED_LEV2', fig_basechange), 'LEV3': ('ED_LEV3', fig_hierarchy), 'LEV3B': ('ED_LEV3B', fig_nested),
        'LEV4': ('ED_LEV4', fig_hor), 'LEV5': ('ED_LEV5', fig_unit), 'LEV6': ('ED_LEV6', fig_arch), 'LEV7': ('ED_LEV7', fig_orders)}


def main():
    global A
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--root', default=DEF_ROOT)
    ap.add_argument('--out', default=DEF_OUT)
    ap.add_argument('--only', default='')
    ap.add_argument('--dpi', type=int, default=450)
    ap.add_argument('--set', action='append', default=[], help='key=path (glob allowed; {G} = genome)')
    ap.add_argument('--label', default='')
    ap.add_argument('--p_example', default='Mac_SAT00318')
    ap.add_argument('--unit_example', default='Mac_SAT00318')
    ap.add_argument('--arch_examples', default='', help='class=locus;class=locus overrides the automatic choice')
    ap.add_argument('--hor_family', default='MacSat168')
    ap.add_argument('--plain_family', default='GarSat273')
    ap.add_argument('--worked_family', default='MacSat03')
    ap.add_argument('--length_form_family', default='MacSat10005')
    ap.add_argument('--gapcut_examples', default='MacSat06,MacSat03')
    ap.add_argument('--lineage_families', default='MacSat03,GarSat03,GarSat04')
    ap.add_argument('--ladder_array', default='')
    ap.add_argument('--nested_contrast', default='GarSat03,GarSat04')
    ap.add_argument('--orders_contrast', default='GarSat04')
    ap.add_argument('--orders_contrast_locus', default='Gar_SAT00462')
    A = ap.parse_args()
    A.sets = dict(s.split('=', 1) for s in A.set)
    if not A.label:
        m = re.search(r'satchain_(v[\d.]+)', os.path.basename(A.root))
        A.label = f'SatChain {m.group(1) if m else os.path.basename(A.root)} (provisional)'
    style()
    todo = [k.strip().upper() for k in A.only.split(',') if k.strip()] or list(FIGS)
    for k in todo:
        fid, fn = FIGS[k]
        CUR[0] = fid
        fn(fid)
    with open(os.path.join(A.out, 'inputs_used.tsv'), 'w') as fh:
        fh.write('figure\tkey\tpath\n')
        for f, L in USED.items():
            for k, p in L:
                fh.write(f'{f}\t{k}\t{p}\n')
    overview([FIGS[k][0] for k in FIGS])


if __name__ == '__main__':
    main()
