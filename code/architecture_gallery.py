#!/usr/bin/env python3
"""architecture_gallery.py (2026-11-17): PDF gallery of the array architecture classes, one page per locus, drawn to scale.

Reads the tables of array_architecture.py (loci.tsv, features.tsv, composite_units.tsv, candidate_centromere_arrays.tsv); draws only.
Per genome: page 1 = all candidate centromere arrays stacked on one kb scale with their class letter and the class counts
(also written as PNG, 450 dpi); then one page per classified locus (candidate centromere arrays first, in chromosome order).
Locus page: (1) the whole locus to scale; (2) a zoom on a few composite units with names inside the boxes; (3) distribution of the
unit and interruption lengths; (4) the measured quantities, the rule that fired, the margin and the names (family, subfamily,
letter, TE family) as selectable text. STRAND is drawn by position: a box in the upper half of its lane is on the + strand, in the
lower half on the - strand, full height = undetermined; in the zoom an arrow is added. Text stays text (pdf.fonttype 42).

usage: python -E -P architecture_gallery.py <architecture out dir> [--genomes Gar Mac] [--min-bp 10000] [--only-cen]
"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, argparse, collections, datetime, math, textwrap
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
from matplotlib.lines import Line2D
from matplotlib.backends.backend_pdf import PdfPages
csv.field_size_limit(1 << 30)
plt.rcParams['pdf.fonttype'] = 42; plt.rcParams['ps.fonttype'] = 42; plt.rcParams['font.family'] = 'DejaVu Sans'; plt.rcParams['hatch.linewidth'] = 0.4
INK = '#1c2733'; MUTED = '#6b7682'; BAND = '#ebe8df'; GENE = '#e6a100'; GENE_PALE = '#f4e2a8'; GAPF = '#d9d9d9'; GAPH = '#555555'; RTE = '#d1495b'; INS = '#7b2d8b'; NC = '#2e8b57'; OTHERFAM = '#9aa5b1'; OTHERTE = '#c9c2b0'
FAMPAL = ['#1b8a8f', '#2f5d9b', '#e07b39', '#7a9e3b', '#b0567a', '#5b4a9e', '#3aa0c9', '#a0522d', '#8f8f2a', '#d06a9a', '#4c7a5b', '#c44536']
TEPAL = ['#8d99ae', '#c9a66b', '#a3b18a', '#b8a1c9', '#e0b1a0', '#9ac1c9']
NAMES = {'P': 'composite periodic', 'C': 'colinear homogeneous', 'V': 'colinear multi-variant', 'I': 'interrupted (four kinds)', 'S': 'scattered', 'R': 'single run', 'G': 'gene array', '-': 'no satellite array'}
SP = {G: sc5.label(G) for G in sc5.all_genomes()}
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def lg(c):
    try: return int(c.split('LG')[-1])
    except ValueError: return 999
def lum(h): r, g, b = (int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)); return 0.299 * r + 0.587 * g + 0.114 * b
def yb(strand, y0, h):                                                  # lane placement by strand
    return (y0 + h / 2, h / 2) if strand == '+' else ((y0, h / 2) if strand == '-' else (y0, h))


def draw_track(ax, feats, lo, x0, x1, famcol, tecol, labels=False):
    """feats of one locus; window [x0, x1) in bp from the locus start; two lanes: runs (0..1), interruption content (-1.4..-0.4)"""
    kb = 1e3; ax.set_xlim(x0 / kb, x1 / kb); ax.set_ylim(-1.55, 1.25); ax.set_yticks([])
    for s_ in ('top', 'right', 'left'): ax.spines[s_].set_visible(False)
    ax.axhline(0.5, color='white', lw=0.4, zorder=3); ax.axhline(-0.9, color='white', lw=0.4, zorder=3)
    for f in feats:
        a, b = int(f['start0']) - lo, int(f['end']) - lo
        if b <= x0 or a >= x1: continue
        a_, b_ = max(a, x0) / kb, min(b, x1) / kb; w = b_ - a_; k = f['kind']; lab = None; col = None
        if k == 'INT': ax.add_patch(Rectangle((a_, 0.3), w, 0.4, facecolor=BAND, edgecolor='none', zorder=1)); continue
        if k == 'RUN_SAT': col = famcol.get(f['sublabel'], OTHERFAM); y, h = yb(f['strand'], 0.0, 1.0); ax.add_patch(Rectangle((a_, y), w, h, facecolor=col, edgecolor='none', zorder=2)); lab = f['label']
        elif k == 'RUN_GENE': y, h = yb(f['strand'], 0.0, 1.0); col = GENE_PALE; ax.add_patch(Rectangle((a_, y), w, h, facecolor=GENE_PALE, edgecolor=GENE, hatch='////', lw=0, zorder=2)); lab = f['label']
        elif k == 'GAP': ax.add_patch(Rectangle((a_ - 0.002 * (x1 - x0) / kb, -1.4), w + 0.004 * (x1 - x0) / kb, 2.4, facecolor=GAPF, edgecolor=GAPH, hatch='xxxx', lw=0, zorder=4)); continue
        else:
            y, h = yb(f['strand'], -1.4, 1.0)
            if k == 'TE': col = tecol.get(f['sublabel'], OTHERTE); lab = f['sublabel']
            elif k == 'RTE': col = RTE; lab = 'RTE'
            elif k == 'INS': col = INS; lab = 'insert'
            elif k == 'NCRNA': col = NC; lab = f['label']
            elif k == 'SATN': col = famcol.get(f['sublabel'], OTHERFAM); lab = f['label']
            z = 3 if k in ('RTE', 'INS', 'NCRNA') else 2
            if k in ('RTE', 'INS'): y, h = (y + (0.12 if f['strand'] == '+' else 0.0), h - 0.12) if f['strand'] in '+-' else (y, h)
            ax.add_patch(Rectangle((a_, y), max(w, 0.0008 * (x1 - x0) / kb), h, facecolor=col, edgecolor='none', zorder=z))
        if labels and lab and col:
            frac = w / ((x1 - x0) / kb)
            if frac > 0.035:
                yc = y + h / 2; tc = 'white' if lum(col) < 0.55 else INK; arrow = {'+': ' >', '-': '< '}.get(f['strand'], '')
                txt = (arrow + lab) if f['strand'] == '-' else (lab + arrow); mx = int(frac * 150)
                ax.text(a_ + w / 2, yc, txt if len(txt) <= mx else txt[:max(3, mx)], fontsize=5.2, ha='center', va='center', color=tc, zorder=6, clip_on=True)
    ax.text(-0.004, 0.75, '+', transform=ax.get_yaxis_transform(), fontsize=7, ha='right', va='center', color=MUTED); ax.text(-0.004, 0.25, '−', transform=ax.get_yaxis_transform(), fontsize=7, ha='right', va='center', color=MUTED)
    ax.text(-0.004, -0.65, '+', transform=ax.get_yaxis_transform(), fontsize=7, ha='right', va='center', color=MUTED); ax.text(-0.004, -1.15, '−', transform=ax.get_yaxis_transform(), fontsize=7, ha='right', va='center', color=MUTED)
    ax.text(-0.018, 0.5, 'runs', transform=ax.get_yaxis_transform(), fontsize=6.5, ha='right', va='center', color=INK, rotation=90)
    ax.text(-0.018, -0.9, 'inside\ninterruptions', transform=ax.get_yaxis_transform(), fontsize=5.5, ha='right', va='center', color=INK, rotation=90)
    ax.tick_params(axis='x', labelsize=7, length=2.5)


def page_locus(pdf, m, feats, units, gfam, prov, n, N):
    G = m['genome']; lo = int(m['start0']); span = int(m['span_bp'])
    fb = collections.Counter(); tb = collections.Counter()
    for f in feats:
        if f['kind'] in ('RUN_SAT', 'SATN'): fb[f['sublabel']] += int(f['bp'])
        if f['kind'] == 'TE': tb[f['sublabel']] += int(f['bp'])
    famcol = {}; extra = [c for c in FAMPAL if c not in gfam.values()] or FAMPAL
    for i, (fam, _) in enumerate(fb.most_common()):
        if fam in gfam: famcol[fam] = gfam[fam]
        elif len([x for x in famcol if x not in gfam]) < len(extra): famcol[fam] = extra[len([x for x in famcol if x not in gfam])]
    tecol = {t: TEPAL[i] for i, (t, _) in enumerate(tb.most_common(len(TEPAL)))}
    fig = plt.figure(figsize=(11.69, 8.27)); fig.patch.set_facecolor('white'); cl = m['arch_class']
    fig.text(0.035, 0.955, cl, fontsize=30, fontweight='bold', ha='left', va='center', color=INK)
    fig.text(0.085, 0.968, f"{NAMES[cl]}", fontsize=13, fontweight='bold', ha='left', va='center', color=INK)
    fig.text(0.085, 0.942, f"{SP[G]}  {m['chrom']}:{lo + 1:,}-{int(m['end']):,}   locus {m['locus_id']}   span {span / 1e3:,.1f} kb" +
             ('   largest satellite DNA region of this chromosome (in the synteny-inferred interval)' if m['candidate_centromere_array'] == '1' else ('   inside the synteny-inferred interval' if m['in_candidate_centromere_interval'] == '1' else '')),
             fontsize=8.5, ha='left', va='center', color=INK)
    fig.text(0.965, 0.968, ('BORDERLINE  ' if m['borderline'] == '1' else '') + f"margin {m['margin']} to {m['nearest_boundary']}", fontsize=8.5, ha='right', va='center', color='#b03a2e' if m['borderline'] == '1' else INK, fontweight='bold' if m['borderline'] == '1' else 'normal')
    fig.text(0.965, 0.942, f"page {n} of {N}", fontsize=7, ha='right', va='center', color=MUTED)
    ax = fig.add_axes([0.06, 0.745, 0.905, 0.15]); draw_track(ax, feats, lo, 0, span, famcol, tecol, labels=span < 120000); ax.set_title('whole locus, to scale (kb from the first run)', fontsize=8, loc='left', color=INK, pad=3)
    gu = [u for u in units if u['has_gap'] == '0']
    if span >= 120000:
        if gu:
            med = float(np.median([int(u['unit_bp']) for u in gu])); win = int(min(span, max(30000, min(4.2 * med, 120000)))); u0 = gu[len(gu) // 2]; z0 = max(0, min(span - win, int(u0['unit_start0']) - lo - int(0.04 * win)))
        else: win = min(span, 60000); z0 = max(0, min(span - win, int(feats[0]['end']) - lo - win // 2)) if feats else 0
        ax.add_patch(Rectangle((z0 / 1e3, -1.5), win / 1e3, 2.7, facecolor='none', edgecolor=INK, lw=0.7, ls=(0, (2, 2)), zorder=7))
        ax2 = fig.add_axes([0.06, 0.545, 0.905, 0.15]); draw_track(ax2, feats, lo, z0, z0 + win, famcol, tecol, labels=True)
        ax2.set_title(f'zoom on the dashed window ({win / 1e3:.0f} kb): names inside the boxes; > / < = strand', fontsize=8, loc='left', color=INK, pad=3)
    else: fig.text(0.06, 0.62, 'locus shorter than 120 kb: names are printed in the track above; no zoom', fontsize=7.5, color=MUTED)
    # distributions
    axh = fig.add_axes([0.06, 0.30, 0.25, 0.17])
    if len(gu) >= 2:
        ub = np.array([int(u['unit_bp']) for u in gu]) / 1e3; ib = np.array([int(u['interruption_bp']) for u in gu]) / 1e3; hi = max(ub.max(), ib.max()) * 1.05; bins = np.linspace(0, hi, 31)
        axh.hist(ub, bins=bins, color='#34495e', alpha=0.85, label=f'unit length (run start to next run start), n = {len(ub)}'); axh.hist(ib, bins=bins, color='#e59866', alpha=0.8, label='interruption length')
        axh.axvline(float(np.median(ub)), color='#34495e', lw=0.8, ls='--'); axh.axvline(float(np.median(ib)), color='#ba6a2b', lw=0.8, ls='--')
        axh.legend(fontsize=5.8, frameon=False, loc='upper right'); axh.set_xlabel('kb (dashed = median)', fontsize=7); axh.set_ylabel('units', fontsize=7)
    else: axh.text(0.5, 0.5, 'fewer than two composite units', fontsize=7, ha='center', va='center', color=MUTED, transform=axh.transAxes); axh.set_xticks([]); axh.set_yticks([])
    axh.tick_params(labelsize=6.5)
    for s_ in ('top', 'right'): axh.spines[s_].set_visible(False)
    axh.set_title('composite units', fontsize=8, loc='left', color=INK, pad=3)
    # measured quantities
    L = [('rule that fired', m['rule_path']), ('runs / runs with gap-joined', f"{m['n_runs']} / {m['n_runs_eff']}"), ('run bp / span = relative span', f"{int(m['run_bp']):,} / {span:,} = {m['rel_span']}"),
         ('gene-array share of run bp', m['gene_share']), ('families (bp)', m['families'].replace(';', '; ')), ('subfamilies (share of copy bp)', m['subfamilies'].replace(';', '; ') or 'none (no supported class)'),
         ('second variant share', f"{m['variant2_share']}  {m['variant2']}"), ('unit of the monomer (bp) / identity', f"{m['unit_bp_mode']} / {m['mean_identity']} %"),
         ('run strands: major / minority share / switches', f"{m['strand_major']} / {m['strand_minor_run_share']} / {m['n_strand_switches']}"),
         ('composite units (no gap)', m['n_units']), ('unit length median / share within 25 %', f"{int(m['unit_bp_median']):,} bp / {m['unit_regularity']}"),
         ('interruption median / share within 25 %', f"{int(m['interruption_bp_median']):,} bp / {m['interruption_regularity']}"),
         ('same oriented sequence in interruptions', f"{m['same_sequence_share']} (13-mer containment median {m['seq_containment_median']})"),
         ('top TE family, relative strand, share', f"{m['top_TE']} {m['top_TE_rel_strand']}  {m['same_te_share']}"),
         ('units with RTE / same orientation', f"{m['n_units_with_RTE']} / {m['RTE_same_orientation_share']} {m['RTE_rel_strand']}"), ('unit types I / II / none', f"{m['units_type_I']} / {m['units_type_II']} / {m['units_type_none']}"),
         ('recurrent spacer (regular length + same sequence)', 'yes' if m['recurrent_spacer'] == '1' else 'no'), ('interruptions per 100 kb / assembly gaps', f"{m['int_per_100kb']} / {m['n_assembly_gaps']}"),
         ('21-mer top-unit coverage', m['top_unit_cov']), ('class under the sweep', f"{m['sweep_stability']} of settings keep {cl}  ({m['sweep_classes']})"),
         ('v4.6 rules on these runs / v4.6 call', f"{m['class_v46rule']} / {m['v46_call'] or 'not in the v4.6 table'}")]
    y = 0.485
    fig.text(0.35, y + 0.012, 'measured quantities', fontsize=8, color=INK, fontweight='bold')
    for kx, v in L:
        y -= 0.0125; fig.text(0.35, y, kx, fontsize=6.3, ha='left', va='center', color=MUTED); v = str(v); fig.text(0.565, y, v if len(v) < 118 else v[:115] + '...', fontsize=6.3, ha='left', va='center', color=INK)
    # names as text
    lets = collections.Counter(); subs = collections.Counter()
    for f in feats:
        if f['kind'] == 'RUN_SAT':
            subs[f['label']] += int(f['bp'])
            for kv in f['detail'].split(';'):
                if kv.startswith('letter=') and kv[7:]: lets[kv[7:]] += int(f['bp'])
    fig.text(0.06, 0.205, 'names (selectable text)', fontsize=8, color=INK, fontweight='bold')
    nm = 'families: ' + ', '.join(fb_ for fb_, _ in fb.most_common(10)) + '\nsubfamilies of the runs: ' + ', '.join(s for s, _ in subs.most_common(10)) + '\nletters (main letter of each run): ' + (', '.join(s for s, _ in lets.most_common(14)) or 'none')
    nm += '\nTE families inside the interruptions: ' + (', '.join(t for t, _ in tb.most_common(8)) or 'none')
    fig.text(0.06, 0.195, '\n'.join(textwrap.fill(x, 190) for x in nm.split('\n')), fontsize=6.5, ha='left', va='top', color=INK, linespacing=1.35)
    # key: every colour
    h = [Patch(facecolor=c, label=f) for f, c in famcol.items()]
    if any(f not in famcol for f in fb): h.append(Patch(facecolor=OTHERFAM, label='other satellite family'))
    if any(f['kind'] == 'RUN_GENE' for f in feats): h.append(Patch(facecolor=GENE_PALE, edgecolor=GENE, hatch='////', label='gene-array run'))
    h.append(Patch(facecolor=BAND, label='interruption (between two runs)'))
    h += [Patch(facecolor=c, label='TE ' + t) for t, c in tecol.items()]
    if any(t not in tecol for t in tb): h.append(Patch(facecolor=OTHERTE, label='other TE family'))
    kinds = {f['kind'] for f in feats}
    if 'RTE' in kinds: h.append(Patch(facecolor=RTE, label='RTE LINE (BLAST hit)'))
    if 'INS' in kinds: h.append(Patch(facecolor=INS, label='~6-kb insert (BLAST hit)'))
    if 'NCRNA' in kinds: h.append(Patch(facecolor=NC, label='ncRNA gene'))
    if 'GAP' in kinds: h.append(Patch(facecolor=GAPF, edgecolor=GAPH, hatch='xxxx', label='assembly gap'))
    fig.legend(handles=h, loc='lower left', bbox_to_anchor=(0.055, 0.045), fontsize=6.3, frameon=False, ncol=6, handlelength=1.4, columnspacing=1.2, title='upper half of a lane = + strand, lower half = − strand, full height = strand undetermined', title_fontsize=6.5, alignment='left')
    fig.text(0.035, 0.006, prov, fontsize=4.8, ha='left', va='bottom', color='#555')
    pdf.savefig(fig); plt.close(fig)


def page_summary(pdf, G, CEN, LOC, FE, gfam, prov, png):
    rows = [r for r in CEN if r['genome'] == G]; rows.sort(key=lambda r: lg(r['chrom'])); n = len(rows)
    spans = [int(LOC[(G, r['locus_id'])]['span_bp']) for r in rows if r['locus_id']]; XM = min(max(spans), 2.4 * float(np.median(spans))) / 1e3
    fig = plt.figure(figsize=(11.69, 8.27)); fig.patch.set_facecolor('white')
    ax = fig.add_axes([0.07, 0.17, 0.53, 0.74]); ax.set_xlim(0, XM * 1.02); ax.set_ylim(n - 0.4, -0.6); ax.set_yticks([])
    for s_ in ('top', 'right', 'left'): ax.spines[s_].set_visible(False)
    used = collections.Counter(); kinds = set()
    for i, r in enumerate(rows):
        ax.text(-0.012 * XM, i, r['chrom'].split('_')[-1], fontsize=7, ha='right', va='center', color=INK)
        if not r['locus_id']: ax.text(0.01 * XM, i, '–  no run inside the synteny-inferred interval', fontsize=7, va='center', color=MUTED); continue
        m = LOC[(G, r['locus_id'])]; lo = int(m['start0']); L = int(m['span_bp']) / 1e3; ax.add_patch(Rectangle((0, i - 0.12), min(L, XM), 0.24, facecolor=BAND, edgecolor='none', zorder=1))
        for f in FE[(G, r['locus_id'])]:
            a, b = (int(f['start0']) - lo) / 1e3, (int(f['end']) - lo) / 1e3
            if a >= XM: continue
            b = min(b, XM); k = f['kind']; kinds.add(k)
            if k == 'RUN_SAT':
                y, h = yb(f['strand'], i - 0.36, 0.72); col = gfam.get(f['sublabel'], OTHERFAM); used[f['sublabel'] if f['sublabel'] in gfam else 'other'] += int(f['bp']); ax.add_patch(Rectangle((a, y), b - a, h, facecolor=col, edgecolor='none', zorder=2))
            elif k == 'RUN_GENE': y, h = yb(f['strand'], i - 0.36, 0.72); ax.add_patch(Rectangle((a, y), b - a, h, facecolor=GENE_PALE, edgecolor=GENE, hatch='////', lw=0, zorder=2))
            elif k == 'RTE': ax.add_patch(Rectangle((a, i - 0.5), max(b - a, XM / 900), 0.11, facecolor=RTE, edgecolor='none', zorder=3))
            elif k == 'INS': ax.add_patch(Rectangle((a, i + 0.39), max(b - a, XM / 900), 0.11, facecolor=INS, edgecolor='none', zorder=3))
            elif k == 'GAP': ax.add_patch(Rectangle((a - XM / 400, i - 0.45), b - a + XM / 200, 0.9, facecolor=GAPF, edgecolor=GAPH, hatch='xxxx', lw=0, zorder=4))
        x = min(L, XM) + 0.012 * XM
        if L > XM: ax.text(XM * 0.995, i - 0.42, f'cut, {L / 1e3:.2f} Mb', fontsize=5.5, ha='right', va='bottom', color=INK)
        ax.text(x, i, m['arch_class'] + ('*' if m['borderline'] == '1' else ''), fontsize=8, fontweight='bold', ha='left', va='center', color=INK)
        ax.text(x + 0.045 * XM, i, f"{m['dominant_family']}  {m['locus_id']}  v4.6: {r['v46_call'] or '-'}", fontsize=5.6, ha='left', va='center', color=MUTED if r['agrees'] == '1' else '#b03a2e', clip_on=False)
    ax.set_xlabel('kb from the first run of the locus', fontsize=8); ax.tick_params(axis='x', labelsize=7)
    fig.text(0.035, 0.965, f'{SP[G]}: largest satellite DNA region of each chromosome, with its architecture class', fontsize=12.5, fontweight='bold', ha='left', va='center', color=INK)
    fig.text(0.035, 0.935, 'one locus per chromosome = the locus with the most run bp inside the synteny-inferred interval (no centromere protein data: not called a centromere)' + chr(10) + '* = borderline (margin < 0.05); red label = class differs from the v4.6 call', fontsize=7.3, ha='left', va='center', color=INK)
    cnt = collections.Counter(r['arch_class'] for r in rows); v46 = collections.Counter(r['v46_call'] for r in rows); old = collections.Counter(r['class_v46rule_on_these_runs'] for r in rows)
    y = 0.90; fig.text(0.765, y, 'class counts', fontsize=9, fontweight='bold', color=INK)
    y -= 0.028; fig.text(0.765, y, 'class', fontsize=7, color=MUTED); fig.text(0.915, y, 'here', fontsize=7, color=MUTED, ha='right')
    fig.text(0.955, y, 'v4.6 rules,\nthese runs', fontsize=5.3, color=MUTED, ha='right', va='center'); fig.text(0.99, y, 'v4.6\ncalls', fontsize=5.3, color=MUTED, ha='right', va='center')
    for c in 'PCVISRG-':
        y -= 0.02; fig.text(0.765, y, f"{c if c != '-' else chr(8211)}  {NAMES[c]}", fontsize=6.6, color=INK); fig.text(0.915, y, str(cnt.get(c, 0)), fontsize=7.5, color=INK, ha='right', fontweight='bold')
        fig.text(0.955, y, str(old.get(c, 0)), fontsize=7, color=INK, ha='right'); fig.text(0.99, y, str(v46.get(c, 0)), fontsize=7, color=INK, ha='right')
    y -= 0.02; fig.text(0.765, y, 'chromosomes', fontsize=7, color=MUTED); fig.text(0.915, y, str(n), fontsize=7.5, color=INK, ha='right')
    h = [Patch(facecolor=gfam[f], label=f) for f in gfam if used.get(f)]
    if used.get('other'): h.append(Patch(facecolor=OTHERFAM, label='other satellite family'))
    if 'RUN_GENE' in kinds: h.append(Patch(facecolor=GENE_PALE, edgecolor=GENE, hatch='////', label='gene-array run'))
    h.append(Patch(facecolor=BAND, label='interruption'))
    if 'RTE' in kinds: h.append(Patch(facecolor=RTE, label='RTE LINE hit (tick above)'))
    if 'INS' in kinds: h.append(Patch(facecolor=INS, label='~6-kb insert hit (tick below)'))
    if 'GAP' in kinds: h.append(Patch(facecolor=GAPF, edgecolor=GAPH, hatch='xxxx', label='assembly gap'))
    fig.legend(handles=h, loc='upper left', bbox_to_anchor=(0.76, 0.66), fontsize=6.8, frameon=False, ncol=1, title='runs: upper half = + strand,\nlower half = − strand', title_fontsize=6.8, alignment='left')
    fig.text(0.035, 0.105, 'Rules (first that fires): G gene-array runs >= 50 % of run bp; R one run (assembly gaps do not split); C / V relative span >= 0.80, V when a second subfamily holds >= 10 % of copy bp;\n'
             'P >= 4 composite units, >= 70 % of unit lengths within 25 % of the median, >= 50 % of interruptions with the same oriented sequence; S relative span < 0.30; I the rest. Thresholds and sweep: thresholds.tsv, sweep.tsv.',
             fontsize=6.6, ha='left', va='top', color=INK, linespacing=1.4)
    fig.text(0.035, 0.006, prov, fontsize=4.8, ha='left', va='bottom', color='#555')
    pdf.savefig(fig); fig.savefig(png, dpi=450); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('dir'); ap.add_argument('--genomes', nargs='+', default=sc5.genomes())
    ap.add_argument('--min-bp', type=int, default=10000); ap.add_argument('--only-cen', action='store_true'); ap.add_argument('--limit', type=int, default=0); ap.add_argument('--summary-only', action='store_true', help='write only the one-page summary per genome, as architecture_summary_<G>_v2.png / .pdf')
    a = ap.parse_args(); D = a.dir
    LOCL = rd(os.path.join(D, 'loci.tsv')); LOC = {(m['genome'], m['locus_id']): m for m in LOCL}; CEN = rd(os.path.join(D, 'candidate_centromere_arrays.tsv'))
    FE = collections.defaultdict(list)
    for f in rd(os.path.join(D, 'features.tsv')): FE[(f['genome'], f['locus_id'])].append(f)
    UN = collections.defaultdict(list)
    for u in rd(os.path.join(D, 'composite_units.tsv')): UN[(u['genome'], u['locus_id'])].append(u)
    pv = open(os.path.join(D, 'PROVENANCE.txt')).read().strip().split('\n') if os.path.exists(os.path.join(D, 'PROVENANCE.txt')) else ['']
    prov = ' | '.join(x for x in pv[1:3]) + chr(10) + ' | '.join(x for x in pv[3:5]) + chr(10) + chr(10).join(x for x in pv[5:8]) + chr(10) + f'tables: {os.path.abspath(D)} | code: array_architecture.py, architecture_gallery.py | {datetime.date.today()}'
    for G in a.genomes:
        fb = collections.Counter()
        for m in LOCL:
            if m['genome'] != G: continue
            for x in m['families'].split(';'):
                if ':' in x: f, n = x.rsplit(':', 1); fb[f] += int(n)
        gfam = {f: FAMPAL[i] for i, (f, _) in enumerate(fb.most_common(8))}
        cen = [r['locus_id'] for r in sorted((r for r in CEN if r['genome'] == G), key=lambda r: lg(r['chrom'])) if r['locus_id']]
        rest = [m['locus_id'] for m in sorted((m for m in LOCL if m['genome'] == G), key=lambda m: (lg(m['chrom']), int(m['start0']))) if m['locus_id'] not in cen and int(m['run_bp']) >= a.min_bp]
        order = cen + ([] if a.only_cen else rest)
        if a.limit: order = order[:a.limit]
        if a.summary_only:
            out = os.path.join(D, f'architecture_summary_{G}_v2.pdf'); pdf = PdfPages(out); page_summary(pdf, G, CEN, LOC, FE, gfam, prov, os.path.join(D, f'architecture_summary_{G}_v2.png')); pdf.close(); print(G, 'summary ->', out, flush=True); continue
        out = os.path.join(D, f'architecture_gallery_{G}.pdf'); pdf = PdfPages(out)
        page_summary(pdf, G, CEN, LOC, FE, gfam, prov, os.path.join(D, f'architecture_summary_{G}.png'))
        for i, k in enumerate(order):
            fe = sorted(FE[(G, k)], key=lambda f: int(f['order'])); page_locus(pdf, LOC[(G, k)], fe, UN.get((G, k), []), gfam, prov, i + 2, len(order) + 1)
        pdf.close(); print(G, len(order) + 1, 'pages ->', out, flush=True)


if __name__ == '__main__':
    main()
