#!/usr/bin/env python3
"""levels_gallery.py (2026-11-17, round 2): gallery v2 = one page per locus showing the nested levels and the label-free profile.

Reads <dir>/loci.tsv, features.tsv (array_architecture.py), level5_loci.tsv, composition_frequency.tsv (array_levels.py) and, when
present, profile_parts.tsv, deviation_features.tsv and profiles/<G>_<locus>.npz (array_profiles.py); draws only.
Every locus is drawn in READING orientation: along the + strand of its dominant satellite (a '-' locus is shown reverse-complemented),
so the picture, the unit grammar and the strands (relative to the satellite) read the same way on every page.
Page: (1) whole locus: unit-type ribbon (level 4), runs (level 1), parts between runs (level 2), then the label-free profile rows as
heat strips and the deviation features; (2) zoom on about three units with the same tracks, every box carrying a NUMBER;
(3) numbered key = legend of every colour on the page with the full name, what it is, and its frequency per unit (core / accessory);
(4) unit grammar per unit type and the order of the types, as selectable text; (5) 'levels of this locus'.
ANNOTATION = runs, TE / RTE / insert / gene parts. MEASURED = profile rows, deviation features (dev:...), de novo types (U..),
tiled segments. PREDICTED = any 'predicted <kind> p' text. The key says which is which for every entry.
Strand by position: upper half of a lane = +, lower half = -, full height = mixed or undetermined. Hatches: //// tiled segment,
++++ de novo type of an unannotated stretch, .... unannotated and untyped, xxxx assembly gap or N stretch, \\\\ gene-array run.
usage: python -E -P levels_gallery.py <dir> [--genomes Gar Mac] [--loci id,id] [--scope all|cenPI] [--png-loci id,id]
"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, csv, argparse, collections, datetime, math, textwrap, random
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.backends.backend_pdf import PdfPages
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import array_levels as AL
csv.field_size_limit(1 << 30)
plt.rcParams['pdf.fonttype'] = 42; plt.rcParams['ps.fonttype'] = 42; plt.rcParams['font.family'] = 'DejaVu Sans'; plt.rcParams['hatch.linewidth'] = 0.4
INK = '#1c2733'; MUTED = '#6b7682'; BAND = '#f1efe8'
PAL = ['#2f5d9b', '#e07b39', '#3a9a6b', '#b0567a', '#8d6ab8', '#c9a227', '#3aa0c9', '#a0522d', '#7a9e3b', '#d06a9a', '#5b7b8c', '#c44536', '#6f8fd1', '#b88a5a', '#4c9a9a', '#9e7bb5', '#8f8f2a', '#d99a6c', '#5a9367', '#a66a6a']
FIX = {'RTE': '#d1203f', 'insert': '#6a1b9a', 'GAP': '#bdbdbd', 'unannot': '#e2ded2', 'N-stretch': '#bdbdbd'}
HATCH = {'SEG': '////', 'UNANN': '....', 'GAP': 'xxxx', 'GENE': '\\\\\\\\', 'UTYPE': '++++'}
TPAL = ['#4e79a7', '#f28e2b', '#59a14f', '#e15759', '#b07aa1', '#76b7b2']; TOTHER = '#9aa5b1'
PROWS = [('GC', 'GC'), ('CpG_oe', 'CpG o/e'), ('GC_skew', 'GC skew'), ('entropy3', 'entropy'), ('simple_share', 'simple rep.'), ('period_strength', 'period str.'), ('PC1', '4-mer PC1'), ('PC2', '4-mer PC2')]
SP = {G: sc5.label(G) for G in sc5.all_genomes()}
NAMES = {'P': 'composite periodic', 'C': 'colinear homogeneous', 'V': 'colinear multi-variant', 'I': 'interrupted irregular', 'S': 'scattered', 'R': 'single run', 'G': 'gene array'}
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t'))
def lg(c):
    try: return int(c.split('LG')[-1])
    except ValueError: return 999
def lum(h): r, g, b = (int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)); return 0.299 * r + 0.587 * g + 0.114 * b
def base(tok): return tok[:-1] if tok and tok[-1] in '+-*.' and not tok.startswith(('dev:', 'U', 'unannot', 'GAP', 'N-')) else tok
def tcol(t): return TPAL[int(t[1:]) - 1] if (t.startswith('T') and int(t[1:]) <= len(TPAL)) else TOTHER
def what_is(x):
    k = x['kind']
    if k in ('RUN', 'GENE'): return 'annotation: ' + x['cls']
    if k == 'TE': return 'annotation: TE ' + x['cls']
    if k in ('RTE', 'INS', 'NCRNA', 'SATN', 'GAP'): return 'annotation: ' + x['cls']
    if k == 'SEG': return 'measured: ' + x['cls']
    return x['cls']                                                      # UTYPE / DEV / UNANN carry their own 'measured / predicted' wording


def draw(ax, items, units, x0, x1, col, num, labels):
    kb = 1e3; W = (x1 - x0) / kb; ax.set_xlim(x0 / kb, x1 / kb); ax.set_ylim(-1.75, 1.75); ax.set_yticks([])
    for s_ in ('top', 'right', 'left'): ax.spines[s_].set_visible(False)
    for u in units:
        a, b = u['x0'], u['x0'] + u['bp']
        if b <= x0 or a >= x1: continue
        a_, b_ = max(a, x0) / kb, min(b, x1) / kb
        ax.add_patch(Rectangle((a_, 1.32), b_ - a_, 0.3, facecolor='white' if u['type'] == 'gap' else tcol(u['type']), edgecolor='white', lw=0.5, zorder=2))
        if labels and (b_ - a_) / W > 0.03: ax.text((a_ + b_) / 2, 1.47, u['type'], fontsize=5.5, ha='center', va='center', color='white' if u['type'] != 'gap' else INK, zorder=3)
    up = True
    for x in items:
        a, b = x['x'], x['x'] + x['bp']; k = x['kind']
        if b <= x0 or a >= x1 or k == 'DEV': continue
        a_, b_ = max(a, x0) / kb, min(b, x1) / kb; w = max(b_ - a_, 0.0008 * W); isrun = k in ('RUN', 'GENE'); y0 = 0.0 if isrun else -1.5; c = col[base(x['tok'])]
        if x['rs'] == '+': y, h = y0 + 0.5, 0.5
        elif x['rs'] == '-': y, h = y0, 0.5
        else: y, h = y0, 1.0
        hatch = HATCH.get(k) or ('xxxx' if x['name'] == 'N-stretch' else None)
        if x.get('hor'): hatch = '||||'
        if k == 'GAP': y, h = -1.5, 2.5
        ax.add_patch(Rectangle((a_, y), w, h, facecolor=c, edgecolor='#555555' if hatch else 'none', hatch=hatch, lw=0, zorder=2 if k != 'GAP' else 4))
        if isrun and x['rs'] == '*': ax.plot([a_, a_ + w], [y0 + 0.5, y0 + 0.5], color='white', lw=0.5, zorder=3)
        if labels:
            n = str(num[base(x['tok'])]); frac = w / W
            if frac > 0.012: ax.text(a_ + w / 2, y + h / 2, n, fontsize=6, ha='center', va='center', color='white' if (lum(c) < 0.55 and not hatch) else INK, zorder=6, fontweight='bold',
                                     bbox=dict(boxstyle='round,pad=0.08', fc='white', ec='none', alpha=0.75) if hatch else None)
            else:
                yy = (y + h + 0.1) if x['rs'] != '-' else (y - 0.1); yy += (0.16 if up else 0.0) * (1 if x['rs'] != '-' else -1); up = not up
                ax.text(a_ + w / 2, yy, n, fontsize=4.6, ha='center', va='bottom' if x['rs'] != '-' else 'top', color=INK, zorder=6)
    t = ax.get_yaxis_transform()
    for yy, s in ((0.75, '+'), (0.25, '−'), (-0.75, '+'), (-1.25, '−')): ax.text(-0.004, yy, s, transform=t, fontsize=6.5, ha='right', va='center', color=MUTED)
    ax.text(-0.016, 1.47, 'unit type', transform=t, fontsize=5.3, ha='right', va='center', color=INK); ax.text(-0.016, 0.5, 'level 1\nruns', transform=t, fontsize=5.3, ha='right', va='center', color=INK)
    ax.text(-0.016, -1.0, 'level 2\nparts', transform=t, fontsize=5.3, ha='right', va='center', color=INK); ax.tick_params(axis='x', labelsize=6.5, length=2.5)
    ax.add_patch(Rectangle((x0 / kb, -1.5), W, 1.0, facecolor=BAND, edgecolor='none', zorder=0)); ax.add_patch(Rectangle((x0 / kb, 0.0), W, 1.0, facecolor=BAND, edgecolor='none', zorder=0))


def draw_profile(ax, Z, m, devs, x0, x1, num, labels):
    """heat strips of the profile rows (robust z inside the locus; blue = below, red = above the locus median) + deviation features"""
    ax.set_xlim(x0 / 1e3, x1 / 1e3); nr = len(PROWS); ax.set_ylim(-nr, 2.6); ax.set_yticks([])
    for s_ in ('top', 'right', 'left', 'bottom'): ax.spines[s_].set_visible(False)
    ax.set_xticks([])
    if Z is None: ax.text(0.5, 0.5, 'no profile (array_profiles.py not run for this locus)', transform=ax.transAxes, fontsize=6, ha='center', color=MUTED); return
    lo, hi = int(m['start0']), int(m['end']); S = 100; W = 300; n = len(Z['GC']); g = int(Z['lo_ext']) + np.arange(n) * S + W // 2; minus = m['strand_major'] == '-'
    xr = (hi - g) if minus else (g - lo); o = np.argsort(xr); xr = xr[o]; sel = (xr >= x0) & (xr <= x1); inside = (xr >= 0) & (xr <= hi - lo)
    if sel.sum() < 2: return
    M = []
    for key, _ in PROWS:
        v = (Z['PC'][:, int(key[2]) - 1] if key.startswith('PC') else Z[key]).astype(float)[o]
        if key == 'GC_skew' and minus: v = -v
        ref = v[inside] if inside.sum() > 10 else v; med = np.median(ref); mad = 1.4826 * np.median(np.abs(ref - med)) + 1e-3; M.append(np.clip((v[sel] - med) / (3 * mad), -4, 4))
    ax.imshow(np.array(M), aspect='auto', cmap='RdBu_r', vmin=-4, vmax=4, extent=[xr[sel][0] / 1e3, xr[sel][-1] / 1e3, -nr, 0], interpolation='nearest', zorder=1)
    t = ax.get_yaxis_transform()
    for i, (_, lab) in enumerate(PROWS): ax.text(-0.004, -i - 0.5, lab, transform=t, fontsize=4.6, ha='right', va='center', color=INK)
    ax.text(-0.004, 1.2, 'deviation feat.', transform=t, fontsize=4.6, ha='right', va='center', color=INK); up = True
    for d in devs:
        a = (hi - int(d['end'])) if minus else (int(d['start0']) - lo); b = a + int(d['bp'])
        if b <= x0 or a >= x1: continue
        c = {'unannotated': '#000000', 'in tandem run': '#1f77b4', 'explained by annotated part': '#9a9a9a'}[d['where']]
        ax.add_patch(Rectangle((max(a, x0) / 1e3, 0.5), (min(b, x1) - max(a, x0)) / 1e3, 0.7, facecolor=c, edgecolor='none', zorder=2))
        if labels and (b - a) / (x1 - x0) > 0.004:
            k = 'dev:' + d['feature']; ax.text((a + b) / 2e3, 1.3 + (0.55 if up else 0.0), str(num.get(k, num.get('dev:(not in the grammar)', ''))), fontsize=4.4, ha='center', va='bottom', color=c, zorder=3, clip_on=True); up = not up


def page(pdf, m, feats, l5, FQ, extra, devs, Z, prov, n, N, png=None, ax_row=None):
    rng = random.Random(1); r = AL.analyse(m, feats, AL.TH, rng, 0, full=False, extra=extra); items, units = r['items'], r['units']; span = int(m['span_bp']); G = m['genome']; cl = m['arch_class']
    bp = collections.Counter()
    for x in items: bp[base(x['tok'])] += x['bp']
    ingr = {base(x['tok']) for x in items if x['kind'] == 'DEV'}; other_dev = collections.Counter(d['feature'] for d in devs if 'dev:' + d['feature'] not in ingr)
    if other_dev: bp['dev:(not in the grammar)'] = 0
    order = [k for k, _ in bp.most_common()]; num = {k: i + 1 for i, k in enumerate(order)}; col = {}; j = 0
    for k in order:
        if k in FIX: col[k] = FIX[k]
        elif k.startswith('dev:'): col[k] = '#000000'
        else: col[k] = PAL[j % len(PAL)]; j += 1
    fig = plt.figure(figsize=(11.69, 8.27)); fig.patch.set_facecolor('white')
    cs = l5['class_subtype']; fig.text(0.03, 0.965, cs, fontsize=22, fontweight='bold', ha='left', va='center', color=INK); xh = 0.045 + 0.02 * len(cs)
    fig.text(xh, 0.976, NAMES[cl] + (': ' + l5['subtype_name'] if l5['subtype_name'] else ''), fontsize=10, fontweight='bold', ha='left', va='center', color=INK)
    fig.text(xh, 0.955, f"{SP[G]}  {m['chrom']}:{int(m['start0']) + 1:,}-{int(m['end']):,}  locus {m['locus_id']}  span {span / 1e3:,.1f} kb" + ('  largest satellite DNA region of this chromosome' if m['candidate_centromere_array'] == '1' else '') + ('  | drawn reverse-complemented' if m['strand_major'] == '-' else '  | drawn as on the chromosome'), fontsize=7, ha='left', va='center', color=INK)
    fig.text(0.97, 0.976, ('BORDERLINE  ' if m['borderline'] == '1' else '') + f"margin {m['margin']} to {m['nearest_boundary']}", fontsize=7.3, ha='right', va='center', color='#b03a2e' if m['borderline'] == '1' else INK)
    fig.text(0.97, 0.958, f'page {n} of {N}', fontsize=6, ha='right', va='center', color=MUTED)
    ax = fig.add_axes([0.07, 0.865, 0.90, 0.065]); draw(ax, items, units, 0, span, col, num, labels=False); ax.set_xticks([])
    ax.set_title('whole locus to scale along the reading direction (kb): unit types, runs, parts; below: label-free profile (measured), blue = below / red = above the locus median', fontsize=6.6, loc='left', color=INK, pad=1.5)
    axp = fig.add_axes([0.07, 0.79, 0.90, 0.072]); draw_profile(axp, Z, m, devs, 0, span, num, labels=False); axp.set_xticks(np.linspace(0, span / 1e3, 6).round(1)); axp.tick_params(axis='x', labelsize=6.3, length=2)
    good = r['good']
    if good:
        med = float(np.median([u['bp'] for u in good])); win = int(min(span, max(3.3 * med, min(span, 6000)))); u0 = good[min(len(good) - 1, len(good) // 2)]; z0 = max(0, min(span - win, int(u0['x0'] - 0.03 * win)))
    else: win = min(span, 60000); z0 = max(0, (span - win) // 2)
    if win < span: ax.add_patch(Rectangle((z0 / 1e3, -1.6), win / 1e3, 3.3, facecolor='none', edgecolor=INK, lw=0.7, ls=(0, (2, 2)), zorder=7))
    gl, gt = AL.geometry_types(units) if units else ([], {}); GCOL = ['#d62728', '#1f77b4', '#2ca02c', '#9467bd', '#ff7f0e', '#17becf']
    def outline(axis, xa, xb, labels):                                   # thin box around every stretch of consecutive units of one geometry
        i = 0
        while i < len(units):
            j = i
            while j + 1 < len(units) and gl[j + 1] == gl[i]: j += 1
            g = gl[i]
            if g and int(g[1:]) <= len(GCOL) and gt[g][1] >= 2:
                a_ = max(units[i]['x0'], xa); b_ = min(units[j]['x0'] + units[j]['bp'], xb)
                if b_ > a_:
                    axis.add_patch(Rectangle((a_ / 1e3, -1.58), (b_ - a_) / 1e3, 2.66, facecolor='none', edgecolor=GCOL[int(g[1:]) - 1], lw=0.9, zorder=8))
                    if labels or (b_ - a_) / (xb - xa) > 0.02: axis.text(a_ / 1e3, -1.62, g, fontsize=4.6, color=GCOL[int(g[1:]) - 1], ha='left', va='top', zorder=9, fontweight='bold')
            i = j + 1
    outline(ax, 0, span, False)
    ax2 = fig.add_axes([0.07, 0.645, 0.90, 0.105]); draw(ax2, items, units, z0, z0 + win, col, num, labels=True); ax2.set_xticks([])
    outline(ax2, z0, z0 + win, True)
    ax2.set_title(f"zoom ({win / 1e3:.1f} kb{', dashed window above' if win < span else ', whole locus'}): every box and every deviation feature carries the number of the key below", fontsize=6.6, loc='left', color=INK, pad=1.5)
    axp2 = fig.add_axes([0.07, 0.568, 0.90, 0.074]); draw_profile(axp2, Z, m, devs, z0, z0 + win, num, labels=True); axp2.set_xticks(np.linspace(z0 / 1e3, (z0 + win) / 1e3, 7).round(2)); axp2.tick_params(axis='x', labelsize=6.3, length=2)
    fig.text(0.07, 0.535, 'deviation features (measured): black = no annotation explains it, blue = inside a tandem run, grey = explained by an annotated part', fontsize=5.2, color=INK, va='center')
    # numbered key
    fq = {}
    for f in FQ: fq.setdefault(base(f['part']), []).append(f)
    meta = {}
    for x in items: meta.setdefault(base(x['tok']), x)
    if other_dev: meta['dev:(not in the grammar)'] = dict(kind='DEV', cls='deviation features (measured), explained or not recurrent: ' + ', '.join(f'{k_} x{n_}' for k_, n_ in other_dev.most_common(6)))
    fig.text(0.03, 0.518, 'key = every colour and number on this page: name [annotation / measured / predicted: what it is]  strand: occurrences per unit (share of units carrying it) core / accessory; bp = share of locus',
             fontsize=6.3, fontweight='bold', color=INK, ha='left', va='center')
    per = 8; rows = order[:3 * per]; kx = [0.03, 0.345, 0.66]
    for i, k in enumerate(rows):
        cx = kx[i // per]; y = 0.502 - (i % per) * 0.0152; x = meta[k]; hatch = HATCH.get(x['kind']) or ('||||' if x.get('hor') else None)
        fig.patches.append(Rectangle((cx, y - 0.005), 0.012, 0.010, transform=fig.transFigure, facecolor=col[k], edgecolor='#555555' if hatch else 'none', hatch=hatch, lw=0))
        fr = '; '.join(f"{f['strand_relative_to_satellite']}: {f['occurrences_per_unit']}/unit ({f['share_of_units_carrying']}) {f['core_or_accessory']}" for f in sorted(fq.get(k, []), key=lambda f: -int(f['bp_in_locus']))[:2] if f['n_units'] not in ('', '0'))
        sh = sum(float(f['share_of_locus_bp']) for f in fq.get(k, [])); txt = f"{num[k]}  {k}  [{what_is(x)}]  {fr}  bp {sh:.3f}"
        fig.text(cx + 0.015, y, txt if len(txt) < 112 else txt[:109] + '...', fontsize=4.7, ha='left', va='center', color=INK)
    if len(order) > len(rows): fig.text(0.66, 0.502 - per * 0.0152 + 0.001, f'... and {len(order) - len(rows)} more part types (rare): composition_frequency.tsv', fontsize=4.7, color=MUTED)
    y = 0.372; fig.text(0.03, y, 'unit-type ribbon: ' + '   '.join(f'{t} ({len(v)} units)' for t, v in sorted(r['types'].items(), key=lambda z: int(z[0][1:]))[:8]) + '   white = unit with an assembly gap', fontsize=5.3, color=INK, va='center')
    for i, (t, v) in enumerate(sorted(r['types'].items(), key=lambda z: int(z[0][1:]))[:6]): fig.patches.append(Rectangle((0.60 + 0.03 * i, y - 0.005), 0.012, 0.010, transform=fig.transFigure, facecolor=tcol(t), edgecolor='none')); fig.text(0.614 + 0.03 * i, y, t, fontsize=5, va='center')
    y = 0.355; fig.text(0.03, y, 'unit grammar (level 3) per unit type (level 4), read along the satellite + strand:  run | parts ... |   (dev:... and U.. are measured, not annotation)', fontsize=6.3, fontweight='bold', color=INK, va='center')
    for t, us in sorted(r['types'].items(), key=lambda z: int(z[0][1:]))[:3]:
        sc = collections.Counter(u['str'] for u in us); s, k = sc.most_common(1)[0]; core, cons, _ = r['core_by_type'][t]
        txt = f"{t}  n = {len(us)} ({len(us) / len(good):.0%} of units), median {np.median([u['bp'] for u in us]) / 1e3:.2f} kb; modal string in {k}/{len(us)}:  {s}"
        txt2 = f"     core (parts in >= {AL.TH['CORE_MIN']:.0%} of the {t} units, same order in {cons:.0%}):  {' '.join(core)}"
        for line in textwrap.wrap(txt, 225)[:2] + textwrap.wrap(txt2, 225)[:1]:
            y -= 0.0118; fig.patches.append(Rectangle((0.03, y - 0.004), 0.006, 0.008, transform=fig.transFigure, facecolor=tcol(t), edgecolor='none')); fig.text(0.04, y, line, fontsize=4.9, color=INK, va='center', ha='left')
    if len(r['types']) > 3: y -= 0.0118; fig.text(0.04, y, f"... {len(r['types']) - 3} more unit types: level4_unit_types.tsv", fontsize=4.9, color=MUTED, va='center')
    y -= 0.015; seq = ' '.join(r['seq']); fig.text(0.03, y, 'order of the unit types along the locus:  ' + (seq if len(seq) < 235 else seq[:232] + '...'), fontsize=5.1, color=INK, va='center')
    for g_, (key_, n_) in list(gt.items())[:3]:
        if n_ < 2: break
        y -= 0.0118; txt_ = f"geometry {g_} (outlined, {n_} units; same ordered parts and orientations, part lengths within about {AL.GEOM_TOL:.0%}):  " + AL.geometry_text(key_)
        fig.text(0.03, y, txt_ if len(txt_) < 240 else txt_[:237] + '...', fontsize=4.9, color=GCOL[int(g_[1:]) - 1] if int(g_[1:]) <= len(GCOL) else INK, va='center')
    y -= 0.0118; fig.text(0.03, y, 'core unit of the locus:  ' + (l5['core_string'][:235] or 'none (fewer than one unit)'), fontsize=5.1, color=INK, va='center', fontweight='bold')
    L = [('level 1  runs', f"{l5['L1_tandem_runs']} tandem runs of {l5['L1_run_families']} families ({l5['L1_mixed_strand_runs']} with mixed strands, {l5.get('L1_higher_order_runs', 0)} runs of a higher-order unit); {l5['L1_tiled_segments']} catalogue runs are tiled segments, not tandem (hatched, level 2)"),
         ('level 2  parts', f"{l5['L2_parts']} parts of {l5['L2_part_types']} oriented types; median {l5['L2_parts_per_unit_median']} per unit; unannotated before the profile {int(l5.get('unannotated_bp_before') or 0):,} bp, de novo typed {int(l5.get('denovo_typed_bp') or 0):,} bp, "
                            f"still untyped {int(l5.get('untyped_bp_after') or 0):,} bp; {l5.get('deviation_parts_in_grammar', 0)} deviation features in the grammar"),
         ('level 3  units', f"{l5['L3_units']} units ({l5['L3_units_without_gap']} without gap), anchor {l5['unit_anchor']} ({l5['anchor_kind']}); median {l5['L3_unit_bp_median']} bp, IQR {l5['L3_unit_bp_IQR']}; "
                            f"period regularity {l5['period_unit_regularity']}; unit period {l5['unit_period_bp']} bp, strength R {l5['unit_period_strength_R']} (z {l5['unit_period_z']})"),
         ('grammar', f"{l5['L3_distinct_strings']} distinct strings; modal string in {l5['grammar_modal_string_share']} of units; mean edit distance {l5['grammar_mean_edit_distance']} against {l5['grammar_null_edit_distance']} with shuffled parts (z {l5['grammar_z']}); "
                     f"core of {l5['core_tokens']} tokens, same order in {l5['core_conservation']} of units (null {l5['core_conservation_null']})"),
         ('level 4  unit types', f"{l5['L4_unit_types']} types; largest holds {l5['L4_modal_type_share']} of units; second-order period: {l5['L4_second_order_period_units'] or 'none'}"),
         ('level 5  class', f"{cs}  {NAMES[cl]}{'; ' + l5['subtype_name'] if l5['subtype_name'] else ''}; rule: {m['rule_path']}; same oriented sequence in {m['same_sequence_share']} of interruptions; relative span {m['rel_span']}; v4.6 call {m['v46_call'] or 'none'}")]
    y0 = 0.208; fig.text(0.03, y0, 'levels of this locus', fontsize=7.2, fontweight='bold', color=INK, va='center')
    for kx_, v in L:
        y0 -= 0.0122; fig.text(0.03, y0, kx_, fontsize=5.3, color=MUTED, va='center'); fig.text(0.115, y0, v if len(v) < 225 else v[:222] + '...', fontsize=5.3, color=INK, va='center')
    if ax_row:                                                           # membership scores on every axis (positive = inside the definition)
        r_ = ax_row; y0 -= 0.0145
        fig.text(0.03, y0, f"axes  ->  new class: {r_['new_class']}   (legacy letter {r_['legacy_letter_from_axes']})" + ('   AMBIGUOUS on axis ' + r_['ambiguous_axes'] if r_['ambiguous'] == '1' else '') +
                 ('   unclassified on axis ' + r_['unclassified_axes'] if r_['unclassified_axes'] else ''), fontsize=5.8, fontweight='bold', color='#b03a2e' if (r_['ambiguous'] == '1' or r_['unclassified_axes']) else INK, va='center')
        for axn, key, pre, extra_ in (('A organisation', 'axis_A_organisation', 'A:', ''), ('B interruptions', 'axis_B_interruptions', 'B:', ''), ('C content', 'axis_C_content', 'C:', ''),
                                      ('D orientation', 'axis_D_orientation', None, f"{r_['D_strand_switches']} strand switches" + (f" (at: {r_['D_at_switch']})" if r_['D_at_switch'] else ''))):
            y0 -= 0.0118; fig.text(0.03, y0, axn, fontsize=5.2, color=MUTED, va='center')
            sc = '   membership scores (>= 0 = inside the definition): ' + ';  '.join(f"{k[len(pre):]} {float(v):+.2f}" for k, v in r_.items() if k.startswith(pre)) if pre else '   ' + extra_
            fig.text(0.115, y0, f"{r_[key]}{sc}", fontsize=5.2, color=INK, va='center')
    fig.text(0.03, 0.052, 'drawing: upper half of a lane = + strand relative to the satellite, lower half = minus, full height = mixed or undetermined; //// tiled segment (measured), ++++ de novo type (measured), .... unannotated and untyped, '
             'xxxx assembly gap or N stretch, |||| run of a higher-order unit, \\\\\\\\ gene-array run', fontsize=5.2, color=INK, va='center')
    fig.text(0.03, 0.003, '\n'.join(textwrap.wrap(prov, 300)), fontsize=3.9, ha='left', va='bottom', color='#555', linespacing=1.15)
    pdf.savefig(fig)
    if png: fig.savefig(png, dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('dir'); ap.add_argument('--genomes', nargs='+', default=sc5.genomes()); ap.add_argument('--loci', default='')
    ap.add_argument('--scope', default='all', choices=['all', 'cenPI']); ap.add_argument('--png-loci', default='Mac_SAT00353,Mac_SAT00485,Mac_SAT00059,Mac_SAT01171,Mac_SAT01417,Gar_SAT00747,Gar_SAT00658'); ap.add_argument('--tag', default='')
    a = ap.parse_args(); D = a.dir; only = set(x for x in a.loci.split(',') if x); pngs = set(x for x in a.png_loci.split(',') if x)
    LOC = rd(os.path.join(D, 'loci.tsv')); L5 = {(r['genome'], r['locus_id']): r for r in rd(os.path.join(D, 'level5_loci.tsv'))}
    FE = collections.defaultdict(list)
    for f in rd(os.path.join(D, 'features.tsv')): FE[(f['genome'], f['locus_id'])].append(f)
    for v in FE.values(): v.sort(key=lambda f: int(f['order']))
    FQ = collections.defaultdict(list)
    for f in rd(os.path.join(D, 'composition_frequency.tsv')): FQ[(f['genome'], f['locus_id'])].append(f)
    AX = {(r['genome'], r['locus_id']): r for r in rd(os.path.join(D, 'axes_loci.tsv'))} if os.path.exists(os.path.join(D, 'axes_loci.tsv')) else {}
    EX = AL.load_parts(D); DV = collections.defaultdict(list)
    if os.path.exists(os.path.join(D, 'deviation_features.tsv')):
        for d in rd(os.path.join(D, 'deviation_features.tsv')): DV[(d['genome'], d['locus_id'])].append(d)
    pv = [x for x in open(os.path.join(D, 'PROVENANCE.txt')).read().strip().split('\n')[1:] if x] if os.path.exists(os.path.join(D, 'PROVENANCE.txt')) else []
    prov = ' | '.join(pv) + f' | tables: {os.path.abspath(D)} | code: array_architecture.py, array_profiles.py, array_levels.py, levels_gallery.py | {datetime.date.today()}'
    os.makedirs(os.path.join(D, 'pages_png'), exist_ok=True)
    for G in a.genomes:
        ms = [m for m in LOC if m['genome'] == G]
        cen = sorted((m for m in ms if m['candidate_centromere_array'] == '1'), key=lambda m: lg(m['chrom'])); rest = sorted((m for m in ms if m['candidate_centromere_array'] != '1'), key=lambda m: (lg(m['chrom']), int(m['start0'])))
        if a.scope == 'cenPI': rest = [m for m in rest if m['arch_class'] in ('P', 'I')]
        order = cen + rest
        if only: order = [m for m in order if m['locus_id'] in only]
        if not order: continue
        out = os.path.join(D, f'levels_gallery_{G}{a.tag}.pdf'); pdf = PdfPages(out)
        for i, m in enumerate(order):
            k = (G, m['locus_id']); zp = os.path.join(D, 'profiles', f"{G}_{m['locus_id']}.npz"); Z = None
            if os.path.exists(zp):
                z = np.load(zp); Z = {q: z[q] for q in z.files if q != 'K'}
                if 'PC' not in Z: Z = None
            page(pdf, m, FE[k], L5[k], FQ.get(k, []), EX.get(k, ()), DV.get(k, []), Z, prov, i + 1, len(order), png=os.path.join(D, 'pages_png', f"{m['chrom'].split('_')[-1]}_{m['locus_id']}.png") if m['locus_id'] in pngs else None, ax_row=AX.get(k))
        if AX and not only:                                              # closing section: ambiguous / borderline / unclassified loci of this genome
            amb = [r for r in AX.values() if r['genome'] == G and (r['ambiguous'] == '1' or r['unclassified_axes'] or r['letter_agrees'] == '0' or r['sweep_stability_round1'] not in ('', '1.0'))]
            amb.sort(key=lambda r: (-int(r['candidate_centromere_array']), lg(r['chrom']), r['locus_id'])); per = 46
            for pg in range(0, max(1, len(amb)), per):
                fig = plt.figure(figsize=(11.69, 8.27)); fig.patch.set_facecolor('white')
                fig.text(0.03, 0.965, f'{SP[G]}: ambiguous, borderline and unclassified loci ({len(amb)} of {len(ms)}), part {pg // per + 1}', fontsize=11, fontweight='bold', color=INK)
                fig.text(0.03, 0.944, 'LR = largest satellite DNA region of the chromosome (in the synteny-inferred interval); gap = best minus second-best membership score on the axis (ambiguous when < 0.05); sweep = share of threshold settings keeping the letter; * = letter from the axes differs from the first-rule letter',
                         fontsize=6.2, color=INK)
                hd = ['locus', 'chrom', 'LR', 'new class', 'letter', 'A organisation (gap; second)', 'B interruptions (gap; second)', 'C content (gap; second)', 'sweep']; xs = [0.03, 0.115, 0.155, 0.18, 0.305, 0.335, 0.53, 0.76, 0.955]
                for x_, h_ in zip(xs, hd): fig.text(x_, 0.922, h_, fontsize=6, fontweight='bold', color=INK)
                for i_, r_ in enumerate(amb[pg:pg + per]):
                    y_ = 0.905 - i_ * 0.0185; red = '#b03a2e'
                    vals = [r_['locus_id'], r_['chrom'].split('_')[-1], 'yes' if r_['candidate_centromere_array'] == '1' else '', r_['new_class'], r_['legacy_letter_from_axes'] + ('*' if r_['letter_agrees'] == '0' else ''),
                            f"{r_['axis_A_organisation']} ({r_['A_gap']}; {r_['A_second']})", f"{r_['axis_B_interruptions']} ({r_['B_gap']}; {r_['B_second']})", f"{r_['axis_C_content']} ({r_['C_gap']}; {r_['C_second']})", r_['sweep_stability_round1']]
                    flags = [False, False, False, r_['new_class'] == 'unclassified', r_['letter_agrees'] == '0', 'A' in r_['ambiguous_axes'] or 'A' in r_['unclassified_axes'], 'B' in r_['ambiguous_axes'] or 'B' in r_['unclassified_axes'],
                             'C' in r_['ambiguous_axes'] or 'C' in r_['unclassified_axes'], r_['sweep_stability_round1'] not in ('', '1.0')]
                    for x_, v_, fl in zip(xs, vals, flags): fig.text(x_, y_, v_, fontsize=5.4, color=red if fl else INK)
                fig.text(0.03, 0.003, '\n'.join(textwrap.wrap(prov, 300)), fontsize=3.9, ha='left', va='bottom', color='#555', linespacing=1.15); pdf.savefig(fig); plt.close(fig)
        pdf.close(); print(G, len(order), 'pages ->', out, flush=True)


if __name__ == '__main__':
    main()
