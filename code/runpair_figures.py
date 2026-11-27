#!/usr/bin/env python3
"""runpair_figures.py (2026-11-23): FIGURES_runpair_concordance_2026-11-23.pdf + 450-dpi PNGs.
Pages: 1 Mac_SAT00307 signatures with POS-/NEG- (run-1 vs run-2 value marked); 2 Mac_SAT00307 structure (dot plot, lag spectra,
unit composition, boundary panels, homopolymer 'simple rep.' tracts); 3 genome summary (both genomes, by locus class).
usage: python -E runpair_figures.py <lane dir> [--locus Mac_SAT00307]"""
import argparse, collections, csv, json, os, re, sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Rectangle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import runpair_concordance as RP

INK, MUTED, GRID = '#0b0b0b', '#52514e', '#d9d8d4'
C_POS, C_NEG, C_SHUF, C_POOL, C_VAL = '#1baf7a', '#eb6834', '#e34948', '#8a8984', '#0b0b0b'
FAMC = {'MacSat15': '#2a78d6', 'MacSat10012': '#eda100', 'MacSat20009': '#e87ba4', 'MacSat20010': '#6250d6', 'MacSat20014': '#008300'}
CALLC = {'within-array-like': '#2a78d6', 'independent-array-like': '#eb6834', 'MIXED': '#6250d6', 'UNRESOLVED': '#b8b7b2', 'NOT_TESTED': '#e6e5e1'}
plt.rcParams.update({'font.size': 11, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK, 'xtick.color': MUTED, 'ytick.color': MUTED, 'font.family': 'DejaVu Sans',
                     'axes.spines.top': False, 'axes.spines.right': False})
SIGLAB = {'S1': 'S1 monomer variant profile\n(letters, identity, length)', 'S2': 'S2 higher-order organisation\n(lag spectrum + class words)',
          'S3': 'S3 small-scale content\n(6-mer profile)', 'S4': 'S4 ordered blocks\n(-log10 longest shared block)', 'S5': 'S5 label-free profile\n(8 window tracks, KS)'}


def famc(k): return FAMC.get(k, '#b8b7b2')


def strip(ax, groups, val, title, callinfo, xlabel):
    """groups: list of (label, values, colour); val = run-1 vs run-2 distance"""
    for i, (lab, v, c) in enumerate(groups):
        v = [x for x in v if x == x]; y = len(groups) - 1 - i
        if v: ax.scatter(v, y + np.random.default_rng(i).uniform(-0.18, 0.18, len(v)), s=46, color=c, edgecolor='white', linewidth=0.8, zorder=3)
        ax.text(-0.02, y, lab, transform=ax.get_yaxis_transform(), ha='right', va='center', fontsize=10.5, color=c if c != C_POOL else MUTED)
    ax.axvline(val, color=C_VAL, lw=2, zorder=4)
    lo_, hi_ = ax.get_xlim(); right = (val - lo_) / (hi_ - lo_) > 0.6
    ax.text(val, len(groups) - 0.35, ('run 1 vs run 2 ' if right else ' run 1 vs run 2'), fontsize=10, color=INK, va='bottom', ha='right' if right else 'left')
    ax.set_yticks([]); ax.set_ylim(-0.6, len(groups) + 0.1); ax.grid(axis='x', color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.spines['left'].set_visible(False); ax.set_xlabel(xlabel, fontsize=10)
    ax.set_title(title, fontsize=11.5, loc='left', color=INK, pad=20)
    c = callinfo[0]; ax.text(0.0, 1.01, 'call: ' + c, transform=ax.transAxes, ha='left', va='bottom', fontsize=10.5, color=CALLC.get(c, INK), fontweight='bold')


def page1(pdf, png, J, pool):
    fig = plt.figure(figsize=(10, 13)); r = J['row']
    fig.suptitle(f"Mac_SAT00307 ($\\it{{C. macrocephalus}}$ LG04): two MacSat15 runs - one interrupted array or two arrays?", fontsize=13.5, x=0.02, ha='left', y=0.985)
    fig.text(0.02, 0.972, f"run 1 {int(r['run1'].split('-')[0]):,}-{int(r['run1'].split('-')[1]):,} ({r['run1_bp']/1e3:.1f} kb)   |   gap {r['gap_bp']/1e3:.1f} kb (TE-rich interruption)   |   "
             f"run 2 {int(r['run2'].split('-')[0]):,}-{int(r['run2'].split('-')[1]):,} ({r['run2_bp']/1e3:.1f} kb)\nsame strand (+); combined call: {r['combined_call']}", fontsize=10.5, color=MUTED, va='top')
    gs = fig.add_gridspec(4, 2, left=0.2, right=0.97, top=0.89, bottom=0.17, hspace=0.9, wspace=0.75)
    xl = {'S1': 'distance (mean of JSD, KS, KS)', 'S2': 'distance (mean of 2 parts)', 'S3': 'JS divergence', 'S4': '-log10(block bp); right = shorter block', 'S5': 'mean KS D over 8 tracks'}
    for i, s in enumerate(RP.SIGS):
        ax = fig.add_subplot(gs[i // 2, i % 2]); gr = [('POS- halves/thirds', J['POS'][s], C_POS), ('NEG- other MacSat15 loci', J['NEG'][s], C_NEG)]
        if s == 'S2': gr.append(('NEG- shuffled order\n(words + spectrum)', [(a + b) / 2 for a, b in zip(J['shuffle']['S2_words_jsd'], J['shuffle']['S2_spec'])], C_SHUF))
        if s == 'S4': gr.append(('NEG- shuffled order', J['shuffle']['S4'], C_SHUF))
        if pool and s in pool: gr.append(('NEG- pooled genome\n(other families)', list(np.random.default_rng(3).choice(pool[s], min(60, len(pool[s])), replace=False)), C_POOL))
        strip(ax, gr, J['d'][s], SIGLAB[s], (r[f'{s}_call'],), xl[s])
    ax = fig.add_subplot(gs[2, 1]); S = J['S5b']
    strip(ax, [('POS- halves/thirds', S['POS'], C_POS), ('NEG- other MacSat15 loci', S['NEG'], C_NEG)], S['d'],
          'S5b spike + dip rate\n(|difference|, events per 10 kb)', (S['call'][0],), 'events per 10 kb')
    ax = fig.add_subplot(gs[3, 0]); S = J['S5c']
    strip(ax, [('POS- halves/thirds', S['POS'], C_POS), ('NEG- other MacSat15 loci', S['NEG'], C_NEG)], S['d'],
          'S5c deviation-feature spacing\n(features/10 kb + median kb)', (S['call'][0],), 'distance')
    ax = fig.add_subplot(gs[3, 1]); ax.axis('off')
    calls = [(SIGLAB[s].split('\n')[0], r[f'{s}_call']) for s in RP.SIGS] + [('S5b spike/dip rate (extra)', J['S5b']['call'][0]), ('S5c deviation spacing (extra)', J['S5c']['call'][0]),
             ('S2c HOR-lag spectrum (post hoc)', r.get('S2c_hor_spec_posthoc_call', ''))]
    for i, (a, c) in enumerate(calls):
        ax.text(-0.25, 1 - i * 0.12, a, fontsize=10, color=INK, transform=ax.transAxes); ax.text(1.05, 1 - i * 0.12, c, fontsize=10, color=CALLC.get(c, INK), ha='right', transform=ax.transAxes, fontweight='bold')
    ax.text(-0.25, 1 - len(calls) * 0.12 - 0.05, f"combined (S1-S5): {r['combined_call']}", fontsize=11.5, transform=ax.transAxes, fontweight='bold', color=CALLC.get(r['combined_call'], INK))
    fig.text(0.02, 0.105, "Call rule (fixed before the run-1 vs run-2 value was looked at): within-array-like if value <= max(POS-) and < min(NEG-);\n"
             "independent-array-like if value >= min(NEG-) and > max(POS-); otherwise UNRESOLVED.\n"
             "Combined: >= 3 signatures give one call and none gives the other; MIXED if both calls occur.\n"
             "POS- = halves (1 pair) + thirds (3 pairs) of run 1 and of run 2. NEG- = each run vs the 3 other MacSat15 runs\n"
             "(Mac_SAT00304/305/306, LG04 8.69-8.84 Mb; no MacSat15 run on another chromosome). Orientation-free comparisons.\n"
             "S5b / S5c / S2c are extra read-outs, not in the combined call. No mechanism inferred. Junction read support: NOT_ANALYZED.", fontsize=9, color=MUTED, va='top')
    fig.text(0.98, 0.008, 'runpair_concordance.py / runpair_figures.py, 2026-11-23, SatChain v4.9 coordinates', fontsize=8, color=MUTED, ha='right')
    pdf.savefig(fig); fig.savefig(png, dpi=450); plt.close(fig)


def homopolymers(seq, off):
    """tracts that make 'simple share' > 0 in array_profiles.py: homopolymer >= 6 bp or dinucleotide repeat >= 8 bp"""
    out = []
    for m in re.finditer(rb'(A{6,}|C{6,}|G{6,}|T{6,})', seq): out.append((off + m.start(), m.end() - m.start(), m.group()[:1].decode() + 'n'))
    for m in re.finditer(rb'(([ACGT][ACGT])\2{3,})', seq):
        if m.group(2)[0] != m.group(2)[1]: out.append((off + m.start(), m.end() - m.start(), '(' + m.group(2).decode() + ')n'))
    return sorted(out)


def page2(pdf, png, J, lane, locus):
    r = J['row']; lo = J['locus']['start0']; hi = J['locus']['end']
    a1, b1 = map(int, r['run1'].split('-')); a2, b2 = map(int, r['run2'].split('-'))
    fig = plt.figure(figsize=(10, 15))
    fig.suptitle('Mac_SAT00307: dot plot, higher-order period, unit composition and the run ends', fontsize=13.5, x=0.02, ha='left', y=0.988)
    gs = fig.add_gridspec(5, 2, left=0.14, right=0.97, top=0.93, bottom=0.05, hspace=0.75, wspace=0.62, height_ratios=[1.25, 0.95, 1.0, 1.0, 0.9])
    # A dot plot
    ax = fig.add_subplot(gs[0, 0]); H = np.load(os.path.join(lane, 'RESULTS', f'dotplot_hits_{locus}.npz'))
    ax.scatter(H['b'] / 1e3, H['a'] / 1e3, s=0.15, color='#2a78d6', alpha=0.35, rasterized=True)
    ax.set_xlabel('run 2 position (kb)'); ax.set_ylabel('run 1 position (kb)'); ax.set_title(f"A  run 1 vs run 2, shared 24-mers\n(longest collinear block {r['S4_block_bp']} bp)", loc='left', fontsize=11)
    ax = fig.add_subplot(gs[0, 1]); tb = J['sub']['S4_block_bp']
    labs = ['r1 halves', 'r1 thirds 1-2', 'r1 thirds 2-3', 'r1 thirds 1-3', 'r2 halves', 'r2 thirds 1-2', 'r2 thirds 2-3', 'r2 thirds 1-3']
    vals = tb['POS'] + [tb['d']] + tb['NEG']; names = ['POS- ' + l for l in labs] + ['run 1 vs run 2'] + [f'NEG- r{1 + (i % 2)} vs SAT{n.split()[0][-3:]}' for i, n in enumerate(sum([[n, n] for n in J['neg_runs']], []))]
    cols = [C_POS] * 8 + [C_VAL] + [C_NEG] * len(tb['NEG']); y = np.arange(len(vals))[::-1]
    ax.barh(y, vals, color=cols, height=0.7); ax.set_yticks(y); ax.set_yticklabels(names, fontsize=8.5); ax.set_xscale('log'); ax.set_xlabel('longest shared collinear block (bp, log)')
    sh = J['shuffle']['S4_block_bp']; ax.axvline(np.median(sh), color=C_SHUF, lw=1.5, ls='--'); ax.text(np.median(sh) * 1.05, y[0] + 0.3, f'NEG- shuffled order (median {np.median(sh):.0f} bp)', color=C_SHUF, fontsize=8.5, va='bottom')
    ax.set_ylim(-0.8, y[0] + 1.6); ax.set_title('B  longest shared block\nper comparison', loc='left', fontsize=11)
    # C lag spectra
    ax = fig.add_subplot(gs[1, :]); s1 = np.array(J['spec1']); s2 = np.array(J['spec2']); L = np.arange(len(s1)); L2 = np.arange(len(s2))
    from scipy.ndimage import maximum_filter1d
    e1 = maximum_filter1d(s1, 15); e2 = maximum_filter1d(s2, 15)
    ax.plot(L[100:2200], e1[100:2200], color='#2a78d6', lw=1.3); ax.plot(L2[100:2200], e2[100:2200], color='#eb6834', lw=1.3)
    ax.text(2210, e1[2150], 'run 1', color='#2a78d6', fontsize=10.5, va='center'); ax.text(2210, e2[2150] - 0.02, 'run 2', color='#eb6834', fontsize=10.5, va='center')
    for nm, c, sp in (('run1', '#2a78d6', s1), ('run2', '#eb6834', s2)):
        for lag, v in J['hor_peaks'][nm][:2]: ax.annotate(f'{lag} bp', (lag, sp[lag]), xytext=(0, 8), textcoords='offset points', ha='center', fontsize=9.5, color=c)
    for m in (177, 354, 531, 708, 885, 1062, 1239, 1416, 1593, 1770, 1947, 2124): ax.axvline(m, color=GRID, lw=0.8, zorder=0)
    ax.set_xlim(100, 2400); ax.set_xlabel('lag (bp); grey lines = multiples of the 177-bp MacSat15 monomer'); ax.set_ylabel('excess identity\n(15-bp running max)')
    hp = J['hor_peaks']; ax.set_title(f"C  lag identity spectrum; top peak above 1.5 x monomer: run 1 {hp['run1'][0][0]} bp (halves {hp['run1_h1'][0][0]}, {hp['run1_h2'][0][0]}),\n"
                                      f"run 2 {hp['run2'][0][0]} bp (halves {hp['run2_h1'][0][0]}, {hp['run2_h2'][0][0]})", loc='left', fontsize=10.5)
    # D composition (the "6 vs 4 families per unit")
    ax = fig.add_subplot(gs[2, 0]); comp = J['composition']; hc = J['halves_composition']
    rows = [('run 1', comp['run1']), ('r1 half 1', hc['run1_h1']), ('r1 half 2', hc['run1_h2']), ('run 2', comp['run2']), ('r2 half 1', hc['run2_h1']), ('r2 half 2', hc['run2_h2'])]
    fams = ['MacSat15', 'MacSat10012', 'MacSat20009', 'MacSat20014', 'MacSat20010', 'class:C09']
    for i, (nm, cdict) in enumerate(rows):
        tot = sum(cdict.values()); x = 0; yy = len(rows) - 1 - i
        for f in fams:
            v = cdict.get(f, 0) / tot
            if v: ax.barh(yy, v, left=x, color=famc(f), height=0.72, edgecolor='white', linewidth=1)
            if v >= 0.08: ax.text(x + v / 2, yy, f'{cdict.get(f, 0)}', ha='center', va='center', fontsize=8.5, color='white' if f != 'MacSat20009' else INK)
            x += v
        ax.text(-0.02, yy, f'{nm} ({len(cdict)})', ha='right', va='center', fontsize=9.5, transform=ax.get_yaxis_transform())
    ax.set_yticks([]); ax.set_xlim(0, 1); ax.set_xlabel('share of confident copies (identity >= 80)')
    for j, f in enumerate(fams): ax.text(j % 2 * 0.5, -1.0 - (j // 2) * 0.5, '■ ' + f.replace('class:C09', 'C09 (unsupported)'), color=famc(f), fontsize=9, transform=ax.transData)
    ax.set_ylim(-2.4, len(rows) - 0.4); ax.set_xticks([]); ax.spines['bottom'].set_visible(False); ax.set_xlabel('')
    ax.set_title('D  "families per unit" = family keys\nof confident copies (count in brackets)', loc='left', fontsize=11)
    # E end windows
    ax = fig.add_subplot(gs[2, 1]); e1 = J['end1_vs_run2_windows']; s2w = J['start2_vs_run1_windows']
    ax.plot(np.arange(len(e1)) + 1, e1, 'o-', color='#2a78d6', ms=4, lw=1); ax.plot(np.arange(len(s2w)) * 1, s2w, 'o-', color='#eb6834', ms=3, lw=1, alpha=0.8)
    ax.text(1, max(e1) + 0.004, 'run-1 last 2 kb vs run-2 windows', color='#2a78d6', fontsize=9, va='bottom'); ax.text(len(s2w) - 1, min(s2w) - 0.004, 'run-2 first 2 kb vs run-1 windows', color='#eb6834', fontsize=9, ha='right', va='top')
    ax.set_ylim(min(min(e1), min(s2w)) - 0.02, max(max(e1), max(s2w)) + 0.02)
    rk1 = int(np.argsort(np.argsort(e1))[0]) + 1; rk2 = int(np.argsort(np.argsort(s2w))[-1]) + 1
    ax.set_xlabel('2-kb window along the other run (kb)'); ax.set_ylabel('6-mer JSD\n(lower = closer)')
    ax.set_title(f'E  ends at the interruption: run-2 start\nranks {rk1}/{len(e1)}; run-1 end ranks {rk2}/{len(s2w)}', loc='left', fontsize=10.5)
    # F boundary panels: copy identity and family around the four ends
    tr1 = J['copy_tracks']['run1']; tr2 = J['copy_tracks']['run2']; W = np.array(J['locus_windows'])
    ends = [('run 1 start', a1, tr1), ('run 1 end (interruption)', b1, tr1), ('run 2 start (interruption)', a2, tr2), ('run 2 end', b2, tr2)]
    sub = gs[3, :].subgridspec(1, 4, wspace=0.12)
    for i, (nm, pos, tr) in enumerate(ends):
        ax = fig.add_subplot(sub[0, i]); xs = [(s - pos) / 1e3 for s, f, idt in tr if abs(s - pos) <= 5000]; ys = [idt for s, f, idt in tr if abs(s - pos) <= 5000]
        cs = [famc(f) for s, f, idt in tr if abs(s - pos) <= 5000]; ax.scatter(xs, ys, s=12, c=cs)
        w = W[np.abs(W[:, 0] + 150 - pos) <= 5000]; ax2 = ax.twinx(); ax2.plot((w[:, 0] + 150 - pos) / 1e3, w[:, 1 + RP.TRACKS.index('period_strength')], color=MUTED, lw=1)
        ax2.set_ylim(0, 1); ax2.set_yticks([] if i < 3 else [0, 0.5, 1]); ax.axvline(0, color=INK, lw=1, ls=':')
        ax.set_ylim(50, 101); ax.set_xlim(-5, 5); ax.set_title(nm, fontsize=10); ax.set_xlabel('kb from end')
        if i: ax.set_yticklabels([])
        else: ax.set_ylabel('copy identity (%)')
        if i == 3: ax2.set_ylabel('period strength (grey line)', color=MUTED)
    fig.axes[-8].text(0, 1.22, 'F  copies (dots, colours as in D) and period strength (grey line) within 5 kb of the four run ends', fontsize=11, transform=fig.axes[-8].transAxes)
    # G simple-repeat spikes: what they are
    ax = fig.add_subplot(gs[4, :]); fa = RP.Fasta(os.path.join(RP.FUNC, 'fClaHyb_Mac', 'fClaHyb_Mac_genome', 'fClaHyb_Mac_LG.fa'))
    seq = fa.get(J['locus']['chrom'], lo, hi); hp_ = homopolymers(seq, lo); ax.add_patch(Rectangle(((a1 - lo) / 1e3, 0.2), (b1 - a1) / 1e3, 0.6, color='#cde2fb'))
    ax.add_patch(Rectangle(((a2 - lo) / 1e3, 0.2), (b2 - a2) / 1e3, 0.6, color='#cde2fb'))
    for p, l, k in hp_: ax.plot([(p - lo) / 1e3] * 2, [0.25, 0.75], color='#e34948' if k.endswith('n') and len(k) == 2 else '#6250d6', lw=1.2)
    for nm in ('run1', 'run2'):
        for kb in J['spikes'][nm]['simple_up']: ax.plot(kb, 1.0, 'v', color=INK, ms=7)
    ax.text(0, 1.18, '▼ simple-rep. spike in the profile track (robust z >= 3 inside the locus)', fontsize=9.5)
    ax.text(0, -0.2, '| red = homopolymer >= 6 bp, violet = dinucleotide repeat >= 8 bp; light blue = run 1 and run 2', fontsize=9.5, color=MUTED)
    ax.set_ylim(-0.35, 1.35); ax.set_xlim(0, (hi - lo) / 1e3); ax.set_yticks([]); ax.set_xlabel('kb from locus start'); ax.spines['left'].set_visible(False)
    n1 = sum(1 for p, l, k in hp_ if a1 <= p < b1); n2 = sum(1 for p, l, k in hp_ if a2 <= p < b2)
    ax.set_title(f'G  what the "simple rep." spikes are: short tracts ({n1} in run 1 = {n1 / (b1 - a1) * 1e4:.1f}/10 kb; {n2} in run 2 = {n2 / (b2 - a2) * 1e4:.1f}/10 kb)', loc='left', fontsize=10.5)
    fig.text(0.98, 0.006, 'runpair_figures.py, 2026-11-23', fontsize=8, color=MUTED, ha='right')
    pdf.savefig(fig); fig.savefig(png, dpi=450); plt.close(fig)
    return hp_


def page3(pdf, png, lane):
    p = os.path.join(lane, 'RESULTS', 'RUN_PAIR_CONCORDANCE_ALL_2026-11-23.tsv')
    if not os.path.exists(p): return None
    R = RP.rd(p); order = ['within-array-like', 'MIXED', 'UNRESOLVED', 'independent-array-like', 'NOT_TESTED']
    fig = plt.figure(figsize=(10, 12.5)); fig.suptitle('Same-family run pairs in one locus: one array or two? (both genomes, adjacent pairs)', fontsize=13.5, x=0.02, ha='left', y=0.985)
    gs = fig.add_gridspec(3, 2, left=0.15, right=0.92, top=0.9, bottom=0.14, hspace=0.65, wspace=0.55)
    for i, (o, lab) in enumerate([('within-array-like', 'within-array-like'), ('independent-array-like', 'independent-array-like'), ('MIXED', 'MIXED'), ('UNRESOLVED', 'UNRESOLVED'), ('NOT_TESTED', 'NOT_TESTED (run < 1.5 kb)')]):
        fig.text(0.02 + [0, 0.2, 0.43, 0.55, 0.72][i], 0.952, '\u25a0 ' + lab, color=CALLC[o] if o != 'NOT_TESTED' else '#b8b7b2', fontsize=10.5)
    classes = ['C', 'V', 'P', 'I', 'S', 'R', 'G']
    for gi, G in enumerate(('Mac', 'Gar')):
        ax = fig.add_subplot(gs[0, gi]); rows = [r for r in R if r['genome'] == G]
        cls = [c for c in classes if any(r['arch_class'] == c for r in rows)]
        for i, c in enumerate(cls):
            v = collections.Counter(r['combined_call'] for r in rows if r['arch_class'] == c); tot = sum(v.values()); x = 0
            for o in order:
                w = v.get(o, 0) / tot if tot else 0
                if w: ax.barh(i, w, left=x, color=CALLC[o], height=0.7, edgecolor='white', linewidth=1)
                if w >= 0.1: ax.text(x + w / 2, i, str(v.get(o, 0)), ha='center', va='center', fontsize=9, color='white' if o not in ('UNRESOLVED', 'NOT_TESTED') else INK)
                x += w
            ax.text(1.01, i, f'n={tot}', va='center', fontsize=9, color=MUTED, transform=ax.get_yaxis_transform())
        ax.set_yticks(range(len(cls))); ax.set_yticklabels([f'class {c}' for c in cls]); ax.invert_yaxis(); ax.set_xlim(0, 1)
        ax.set_title(f"A{gi + 1}  $\\it{{C. {'macrocephalus' if G == 'Mac' else 'gariepinus'}}}$: combined call, all pairs", loc='left', fontsize=11); ax.set_xlabel('share of pairs')
        ax = fig.add_subplot(gs[1, gi]); rows = [r for r in rows if r['combined_call'] != 'NOT_TESTED']
        for i, s in enumerate(RP.SIGS):
            v = collections.Counter(r[f'{s}_call'] for r in rows); tot = sum(v.values()); x = 0
            for o in order[:4]:
                w = v.get(o, 0) / tot if tot else 0
                if w: ax.barh(i, w, left=x, color=CALLC[o], height=0.7, edgecolor='white', linewidth=1)
                if w >= 0.1: ax.text(x + w / 2, i, str(v.get(o, 0)), ha='center', va='center', fontsize=9, color='white' if o != 'UNRESOLVED' else INK)
                x += w
        ax.set_yticks(range(5)); ax.set_yticklabels(['S1 variants', 'S2 HOR org.', 'S3 6-mers', 'S4 blocks', 'S5 profile'], fontsize=10); ax.invert_yaxis(); ax.set_xlim(0, 1)
        ax.set_title(f'B{gi + 1}  per signature, tested pairs (n={len(rows)})', loc='left', fontsize=11); ax.set_xlabel('share of tested pairs')
    ax = fig.add_subplot(gs[2, 0])
    for o in ('within-array-like', 'MIXED', 'UNRESOLVED', 'independent-array-like'):
        v = [max(1, int(r['gap_bp'])) for r in R if r['combined_call'] == o]
        if v: ax.hist(np.log10(v), bins=30, histtype='step', lw=1.8, color=CALLC[o] if o != 'UNRESOLVED' else MUTED, label=f'{o} (n={len(v)})')
    ax.set_xlabel('gap between the two runs (log10 bp)'); ax.set_ylabel('pairs'); ax.legend(fontsize=8.5, frameon=False); ax.set_title('C  gap length by combined call (tested pairs)', loc='left', fontsize=11)
    ax = fig.add_subplot(gs[2, 1]); nb = collections.Counter((r['genome'], r.get('neg_basis_summary', '')) for r in R if r['combined_call'] != 'NOT_TESTED')
    labs = [f'{g} NEG- {b or "-"}' for (g, b) in nb]; ax.barh(range(len(nb)), list(nb.values()), color='#86b6ef'); ax.set_yticks(range(len(nb))); ax.set_yticklabels(labs, fontsize=9)
    ax.set_title('D  NEG- source per tested pair\nfamily = other loci; pooled = genome', loc='left', fontsize=11); ax.set_xlabel('pairs')
    nt = sum(r['combined_call'] == 'NOT_TESTED' for r in R)
    fig.text(0.02, 0.06, f'{len(R)} adjacent same-family run pairs (level1_runs.tsv, both genomes); {nt} NOT_TESTED (a run < 1.5 kb, halves/thirds too short).\n'
             'Same call rule and signatures as the Mac_SAT00307 page; genome-wide S4 uses the central 20 kb of each piece (Mac_SAT00307 page: up to 150 kb).\n'
             'Mac class P pairs are mostly MacSat03 loci (many runs per locus). NEG- = other loci of the same family, so within-array-like means\n'
             '"no more different than two halves of one run", not proof of one array. runpair_figures.py, 2026-11-23.', fontsize=9, color=MUTED, va='top')
    pdf.savefig(fig); fig.savefig(png, dpi=450); plt.close(fig)
    return True


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('lane'); ap.add_argument('--locus', default='Mac_SAT00307'); a = ap.parse_args()
    J = json.load(open(os.path.join(a.lane, 'RESULTS', f'detail_{a.locus}.json')))
    pp = os.path.join(a.lane, 'RESULTS', 'pooled_NEG_Mac.json'); pool = json.load(open(pp)) if os.path.exists(pp) else None
    if pool: pool = {k: [x for x in v if x == x] for k, v in pool.items()}
    out = os.path.join(a.lane, 'RESULTS', 'FIGURES_runpair_concordance_2026-11-23.pdf'); pdir = os.path.join(a.lane, 'RESULTS', 'png'); os.makedirs(pdir, exist_ok=True)
    with PdfPages(out) as pdf:
        page1(pdf, os.path.join(pdir, 'p1_Mac_SAT00307_signatures.png'), J, pool)
        hp = page2(pdf, os.path.join(pdir, 'p2_Mac_SAT00307_structure.png'), J, a.lane, a.locus)
        page3(pdf, os.path.join(pdir, 'p3_genome_summary.png'), a.lane)
    with open(os.path.join(a.lane, 'RESULTS', f'simple_tracts_{a.locus}.tsv'), 'w') as fh:
        fh.write('start0\tbp\ttract\n'); [fh.write(f'{p}\t{l}\t{k}\n') for p, l, k in hp]
    print('wrote', out)


if __name__ == '__main__':
    main()
