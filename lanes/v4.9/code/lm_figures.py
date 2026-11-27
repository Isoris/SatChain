"""lm_figures.py (2026-11-21, preproduction audit G2): two figures for large_monomers/ (canvas 10 x 9.5 in, ticks 10 pt, labels 11, titles 12, 450 dpi).
LM_FIG1_validation: per array (grouped by stratum) confidently explained share, step-56 runs, median tile identity for v4.8 / v4.9 / frozen step 03.
LM_FIG2_containment: detector seeds by outcome of the containment rule per genome, lag identity at seed vs class length of the suppressed seeds,
and the v4.9 confidently tiled share of their stretches per audit class. usage: lm_figures.py (no arguments)"""
import csv, collections
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
LM = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/run/preproduction_audit_2026-11-21/large_monomers'; TAB = chr(9)
plt.rcParams.update({'font.size': 10, 'axes.labelsize': 11, 'axes.titlesize': 12, 'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 10, 'font.family': 'DejaVu Sans'})
VC = {'v4.8': ('#2E8B57', 'o', 'v4.8 (tiles of record)'), 'v4.9': ('#B22222', 's', 'v4.9 (tiles of record)'), 'frozen': ('#1F4E79', 'D', 'frozen step 03')}


def fig1():
    R = list(csv.DictReader(open(f'{LM}/LARGE_MONOMER_VALIDATION.tsv'), delimiter=TAB))
    F = {(r['genome'], r['array_id']): r for r in csv.DictReader(open(f'{LM}/VALIDATION_FLAGS.tsv'), delimiter=TAB)}
    arrays = []
    for r in R:
        k = (r['stratum'], r['genome'], r['array_id'])
        if k not in arrays: arrays.append(k)
    arrays.sort()
    y = {k: i for i, k in enumerate(arrays)}
    fig, ax = plt.subplots(1, 3, figsize=(10, 9.5), sharey=True, gridspec_kw=dict(wspace=0.12))
    for r in R:
        k = (r['stratum'], r['genome'], r['array_id']); c, m, _ = VC[r['version']]; yy = y[k] + {'v4.8': -0.22, 'v4.9': 0, 'frozen': 0.22}[r['version']]
        ax[0].plot(100 * float(r['confident_share']), yy, m, color=c, ms=4.5, mfc=c if r['version'] != 'v4.8' else 'none')
        if r['runs'] != 'NA': ax[1].plot(int(r['runs']), yy, m, color=c, ms=4.5, mfc=c if r['version'] != 'v4.8' else 'none')
        ax[2].plot(float(r['identity_bp_weighted']), yy, m, color=c, ms=4.5, mfc=c if r['version'] != 'v4.8' else 'none')
    labs = []
    for s, G, a in arrays:
        f = F[(G, a)]; fam = f['family_v49'].replace('new:', 'new ')
        labs.append(f"{a} {fam[:14]}")
    ax[0].set_yticks(range(len(arrays))); ax[0].set_yticklabels(labs)
    for t, (s, G, a) in zip(ax[0].get_yticklabels(), arrays):
        v = F[(G, a)]['verdict']; t.set_color({'REGRESSION': '#C00000', 'IMPROVEMENT': '#1B7F3B', 'UNIT_CHANGE': '#C86400'}.get(v, 'black'))
        if v != 'PASS': t.set_fontweight('bold')
    SHORT = {k: v.replace('|', chr(10)) for k, v in {'S01': 'correct|~200-bp unit', 'S02': 'hidden|multiple', 'S03': 'unsplit|control', 'S04': 'RTE-|associated', 'S05': '5S-|associated', 'S06': 'hetero-|geneous', 'S07': 'indel /|length var.', 'S08': 'boundary|copies', 'S09': '(AC)n /|(AG)n', 'S10': 'seeds|suppressed'}.items()}
    prev = None; SL = {}
    for r in R: SL[r['stratum']] = r['stratum_label']
    for i, (s, G, a) in enumerate(arrays):
        if s != prev:
            for x in ax: x.axhline(i - 0.5, color='#999999', lw=0.6)
            ax[2].text(1.03, i - 0.4, SHORT.get(s, SL[s]), transform=ax[2].get_yaxis_transform(), fontsize=9, va='top', ha='left', color='#333333')
            prev = s
    ax[0].set_ylim(len(arrays) - 0.5, -0.5)
    ax[0].set_xlabel('Confidently explained share' + chr(10) + 'of the array (%, tiles >= 80 %)'); ax[0].set_title('A  Coverage', loc='left')
    ax[1].set_xlabel('Step-56 runs' + chr(10) + '(posterior 0.95)'); ax[1].set_title('B  Continuity', loc='left'); ax[1].set_xscale('symlog', linthresh=10)
    ax[2].set_xlabel('Tile identity to class' + chr(10) + 'consensus (%, bp-weighted)'); ax[2].set_title('C  Identity', loc='left')
    for x in ax: x.grid(axis='x', color='#DDDDDD', lw=0.5); x.set_axisbelow(True)
    h = [Line2D([], [], marker=VC[v][1], color=VC[v][0], ls='', mfc=VC[v][0] if v != 'v4.8' else 'none', label=VC[v][2]) for v in VC]
    h += [Patch(color='#C00000', label='array name red: regression (frozen worse than v4.8 and v4.9)'), Patch(color='#1B7F3B', label='array name green: improvement (better than both)'), Patch(color='#C86400', label='array name orange: dominant unit differs from v4.8 and v4.9'),
          Patch(color='black', label='array name black: pass')]
    fig.legend(handles=h, loc='lower center', ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.suptitle('Frozen step 03 vs v4.8 and v4.9 on 48 stratified arrays (same step-56 HMM, evidence continuity)', fontsize=12, y=0.995)
    fig.subplots_adjust(left=0.29, right=0.885, top=0.95, bottom=0.185)
    for ext in ('png', 'pdf'): fig.savefig(f'{LM}/LM_FIG1_validation.{ext}', dpi=450)
    plt.close(fig)


def fig2():
    R = list(csv.DictReader(open(f'{LM}/CONTAINMENT_AUDIT.tsv'), delimiter=TAB))
    OC = [('matched_existing_class', 'matched an existing class (not added)', '#BBBBBB'), ('added_D_class', 'added as a D class', '#4E79A7')]
    CL = [('a1', 'a1 redundant: class reduced to the seed length', '#9C755F'), ('a2', 'a2 part of a longer unit (long period better)', '#D4A373'),
          ('b1', 'b1 nested short repeat, class not split', '#E15759'), ('b2', 'b2 nested short repeat, split to another length', '#F28E2B'),
          ('b3', 'b3 equal signal, partial-array stretch', '#EDC948'), ('c', 'c unclear (weak periodic signal)', '#76B7B2')]
    fig = plt.figure(figsize=(10, 9.5)); gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.5], hspace=0.38, wspace=0.28)
    a0 = fig.add_subplot(gs[0, 0])
    NS = {}
    for j, G in enumerate(('Gar', 'Mac')):
        left = 0
        for k, lab, col in OC:
            n = sum(1 for r in R if r['genome'] == G and r['outcome'] == k); a0.barh(j, n, left=left, color=col); left += n
        for k, lab, col in CL:
            n = sum(1 for r in R if r['genome'] == G and r['outcome'] == 'suppressed_by_containment' and r['audit_class'] == k); a0.barh(j, n, left=left, color=col, hatch='//' if k.startswith('b') else None, edgecolor='white', lw=0.3)
            left += n
        ns = sum(1 for r in R if r['genome'] == G and r['outcome'] == 'suppressed_by_containment')
        NS[G] = (left, ns)
    a0.set_yticks([0, 1]); a0.set_yticklabels([f'{G}' + chr(10) + f'{NS[G][0]:,} seeds' + chr(10) + f'{NS[G][1]:,} suppressed' for G in ('Gar', 'Mac')]); a0.set_xlim(0, 4800)
    a0.set_xlabel('Detector seeds (rule replayed on the v4.9' + chr(10) + 'library before the split step)'); a0.set_title('A  Outcome of each detector seed', loc='left')
    a0.legend(handles=[Patch(color=c, label=l) for _, l, c in OC] + [Patch(facecolor=c, hatch='//' if k.startswith('b') else None, edgecolor='white', label=l) for k, l, c in CL],
              loc='center left', bbox_to_anchor=(1.03, 0.5), ncol=1, frameon=False, fontsize=9.5)
    a1 = fig.add_subplot(gs[1, 0]); S = [r for r in R if r['outcome'] == 'suppressed_by_containment' and r['lagid_class_bp'] and r['lagid_seed_bp']]
    for k, lab, col in CL:
        X = [r for r in S if r['audit_class'] == k]
        a1.scatter([float(r['lagid_class_bp']) for r in X], [float(r['lagid_seed_bp']) for r in X], s=7, color=col, alpha=0.7, lw=0, label=k)
    a1.plot([0, 1], [0, 1], color='#555555', lw=0.8, ls='--'); a1.text(0.62, 0.55, 'equal signal', rotation=38, fontsize=9, color='#555555')
    a1.set_xlim(0, 1); a1.set_ylim(0.2, 1)
    a1.set_xlabel('Lag identity at the containing-class length'); a1.set_ylabel('Lag identity at the seed length')
    a1.set_title('B  Which period fits the seed stretch', loc='left'); a1.legend(title='audit class', fontsize=9, markerscale=2.5, loc='lower right')
    a2 = fig.add_subplot(gs[1, 1]); data = []; labs = []; cols = []
    for k, lab, col in CL:
        v = [float(r['v49_confident_fraction_of_stretch']) * 100 for r in R if r.get('audit_class') == k and r.get('v49_confident_fraction_of_stretch')]
        if len(v) > 1: data.append(v); labs.append(f'{k}\nn={len(v)}'); cols.append(col)
    vp = a2.violinplot(data, showmedians=True, widths=0.8)
    for b, c in zip(vp['bodies'], cols): b.set_facecolor(c); b.set_alpha(0.75)
    for p in ('cmedians', 'cmins', 'cmaxes', 'cbars'): vp[p].set_color('#333333'); vp[p].set_linewidth(0.8)
    a2.set_xticks(range(1, len(labs) + 1)); a2.set_xticklabels(labs); a2.set_ylabel('Seed stretch confidently tiled in v4.9 (%)')
    a2.axhline(50, color='#999999', lw=0.6, ls=':'); a2.set_title('C  Stretch explained anyway?', loc='left')
    fig.suptitle('Containment rule (seed >= 90 % inside a class >= 1.7 x longer): genome-wide audit', fontsize=12, y=0.99)
    fig.subplots_adjust(left=0.16, right=0.97, top=0.93, bottom=0.08)
    for ext in ('png', 'pdf'): fig.savefig(f'{LM}/LM_FIG2_containment.{ext}', dpi=450)
    plt.close(fig)


if __name__ == '__main__':
    import sys
    if 'fig2' in sys.argv or len(sys.argv) == 1 and False: fig2()
    else: fig1(); fig2()
