"""p1_figure.py (2026-11-17, pattern 1 'hidden multiples', step 7): summary figure, drawn only from the tables of
P1_hidden_multiples/ (scan_raw, null_raw, sweep_T_MULT, slot_pairs, category_bp, pipeline_origin).
A  best adjacent sub-unit identity (max over n) of the real complex class consensuses and of the two nulls, with T_MULT
B  sweep of T_MULT: units called, expected false share of the calls (dinucleotide null), share supported by the array's own lag scan
C  slot pairs: slot specificity in the copies against the identity of the two sub-unit consensuses, with F_SLOT
D  confident bp per category and genome (classes called multiples), by monomer status
E  where the multiple unit came from in the pipeline (confident bp)
Output: hidden_multiples_summary.png (450 dpi) / .pdf
usage: p1_figure.py"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_common as c
from satutils import plot as sp
plt = sp.setup(); P = sp.PALETTE; TM = 0.80; FS = 0.5
fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.03, 0.965, 'Hidden multiples: units that are n x a shorter period', fontsize=15, fontweight='bold')
fig.text(0.03, 0.94, 'Supported class consensuses of the de novo build (denovo_final_2026-11-17), both genomes. Complex classes only; simple repeats are defined by their motif.', fontsize=7.5)
# A
ax = fig.add_axes([0.06, 0.57, 0.26, 0.31]); bins = np.linspace(0.3, 1.0, 36)
for gi, G in enumerate(('Gar', 'Mac')):
    real = [max(float(r[f'A{n}']) for n in c.NS if r[f'A{n}'] != 'NA') for r in csv.DictReader(open(f'{c.OUT}/scan_raw_{G}.tsv'), delimiter='\t') if r['sequence_type'] == 'complex' and r['A2'] != 'NA']
    nul = collections.defaultdict(dict)
    for r in csv.DictReader(open(f'{c.OUT}/null_raw_{G}.tsv'), delimiter='\t'):
        if r['sequence_type'] == 'complex': k = (r['null'], r['class'], r['replicate']); nul[k[0]][k[1:]] = max(nul[k[0]].get(k[1:], 0), float(r['A']))
    for v, lab, col, ls in ((real, f'{G} class consensuses (n = {len(real):,})', P[gi], '-'), (list(nul['shuffle2'].values()), f'{G} dinucleotide shuffle', P[gi], '--'), (list(nul['shuffle1'].values()), f'{G} base shuffle', P[gi], ':')):
        h, _ = np.histogram(v, bins); ax.plot((bins[:-1] + bins[1:]) / 2, h / len(v), ls, color=col, lw=1.2, label=lab)
ax.axvline(TM, color='black', lw=0.8); ax.text(TM + 0.005, ax.get_ylim()[1] * 0.45, f'T_MULT {TM}', fontsize=6.5); ax.legend(fontsize=5.5, frameon=False, loc='upper right')
ax.set_xlabel('X AXIS = BEST ADJACENT SUB-UNIT IDENTITY (max over n = 2..8)', fontsize=6.5, fontweight='bold'); ax.set_ylabel('Y AXIS = SHARE OF SEQUENCES', fontsize=6.5, fontweight='bold'); ax.set_title('A  real units against two nulls', loc='left', fontsize=9, fontweight='bold')
# B
ax = fig.add_axes([0.40, 0.57, 0.24, 0.31]); ax2 = ax.twinx(); sw = list(csv.DictReader(open(f'{c.OUT}/sweep_T_MULT.tsv'), delimiter='\t'))
for gi, G in enumerate(('Gar', 'Mac')):
    r = [x for x in sw if x['genome'] == G]; t = [float(x['T_MULT']) for x in r]
    ax.plot(t, [int(x['units_called_without_null_cap']) for x in r], '-o', ms=3, color=P[gi], label=f'{G} units called (left axis)')
    ax2.plot(t, [float(x['null_shuffle2_called_share_without_cap']) * int(x['complex_classes']) / max(1, int(x['units_called_without_null_cap'])) for x in r], '--s', ms=3, color=P[gi], label=f'{G} expected false share of calls (right axis)')
    ax2.plot(t, [float(x['lag_share']) for x in r], ':^', ms=3, color=P[gi], label=f'{G} share with the sub-unit period in the array lag scan (right axis)')
ax.axvline(TM, color='black', lw=0.8); ax.set_xlabel('X AXIS = T_MULT (threshold on adjacent sub-unit identity)', fontsize=6.5, fontweight='bold'); ax.set_ylabel('Y AXIS (left) = UNITS CALLED n x p', fontsize=6.5, fontweight='bold')
ax2.set_ylabel('Y AXIS (right) = SHARE', fontsize=6.5, fontweight='bold'); ax2.set_ylim(0, 1.05); ax2.spines['right'].set_visible(True)
h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels(); ax.legend(h1 + h2, l1 + l2, fontsize=5, frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.17), ncol=1)
ax.set_title('B  sweep of T_MULT with two discriminators', loc='left', fontsize=9, fontweight='bold')
# C
ax = fig.add_axes([0.73, 0.57, 0.24, 0.31])
for gi, G in enumerate(('Gar', 'Mac')):
    x = []; y = []
    for r in csv.DictReader(open(f'{c.OUT}/slot_pairs_{G}.tsv'), delimiter='\t'):
        if int(r['copies_tested']) >= 20: x.append(float(r['consensus_identity'])); y.append(max(0, float(r['share_i_nearer_own']) + float(r['share_j_nearer_own']) - 1))
    ax.scatter(x, y, s=3, color=P[gi], alpha=0.35, lw=0, label=f'{G} slot pairs (n = {len(x):,})', rasterized=True)
ax.axhline(FS, color='black', lw=0.8); ax.text(0.505, FS + 0.02, f'F_SLOT {FS}: above = sub-units kept distinct by the copies', fontsize=6)
ax.set_xlim(0.5, 1.005); ax.set_xlabel('X AXIS = IDENTITY OF THE TWO SUB-UNIT CONSENSUSES', fontsize=6.5, fontweight='bold'); ax.set_ylabel('Y AXIS = SLOT SPECIFICITY IN THE COPIES', fontsize=6.5, fontweight='bold')
ax.legend(fontsize=5.5, frameon=True, framealpha=0.9, loc='lower left'); ax.set_title('C  plain multiple or higher-order unit', loc='left', fontsize=9, fontweight='bold')
# D
ax = fig.add_axes([0.17, 0.09, 0.30, 0.30]); cb = [r for r in csv.DictReader(open(f'{c.OUT}/category_bp.tsv'), delimiter='\t') if r['level'] == 'class' and r['monomer_status_or_action'] != 'NA']
cats = ['plain multiple', 'higher-order unit', 'nested higher-order unit']; ms = ['known monomer family', 'no monomer-level family']; y = 0; yt = []; yl = []
for G in ('Gar', 'Mac'):
    for ct in cats:
        left = 0
        for mi, m in enumerate(ms):
            v = sum(int(r['confident_bp']) for r in cb if r['genome'] == G and r['category'] == ct and r['monomer_status_or_action'] == m) / 1e6; nn = sum(int(r['n_items']) for r in cb if r['genome'] == G and r['category'] == ct and r['monomer_status_or_action'] == m)
            ax.barh(y, v, left=left, color=P[2 + mi], label=m if y == 0 else None)
            if v > 0.04: ax.text(left + v / 2, y, f'{v:.2f} Mb\n{nn} classes', ha='center', va='center', fontsize=5, color='white')
            left += v
        yt.append(y); yl.append(f'{G}  {ct}'); y += 1
    y += 0.5
ax.set_yticks(yt); ax.set_yticklabels(yl, fontsize=6.5); ax.invert_yaxis(); ax.legend(fontsize=6, frameon=False, loc='lower right', title='sub-units match', title_fontsize=6)
ax.set_xlabel('X AXIS = CONFIDENT bp IN CLASSES CALLED MULTIPLES (Mb)', fontsize=6.5, fontweight='bold'); ax.set_title('D  bp per category', loc='left', fontsize=9, fontweight='bold')
# E
ax = fig.add_axes([0.66, 0.09, 0.31, 0.30]); po = list(csv.DictReader(open(f'{c.OUT}/pipeline_origin.tsv'), delimiter='\t')); org = []
for r in po:
    if r['origin_of_the_multiple_unit'] not in org: org.append(r['origin_of_the_multiple_unit'])
org.sort(key=lambda o: -sum(int(r['confident_bp']) for r in po if r['origin_of_the_multiple_unit'] == o))
for gi, G in enumerate(('Gar', 'Mac')):
    v = [sum(int(r['confident_bp']) for r in po if r['genome'] == G and r['origin_of_the_multiple_unit'] == o) / 1e6 for o in org]
    ax.barh(np.arange(len(org)) + (gi - 0.5) * 0.38, v, height=0.36, color=P[gi], label=G)
import textwrap
ax.set_yticks(range(len(org))); ax.set_yticklabels(['\n'.join(textwrap.wrap(o, 44)) for o in org], fontsize=5.3); ax.invert_yaxis(); ax.legend(fontsize=6, frameon=False, loc='lower right')
ax.set_xlabel('X AXIS = CONFIDENT bp (Mb)', fontsize=6.5, fontweight='bold'); ax.set_title('E  where the multiple unit arises', loc='left', fontsize=9, fontweight='bold')
sp.provenance(fig, 'p1_figure.py 2026-11-17 | tables in patterns_2026-11-17/P1_hidden_multiples: scan_raw, null_raw, sweep_T_MULT, slot_pairs, category_bp, pipeline_origin | definitions denovo_final_2026-11-17')
fig.savefig(f'{c.OUT}/hidden_multiples_summary.png', dpi=450); fig.savefig(f'{c.OUT}/hidden_multiples_summary.pdf', dpi=300); print('figure written')
