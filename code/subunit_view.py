"""subunit_view.py (2026-11-17, exploratory annotation): a family whose unit is made of NSUB sub-units (higher-order repeat) is cut into
its sub-units and looked at again (author, MacSat168: 641-bp unit = 3 sub-units of ~214 bp).
1. Sub-unit starts on the family representative: the first sub-unit (unit length / NSUB) is searched again downstream (edlib infix).
2. Sub-units 2..NSUB of the representative are aligned to sub-unit 1 (edlib NW), so every position of the unit gets a sub-unit column.
3. Every copy (complete, step-03 identity >= MINID; projected onto the representative as in denovo_final.py) gives NSUB rows, one per
   SLOT (1 = first sub-unit of the unit, 2 = second, ...), in the common sub-unit coordinates.
4. Redone on the sub-units: what separates the slots (consensus per slot, identity between slots), which positions vary inside a slot,
   where the positions that separate the variants of the whole unit (family_array_view.py) fall, GC along the sub-unit, and new
   (private) changes per position: rare (< 5 %) inside the same slot and variant.
Outputs exploratory_context_2026-11-17/array_view/<family>_subunits.pdf (3 pages) / _subunits_p1.png, <family>_subunit_positions.tsv,
<family>_subunit_rows.tsv
usage: subunit_view.py <G> <family> <NSUB> [MINID=80]   (run family_array_view.py first: it writes the variant of every copy)"""
import sys, os, csv, collections
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
G, F, NSUB = sys.argv[1], sys.argv[2], int(sys.argv[3]); MINID = float(sys.argv[4]) if len(sys.argv) > 4 else 80.0
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = f'{R}/denovo_final_2026-11-17/{G}'; OUT = f'{R}/exploratory_context_2026-11-17/array_view'
fam = next(r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t') if r['family'] == F)
ref = next(r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t') if r['array_id'] + '|' + r['monomer_class'] == fam['representative']); L = len(ref)
# 1. sub-unit starts
p = L // NSUB; starts = [0]
for k in range(1, NSUB):
    lo = max(0, k * p - p // 3); a = edlib.align(ref[:p // 2], ref[lo:lo + p // 2 + 2 * (p // 3)], mode='HW', task='locations'); starts.append(lo + a['locations'][0][0])
bounds = starts + [L]; seg = [ref[bounds[k]:bounds[k + 1]] for k in range(NSUB)]; L0 = len(seg[0])
# 2. unit position -> (slot, sub-unit column)
colmap = np.full((L, 2), -1, int)
for k in range(NSUB):
    if k == 0:
        for i in range(L0): colmap[i] = (0, i)
        continue
    cig = edlib.align(seg[k], seg[0], mode='NW', task='path')['cigar']; i = j = 0; num = ''
    for ch in cig:
        if ch.isdigit(): num += ch; continue
        n_ = int(num); num = ''
        if ch in '=X':
            for _ in range(n_): colmap[bounds[k] + i] = (k, j); i += 1; j += 1
        elif ch == 'I': i += n_
        elif ch == 'D': j += n_
ident = [[round(100 * (1 - edlib.align(seg[a], seg[b], mode='NW')['editDistance'] / max(len(seg[a]), len(seg[b]))), 1) for b in range(NSUB)] for a in range(NSUB)]
# 3. copies -> sub-unit rows
cls = {(r['array_id'], r['monomer_class']) for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t') if r['family'] == F}; arrs = {a for a, _ in cls}
var = {(r['chrom'], r['start0']): r['variant'] for r in csv.DictReader(open(f'{OUT}/{F}_copies_in_order.tsv'), delimiter='\t')}
cop = []
for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: h.index(x) for x in ('array_id', 'monomer_class', 'chrom', 'genomic_start_0based', 'best_alignment_identity', 'complete_or_truncated', 'sequence')}
        for r in rd:
            if r[I['array_id']] not in arrs or (r[I['array_id']], r[I['monomer_class']]) not in cls or r[I['complete_or_truncated']] != 'complete': continue
            try:
                if float(r[I['best_alignment_identity']]) < MINID: continue
            except ValueError: continue
            cop.append((r[I['array_id']], int(r[I['genomic_start_0based']]), r[I['chrom']], r[I['sequence']].upper()))
cop.sort(); n = len(cop); M = np.array([df.project(ref, c[3]) for c in cop])
S = np.full((n * NSUB, L0), 4, np.int8); slot = np.repeat(np.arange(NSUB), n).reshape(NSUB, n).T.ravel(); vrow = []
for i in range(n):
    for k in range(NSUB): vrow.append(var.get((cop[i][2], str(cop[i][1])), '-'))
for q in range(L):
    k, j = colmap[q]
    if k >= 0: S[np.arange(n) * NSUB + k, j] = M[:, q]
vrow = np.array(vrow); BS = 'ACGT'
cons_all = np.array([np.bincount(c[c < 4], minlength=4).argmax() if (c < 4).any() else 4 for c in S.T])
cons_s = np.array([[np.bincount(c[c < 4], minlength=4).argmax() if (c < 4).any() else 4 for c in S[slot == k].T] for k in range(NSUB)])
slotdiff = np.array([len(set(cons_s[:, j][cons_s[:, j] < 4].tolist())) > 1 for j in range(L0)])
# positions that separate the unit-level variants, in sub-unit coordinates
mainv = [v for v, c in collections.Counter(vrow).most_common() if '|' not in v and v not in ('-', 'minor')]
vsep = np.zeros((NSUB, L0), bool)
for k in range(NSUB):
    cv = []
    for v in mainv:
        X = S[(slot == k) & (vrow == v)]
        if len(X) >= 5: cv.append(np.array([np.bincount(c, minlength=5).argmax() for c in X.T]))
    if len(cv) > 1:
        cv = np.array(cv); vsep[k] = [(len(set(cv[:, j].tolist())) > 1) and (cv[:, j] < 4).all() for j in range(L0)]
# private changes per slot and position: rare inside the same slot + variant
priv = np.zeros((NSUB, L0)); read = np.zeros((NSUB, L0)); pt = collections.Counter(); opp = collections.Counter()
for k in range(NSUB):
    for v in mainv:
        X = S[(slot == k) & (vrow == v)]
        if len(X) < 20: continue
        for j in range(L0):
            col = X[:, j]; ok = col < 4
            if ok.sum() < 20: continue
            cnt = np.bincount(col[ok], minlength=4); c = int(cnt.argmax())
            if cnt[c] < 0.7 * ok.sum(): continue
            read[k, j] += ok.sum(); opp[BS[c]] += ok.sum()
            for b in range(4):
                if b != c and 0 < cnt[b] < 0.05 * ok.sum(): priv[k, j] += cnt[b]; pt[(BS[c], BS[b])] += cnt[b]
rate = np.where(read > 0, 1000 * priv / np.maximum(read, 1), np.nan)
second = np.array([[np.sort(np.bincount(S[slot == k][:, j][S[slot == k][:, j] < 4], minlength=4))[-2] / max(1, (S[slot == k][:, j] < 4).sum()) for j in range(L0)] for k in range(NSUB)])
with open(f'{OUT}/{F}_subunit_positions.tsv', 'w', newline='\n') as fh:
    fh.write('subunit_position_1based\t' + '\t'.join(f'slot{k + 1}_consensus\tslot{k + 1}_second_base_share\tslot{k + 1}_new_changes_per_1000\tslot{k + 1}_separates_variants' for k in range(NSUB)) + '\tslots_differ\n')
    for j in range(L0):
        fh.write(f'{j + 1}\t' + '\t'.join(f"{(BS + '-')[cons_s[k, j]]}\t{second[k, j]:.3f}\t{'NA' if rate[k, j] != rate[k, j] else format(rate[k, j], '.2f')}\t{int(vsep[k, j])}" for k in range(NSUB)) + f'\t{int(slotdiff[j])}\n')
with open(f'{OUT}/{F}_subunit_rows.tsv', 'w', newline='\n') as fh:
    fh.write('unit_order\tchrom\tunit_start0\tslot\tvariant_of_unit\tdifferences_from_slot_consensus\n')
    for i in range(n):
        for k in range(NSUB):
            r_ = S[i * NSUB + k]; fh.write(f'{i + 1}\t{cop[i][2]}\t{cop[i][1]}\t{k + 1}\t{vrow[i * NSUB + k]}\t{int(((r_ != cons_s[k]) & (r_ < 4) & (cons_s[k] < 4)).sum())}\n')
print(f'{F}: unit {L} bp; sub-unit starts (1-based) {[s + 1 for s in starts]}, lengths {[len(s) for s in seg]}; {n} units -> {n * NSUB} sub-unit rows; sub-unit coordinate {L0} columns')
print('  identity between the sub-units of the representative (%):', ident)
print(f'  positions where the slot consensuses differ: {int(slotdiff.sum())} of {L0}; identical in all slots: {int((~slotdiff).sum())}')
for k in range(NSUB):
    g = cons_s[k]; g = g[g < 4]
    print(f'  slot {k + 1}: GC {100 * np.isin(g, (1, 2)).mean():.1f} %; positions with a second base >= 10 %: {int((second[k] >= 0.10).sum())}; positions separating the unit variants: {int(vsep[k].sum())}; new changes per 1,000 copies and position: {np.nansum(priv[k]) / max(1, np.nansum(read[k])) * 1000:.2f}')
tot = sum(pt.values()); gc2at = sum(v for (a, b), v in pt.items() if a in 'GC' and b in 'AT') / max(1, opp['G'] + opp['C']); at2gc = sum(v for (a, b), v in pt.items() if a in 'AT' and b in 'GC') / max(1, opp['A'] + opp['T'])
print(f'  new changes: {tot}; GC>AT {1000 * gc2at:.2f} vs AT>GC {1000 * at2gc:.2f} per 1,000 bases (ratio {gc2at / max(1e-12, at2gc):.2f}); most frequent: ' + ', '.join(f'{a}>{b} {v}' for (a, b), v in pt.most_common(4)))
w = 30; gcp = [[100 * np.isin(cons_s[k][max(0, j - w // 2):j + w // 2], (1, 2)).mean() for j in range(L0)] for k in range(NSUB)]
print('  GC profile correlation between slots:', [round(float(np.corrcoef(gcp[a], gcp[b])[0, 1]), 2) for a in range(NSUB) for b in range(a + 1, NSUB)])
# ---------------- figure
sys.path.insert(0, r'F:\data\SatChain\figures\paper_figures\code')
import satellite_style as ST
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42})
NUC = [ST.NUC[c] for c in 'ACGT'] + ['#FFFFFF', '#E9EBEE']; SC = ['#4E79A7', '#F28E2B', '#59A14F', '#B07AA1', '#E15759', '#76B7B2']; VC = ['#3B3B3B', '#EDC948', '#9C755F', '#FF9DA7', '#8CD17D', '#BAB0AC', '#76B7B2', '#B07AA1', '#E15759', '#4E79A7', '#F28E2B', '#59A14F']
prov = f'{G}; copies: step 03 (complete, identity >= {MINID:.0f}); definitions denovo_final_2026-11-17; code/subunit_view.py, 2026-11-17.'
x = np.arange(1, L0 + 1)
def bars(fig, rect, vals, title, cols, names):
    u = sorted(set(vals), key=lambda v: (isinstance(v, str) and '|' in v, v)); ui = {v: i for i, v in enumerate(u)}
    a = fig.add_axes(rect); a.imshow(np.array([[ui[v]] for v in vals]), aspect='auto', interpolation='nearest', cmap=ListedColormap((cols * 6)[:max(1, len(u))]), vmin=-0.5, vmax=max(1, len(u)) - 0.5)
    a.set_xticks([]); a.set_yticks([]); a.set_title(title, fontsize=7, pad=2); return [Patch(color=(cols * 6)[ui[v]], label=f'{names} {v}') for v in u]
with PdfPages(f'{OUT}/{F}_subunits.pdf') as pdf:
    for page, (order, ttl) in enumerate(((np.lexsort((np.arange(n * NSUB), vrow, slot)), 'sub-units sorted by slot, then by the variant of their unit'), (np.arange(n * NSUB), 'sub-units in genome order (slot 1, 2, 3 of unit 1, then unit 2, ...)')), 1):
        fig = plt.figure(figsize=(11.69, 8.27)); fig.text(0.03, 0.96, f'{F} cut into its {NSUB} sub-units: {ttl}', fontsize=14, fontweight='bold', va='center')
        fig.text(0.03, 0.928, f'{n} units of {L} bp -> {n * NSUB} sub-units of ~{L0} bp; sub-unit starts at unit positions {", ".join(str(s + 1) for s in starts)}; identity between the sub-units of the representative: ' + ', '.join(f'{a + 1} vs {b + 1}: {ident[a][b]} %' for a in range(NSUB) for b in range(a + 1, NSUB)), fontsize=8, va='center')
        V = np.where((S == cons_all) & (S < 4), 5, S)[order]
        ax = fig.add_axes([0.11, 0.30, 0.86, 0.56]); ax.imshow(V, aspect='auto', interpolation='nearest', cmap=ListedColormap(NUC), vmin=0, vmax=5, extent=(0.5, L0 + 0.5, len(order) + 0.5, 0.5))
        ax.set_ylabel('Y AXIS = SUB-UNITS (one row = one sub-unit)', fontsize=8, fontweight='bold', labelpad=38); ax.tick_params(axis='x', labelbottom=False)
        h1 = bars(fig, [0.068, 0.30, 0.012, 0.56], [int(s) + 1 for s in slot[order]], 'slot', SC, 'slot'); h2 = bars(fig, [0.084, 0.30, 0.012, 0.56], list(vrow[order]), 'variant', VC, 'unit variant')
        fig.legend(handles=h1 + h2[:10], loc='upper left', bbox_to_anchor=(0.11, 0.915), ncol=13, frameon=False, fontsize=6.5, handlelength=1)
        bt = fig.add_axes([0.11, 0.10, 0.86, 0.16]); wd = 0.9 / NSUB
        for k in range(NSUB): bt.bar(x - 0.45 + wd * (k + 0.5), np.nan_to_num(rate[k]), width=wd, color=SC[k])
        bt.set_xlim(0.5, L0 + 0.5); bt.set_ylabel('new changes\nper 1,000 copies'); bt.set_xlabel(f'X AXIS = POSITION IN THE SUB-UNIT (every position, 1 to {L0})', fontsize=8, fontweight='bold')
        for j in np.where(slotdiff)[0]: bt.axvline(j + 1, ymin=0.94, ymax=1.0, color='#333333', lw=1.0)
        for s_ in ('top', 'right'): bt.spines[s_].set_visible(False)
        fig.legend(handles=[Patch(color=NUC[i], label=l) for i, l in enumerate('ACGT')] + [Patch(facecolor='#E9EBEE', edgecolor='#999999', label='same as the consensus of all sub-units'), Patch(facecolor='#FFFFFF', edgecolor='#999999', label='gap'),
                            Patch(color='#333333', label='tick: the slots differ here')] + [Patch(color=SC[k], label=f'rate in slot {k + 1}') for k in range(NSUB)], loc='lower left', bbox_to_anchor=(0.11, 0.012), ncol=11, frameon=False, fontsize=6.5, handlelength=1)
        fig.text(0.97, 0.005, prov, fontsize=5.5, color='#555555', ha='right'); pdf.savefig(fig)
        if page == 1: fig.savefig(f'{OUT}/{F}_subunits_p1.png', dpi=450)
        plt.close(fig)
    fig, ax = plt.subplots(3, 1, figsize=(11.69, 8.27), sharex=True); fig.text(0.03, 0.965, f'{F}: the {NSUB} sub-units compared position by position', fontsize=14, fontweight='bold', va='center')
    for k in range(NSUB): ax[0].plot(x, gcp[k], color=SC[k], lw=1.3, label=f'slot {k + 1}')
    ax[0].set_ylabel('GC % (30-bp window)'); ax[0].legend(frameon=False, ncol=NSUB); ax[0].set_title('GC along the sub-unit', loc='left', fontweight='bold')
    for k in range(NSUB): ax[1].bar(x - 0.45 + wd * (k + 0.5), second[k], width=wd, color=SC[k])
    ax[1].set_ylabel('share of sub-units with\nthe second most common base'); ax[1].set_title('Variation inside each slot (old, copied changes are the tall bars)', loc='left', fontweight='bold')
    ax[2].bar(x, slotdiff.astype(int), width=1.0, color='#333333', label='slots have different consensus bases')
    for k in range(NSUB): ax[2].bar(x - 0.45 + wd * (k + 0.5), -vsep[k].astype(int), width=wd, color=SC[k])
    ax[2].set_yticks([-1, 0, 1]); ax[2].set_yticklabels(['separates unit\nvariants (by slot)', '', 'slots differ']); ax[2].set_xlabel(f'X AXIS = POSITION IN THE SUB-UNIT (1 to {L0})', fontsize=8, fontweight='bold'); ax[2].set_xlim(0.5, L0 + 0.5)
    ax[2].set_title('Fixed differences between slots (up) and positions that separate the variants of the whole unit (down, coloured by slot)', loc='left', fontweight='bold')
    for a in ax:
        for s_ in ('top', 'right'): a.spines[s_].set_visible(False)
    fig.text(0.97, 0.005, prov, fontsize=5.5, color='#555555', ha='right'); fig.tight_layout(rect=(0, 0.02, 1, 0.95)); pdf.savefig(fig); fig.savefig(f'{OUT}/{F}_subunits_p3.png', dpi=450); plt.close(fig)
print('figure written')
