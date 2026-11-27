"""family_array_view.py (2026-11-17, exploratory annotation): one family, every copy, every position, in GENOME ORDER.
For the author's close look at MacSat168 (one array, two or more versions of the monomer mixed in it).
  top     all copies of the family's classes (complete, step-03 identity >= MINID), rows in genome order (array by array, 5' to 3'),
          all positions of the monomer (columns = position on the family representative). A cell is grey where the copy has the family
          consensus base and coloured by its base where it differs, so old copied changes show as coloured vertical runs and new
          private changes as single dots.
  left    variant of each copy (nearest variant consensus on the linked positions of copy_variants.py; X|Y = left part X, right part Y)
  bottom  per position: private changes per 1,000 copies (mutation_rates.py), bar coloured by the family base (A or T / G or C); ticks =
          linked positions
Outputs exploratory_context_2026-11-17/array_view/<family>_array_view.pdf / .png (450 dpi), <family>_copies_in_order.tsv
usage: family_array_view.py <G> <family> [MINID=80]"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
G, F = sys.argv[1:3]; MINID = float(sys.argv[3]) if len(sys.argv) > 3 else 80.0
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = f'{R}/denovo_final_2026-11-17/{G}'; OUT = f'{R}/exploratory_context_2026-11-17/array_view'; os.makedirs(OUT, exist_ok=True)
fam = next(r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t') if r['family'] == F)
ref = next(r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t') if r['array_id'] + '|' + r['monomer_class'] == fam['representative']); L = len(ref)
cls = {(r['array_id'], r['monomer_class']) for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t') if r['family'] == F}
arrs = {a for a, _ in cls}; cop = []
for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: h.index(x) for x in ('array_id', 'monomer_class', 'chrom', 'genomic_start_0based', 'strand', 'best_alignment_identity', 'complete_or_truncated', 'sequence')}
        for r in rd:
            if r[I['array_id']] not in arrs: continue
            infam = (r[I['array_id']], r[I['monomer_class']]) in cls
            try: idn = float(r[I['best_alignment_identity']])
            except ValueError: idn = 0.0
            cop.append((r[I['array_id']], int(r[I['genomic_start_0based']]), r[I['chrom']], r[I['strand']], r[I['monomer_class']], idn, infam and r[I['complete_or_truncated']] == 'complete' and idn >= MINID, r[I['sequence']].upper()))
cop.sort(); use = [c for c in cop if c[6]]
M = np.array([df.project(ref, c[7]) for c in use]); n = len(use)
cons = np.array([np.bincount(c[c < 4], minlength=4).argmax() if (c < 4).any() else 4 for c in M.T])
# variants: consensus of each variant from the sampled copies, on the linked positions of the family's letters
vlab = {(r['chrom'], r['start0']): r['variant'].split('.')[-1] for r in csv.DictReader(open(f'{D}/copy_variants.tsv'), delimiter='\t') if r['family'] == F}
samp = {(r['chrom'], r['start0']): r['sequence'] for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t') if r['family'] == F}
byv = collections.defaultdict(list)
for k, v in vlab.items():
    if '|' not in v and v != 'minor' and k in samp: byv[v].append(df.project(ref, samp[k]))
vs = sorted(byv); var = ['-'] * n; keep = []
if len(vs) >= 2:
    VC = np.array([[np.bincount(c, minlength=5).argmax() for c in np.array(byv[v]).T] for v in vs])
    keep = [j for j in range(L) if len(set(VC[:, j].tolist())) > 1 and (VC[:, j] < 4).all()]
    Kc = VC[:, keep]
    for i in range(n):
        row = M[i, keep]; okc = row < 4; mm = ((Kc != row) & okc).astype(int); single = mm.sum(1); x0 = int(single.argmin()); name = vs[x0]; pre = np.cumsum(mm, 1); best = None
        for j in range(2, len(keep) - 1):
            lft = pre[:, j - 1]; rgt = single - lft; x = int(lft.argmin()); y = int(rgt.argmin())
            if x == y: continue
            dxy = Kc[x] != Kc[y]
            if dxy[:j].sum() < 2 or dxy[j:].sum() < 2: continue
            t = int(lft[x] + rgt[y])
            if best is None or t < best[0]: best = (t, x, y)
        if best and single[x0] - best[0] >= 2 and best[0] <= max(1, 0.05 * len(keep)): name = f'{vs[best[1]]}|{vs[best[2]]}'
        var[i] = name
with open(f'{OUT}/{F}_copies_in_order.tsv', 'w', newline='\n') as fh:
    fh.write('order\tarray_id\tchrom\tstart0\tstrand\tmonomer_class\tidentity\tvariant\tdifferences_from_family_consensus\n')
    for i, c in enumerate(use): fh.write(f'{i + 1}\t{c[0]}\t{c[2]}\t{c[1]}\t{c[3]}\t{c[4]}\t{c[5]}\t{var[i]}\t{int(((M[i] != cons) & (M[i] < 4) & (cons < 4)).sum())}\n')
pos = {int(r['position_1based']): r for r in csv.DictReader(open(f'{R}/exploratory_context_2026-11-17/mutation_rates/positions_{G}.tsv'), delimiter='\t') if r['family'] == F}
sys.path.insert(0, r'F:\data\SatChain\figures\paper_figures\code')
import satellite_style as ST
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42})
NUC = [ST.NUC[c] for c in 'ACGT'] + ['#FFFFFF', '#E9EBEE']           # 4 = gap (white), 5 = same as family consensus (grey)
V = np.where((M == cons) & (M < 4), 5, M)
fig = plt.figure(figsize=(11.69, 8.27))
fig.text(0.03, 0.96, f'{F}: every copy, every position, in genome order', fontsize=17, fontweight='bold', va='center')
vc = collections.Counter(var); runs = sum(1 for i in range(1, n) if var[i] != var[i - 1]) + 1
fig.text(0.03, 0.925, f'{n} copies of {len(arrs)} array(s) ({use[0][2]}: {use[0][1]:,}-{use[-1][1]:,}); unit {L} bp; variants: ' + ', '.join(f'{k} {v}' for k, v in sorted(vc.items(), key=lambda x: -x[1])) + f'; {runs} blocks of consecutive copies with the same variant', fontsize=8, va='center')
y0, H = 0.30, 0.58
ax = fig.add_axes([0.10, y0, 0.86, H]); ax.imshow(V, aspect='auto', interpolation='nearest', cmap=ListedColormap(NUC), vmin=0, vmax=5, extent=(0.5, L + 0.5, n + 0.5, 0.5))
ax.set_ylabel('Y AXIS = COPIES in genome order (copy 1 = start of the array)', fontsize=8, fontweight='bold'); ax.set_xticklabels([]); ax.tick_params(axis='x', length=0)
GC12 = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#EDC948', '#76B7B2', '#9C755F', '#3B3B3B', '#FF9DA7', '#8CD17D', '#BAB0AC']
u = sorted(set(var), key=lambda v: ('|' in v, v)); ui = {v: i for i, v in enumerate(u)}
bx = fig.add_axes([0.065, y0, 0.012, H]); bx.imshow(np.array([[ui[v]] for v in var]), aspect='auto', interpolation='nearest', cmap=ListedColormap((GC12 * 5)[:max(1, len(u))]), vmin=-0.5, vmax=max(1, len(u)) - 0.5)
bx.set_xticks([]); bx.set_yticks([]); bx.set_title('variant', fontsize=7, pad=2)
fig.legend(handles=[Patch(color=(GC12 * 5)[ui[v]], label=f'variant {v}') for v in u][:14], loc='upper left', bbox_to_anchor=(0.10, 0.905), ncol=min(14, len(u)), frameon=False, fontsize=7, handlelength=1)
bt = fig.add_axes([0.10, 0.10, 0.86, 0.17], sharex=ax); xs = np.arange(1, L + 1); rate = np.array([float(pos[j]['private_rate']) * 1000 if j in pos else 0 for j in xs])
col = ['#2C6E9B' if cons[j - 1] in (1, 2) else '#C9A227' if cons[j - 1] in (0, 3) else '#BBBBBB' for j in xs]
bt.bar(xs, rate, width=1.0, color=col); bt.set_xlim(0.5, L + 0.5); bt.set_ylabel('new changes\nper 1,000 copies'); bt.set_xlabel(f'X AXIS = POSITION IN THE MONOMER (every position, 1 to {L})', fontsize=8, fontweight='bold')
for j in keep: bt.axvline(j + 1, ymin=0.93, ymax=1.0, color='#8E2C48', lw=1.2)
for s_ in ('top', 'right'): bt.spines[s_].set_visible(False)
fig.legend(handles=[Patch(color=NUC[i], label=l) for i, l in enumerate(['A', 'C', 'G', 'T'])] + [Patch(facecolor='#E9EBEE', edgecolor='#999999', label='same as the family consensus'), Patch(facecolor='#FFFFFF', edgecolor='#999999', label='gap'),
                    Patch(color='#2C6E9B', label='rate: family base is G or C'), Patch(color='#C9A227', label='rate: family base is A or T'), Patch(color='#8E2C48', label='position that separates the variants')],
           loc='lower left', bbox_to_anchor=(0.10, 0.012), ncol=9, frameon=False, fontsize=6.5, handlelength=1)
fig.text(0.97, 0.005, f'{G}; copies: step 03 (complete, identity >= {MINID:.0f}); definitions denovo_final_2026-11-17; code/family_array_view.py, 2026-11-17.', fontsize=5.5, color='#555555', ha='right')
fig.savefig(f'{OUT}/{F}_array_view.pdf'); fig.savefig(f'{OUT}/{F}_array_view.png', dpi=450)
at = [rate[j - 1] for j in xs if cons[j - 1] in (0, 3)]; gc = [rate[j - 1] for j in xs if cons[j - 1] in (1, 2)]
print(F, n, 'copies;', dict(vc), '; blocks', runs, '; variant-separating positions', len(keep))
print(f'  new changes per 1,000 copies: A/T positions mean {np.mean(at):.2f} (n {len(at)}), G/C positions mean {np.mean(gc):.2f} (n {len(gc)})')
