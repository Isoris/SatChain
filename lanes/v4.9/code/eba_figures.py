"""eba_figures.py (2026-11-22) - figures of the READ-ONLY E-boundary audit (eba_audit.py RESULTS/). Gar = C. gariepinus, Mac = C. macrocephalus.
fig1 = E edges vs neighbouring tracts (items 2-4); fig2 = +-1..5 bp shift sensitivity vs NEG- controls (item 6). Canvas 10 x 9.5 in,
ticks 10 pt, labels 11, panel titles 12, title 14; every colour in a legend; 450 dpi. Provisional pending catalogue v4.9b.
usage: python -E -P eba_figures.py"""
import csv, collections
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/E_boundary_audit_2026-11-22'; R = f'{OUT}/RESULTS'
plt.rcParams.update({'font.size': 10, 'axes.labelsize': 11, 'axes.titlesize': 12, 'xtick.labelsize': 10, 'ytick.labelsize': 10, 'legend.fontsize': 9})
COL = {'Gar': '#1b9e77', 'Mac': '#d95f02', 'motif-like': '#7570b3', 'non-motif': '#e7298a', 'exact': '#bdbdbd'}
SP = {'Gar': r'$\it{C.\ gariepinus}$ (Gar)', 'Mac': r'$\it{C.\ macrocephalus}$ (Mac)'}
rd = lambda f: list(csv.DictReader(open(f'{R}/{f}'), delimiter='\t'))
fam = rd('item2_6_families.tsv'); cop = rd('item2_copies.tsv'); o4 = rd('item4_occurrences.tsv'); e1 = rd('item3_E1_loci.tsv')
ctrl = rd('item6_controls.tsv'); mo = rd('item6_module_order.tsv'); alt = rd('item6_alt_decomposition.tsv')

# ---------------- fig1
fig, ax = plt.subplots(2, 2, figsize=(10, 9.5)); fig.suptitle('E-element edges vs neighbouring tracts (compounds_v4; provisional)', fontsize=14)
a = ax[0, 0]
for G in ('Gar', 'Mac'):
    f = [r for r in fam if r['genome'] == G]
    a.scatter([int(r['ref_bp']) for r in f], [(float(r['share_left_edge_exact']) + float(r['share_right_edge_exact'])) / 2 for r in f], s=14, alpha=.6, color=COL[G], label=SP[G])
a.set_xlabel('Element reference length (bp)'); a.set_ylabel('Share of copy edges equal to the\nreference-implied edge'); a.set_title('A  Edge agreement per element family'); a.legend(loc='lower right')
a = ax[0, 1]; vals = collections.defaultdict(list)
for r in cop:
    for s in ('left', 'right'):
        v = int(r[f'{s}_ref_minus_copy']); k = 'exact' if v == 0 else r[f'{s}_jitter_bases']
        vals[k].append(max(-8, min(8, v)))
bins = np.arange(-8.5, 9.5, 1)
a.hist([vals['motif-like'], vals['non-motif']], bins=bins, stacked=True, color=[COL['motif-like'], COL['non-motif']],
       label=[f'jitter bases continue the tract period (n {len(vals["motif-like"])})', f'jitter bases not periodic (n {len(vals["non-motif"])})'])
a.set_xlabel('Reference minus scanner edge (bp; |x| > 8 in end bins)\n+ element reaches into tract, - copy longer')
a.set_ylabel('Copy edges'); a.set_title(f'B  Edge jitter (exact edges: {len(vals["exact"])})'); a.legend(loc='upper left', fontsize=7.5); a.set_ylim(0, a.get_ylim()[1] * 1.25)
a = ax[1, 0]; groups = ['terminal motif continued (H4)', 'control (dispersed / no continuation)']; data = []; labs = []
for g in groups:
    for side in ('left', 'right'):
        v = [int(r[f'{side}_slide_bp']) for r in o4 if r['group'] == g]; data.append(v)
        labs.append(f"{'continued' if 'continued' in g else 'control'}\n{side} edge\n(n {len(v)})")
parts = a.violinplot([np.array(v) + np.random.default_rng(1).normal(0, .05, len(v)) for v in data], showmedians=True)
for i, b in enumerate(parts['bodies']): b.set_color(COL['motif-like'] if i < 2 else COL['exact']); b.set_alpha(.6)
a.set_xticks(range(1, 5)); a.set_xticklabels(labs); a.set_ylabel('Edge slide (bp the E edge can move\ninside a continuing period)')
a.set_title('C  H4 families: edge ambiguity'); a.scatter([], [], color=COL['motif-like'], label='families whose flank continues the terminal motif'); a.scatter([], [], color=COL['exact'], label='control families'); a.legend(fontsize=8, loc='upper right'); a.set_ylim(-1, 40)
a = ax[1, 1]
cats = collections.Counter()
for r in e1:
    if r['in_array_368.9-373.6kb'] != 'True': cats[('outside array', False, bool(r['V4']), False, bool(r['SV']))] += 1; continue
    k = 'in 47-bp junction' if r['in_junction'] == 'True' else ('E copy in interruption' if r['v4_interruption'] else 'outside v4 block, overlapping hits')
    cats[(k, bool(r['P']), bool(r['V4']), bool(r['RX']), bool(r['SV']))] += 1
lab = []; val = []
for k, v in sorted(cats.items(), key=lambda t: -t[1]):
    if isinstance(k, tuple): lab.append(f"{k[0]}:\n" + '+'.join(n for n, b in zip(('proto', 'v4', 'regex', 'survey'), k[1:]) if b))
    else: lab.append(k)
    val.append(v)
a.barh(range(len(val)), val, color=COL['Mac']); a.set_yticks(range(len(val))); a.set_yticklabels(lab, fontsize=8); a.invert_yaxis()
for i, v in enumerate(val): a.text(v + .5, i, str(v), va='center', fontsize=9)
a.set_xlabel('E1 loci (Mac)'); a.set_title('D  E1 call sets reconciled'); a.scatter([], [], color=COL['Mac'], marker='s', label=SP['Mac']); a.legend(loc='lower right', fontsize=8)
fig.tight_layout(rect=(0, 0, 1, .96)); fig.savefig(f'{OUT}/E_boundary_audit_fig1_edges_2026-11-22.png', dpi=450); plt.close(fig)

# ---------------- fig2
SH = [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5]
fig, ax = plt.subplots(2, 2, figsize=(10, 9.5)); fig.suptitle('Sensitivity of E calls to +-1..5 bp edge shifts (provisional)', fontsize=14)
BINS = [(5, 11, '5-11 bp'), (12, 19, '12-19 bp'), (20, 40, '20-40 bp')]; BC = ['#a6cee3', '#1f78b4', '#08306b']
for pi, (key, ttl, yl) in enumerate((('lost', 'A  Copies losing element identity', 'Share of audited copies'), ('varch', 'B  Copies whose variant call changes', 'Share of audited copies'))):
    a = ax[0, pi]
    for (lo, hi, nm), c in zip(BINS, BC):
        f = [r for r in fam if lo <= int(r['ref_bp']) <= hi]; n = sum(int(r['copies_identity_at_d0']) for r in f)
        if not n: continue
        y = [sum(int(r[f'{key}_L{d:+d}']) + int(r[f'{key}_R{d:+d}']) for r in f) / (2 * n) for d in SH]
        a.plot(SH, y, 'o-', color=c, label=f'reference {nm} ({len(f)} families, {n} copies)')
    if key == 'lost':
        for ck, mk in (('NEG- random genome', 'x'), ('NEG- shuffled copy', '^'), ('cross-family copy', 's')):
            v = [r for r in ctrl if r['control'] == ck]
            if v:
                y = np.mean([r['identity_at_any_shift'] == 'True' for r in v]); a.axhline(y, ls=':', color='#636363', lw=.8)
                a.scatter([0], [y], marker=mk, color='#636363', label=f'{ck}: false identity at any shift ({y:.2f})')
    a.set_xlabel('Edge shift (bp; + = outward into the tract, - = inward)'); a.set_ylabel(yl); a.set_title(ttl); a.legend(fontsize=7.5); a.set_ylim(-.02, 1.02)
a = ax[1, 0]; D_ = [-3, -2, -1, 1, 2, 3]
for G in ('Gar', 'Mac'):
    f = [r for r in mo if r['genome'] == G]
    if f:
        a.plot(D_, [np.median([float(r[f'order_kept_share_d{d:+d}']) for r in f if r[f'order_kept_share_d{d:+d}']]) for d in D_], 'o-', color=COL[G], label=f'{SP[G]}: median share of tokens kept in order ({len(f)} blocks)')
        a.plot(D_, [np.mean([r[f'order_same_d{d:+d}'] == 'True' for r in f]) for d in D_], 's--', color=COL[G], alpha=.6, label=f'{SP[G]}: share of blocks with identical token string')
a.set_xlabel('Uniform shift of both edges of every copy (bp)'); a.set_ylabel('Share'); a.set_title('C  Module order (CONFIRMED + CANDIDATE)'); a.set_ylim(-.02, 1.02); a.legend(fontsize=7.5)
a = ax[1, 1]; kinds = ['trim motif-like ends', '+1 motif unit both ends']; x = np.arange(len(kinds)); w = .35
for i, G in enumerate(('Gar', 'Mac')):
    y = [np.mean([r['retained'] == 'True' for r in alt if r['genome'] == G and r['kind'] == k]) for k in kinds]
    a.bar(x + (i - .5) * w, y, w, color=COL[G], label=SP[G])
    for xx, yy in zip(x + (i - .5) * w, y): a.text(xx, yy + .01, f'{yy:.2f}', ha='center', fontsize=9)
a.set_xticks(x); a.set_xticklabels(['E with motif-like ends\ngiven to the tract', 'E + one motif unit\nfrom each tract']); a.set_ylabel('Share of copies keeping their element')
a.set_title('D  Alternative decompositions (E + tract)'); a.set_ylim(0, 1.1); a.legend(fontsize=8, loc='lower right')
fig.tight_layout(rect=(0, 0, 1, .96)); fig.savefig(f'{OUT}/E_boundary_audit_fig2_shift_sensitivity_2026-11-22.png', dpi=450); plt.close(fig)
print('figures done')
