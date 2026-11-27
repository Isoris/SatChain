"""family_gallery.py (2026-11-17): PDF gallery of the de novo definitions, one page per family, for visual assessment
(author rule: key steps that cannot be judged from text get a PDF gallery with selectable names).
Page = one family of denovo_final.py with >= 100 sampled copies, largest first:
  centre   its sampled copies (rows) at the diagnostic positions (columns; position on the family representative), bases coloured as
           satDNA Figure 2 panel B. When the family has fewer than 3 linked positions, all variable positions (minor base >= 10 %) are shown.
  left     subfamily of the copy's class (names printed, selectable) and letter of the class; rows sorted by subfamily, letter, copy cluster
  right    copy cluster (the raw positional groups of the copies, before the class rule) and array
  text     family name, numbers, positional status, silhouette by number of groups, gap cut; table of subfamilies and letters (selectable)
Outputs <dir>/gallery/family_gallery_<G>.pdf (text kept as text) and gallery/png/<family>.png (450 dpi).
usage: family_gallery.py <G> <denovo_final dir of G> [max families=all]"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
G, D = sys.argv[1:3]; NMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 10 ** 6
O = f'{D}/gallery'; os.makedirs(O + '/png', exist_ok=True)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # v5.0: satellite_style.py is in the tree
import satellite_style as ST
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.backends.backend_pdf import PdfPages
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42})
NUC = [ST.NUC[c] for c in 'ACGT'] + ['#D9DCDE']; GCOL = ['#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1', '#76B7B2', '#EDC948', '#9C755F', '#BAB0AC', '#FF9DA7', '#3B3B3B', '#8CD17D']
fams = {r['family']: r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t')}
subs = collections.defaultdict(list)
for r in csv.DictReader(open(f'{D}/subfamilies.tsv'), delimiter='\t'): subs[r['family']].append(r)
lets = collections.defaultdict(list)
for r in csv.DictReader(open(f'{D}/letters.tsv'), delimiter='\t'): lets[r['family']].append(r)
seqs = {r['array_id'] + '|' + r['monomer_class']: r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t')}
dp = collections.defaultdict(list)
for r in csv.DictReader(open(f'{D}/diagnostic_positions.tsv'), delimiter='\t'): dp[r['family']].append(int(r['rep_position_1based']) - 1)
var = {}; lv = collections.defaultdict(list)      # 2026-11-17: copy-level variants inside letters (copy_variants.py)
if os.path.exists(f'{D}/copy_variants.tsv'):
    for r in csv.DictReader(open(f'{D}/copy_variants.tsv'), delimiter='	'): var[(r['chrom'], r['start0'])] = r['variant'].split('.')[-1]
    for r in csv.DictReader(open(f'{D}/letter_variants.tsv'), delimiter='	'):
        if r['status'] == 'variants': lv[r['family']].append(r)
cop = collections.defaultdict(list)
for r in csv.DictReader(open(f'{D}/sampled_copies.tsv'), delimiter='\t'): cop[r['family']].append(r)
order = sorted(cop, key=lambda f: -int(fams[f]['confident_bp']))[:NMAX]
def bar(fig, rect, vals, title, names=False, minshare=0.03, inner=False, short=False):
    u = sorted(set(vals), key=lambda v: (len(v), v)); ui = {v: i for i, v in enumerate(u)}
    ax = fig.add_axes(rect); ax.imshow(np.array([[ui[v]] for v in vals]), aspect='auto', interpolation='nearest', cmap=ListedColormap((GCOL * 40)[:max(1, len(u))]), vmin=-0.5, vmax=max(1, len(u)) - 0.5)
    ax.set_xticks([]); ax.set_yticks([]); ax.text(0.5, 1.008, title, transform=ax.transAxes, rotation=90, ha='center', va='bottom', fontsize=6)
    if names:
        n = len(vals); start = 0
        for i in range(1, n + 1):
            if i == n or vals[i] != vals[start]:
                if i - start >= minshare * n: ax.text(-0.7, (start + i - 1) / 2, vals[start], ha='right', va='center', fontsize=6.5)
                start = i
    if inner:
        n = len(vals); start = 0
        for i in range(1, n + 1):
            if i == n or vals[i] != vals[start]:
                t = vals[start].split('.')[-1] if short else vals[start]
                if i - start >= 0.012 * n and t != '-': ax.text(0, (start + i - 1) / 2, t, ha='center', va='center', fontsize=4.2, color='white', fontweight='bold')
                start = i
    return ax
with PdfPages(f'{O}/family_gallery_{G}_v3.pdf') as pdf:
    for n_, f in enumerate(order, 1):
        F = fams[f]; rows = cop[f]; ref = seqs[F['representative']]
        M = np.array([df.project(ref, r['sequence']) for r in rows]); keep = dp.get(f, []); what = 'linked positions (they change together)'
        if len(keep) < 3: keep = df.diag(M)[0]; what = 'variable positions (a second base in >= 10 % of copies; not changing together)'
        if not keep: keep = list(range(M.shape[1])); what = 'positions (none varies)'
        vr = [var.get((r['chrom'], r['start0']), '-') for r in rows]
        key = lambda i: (int(rows[i]['class_subfamily'][1:]), rows[i]['letter'], vr[i], int(rows[i]['copy_cluster_raw']), rows[i]['array_id'])
        o = sorted(range(len(rows)), key=key); K = M[o][:, keep]
        fig = plt.figure(figsize=(11.69, 8.27))
        fig.text(0.03, 0.955, f, fontsize=20, fontweight='bold', va='center')
        fig.text(0.03, 0.915, f"{int(F['confident_bp']) / 1e6:.2f} Mb   {F['n_classes']} classes   {F['n_arrays']} arrays   {F['n_subfamilies']} subfamilies   {F['n_letters']} letters   "
                 f"unit {F['rep_length_bp']} bp   GC {F['rep_GC_percent']} %   family: {F['name_source']}; gap cut {F['gap_cut']}" + (f" (stretch {F['gap_stretch']} %)" if F['gap_cut'] != 'whole' else ''), fontsize=8.5, va='center')
        fig.text(0.03, 0.89, f"positional test: {F['positional_status']}   copies {F['copies_sampled']}   linked positions {F['diagnostic_positions']} (permuted null {F['permuted_null']})   "
                 f"silhouette {F['silhouette']}   class-copy agreement {F['class_copy_agreement']}   silhouette by groups {F['silhouette_by_k']}", fontsize=7, va='center', color='#333333')
        y0, H = 0.10, 0.74
        ax = fig.add_axes([0.16, y0, 0.50, H]); ax.imshow(K, aspect='auto', interpolation='nearest', cmap=ListedColormap(NUC), vmin=0, vmax=4)
        ax.set_yticks([]); ax.set_xticks(range(len(keep))); ax.set_xticklabels([str(c + 1) for c in keep], fontsize=max(2.5, min(6, 260 / max(1, len(keep)))), rotation=90)
        ax.set_xlabel(f'X AXIS = POSITION IN THE MONOMER (base number, 1 to {F["rep_length_bp"]}; only positions where copies differ are drawn: {len(keep)} {what})', fontsize=7, fontweight='bold')
        ax.set_title(f'Y AXIS = COPIES OF THE MONOMER: one row = one copy taken from the genome ({len(rows)} copies)', fontsize=7, fontweight='bold', pad=2)
        bar(fig, [0.093, y0, 0.018, H], [f + '.' + rows[i]['class_subfamily'] for i in o], 'subfamily', names=True)
        bar(fig, [0.115, y0, 0.018, H], [rows[i]['letter'] for i in o], 'letter', inner=True)
        bar(fig, [0.137, y0, 0.018, H], [rows[i]['letter'] + '.' + vr[i] for i in o], 'variant', inner=True, short=True)
        bar(fig, [0.665, y0, 0.014, H], [rows[i]['copy_cluster_raw'] for i in o], 'copy cluster')
        bar(fig, [0.683, y0, 0.014, H], [rows[i]['array_id'] for i in o], 'array')
        fig.legend(handles=[Patch(color=NUC[i], label=l) for i, l in enumerate(['A', 'C', 'G', 'T', 'gap'])], loc='lower left', bbox_to_anchor=(0.16, 0.012), ncol=5, frameon=False, fontsize=7, handlelength=1)
        # text tables (selectable)
        y = 0.845; fig.text(0.72, y, 'Subfamilies', fontsize=9, fontweight='bold'); y -= 0.022
        fig.text(0.72, y, 'name                       Mb   classes arrays letters', fontsize=6.2, family='monospace', color='#555555'); y -= 0.017
        for r in subs[f][:16]:
            fig.text(0.72, y, f"{r['subfamily']:<24s} {int(r['confident_bp']) / 1e6:6.3f} {r['n_classes']:>6s} {r['n_arrays']:>6s} {r['n_letters']:>6s}", fontsize=6.2, family='monospace'); y -= 0.017
        if len(subs[f]) > 16: fig.text(0.72, y, f'... {len(subs[f]) - 16} more', fontsize=6.5, color='#555555'); y -= 0.017
        y -= 0.015; fig.text(0.72, y, 'Letters (largest)', fontsize=9, fontweight='bold'); y -= 0.022
        fig.text(0.72, y, 'name                       Mb   classes arrays', fontsize=6.2, family='monospace', color='#555555'); y -= 0.017
        for r in lets[f][:12]:
            fig.text(0.72, y, f"{r['letter']:<24s} {int(r['confident_bp']) / 1e6:6.3f} {r['n_classes']:>6s} {r['n_arrays']:>6s}", fontsize=6.2, family='monospace'); y -= 0.017
        y -= 0.015; fig.text(0.72, y, 'Variants inside letters (per copy)', fontsize=9, fontweight='bold'); y -= 0.022
        fig.text(0.72, y, 'letter                 share of copies        edit distance', fontsize=6.2, family='monospace', color='#555555'); y -= 0.017
        for r in sorted(lv.get(f, []), key=lambda r: -int(r['copies']))[:max(0, int((y - 0.20) / 0.017))]:
            fig.text(0.72, y, f"{r['letter']:<22s} {r['variant_shares'][:22]:<22s} {r['max_edit_distance']} ({r['max_edit_distance_percent']} %)", fontsize=6.2, family='monospace'); y -= 0.017
        if not lv.get(f): fig.text(0.72, y, 'none found (letters with >= 60 sampled copies tested)', fontsize=6.2, color='#555555')
        fig.text(0.72, 0.165, 'How to read this page', fontsize=8, fontweight='bold')
        fig.text(0.72, 0.03, 'X axis: position in the monomer. Y axis: copies.' + chr(10) + 'Row = one copy of the monomer.' + chr(10) + 'Column = one position along the monomer' + chr(10) + '(position 75 = the 75th base of every copy).' + chr(10) + 'Colour = the base that copy has there.' + chr(10)
                 + 'Columns that switch colour in the same rows' + chr(10) + '= changes inherited together = one version.' + chr(10) + 'Representative = one real monomer of the family' + chr(10) + '(its most abundant one), used as the ruler:' + chr(10) + 'every copy is lined up against it.', fontsize=6.5, linespacing=1.35, va='bottom')
        fig.text(0.97, 0.012, f'{G} family {n_} of {len(order)} (by confident bp). Left bars: subfamily and letter of the copy\'s class. Right bars: raw positional cluster of the copy, and its array (colours only separate neighbours). '
                 f'SatChain v4.8 fresh run, denovo_final.py; code/family_gallery.py, 2026-11-17.', fontsize=5, color='#555555', ha='right')
        pdf.savefig(fig); fig.savefig(f'{O}/png/{f}.png', dpi=450 if n_ <= 40 else 200); plt.close(fig)
        if n_ % 10 == 0: print(n_, 'pages', flush=True)
print('written', f'{O}/family_gallery_{G}_v3.pdf', len(order), 'families')
