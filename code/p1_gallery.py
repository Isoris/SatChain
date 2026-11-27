"""p1_gallery.py (2026-11-17, pattern 1 'hidden multiples', step 6): one page per multiple family, largest first.
Page: (1) the unit cut into its sub-units, aligned under one another (star alignment, inserted bases kept as columns); bases
coloured where the sub-units differ, pale where all agree; when a monomer-level family matches, its class consensus (rotated onto
sub-unit 1) is the last row; (2) identity between slots (upper triangle: consensus identity; lower triangle: slot specificity in the
copies); (3) dot plot of the unit against itself (shared words) with the sub-unit boundaries; (4) text: call, monomer family, the
arrays and chromosomes, where the unit length came from, phase artefacts. Every number drawn is in merge_proposal_<G>.tsv,
class_labels_<G>.tsv, subunit_catalogue_<G>.tsv or slot_pairs_<G>.tsv.
Output: gallery/hidden_multiples_gallery_<G>.pdf (+ gallery_index_<G>.tsv: page, family)
Memory: matplotlib keeps about 3.5 MB per page until the PDF is closed, so the gallery is written in parts of <= 40 pages by
separate runs (first page, last page) and joined with p1_gallery_join.py.
usage: p1_gallery.py <G> [min confident bp=0] [first page=1] [last page=0 (all)]   then   p1_gallery_join.py <G>"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p1_common as c
from satutils import plot as sp, seq as sq
G = sys.argv[1]; MINBP = int(sys.argv[2]) if len(sys.argv) > 2 else 0; P0 = int(sys.argv[3]) if len(sys.argv) > 3 else 1; P1 = int(sys.argv[4]) if len(sys.argv) > 4 else 0
plt = sp.setup(); from matplotlib.backends.backend_pdf import PdfPages; from matplotlib.colors import ListedColormap; from matplotlib.patches import Patch
NUC = sp.nucleotide_colours(); PALE = ['#DDEBE2', '#DCE2F6', '#EFE6C4', '#F4D6D3']; CM = ListedColormap(NUC[:4] + PALE + ['#FFFFFF']); W = 110
cls = {r['key']: r for r in c.load_classes(G)}
prop = [r for r in csv.DictReader(open(f'{c.OUT}/merge_proposal_{G}.tsv'), delimiter='\t') if r['action'] != 'none' and int(r['confident_bp']) >= MINBP]
labs = collections.defaultdict(list)
for r in csv.DictReader(open(f'{c.OUT}/class_labels_{G}.tsv'), delimiter='\t'): labs[r['family']].append(r)
calls = {r['class']: r for r in csv.DictReader(open(f'{c.OUT}/calls_{G}.tsv'), delimiter='\t')}
cat = collections.defaultdict(list)
for r in csv.DictReader(open(f'{c.OUT}/subunit_catalogue_{G}.tsv'), delimiter='\t'): cat[r['class']].append(r)
pairs = collections.defaultdict(dict)
for r in csv.DictReader(open(f'{c.OUT}/slot_pairs_{G}.tsv'), delimiter='\t'):
    pairs[r['class']][(int(r['slot_i']) - 1, int(r['slot_j']) - 1)] = (max(0.0, float(r['share_i_nearer_own']) + float(r['share_j_nearer_own']) - 1), int(r['copies_tested']))
os.makedirs(f'{c.OUT}/gallery', exist_ok=True); prop.sort(key=lambda r: -int(r['confident_bp']))
NTOT = len(prop); P1 = P1 or NTOT; print('pages in all:', NTOT, flush=True)
if P0 > NTOT: sys.exit(0)
idx = open(f'{c.OUT}/gallery/part_{G}_{P0:04d}.tsv', 'w', newline='\n')
with PdfPages(f'{c.OUT}/gallery/part_{G}_{P0:04d}.pdf') as pdf:
    for pg, P in enumerate(prop, 1):
        if not P0 <= pg <= P1: continue
        k = P['example_class']; R = calls[k]; s = cls[k]['sequence']; L = len(s); b = [int(x) for x in R['boundaries'].split(',')]; n = len(b) - 1
        seg = [s[b[i]:b[i + 1]] for i in range(n)]; names = [f'slot {i + 1}  ({b[i] + 1}-{b[i + 1]}, {len(seg[i])} bp)' for i in range(n)]; rowsq = list(seg)
        if P['monomer_family'] not in ('none', 'NA') and R['best_monomer_class'] in cls:
            rowsq.append(sq.rotate_onto(seg[0], cls[R['best_monomer_class']]['sequence'])); names.append(f"monomer {R['best_monomer_family']} ({R['best_monomer_unit_bp']} bp)")
        msa, _ = c.star_msa(rowsq); ncol = len(msa[0]); nr = len(msa)
        A = np.array([[('ACGT'.find(ch) if ch in 'ACGT' else 8) for ch in row] for row in msa])
        for col in range(ncol):
            v = {x for x in A[:n, col]}                                  # agreement is judged on the sub-units, not on the monomer row
            if len(v) == 1 and 8 not in v: A[:, col] = np.where((A[:, col] < 4) & (A[:, col] == A[0, col]), A[:, col] + 4, A[:, col])
        ndiff = sum(1 for col in range(ncol) if len(set(msa[i][col] for i in range(n))) > 1)
        fig = sp.new_page(plt, f"{P['family']}: {P['category']}, {n} x {R['subunit_bp']} bp (unit {L} bp)",
                          f"{G}   proposal: {P['action']} -> {P['proposed_label']}   |   {int(P['confident_bp']):,} confident bp, {P['n_arrays']} arrays, chromosomes {(','.join(P['chromosomes'].split(',')[:6]) + (' ...' if P['chromosomes'].count(',') > 5 else '')) or 'NA'}   |   class shown: {k}")
        nb = int(np.ceil(ncol / W)); top = 0.885; hgt = min(0.50 / nb, 0.028 * nr + 0.02); letters = ncol * nr <= 400
        for bl in range(nb):
            ax = fig.add_axes([0.17, top - (bl + 1) * hgt + 0.012, 0.48 * min(1, (min(ncol, (bl + 1) * W) - bl * W) / min(W, ncol)) if ncol > W else 0.48, hgt - 0.016])
            sub = A[:, bl * W:(bl + 1) * W]; ax.imshow(sub, aspect='auto', interpolation='nearest', cmap=CM, vmin=-0.5, vmax=8.5)
            ax.set_yticks(range(nr)); ax.set_yticklabels(names if bl == 0 or nb <= 3 else [f'slot {i + 1}' for i in range(n)] + names[n:], fontsize=5.5 if nr > 5 else 6.5)
            tk = [x for x in range(0, sub.shape[1], 10)]; ax.set_xticks(tk); ax.set_xticklabels([str(bl * W + x + 1) for x in tk], fontsize=5); ax.tick_params(length=2)
            if n < nr: ax.axhline(n - 0.5, color='black', lw=0.8)
            for sp_ in ax.spines.values(): sp_.set_visible(False)
            if letters:
                for i in range(nr):
                    for j in range(sub.shape[1]):
                        ch = msa[i][bl * W + j]; ax.text(j, i, ch, ha='center', va='center', fontsize=min(6, 330 / max(40, sub.shape[1])), color='black' if sub[i, j] >= 4 else 'white', fontweight='bold' if sub[i, j] < 4 else 'normal')
            if bl == nb - 1: ax.set_xlabel('X AXIS = COLUMN OF THE SUB-UNIT ALIGNMENT (inserted bases keep their columns)   Y AXIS = SUB-UNITS OF THE UNIT, IN ORDER', fontsize=6.5, fontweight='bold')
        fig.legend(handles=[Patch(color=NUC[i], label=f'{x} (column where sub-units differ)') for i, x in enumerate('ACGT')] + [Patch(color=PALE[i], label=f'{x} (all sub-units agree)') for i, x in enumerate('ACGT')] + [Patch(facecolor='white', edgecolor='#888888', label='gap')],
                   loc='upper left', bbox_to_anchor=(0.03, top - nb * hgt - 0.035), ncol=5, fontsize=5.5, frameon=False, title=f'{ndiff} of {ncol} columns differ between sub-units', title_fontsize=6.5)
        # slot identity matrix
        ids = {tuple(int(x) - 1 for x in a.split(':')[0].split('-')): float(a.split(':')[1]) for a in R['slot_identities'].split(';')}
        M = np.full((n, n), np.nan)
        for (i, j), v in ids.items(): M[i, j] = v
        ax = fig.add_axes([0.73, 0.55, 0.17, 0.17 * 11.69 / 8.27]); im = ax.imshow(M, cmap='viridis', vmin=0.7, vmax=1.0)
        for (i, j), v in ids.items():
            ax.text(j, i, f'{100 * v:.0f}' if n > 5 else f'{100 * v:.1f}', ha='center', va='center', fontsize=7 if n <= 5 else 5, color='white' if v < 0.9 else 'black')
            pr = pairs.get(k, {}).get((i, j))
            ax.text(i, j, ('S ' if n <= 5 else '') + (f'{pr[0]:.2f}' if pr and pr[1] >= 20 else 'nt'), ha='center', va='center', fontsize=6.5 if n <= 5 else 4.5, color='#333333')
        ax.set_xticks(range(n)); ax.set_yticks(range(n)); ax.set_xticklabels(range(1, n + 1)); ax.set_yticklabels(range(1, n + 1)); ax.set_xlabel('SLOT', fontsize=7, fontweight='bold'); ax.set_ylabel('SLOT', fontsize=7, fontweight='bold')
        ax.set_title('upper right (coloured): identity of the\nsub-unit consensuses, %; lower left (S): slot\nspecificity in the copies (0 = not tied to the slot,\n1 = every copy keeps it; nt = < 20 copies tested)', fontsize=5.8, loc='left')
        cb = fig.colorbar(im, cax=fig.add_axes([0.915, 0.55, 0.008, 0.17 * 11.69 / 8.27])); cb.set_label('identity between sub-unit consensuses', fontsize=6); cb.ax.tick_params(labelsize=5)
        # dot plot of the unit against itself
        kw = 5 if L < 60 else 7 if L < 300 else 10; a = np.frombuffer(s.encode(), np.uint8).astype(np.int64); h = np.zeros(L - kw + 1, np.int64)
        for x in range(kw): h = h * 5 + (a[x:L - kw + 1 + x] % 5)
        o = np.argsort(h, kind='stable'); hs = h[o]; st_ = 0; Dm = np.zeros((L, L), bool)
        for e in list(np.flatnonzero(np.diff(hs)) + 1) + [len(hs)]:
            g = o[st_:e]; st_ = e
            if len(g) <= 80: Dm[np.ix_(g, g)] = True
        f_ = int(np.ceil(L / 450))
        if f_ > 1: Lp = L // f_ * f_; Dm = Dm[:Lp, :Lp].reshape(Lp // f_, f_, Lp // f_, f_).any(axis=(1, 3))
        ax = fig.add_axes([0.73, 0.09, 0.19, 0.19 * 11.69 / 8.27]); ax.imshow(Dm, cmap='gray_r', interpolation='nearest', extent=(0.5, L + 0.5, L + 0.5, 0.5), vmin=0, vmax=1)
        ax.plot([], [], 's', color='black', ms=3, label=f'shared {kw}-bp word')
        for x in b[1:-1]: ax.axvline(x + 0.5, color='#E15759', lw=0.6); ax.axhline(x + 0.5, color='#E15759', lw=0.6)
        ax.plot([], [], color='#E15759', lw=0.8, label='sub-unit boundary'); ax.tick_params(labelsize=5)
        ax.set_xlabel('X AXIS = POSITION IN THE UNIT (bp)', fontsize=6.5, fontweight='bold'); ax.set_ylabel('Y AXIS = POSITION IN THE UNIT (bp)', fontsize=6.5, fontweight='bold')
        ax.set_title('dot plot, unit vs itself', fontsize=7, loc='left'); ax.legend(fontsize=5, loc='lower right', bbox_to_anchor=(1.02, 0.995), frameon=False)
        # text
        slots = cat[k]; t = [f"CALL  A_n (adjacent sub-unit identity) {R['A_n']} at n = {n} (threshold {R['threshold_used']}; all n: {R['A_all']})",
             f"      slot identity {100 * float(R['slot_identity_min']):.1f}-{100 * float(R['slot_identity_max']):.1f} %; order of the higher-order unit {P['hor_order']}; label from {P['label_evidence']}; slot specificity max {P['slot_specificity_max']}",
             'MONOMER  ' + ('; '.join(f"slot {x['slot']}: {x['best_family']} {100 * float(x['identity']):.1f} % ({x['strand']})" + ('' if x['same_family_call'] == '1' else ' below threshold') for x in slots[:8]))
             + f"   [same-family threshold at this length {100 * float(slots[0]['family_threshold']):.0f} %]",
             f"PIPELINE  step-02 period {R['step02_period_bp']} bp ({R['step02_period_status']}); step-03 seed {R['step03_seed_period_bp']}, best lag {R['step03_lag_best_bp']}, shortest near-best lag {R['step03_lag_unit_bp']} bp; class kind {R['class_kind']}",
             f"FAMILY  {P['classes_called_multiple']} classes are multiples ({100 * float(P['share_of_family_bp_in_multiples']):.0f} % of the family bp); bp inside candidate centromere intervals {int(P['confident_bp_in_candidate_centromere_intervals']):,}"
             + (f"; same sub-unit as {P['same_subunit_group_lead']} (group of {P['same_subunit_group_size']})" if P['same_subunit_group_size'] not in ('NA', '1') else '')]
        if P['phase_artefacts']: t.append('PHASE ARTEFACT  ' + P['phase_artefacts'])
        t.append('ARRAYS  ' + '; '.join(f"{x['array_id']} {x['chrom'].split('_')[-1]}:{int(x['span_start0']) / 1e6:.2f}-{int(x['span_end']) / 1e6:.2f} Mb {x['class'].split('|')[1]} {x['n']} x {x['subunit_bp']} bp {int(x['confident_bp']):,} bp"
                                         for x in sorted(labs[P['family']], key=lambda x: -int(x['confident_bp']))[:6] if x['chrom'] != 'NA') + (f" (+ {len(labs[P['family']]) - 6} more classes)" if len(labs[P['family']]) > 6 else ''))
        import textwrap
        y = min(0.50, top - nb * hgt - 0.105)
        for line in t:
            for wl in textwrap.wrap(line, 150, subsequent_indent='      '): fig.text(0.03, y, wl, fontsize=6, family='DejaVu Sans Mono', va='top'); y -= 0.016
        sp.provenance(fig, f'p1_gallery.py 2026-11-17 | definitions denovo_final_2026-11-17/{G} | tables patterns_2026-11-17/P1_hidden_multiples (merge_proposal, class_labels, subunit_catalogue, slot_pairs) | page {pg} of {NTOT}')
        pdf.savefig(fig, dpi=200); plt.close(fig); idx.write(f"{pg}\t{P['family']}\t{P['confident_bp']}\t{P['category']}\t{P['action']}\t{k}\n")
        if pg % 100 == 0: print(G, pg, 'pages', flush=True)
idx.close(); print(G, 'pages', P0, 'to', min(P1, NTOT))
