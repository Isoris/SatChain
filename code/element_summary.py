"""element_summary.py (2026-11-20): one row per E element (compound_scan.py output), within one genome, for the comparison the author
asked for: is each element distinct, local or dispersed, part of an ordered compound, variable in copy number between module copies,
and how long are the (motif)n tracts next to it. Chromosomes within a genome first; Gar vs Mac comes later.
Columns:
  redundancy        nearest other element of the same motif: global identity (over the longer) and containment (shorter inside
                    longer, HW); 'possibly redundant' when global >= 80 % or containment >= 90 % with length ratio >= 0.5
  spread            blocks with >= 1 copy, blocks with >= 2 copies (compounds), chromosomes; class: one compound / one chromosome /
                    several chromosomes
  order             compounds of this element with q_order_BH <= 0.05 (conserved element order)
  copy range        in those compounds: copies of the element per module copy (cut before the anchor of the test), min-max
  tracts            length of the (motif)n tract right after each copy (to the next short interruption or the block end): median, IQR
Tract comparison (structural-modifier question, descriptive): (motif)n tracts bounded on both sides by copies of elements, tracts
bounded by interruptions that belong to no element, and plain blocks without any short interruption.
Note on counts: compound_scan.py merges runs of one motif within 2 kb into regions (padded 500 bp) and finds blocks from the sequence,
so one run can give several blocks and blocks can lie between runs; blocks therefore outnumber runs.
Outputs extras/compounds_v2/<G>_element_summary.tsv, <G>_tract_comparison.tsv, <G>_element_summary.png
usage: element_summary.py [Gar|Mac|both] [folder=compounds_v2]"""
import sys, csv, collections
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, plot
GEN = ['Gar', 'Mac'] if len(sys.argv) < 2 or sys.argv[1] == 'both' else [sys.argv[1]]
D = f"F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/{sys.argv[2] if len(sys.argv) > 2 else 'compounds_v2'}"; TAB = chr(9)
rd = lambda f: list(csv.DictReader(open(f'{D}/{f}'), delimiter=TAB))
for G in GEN:
    ele = [r for r in rd(f'{G}_elements.tsv') if r['status'] == 'element']
    cop = rd(f'{G}_element_copies.tsv'); ints = rd(f'{G}_interruptions.tsv'); cmp_ = rd(f'{G}_compounds.tsv'); tst = rd(f'{G}_tests.tsv')
    names = {r['element'] for r in ele}
    blocks = {(r['motif'], r['block']): r for r in cmp_}
    elem_at = {(r['chrom'], r['start0']): r['element'] for r in cop if r['element'] in names}
    # interruptions per block in order -> tracts between them
    per = collections.defaultdict(list)
    for r in ints: per[(r['motif'], r['block'])].append((int(r['start0']), int(r['end']), elem_at.get((r['chrom'], r['start0']))))
    after = {}; tr_EE, tr_oo, plain = [], [], []
    for k, v in per.items():
        v.sort(); b = blocks.get(k)
        if not b: continue
        for i, (s, e, el) in enumerate(v):
            nxt = v[i + 1][0] if i + 1 < len(v) else int(b['end']); L = nxt - e
            if el: after[(b['chrom'], str(s))] = L
            if i + 1 < len(v):
                if el and v[i + 1][2]: tr_EE.append(L)
                elif not el and not v[i + 1][2]: tr_oo.append(L)
    for b in cmp_:
        if b['class'] == 'plain (motif)n': plain.append(int(b['length_bp']))
    # compounds with conserved order and their module copy counts
    sig = [t for t in tst if t['q_order_BH'] not in ('', 'nan') and float(t['q_order_BH']) <= 0.05]
    by_block = collections.defaultdict(list)
    for r in cop:
        if r['element'] in names: by_block[(r['motif'], r['block'])].append((int(r['start0']), r['element']))
    ordered = collections.defaultdict(int); crange = collections.defaultdict(list)
    for t in sig:
        k = (t['motif'], t['block']); cs = sorted(by_block[k]); anc = f"{G}_{t['motif']}_{t['anchor']}"
        starts = [s for s, e in cs if e == anc]; mods = collections.defaultdict(collections.Counter)
        for s, e in cs:
            m = sum(1 for a in starts if a <= s)
            if m: mods[m][e] += 1
        for e in {e for _, e in cs}:
            ordered[e] += 1; crange[e] += [c[e] for c in mods.values()]
    rows = []
    for r in ele:
        e = r['element']; mine = [c for c in cop if c['element'] == e]
        same = [x for x in ele if x['motif'] == r['motif'] and x['element'] != e]; a = r['reference_sequence']; best_g = best_c = 0.0
        for x in same:
            b = x['reference_sequence']; lo, sh = (a, b) if len(a) >= len(b) else (b, a)
            best_g = max(best_g, 100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b))))
            if len(sh) / len(lo) >= 0.5: best_c = max(best_c, 100 * (1 - edlib.align(sh, lo, mode='HW')['editDistance'] / len(sh)))
        bl = collections.Counter((c['motif'], c['block']) for c in mine); chs = {c['chrom'] for c in mine}; nc = sum(1 for v in bl.values() if v >= 2)
        spread = 'one compound' if len(bl) == 1 or (nc == 1 and len(bl) <= 2) else 'one chromosome' if len(chs) == 1 else 'several chromosomes'
        tl = [after[(c['chrom'], c['start0'])] for c in mine if (c['chrom'], c['start0']) in after]
        cr = crange.get(e, [])
        rows.append((G, r['motif'], e, r['reference_sequence'], r['reference_bp'], r['copies'], r['median_divergence_pct_element_columns'], round(best_g), round(best_c),
                     'possibly redundant' if best_g >= 80 or best_c >= 90 else 'distinct', len(bl), nc, len(chs), spread, ordered.get(e, 0),
                     f'{min(cr)}-{max(cr)}' if cr else '', int(np.median(tl)) if tl else '', f'{int(np.percentile(tl, 25))}-{int(np.percentile(tl, 75))}' if tl else ''))
    io.write_table(f'{D}/{G}_element_summary.tsv', rows, TAB.join(['genome', 'motif', 'element', 'reference', 'bp', 'copies', 'median_divergence_pct', 'nearest_other_global_pct',
                   'nearest_other_containment_pct', 'redundancy', 'blocks', 'compounds', 'chromosomes', 'spread', 'ordered_compounds_q05', 'copies_per_module_copy',
                   'tract_after_median_bp', 'tract_after_IQR_bp']))
    tc = [('tract between two element copies', tr_EE), ('tract between two interruptions that are not elements', tr_oo), ('plain (motif)n block, no short interruption', plain)]
    io.write_table(f'{D}/{G}_tract_comparison.tsv', [(G, k, len(v), int(np.median(v)) if v else '', int(np.percentile(v, 25)) if v else '', int(np.percentile(v, 75)) if v else '') for k, v in tc],
                   TAB.join(['genome', 'tract_set', 'n', 'median_bp', 'p25', 'p75']))
    sp = collections.Counter(r[13] for r in rows); rdn = collections.Counter(r[9] for r in rows)
    print(f'{G}: {len(rows)} elements; spread {dict(sp)}; redundancy {dict(rdn)}; in ordered compounds {sum(1 for r in rows if r[14])}; tracts ' + '; '.join(f'{k}: n {len(v)}, median {int(np.median(v)) if v else "-"}' for k, v in tc))
    # figure
    plt = plot.setup(); fig, (ax, bx) = plt.subplots(1, 2, figsize=(11.69, 5.4), gridspec_kw=dict(width_ratios=[1.3, 1]))
    C = {'one compound': '#C2410C', 'one chromosome': '#B8860B', 'several chromosomes': '#1F4E79'}
    for r in rows:
        ax.scatter(int(r[10]) + np.random.uniform(-0.15, 0.15), int(r[5]), s=18 + 4 * int(r[4]), color=C[r[13]], marker='o' if r[14] else 's', alpha=0.75, edgecolor='black' if r[9] == 'distinct' else '#BBBBBB', lw=0.5)
    ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlabel('X AXIS = BLOCKS CARRYING THE ELEMENT (log)', fontsize=8, fontweight='bold'); ax.set_ylabel('copies of the element (log)', fontsize=8)
    hs = [plt.matplotlib.patches.Patch(color=v, label=k) for k, v in C.items()] + [plt.matplotlib.lines.Line2D([], [], marker='o', ls='', color='#777', label='in a compound with conserved order (q <= 0.05)'),
          plt.matplotlib.lines.Line2D([], [], marker='s', ls='', color='#777', label='not in such a compound'), plt.matplotlib.lines.Line2D([], [], marker='o', ls='', mfc='white', mec='#BBBBBB', label='grey edge = possibly redundant with another element'),
          plt.matplotlib.lines.Line2D([], [], marker='o', ls='', mfc='white', mec='black', label='point size = element length')]
    ax.legend(handles=hs, fontsize=6.5, frameon=False, loc='upper left'); ax.set_title(f'A  Elements of {G}: local or dispersed', loc='left', fontsize=9, fontweight='bold')
    for i, (k, v) in enumerate(tc):
        if not v: continue
        vp = bx.violinplot([np.log10(np.array(v) + 1)], positions=[i], orientation='horizontal', widths=0.8, showmedians=True)
        for b_ in vp['bodies']: b_.set_facecolor(['#C2410C', '#7A8B99', '#1F4E79'][i]); b_.set_alpha(0.75)
        for p_ in ('cmedians', 'cmins', 'cmaxes', 'cbars'): vp[p_].set_color('black'); vp[p_].set_linewidth(0.6)
        bx.text(np.log10(np.median(v) + 1), i - 0.42, f'median {int(np.median(v))} bp, n {len(v)}', fontsize=6.5, ha='center')
    bx.set_yticks(range(len(tc))); bx.set_yticklabels([k for k, _ in tc], fontsize=7); bx.invert_yaxis()
    bx.set_xticks([0, 1, 2, 3, 4]); bx.set_xticklabels(['1', '10', '100', '1,000', '10,000'], fontsize=7); bx.set_xlabel('X AXIS = (MOTIF)N TRACT LENGTH (bp, log)', fontsize=8, fontweight='bold')
    bx.set_title('B  (motif)n tract lengths by what bounds them\n(descriptive; not a stability test)', loc='left', fontsize=9, fontweight='bold')
    fig.suptitle(f'{G}: E elements within the genome (chromosomes first; species comparison later)', fontsize=10.5, fontweight='bold', x=0.02, ha='left')
    plot.provenance(fig, f'compound_scan.py output in {D.split("/")[-1]}; elements with status = element; ordered = q_order_BH <= 0.05; code/element_summary.py, 2026-11-20. Prototype.')
    fig.tight_layout(rect=(0, 0.03, 1, 0.94)); fig.savefig(f'{D}/{G}_element_summary.png', dpi=plot.DPI); plt.close(fig)
