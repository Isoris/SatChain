"""int_figure.py (2026-11-21) - Micro_AC / LowC_AC integration lane, step 3: example loci figure.

Draws 4 coordinate tracks (read-only inputs): A/B = the recurrent E-in-TE pairing of each genome picked by int_summary.py
(work/examples_microAC_2026-11-21.tsv; one representative locus where the E sits in an AC substrate), C/D = the two loci of one
shared compounds_v4 word with >= 3 distinct elements (Mac AC:E9 E3 E31 E3 E31). Tracks: catalogue runs (AC families coloured,
other families grey), EDTA TE fragments (coloured by class, family written), E-survey occurrences, compounds_v4 element copies.
Output: EXAMPLES_microAC_TE_E_2026-11-21.pdf (+ .png). Run: python -E -P int_figure.py
"""
import sys, re
import pandas as pd
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import plot as P

ROOT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
OUT = ROOT + '/extras/integration_microAC_2026-11-21'
D = '2026-11-21'
SUB = {'direct_overlap', 'interruption', 'immediate_adjacency'}
RUNCOL = {'Micro_AC': '#4E79A7', 'LowC_AC': '#A0CBE8', 'other': '#BAB0AC'}
TECOL = {'LTR': '#E15759', 'DNA': '#F28E2B', 'Unknown': '#9C755F', 'other': '#B07AA1'}

def tecls(c):
    c = str(c)
    return 'LTR' if c.startswith('LTR') else 'DNA' if c.startswith('DNA') else 'Unknown' if c.startswith('Unknown') else 'other'

def main():
    plt = P.setup()
    L = pd.read_csv(f'{OUT}/LINKS_microAC_TE_E_{D}.tsv', sep='\t', comment='#', low_memory=False)
    ex = pd.read_csv(f'{OUT}/work/examples_microAC_{D}.tsv', sep='\t', keep_default_na=False)
    panels = []
    for G in ('Gar', 'Mac'):
        k = ex[(ex.genome == G) & (ex.kind == 'q2')].key
        if not len(k) or not k.iloc[0]:
            continue
        el, tf = k.iloc[0].split('|')
        r = L[(L.species == G) & (L.link == 'E~TE') & (L.E_family == el) & (L.TE_family == tf) & (L.relationship_type == 'direct_overlap')
              & L.E_to_run_relationship.isin(SUB)].copy()
        r['span'] = (r[['partner_end', 'run_end']].max(axis=1) - r[['partner_start0', 'run_start0']].min(axis=1))
        r = r[r.span < 8000].sort_values(['span'])
        if not len(r):
            continue
        x = r.iloc[len(r) // 2]
        s = int(min(x.partner_start0, x.run_start0)) - 400; e = int(max(x.partner_end, x.run_end)) + 400
        panels.append((G, x.chrom, s, e, f'{"ABCD"[len(panels)]}  {el} inside {tf} ({x.TE_class}), next to {x.sat_family}', None))
    q3 = pd.read_csv(f'{OUT}/Q3_shared_words_microAC_{D}.tsv', sep='\t')
    w = q3[(q3.genome == 'Mac') & (q3.level == 'exact_word|non_array_TE') & (q3.word == 'AC:E9 E3 E31 E3 E31')]
    if len(w):
        for loc in w.iloc[0].loci_coordinates.split(';'):
            c, se = loc.split(':'); s, e = map(int, se.split('-'))
            panels.append(('Mac', c, s - 300, e + 300, f'{"ABCD"[len(panels)]}  shared word AC:E9 E3 E31 E3 E31 at {c.replace("C_mac_", "")}', 'AC'))
    cat = {G: pd.read_csv(f'{ROOT}/run/cat59/59_catalogue_{G}.tsv', sep='\t', usecols=['run_id', 'chrom', 'start0', 'end', 'family']) for G in ('Gar', 'Mac')}
    te = {G: pd.read_csv(f'{OUT}/work/te_{G}.tsv', sep='\t') for G in ('Gar', 'Mac')}
    occ = {G: pd.read_csv(f'{OUT}/work/occ_{G}.tsv', sep='\t', keep_default_na=False) for G in ('Gar', 'Mac')}
    cop = {G: pd.read_csv(f'{ROOT}/extras/compounds_v4/{G}_element_copies.tsv', sep='\t', usecols=['element', 'chrom', 'start0', 'end']) for G in ('Gar', 'Mac')}
    fig, axes = plt.subplots(len(panels), 1, figsize=(10, 2.3 * len(panels) + 0.6))
    plt.rcParams.update({'font.size': 10})
    fig.suptitle('Micro_AC / LowC_AC runs, E elements and TE fragments: example loci', fontsize=14)
    ECOL = {}; CCOL = {}; ccols = ['#4E79A7', '#E15759', '#59A14F', '#F28E2B', '#B07AA1', '#86BCB6', '#8C6D31']
    ecols = ['#59A14F', '#EDC948', '#76B7B2', '#FF9DA7', '#8CD17D', '#D37295', '#9C755F', '#A0CBE8', '#FFBE7D']
    for ax, (G, c, s, e, title, motif) in zip(axes, panels):
        sp = 'C. gariepinus' if G == 'Gar' else 'C. macrocephalus'
        ax.set_title(title + '   ' + r'$\it{' + sp.replace(' ', r'\ ') + '}$', fontsize=12, loc='left')
        handles = {}
        # runs (y 3)
        rr = cat[G][(cat[G].chrom == c) & (cat[G].end > s) & (cat[G].start0 < e)]
        for _, r in rr.iterrows():
            kk = 'Micro_AC' if r.family.endswith('Micro_AC') else 'LowC_AC' if r.family.endswith('LowC_AC') else 'other'
            h = ax.barh(3, r.end - r.start0, left=r.start0, height=0.6, color=RUNCOL[kk])
            handles[f'satellite run: {G}Sat{kk}' if kk != 'other' else 'satellite run: other family'] = h
        # TE (y 2)
        tt = te[G][(te[G].chrom == c) & (te[G].end > s) & (te[G].start0 < e)]
        for _, t in tt.iterrows():
            kk = tecls(t['class'])
            h = ax.barh(2, t.end - t.start0, left=t.start0, height=0.6, color=TECOL[kk], alpha=0.85, edgecolor='white')
            handles[f'EDTA TE fragment: {kk}'] = h
        # one label per TE family (its merged span in the window), only if wide enough and not colliding
        spans = tt.assign(a=tt.start0.clip(lower=s), b=tt.end.clip(upper=e)).groupby('family').agg(a=('a', 'min'), b=('b', 'max'))
        spans['w'] = spans.b - spans.a; last = -1e18
        for fam, z in spans.sort_values('a').iterrows():
            mid = (z.a + z.b) / 2
            if z.w > (e - s) * 0.12 and mid - last > (e - s) * 0.16:
                ax.text(mid, 2.42, fam, ha='center', va='bottom', fontsize=8); last = mid
        # E-survey (y 1)
        oo = occ[G][(occ[G].chrom == c) & (occ[G].end > s) & (occ[G].start0 < e)]
        top = list(oo.element.value_counts().index[:5])
        for _, o in oo.iterrows():
            col = ECOL.setdefault(o.element, ecols[len(ECOL) % len(ecols)]) if o.element in top else '#3B3B3B'
            lab = f'E-survey: {o.element}' if o.element in top else 'E-survey: other families'
            handles[lab] = ax.barh(1, max(o.end - o.start0, (e - s) / 400), left=o.start0, height=0.6, color=col)
        # compounds_v4 copies (y 0)
        cc = cop[G][(cop[G].chrom == c) & (cop[G].end > s) & (cop[G].start0 < e)]
        topc = list(cc.element.value_counts().index[:5])
        for _, o in cc.iterrows():
            col = CCOL.setdefault(o.element, ccols[len(CCOL) % len(ccols)]) if o.element in topc else '#BAB0AC'
            lab = f'compounds_v4 copy: {o.element}' if o.element in topc else 'compounds_v4 copy: other elements'
            handles[lab] = ax.barh(0, max(o.end - o.start0, (e - s) / 400), left=o.start0, height=0.6, color=col)
        ax.set_yticks([0, 1, 2, 3]); ax.set_yticklabels(['compounds v4\nelements', 'E-survey\noccurrences', 'EDTA TE', 'satellite\nruns'], fontsize=10)
        ax.set_xlim(s, e); ax.set_ylim(-0.6, 3.6)
        ax.set_xlabel(f'Position on {c} (bp)', fontsize=11); ax.tick_params(axis='x', labelsize=10)
        ax.ticklabel_format(axis='x', style='plain', useOffset=False)
        ax.legend(handles.values(), handles.keys(), fontsize=8, loc='upper left', bbox_to_anchor=(1.01, 1.0), frameon=False)
    fig.text(0.01, 0.005, 'Key: tracks are coordinate overlaps only (no sequence homology). A/B: the recurrent E-in-TE pairing of each genome (Q2).\n'
             'C/D: two independent loci sharing one compounds_v4 element word (Q3). Same element = same colour in all panels.\n'
             'Sources: run/cat59, EDTA TEanno gff3, e_survey_2026-11-20 occurrences, compounds_v4 element copies; int_figure.py 2026-11-21.', fontsize=8, va='bottom')
    fig.tight_layout(rect=(0, 0.05, 1, 0.97))
    fig.savefig(f'{OUT}/EXAMPLES_microAC_TE_E_{D}.pdf'); fig.savefig(f'{OUT}/EXAMPLES_microAC_TE_E_{D}.png', dpi=P.DPI)
    for p in panels:
        print(p)

if __name__ == '__main__':
    main()
