"""h4_v4xref.py (2026-11-21; H4 lane, compounds_v4 cross-reference). Adds the v4 catalogue class to H4 loci and families.
For every H4 locus (RESULTS/H4_{G}_loci.tsv.gz, E-survey family locus) the overlapping compounds_v4 catalogue block
(extras/compounds_v4/catalogue/catalogue_all.tsv; class CONFIRMED / CANDIDATE / UNRESOLVED) is looked up by coordinates, and the
v4 element ids whose copies (extras/compounds_v4/{G}_element_copies.tsv) overlap the locus by >= 50 % of the copy. The v3 element
ids of those copies are recovered through {G}_idmap_v3_to_v4.tsv (v4 -> v3, may be several).
Outputs (RESULTS/): H4_{G}_loci_v4xref.tsv.gz (locus + v4_block, v4_class, v4_elements, v3_elements_via_idmap) and
H4_family_v4xref.tsv (per element family x genome: loci in v4 blocks by class, top v4 element ids); the column 'v4_class_of_loci'
is also added to copies of H4_multi_substrate_families.tsv and H4_Gar_vs_Mac.tsv written as *_v4xref.tsv.
usage: python -E -P h4_v4xref.py   (no arguments)"""
import collections
import numpy as np
import pandas as pd
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; EX = f'{V9}/extras'; C4 = f'{EX}/compounds_v4'
R = f'{EX}/hypotheses_2026-11-21/H4_E_substrate/RESULTS'


def main():
    cat = pd.read_csv(f'{C4}/catalogue/catalogue_all.tsv', sep='\t', comment='#')
    fam_rows = []; famcls = {}
    for G in ('Gar', 'Mac'):
        L = pd.read_csv(f'{R}/H4_{G}_loci.tsv.gz', sep='\t')
        cp = pd.read_csv(f'{C4}/{G}_element_copies.tsv', sep='\t', usecols=['motif', 'element', 'block', 'chrom', 'start0', 'end'])
        idm = pd.read_csv(f'{C4}/{G}_idmap_v3_to_v4.tsv', sep='\t'); v4to3 = idm.groupby('v4_element').v3_element.agg(lambda x: ','.join(sorted(set(x))))
        cg = cat[cat.genome == G]
        L['v4_block'] = ''; L['v4_class'] = ''; L['v4_elements'] = ''; L['v3_elements_via_idmap'] = ''
        for chrom, idx in L.groupby('chrom').groups.items():
            b = cg[cg.chrom == chrom].sort_values('start0'); c = cp[cp.chrom == chrom].sort_values('start0')
            bs, be = b.start0.values, b.end.values; cs, ce = c.start0.values, c.end.values; cem = np.maximum.accumulate(ce) if len(ce) else ce
            bem = np.maximum.accumulate(be) if len(be) else be
            for i in idx:
                a0, a1 = L.at[i, 'start0'], L.at[i, 'end']
                j = np.searchsorted(bs, a1) - 1; hits = []
                while j >= 0 and bem[j] > a0:
                    if be[j] > a0: hits.append(j)
                    j -= 1
                if hits:
                    order = {'CONFIRMED': 0, 'CANDIDATE': 1, 'UNRESOLVED': 2}; hb = sorted(hits, key=lambda k: order.get(b['class'].iat[k], 3))[0]
                    L.at[i, 'v4_block'] = f"{b.motif.iat[hb]}:{b.block.iat[hb]}"; L.at[i, 'v4_class'] = b['class'].iat[hb]
                j = np.searchsorted(cs, a1) - 1; els = set()
                while j >= 0 and cem[j] > a0:
                    ov = min(ce[j], a1) - max(cs[j], a0)
                    if ov >= 0.5 * (ce[j] - cs[j]): els.add(c.element.iat[j])
                    j -= 1
                if els:
                    L.at[i, 'v4_elements'] = ','.join(sorted(els)); L.at[i, 'v3_elements_via_idmap'] = ';'.join(v4to3.get(e, '') for e in sorted(els))
        L.to_csv(f'{R}/H4_{G}_loci_v4xref.tsv.gz', sep='\t', index=False)
        for fam, g in L.groupby('element'):
            cl = g.v4_class[g.v4_class != ''].value_counts(); el = collections.Counter(e for s in g.v4_elements if s for e in s.split(','))
            s = ';'.join(f'{k}:{v}' for k, v in cl.items()) or 'not in v4 blocks'; famcls[(G, fam)] = s
            fam_rows.append({'genome': G, 'element': fam, 'loci': len(g), 'loci_in_v4_blocks': int((g.v4_class != '').sum()), 'v4_class_of_loci': s,
                             'top_v4_elements': ';'.join(f'{k}:{v}' for k, v in el.most_common(5)),
                             'substrates_of_v4_CONFIRMED_or_CANDIDATE_loci': ';'.join(f'{k}:{v}' for k, v in g[g.v4_class.isin(['CONFIRMED', 'CANDIDATE'])].substrate.value_counts().items())})
    pd.DataFrame(fam_rows).to_csv(f'{R}/H4_family_v4xref.tsv', sep='\t', index=False)
    M = pd.read_csv(f'{R}/H4_multi_substrate_families.tsv', sep='\t'); M['v4_class_of_loci'] = [famcls.get((g, e), '') for g, e in zip(M.genome, M.element)]
    M.to_csv(f'{R}/H4_multi_substrate_families_v4xref.tsv', sep='\t', index=False)
    S = pd.read_csv(f'{R}/H4_Gar_vs_Mac.tsv', sep='\t')
    S['v4_class_of_loci_Gar'] = [famcls.get(('Gar', e), '') for e in S.element]; S['v4_class_of_loci_Mac'] = [famcls.get(('Mac', e), '') for e in S.element]
    S.to_csv(f'{R}/H4_Gar_vs_Mac_v4xref.tsv', sep='\t', index=False)
    print('v4 xref done')


if __name__ == '__main__':
    main()
