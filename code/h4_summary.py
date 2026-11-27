"""h4_summary.py (2026-11-21; H4 lane, own-sequence covariate + report numbers). Reads h4_analyse.py tables.
Own-sequence covariate: for each element, the motifs of every perfect 1-6 bp run >= max(6, 2p) bp inside it or touching an end
(element_motifs) and the dominant internal motif (own_motif). A flank substrate equal to an edge motif or to the internal motif can simply
continue the element's own sequence ('self-continuation'); other substrates are 'foreign'. Per significant cell
(main families, residual > 0, q_NEGshuffle < 0.05, above NEG- matched, q < 0.05) the cell is labelled self / foreign.
Outputs (RESULTS/): H4_significant_cells.tsv, H4_family_overview.tsv (per family x genome: loci, top substrates, share self-
continuation, substrates >= 3 loci, v4 classes), printed numbers for REPORT.txt.
usage: python -E -P h4_summary.py   (no arguments)"""
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/code')
import h4_measure as HM
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; EX = f'{V9}/extras'
R = f'{EX}/hypotheses_2026-11-21/H4_E_substrate/RESULTS'


def edge_motifs(s):
    """motifs of perfect runs >= max(6, 2p) bp that start at the first base or end at the last base of the element"""
    out = set()
    for p in range(1, 7):
        for part in (s[:14], s[-14:][::-1]):  # right end read backwards; canon() is rotation/strand invariant, reversal is not -> re-reverse
            u = part[:p]
            if len(HM.primitive(u)) != p: continue
            L = p
            while L < len(part) and part[L] == part[L - p]: L += 1
            if L >= max(6, 2 * p):
                run = part[:L] if part == s[:14] else part[:L][::-1]
                out.add(f'({HM.canon(run[:p])})n')
    return out


def internal_motifs(s):
    """motifs of every perfect run >= max(6, 2p) bp anywhere inside the element (p = 1-6, primitive)"""
    out = set()
    for p in range(1, 7):
        i = 0
        while i + p <= len(s):
            u = s[i:i + p]; L = p
            while i + L < len(s) and s[i + L] == s[i + L - p]: L += 1
            if L >= max(6, 2 * p) and len(HM.primitive(u)) == p: out.add(f'({HM.canon(u)})n')
            i += max(1, L - p + 1) if L >= max(6, 2 * p) else 1
    return out


def main():
    ans = pd.read_csv(f'{EX}/e_survey_2026-11-20/element_answers.tsv', sep='\t').drop_duplicates('element')
    edges = {e: edge_motifs(s) | internal_motifs(s) for e, s in zip(ans.element, ans.sequence)}  # edge + any internal perfect-run motif
    C = pd.read_csv(f'{R}/H4_family_substrate_cells.tsv', sep='\t')
    C['element_motifs'] = C.element.map(lambda e: ';'.join(sorted(edges.get(e, set()))))
    C['self_continuation'] = [(s == o) or (s in edges.get(e, set())) for e, s, o in zip(C.element, C.substrate, C.own_motif)]
    sig = C[(C.set == 'main') & (C.std_residual > 0) & (C.q_NEGshuffle < 0.05) & (C.q_NEGmatched < 0.05) & (C.obs_over_NEGmatched > 1)]
    sig.to_csv(f'{R}/H4_significant_cells.tsv', sep='\t', index=False)
    rows = []
    for G in ('Gar', 'Mac'):
        L = pd.read_csv(f'{R}/H4_{G}_loci.tsv.gz', sep='\t')
        try: X = pd.read_csv(f'{R}/H4_{G}_loci_v4xref.tsv.gz', sep='\t').set_index('locus').v4_class.fillna('')
        except FileNotFoundError: X = pd.Series(dtype=str)
        for fam, g in L.groupby('element'):
            sc = g.sub2.value_counts(); own = g.own_motif.iat[0]; ed = edges.get(fam, set())
            mot = g[g.sub2.str.startswith('(')]
            selfc = mot.sub2.isin(ed | {own}).mean() if len(mot) else np.nan
            subs3 = [s for s, n in g.substrate.value_counts().items() if n >= 3 and s not in ('none', 'complex')]
            rows.append({'genome': G, 'element': fam, 'low_information': bool(g.low_info.iat[0]), 'own_motif': own, 'element_motifs': ';'.join(sorted(ed)),
                         'loci': len(g), 'top_substrates': ';'.join(f'{k}:{v}' for k, v in sc.head(4).items()),
                         'share_motif_loci': round(len(mot) / len(g), 3), 'share_self_continuation_among_motif_loci': round(selfc, 3) if selfc == selfc else np.nan,
                         'substrates_ge3_loci': len(subs3), 'foreign_substrates_ge3_loci': len([s for s in subs3 if s not in ed and s != own]),
                         'v4_classes': ';'.join(f'{k}:{v}' for k, v in X.reindex(g.locus).fillna('').pipe(lambda x: x[x != '']).value_counts().items())})
    F = pd.DataFrame(rows); F.to_csv(f'{R}/H4_family_overview.tsv', sep='\t', index=False)
    pd.set_option('display.width', 250); pd.set_option('display.max_rows', 200); pd.set_option('display.max_colwidth', 60)
    print('significant cells', sig.groupby('genome').size().to_dict(), 'self', sig.groupby('genome').self_continuation.sum().to_dict())
    print(sig[['genome', 'element', 'own_motif', 'element_motifs', 'substrate', 'family_loci', 'observed_loci', 'std_residual', 'odds_ratio_vs_other_families',
               'obs_over_NEGmatched', 'q_NEGshuffle', 'q_NEGmatched', 'self_continuation']].sort_values(['genome', 'std_residual'], ascending=[True, False]).to_string())
    m = F[(~F.low_information) & (F.loci >= 10)]
    print(m.sort_values(['genome', 'loci'], ascending=[True, False]).to_string())
    print('main families >=10 loci', m.groupby('genome').size().to_dict(), 'with >=2 substrates', m[m.substrates_ge3_loci >= 2].groupby('genome').size().to_dict(),
          'with >=2 foreign', m[m.foreign_substrates_ge3_loci >= 2].groupby('genome').size().to_dict())
    li = F[(F.low_information) & (F.loci >= 10)]
    print('lowinfo families >=10 loci', li.groupby('genome').size().to_dict(), 'with >=2 substrates', li[li.substrates_ge3_loci >= 2].groupby('genome').size().to_dict())
    print('median self-continuation share (main, >=10 motif loci)', m[m.share_motif_loci * m.loci >= 10].groupby('genome').share_self_continuation_among_motif_loci.median().to_dict())


if __name__ == '__main__':
    main()
