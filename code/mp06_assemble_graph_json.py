#!/usr/bin/env python
"""mp06_assemble_graph_json.py - merge MSSP tables, index redundancy, I/S subtypes, significance graph, MSSP_DATA.json.

Run with no arguments: python code/mp06_assemble_graph_json.py     (after mp02, mp03, mp04, mp05)
Writes (RESULTS/): MSSP_WITHIN_<G>_2026-11-23.tsv.gz, MSSP_BETWEEN_<G>_2026-11-23.tsv.gz (G = Gar, Mac, cross), MSSP_NULLS_SUMMARY_2026-11-23.tsv,
 INDEX_REDUNDANCY_2026-11-23.tsv, I_S_SUBTYPES_2026-11-23.tsv (+ _STATS), MSSP_GRAPH_nodes_2026-11-23.tsv, MSSP_GRAPH_edges_2026-11-23.tsv, MSSP_DATA.json (< 2 MB)
Edge rule (fixed before looking at values): between-locus edge when >= 2 of {FCS_w (PN null), ROI_g (CN null), ASI (CN null), BSI (Markov null)} have q <= 0.05 and
 positive excess.  Subregion edge (within a locus): locus-level within test has q <= 0.05 in >= 1 of FCS_p / ROI_g / ASI AND the subregion pair has BSI > 0.
I / S subtypes: standardized profile + within-locus summaries; KMeans k = 2..5; stability = mean ARI over 100 subsamples (80 %) vs the full clustering; null = each feature
 column permuted independently (200 draws) -> silhouette; a subtype structure is reported only if silhouette > null 95th percentile AND stability >= 0.75.
"""
import os, sys, json, itertools, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mp_common import *
from scipy.stats import spearmanr
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score, adjusted_rand_score
D = '2026-11-23'


def rd(n, **k): return pd.read_csv(os.path.join(RES, n), sep='\t', **k)


def main():
    loci = load_loci().set_index('locus_id')
    prof = rd(f'RECURRENCE_PROFILE_{D}.tsv')
    # ---------------- merge tables, write per-genome files
    bt = rd(f'MSSP_BETWEEN_NULLS_{D}.tsv.gz')
    seq = pd.concat([rd(f'MSSP_BETWEEN_SEQ_{g}_{D}.tsv.gz') for g in ('Gar', 'Mac')], ignore_index=True)
    bt = bt.merge(seq.drop(columns=['species']), on=['A', 'B'], how='left')
    for c in ('SSI_jaccard', 'SSI_containment', 'BSI'):
        bt.loc[bt.scope_file.isin(['Gar', 'Mac']) & bt[c].isna(), c] = 0.0   # pairs sharing no sampled 16-mer: SSI = BSI = 0 by construction
    bt['sequence_indices_scope'] = np.where(bt.scope_file.isin(['Gar', 'Mac']), 'within-genome pairs (stage 1 all pairs; stage 2 candidates)', 'not computed for cross-genome pairs')
    for g in ('Gar', 'Mac', 'cross'):
        bt[bt.scope_file == g].to_csv(os.path.join(RES, f'MSSP_BETWEEN_{g}_{D}.tsv.gz'), sep='\t', index=False, compression='gzip')
    wt = pd.concat([rd(f'MSSP_WITHIN_TOKENS_{g}_{D}.tsv.gz') for g in ('Gar', 'Mac')], ignore_index=True)
    ws = rd(f'MSSP_WITHIN_SEQ_{D}.tsv.gz')
    wt['sub_i'] = wt.A.str.extract(r'#s(\d+)').astype(int); wt['sub_j'] = wt.B.str.extract(r'#s(\d+)').astype(int)
    wt = wt.merge(ws[['locus_id', 'sub_i', 'sub_j', 'BSI', 'n_blocks', 'block_identity', 'orientation_direct_share']], on=['locus_id', 'sub_i', 'sub_j'], how='left')
    wt['BSI'] = wt.BSI.fillna(0.0); wt['n_blocks'] = wt.n_blocks.fillna(0)
    for g in ('Gar', 'Mac'):
        wt[wt.species == g].to_csv(os.path.join(RES, f'MSSP_WITHIN_{g}_{D}.tsv.gz'), sep='\t', index=False, compression='gzip')
    wl = rd(f'MSSP_WITHIN_LOCUS_TEST_{D}.tsv'); wlsi = rd(f'MSSP_WITHIN_LSI_LOCUS_{D}.tsv')
    # ---------------- null summary
    rows = []
    idx = [('FCS_w', 'FCS_w_PN'), ('FCS_p', 'FCS_p_PN'), ('ROI_g', 'ROI_g_CN'), ('ROI_g', 'ROI_g_SN'), ('ROI_l', 'ROI_l_CN'), ('ROI_l', 'ROI_l_SN'), ('ASI', 'ASI_CN'), ('ASI', 'ASI_SN'),
           ('DSI', 'DSI_CN'), ('OSI', 'OSI_CN'), ('BSI', 'BSI'), ('SSI_blk', 'SSI_blk')]
    for sc, d in bt.groupby('scope_file'):
        for ix, nm in idx:
            pc, qc, ec = (f'{nm}_P', f'{nm}_q', f'{nm}_excess') if nm not in ('BSI', 'SSI_blk') else (f'{nm}_P', f'{nm}_q', f'{nm}_excess' if nm == 'BSI' else None)
            if pc not in d.columns: continue
            t = d[d[pc].notna()]
            rows.append(dict(scope=sc, index=ix, null_model={'PN': 'genome-pool resampling', 'CN': 'composition-preserving', 'SN': 'spatially constrained'}.get(nm.split('_')[-1], 'sequence-composition matched (order-2 Markov)'),
                             pairs_total=len(d), pairs_tested=len(t), q_le_0p05=int((t[qc] <= 0.05).sum()) if qc in t else '', share_sig=round(float((t[qc] <= 0.05).mean()), 3) if len(t) and qc in t else '',
                             median_observed=float(t[ix].median()) if len(t) else '', median_excess=float(t[ec].median()) if ec and ec in t and len(t) else '', unit_of_replication='locus pair'))
    pd.DataFrame(rows).to_csv(os.path.join(RES, f'MSSP_NULLS_SUMMARY_{D}.tsv'), sep='\t', index=False)
    # ---------------- redundancy
    cols = ['FCS_w', 'FCS_p', 'ASI', 'ROI_g', 'ROI_l', 'DSI', 'OSI', 'SSI_jaccard', 'BSI']
    red = []
    for scope, d in (('between loci, within genomes (all pairs with >= 3 components each)', bt[bt.scope_file.isin(['Gar', 'Mac']) & (bt.nA >= 3) & (bt.nB >= 3)]),
                     ('within loci, subregion pairs (>= 3 components each)', wt[(wt.nA >= 3) & (wt.nB >= 3)].rename(columns={'BSI': 'BSI'}))):
        cc = [c for c in cols if c in d.columns]
        for a, b in itertools.combinations(cc, 2):
            m = d[[a, b]].dropna()
            if len(m) > 10 and m[a].nunique() > 1 and m[b].nunique() > 1:
                r = spearmanr(m[a], m[b])
                red.append(dict(scope=scope, index_a=a, index_b=b, spearman=round(float(r.statistic), 3), n_pairs=len(m), redundant_abs_ge_0p8=abs(r.statistic) >= 0.8))
    RED = pd.DataFrame(red); RED.to_csv(os.path.join(RES, f'INDEX_REDUNDANCY_{D}.tsv'), sep='\t', index=False)
    # ---------------- I / S subtypes
    P = prof.set_index('locus_id')
    sm = wl.set_index('locus_id')
    lsi = wlsi.set_index('locus_id')
    feat = pd.DataFrame(index=P.index)
    feat['local_cov'] = P.local_cov; feat['block_cov'] = P.block_cov; feat['unexplained'] = P.unexplained_sequence_fraction
    feat['log_n_subregions'] = np.log1p(P.n_local_subregions); feat['log_block_families'] = np.log1p(P.n_block_families)
    feat['order_conservation'] = P.order_conservation; feat['spacing_cv'] = P.spacing_regularity_cv; feat['orientation_direct'] = P.orientation_direct_share
    feat['FCS_p_within'] = sm.FCS_p_mean_over_pairs; feat['ROI_g_within'] = sm.ROI_g_mean_over_pairs; feat['ASI_within'] = sm.ASI_mean_over_pairs; feat['LSI_within'] = lsi.LSI_mean_over_pairs
    sel = P.index[P.arch_class.isin(['I', 'S'])]
    X = feat.loc[sel].copy()
    miss = X.isna().mean().round(2).to_dict()
    X = X.fillna(X.median())
    Z = ((X - X.mean()) / X.std().replace(0, 1)).fillna(0).to_numpy()
    rng = np.random.default_rng(7)
    stats = []; best = None
    for k in range(2, 6):
        km = KMeans(k, n_init=10, random_state=1).fit(Z); sil = silhouette_score(Z, km.labels_)
        aris = []
        for _ in range(100):
            ix = rng.choice(len(Z), int(0.8 * len(Z)), replace=False)
            kb = KMeans(k, n_init=5, random_state=int(rng.integers(1e6))).fit(Z[ix])
            aris.append(adjusted_rand_score(km.labels_[ix], kb.labels_))
        nulls = []
        for _ in range(200):
            Zp = np.column_stack([rng.permutation(Z[:, j]) for j in range(Z.shape[1])])
            nulls.append(silhouette_score(Zp, KMeans(k, n_init=3, random_state=1).fit(Zp).labels_))
        q95 = float(np.quantile(nulls, 0.95)); ok = (sil > q95) and (np.mean(aris) >= 0.75)
        stats.append(dict(k=k, silhouette=round(sil, 3), null_silhouette_q95=round(q95, 3), stability_ARI_mean=round(float(np.mean(aris)), 3), supported=bool(ok), n_loci=len(Z), cluster_sizes=';'.join(map(str, np.bincount(km.labels_)))))
        if ok and (best is None or sil - q95 > best[1]): best = (k, sil - q95, km.labels_)
    ST = pd.DataFrame(stats); ST['missing_feature_share'] = json.dumps(miss); ST.to_csv(os.path.join(RES, f'I_S_SUBTYPES_STATS_{D}.tsv'), sep='\t', index=False)
    SUB = pd.DataFrame(dict(locus_id=sel, arch_class=P.loc[sel, 'arch_class'].values, species=P.loc[sel, 'species'].values))
    if best:
        SUB['subtype'] = [f'{c}.{l+1}' for c, l in zip(SUB.arch_class, best[2])]; stmt = f'k = {best[0]} subtypes supported (silhouette above the column-permutation null and stability >= 0.75)'
    else:
        SUB['subtype'] = 'none supported'; stmt = 'no subtype structure distinguishable from the tested null models (silhouette not above the column-permutation null 95th percentile and / or resampling stability < 0.75)'
    SUB['statement'] = stmt
    SUB.to_csv(os.path.join(RES, f'I_S_SUBTYPES_{D}.tsv'), sep='\t', index=False)
    print('I/S subtypes:', stmt); print(ST.to_string())
    # ---------------- graph
    def sig(r, c): return (r.get(c + '_q', 1) <= 0.05) and (r.get(c.replace('_PN', '').replace('_CN', '') if False else c + '_excess', 0) > 0)
    bt2 = bt.copy()
    s1 = (bt2.get('FCS_w_PN_q', 1) <= 0.05) & (bt2.get('FCS_w_PN_excess', 0) > 0)
    s2 = (bt2.get('ROI_g_CN_q', 1) <= 0.05) & (bt2.get('ROI_g_CN_excess', 0) > 0)
    s3 = (bt2.get('ASI_CN_q', 1) <= 0.05) & (bt2.get('ASI_CN_excess', 0) > 0)
    s4 = (bt2.get('BSI_q', 1) <= 0.05) & (bt2.get('BSI_excess', 0) > 0)
    bt2['n_sig_indices'] = s1.astype(int) + s2.astype(int) + s3.astype(int) + s4.astype(int)
    E = bt2[bt2.n_sig_indices >= 2].copy()
    E['edge_type'] = 'locus-locus'
    keepc = ['A', 'B', 'species', 'scope_file', 'n_sig_indices', 'FCS_w', 'FCS_w_PN_q', 'ROI_g', 'ROI_g_CN_q', 'ASI', 'ASI_CN_q', 'BSI', 'BSI_q', 'SSI_jaccard', 'DSI', 'OSI', 'edge_type']
    E = E[[c for c in keepc if c in E.columns]]
    # subregion edges
    sigloc = wl[((wl.get('FCS_p_q', 1) <= 0.05) | (wl.get('ROI_g_q', 1) <= 0.05) | (wl.get('ASI_q', 1) <= 0.05))].locus_id
    se = ws[ws.locus_id.isin(sigloc) & (ws.BSI > 0)].copy()
    se['A'] = se.locus_id + '#s' + se.sub_i.astype(str); se['B'] = se.locus_id + '#s' + se.sub_j.astype(str); se['edge_type'] = 'subregion-subregion'
    E2 = pd.concat([E, se[['A', 'B', 'species', 'BSI', 'n_blocks', 'edge_type']]], ignore_index=True)
    E2.to_csv(os.path.join(RES, f'MSSP_GRAPH_edges_{D}.tsv'), sep='\t', index=False)
    nodes = pd.DataFrame(dict(node=P.index, kind='locus', species=P.species.values, arch_class=P.arch_class.values, family=P.dominant_family.values, span_bp=P.span_bp.values))
    deg = pd.concat([E.A, E.B]).value_counts()
    nodes['degree_locus_edges'] = nodes.node.map(deg).fillna(0).astype(int)
    nodes.to_csv(os.path.join(RES, f'MSSP_GRAPH_nodes_{D}.tsv'), sep='\t', index=False)
    import networkx as nx
    Gx = nx.Graph(); Gx.add_nodes_from(nodes.node); Gx.add_edges_from(zip(E.A, E.B))
    comps = sorted(nx.connected_components(Gx), key=len, reverse=True)
    comp_rows = [dict(component=i + 1, n_loci=len(c), classes=';'.join(f'{k}:{v}' for k, v in pd.Series([P.loc[n, 'arch_class'] for n in c]).value_counts().items()),
                      species=';'.join(f'{k}:{v}' for k, v in pd.Series([P.loc[n, 'species'] for n in c]).value_counts().items())) for i, c in enumerate(comps) if len(c) >= 2]
    pd.DataFrame(comp_rows).to_csv(os.path.join(RES, f'MSSP_GRAPH_components_{D}.tsv'), sep='\t', index=False)
    print('graph: locus edges', len(E), '; subregion edges', len(se), '; components >= 2:', len(comp_rows), '; sizes', [r['n_loci'] for r in comp_rows[:10]])
    # ---------------- compact JSON
    ctrl = rd(f'CONTROLS_POS_NEG_recurrence_{D}.tsv')
    Ejs = E.sort_values(['n_sig_indices', 'BSI'], ascending=False).head(3000)
    dj = dict(meta=dict(date=D, coords='v4.9; Gar architecture tables from the FASTA-gap rerun (gaps.fromFASTA.bed)', note='exploratory; indices kept separate; no combined score; absence = not distinguishable from the tested null models'),
              profile=[dict(id=i, sp=r.species, cls=r.arch_class, cls49=r.arch_class_v49, fam=str(r.dominant_family), span=int(r.span_bp), loc=round(r.local_cov, 3), blk=round(r.block_cov, 3), unex=round(r.unexplained_sequence_fraction, 3),
                            ord=None if pd.isna(r.order_conservation) else round(r.order_conservation, 2), cv=None if pd.isna(r.spacing_regularity_cv) else round(r.spacing_regularity_cv, 2),
                            ori=None if pd.isna(r.orientation_direct_share) else round(r.orientation_direct_share, 2), qL=round(r.q_local_cov, 4), qB=round(r.q_block_cov, 4), lv=r.recurrence_levels)
                       for i, r in prof.set_index('locus_id').iterrows()],
              within=[dict(id=i, sub=int(r.n_subregions), FCS=None if pd.isna(r.get('FCS_p_mean_over_pairs')) else round(r.FCS_p_mean_over_pairs, 3), ROI=None if pd.isna(r.get('ROI_g_mean_over_pairs')) else round(r.ROI_g_mean_over_pairs, 3),
                           ASI=None if pd.isna(r.get('ASI_mean_over_pairs')) else round(r.ASI_mean_over_pairs, 3), qF=None if pd.isna(r.get('FCS_p_q')) else round(r.FCS_p_q, 4),
                           qR=None if pd.isna(r.get('ROI_g_q')) else round(r.ROI_g_q, 4), qA=None if pd.isna(r.get('ASI_q')) else round(r.ASI_q, 4)) for i, r in wl.set_index('locus_id').iterrows()],
              lsi=[dict(id=i, LSI=round(r.LSI_mean_over_pairs, 3), q=round(r.LSI_q, 4)) for i, r in lsi.iterrows()],
              edges=[{k: (None if (isinstance(v, float) and np.isnan(v)) else (round(v, 4) if isinstance(v, float) else v)) for k, v in rr.items()} for rr in Ejs.to_dict('records')],
              redundancy=RED.to_dict('records'), nulls_summary=pd.read_csv(os.path.join(RES, f'MSSP_NULLS_SUMMARY_{D}.tsv'), sep='\t').fillna('').to_dict('records'),
              controls=ctrl.round(3).to_dict('records'), subtypes=dict(statement=stmt, stats=ST.drop(columns=['missing_feature_share']).to_dict('records'), assignment=SUB[['locus_id', 'subtype']].to_dict('records')),
              components=comp_rows[:30])
    p = os.path.join(RES, 'MSSP_DATA.json'); json.dump(dj, open(p, 'w'), separators=(',', ':'))
    print('MSSP_DATA.json bytes', os.path.getsize(p))


if __name__ == '__main__':
    main()
