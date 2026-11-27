"""sm04_similarity_scattered_json.py (2026-11-23): per-locus feature vectors, distance matrices and hierarchical leaf orders per mode;
scattered / low-coherence locus diagnostic; compact SUPERMATRIX_DATA.json for the main session's page. Reads architecture_v49 (read-only),
E_PERIOD_TABLE / MODULE_TEST_RUNS (read-only) and this lane's RESULTS (sm03). Writes only RESULTS/ of this lane.
Modes (unclustered records kept; each mode its own matrix + order):
  composition  = 0.5 Bray-Curtis on family run-bp shares + 0.5 Bray-Curtis on seq_cluster shares (families without a cluster keep their own
                 token, so different-species loci share only seq_cluster tokens)
  module       = Jaccard on the token set {core-string tokens (level5 core_string)} + {E:<E family>} + {MOD:<E family with module support>};
                 loci without any token = no data
  physical     = 0.5 standardised Euclidean on 13 measured quantities (scaled by its 95th percentile, clipped at 1) + 0.5 cosine on
                 token-category trigrams of the fine grammar string (feature_strings.fine_string; categories: D dominant-family run,
                 O other satellite run, M micro/low-complexity run, G gene run, T TE, R RTE, I insert, N gap, U unannotated/other; with strand)
  transition   = cosine on sqrt(observed) of directed edges (assoc_edges_per_locus_fine); loci without edges = no data
  combined     = mean of the available mode distances per pair; n_modes per pair kept in the npz
Ordering: average linkage + optimal leaf ordering on loci with data; nearest neighbour, and cluster labels at k = 5 / 10 / 20 for reference.
usage: python sm04_similarity_scattered_json.py   (no arguments)"""
import os, json, gzip, pickle, collections, re, datetime
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, optimal_leaf_ordering, leaves_list, fcluster
from scipy.spatial.distance import squareform

V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
A = V9 + '/architecture_v49'; X = V9 + '/extras'
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(LANE, 'RESULTS'); WORK = os.path.join(RES, '_work')


def rd(p, **kw):
    return pd.read_csv(p, sep='\t', comment='#', dtype=str, keep_default_na=False, **kw)


def bray(M):
    M = np.asarray(M, float); s = M.sum(1, keepdims=True); s[s == 0] = 1; P = M / s
    D = np.zeros((len(P), len(P)))
    for i in range(len(P)):
        D[i] = np.abs(P - P[i]).sum(1) / 2
    return D


def cosd(M):
    M = np.asarray(M, float); n = np.linalg.norm(M, axis=1, keepdims=True); has = n[:, 0] > 0; n[n == 0] = 1; U = M / n
    D = 1 - np.clip(U @ U.T, -1, 1); D[~has, :] = np.nan; D[:, ~has] = np.nan; np.fill_diagonal(D, 0)
    D[~has, ~has] = np.nan
    return D


def main():
    S = pickle.load(open(WORK + '/state_matrix.pkl', 'rb'))
    loci = S['loci']; ids = list(loci.locus_id); n = len(ids); ix = {l: i for i, l in enumerate(ids)}
    G_of = dict(zip(loci.locus_id, loci.species))
    L = rd(A + '/loci.tsv').set_index('locus_id').loc[ids]
    l5 = rd(A + '/level5_loci.tsv').set_index('locus_id').loc[ids]
    l1 = rd(A + '/level1_runs.tsv'); l1r = l1[l1.kind.isin(['RUN', 'GENE'])].copy(); l1r['bp_i'] = l1r.bp.astype(int)
    nom = rd(V9 + '/run/runs_of_record/satellite_family_nomenclature.tsv'); seqcl = {(r.haplotype, r.family): r.seq_cluster for r in nom.itertuples()}
    modes = {}
    # ---------------- composition
    fams = sorted(set(zip(l1r.genome, l1r.family)))
    fi = {k: i for i, k in enumerate(fams)}
    Mf = np.zeros((n, len(fams)))
    for r in l1r.itertuples(): Mf[ix[r.locus_id], fi[(r.genome, r.family)]] += r.bp_i
    ctok = {}
    for (G, fm) in fams:
        c = seqcl.get((G, fm), 'none'); ctok[(G, fm)] = c if c not in ('none', 'na', 'unassigned', '') else f'{G}:{fm}'
    cl = sorted(set(ctok.values())); ci = {k: i for i, k in enumerate(cl)}
    Mc = np.zeros((n, len(cl)))
    for (G, fm), j in fi.items(): Mc[:, ci[ctok[(G, fm)]]] += Mf[:, j]
    modes['composition'] = 0.5 * bray(Mf) + 0.5 * bray(Mc)
    # ---------------- module / composite
    E = pd.read_csv(X + '/E_period_modules_2026-11-23/RESULTS/E_PERIOD_TABLE_2026-11-23.tsv.gz', sep='\t', comment='#', dtype=str, keep_default_na=False, usecols=['species', 'LG', 'E_family', 'E_start', 'E_end'])
    MT = rd(X + '/E_period_modules_2026-11-23/RESULTS/MODULE_TEST_RUNS_2026-11-23.tsv')
    LI = collections.defaultdict(list)
    for r in L.reset_index().itertuples(): LI[(r.genome, r.chrom)].append((int(r.start0), int(r.end), r.locus_id))
    import bisect
    LS = {k: sorted(v) for k, v in LI.items()}; LSS = {k: [a for a, b, c in v] for k, v in LS.items()}

    def place(G, c, a, b):
        v = LS.get((G, c))
        if not v: return ''
        m = (int(a) + int(b)) // 2; j = bisect.bisect_right(LSS[(G, c)], m) - 1
        return v[j][2] if j >= 0 and m < v[j][1] else ''
    tok = collections.defaultdict(set)
    for g, c, a, b, ef in zip(E.species, E.LG, E.E_start, E.E_end, E.E_family):
        l_ = place(g, c, a, b)
        if l_: tok[l_].add('E:' + ef)
    for g, c, a, b, ef, mc in zip(MT.species, MT.LG, MT.span_start0, MT.span_end, MT.E_family, MT.module_call):
        l_ = place(g, c, a, b)
        if l_ and mc == 'module support': tok[l_].add('MOD:' + ef)
    for l_ in ids:
        if int(float(l5.at[l_, 'L3_units'] or 0)) >= 2 and l5.at[l_, 'core_string']:
            for t in l5.at[l_, 'core_string'].split(): tok[l_].add('CORE:' + G_of[l_] + ':' + t)
    D = np.full((n, n), np.nan)
    for i, a in enumerate(ids):
        if not tok[a]: continue
        for j in range(i, n):
            b = ids[j]
            if not tok[b]: continue
            u = len(tok[a] | tok[b]); D[i, j] = D[j, i] = 1 - len(tok[a] & tok[b]) / u
    modes['module'] = D
    # ---------------- physical + grammar
    num = pd.DataFrame(index=ids)
    num['log_span'] = np.log10(L.span_bp.astype(float)); num['rel_span'] = L.rel_span.astype(float)
    num['log_runs_eff'] = np.log1p(L.n_runs_eff.astype(float)); num['log_int_100kb'] = np.log1p(pd.to_numeric(L.int_per_100kb, errors='coerce').fillna(0))
    for c in ('unit_regularity', 'interruption_regularity', 'same_sequence_share', 'gene_share', 'dominant_family_share', 'variant2_share', 'strand_minor_run_share', 'RTE_share'):
        num[c] = pd.to_numeric(L[c], errors='coerce').fillna(0)
    num['log_units'] = np.log1p(pd.to_numeric(l5.L3_units, errors='coerce').fillna(0))
    Z = (num - num.mean()) / num.std(ddof=0).replace(0, 1)
    Zv = Z.values; De = np.sqrt(((Zv[:, None, :] - Zv[None, :, :]) ** 2).sum(-1)); q = np.percentile(De[np.triu_indices(n, 1)], 95); De = np.clip(De / q, 0, 1)
    fs = rd(A + '/feature_strings.tsv').set_index('locus_id').loc[ids]

    def cat(t, dom):
        s = t[-1] if t and t[-1] in '+-.' else ''
        b = t[:-1] if s else t
        if b.startswith('assembly_gap'): c = 'N'
        elif b.startswith('TE_'): c = 'T'
        elif b.startswith('RTE'): c = 'R'
        elif b.startswith(('INS', 'insert')): c = 'I'
        elif b.split('.')[0] == dom: c = 'D'
        elif 'Micro_' in b or 'LowC_' in b: c = 'M'
        elif re.match(r'^(Gar|Mac)Sat', b): c = 'O'
        elif b.startswith(('tRNA', 'gene', '5S', 'snRNA', 'rRNA', 'Histone')): c = 'G'
        else: c = 'U'
        return c + (s if s in '+-' else '')
    tri = []
    for l_ in ids:
        dom = L.at[l_, 'dominant_family']; toks = [cat(t, dom) for t in fs.at[l_, 'fine_string'].split()]
        tri.append(collections.Counter('|'.join(toks[i:i + 3]) for i in range(max(0, len(toks) - 2))) if len(toks) >= 3 else collections.Counter({'|'.join(toks): 1}))
    keys = sorted(set().union(*tri)); ki = {k: i for i, k in enumerate(keys)}
    Mg = np.zeros((n, len(keys)))
    for i, c in enumerate(tri):
        for k, v in c.items(): Mg[i, ki[k]] = v
    Dg = cosd(np.sqrt(Mg)); Dg = np.nan_to_num(Dg, nan=1.0)
    modes['physical'] = 0.5 * De + 0.5 * Dg
    # ---------------- transitions
    ae = rd(A + '/assoc_edges_per_locus_fine.tsv')
    ek = sorted(set(ae.edge)); ei = {k: i for i, k in enumerate(ek)}
    Mt = np.zeros((n, len(ek)))
    for r in ae.itertuples():
        if r.locus_id in ix: Mt[ix[r.locus_id], ei[r.edge]] += float(r.observed)
    modes['transition'] = cosd(np.sqrt(Mt))
    # ---------------- combined
    stack = np.stack([modes[k] for k in ('composition', 'module', 'physical', 'transition')])
    nm = np.sum(~np.isnan(stack), axis=0)
    with np.errstate(invalid='ignore'):
        modes['combined'] = np.nanmean(stack, axis=0)
    # ---------------- orders
    summ = []; orders = {}
    for m, Dm in modes.items():
        has = ~np.all(np.isnan(Dm) | (np.eye(n) == 1), axis=1)
        idx = np.where(has)[0]
        sub = Dm[np.ix_(idx, idx)].copy(); sub = np.nan_to_num(sub, nan=1.0); sub = (sub + sub.T) / 2; np.fill_diagonal(sub, 0)
        cond = squareform(sub, checks=False)
        Zl = linkage(cond, 'average'); Zl = optimal_leaf_ordering(Zl, cond); lv = leaves_list(Zl)
        cuts = {k: fcluster(Zl, k, 'maxclust') for k in (5, 10, 20)}
        rows = []
        for o, li in enumerate(lv):
            gi = idx[li]; d = sub[li].copy(); d[li] = np.inf; nn = int(np.argmin(d))
            rows.append(dict(order=o + 1, locus_id=ids[gi], species=G_of[ids[gi]], arch_class=L.iloc[gi].arch_class, dominant_family=L.iloc[gi].dominant_family,
                             nearest_neighbour=ids[idx[nn]], nn_distance=round(float(d[nn]), 4), nn_same_class=int(L.iloc[idx[nn]].arch_class == L.iloc[gi].arch_class),
                             nn_same_species=int(G_of[ids[idx[nn]]] == G_of[ids[gi]]), cluster_k5=int(cuts[5][li]), cluster_k10=int(cuts[10][li]), cluster_k20=int(cuts[20][li]), data='yes'))
        for gi in np.where(~has)[0]:
            rows.append(dict(order='', locus_id=ids[gi], species=G_of[ids[gi]], arch_class=L.iloc[gi].arch_class, dominant_family=L.iloc[gi].dominant_family, nearest_neighbour='', nn_distance='', nn_same_class='', nn_same_species='', cluster_k5='', cluster_k10='', cluster_k20='', data='no data for this mode'))
        od = pd.DataFrame(rows)
        with open(RES + f'/similarity_{m}_order.tsv', 'w', newline='\n') as fh:
            fh.write(f'# similarity mode {m}: average linkage + optimal leaf ordering over {len(idx)} loci with data ({n - len(idx)} without); definition in code/sm04_similarity_scattered_json.py docstring; clusters k5/k10/k20 are reference cuts only\n')
            od.to_csv(fh, sep='\t', index=False)
        orders[m] = [ix[x] for x in od[od.data == 'yes'].locus_id]
        dd = od[od.data == 'yes']
        summ.append(dict(mode=m, loci_with_data=len(idx), nn_same_class_share=round(dd.nn_same_class.astype(int).mean(), 3), nn_same_species_share=round(dd.nn_same_species.astype(int).mean(), 3),
                         median_distance=round(float(np.median(cond)), 3)))
    np.savez_compressed(RES + '/similarity_distance_matrices.npz', loci=np.array(ids), **{m: v.astype(np.float32) for m, v in modes.items()}, combined_n_modes=nm.astype(np.int8),
                        physical_numeric_columns=np.array(list(num.columns)))
    pd.DataFrame(summ).to_csv(RES + '/similarity_modes_summary.tsv', sep='\t', index=False)
    # ---------------- scattered / low-coherence diagnostic
    ax = rd(A + '/axes_loci.tsv').set_index('locus_id')
    sel = [l_ for l_ in ids if L.at[l_, 'arch_class'] == 'S' or ax.at[l_, 'axis_A_organisation'] == 'scattered' or float(L.at[l_, 'rel_span'] or 0) < 0.30]
    cell = S['cell']
    rows = []
    for l_ in sel:
        r = L.loc[l_]; span = int(r.span_bp)
        rr = l1r[l1r.locus_id == l_].copy(); rr['a'] = rr.start0.astype(int); rr['b'] = rr.end.astype(int); rr = rr.sort_values('a')
        lens = rr.bp_i.values
        iv = []
        for a, b in zip(rr.a, rr.b):
            if iv and a <= iv[-1][1]: iv[-1][1] = max(iv[-1][1], b)
            else: iv.append([a, b])
        gaps = np.array([iv[i + 1][0] - iv[i][1] for i in range(len(iv) - 1)]) if len(iv) > 1 else np.array([])
        tb = sum(b - a for a, b in iv)
        fb = rr.groupby('family').bp_i.sum().sort_values(ascending=False); sb = rr.groupby('subfamily').bp_i.sum().sort_values(ascending=False)
        nr = len(rr); fc = rr.family.value_counts(); scn = rr.subfamily.value_counts()
        pairs = nr * (nr - 1) / 2
        same_f = sum(v * (v - 1) / 2 for v in fc.values) / pairs if pairs else np.nan
        same_s = sum(v * (v - 1) / 2 for v in scn.values) / pairs if pairs else np.nan
        strand_major = rr.groupby('strand_relative_to_satellite').bp_i.sum().max() / max(rr.bp_i.sum(), 1)
        reg = {}
        for d in (5000, 10000, 20000, 50000):
            grp = 1; gbp = [iv[0][1] - iv[0][0]] if iv else [0]
            for i, g in enumerate(gaps):
                if g > d: grp += 1; gbp.append(0)
                gbp[-1] += iv[i + 1][1] - iv[i + 1][0]
            reg[d] = (grp, max(gbp) / max(tb, 1))
        nu = int(float(l5.at[l_, 'L3_units'] or 0)); rsp = r.recurrent_spacer; ureg = float(r.unit_regularity or 0)
        if nu >= 4:
            ho = 'assessed absence of a recurrent unit (>= 4 units; recurrent spacer and regular-period tests negative)' if rsp in ('0', '') and ureg < 0.7 else 'higher-order unit detected (recurrent spacer or regular period)'
        else:
            ho = f'insufficient information ({nu} composite units; tests need >= 4)'
        dfs = fb.iloc[0] / fb.sum() if len(fb) else 0
        if dfs >= 0.9 and strand_major >= 0.9: sup = 'family- and strand-coherent (one family >= 90 % of run bp, >= 90 % of run bp on one strand)'
        elif dfs >= 0.9: sup = 'family-coherent, mixed strand'
        else: sup = 'mixed families: grouping by co-location only'
        rows.append(dict(locus_id=l_, species=G_of[l_], chrom=r.chrom, start0=r.start0, end=r.end, arch_class=r.arch_class, axis_A=ax.at[l_, 'axis_A_organisation'], A_ambiguous=ax.at[l_, 'ambiguous_axes'],
                         selection='class S' if r.arch_class == 'S' else ('axis A scattered' if ax.at[l_, 'axis_A_organisation'] == 'scattered' else 'run share of span < 0.30'),
                         span_bp=span, tandem_run_bp=tb, tandem_bp_share_of_span=round(tb / span, 3), n_runs=nr,
                         run_len_median=int(np.median(lens)) if nr else '', run_len_IQR=f'{int(np.percentile(lens, 25))}-{int(np.percentile(lens, 75))}' if nr else '', run_len_min=int(lens.min()) if nr else '', run_len_max=int(lens.max()) if nr else '',
                         inter_run_median=int(np.median(gaps)) if len(gaps) else '', inter_run_IQR=f'{int(np.percentile(gaps, 25))}-{int(np.percentile(gaps, 75))}' if len(gaps) else '', inter_run_max=int(gaps.max()) if len(gaps) else '',
                         n_families=len(fb), dominant_family=fb.index[0] if len(fb) else '', dominant_family_bp_share=round(dfs, 3), top_subfamily=sb.index[0] if len(sb) else '', top_subfamily_bp_share=round(sb.iloc[0] / sb.sum(), 3) if len(sb) else '',
                         run_pairs_same_family_share=round(same_f, 3) if pairs else '', run_pairs_same_subfamily_share=round(same_s, 3) if pairs else '', major_strand_bp_share=round(strand_major, 3),
                         groups_at_5kb=reg[5000][0], groups_at_10kb=reg[10000][0], groups_at_20kb=reg[20000][0], groups_at_50kb=reg[50000][0], largest_group_bp_share_20kb=round(reg[20000][1], 3), largest_group_bp_share_50kb=round(reg[50000][1], 3),
                         L3_units=nu, recurrent_spacer=rsp, unit_regularity=r.unit_regularity, same_sequence_share=r.same_sequence_share, higher_order_unit_status=ho, grouping_support=sup,
                         sequence_relation_among_runs='family / subfamily membership only (copy-level run-to-run comparison NOT_ANALYZED)', run_pair_state=cell[(l_, 'X04')][0],
                         short_unit_runs_state=cell[(l_, 'SQ01')][0], E_state=cell[(l_, 'SQ03')][0], gap_note=('Gar detgaps mismatch' if G_of[l_] == 'Gar' and int(r.n_assembly_gaps or 0) else '')))
    sd = pd.DataFrame(rows)
    with open(RES + '/scattered_loci_diagnostic.tsv', 'w', newline='\n') as fh:
        fh.write('# scattered / low-coherence loci (class S, axis A scattered, or runs < 30 % of span); a satellite-containing interval is NOT a continuous array: tandem_bp_share_of_span gives the tandem share; regrouping = single linkage of runs at inter-run distance <= d (5/10/20/50 kb), computed here from level1 run coordinates (levels_sweep.tsv has no merge-distance sweep); v4.9 coordinates\n')
        sd.to_csv(fh, sep='\t', index=False)
    # ---------------- JSON
    fd = S['fd']; codes = S['codes']
    ch = {'VALIDATED': 'V', 'OBSERVED_NOT_VALIDATED': 'O', 'TESTED_NOT_DETECTED': 'A', 'UNRESOLVED': 'U', 'NOT_ANALYZED': 'T', 'NOT_APPLICABLE': 'N'}
    gaps_r = rd(RES + '/research_gaps_ranked.tsv')
    data = dict(version='supermatrix_all_loci_2026-11-23 v1', generated=datetime.datetime.now().strftime('%Y-%m-%d %H:%M'), coord_version='v4.9 (v4.9b stopped at gdefs)',
                states={'V': 'VALIDATED (VAL)', 'O': 'OBSERVED_NOT_VALIDATED (OBS)', 'A': 'TESTED_NOT_DETECTED (ABS)', 'U': 'UNRESOLVED (UNR)', 'T': 'NOT_ANALYZED (TODO)', 'N': 'NOT_APPLICABLE (NA)'},
                features=[dict(code=r.feature_code, group=int(r.group), group_name=r.group_name, scale=r.scale, name=r.feature, required=r.required) for r in fd.itertuples()],
                loci=[dict(id=r.locus_id, sp=r.species, chrom=r.chrom, start=int(r.start0), end=int(r.end), cls=r.arch_class, sub=r.class_subtype, fam=r.dominant_family, cca=int(r.candidate_centromere_array), gene=int(r.gene_array_flag), runs=int(r.n_runs), units=int(r.n_units)) for r in loci.itertuples()],
                cells={l_: ''.join(ch[cell[(l_, k)][0]] for k in codes) for l_ in ids},
                values={l_: [cell[(l_, k)][1][:70] if cell[(l_, k)][0] != 'NOT_APPLICABLE' else '' for k in codes] for l_ in ids},
                orders={m: [ids[i] for i in v] for m, v in orders.items()},
                modes_summary=summ,
                top_gaps=[dict(rank=int(r.rank), feature=r.feature_code, state=r.state, next=r.next_analysis[:120], loci=int(r.n_loci), bp=int(r.bp_affected), unlocks=r.unlocks) for r in gaps_r.head(25).itertuples()],
                scattered=[dict(id=r.locus_id, share=r.tandem_bp_share_of_span, g20=r.groups_at_20kb, ho=r.higher_order_unit_status.split(' (')[0], sup=r.grouping_support.split(' (')[0]) for r in sd.itertuples()],
                sources='RESULTS/source_manifest.tsv; evidence ledger RESULTS/evidence.tsv.gz is authoritative')
    s = json.dumps(data, separators=(',', ':'))
    open(RES + '/SUPERMATRIX_DATA.json', 'w', encoding='utf-8').write(s)
    print('json bytes', len(s), 'scattered', len(sd)); print(pd.DataFrame(summ).to_string())


if __name__ == '__main__':
    main()
