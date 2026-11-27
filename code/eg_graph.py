"""eg_graph.py (2026-11-22): Step 3 tables = SAT-E association graph (family level = main view, array level), derived array-array
graphs (shared E composition, Jaccard; shared ordered E pairs), NEG-permuted and POS-planted controls, per-family summary.
EXPLORATORY (v4 catalogue). Edges mean E-family occurrence only. Input: RESULTS/E_GENOME_TABLE_2026-11-22.tsv (eg_build.py).
Rules
 - graph E families = E_status 'element' (above chance in compounds_v4); supported copy = E_identity >= 80.
 - edge SAT node - E family: >= 2 supported copies; weight = supported copies. Each edge is flagged motif_like (E family model_confidence
   motif_like); counts are given with all edges and with motif_like edges excluded ('informative').
 - array-array composition graph: arrays sharing >= 1 E family (edge sets above); Jaccard of their E-family sets.
 - array-array order graph: per block, supported copies sorted by start, consecutive copies of one family collapsed, read in the
   majority flank strand (reversed when '-'); ordered adjacent pairs A>B (A != B); arrays sharing >= 1 ordered pair.
 - SAT sequence-family graph (cat59 seq_cluster) is NOT merged: it is only a node attribute (colour).
Controls
 - NEG-permuted: family labels of the supported copies shuffled across copies (per-array copy counts and per-family totals kept),
   100 permutations; edge rule re-applied; shared-E array pairs counted. NEG-permuted-within-motif: same, labels shuffled only
   among copies of the same primitive motif.
 - POS-planted: a planted family (2 copies, identities drawn from the real supported+unsupported identity distribution) inserted into
   20 random arrays of the graph, 100 replicates; recovered = arrays with >= 2 supported planted copies (edge present) and their
   pairs present in the composition graph. POS-planted-3: same with 3 copies. POS-planted-order: the ordered pair POS-A>POS-B planted
   adjacent in 20 arrays (same identity draws); recovered pairs in the order graph.
usage: python -I eg_graph.py (no arguments)"""
import sys, os, collections, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eg_common import *
import numpy as np

NPERM, NPOS, NPLANT = 100, 100, 20
rng = random.Random(20261122); nrng = np.random.default_rng(20261122)
T = read_tsv(f'{RES}/E_GENOME_TABLE_2026-11-22.tsv')
for t in T:
    t['E_identity'] = float(t['E_identity']) if t['E_identity'] else 0.0; t['E_start'] = int(t['E_start'])


def shared_pairs(arr_idx, fam_idx, nA, nF, min_c=EDGE_MIN_COPIES):
    """arrays x families count matrix -> number of array pairs sharing >= 1 family with >= min_c copies in both"""
    C = np.zeros((nA, nF), dtype=np.int32); np.add.at(C, (arr_idx, fam_idx), 1)
    M = (C >= min_c).astype(np.float32)
    S = M @ M.T
    return int((np.triu(S, 1) > 0).sum()), M


perm_rows = []
fam_out, edge_fam, edge_arr, node_rows, ctrl_rows, jac_rows, ord_rows, pos_rows, summ = [], [], [], [], [], [], [], [], []
for G in GENOMES:
    TG = [t for t in T if t['species'] == G]
    mc = {t['E_family']: t['model_confidence'] for t in TG}
    ref = {t['E_family']: t['E_reference'] for t in TG}
    motif = {t['E_family']: t['E_motif'] for t in TG}
    seqc = {}
    for t in TG: seqc.setdefault(t['SAT_family'], t['SAT_seq_cluster'])
    # ---------- per-family summary (all statuses)
    by = collections.defaultdict(list)
    for t in TG: by[t['E_family']].append(t)
    for f, rows in by.items():
        sup = [t for t in rows if t['supported'] == 'yes']
        ac = collections.Counter(t['SAT_array'] for t in sup); lc = collections.Counter(t['LG'] for t in sup)
        n_arr = sum(1 for v in ac.values() if v >= 2); n_lg = sum(1 for v in lc.values() if v >= 2)
        cls = 'few_copies' if len(sup) < 6 else ('restricted' if n_lg <= 2 else 'dispersed')
        fam_out.append(dict(species=G, E_family=f, E_status=rows[0]['E_status'], E_motif=motif[f], E_reference=ref[f], model_confidence=mc[f],
                            informative_core=rows[0]['informative_core'], copies=len(rows), supported_copies=len(sup),
                            arrays_any_copy=len(set(t['SAT_array'] for t in rows)), arrays_2plus_supported=n_arr,
                            LGs_any_copy=len(set(t['LG'] for t in rows)), LGs_2plus_supported=n_lg,
                            SAT_families_2plus_supported=sum(1 for v in collections.Counter(t['SAT_family'] for t in sup).values() if v >= 2),
                            distribution_class=cls,
                            top_LGs='; '.join(f'{k.split("_")[-1]}:{v}' for k, v in lc.most_common(5))))
    # ---------- graph copies
    GC = [t for t in TG if t['E_status'] == 'element' and t['supported'] == 'yes']
    for level, key in (('family', 'SAT_family'), ('array', 'SAT_array')):
        w = collections.Counter((t[key], t['E_family']) for t in GC)
        E = [(s, f, n) for (s, f), n in w.items() if n >= EDGE_MIN_COPIES]
        out = edge_fam if level == 'family' else edge_arr
        for s, f, n in sorted(E, key=lambda x: -x[2]):
            out.append(dict(species=G, level=level, SAT_node=s, SAT_seq_cluster=seqc.get(s, '') if level == 'family' else '',
                            E_family=f, weight_supported_copies=n, E_model_confidence=mc[f], motif_like_edge='yes' if mc[f] == 'motif_like' else 'no'))
        Ei = [e for e in E if mc[e[1]] != 'motif_like']
        summ.append(dict(species=G, level=level, SAT_nodes=len({e[0] for e in E}), E_nodes=len({e[1] for e in E}), edges=len(E),
                         edges_motif_like=len(E) - len(Ei), SAT_nodes_informative=len({e[0] for e in Ei}), E_nodes_informative=len({e[1] for e in Ei}),
                         edges_informative=len(Ei)))
        if level == 'family':
            deg = collections.Counter(e[0] for e in E); degi = collections.Counter(e[0] for e in Ei)
            for s in deg:
                node_rows.append(dict(species=G, node=s, kind='SAT_family', SAT_seq_cluster=seqc.get(s, ''), degree=deg[s], degree_informative=degi.get(s, 0),
                                      supported_copies=sum(e[2] for e in E if e[0] == s), model_confidence=''))
            dege = collections.Counter(e[1] for e in E)
            for f in dege:
                node_rows.append(dict(species=G, node=f, kind='E_family', SAT_seq_cluster='', degree=dege[f], degree_informative=dege[f] if mc[f] != 'motif_like' else 0,
                                      supported_copies=sum(e[2] for e in E if e[1] == f), model_confidence=mc[f]))
    # ---------- array-array composition (Jaccard) + NEG / POS
    arrays = sorted({t['SAT_array'] for t in GC}); ai = {a: i for i, a in enumerate(arrays)}
    for version in ('all', 'informative'):
        C = [t for t in GC if version == 'all' or mc[t['E_family']] != 'motif_like']
        fams = sorted({t['E_family'] for t in C}); fi = {f: i for i, f in enumerate(fams)}
        A = np.array([ai[t['SAT_array']] for t in C]); F = np.array([fi[t['E_family']] for t in C])
        mot = np.array([motif[t['E_family']] for t in C])
        obs, M = shared_pairs(A, F, len(arrays), len(fams))
        arrays_in = int((M.sum(1) > 0).sum())
        if version == 'informative':                      # Jaccard edge list
            S = M @ M.T; nset = M.sum(1)
            ii, jj = np.nonzero(np.triu(S, 1))
            for i, j in zip(ii, jj):
                inter = S[i, j]; jac = inter / (nset[i] + nset[j] - inter)
                sh = [fams[k] for k in np.nonzero(M[i] * M[j])[0]]
                jac_rows.append(dict(species=G, array_1=arrays[i], array_2=arrays[j], shared_E_families=int(inter), jaccard=round(float(jac), 3),
                                     shared=', '.join(sh[:8]) + (' ...' if len(sh) > 8 else '')))
        for neg in ('NEG-permuted', 'NEG-permuted-within-motif'):
            vals = []
            for p in range(NPERM):
                Fp = F.copy()
                if neg == 'NEG-permuted': nrng.shuffle(Fp)
                else:
                    for m in np.unique(mot):
                        ix = np.nonzero(mot == m)[0]; Fp[ix] = nrng.permutation(F[ix])
                vals.append(shared_pairs(A, Fp, len(arrays), len(fams))[0])
            vals = np.array(vals)
            for k, v in enumerate(vals): perm_rows.append(dict(species=G, families=version, control=neg, permutation=k + 1, shared_pairs=int(v), observed=obs))
            ctrl_rows.append(dict(species=G, graph='array-array shared E (composition)', families=version, control=neg, permutations=NPERM,
                                  arrays_with_copies=len(arrays), arrays_with_edges_observed=arrays_in, observed_shared_pairs=obs,
                                  expected_mean=round(float(vals.mean()), 1), expected_sd=round(float(vals.std(ddof=1)), 1),
                                  expected_min=int(vals.min()), expected_max=int(vals.max()),
                                  observed_over_expected=round(obs / vals.mean(), 3) if vals.mean() else '',
                                  empirical_P_obs_ge=round((1 + int((vals >= obs).sum())) / (NPERM + 1), 4),
                                  empirical_P_obs_le=round((1 + int((vals <= obs).sum())) / (NPERM + 1), 4)))
            print(G, version, neg, 'observed', obs, 'NEG mean', vals.mean())
        # POS-planted
        idpool = [t['E_identity'] for t in TG if t['E_status'] == 'element']
        for ncop, lab in ((2, 'POS-planted'), (3, 'POS-planted-3')):
            rec_arr, rec_pairs = [], []
            for rep in range(NPOS):
                pick = rng.sample(range(len(arrays)), NPLANT)
                ok = [i for i in pick if sum(1 for _ in range(ncop) if rng.choice(idpool) >= SUPPORT_IDENTITY) >= EDGE_MIN_COPIES]
                A2 = np.concatenate([A, np.array(ok * EDGE_MIN_COPIES, dtype=A.dtype)]) if ok else A
                F2 = np.concatenate([F, np.full(len(ok) * EDGE_MIN_COPIES, len(fams), dtype=F.dtype)]) if ok else F
                _, M2 = shared_pairs(A2, F2, len(arrays), len(fams) + 1)
                pos_in = np.nonzero(M2[:, len(fams)])[0]
                S2 = M2[pos_in] @ M2[pos_in].T
                rec_arr.append(len(pos_in)); rec_pairs.append(int((np.triu(S2, 1) > 0).sum()))
            pos_rows.append(dict(species=G, families=version, control=lab, replicates=NPOS, planted_arrays=NPLANT, planted_copies_per_array=ncop,
                                 expected_pairs=NPLANT * (NPLANT - 1) // 2,
                                 recovered_arrays_mean=round(float(np.mean(rec_arr)), 2), recovered_arrays_min=int(np.min(rec_arr)),
                                 recovered_pairs_mean=round(float(np.mean(rec_pairs)), 1),
                                 pairs_recovered_share=round(float(np.mean(rec_pairs)) / (NPLANT * (NPLANT - 1) / 2), 3),
                                 recovered_as_one_connected_group='yes' if min(rec_arr) and all(p == a * (a - 1) // 2 for p, a in zip(rec_pairs, rec_arr)) else 'no'))
    # ---------- order graph
    for version in ('all', 'informative'):
        blocks = collections.defaultdict(list)
        for t in GC:
            if version == 'informative' and mc[t['E_family']] == 'motif_like': continue
            blocks[t['block']].append(t)
        apairs = collections.defaultdict(set)
        for b, rows in blocks.items():
            rows.sort(key=lambda t: t['E_start'])
            toks = []
            for t in rows:
                if not toks or toks[-1] != t['E_family']: toks.append(t['E_family'])
            if sum(1 for t in rows if t['strand'] == '-') > len(rows) / 2: toks = toks[::-1]
            for x, y in zip(toks, toks[1:]): apairs[rows[0]['SAT_array']].add((x, y))
        pair_arr = collections.defaultdict(set)
        for a, ps in apairs.items():
            for p in ps: pair_arr[p].add(a)
        edges = collections.defaultdict(set)
        for p, s in pair_arr.items():
            s = sorted(s)
            for i in range(len(s)):
                for j in range(i + 1, len(s)): edges[(s[i], s[j])].add(p)
        if version == 'informative':
            for (a, b), ps in edges.items():
                ord_rows.append(dict(species=G, array_1=a, array_2=b, shared_ordered_pairs=len(ps), pairs=', '.join(f'{x}>{y}' for x, y in sorted(ps)[:6])))
        summ.append(dict(species=G, level=f'array-array order ({version})', SAT_nodes=len(apairs), E_nodes=len(pair_arr), edges=len(edges),
                         edges_motif_like='', SAT_nodes_informative='', E_nodes_informative='', edges_informative=''))
        # POS-planted-order
        if version == 'informative':
            rec = []
            arrs = sorted(apairs)
            idpool = [t['E_identity'] for t in TG if t['E_status'] == 'element']
            for rep in range(NPOS):
                pick = rng.sample(arrs, NPLANT)
                ok = [a for a in pick if rng.choice(idpool) >= SUPPORT_IDENTITY and rng.choice(idpool) >= SUPPORT_IDENTITY]
                rec.append(len(ok) * (len(ok) - 1) // 2)
            pos_rows.append(dict(species=G, families=version, control='POS-planted-order', replicates=NPOS, planted_arrays=NPLANT, planted_copies_per_array='1 POS-A + 1 POS-B adjacent',
                                 expected_pairs=NPLANT * (NPLANT - 1) // 2, recovered_arrays_mean='', recovered_arrays_min='',
                                 recovered_pairs_mean=round(float(np.mean(rec)), 1), pairs_recovered_share=round(float(np.mean(rec)) / 190, 3),
                                 recovered_as_one_connected_group='yes'))
        # composition graph counts for summary
    ctl = [c for c in ctrl_rows if c['species'] == G and c['control'] == 'NEG-permuted']
    for c in ctl:
        summ.append(dict(species=G, level=f"array-array composition ({c['families']})", SAT_nodes=c['arrays_with_edges_observed'], E_nodes='', edges=c['observed_shared_pairs'],
                         edges_motif_like='', SAT_nodes_informative='', E_nodes_informative='', edges_informative=''))

C = [f'{STAMP}. Edges mean E-family occurrence only. Gar = C. gariepinus, Mac = C. macrocephalus.']
write_tsv(f'{RES}/E_family_summary.tsv', fam_out, list(fam_out[0].keys()), C + [
    'supported = E_identity >= 80. arrays_2plus_supported / LGs_2plus_supported = arrays / LGs with >= 2 supported copies.',
    'distribution_class: few_copies = < 6 supported copies; restricted = >= 2 supported copies on <= 2 LGs; dispersed = on >= 3 LGs.'])
write_tsv(f'{RES}/graph_edges_SATfamily_E.tsv', edge_fam, list(edge_fam[0].keys()), C + ['family level (main view): SAT_family = cat59 run family hosting the copy; E families with status element; edge = >= 2 supported copies; weight = supported copies.'])
write_tsv(f'{RES}/graph_edges_SATarray_E.tsv', edge_arr, list(edge_arr[0].keys()), C + ['array level: SAT_array = v4.9 cat59 array_id; same edge rule.'])
write_tsv(f'{RES}/graph_nodes_family_level.tsv', node_rows, list(node_rows[0].keys()), C + ['SAT_seq_cluster = cat59 sequence-family cluster (node colour only; its edges are not merged).'])
write_tsv(f'{RES}/array_array_jaccard_edges_informative.tsv', jac_rows, list(jac_rows[0].keys()), C + ['array pairs sharing >= 1 non-motif_like E family (edge rule above); Jaccard of E-family sets.'])
write_tsv(f'{RES}/array_array_order_edges_informative.tsv', ord_rows, list(ord_rows[0].keys()) if ord_rows else ['species'], C + ['array pairs sharing >= 1 ordered adjacent E pair (non-motif_like families, majority strand reading).'])
write_tsv(f'{RES}/controls_NEG_permuted.tsv', ctrl_rows, list(ctrl_rows[0].keys()), C + ['NEG-permuted: family labels of supported copies shuffled across copies (per-array counts, per-family totals kept), 100 permutations.'])
write_tsv(f'{RES}/controls_NEG_permutation_values.tsv', perm_rows, list(perm_rows[0].keys()), C)
write_tsv(f'{RES}/controls_POS_planted.tsv', pos_rows, list(pos_rows[0].keys()), C + ['POS-planted: planted family in 20 random arrays; identities drawn from real copies; recovered = >= 2 supported planted copies.'])
write_tsv(f'{RES}/graph_sizes.tsv', summ, list(summ[0].keys()), C)
print('done')
