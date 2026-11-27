"""p9_partition.py (2026-11-17, pattern 9; reads patterns_2026-11-17/P9_variation_regimes/collect, changes nothing else).
Position-level partition of the variation of every complex family with >= MINCOP stored copies, both genomes, one process.
Sample: ALL arrays of the family; a group = (subfamily, array) with >= MINARR copies; at most CAP copies per group, drawn at random
(seed 9) from all stored copies (CAP recorded in every table; swept over CAPS). Partition, labels and regime:
satutils_contrib.p9_utils (hierarchical_partition, label_positions, regime_call), versions inside arrays from
satutils.versions.call_versions (absorb=True), cross-validated over positions.
Sweeps and their discriminators:
  label thresholds  MINVAR x TDOM grid; discriminator = agreement of the labels between two random halves of the copies (Cohen kappa)
  version rule      exact / absorb / absorb + linked; discriminator = cross-validated share of the variation explained by versions
                    and share of copies left unplaced
  cap per array     CAPS; discriminator = change of the family shares and of the regime
  subfamily level   candidate definitions (denovo_final_2026-11-17b) vs the applied ones (denovo_final_2026-11-17)
Location inside the between-array level: share of the between-array variation that follows 'inside a candidate centromere interval'
and 'chromosome' (p9_utils.group_label_share, labels permuted between arrays of a subfamily).
Outputs (P9 folder): positions_<G>.tsv, families_<G>.tsv, sweep_label_thresholds.tsv, detector_position_label.tsv, detector_regime.tsv
usage: p9_partition.py [family ...]   (families given = test run, tables get the suffix _test)"""
import sys, os, csv, collections, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils_contrib import p9_utils as U
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); P9 = f'{R}/patterns_2026-11-17/P9_variation_regimes'
MINCOP = 100; MINARR = 20; CAP = 300; CAPS = (100, 1000); NPERM = 100; MINVAR = 0.02; TDOM = 0.5; RDOM = 0.5
GRID_V = (0.01, 0.02, 0.05); GRID_T = (0.4, 0.5, 0.6); VRULES = {'exact': dict(absorb=False), 'absorb': dict(absorb=True), 'absorb_linked': dict(absorb=True, linked=True)}
ONLY = set(sys.argv[1:]); SUF = '_test' if ONLY else ''; t0 = time.time(); KEYS = ('sub', 'arr', 'ver', 'rec', 'single')
def fam_list(G):
    return [(r['family'], int(r['unit_bp']), int(r['copies_stored']), r['representative_sequence']) for r in csv.DictReader(open(f'{P9}/collect/{G}/families_collected.tsv'), delimiter='\t') if int(r['copies_stored']) >= MINCOP]
def load(G, F):
    M = np.load(f'{P9}/collect/{G}/{F}.npy'); st = [r for r in csv.DictReader(open(f'{P9}/collect/{G}/{F}.meta.tsv'), delimiter='\t') if int(r['row']) >= 0]
    return M, {k: np.array([r[k] for r in st]) for k in ('array', 'subfamily', 'subfamily_applied', 'chrom', 'cen', 'start0', 'end')}
def sample(m, subkey, cap, rng, half=None):
    g = collections.defaultdict(list)
    for i, k in enumerate(zip(m[subkey], m['array'])): g[k].append(i)
    idx = []
    for k in sorted(g):
        v = np.array(g[k])
        if len(v) < MINARR: continue
        v = rng.permutation(v)[:cap]
        if half is not None: v = v[half::2]
        idx += sorted(v.tolist())
    return np.array(idx, int)
def kappa(a, b):
    lab = sorted(set(a) | set(b)); ix = {l: i for i, l in enumerate(lab)}; T = np.zeros((len(lab), len(lab)))
    for x, y in zip(a, b): T[ix[x], ix[y]] += 1
    n = T.sum(); po = np.trace(T) / n; pe = (T.sum(0) * T.sum(1)).sum() / n ** 2
    return float((po - pe) / (1 - pe)) if pe < 1 else float('nan'), float(po)
POS = []; FAM = []; DETP = []; DETR = []; SW = collections.defaultdict(lambda: [[], []]); f4 = lambda x: 'NA' if x != x else f'{x:.4f}'
for G in ('Gar', 'Mac'):
    for F, L, ncop, ref in fam_list(G):
        if ONLY and F not in ONLY: continue
        M, m = load(G, F); idx = sample(m, 'subfamily', CAP, np.random.default_rng(9))
        if len(idx) < MINCOP: continue
        X = M[idx]; sub = m['subfamily'][idx]; arr = m['array'][idx]
        P = U.hierarchical_partition(X, sub, arr, n_perm=NPERM, seed=9, version_kw=VRULES['absorb']); lab = U.label_positions(P, MINVAR, TDOM); sh = U.family_shares(P); ng = len(P['groups']); reg = U.regime_call(sh, ng, RDOM)
        v = P['valid']; tot = P['sst'][v].sum(); cnt = collections.Counter(lab); het = float((P['sst'][v] / np.maximum(P['n'][v], 1)).mean()) if v.any() else float('nan')
        row = dict(genome=G, family=F, unit_bp=L, copies_stored=ncop, copies_used=len(idx), cap_per_array=CAP, min_copies_per_array=MINARR, subfamilies=P['k'][0], groups=ng, arrays=len(set(arr)), versions_total=P['k'][2],
                   versions_per_group_median=float(np.median(P['n_versions'])), unplaced_share=round(P['unplaced'], 3), positions_read=int(v.sum()), mean_diversity_per_position=round(het, 5))
        for l in U.LABELS: row['n_' + l.replace(' ', '_').replace('-', '_')] = cnt.get(l, 0)
        for k in KEYS: row['share_' + k] = f4(sh[k])
        row['regime'] = reg
        row['null_between_arrays_share'] = f4(P['null_arr_mean'] / tot if tot > 0 else float('nan')); row['raw_between_arrays_share'] = f4(P['ss_arr'][v].sum() / tot if tot > 0 else float('nan'))
        row['null_versions_share'] = f4(P['null_ver_mean'] / tot if tot > 0 else float('nan')); row['raw_versions_share'] = f4(P['ss_ver'][v].sum() / tot if tot > 0 else float('nan'))
        # sharing of within-array variable positions between arrays
        wi = [j for j, l in enumerate(lab) if l in ('within-array structured', 'unlinked', 'mixed')]
        row['within_positions_median_share_of_groups_polymorphic'] = f4(float(np.median(P['groups_polymorphic'][wi] / ng)) if wi else float('nan'))
        # location inside the between-array level
        gcen = []; gchr = []
        for (s_, a_) in P['groups']:
            w = (m['subfamily'] == s_) & (m['array'] == a_); gcen.append('cen' if m['cen'][w].astype(int).mean() >= 0.5 else 'arm'); gchr.append(collections.Counter(m['chrom'][w].tolist()).most_common(1)[0][0])
        row['groups_in_candidate_centromere'] = gcen.count('cen')
        for nm, gl in (('cen', gcen), ('chrom', gchr)):
            x = U.group_label_share(P['C2'][:, v, :], P['group_sub'], gl, 200, 9)
            row[f'{nm}_informative_groups'] = x['informative_groups']; row[f'{nm}_share_of_between_arrays'] = f4(x['share']); row[f'{nm}_null_share'] = f4(x['null_mean_share']); row[f'{nm}_excess_share'] = f4(x['excess_share']); row[f'{nm}_p'] = f4(x['p'])
        # sweeps
        regs = [reg]
        for c in CAPS:
            i2 = sample(m, 'subfamily', c, np.random.default_rng(9)); P2 = U.hierarchical_partition(M[i2], m['subfamily'][i2], m['array'][i2], version_kw=VRULES['absorb']); s2 = U.family_shares(P2); r2 = U.regime_call(s2, len(P2['groups']), RDOM); regs.append(r2)
            row[f'cap{c}_copies'] = len(i2); row[f'cap{c}_shares'] = ';'.join(f'{k}:{f4(s2[k])}' for k in KEYS); row[f'cap{c}_regime'] = r2
        ia = sample(m, 'subfamily_applied', CAP, np.random.default_rng(9)); Pa = U.hierarchical_partition(M[ia], m['subfamily_applied'][ia], m['array'][ia], version_kw=VRULES['absorb']); sa = U.family_shares(Pa)
        row['applied_definitions_subfamilies'] = Pa['k'][0]; row['applied_definitions_shares'] = ';'.join(f'{k}:{f4(sa[k])}' for k in KEYS); row['applied_definitions_regime'] = U.regime_call(sa, len(Pa['groups']), RDOM)
        for nm in ('exact', 'absorb_linked'):
            Pv = U.hierarchical_partition(X, sub, arr, version_kw=VRULES[nm]); sv = U.family_shares(Pv); row[f'versions_{nm}_share_ver'] = f4(sv['ver']); row[f'versions_{nm}_unplaced'] = round(Pv['unplaced'], 3)
        H = []
        for h in (0, 1):
            ih = sample(m, 'subfamily', CAP, np.random.default_rng(9), half=h); H.append(U.hierarchical_partition(M[ih], m['subfamily'][ih], m['array'][ih], version_kw=VRULES['absorb']) if len(ih) >= 40 else None)
        if H[0] and H[1]:
            for h in (0, 1):
                s_ = U.family_shares(H[h]); r_ = U.regime_call(s_, len(H[h]['groups']), RDOM); regs.append(r_); row[f'half{h + 1}_shares'] = ';'.join(f'{k}:{f4(s_[k])}' for k in KEYS); row[f'half{h + 1}_regime'] = r_
            for mv in GRID_V:
                for td in GRID_T:
                    a = U.label_positions(H[0], mv, td); b = U.label_positions(H[1], mv, td); ok = [i for i in range(L) if a[i] != 'not read' and b[i] != 'not read']
                    SW[(G, mv, td)][0] += [a[i] for i in ok]; SW[(G, mv, td)][1] += [b[i] for i in ok]
                    if (mv, td) == (MINVAR, TDOM): row['label_agreement_between_halves'] = f4(float(np.mean([a[i] == b[i] for i in ok])) if ok else float('nan'))
        row['regime_same_in_all_runs'] = 'yes' if len(set(regs)) == 1 else 'no'; row['regime_runs'] = ';'.join(regs); FAM.append(row)
        lead = max(KEYS, key=lambda k: sh[k] if sh[k] == sh[k] else -1)
        DETR.append(U.detector_row('regime', G, F, item=reg, count=len(idx), frequency=f4(sh[lead]), confidence='clear' if len(set(regs)) == 1 else 'weak',
                                   evidence=dict([(k, f4(sh[k])) for k in KEYS] + [('groups', ng), ('subfamilies', P['k'][0]), ('cap_per_array', CAP), ('leading_level', lead), ('frequency_is', 'share of the family variation in the leading level')]),
                                   unit_bp=L, copies_stored=ncop, regime_runs=';'.join(regs)))
        for j in range(L):
            lv = dict(sub=P['adj_sub'][j], arr=P['adj_arr'][j], ver=P['adj_ver'][j], rec=P['adj_rec'][j], single=P['adj_single'][j])
            POS.append(dict(genome=G, family=F, position_1based=j + 1, representative_base=ref[j], main_base=U.BS[P['major'][j]], copies_read=int(P['n'][j]), share_not_main_base=f4(float(P['minor_freq'][j])), copies_not_main_base=int(P['nonmajor'][j]),
                            single_copy_bases=int(P['single_cells'][j]), share_between_subfamilies=f4(lv['sub']), share_between_arrays=f4(lv['arr']), share_between_versions=f4(lv['ver']), share_recurrent_unstructured=f4(lv['rec']), share_single_copies=f4(lv['single']),
                            ss_total=f4(float(P['sst'][j])), p_between_arrays=f4(float(P['p_arr'][j])), p_between_versions=f4(float(P['p_ver'][j])), groups_polymorphic=int(P['groups_polymorphic'][j]), groups_main_base_differs=int(P['groups_fixed_other'][j]), groups=ng, label=lab[j]))
            if lab[j] in ('invariant', 'not read'): continue
            top = max(lv, key=lambda k: lv[k] if lv[k] == lv[k] else -1)
            DETP.append(U.detector_row('position_label', G, F, start0=j, end=j + 1, item=lab[j], count=int(P['nonmajor'][j]), frequency=f4(float(P['minor_freq'][j])), confidence=f4(lv[top]),
                                       evidence=dict(between_subfamilies=f4(lv['sub']), between_arrays=f4(lv['arr']), between_versions=f4(lv['ver']), recurrent_unstructured=f4(lv['rec']), single_copies=f4(lv['single']), p_arrays=f4(float(P['p_arr'][j])), p_versions=f4(float(P['p_ver'][j])),
                                                     groups_polymorphic=int(P['groups_polymorphic'][j]), groups=ng, frequency_is='share of copies not carrying the main base', start0_is='position in the family representative'), main_base=U.BS[P['major'][j]], single_copy_bases=int(P['single_cells'][j])))
        print(f'{G} {F} L {L} copies {len(idx)} groups {ng} subs {P["k"][0]}: ' + ' '.join(f'{k} {sh[k]:.2f}' for k in KEYS) + f' -> {reg} [{";".join(regs[1:])}] ({(time.time() - t0) / 60:.1f} min)', flush=True)
def wr(p, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys: keys.append(k)
    with open(p, 'w', newline='\n') as fh:
        fh.write('\t'.join(keys) + '\n'); [fh.write('\t'.join(str(r.get(k, 'NA')) for k in keys) + '\n') for r in rows]
for G in ('Gar', 'Mac'):
    wr(f'{P9}/positions_{G}{SUF}.tsv', [r for r in POS if r['genome'] == G]); wr(f'{P9}/families_{G}{SUF}.tsv', [r for r in FAM if r['genome'] == G])
wr(f'{P9}/detector_position_label{SUF}.tsv', DETP); wr(f'{P9}/detector_regime{SUF}.tsv', DETR)
S = []
for (G, mv, td), (a, b) in sorted(SW.items()):
    k, po = kappa(a, b); c = collections.Counter(a)
    S.append(dict(genome=G, min_var=mv, t_dom=td, positions_compared=len(a), agreement=round(po, 4), kappa=round(k, 4), share_mixed=round(c['mixed'] / max(1, len(a)), 4), share_rare=round(c['rare'] / max(1, len(a)), 4),
                  kappa_variable_only=round(kappa(*zip(*[(x, y) for x, y in zip(a, b) if x not in ('invariant', 'single-copy only', 'rare') and y not in ('invariant', 'single-copy only', 'rare')]))[0], 4), used='yes' if (mv, td) == (MINVAR, TDOM) else 'no'))
wr(f'{P9}/sweep_label_thresholds{SUF}.tsv', S); print('done', f'{(time.time() - t0) / 60:.1f} min')
