"""p3_04_trees.py (2026-11-17, pattern 3): do the spacers and the satellite monomers of the same loci tell the same history?
Input: spacer_consensus.fa (main form of each locus), rulers.tsv (monomer of each locus in the master frame), locus_forms.tsv.
Per pair of loci of one genome:
  spacer_div_aligned  = 1 - identity over the homologous segments (collinear chains of exact 13-mers on both strands, each chain
                        aligned globally with edlib; identity weighted by aligned columns); shared_bp = bp of locus i in chains;
  spacer_kmer_dist    = Mash-style distance from the Jaccard index of 11-mers (whole spacers, both strands);
  spacer_shared_frac  = shared_bp / shorter spacer (content distance = 1 - this);
  monomer_div         = 1 - global identity of the two locus monomers (both rotated onto the master).
Trees: neighbour joining per genome on spacer_div_aligned (pairs with < 500 bp shared get the maximum observed + 0.05) and on
monomer_div. Tests of co-divergence, per genome:
  Mantel (Spearman) between the spacer and monomer matrices, 9,999 permutations of locus labels;
  the same inside the largest subfamily only (does the signal go below the subfamily level?);
  subfamily signal on each matrix: mean within-subfamily minus between-subfamily distance, label permutation;
  shared non-trivial splits of the two NJ trees vs permuted tips.
Outputs: pair_distances.tsv, tree_spacer_<G>.nwk, tree_monomer_<G>.nwk, codivergence_tests.tsv, codivergence.pdf / .png.
usage: p3_04_trees.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p3_common import *
from scipy.stats import spearmanr
rng = np.random.default_rng(11)
cons = read_fa(f'{OUT}/spacer_consensus.fa'); LF = [r for r in rd(f'{OUT}/locus_forms.tsv') if r['main_form'] == '1' and r['status'] == 'ok' and int(r['n_units']) >= 3]
RUL = {}
for r in rd(f'{OUT}/rulers.tsv'): RUL.setdefault(r['locus'], r['ruler'])
def aligned_div(a, b):
    tot = 0; mis = 0; cov = []
    for s, q in ((1, a), (-1, rc(a))):
        for q0, q1, t0, t1, n in seed_blocks(q, b, k=13):
            r = edlib.align(q[q0:q1], b[t0:t1], mode='NW', task='path'); cols = sum(x for x, _ in cigar_ops(r['cigar'])); tot += cols; mis += r['editDistance']; cov.append((q0, q1) if s == 1 else (len(a) - q1, len(a) - q0))
    cov.sort(); bp = 0; p = 0
    for x, y in cov: bp += max(0, y - max(x, p)); p = max(p, y)
    return (mis / tot if tot else np.nan), bp
PD = []; TESTS = []; store = {}
for G in GEN:
    L = [r for r in LF if r['genome'] == G]; n = len(L); names = [f"{r['chrom'][-4:]}_{r['subfamily'].split('.', 1)[-1] if r['subfamily'] else 'x'}" for r in L]
    S = np.zeros((n, n)); M = np.zeros((n, n)); Kd = np.zeros((n, n)); Cn = np.zeros((n, n)); SH = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            a = cons[f"{L[i]['locus']}|F1"]; b = cons[f"{L[j]['locus']}|F1"]; d, bp = aligned_div(a, b); kd = kmer_dist(a, b); ma, mb = RUL[L[i]['locus']], RUL[L[j]['locus']]
            if abs(len(ma) - len(mb)) > 60:                # a multiple (MacSat10002 = 3 x 225): compare the shorter inside the doubled longer
                sh, lo = (ma, mb) if len(ma) < len(mb) else (mb, ma); md = 1 - hw(sh, lo + lo)[0]
            else: md = 1 - ident_nw(ma, mb)
            frac = bp / min(len(a), len(b)); S[i, j] = S[j, i] = d; M[i, j] = M[j, i] = md; Kd[i, j] = Kd[j, i] = kd; Cn[i, j] = Cn[j, i] = 1 - min(1, frac); SH[i, j] = SH[j, i] = bp
            PD.append(dict(genome=G, locus_i=L[i]['locus'], locus_j=L[j]['locus'], chrom_i=L[i]['chrom'], chrom_j=L[j]['chrom'], subfamily_i=L[i]['subfamily'], subfamily_j=L[j]['subfamily'],
                           spacer_div_aligned=round(d, 4) if d == d else '', shared_bp=bp, spacer_shared_frac=round(frac, 3), spacer_kmer_dist=round(kd, 4), monomer_div=round(md, 4)))
    mx = np.nanmax(S[SH >= 500]) if (SH >= 500).any() else 0.3; S2 = S.copy(); S2[(SH < 500) | np.isnan(S)] = mx + 0.05; np.fill_diagonal(S2, 0)
    nwk_s, sp_s = nj(S2, names); nwk_m, sp_m = nj(M, names)
    open(f'{OUT}/tree_spacer_{G}.nwk', 'w').write(nwk_s + '\n'); open(f'{OUT}/tree_monomer_{G}.nwk', 'w').write(nwk_m + '\n')
    iu = np.triu_indices(n, 1); sub = np.array([r['subfamily'] for r in L])
    def mantel(A, B, idx=None, nperm=9999):
        idx = np.arange(n) if idx is None else idx; m = len(idx); ii = np.triu_indices(m, 1); a = A[np.ix_(idx, idx)][ii]; b0 = B[np.ix_(idx, idx)]; r0 = spearmanr(a, b0[ii])[0]; k = 0
        for _ in range(nperm):
            p = rng.permutation(m); k += spearmanr(a, b0[np.ix_(p, p)][ii])[0] >= r0
        return r0, (k + 1) / (nperm + 1), m
    for nm, A in (('spacer_div_aligned', S2), ('spacer_kmer_dist', Kd), ('spacer_content (1 - shared fraction)', Cn)):
        r0, p, m = mantel(A, M); TESTS.append(dict(genome=G, test='Mantel Spearman: ' + nm + ' vs monomer_div', n_loci=m, statistic=round(r0, 3), p=round(p, 4), note='all loci'))
        big = collections.Counter(sub).most_common(1)[0][0]; idx = np.nonzero(sub == big)[0]
        if len(idx) >= 5:
            r0, p, m = mantel(A, M, idx); TESTS.append(dict(genome=G, test='Mantel Spearman: ' + nm + ' vs monomer_div', n_loci=m, statistic=round(r0, 3), p=round(p, 4), note='inside ' + big))
    same = sub[:, None] == sub[None, :]
    for nm, A in (('spacer_div_aligned', S2), ('spacer_kmer_dist', Kd), ('spacer_content (1 - shared fraction)', Cn), ('monomer_div', M)):
        if same[iu].all() or not same[iu].any(): continue
        st = lambda sm: A[iu][sm[iu]].mean() - A[iu][~sm[iu]].mean(); s0 = st(same); k = 0
        for _ in range(9999):
            p = rng.permutation(n); k += st(same[np.ix_(p, p)]) <= s0
        TESTS.append(dict(genome=G, test='subfamily signal: within minus between, ' + nm, n_loci=n, statistic=round(s0, 4), p=round((k + 1) / 10000, 4), note=f'within {A[iu][same[iu]].mean():.4f} between {A[iu][~same[iu]].mean():.4f}'))
    sh = len(sp_s & sp_m); k = 0; ex = []
    for _ in range(2000):
        p = rng.permutation(n); mp = dict(zip(names, [names[x] for x in p])); pm = {min(frozenset(mp[x] for x in s), frozenset(names) - frozenset(mp[x] for x in s), key=lambda z: (len(z), sorted(z))) for s in sp_m}
        e = len(sp_s & pm); ex.append(e); k += e >= sh
    TESTS.append(dict(genome=G, test='shared non-trivial splits of the spacer and monomer NJ trees', n_loci=n, statistic=sh, p=round((k + 1) / 2001, 4), note=f'of {len(sp_s)} / {len(sp_m)} splits; permuted tips mean {np.mean(ex):.2f}'))
    store[G] = (L, names, S2, M, Kd, Cn, SH)
wr(f'{OUT}/pair_distances.tsv', PD); wr(f'{OUT}/codivergence_tests.tsv', TESTS)
for t in TESTS: print(t)
# figure: per genome heat maps (spacer, monomer) in the monomer UPGMA order + scatter
plt = plt_setup(); fig, ax = plt.subplots(2, 3, figsize=(11.5, 7.6))
for q, G in enumerate(GEN):
    L, names, S2, M, Kd, Cn, SH = store[G]; o = upgma_order(M); nm = [names[i] for i in o]
    for k, (A, ttl, cm) in enumerate(((M, 'monomer divergence (1 - identity)', 'viridis'), (S2, 'spacer divergence over homologous segments', 'viridis'))):
        im = ax[q, k].imshow(A[np.ix_(o, o)], cmap=cm, vmin=0); ax[q, k].set_xticks(range(len(o))); ax[q, k].set_yticks(range(len(o))); ax[q, k].set_xticklabels(nm, rotation=90, fontsize=4.5); ax[q, k].set_yticklabels(nm, fontsize=4.5)
        ax[q, k].set_title(f'{G}: {ttl}\nrows and columns in the order of the monomer tree', fontsize=7, loc='left'); cb = fig.colorbar(im, ax=ax[q, k], fraction=0.046); cb.set_label('colour = distance', fontsize=6)
        for sp in ax[q, k].spines.values(): sp.set_visible(False)
    iu = np.triu_indices(len(L), 1); sub = np.array([r['subfamily'] for r in L]); same = (sub[:, None] == sub[None, :])[iu]; ok = SH[iu] >= 500
    ax[q, 2].scatter(M[iu][ok & ~same], S2[iu][ok & ~same], s=7, color='#9aa0a6', label='pair of loci, different subfamilies', lw=0); ax[q, 2].scatter(M[iu][ok & same], S2[iu][ok & same], s=9, color='#c0392b', label='pair of loci, same subfamily', lw=0)
    t = [x for x in TESTS if x['genome'] == G and x['test'].startswith('Mantel Spearman: spacer_div_aligned') and x['note'] == 'all loci'][0]
    ax[q, 2].set_xlabel('X = MONOMER DIVERGENCE BETWEEN THE TWO LOCI', fontsize=6.5, fontweight='bold'); ax[q, 2].set_ylabel('Y = SPACER DIVERGENCE (homologous segments)', fontsize=6.5, fontweight='bold')
    ax[q, 2].set_title(f"{G}: Mantel rho {t['statistic']}, p {t['p']} ({t['n_loci']} loci; pairs with >= 500 bp shared: {int(ok.sum())} of {len(ok)})", fontsize=7, loc='left'); ax[q, 2].legend(frameon=False, fontsize=6)
fig.text(0.99, 0.004, 'pattern 3; spacer = non-satellite part of the main form of each locus; monomer = class consensus of the locus; code/p3_04_trees.py, 2026-11-17; tables pair_distances.tsv, codivergence_tests.tsv', fontsize=5, color='#555555', ha='right')
fig.tight_layout(rect=(0, 0.015, 1, 1)); fig.savefig(f'{OUT}/codivergence.pdf'); fig.savefig(f'{OUT}/codivergence.png', dpi=450)
