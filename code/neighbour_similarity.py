"""neighbour_similarity.py (2026-11-17, exploratory): first test of the author's model (copies are added locally by unequal exchange /
amplification, then mutate at the tips). If copies are made next to their source, copies that sit close together in an array should be
more alike than copies far apart, and exact repeats of a block of k consecutive copies should exist.
Per array (largest arrays of a family): all complete copies of the family's classes (step-03 identity >= 80) in genome order, projected
onto the family representative. (1) mean share of differing positions between copies i and i+lag, for a range of lags, against the same
copies in shuffled order (200 shuffles). (2) share of adjacent pairs that are identical at every compared position, same null.
(3) longest and most frequent 'block repeats': runs of k >= 2 consecutive copies (i..i+k-1) identical to the k copies that follow them.
Outputs exploratory_context_2026-11-17/neighbours/<family>_neighbours.tsv / .png
usage: neighbour_similarity.py <G> <family> [n arrays=3]"""
import sys, os, csv, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import denovo_final as df
csv.field_size_limit(1 << 30)
G, F = sys.argv[1:3]; NA = int(sys.argv[3]) if len(sys.argv) > 3 else 3; CAPN = 2500
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); D = f'{R}/denovo_final_2026-11-17/{G}'; OUT = f'{R}/exploratory_context_2026-11-17/neighbours'; os.makedirs(OUT, exist_ok=True)
fam = next(r for r in csv.DictReader(open(f'{D}/families.tsv'), delimiter='\t') if r['family'] == F)
ref = next(r['sequence'] for r in csv.DictReader(open(f'{D}/support.tsv'), delimiter='\t') if r['array_id'] + '|' + r['monomer_class'] == fam['representative'])
cls = {(r['array_id'], r['monomer_class']) for r in csv.DictReader(open(f'{D}/classes_families.tsv'), delimiter='\t') if r['family'] == F}; arrs = {a for a, _ in cls}
cop = collections.defaultdict(list)
for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
    with open(d + '/03_monomer_copies.tsv', newline='') as fh:
        rd = csv.reader(fh, delimiter='\t'); h = next(rd); I = {x: h.index(x) for x in ('array_id', 'monomer_class', 'chrom', 'genomic_start_0based', 'best_alignment_identity', 'complete_or_truncated', 'sequence')}
        for r in rd:
            if r[I['array_id']] not in arrs or (r[I['array_id']], r[I['monomer_class']]) not in cls or r[I['complete_or_truncated']] != 'complete': continue
            try:
                if float(r[I['best_alignment_identity']]) < 80: continue
            except ValueError: continue
            cop[r[I['array_id']]].append((int(r[I['genomic_start_0based']]), r[I['chrom']], r[I['sequence']].upper()))
top = sorted(cop, key=lambda a: -len(cop[a]))[:NA]; LAGS = [1, 2, 3, 5, 10, 20, 50, 100, 200, 500]; rng = np.random.default_rng(1); res = []
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(1, len(top), figsize=(3.6 * len(top), 3.2), squeeze=False)
for q, a in enumerate(top):
    c = sorted(cop[a])[:CAPN]; n = len(c); M = np.array([df.project(ref, x[2]) for x in c])
    def dist(i, j):
        ok = (M[i] < 4) & (M[j] < 4); return ((M[i] != M[j]) & ok).sum(1) / np.maximum(ok.sum(1), 1)
    obs = {}; nul = {}
    for lag in LAGS:
        if lag >= n - 5: continue
        i = np.arange(n - lag); obs[lag] = float(dist(i, i + lag).mean())
    perm = [rng.permutation(n) for _ in range(200)]; i1 = np.arange(n - 1)
    nd = np.array([dist(p[i1], p[i1 + 1]).mean() for p in perm]); d1 = dist(i1, i1 + 1); same = float((d1 == 0).mean()); nsame = np.array([(dist(p[i1], p[i1 + 1]) == 0).mean() for p in perm])
    # block repeats: k consecutive copies identical to the next k (identity = no differing compared position)
    best = (0, 0); counts = collections.Counter()
    for k in range(2, 13):
        if 2 * k > n: break
        i = np.arange(n - 2 * k + 1); eq = np.ones(len(i), bool)
        for t in range(k): eq &= dist(i + t, i + t + k) == 0
        if eq.any(): counts[k] = int(eq.sum()); best = (k, int(eq.sum()))
    res.append(dict(family=F, array=a, chrom=c[0][1], copies=n, adjacent_difference=round(obs.get(1, float('nan')), 4), shuffled_adjacent_difference_mean=round(float(nd.mean()), 4), p_adjacent_more_alike=round(float((nd <= obs.get(1, 1)).mean()), 4),
                    identical_adjacent_share=round(same, 3), shuffled_identical_adjacent_share=round(float(nsame.mean()), 3), difference_by_lag=';'.join(f'{k}:{v:.4f}' for k, v in obs.items()),
                    block_repeats=';'.join(f'k{k}:{v}' for k, v in sorted(counts.items())) or 'none'))
    A = ax[0, q]; A.plot(list(obs), [100 * v for v in obs.values()], '-o', color='#2C6E9B', ms=3, label='copies in genome order'); A.axhline(100 * nd.mean(), color='#8E2C48', ls='--', lw=1, label='same copies, shuffled order')
    A.axhspan(100 * np.percentile(nd, 2.5), 100 * np.percentile(nd, 97.5), color='#8E2C48', alpha=0.15, lw=0); A.set_xscale('log'); A.set_xlabel('distance between two copies (number of copies apart)'); A.set_ylabel('positions that differ (%)')
    A.set_title(f'{F}, {c[0][1]}, {n} copies', loc='left', fontsize=7.5, fontweight='bold')
    if q == 0: A.legend(frameon=False, fontsize=6)
    r_ = res[-1]; print(f"{F} {a} ({c[0][1]}, {n} copies): neighbours differ at {100 * r_['adjacent_difference']:.2f} % of positions vs {100 * r_['shuffled_adjacent_difference_mean']:.2f} % shuffled (p {r_['p_adjacent_more_alike']}); identical neighbours {r_['identical_adjacent_share']:.1%} vs {r_['shuffled_identical_adjacent_share']:.1%}; by lag {r_['difference_by_lag']}; block repeats {r_['block_repeats']}", flush=True)
fig.text(0.99, 0.005, f'{G}; code/neighbour_similarity.py, 2026-11-17', fontsize=5, color='#555555', ha='right'); fig.tight_layout(rect=(0, 0.02, 1, 1)); fig.savefig(f'{OUT}/{F}_neighbours.png', dpi=450)
with open(f'{OUT}/{F}_neighbours.tsv', 'w', newline='\n') as fh:
    fh.write('\t'.join(res[0]) + '\n'); [fh.write('\t'.join(str(v) for v in r.values()) + '\n') for r in res]
