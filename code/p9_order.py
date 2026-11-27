"""p9_order.py (2026-11-17, pattern 9; reads P9_variation_regimes/collect only).
ORDER OF VERSIONS ALONG EVERY ARRAY: reconciles 'variant order is like shuffled' (plot inspection, runs test on <= 150 sampled copies)
with 'versions follow each other in repeating motifs' (array_versions.py on consecutive copies).
Per array (all stored copies of the family in the array, genome order, first ORDCAP copies; arrays with >= MINORD copies): versions are
called inside the array (satutils.versions.call_versions, absorb=True), the array is written as a string, and
satutils_contrib.p9_utils.order_call gives ONE answer (one version / unresolved / shuffled-like / domains / alternating /
repeating motif / domains + repeating motif) from three tests against shuffled strings and first-order Markov strings.
The two earlier procedures are re-run on the same strings: (1) runs test on 150 copies sampled at random (order kept; |z| < 2 =
'like shuffled'), (2) best lag above the shuffled 95th percentile + 0.05 (array_versions.py 'periodic').
Sweep of the version rule (RULES) with two discriminators: the share of copies placed, and the calls on the same array after
permuting every column independently (no versions and no order left: any structure call there is a false positive).
Outputs (P9 folder): order_arrays_<G>.tsv, order_strings_<G>.tsv, order_sweep.tsv, order_reconcile.tsv,
detector_version_order.tsv (one row per array), detector_version_motif.tsv (one row per repeated motif)
usage: p9_order.py"""
import sys, os, csv, collections, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils_contrib import p9_utils as U
from satutils.versions import call_versions, to_string, lag_profile, tandem_motifs, canonical_rotation, block_repeats
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); P9 = f'{R}/patterns_2026-11-17/P9_variation_regimes'
MINCOP = 100; MINORD = 60; ORDCAP = 3000; SWCAP = 1000; t0 = time.time()
RULES = {'used: second base >= 5 %, version >= 2 %, absorb': dict(min_second=0.05, min_share=0.02, absorb=True), 'exact haplotypes (array_versions.py)': dict(min_second=0.05, min_share=0.02, absorb=False),
         'second base >= 3 %': dict(min_second=0.03, min_share=0.02, absorb=True), 'second base >= 10 %': dict(min_second=0.10, min_share=0.02, absorb=True), 'version >= 1 %': dict(min_second=0.05, min_share=0.01, absorb=True),
         'version >= 5 %': dict(min_second=0.05, min_share=0.05, absorb=True), 'linked positions only': dict(min_second=0.05, min_share=0.02, absorb=True, linked=True)}
USED = next(iter(RULES)); STRUCT = ('domains', 'alternating', 'repeating motif', 'domains + repeating motif')
def rows(p): return list(csv.DictReader(open(p), delimiter='\t'))
def wr(p, rs):
    keys = []
    for r in rs:
        for k in r:
            if k not in keys: keys.append(k)
    with open(p, 'w', newline='\n') as fh:
        fh.write('\t'.join(keys) + '\n'); [fh.write('\t'.join(str(r.get(k, 'NA')) for k in keys) + '\n') for r in rs]
def runs_z(t, rng, n=200):
    x = np.frombuffer(t.encode(), dtype='S1'); r0 = 1 + (x[1:] != x[:-1]).sum(); nr = []
    for _ in range(n): y = rng.permutation(x); nr.append(1 + (y[1:] != y[:-1]).sum())
    return float((r0 - np.mean(nr)) / (np.std(nr) or 1.0))
SW = collections.defaultdict(lambda: collections.defaultdict(list)); DETO = []; DETM = []; REC = collections.Counter(); ALL = []
for G in ('Gar', 'Mac'):
    OUT = []; STR = []
    for fr_ in rows(f'{P9}/collect/{G}/families_collected.tsv'):
        F = fr_['family']
        if int(fr_['copies_stored']) < MINCOP: continue
        M = np.load(f'{P9}/collect/{G}/{F}.npy'); allr = rows(f'{P9}/collect/{G}/{F}.meta.tsv'); valid = (M < 4).mean(0) >= 0.8
        if valid.sum() < 5: continue
        by = collections.defaultdict(list); nall = collections.Counter()
        for r in allr:
            nall[r['array']] += 1
            if int(r['row']) >= 0: by[r['array']].append((int(r['start0']), int(r['row']), r))
        for a, v in sorted(by.items()):
            if len(v) < MINORD: continue
            v.sort(); v = v[:ORDCAP]; X = M[[x[1] for x in v]][:, valid]; n = len(v); chrom = v[0][2]['chrom']; s0 = v[0][0]; e0 = int(v[-1][2]['end']); rng = np.random.default_rng(7)
            lab, V, pos = call_versions(X, **RULES[USED]); s = to_string(lab); o = U.order_call(s); t = s.replace('x', '')
            # the two earlier procedures on the same string
            if len(t) >= 30 and len(set(t)) > 1:
                i = np.sort(rng.choice(len(t), min(150, len(t)), replace=False)); zs = runs_z(''.join(t[k] for k in i), rng); old1 = 'domains' if zs < -2 else 'alternating' if zs > 2 else 'like shuffled'
                prof, ch, best, s95 = lag_profile(t, 60, 100); old2 = 'periodic' if best and prof[best] > s95 + 0.05 else 'not periodic'
            else: zs = float('nan'); old1 = old2 = 'not tested'
            br = block_repeats(X[:1500]) if n >= 20 else {}
            mot, cov = tandem_motifs(t, 14) if o['call'] not in ('too few copies', 'unresolved', 'one version') else ([], 0.0)
            wc = collections.Counter(); wn = collections.Counter(); wmax = collections.Counter()
            for i, m_, r_, w in mot: k = canonical_rotation(w); wc[k] += m_ * r_; wn[k] += 1; wmax[k] = max(wmax[k], r_)
            # sweep of the version rule + column-permuted null (first SWCAP copies, fewer null strings)
            calls = {}
            Xs = X[:SWCAP]; Xp = Xs.copy()
            for c in range(Xp.shape[1]): Xp[:, c] = rng.permutation(Xp[:, c])
            for nm, kw in RULES.items():
                l2 = call_versions(Xs, **kw)[0]; c2 = U.order_call(to_string(l2), n_null=30) if not (nm == USED and n <= SWCAP) else o; calls[nm] = c2['call']
                lp = call_versions(Xp, **kw)[0]; cp = U.order_call(to_string(lp), n_null=30)
                SW[(G, nm)]['call'].append(c2['call']); SW[(G, nm)]['placed'].append(float((l2 >= 0).mean())); SW[(G, nm)]['versions'].append(int(l2.max()) + 1); SW[(G, nm)]['null_call'].append(cp['call']); SW[(G, nm)]['null_versions'].append(int(lp.max()) + 1)
            agree = sum(1 for c in calls.values() if c == o['call']); conf = 'clear' if agree >= len(RULES) - 1 else 'weak'
            row = dict(genome=G, family=F, array=a, chrom=chrom, start0=s0, end=e0, copies_in_string=n, copies_of_family_in_array=nall[a], variable_positions=len(pos), answer=o['call'], rules_agreeing=f'{agree}/{len(RULES)}', confidence=conf)
            row.update({k: v_ for k, v_ in o.items() if k not in ('call', 'copies')}); row.update(runs_z_150_sampled_copies=round(zs, 2) if zs == zs else 'NA', earlier_call_runs_test_150_sampled=old1, earlier_call_best_lag=old2,
                                                                                     exact_block_repeats=';'.join(f'{k}:{v_}' for k, v_ in sorted(br.items())) or 'none', calls_by_rule=';'.join(f'{k}={v_}' for k, v_ in calls.items()))
            OUT.append(row); ALL.append(row); STR.append(dict(genome=G, family=F, array=a, chrom=chrom, copies=n, answer=o['call'], string_in_genome_order=s)); REC[(G, old1, old2, o['call'])] += 1
            DETO.append(U.detector_row('version_order', G, a, chrom, s0, e0, item=o['call'], count=n, frequency=o['motif_share'] if o['motif_share'] == o['motif_share'] else 'NA', confidence=conf,
                                       evidence=dict(frequency_is='share of the copies inside repeated motifs', versions=o['versions'], top_share=o['top_share'], placed=o['placed_share'], runs_z=o['runs_z'], period=o['period'], period_peak=o['period_peak'], period_null_max=o['period_null_max'],
                                                     motif_null95=o['motif_null95'], motif_markov95=o['motif_markov95'], beyond_markov=o['beyond_markov'], rules_agreeing=f'{agree}/{len(RULES)}'), family=F, top_motifs=o['top_motifs']))
            for k, bp in wc.most_common():
                DETM.append(U.detector_row('version_motif', G, a, chrom, s0, e0, item=k, count=bp // len(k), frequency=round(bp / max(1, len(t)), 4), confidence='clear' if o['call'] in ('repeating motif', 'domains + repeating motif') and wmax[k] >= 5 else 'weak',
                                           evidence=dict(frequency_is='share of the placed copies of the array inside head-to-tail repeats of this motif', count_is='motif units', stretches=wn[k], longest_stretch_units=wmax[k], motif_length=len(k), array_answer=o['call'], array_motif_null95=o['motif_null95']), family=F, motif_length=len(k)))
        print(G, F, 'arrays so far', len(OUT), f'{(time.time() - t0) / 60:.1f} min', flush=True)
    wr(f'{P9}/order_arrays_{G}.tsv', OUT); wr(f'{P9}/order_strings_{G}.tsv', STR)
S = []
for (G, nm), d in SW.items():
    c = collections.Counter(d['call']); cn = collections.Counter(d['null_call']); n = len(d['call'])
    S.append(dict(genome=G, version_rule=nm, arrays=n, placed_share_median=round(float(np.median(d['placed'])), 3), placed_share_min=round(float(np.min(d['placed'])), 3), versions_median=float(np.median(d['versions'])), **{('n_' + k.replace(' ', '_').replace('+', 'and')): c.get(k, 0) for k in ('one version', 'unresolved', 'shuffled-like') + STRUCT + ('too few copies',)},
                  permuted_columns_structure_calls=sum(cn.get(k, 0) for k in STRUCT), permuted_columns_versions_median=float(np.median(d['null_versions'])), permuted_columns_calls=';'.join(f'{k}:{v}' for k, v in cn.most_common()), note=f'first {SWCAP} copies of each array, 30 null strings'))
wr(f'{P9}/order_sweep.tsv', S)
wr(f'{P9}/order_reconcile.tsv', [dict(genome=g, earlier_runs_test_on_150_sampled_copies=a, earlier_best_lag_rule=b, answer_all_consecutive_copies=c, arrays=n) for (g, a, b, c), n in sorted(REC.items())])
wr(f'{P9}/detector_version_order.tsv', DETO); wr(f'{P9}/detector_version_motif.tsv', DETM); print('done', f'{(time.time() - t0) / 60:.1f} min')
