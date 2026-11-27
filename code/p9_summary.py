"""p9_summary.py (2026-11-17, pattern 9; reads the P9 tables only).
(1) HISTORY / LOCATION / NEW per genome and for the main families, from families_<G>.tsv:
      history, deep            between subfamilies
      history or location      between arrays of a subfamily; of it 'follows place' = the part that follows candidate centromere / arm
                               beyond permuted labels (families where a subfamily has arrays of both places), 'follows chromosome' likewise
      local history            between versions inside arrays (versions amplified inside the array)
      not separated            recurrent, unstructured (unresolved versions, repeated changes, errors)
      new                      single copies (upper bound: includes errors and the rarest inherited variants)
    pooled = families weighted by their summed variation (copies stored x positions read x mean diversity); also median and range.
(2) How the number of single-copy changes of an array grows with its number of copies: slope of log10(events per position) on
    log10(copies) (1 = events proportional to copies: a rate per copy exists; 0 = the same number whatever the copies: no rate per copy).
(3) Counts of position labels and of regimes; order answers.
Outputs (P9 folder): summary_history_location_new.tsv, summary_single_copy_scaling.tsv, summary_counts.tsv
usage: p9_summary.py"""
import os, csv, collections
import numpy as np
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); P9 = f'{R}/patterns_2026-11-17/P9_variation_regimes'
def rows(p): return list(csv.DictReader(open(p), delimiter='\t')) if os.path.exists(p) else []
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return float('nan')
def wr(p, rs):
    keys = []
    for r in rs:
        for k in r:
            if k not in keys: keys.append(k)
    with open(p, 'w', newline='\n') as fh:
        fh.write('\t'.join(keys) + '\n'); [fh.write('\t'.join(str(r.get(k, 'NA')) for k in keys) + '\n') for r in rs]
f3 = lambda x: 'NA' if x != x else f'{x:.3f}'
H = []; SC = []; CN = []; MAIN = {'Gar': ['GarSat03', 'GarSat04', 'GarSat49', 'GarSat05', 'GarSat41'], 'Mac': ['MacSat03', 'MacSat06', 'MacSat20001', 'MacSat20002', 'MacSat168']}
for G in ('Gar', 'Mac'):
    fam = rows(f'{P9}/families_{G}.tsv'); fam = [f for f in fam if f['share_sub'] != 'NA']
    w = np.array([int(f['copies_stored']) * int(f['positions_read']) * fl(f['mean_diversity_per_position']) for f in fam]); S = {k: np.array([fl(f['share_' + k]) for f in fam]) for k in ('sub', 'arr', 'ver', 'rec', 'single')}
    cen = np.array([max(0.0, fl(f['cen_excess_share'])) if f['cen_excess_share'] != 'NA' and fl(f['cen_excess_share']) == fl(f['cen_excess_share']) else np.nan for f in fam]); chrom = np.array([max(0.0, fl(f['chrom_excess_share'])) if f['chrom_excess_share'] != 'NA' and fl(f['chrom_excess_share']) == fl(f['chrom_excess_share']) else np.nan for f in fam])
    multi = np.array([int(f['groups']) >= 2 for f in fam])
    def line(scope, m):
        r = dict(genome=G, scope=scope, families=int(m.sum()), copies_stored=sum(int(f['copies_stored']) for f, k in zip(fam, m) if k))
        for k, nm in (('sub', 'history_deep_between_subfamilies'), ('arr', 'history_or_location_between_arrays'), ('ver', 'local_history_versions_inside_arrays'), ('rec', 'not_separated_recurrent_unstructured'), ('single', 'new_single_copies')):
            v = S[k][m]; r[nm + '_pooled'] = f3(float((v * w[m]).sum() / w[m].sum())); r[nm + '_median'] = f3(float(np.median(v))); r[nm + '_min'] = f3(float(v.min())); r[nm + '_max'] = f3(float(v.max()))
        for nm, x in (('place', cen), ('chromosome', chrom)):
            ok = m & ~np.isnan(x)
            r[f'families_informative_for_{nm}'] = int(ok.sum()); r[f'between_arrays_following_{nm}_pooled'] = f3(float((x[ok] * S['arr'][ok] * w[ok]).sum() / w[m].sum())) if ok.any() else 'NA'
            r[f'share_of_between_arrays_following_{nm}_weighted'] = f3(float((x[ok] * S['arr'][ok] * w[ok]).sum() / max(1e-12, (S['arr'][ok] * w[ok]).sum()))) if ok.any() else 'NA'
        return r
    H.append(line('all families (>= 100 copies)', np.ones(len(fam), bool))); H.append(line('families with >= 2 arrays', multi)); H.append(line('families in one array', ~multi))
    for F in MAIN[G]:
        f = next((x for x in fam if x['family'] == F), None)
        if not f: continue
        H.append(dict(genome=G, scope=F, families=1, copies_stored=f['copies_stored'], history_deep_between_subfamilies_pooled=f['share_sub'], history_or_location_between_arrays_pooled=f['share_arr'], local_history_versions_inside_arrays_pooled=f['share_ver'],
                      not_separated_recurrent_unstructured_pooled=f['share_rec'], new_single_copies_pooled=f['share_single'], regime=f['regime'], groups=f['groups'], groups_in_candidate_centromere=f['groups_in_candidate_centromere'],
                      share_of_between_arrays_following_place_weighted=f['cen_excess_share'], place_p=f['cen_p'], share_of_between_arrays_following_chromosome_weighted=f['chrom_excess_share'], chromosome_p=f['chrom_p'], applied_definitions=f['applied_definitions_shares'], regime_runs=f['regime_runs']))
    ar = [r for r in rows(f'{P9}/arrays_rates_{G}.tsv') if int(r['copies']) >= 100]; rng = np.random.default_rng(2)
    for scope in ['all families'] + MAIN[G][:3]:
        a = [r for r in ar if scope == 'all families' or r['family'] == scope]
        if len(a) < 6: continue
        x = np.log10([int(r['copies']) for r in a]); y = np.log10([(int(r['single_copy_events']) + 0.5) / int(r['positions_read']) for r in a]); b = np.polyfit(x, y, 1)[0]; bs = [np.polyfit(x[i], y[i], 1)[0] for i in (rng.integers(0, len(a), len(a)) for _ in range(2000)) if len(set(x[i])) > 2]
        SC.append(dict(genome=G, scope=scope, arrays=len(a), copies_min=int(10 ** x.min()), copies_max=int(round(10 ** x.max())), slope_events_per_position_on_copies=f3(b), lo=f3(float(np.percentile(bs, 2.5))), hi=f3(float(np.percentile(bs, 97.5))),
                       reading='1 = events proportional to copies (a rate per copy exists); 0 = same number of single-copy changes whatever the number of copies'))
    for nm, c in (('position label', collections.Counter(r['label'] for r in rows(f'{P9}/positions_{G}.tsv'))), ('family regime', collections.Counter(f['regime'] for f in rows(f'{P9}/families_{G}.tsv'))), ('order of versions (arrays)', collections.Counter(r['answer'] for r in rows(f'{P9}/order_arrays_{G}.tsv'))),
                  ('regime same in all runs', collections.Counter(f['regime_same_in_all_runs'] for f in rows(f'{P9}/families_{G}.tsv')))):
        tot = sum(c.values())
        for k, v in c.most_common(): CN.append(dict(genome=G, what=nm, item=k, count=v, share=f3(v / tot)))
wr(f'{P9}/summary_history_location_new.tsv', H); wr(f'{P9}/summary_single_copy_scaling.tsv', SC); wr(f'{P9}/summary_counts.tsv', CN)
for r in H: print({k: v for k, v in r.items() if 'pooled' in k or k in ('genome', 'scope', 'families')})
for r in SC: print(r)
