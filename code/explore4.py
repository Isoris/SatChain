import csv, collections, statistics as st, gzip
X='F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/'
def rows(p):
    op=gzip.open if p.endswith('.gz') else open
    with op(p,'rt',encoding='utf-8') as fh: lines=[l for l in fh if not l.startswith('#')]
    return list(csv.DictReader(lines,delimiter='\t'))
E=X+'E_period_modules_2026-11-23/RESULTS/'
s=[r for r in rows(E+'SAT_E_SCALES_v2_2026-11-23.tsv') if r['SAT_array']=='Mac_SAT01513']
print('SCALES rows',len(s),collections.Counter(r['level'] for r in s))
print(' runs',len(set(r['SAT_run'] for r in s)),'E fams',len(set(r['E_family'] for r in s)))
print(' module_call',collections.Counter(r['module_call'] for r in s))
print(' verdict',collections.Counter(r['nested_periodicity_verdict'] for r in s))
print(' monomer ge100',collections.Counter(r['module_vs_monomer_ge100'] for r in s), collections.Counter(r['run_step03_bp_in_classes_ge100'] for r in s))
print(' primitive',collections.Counter((r['primitive_motif'],r['minimal_primitive_period_bp']) for r in s))
for r in s:
    if r['module_call'] in('module support','module call, not shift-stable') or r['E_family'] in ('Mac_AC_E71','Mac_AC_E90'):
        print('  ',r['level'],r['SAT_run'],r['E_family'],r['E_copies'],'tract_n',r['tract_n_median'],r['tract_bp_median'],'modper',r['module_period_bp'],r['module_S'],r['module_call'],r['module_q'],r['nested_periodicity_verdict'])
lv=[r for r in s if r['level']!='SAT_run']
for r in lv[:10]: print(' other level',{k:v for k,v in r.items() if v})
m=[r for r in rows(E+'MODULE_TEST_RUNS_2026-11-23.tsv') if r['SAT_array']=='Mac_SAT01513']
print('MODULE_TEST_RUNS',len(m),collections.Counter(r['module_call'] for r in m))
for r in m: print('  ',r['SAT_run'],r['E_family'],r['copies'],r['module_length_start_to_start_median'],r['intervening_tract_median'],r['motif_units_in_tract_median'],r['S_obs'],r['P_module'],r['q_BH'],r['shift_robust_share'],r['E_model_status'],r['module_call'])
sp=[r for r in rows(E+'E71_E90_SPACING_DEFINITION_2026-11-23.tsv') if r['SAT_array']=='Mac_SAT01513']
print('SPACING',len(sp))
for r in sp: print('  ',r['E_family'],r['SAT_run'],r['copies'],r['start_to_start_median'],r['end_to_start_median'])
pt=[r for r in rows(E+'E_PERIOD_TABLE_2026-11-23.tsv.gz') if r['SAT_array']=='Mac_SAT01513']
print('PERIOD TABLE',len(pt),'fams',len(set(r['E_family'] for r in pt)))
print(' E_status',collections.Counter(r['E_status'] for r in pt)); print(' hmm',collections.Counter(r['hmm_v1_status'] for r in pt)); print(' model_conf',collections.Counter(r['model_confidence'] for r in pt)); print(' E_model_status',collections.Counter(r['E_model_status'] for r in pt))
print(' verdict',collections.Counter(r['nested_periodicity_verdict'] for r in pt)); print(' direct',collections.Counter(r['direct_run_overlap'] for r in pt)); print(' host class',collections.Counter(r['host_repeat_class'] for r in pt)); print(' block_class',collections.Counter(r['block_class'] for r in pt))
print(' module_call',collections.Counter(r['module_call'] for r in pt))
print(' fam top',collections.Counter(r['E_family'] for r in pt).most_common(12))
print(' supported',collections.Counter(r['supported'] for r in pt), 'informative',collections.Counter(r['informative_core'] for r in pt))
# A window check
pa=[r for r in rows(E+'E_PERIOD_TABLE_2026-11-23.tsv.gz') if r['LG'] in('C_mac_LG08','LG08') ]
print('LG08 E calls',len(pa), [ (r['E_start'],r['SAT_array']) for r in pa if 31400000<int(r['E_start'])<31900000][:5])
H=X+'E_hierarchy_E71_2026-11-23/RESULTS/'
for f in ['E71_ARRAY_TEST_2026-11-23.tsv','E71_ARRAY_POSTHOC3_2026-11-23.tsv','E71_ARRAY_BEST_BLOCK_2026-11-23.tsv','E71_ARRAY_CONTROLS_SUMMARY_2026-11-23.tsv','E71_ARRAY_POSTHOC2_2026-11-23.tsv']:
    print('==',f)
    for r in rows(H+f)[:6]: print('  ',{k:(v[:80] if v else v) for k,v in r.items()})
pu=rows(H+'PERIODIC_UNIT_ARRAYS_2026-11-23.tsv'); print('PU arrays header',list(pu[0].keys())); pb=[r for r in pu if 'SAT01513' in ''.join(r.values())]; print(' B rows',len(pb)); [print('  ',r) for r in pb[:8]]
