import csv, collections, statistics as st, gzip
R='F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'; AR=R+'architecture_v49/'
L={'A':'Mac_SAT00626','B':'Mac_SAT01513'}
def rows(p):
    op=gzip.open if p.endswith('.gz') else open
    with op(p,'rt',encoding='utf-8') as fh: lines=[l for l in fh if not l.startswith('#')]
    return list(csv.DictReader(lines,delimiter='\t'))
def med(x): return st.median(x) if x else None
for k,lid in L.items():
    print('#########',k,lid)
    r1=[r for r in rows(AR+'level1_runs.tsv') if r['locus_id']==lid]
    print('L1 runs',len(r1),'bp',sum(int(r['bp']) for r in r1),'copies',sum(int(r['copies']) for r in r1))
    print(' families',collections.Counter(r['family'] for r in r1)); print(' subfam',collections.Counter(r['subfamily'] for r in r1)); print(' letters',collections.Counter(r['letter'] for r in r1))
    print(' strand rel',collections.Counter(r['strand_relative_to_satellite'] for r in r1),'level1_call',collections.Counter(r['level1_call'] for r in r1),'kind',collections.Counter(r['kind'] for r in r1))
    print(' run bp median',med([int(r['bp']) for r in r1]),'min',min(int(r['bp']) for r in r1),'max',max(int(r['bp']) for r in r1))
    print(' copies median',med([int(r['copies']) for r in r1]), 'nmonoclass',collections.Counter(r['n_monomer_classes'] for r in r1), 'minority strand>0',sum(float(r['minority_strand_share'] or 0)>0 for r in r1))
    bf=collections.defaultdict(int)
    for r in r1: bf[r['family']]+=int(r['bp'])
    print(' bp by family',dict(bf))
    r2=[r for r in rows(AR+'level2_parts.tsv') if r['locus_id']==lid]
    print('L2 parts',len(r2),'bp',sum(int(r['bp']) for r in r2)); print(' kinds',collections.Counter(r['kind'] for r in r2)); 
    kb=collections.defaultdict(int)
    for r in r2: kb[r['kind']]+=int(r['bp'])
    print(' bp by kind',dict(kb)); print(' names top',collections.Counter(r['name'] for r in r2).most_common(12)); print(' feature_class',collections.Counter(r['feature_class'] for r in r2).most_common(10))
    f=[r for r in rows(AR+'features.tsv') if r['locus_id']==lid]
    print('features',collections.Counter((r['level'],r['kind']) for r in f))
    ints=[r for r in f if r['kind']=='INT']; print(' INT labels',collections.Counter(r['label'] for r in ints), 'INT bp median',med([int(r['bp']) for r in ints]))
    print(' GAP features',[ (r['start0'],r['end']) for r in f if 'GAP' in r['kind'].upper()])
    print(' fine kinds bp', {kk:sum(int(r['bp']) for r in f if r['kind']==kk) for kk in set(r['kind'] for r in f)})
    r3=[r for r in rows(AR+'level3_units.tsv') if r['locus_id']==lid]
    ub=[int(r['unit_bp']) for r in r3]
    print('L3',len(r3),'median',med(ub),'min',min(ub),'max',max(ub),'gap',sum(r['has_gap']=='1' for r in r3),'RTE',sum(r['has_RTE']=='1' for r in r3),'insert',sum(r['has_insert']=='1' for r in r3),'modal',sum(r['is_modal_string']=='1' for r in r3),'types',collections.Counter(r['unit_type'] for r in r3).most_common(25))
    r4=[r for r in rows(AR+'level4_unit_types.tsv') if r['locus_id']==lid]
    for r in r4[:6]: print(' L4',r['unit_type'],r['n_units'],r['share_of_units'],r['unit_bp_median'],r['modal_string'][:100])
    print(' L4 n types',len(r4),'singletons',sum(r['n_units']=='1' for r in r4))
    g=[r for r in rows(AR+'geometry_types.tsv') if r['locus_id']==lid]
    print('geometry',len(g),'units in groups',sum(int(r['n_units']) for r in g),[(r['geometry'],r['n_units']) for r in g][:12])
    for fn in ['unit_blocks_summary.tsv','unit_period.tsv','mismatch_check.tsv','mechanism_observations.tsv','core_units_across_loci.tsv','feature_strings.tsv','level4_type_order.tsv','candidate_centromere_arrays.tsv','candidate_centromere_eligibility.tsv']:
        for r in rows(AR+fn):
            if lid in r.values() or any(lid in v for v in r.values()):
                print('--',fn,{a:(b[:150] if b else b) for a,b in r.items()})
    for fn in ['geometry_shared_across_loci.tsv']:
        for r in rows(AR+fn):
            if any(lid in v for v in r.values()): print('--',fn,{a:(b[:200] if b else b) for a,b in r.items()})
