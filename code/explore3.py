import csv, collections, statistics as st, gzip
R='F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'; AR=R+'architecture_v49/'; X=R+'extras/'
L={'A':('Mac_SAT00626','C_mac_LG08',31481907,31799993),'B':('Mac_SAT01513','C_mac_LG22',365454,521973)}
def rows(p):
    op=gzip.open if p.endswith('.gz') else open
    with op(p,'rt',encoding='utf-8') as fh: lines=[l for l in fh if not l.startswith('#')]
    return list(csv.DictReader(lines,delimiter='\t'))
med=lambda x: st.median(x) if x else None
loci=rows(AR+'loci.tsv')
MS=rows(X+'thursday_multiscale_2026-11-23/RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz')
print('levels_sweep'); [print(r) for r in rows(AR+'levels_sweep.tsv')]
print('levels_thresholds'); [print(r) for r in rows(AR+'levels_thresholds.tsv')]
for k,(lid,ch,s,e) in L.items():
    print('#####',k,lid)
    g=[r for r in rows(AR+'geometry_types.tsv') if r['locus_id']==lid]
    print('geom groups',len(g),'n_units==1 groups',sum(r['n_units']=='1' for r in g),'units in >=2 groups',sum(int(r['n_units']) for r in g if int(r['n_units'])>=2))
    if k=='A': [print(r) for r in g]
    same=[m for m in loci if m['chrom']==ch]
    print('loci on chrom',len(same)); 
    for m in sorted(same,key=lambda m:int(m['start0'])):
        print('  ',m['locus_id'],m['start0'],m['end'],m['span_bp'],m['arch_class'],m['dominant_family'],m['candidate_centromere_array'],m['in_candidate_centromere_interval'],m['run_bp'])
    ms=[r for r in MS if r['locus_id']==lid]
    inside=lambda r: int(r['end'])>s and int(r['start0'])<e and r['chrom']==ch
    for lay in ['ACSEQ','MONO','E','TE','RTE','INS','GAP','RUN']:
        a=[r for r in ms if r['layer']==lay]; b=[r for r in a if inside(r)]
        print(lay,'window',len(a),'inside',len(b), 'bp inside',sum(int(r['end'])-int(r['start0']) for r in b))
        if lay=='ACSEQ':
            ns=[float(r['status'][2:]) for r in b]; print('  n median',med(ns),'max',max(ns) if ns else None, 'labels',collections.Counter(r['label'] for r in b), 'strand',collections.Counter(r['strand'] for r in b))
        if lay=='MONO':
            print('  fam',collections.Counter(r['family'] for r in b).most_common(8)); print('  len',collections.Counter(r['detail'].split('length=')[1] for r in b).most_common(8)); print('  strand',collections.Counter(r['strand'] for r in b))
            ids=[float(r['status'].split('=')[1]) for r in b]; print('  identity median',med(ids))
            print('  ge100bp',sum(int(r['detail'].split('length=')[1])>=100 for r in b))
        if lay=='E':
            print('  fam',collections.Counter(r['label'] for r in b).most_common(15)); print('  status',collections.Counter(r['status'] for r in b))
        if lay in('RTE','INS','GAP','TE'):
            print('  ',collections.Counter((r['label'],r['strand'],r['status']) for r in b).most_common(8))
    ae=[r for r in rows(AR+'assoc_edges_per_locus_fine.tsv') if r.get('locus_id')==lid]
    print('assoc fine', len(ae), list(ae[0].keys()) if ae else None)
    for r in sorted(ae,key=lambda r:-float(r.get('count') or r.get('n') or 0))[:8]: print('  ',r)
    ac=[r for r in rows(AR+'assoc_edges_per_locus_coarse.tsv') if r.get('locus_id')==lid]
    print('assoc coarse',len(ac))
