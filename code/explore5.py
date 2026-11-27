import csv, collections, gzip
R='F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'; AR=R+'architecture_v49/'
def rows(p):
    op=gzip.open if p.endswith('.gz') else open
    with op(p,'rt',encoding='utf-8') as fh: lines=[l for l in fh if not l.startswith('#')]
    return list(csv.DictReader(lines,delimiter='\t'))
l2=rows(AR+'level2_parts.tsv')
ta=set(r['name'] for r in l2 if r['locus_id']=='Mac_SAT00626'); tb=set(r['name'] for r in l2 if r['locus_id']=='Mac_SAT01513')
print('A parts',sorted(ta)); print('B parts n',len(tb)); print('shared names',ta&tb)
cb=collections.Counter((r['name'],r['feature_class']) for r in l2 if r['locus_id']=='Mac_SAT01513' and r['kind']=='TE'); print('B TE',cb.most_common(40))
print('B TE classes',collections.Counter(r['feature_class'] for r in l2 if r['locus_id']=='Mac_SAT01513' and r['kind']=='TE'))
# how many loci carry A's TE names
for t in ['TE_00000493','TE_00003409','TE_00000966','RTE','insert']:
    s=set(r['locus_id'] for r in l2 if r['name']==t); print(t,'loci',len(s), sorted(s)[:12])
ef=rows(AR+'assoc_edges_fine.tsv'); print('assoc_edges_fine header',list(ef[0].keys()))
pe=rows(AR+'assoc_edges_per_locus_fine.tsv')
ea=set(r['edge'] for r in pe if r['locus_id']=='Mac_SAT00626'); eb=set(r['edge'] for r in pe if r['locus_id']=='Mac_SAT01513'); print('shared per-locus edges',ea&eb)
for r in ef:
    if r.get('genome')=='Mac' and r.get('edge') in ea: print(' A edge genome',r)
top=[r for r in pe if r['locus_id']=='Mac_SAT01513']; top.sort(key=lambda r:-int(r['observed']))
print('B top edges',[(r['edge'],r['observed']) for r in top[:10]])
for r in ef:
    if r.get('genome')=='Mac' and r.get('edge') in set(x['edge'] for x in top[:5]): print(' B edge genome',r)
cc=rows(AR+'candidate_centromere_arrays.tsv')
for r in cc:
    if r['chrom'] in('C_mac_LG08','C_mac_LG22'): print('CEN',r['chrom'],r['candidate_centromere_interval'],r['locus_id'],r['arch_class'],r['dominant_family'])
loci=rows(AR+'loci.tsv')
for m in loci:
    if m['locus_id'] in('Gar_SAT01084','Mac_SAT01548','Mac_SAT01514','Mac_SAT00652','Mac_SAT01593'):
        print('LOC',{k:m[k] for k in ['locus_id','chrom','start0','end','arch_class','dominant_family','candidate_centromere_array','families','n_runs','unit_bp_mode','top_TE','n_units_with_RTE','RTE_share']})
print('Mac loci dominant MacSat03',sum(m['genome']=='Mac' and m['dominant_family']=='MacSat03' for m in loci),'with MacSat03 anywhere',sum(m['genome']=='Mac' and 'MacSat03:' in m['families'] for m in loci))
print('Mac loci dominant MacSatMicro_AC',sum(m['genome']=='Mac' and m['dominant_family']=='MacSatMicro_AC' for m in loci),'with it anywhere',sum(m['genome']=='Mac' and 'MacSatMicro_AC:' in m['families'] for m in loci))
print('Mac loci with both MacSat03 and MacSatMicro_AC',[m['locus_id'] for m in loci if 'MacSat03:' in m['families'] and 'MacSatMicro_AC:' in m['families']])
print('Mac loci with RTE units>0',sum(m['genome']=='Mac' and m['n_units_with_RTE'] not in('','0') for m in loci))
print('Gar loci GarSatMicro_AC dominant',sum(m['genome']=='Gar' and m['dominant_family'].startswith('GarSatMicro_AC') for m in loci), 'Gar classes of those', collections.Counter(m['arch_class'] for m in loci if m['genome']=='Gar' and m['dominant_family']=='GarSatMicro_AC'))
print('class counts Mac S with MicroAC dom',collections.Counter(m['arch_class'] for m in loci if m['genome']=='Mac' and m['dominant_family']=='MacSatMicro_AC'))
print('Mac P.te loci',[ (m['locus_id'],m['dominant_family']) for m in rows(AR+'level5_loci.tsv') if m['genome']=='Mac' and m['class_subtype']=='P.te'])
