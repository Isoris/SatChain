import csv, collections, sys
R='F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'
A='Mac_SAT00626'; B='Mac_SAT01513'
def rows(p, comment='#'):
    with open(p, encoding='utf-8') as fh:
        lines=[l for l in fh if not l.startswith(comment)]
    r=csv.DictReader(lines, delimiter='\t'); return list(r)
fam={'MacSat03','MacSatMicro_AC','MacSatLowC_AC','MacSatLowC_AG','MacSat30052','MacSat01'}
D=R+'denovo_final_v49/Mac/'
for f,key in [('families.tsv','family'),('subfamilies.tsv','family'),('letters.tsv','family'),('families_homogeneity.tsv','sequence_type'),('subfamily_pairs.tsv','family'),('length_forms.tsv','family')]:
    print('===',f)
    for r in rows(D+f):
        if r.get('family') in fam or r.get(list(r.keys())[0]) in fam:
            print({k:v for k,v in r.items() if k not in('silhouette_by_k','representative') or len(v)<200})
for f in ['name_crosswalk.tsv','name_crosswalk_v48.tsv']:
    print('===',f)
    for r in rows(D+f):
        if any(x in fam for x in r.values()) or any(('MacSat03' in v or 'MacSatMicro_AC' in v or 'MacSat01' == v) for v in r.values()):
            if r.get('genome','Mac')=='Mac': print(r)
