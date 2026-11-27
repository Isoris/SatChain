"""chromosome_satellite_types.py (2026-11-17, exploratory): for every chromosome, what kind of sequence its largest satellite DNA region
is made of (5S gene array, 5S-derived satellite, 03 satellite with / without the RTE element, other), and whether the homologous region
of the other species holds the same kind (author: "each chromosome always has 5S or RTE, or something changed?").
Gar region -> Mac: the syntenic Mac interval of the Gar array (synteny_pairs.tsv); the Mac region compared = the largest satellite DNA
region of that Mac chromosome; same_place = the syntenic interval lies within 2 Mb of it. Annotation layer only; nothing feeds the definitions.
No arguments: inputs are found in the project folder. Output: extras/chromosome_satellite_types/chromosome_satellite_types.tsv"""
import os, csv, glob, collections
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); TAB = chr(9); OUT = f'{R}/extras/chromosome_satellite_types'; os.makedirs(OUT, exist_ok=True)
new = lambda pat: max(glob.glob(f'{R}/{pat}'), key=os.path.getmtime); rd = lambda f: list(csv.DictReader(open(f), delimiter=TAB))
EL = rd(new('architecture_run_*/candidate_centromere_eligibility.tsv')); ST = {(r['genome'], r['locus']): r for r in rd(new('patterns_*/P3_spacer_backbone/locus_states.tsv'))}; SY = {r['gar_array']: r for r in rd(new('synteny_*/synteny_pairs.tsv'))}
GENE = {'GarSat49': '5S gene array', 'MacSat06': '5S gene array', 'MacSat20001': '5S gene array', 'MacSat161': 'tRNA gene array'}
def kind(G, r):
    f = r['before_family']; loc = r['before_locus']
    if not loc: return 'none'
    if f in GENE: return GENE[f]
    if f == 'GarSat04': return '5S-derived satellite (GarSat04)'
    if f in ('GarSat03', 'MacSat03'):
        s = ST.get((G, loc))
        if not s: return '03 satellite, no recurrent spacer read'
        return '03 satellite + spacer ' + ('with RTE' if s['RTE_present'] == '1' else 'without RTE') + (' + 6-kb insert' if s['insert_present'] == '1' else '')
    return 'other satellite (' + f + ')'
reg = {(r['genome'], r['chrom']): r for r in EL}; rows = []
for (G, c), r in sorted(reg.items()):
    if G != 'Gar': continue
    s = SY.get(r['before_locus']); mc = s['mac_chrom'] if s else ''; m = reg.get(('Mac', mc)); a, b = (int(x) for x in m['candidate_centromere_interval'].replace(':', '-').split('-')[-2:]) if m else (0, 0)
    d = '' if not (s and m) else max(0, int(s['mac_from']) - b, a - int(s['mac_to'])); kg = kind('Gar', r); km = kind('Mac', m) if m else ''
    base = lambda k: k.split(' (')[0].split(' + spacer')[0].split(',')[0]
    rows.append(dict(gar_chrom=c.split('_')[-1], gar_region=r['before_locus'], gar_family=r['before_family'], gar_class=r['before_letter'], gar_kind=kg, syntenic_mac_chrom=mc.split('_')[-1], mac_region=m['before_locus'] if m else '',
                     mac_family=m['before_family'] if m else '', mac_class=m['before_letter'] if m else '', mac_kind=km, distance_syntenic_interval_to_mac_region_bp=d, same_place='yes' if d != '' and d <= 2e6 else 'no' if d != '' else 'NA',
                     comparison='NA' if not km else 'same kind' if kg == km else 'same family group, spacer differs' if base(kg) == base(km) else 'changed'))
with open(f'{OUT}/chromosome_satellite_types.tsv', 'w', newline=chr(10)) as fh:
    w = csv.writer(fh, delimiter=TAB, lineterminator=chr(10)); w.writerow(list(rows[0])); [w.writerow(list(r.values())) for r in rows]
for G, key in (('Gar', 'gar_kind'),): print(G, dict(collections.Counter(r[key] for r in rows)))
print('Mac', dict(collections.Counter(kind('Mac', r) for (g, c), r in reg.items() if g == 'Mac')))
print('comparison', dict(collections.Counter(r['comparison'] for r in rows)), '| same place', dict(collections.Counter(r['same_place'] for r in rows)))
print('Mac chromosomes hit by more than one Gar chromosome:', {k: v for k, v in collections.Counter(r['syntenic_mac_chrom'] for r in rows).items() if v > 1 and k})
for r in rows: print(f"  Gar {r['gar_chrom']} {r['gar_kind']:42s} -> Mac {r['syntenic_mac_chrom']:5s} {r['mac_kind']:44s} {r['same_place']:3s} {r['comparison']}")
