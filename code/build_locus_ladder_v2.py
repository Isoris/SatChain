"""build_locus_ladder_v2.py (2026-11-23, lane v2): three-locus ladder A / B / C with the H4 monomer-community row, genome-wide context per row,
community graph block and pairwise links. v1 outputs (LOCUS_LADDER_2026-11-23.*) are READ, never rewritten.
A = Mac_SAT00626 (composite: MacSat03 + RTE + ~6-kb insert), B = Mac_SAT01513 (MacSatMicro_AC compound), C = Mac_SAT01029 (bridge: the only
locus genome-wide with a Sat03 family and a Micro/LowC AC family in level1_runs).
Inputs: v1 JSON (A / B cells), escan_v2.py + escan_v2_controls.py results (E scan of A and C), architecture_v49 tables, monomer_graph
letter tables, step-03 copies of both genomes (streamed once, cached in RESULTS/_step03_locus_letters.json), E period / module lanes.
Writes RESULTS/LOCUS_LADDER_v2_2026-11-23.json (< 150 KB) and RESULTS/LOCUS_LADDER_v2_2026-11-23.tsv. usage: python -I build_locus_ladder_v2.py"""
import csv, gzip, json, os, sys, site, collections, statistics as st, datetime, bisect
sys.path.append(site.getusersitepackages())   # networkx under python -I

V = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'
AR = V + 'architecture_v49/'; X = V + 'extras/'; MG = AR + 'monomer_graph/'
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(os.path.dirname(HERE), 'RESULTS')
SRC = {
    'v1': OUT + '/LOCUS_LADDER_2026-11-23.json', 'escan': OUT + '/_escan_v2.json', 'esctl': OUT + '/_escan_v2_controls.json',
    'escan_tsv': OUT + '/ESCAN_v2_{elements,copies,blocks,modules,controls,catalogue_match}_2026-11-23.tsv',
    'esctl_tsv': OUT + '/ESCAN_v2_controls_A_2026-11-23.tsv',
    'loci': AR + 'loci.tsv', 'l5': AR + 'level5_loci.tsv', 'axes': AR + 'axes_loci.tsv', 'l1': AR + 'level1_runs.tsv', 'l2': AR + 'level2_parts.tsv',
    'l3': AR + 'level3_units.tsv', 'l4': AR + 'level4_unit_types.tsv', 'geom': AR + 'geometry_types.tsv', 'feat': AR + 'features.tsv',
    'aloc': AR + 'assoc_edges_per_locus_fine.tsv', 'uperiod': AR + 'unit_period.tsv', 'cen': AR + 'candidate_centromere_arrays.tsv',
    'mech': AR + 'mechanism_observations.tsv', 'mism': AR + 'mismatch_check.tsv', 'core': AR + 'core_units_across_loci.tsv',
    'mg_nodes': MG + 'monomer_graph_{G}_letter_nodes.tsv', 'mg_edges': MG + 'monomer_graph_{G}_letter_edges.tsv',
    'mg_comm': MG + 'monomer_graph_{G}_letter_communities.tsv', 'mg_sum': MG + 'monomer_graph_{G}_letter_summary.tsv',
    'cf': V + 'denovo_final_v49/{G}/classes_families.tsv', 'fam': V + 'denovo_final_v49/Mac/families.tsv', 'sub': V + 'denovo_final_v49/Mac/subfamilies.tsv',
    'xw': V + 'denovo_final_v49/Mac/name_crosswalk.tsv',
    'step03': V + 'out/fClaHyb_{G}_satellites/03_monomer_copies.tsv', 'step03new': V + 'new03_{G}/03_monomer_copies.tsv',
    'ms': X + 'thursday_multiscale_2026-11-23/RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz',
    'eper': X + 'E_period_modules_2026-11-23/RESULTS/E_PERIOD_TABLE_2026-11-23.tsv.gz', 'mtr': X + 'E_period_modules_2026-11-23/RESULTS/MODULE_TEST_RUNS_2026-11-23.tsv',
    'c4el': X + 'compounds_v4/Mac_elements.tsv', 'c4cm': X + 'compounds_v4/Mac_cluster_members.tsv', 'c4reg': X + 'compounds_v4/Mac_regions.tsv',
    'c4cmp': X + 'compounds_v4/Mac_compounds.tsv', 'c4cal': X + 'compounds_v4/calibration/calibration.tsv',
    'gaps': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.gaps.fromFASTA.bed',
}
LOCI = {'A': 'Mac_SAT00626', 'B': 'Mac_SAT01513', 'C': 'Mac_SAT01029'}
INV = {v: k for k, v in LOCI.items()}


def rows(p):
    op = gzip.open if p.endswith('.gz') else open
    with op(p, 'rt', encoding='utf-8') as fh:
        return list(csv.DictReader([l for l in fh if not l.startswith('#')], delimiter='\t'))


def med(x): return round(st.median(x), 1) if x else None
def ov(a, b, c, d): return max(0, min(b, d) - max(a, c))
def fnum(x):
    try: return float(x)
    except (TypeError, ValueError): return None


v1 = json.load(open(SRC['v1'], encoding='utf-8'))
ES = json.load(open(SRC['escan'], encoding='utf-8')); ESC = json.load(open(SRC['esctl'], encoding='utf-8'))
ECOP = rows(OUT + '/ESCAN_v2_copies_2026-11-23.tsv')
loci = rows(SRC['loci']); LOC = {m['locus_id']: m for m in loci}
L5 = {m['locus_id']: m for m in rows(SRC['l5'])}; AX = {m['locus_id']: m for m in rows(SRC['axes'])}
l1 = rows(SRC['l1']); l2 = rows(SRC['l2']); l3 = rows(SRC['l3']); l4 = rows(SRC['l4']); geom = rows(SRC['geom']); feat = rows(SRC['feat'])
aloc = rows(SRC['aloc']); UP = {r['locus_id']: r for r in rows(SRC['uperiod'])}; CEN = rows(SRC['cen'])
MECH = {r['locus_id']: r for r in rows(SRC['mech'])}; MISM = {r['locus_id']: r for r in rows(SRC['mism'])}
FAM = {r['family']: r for r in rows(SRC['fam'])}; SUB = {r['subfamily']: r for r in rows(SRC['sub'])}
XW = {r['name_final']: r for r in rows(SRC['xw']) if r['genome'] == 'Mac'}
MSall = rows(SRC['ms']); ACSEQ = [r for r in MSall if r['layer'] == 'ACSEQ']; del MSall
EPER = rows(SRC['eper']); MTR = rows(SRC['mtr']); C4EL = {r['element']: r for r in rows(SRC['c4el'])}
C4REG = rows(SRC['c4reg']); C4CMP = rows(SRC['c4cmp']); C4CM = rows(SRC['c4cm'])
GAPS = {G: [l.rstrip('\n').split('\t') for l in open(SRC['gaps'].format(G=G), encoding='utf-8') if l.strip()] for G in ('Gar', 'Mac')}
by_locus = lambda tab: collections.Counter(r['locus_id'] for r in tab)
L1BY = collections.defaultdict(list)
for r in l1: L1BY[r['locus_id']].append(r)
L2BY = collections.defaultdict(list)
for r in l2: L2BY[r['locus_id']].append(r)
L3BY = collections.defaultdict(list)
for r in l3: L3BY[r['locus_id']].append(r)

# ---------------------------------------------------------------- monomer graph
MGN, MGE, MGC, MGS = {}, {}, {}, {}
for G in ('Gar', 'Mac'):
    MGN[G] = {r['node']: r for r in rows(SRC['mg_nodes'].format(G=G))}; MGE[G] = rows(SRC['mg_edges'].format(G=G))
    MGC[G] = {r['community']: r for r in rows(SRC['mg_comm'].format(G=G))}; MGS[G] = {r['quantity']: r['value'] for r in rows(SRC['mg_sum'].format(G=G))}

# ---------------------------------------------------------------- step-03 stream (cached): per locus letter copies (identity >= 80)
CACHE = OUT + '/_step03_locus_letters.json'
LOCSET = {G: {m['locus_id'] for m in loci if m['genome'] == G} for G in ('Gar', 'Mac')}
if os.path.exists(CACHE):
    S03 = json.load(open(CACHE, encoding='utf-8'))
else:
    S03 = {}
    for G in ('Gar', 'Mac'):
        cls = {(r['array_id'], r['monomer_class']): r['letter'] for r in rows(SRC['cf'].format(G=G))}
        for p in (SRC['step03'].format(G=G), SRC['step03new'].format(G=G)):
            if not os.path.exists(p): continue
            with open(p, encoding='utf-8') as fh:
                h = fh.readline().rstrip('\n').split('\t'); ix = {c: i for i, c in enumerate(h)}
                iA, iI, iM, iL, iF = ix['array_id'], ix['best_alignment_identity'], ix['monomer_class'], ix['observed_length_bp'], ix['family_id']
                mx = max(iA, iI, iM, iL, iF) + 1
                for line in fh:
                    f = line.split('\t', mx); a = f[iA]
                    if a not in LOCSET[G]: continue
                    d = S03.setdefault(a, dict(all=0, conf=0, ge100=0, letters={}, fams={}))
                    d['all'] += 1
                    try: idn = float(f[iI])
                    except ValueError: continue
                    if idn < 80: continue
                    d['conf'] += 1; d['ge100'] += int(f[iL]) >= 100
                    lt = cls.get((a, f[iM]), '') or 'unlabelled'; d['letters'][lt] = d['letters'].get(lt, 0) + 1
                    d['fams'][f[iF]] = d['fams'].get(f[iF], 0) + 1
        print(G, 'step-03 streamed', flush=True)
    json.dump(S03, open(CACHE, 'w', encoding='utf-8'))


def communities(lid):
    G = LOC[lid]['genome']; d = S03.get(lid, {}); cc = collections.Counter(); nodes_in = 0; out_graph = 0; unl = 0
    for lt, n in d.get('letters', {}).items():
        nd = MGN[G].get(lt)
        if lt == 'unlabelled' or not nd: unl += n; continue
        if nd['in_graph'] == '1' and nd['community']: cc[nd['community']] += n; nodes_in += 1
        else: out_graph += n
    tot = sum(cc.values()) + out_graph + unl
    return dict(communities=len(cc), copies_in_graph=sum(cc.values()), copies_letter_not_in_graph=out_graph, copies_unlabelled=unl,
                top=cc.most_common(5), top_share=round(cc.most_common(1)[0][1] / tot, 3) if cc else 0.0, letters=len(d.get('letters', {})))


# ---------------------------------------------------------------- per-locus metrics (genome distributions)
def eper_count():
    c = collections.Counter(r['SAT_array'] for r in EPER); return c
EPC = eper_count(); MTC = collections.Counter(r['SAT_array'] for r in MTR); MTS = collections.Counter(r['SAT_array'] for r in MTR if r['module_call'] == 'module support')
ACIN = collections.Counter()
for r in ACSEQ:
    m = LOC.get(r['locus_id'])
    if m and r['chrom'] == m['chrom'] and ov(int(r['start0']), int(r['end']), int(m['start0']), int(m['end'])): ACIN[r['locus_id']] += 1
ACSCAN = {r['locus_id'] for r in ACSEQ}
EDG = by_locus(aloc); P2 = by_locus(l2); T4 = by_locus(l4); GG = by_locus(geom)
MICRO = {lid for lid, v in L1BY.items() if any('Micro' in r['family'] or 'LowC' in r['family'] for r in v)}
DOMCNT = collections.Counter((m['genome'], m['dominant_family']) for m in loci); CHRCNT = collections.Counter(m['chrom'] for m in loci)


def gaps_in(m):
    ch, s, e = m['chrom'], int(m['start0']), int(m['end'])
    return sum(1 for g in GAPS[m['genome']] if g[0] == ch and ov(int(g[1]), int(g[2]), s, e))


METRICS = {
    'S1': [('unit_bp_mode', lambda m: fnum(m['unit_bp_mode']))],
    'S2': [('ACSEQ_tracts_in_span (ACSEQ-scanned loci only)', lambda m: ACIN.get(m['locus_id'], 0) if m['locus_id'] in ACSCAN else None)],
    'S3': [('v4_E_copies_per_locus (loci with Micro/LowC runs = v4-scanned)', lambda m: EPC.get(m['locus_id'], 0) if m['locus_id'] in MICRO else None)],
    'S4': [('module_tests_per_locus (v4-scanned loci)', lambda m: MTC.get(m['locus_id'], 0) if m['locus_id'] in MICRO else None),
           ('module_support_units (v4-scanned loci)', lambda m: MTS.get(m['locus_id'], 0) if m['locus_id'] in MICRO else None)],
    'S5': [('step03_confident_copies', lambda m: S03.get(m['locus_id'], {}).get('conf', 0)),
           ('mean_identity', lambda m: fnum(m['mean_identity']))],
    'S6': [('letters_among_confident_copies', lambda m: len(S03.get(m['locus_id'], {}).get('letters', {})))],
    'H1': [('n_subfamilies', lambda m: fnum(m['n_subfamilies']))],
    'H2': [('n_families', lambda m: fnum(m['n_families'])), ('dominant_family_share', lambda m: fnum(m['dominant_family_share']))],
    'H4': [('monomer_communities_per_locus', lambda m: communities(m['locus_id'])['communities']),
           ('largest_community_share_of_confident_copies', lambda m: communities(m['locus_id'])['top_share'])],
    'L1': [('n_runs', lambda m: fnum(m['n_runs'])), ('run_bp', lambda m: fnum(m['run_bp']))],
    'L2': [('level2_parts', lambda m: P2.get(m['locus_id'], 0))],
    'M1': [('n_interruptions', lambda m: fnum(m['n_interruptions'])), ('int_per_100kb', lambda m: fnum(m['int_per_100kb']))],
    'L3': [('n_units', lambda m: fnum(m['n_units']) or 0.0), ('unit_regularity', lambda m: fnum(m['unit_regularity']))],
    'L4': [('unit_types', lambda m: T4.get(m['locus_id'], 0)), ('geometry_groups', lambda m: GG.get(m['locus_id'], 0))],
    'L5': [('margin', lambda m: fnum(m['margin']))],
    'X1': [('observed_fine_edges', lambda m: EDG.get(m['locus_id'], 0))],
    'X2': [('loci_on_chromosome', lambda m: CHRCNT[m['chrom']]), ('distance_to_chromosome_end_bp', lambda m: fnum(AX[m['locus_id']]['distance_to_chromosome_end_bp']))],
    'X3': [('loci_with_same_dominant_family', lambda m: DOMCNT[(m['genome'], m['dominant_family'])])],
    'Q1': [('fasta_gaps_in_locus', gaps_in)],
    'Q2': [('sweep_stability', lambda m: fnum(m['sweep_stability']))],
}


def summ(v):
    v = sorted(x for x in v if x is not None)
    if not v: return dict(n=0)
    q = lambda p: v[min(len(v) - 1, int(round(p * (len(v) - 1))))]
    return dict(n=len(v), min=v[0], q1=q(0.25), median=q(0.5), q3=q(0.75), max=v[-1], mean=round(sum(v) / len(v), 3))


def pct(v, x):
    v = [y for y in v if y is not None]
    if x is None or not v: return None
    return round(100 * (sum(y < x for y in v) + 0.5 * sum(y == x for y in v)) / len(v), 1)


VALS = {}
for row, ms in METRICS.items():
    for name, fn in ms:
        for G in ('Gar', 'Mac'):
            VALS[(row, name, G)] = {m['locus_id']: fn(m) for m in loci if m['genome'] == G}
GENOME = {}
for row, ms in METRICS.items():
    blk = {'Mac': {}, 'Gar': {}, 'placement': {}}
    for name, fn in ms:
        for G in ('Gar', 'Mac'): blk[G][name] = summ(VALS[(row, name, G)].values())
        for k, lid in LOCI.items():
            x = VALS[(row, name, 'Mac')][lid]; blk['placement'].setdefault(lid, {})[name] = dict(value=x, percentile=pct(VALS[(row, name, 'Mac')].values(), x))
    GENOME[row] = blk
# class counts for L5 (categorical)
for G in ('Gar', 'Mac'): GENOME['L5'][G]['class_counts'] = dict(collections.Counter(m['arch_class'] for m in loci if m['genome'] == G))
for G in ('Gar', 'Mac'): GENOME['X2'][G]['candidate_centromere_arrays'] = sum(m['candidate_centromere_array'] == '1' for m in loci if m['genome'] == G)
for k, lid in LOCI.items(): GENOME['L5']['placement'][lid]['class'] = f"{LOC[lid]['arch_class']} (share of Mac loci in this class {round(sum(m['arch_class'] == LOC[lid]['arch_class'] for m in loci if m['genome'] == 'Mac') / sum(m['genome'] == 'Mac' for m in loci), 3)})"
GENOME['H3'] = {'Mac': {'note': 'no superfamily tier in denovo_final_v49 (not computed)'}, 'Gar': {'note': 'not computed'}, 'placement': {lid: 'TODO' for lid in LOCI.values()}}
GENOME['S4b'] = {'Mac': {'note': 'E71 array-level test exists for one array (Mac_SAT01513) only'}, 'Gar': {'note': 'not run'}, 'placement': {lid: ('tested' if k == 'B' else 'NA') for k, lid in LOCI.items()}}
# local E scan numbers placed against the v4 distribution
ELE = ES['elements']; CTL = ES['controls']; BLK = ES['blocks']; MOD = ES['modules']; CATM = ES['catalogue_match']
for k in ('A', 'C'):
    lid = LOCI[k]; n = sum(int(r['copies']) for r in ELE if r['locus'] == lid)
    GENOME['S3']['placement'][lid]['local_scan_E_cluster_copies (escan_v2)'] = dict(value=n, percentile=pct(VALS[('S3', 'v4_E_copies_per_locus (loci with Micro/LowC runs = v4-scanned)', 'Mac')].values(), n),
                                                                                    note='local escan_v2 count vs v4 genome-wide counts (different seeds / clustering scope)')

# ---------------------------------------------------------------- C cells
cells = {lid: dict(v1['cells'][lid]) for lid in (LOCI['A'], LOCI['B'])}
cells[LOCI['C']] = {}
def cell(k, row, state, value, measures, source, unknown, next_test, node):
    cells[LOCI[k]][row] = dict(state=state, value=value, measures=measures, source=source, unknown=unknown, next_test=next_test, branch_node=node)


lidC = LOCI['C']; mC = LOC[lidC]; chC, sC, eC = mC['chrom'], int(mC['start0']), int(mC['end'])
runsC = L1BY[lidC]; partsC = L2BY[lidC]; unitsC = L3BY[lidC]
u0 = [(int(u['unit_index']), sC + int(u['position_in_reading_bp']), sC + int(u['position_in_reading_bp']) + int(u['unit_bp']), u['unit_type']) for u in unitsC]
def unit_at(x):
    for i, a, b, t in u0:
        if a <= x < b: return i
    return None
acC = [r for r in ACSEQ if r['locus_id'] == lidC and r['chrom'] == chC and ov(int(r['start0']), int(r['end']), sC, eC)]
s03runs = [r for r in runsC if r['family'] == 'MacSat03']; acruns = [r for r in runsC if r['family'] != 'MacSat03']
def where(a, b):
    rr = [r for r in runsC if ov(a, b, int(r['start0']), int(r['end']))]
    if rr: return 'in ' + ('MacSat03 run' if rr[0]['family'] == 'MacSat03' else 'Micro_AC run')
    kk = sorted(set(p['kind'] for p in partsC if ov(a, b, int(p['start0']), int(p['end']))))
    return 'in part ' + '+'.join(kk) if kk else 'between runs, no L2 part'
acwhere = collections.Counter(where(int(r['start0']), int(r['end'])) for r in acC)
acunit = collections.Counter(unit_at(int(r['start0'])) for r in acC)
ctlC = {r['motif']: r for r in CTL if r['locus'] == lidC}
seedless = {(r['locus'], r['motif']): r for r in ESC if r['control'] == 'seedless whole-span scan'}
seedq = {(r['locus'], r['motif']): r for r in ESC if r['control'] == 'ACSEQ seed quality'}
posA = [r for r in ESC if r['control'].startswith('POS-planted')][0]
eleC = [r for r in ELE if r['locus'] == lidC]; copC = [r for r in ECOP if r['locus'] == lidC]
blkC = [r for r in BLK if r['locus'] == lidC]; modC = [r for r in MOD if r['locus'] == lidC]
s3C = S03.get(lidC, {})

cell('C', 'S1', 'OBS', f"Two periods: MacSat03 monomer {mC['unit_bp_mode']} bp in 24 MacSat03.V1 runs; dinucleotide (AC)n in 6 MacSatMicro_AC runs (subfamilies MacSat6205.V1 x4, MacSat10332.V1, MacSatMicro_AC.V1) and as short AC-rich stretches inside MacSat03 runs",
     dict(monomer_period_bp=int(mC['unit_bp_mode']), ac_run_subfamilies=dict(collections.Counter(r['subfamily'] for r in acruns))),
     f"{SRC['loci']} [unit_bp_mode]; {SRC['l1']} [locus_id={lidC}: family, subfamily]", 'Internal sub-periodicity of the MacSat03.V1 monomer not measured', 'Minimal-primitive-period scan on confident MacSat03.V1 copies', 'motif')
sl = seedless[(lidC, 'AC')]; sq = seedq[(lidC, '(AC)n')]
cell('C', 'S2', 'OBS', f"{len(acC)} ACSEQ seeds in the span ({dict(collections.Counter(r['label'] for r in acC))}), ~14-16 in every composite unit; of the {sq['seeds']} (AC)n seeds in the +-20 kb window only {sq['seeds_with_perfect_alternating_ge12bp']} have a perfect alternating stretch >= 12 bp (median longest {sq['longest_alternating_median']} bp); v4 tract rule on the whole span: {sl['tracts_ge12']} (AC)n tracts >= 12 bp ({sl['tract_bp']} bp) in {sl['blocks']} blocks; seed placement {dict(acwhere)}",
     dict(acseq_seeds=len(acC), seed_quality=sq, seedless_AC=sl, seed_placement=dict(acwhere), seeds_in_units_with_AC_runs=sum(v for u, v in acunit.items() if u in (19, 21, 22, 23)),
          seeds_per_unit_median=med([v for u, v in acunit.items() if u is not None])),
     f"{SRC['ms']} [layer=ACSEQ, locus_id={lidC}]; {SRC['esctl_tsv']} [seedless whole-span scan, ACSEQ seed quality]; placement vs {SRC['l1']} + {SRC['l2']}",
     'Most seeds sit in the TE_00003409 (LTR/unknown) spacer parts of every unit (AC-rich stretches recurring once per composite unit = spacer sequence), fewer inside MacSat03 runs; whether they are TE-internal microsatellites is not tested',
     'Map the seeds onto the TE_00003409 consensus (position in the TE) and onto the MacSat03.V1 representative', 'tract')
e1 = [r for r in eleC if r['element'] == 'C_AC_E1']; e2 = [r for r in eleC if r['element'] == 'C_AC_E2']
c557 = [r for r in C4CM if r['element'] == 'Mac_AC_E557']
cell('C', 'S3', 'OBS', f"escan_v2 (v4 rules, ACSEQ seeds): {ctlC['AC']['interruptions']} short interruptions; C_AC_E1 TCACACTCACTCACATACACG x{e1[0]['copies']} (local 'element' at the local floor threshold; nested in v4 Mac_AC_E189 {e1[0]['v4_match_identity']} %, genome-wide status '{e1[0]['v4_match_status']}'), all copies inside MacSat03 runs; C_AC_E2 (37 bp) x2 = v4 Mac_AC_E557 (2 copies genome-wide, both here, in the Micro_AC runs of units 19 and 21); v4 genome run: {len([r for r in C4REG if r['chrom'] == chC and sC <= int(r['start0']) < eC])} regions, 0 elements >= 3 copies",
     dict(interruptions=int(ctlC['AC']['interruptions']), elements=[dict(element=r['element'], copies=int(r['copies']), ref=r['reference_sequence'], status=r['status'], v4_match=r['v4_match'],
          v4_match_identity=r['v4_match_identity'], v4_status=r['v4_match_status'], where=r['part_kinds']) for r in eleC],
          v4_E557_copies=[(r['start0'], r['end']) for r in c557], NEG_shuffled_catalogue_match=[(r['matched'], r['n']) for r in CATM if r['locus'] == lidC and r['set'].startswith('NEG- same')][0],
          NEG_unit_offset_above_chance=f"{ctlC['AC']['NEG_unit_offset_above_chance']}/{ctlC['AC']['NEG_unit_offset_clusters_3plus']} clusters"),
     f"{OUT}/ESCAN_v2_elements_2026-11-23.tsv, ESCAN_v2_copies_2026-11-23.tsv, ESCAN_v2_controls_2026-11-23.tsv [locus={lidC}]; {SRC['c4cm']} [element=Mac_AC_E557]; {SRC['c4reg']}",
     'Local chance threshold is at its floor (2 copies) with 8 interruptions; NEG-unit-offset pieces (same offset in every composite unit) pass it 10/10, so recurrence inside a tandem unit array is not evidence of an E family',
     'Genome-wide test: count C_AC_E1 / E557 copies in all MacSat03 loci (are they MacSat03 monomer sequence?) and rerun with v4.9b E HMMs', 'E')
cell('C', 'S4', 'OBS', f"{sum(r['block_class'] == 'compound' for r in blkC)} compound blocks of {len(blkC)} (C_AC_E1 x2 each, in the tail MacSat03 run 15,406-15,407 kb), class {sorted(set(r.get('catalogue_class') for r in blkC if r['block_class'] == 'compound'))}; locus-level module test C_AC_E1 (5 copies, M {modC[0]['module_length_start_to_start_median'] if modC else ''} bp): S {modC[0]['S_obs'] if modC else ''} vs NEG-uniform {modC[0]['S_NEG_uniform_mean'] if modC else ''}, P {modC[0]['P_module'] if modC else ''} -> {modC[0]['module_call'] if modC else ''}",
     dict(blocks=len(blkC), compound_blocks=sum(r['block_class'] == 'compound' for r in blkC), module_tests=[{k_: r[k_] for k_ in ('element', 'scope', 'copies', 'S_obs', 'P_module', 'module_call')} for r in modC]),
     f"{OUT}/ESCAN_v2_blocks_2026-11-23.tsv, ESCAN_v2_modules_2026-11-23.tsv [locus={lidC}]", 'Power: 5 copies; POS- planted power at 3-6 copies is 0.15-0.5 (epm controls)', '', 'module')
cell('C', 'S4b', 'NA', 'No E71 calls in C', {}, f"{OUT}/ESCAN_v2_elements_2026-11-23.tsv", '', '', 'module')
cell('C', 'S5', 'OBS', f"MacSat03 monomer {mC['unit_bp_mode']} bp; step-03 copies {s3C.get('all')} (confident >= 80 % {s3C.get('conf')}, >= 100 bp {s3C.get('ge100')}); mean identity {mC['mean_identity']}; MacSat03 runs all + (strand_major {mC['strand_major']}); AC runs strand '*' (mixed)",
     dict(unit_bp=int(mC['unit_bp_mode']), step03_all=s3C.get('all'), confident=s3C.get('conf'), confident_ge100=s3C.get('ge100'), mean_identity=fnum(mC['mean_identity']),
          confident_by_family_top=dict(collections.Counter(s3C.get('fams', {})).most_common(6))),
     f"{SRC['step03'].format(G='Mac')} [array_id={lidC}, best_alignment_identity >= 80] (streamed); {SRC['loci']}", '', '', 'monomer')
letC = collections.Counter(r['letter'] for r in runsC)
cell('C', 'S6', 'OBS', f"Run letters: {dict(letC)}; {len(s3C.get('letters', {}))} letters among confident step-03 copies (top {collections.Counter(s3C.get('letters', {})).most_common(3)})",
     dict(run_letters=dict(letC), copy_letters_top=dict(collections.Counter(s3C.get('letters', {})).most_common(8)), MacSat03_V1_letters_genome=fnum(SUB['MacSat03.V1']['n_letters'])),
     f"{SRC['l1']} [letter]; {SRC['cf'].format(G='Mac')} (array_id, monomer_class) -> letter on streamed step-03 copies", 'Copy-level letter order along the array not tested', 'Same-as-next vs shuffled test of letters along the MacSat03 runs', 'monomer variant')
cell('C', 'H1', 'UNR', f"MacSat03.V1 ({mC['variant1_share']}) + MacSatMicro_AC.V1 ({mC['variant2_share']}) and minor V1 subfamilies ({mC['subfamilies']}); MacSat03 split weak (silhouette {FAM['MacSat03']['silhouette']}, flat over k)",
     dict(variant1=mC['variant1'], variant1_share=fnum(mC['variant1_share']), variant2=mC['variant2'], variant2_share=fnum(mC['variant2_share'])),
     f"{SRC['loci']} [subfamilies, variant1/2]; {SRC['fam']} [MacSat03 silhouette]", 'MacSat03 V1/V2/V3 boundary not stable over k (same as A)', 'Bootstrap of the V1-V2-V3 split', 'subfamily')
cell('C', 'H2', 'OBS', f"MacSat03 {mC['dominant_family_share']} of run bp + MacSatMicro_AC ({mC['families']}); v4.6 family {mC['v46_family']}; the only locus of 425 with a Sat03 family and a Micro/LowC AC family in level1_runs",
     dict(families=mC['families'], dominant_share=fnum(mC['dominant_family_share']), v46_family=mC['v46_family']), f"{SRC['loci']} [families]; {SRC['l1']} [family per run, all loci]", '', '', 'family')
cell('C', 'H3', 'TODO', 'No superfamily tier exists in the v4.9 de novo output', {}, f"missing file: superfamily table in {V}denovo_final_v49/Mac/ (not produced)", 'Superfamily membership not computed', 'Superfamily step (v4.9b)', 'superfamily')
rC = collections.Counter(r['family'] for r in runsC); bpC = collections.Counter()
for r in runsC: bpC[r['family']] += int(r['bp'])
cell('C', 'L1', 'OBS', f"{len(runsC)} runs: MacSat03 {rC['MacSat03']} ({bpC['MacSat03']} bp, median {med([int(r['bp']) for r in s03runs])} bp, all +), MacSatMicro_AC {rC['MacSatMicro_AC']} ({bpC['MacSatMicro_AC']} bp, 109-448 bp, strand *); strand switches {mC['n_strand_switches']}",
     dict(n_runs=len(runsC), by_family=dict(rC), bp_by_family=dict(bpC), strand=dict(collections.Counter(r['strand_on_chromosome'] for r in runsC))), f"{SRC['l1']} [locus_id={lidC}]", '', '', 'runs')
kC = collections.Counter(p['kind'] for p in partsC); kbC = collections.Counter()
for p in partsC: kbC[p['kind']] += int(p['bp'])
cell('C', 'L2', 'OBS', f"{len(partsC)} parts: {dict(kC)}; bp {dict(kbC)}; no ~6-kb insert (INS) parts; RTE hits short (~349 bp) inside TE_00003409",
     dict(n_parts=len(partsC), by_kind=dict(kC), bp_by_kind=dict(kbC)), f"{SRC['l2']} [locus_id={lidC}]", 'TE ids EDTA provisional', '', 'parts')
intsC = [r for r in feat if r['locus_id'] == lidC and r['kind'] == 'INT']
cell('C', 'M1', 'OBS', f"{len(intsC)} interruptions ({mC['int_classes']}), median {med([int(r['bp']) for r in intsC])} bp; same-sequence share {mC['same_sequence_share']}; assembly gaps {mC['n_assembly_gaps']}",
     dict(interruptions=len(intsC), int_classes=mC['int_classes'], same_sequence_share=fnum(mC['same_sequence_share'])), f"{SRC['feat']} [locus_id={lidC}, kind=INT]; {SRC['loci']}", '', '', 'parts')
upC = UP[lidC]
cell('C', 'L3', 'OBS', f"{len(unitsC)} units, median {mC['unit_bp_median']} bp, regularity {mC['unit_regularity']}; unit period {upC['unit_period_bp']} bp (R {upC['unit_period_strength_R']} vs null {upC['null_R']}, z {upC['z']}); Micro_AC runs only in units 19, 21, 22, 23",
     dict(units=len(unitsC), unit_bp_median=fnum(mC['unit_bp_median']), regularity=fnum(mC['unit_regularity']), unit_period_bp=int(upC['unit_period_bp']), period_z=fnum(upC['z']),
          unit_types=dict(collections.Counter(u['unit_type'] for u in unitsC))), f"{SRC['l3']} [locus_id={lidC}]; {SRC['uperiod']}", '', '', 'composite unit')
t4C = [r for r in l4 if r['locus_id'] == lidC]; gC = [r for r in geom if r['locus_id'] == lidC]
cell('C', 'L4', 'OBS', f"{len(t4C)} unit types ({', '.join(r['unit_type'] + ' ' + r['n_units'] for r in t4C)}); {len(gC)} geometry groups ({', '.join(r['geometry'] + ' ' + r['n_units'] for r in gC[:6])}); T2/T3 = the units carrying Micro_AC runs",
     dict(unit_types={r['unit_type']: int(r['n_units']) for r in t4C}, geometry={r['geometry']: int(r['n_units']) for r in gC}), f"{SRC['l4']}; {SRC['geom']} [locus_id={lidC}]", '', '', 'unit type')
axC = AX[lidC]
cell('C', 'L5', 'OBS', f"P ({mC['class_name']}); margin {mC['margin']} (nearest {mC['nearest_boundary']}); axes A {axC['axis_A_organisation']}, B {axC['axis_B_interruptions']}, C {axC['axis_C_content']}, D {axC['axis_D_orientation']}",
     dict(arch_class=mC['arch_class'], margin=fnum(mC['margin']), axis_A=axC['axis_A_organisation'], axis_B=axC['axis_B_interruptions'], axis_C=axC['axis_C_content'], axis_D=axC['axis_D_orientation'],
          sweep=mC['sweep_classes']), f"{SRC['l5']}; {SRC['axes']}; {SRC['loci']}", '', '', 'class')
aeC = sorted([r for r in aloc if r['locus_id'] == lidC], key=lambda r: -int(r['observed']))
cell('C', 'X1', 'OBS', '; '.join(f"{r['edge']} x{r['observed']}" for r in aeC[:8]) + f"; {len(aeC)} edges",
     dict(edges=len(aeC), top={r['edge']: int(r['observed']) for r in aeC[:10]}, ac_edges={r['edge']: int(r['observed']) for r in aeC if 'MacSat6205' in r['edge'] or 'Micro' in r['edge'] or 'MacSat10332' in r['edge']}),
     f"{SRC['aloc']} [locus_id={lidC}]", '', '', 'class')
clC = sorted([x for x in loci if x['chrom'] == chC], key=lambda x: int(x['start0'])); cenC = [c for c in CEN if c['chrom'] == chC]
cell('C', 'X2', 'OBS', f"{chC}: locus {[x['locus_id'] for x in clC].index(lidC) + 1} of {len(clC)}; candidate centromere array = {mC['candidate_centromere_array']}; interval {[c['candidate_centromere_interval'] for c in cenC]}; {axC['distance_to_chromosome_end_bp']} bp to the nearer end",
     dict(loci_on_chrom=len(clC), classes_on_chrom=dict(collections.Counter(x['arch_class'] for x in clC)), candidate_centromere_interval=[c['candidate_centromere_interval'] for c in cenC],
          distance_to_chromosome_end_bp=fnum(axC['distance_to_chromosome_end_bp'])), f"{SRC['loci']}; {SRC['cen']}; {SRC['axes']}", 'Candidate centromere = sequence/position candidate only', 'CENP-A / synteny check', 'chromosome')
cell('C', 'X3', 'OBS', f"Bridge: only locus with both families among {len(loci)} classified loci (Mac {sum(m['genome'] == 'Mac' for m in loci)}, Gar {sum(m['genome'] == 'Gar' for m in loci)}; no Gar locus with GarSat03 + a Micro/LowC family); MacSat03 dominates {DOMCNT[('Mac', 'MacSat03')]} Mac loci",
     dict(MacSat03_dominant_loci=DOMCNT[('Mac', 'MacSat03')]), f"{SRC['l1']} [family per run, both genomes]", 'Gar counterpart of the bridge not searched beyond family labels', 'Search Gar GarSat03 loci for short AC runs below the run-of-record threshold', 'genome')
gapsC = [g for g in GAPS['Mac'] if g[0] == chC and ov(int(g[1]), int(g[2]), sC, eC)]
cell('C', 'Q1', 'OBS', f"{len(gapsC)} FASTA N-gaps in the locus; loci.tsv n_assembly_gaps {mC['n_assembly_gaps']}", dict(gaps_in_locus=len(gapsC)), f"{SRC['gaps'].format(G='Mac')} [chrom={chC}]", 'Read-level support of the 23 units not tested', 'Spanning-read check', 'genome')
cell('C', 'Q2', 'OBS', f"architecture_v49 run of record; sweep {mC['sweep_classes']} (stability {mC['sweep_stability']}); margin {mC['margin']}; E scan = this lane (escan_v2, local statistics)",
     dict(sweep=mC['sweep_classes'], sweep_stability=fnum(mC['sweep_stability'])), f"{SRC['loci']}; {SRC['mism']}", 'Not reproduced on v4.9b', 'Rerun on v4.9b', 'class')

# ---------------------------------------------------------------- A updates (E scan)
lidA = LOCI['A']; ctlA = [r for r in CTL if r['locus'] == lidA]; mA = LOC[lidA]
slA = seedless[(lidA, 'AC')]; sqA = seedq[(lidA, '(AC)n')]; sqAG = seedq[(lidA, '(AG)n')]
blkA = [r for r in BLK if r['locus'] == lidA]
# AC blocks vs insert position
partsA = L2BY[lidA]; insA = [p for p in partsA if p['kind'] == 'INS']
offs = []
for b in blkA:
    if b['motif'] != 'AC': continue
    a_, e_ = int(b['start0']), int(b['end']); p = next((p for p in insA if ov(a_, e_, int(p['start0']), int(p['end']))), None)
    if p: offs.append((int(p['end']) - e_) if p['strand_on_chromosome'] == '-' else (a_ - int(p['start0'])))
offs.sort(); grp = []
for o in offs:
    if grp and o - grp[-1][-1] <= 100: grp[-1].append(o)
    else: grp.append([o])
grpA = [dict(offset_median=int(st.median(g)), copies=len(g), offset_range=[g[0], g[-1]]) for g in grp]
GRPTXT = '; '.join(str(g['offset_median']) + ' bp x' + str(g['copies']) for g in grpA[:6])
cell('A', 'S3', 'ABS', f"Tested, none: escan_v2 (compound_scan_v4 rules) on the {sum(v for v in ES['summary']['A']['seed_by_motif'].values())} ACSEQ seeds: {sum(int(r['blocks']) for r in [ES['summary']['A']['motifs'][m] for m in ES['summary']['A']['motifs']])} blocks, 0 short interruptions (AC {ES['summary']['A']['motifs']['AC']['blocks']} blocks, AT {ES['summary']['A']['motifs'].get('AT', {}).get('blocks')}, AG 0 - the 52 (AG)n seeds are not (AG)n: {sqAG['seeds_with_perfect_alternating_ge12bp']} with a perfect stretch >= 12 bp); seedless whole-span scan: {slA['tracts_ge12']} (AC)n tracts, {slA['short_interruptions']} short interruption, 0 clusters >= 3; POS-planted E90 in the same tracts: {posA['top_cluster_copies']}/{posA['planted']} recovered as one element matched to {posA['top_cluster_v4_match']}",
     dict(acseq_seeds=ES['summary']['A']['seed_by_motif'], per_motif=ES['summary']['A']['motifs'], short_interruptions=0, seedless_AC=slA, seed_quality_AC=sqA, seed_quality_AG=sqAG,
          POS_planted_E90=dict(planted=posA['planted'], recovered=posA['top_cluster_copies'], v4_match=posA['top_cluster_v4_match']),
          v4_catalogue_E90_E71_E3_E9_E31='no A sequence to compare (0 interruptions)'),
     f"{OUT}/ESCAN_v2_blocks_2026-11-23.tsv [locus={lidA}]; {SRC['esctl_tsv']}; {OUT}/escan_v2_stdout.txt; seeds {SRC['ms']} [layer=ACSEQ]",
     'Interruptions > 40 bp (block ends) and tracts < 12 bp are outside the v4 E definition; imperfect tracts with point changes <= 4 bp are joined, not scanned as E',
     '', 'E')
cell('A', 'S4', 'ABS', f"No (motif)n-E module possible: 0 E copies (S3 ABS). The (AC)n tracts themselves recur once per ~6-kb insert copy at fixed insert offsets: {len(offs)} AC blocks in inserts form {len(grpA)} offset groups ({GRPTXT}) = duplicated insert sequence, not (AC)n-E modules",
     dict(module_tests=0, AC_blocks_in_insert=len(offs), insert_offset_groups=grpA[:8]),
     f"{OUT}/ESCAN_v2_blocks_2026-11-23.tsv; {SRC['l2']} [kind=INS, strand_on_chromosome]", 'Unit-level order of the insert-embedded AC tracts vs B-type modules is a different scale (insert period ~13 kb)', '', 'module')

# ---------------------------------------------------------------- H4 cells
def h4(k):
    lid = LOCI[k]; G = LOC[lid]['genome']; c = communities(lid)
    det = []
    for cid, n in c['top']:
        cm = MGC[G][cid]; det.append(dict(community=int(cid), copies=n, n_nodes=int(cm['n_nodes']), stability=fnum(cm['mean_stability_jaccard']), families=cm['families'].split(';')[:6],
                                          internal_weight=int(cm['internal_weight']), external_weight=int(cm['external_weight'])))
    return c, det
H4 = {}
for k in LOCI:
    c, det = h4(k); H4[k] = (c, det); lid = LOCI[k]
    top = det[0] if det else None
    val = (f"{c['communities']} communities among {c['copies_in_graph']} confident copies in the letter graph; largest: community {top['community']} ({top['n_nodes']} letter nodes, stability {top['stability']}, families {', '.join(top['families'][:4])}) holds {top['copies']} copies"
           if top else 'no confident copy has a letter in the graph') + f"; {c['copies_letter_not_in_graph']} copies have letters outside the graph (< 5 transitions), {c['copies_unlabelled']} unlabelled"
    cells[lid]['H4'] = dict(state='OBS', value=val, measures=dict(c, top=det), source=f"{SRC['mg_nodes'].format(G='Mac')} [node, in_graph, community]; {SRC['mg_comm'].format(G='Mac')}; letters per copy: {SRC['cf'].format(G='Mac')} on {SRC['step03'].format(G='Mac')} (identity >= 80, streamed, cache {CACHE})",
                            unknown='Graph built from consecutive-copy transitions (min count 5); letters with < 5 transitions are not in any community', next_test='Rebuild the graph with min count 2 to place the out-of-graph letters', branch_node='monomer community')

# ---------------------------------------------------------------- communities block
def comm_of(G, node): n = MGN[G].get(node); return n['community'] if n and n['in_graph'] == '1' else None
touch = {cid for k in LOCI for cid, _ in H4[k][0]['top']}
allc = set(touch) | set(sorted(MGC['Mac'], key=lambda c: -int(MGC['Mac'][c]['n_nodes']))[:20])
def famlab(cm):
    fs = sorted({x.split('.V')[0] for x in cm['members'].split(';') if x}); ac = [f for f in fs if 'Micro' in f or 'LowC' in f]; s3 = [f for f in fs if f.endswith('Sat03')]
    return dict(families_top=fs[:5], n_families=len(fs), micro_lowc_families=ac[:6], sat03=bool(s3))
cnodes = [dict(id=int(c), n_nodes=int(MGC['Mac'][c]['n_nodes']), bp=int(MGC['Mac'][c]['bp']), stability=fnum(MGC['Mac'][c]['mean_stability_jaccard']),
               internal_weight=int(MGC['Mac'][c]['internal_weight']), external_weight=int(MGC['Mac'][c]['external_weight']),
               loci=[INV[l] for l in LOCI.values() if c in [x for x, _ in H4[INV[l]][0]['top']]], **famlab(MGC['Mac'][c])) for c in sorted(allc, key=int)]
cedges = collections.Counter()
for e in MGE['Mac']:
    if e['kept_in_graph'] != '1': continue
    a, b = comm_of('Mac', e['from']), comm_of('Mac', e['to'])
    if a and b and a != b and (a in allc or b in allc): cedges[tuple(sorted((a, b), key=int))] += int(e['count'])
cedge_list = [dict(source=int(a), target=int(b), weight=w) for (a, b), w in cedges.most_common(60)]
# genome-wide: communities holding Micro/LowC AC families vs Sat03 families, edges between them
gw = {}
for G in ('Gar', 'Mac'):
    acC_, s3C_ = set(), set()
    for cid, cm in MGC[G].items():
        fs = sorted({x.split('.V')[0] for x in cm['members'].split(';') if x})   # families from the full member list (the families column is truncated)
        if any(('Micro' in f or 'LowC' in f) and ('AC' in f or 'ACAC' in f) for f in fs): acC_.add(cid)
        if any(f.endswith('Sat03') for f in fs): s3C_.add(cid)
    ce = collections.Counter()
    for e in MGE[G]:
        if e['kept_in_graph'] != '1': continue
        a, b = comm_of(G, e['from']), comm_of(G, e['to'])
        if a and b and a != b: ce[tuple(sorted((a, b)))] += int(e['count'])
    between = {k_: v for k_, v in ce.items() if (k_[0] in acC_ and k_[1] in s3C_) or (k_[1] in acC_ and k_[0] in s3C_)}
    gw[G] = dict(communities=len(MGC[G]), modularity=fnum(MGS[G]['modularity_reference']), ARI_min=fnum(MGS[G]['min_pairwise_ARI']), graph_nodes=int(MGS[G]['graph_nodes']),
                 graph_edges=int(MGS[G]['graph_edges']), connected_components=int(MGS[G]['connected_components']), multi_family_communities=int(MGS[G]['multi_family_communities']),
                 communities_with_micro_lowc_AC=sorted(acC_, key=int)[:20], n_communities_with_micro_lowc_AC=len(acC_),
                 communities_with_Sat03=sorted(s3C_, key=int)[:40], n_communities_with_Sat03=len(s3C_), shared_AC_and_Sat03=sorted(acC_ & s3C_, key=int),
                 inter_community_edges=len(ce), edges_between_AC_and_Sat03_communities={f'{a}-{b}': v for (a, b), v in between.items()})
# path A <-> B in the letter graph
import networkx as nx
g = nx.Graph()
for e in MGE['Mac']:
    if e['kept_in_graph'] == '1':
        a, b = e['from'], e['to']
        if a != b: g.add_edge(a, b, weight=g.get_edge_data(a, b, {}).get('weight', 0) + int(e['count']))
def loc_nodes(k): return [lt for lt, n in sorted(S03.get(LOCI[k], {}).get('letters', {}).items(), key=lambda kv: -kv[1]) if lt in g]
paths = {}
for x, y in (('A', 'B'), ('A', 'C'), ('B', 'C')):
    na, nb = loc_nodes(x), loc_nodes(y); best = None
    for a in na[:10]:
        for b in nb[:10]:
            if nx.has_path(g, a, b):
                p = nx.shortest_path(g, a, b)
                if not best or len(p) < len(best): best = p
    shared = sorted(set(na) & set(nb))
    paths[f'{x}-{y}'] = dict(nodes_A=na[:5], nodes_B=nb[:5], shared_nodes=shared[:10], path=best,
                             path_length=(len(best) - 1) if best else None, path_edge_weights=[g[best[i]][best[i + 1]]['weight'] for i in range(len(best) - 1)] if best else None,
                             same_component=any(nx.has_path(g, a, b) for a in na[:5] for b in nb[:5]) if na and nb else False)

# ---------------------------------------------------------------- bridge locus picture (task 2)
acdet = []
for r in acruns:
    a, b = int(r['start0']), int(r['end']); u = r['unit_index']
    ui = next((x for x in u0 if str(x[0]) == u), None)
    prev3 = max((s for s in s03runs if int(s['end']) <= a), key=lambda s: int(s['end']), default=None)
    next3 = min((s for s in s03runs if int(s['start0']) >= b), key=lambda s: int(s['start0']), default=None)
    near3 = min([s for s in (prev3, next3) if s], key=lambda s: min(abs(a - int(s['end'])), abs(int(s['start0']) - b)))
    seeds = [x for x in acC if ov(int(x['start0']), int(x['end']), a, b)]
    ordr = sorted(L2BY[lidC] + runsC, key=lambda z: int(z['order_in_reading']))
    idx = [i for i, z in enumerate(ordr) if z['start0'] == r['start0'] and z.get('family') == r['family']]
    nb_ = (ordr[idx[0] - 1]['token'] if idx and idx[0] > 0 else '', ordr[idx[0] + 1]['token'] if idx and idx[0] + 1 < len(ordr) else '')
    pos = 'locus edge (last unit / tail)' if (ui is None or ui[0] == max(x[0] for x in u0)) else 'inside unit'
    if ui and (a - ui[1] < 500 or ui[2] - b < 500): pos = 'unit boundary (< 500 bp from unit edge)'
    acdet.append(dict(run=f"{a}-{b}", bp=int(r['bp']), subfamily=r['subfamily'], unit=int(u) if u else None, unit_type=r['unit_type'], position=pos,
                      offset_in_unit=(a - ui[1]) if ui else None, unit_bp=(ui[2] - ui[1]) if ui else None, neighbours_in_reading=nb_,
                      nearest_MacSat03_run=f"{near3['start0']}-{near3['end']} ({near3['strand_on_chromosome']})", distance_to_it=min(abs(a - int(near3['end'])), abs(int(near3['start0']) - b)),
                      ac_seed_strands=dict(collections.Counter(x['strand'] for x in seeds)), orientation_vs_MacSat03=('(GT)n on + = opposite reading to the + MacSat03 runs if read as (AC)n' if collections.Counter(x['strand'] for x in seeds).most_common(1)[0][0] == '-' else '(AC)n on + = same strand as the + MacSat03 runs') if seeds else 'no seed',
                      E_calls=[c['element'] for c in copC if ov(int(c['start0']), int(c['end']), a, b)]))
# other loci with a Sat03 + Micro/LowC AC family (both genomes), plus Sat03 loci with an AC-family locus within 100 kb
both = []
for lid, v in L1BY.items():
    fb = collections.Counter()
    for r in v: fb[r['family']] += int(r['bp'])
    s3 = [f for f in fb if f.endswith('Sat03')]; ac = [f for f in fb if ('Micro' in f or 'LowC' in f)]
    if s3 and ac:
        adj = sum(1 for x, y in zip(sorted(v, key=lambda z: int(z['start0'])), sorted(v, key=lambda z: int(z['start0']))[1:]) if {x['family'] in s3, y['family'] in s3} == {True, False})
        both.append(dict(locus=lid, genome=LOC[lid]['genome'], chrom=LOC[lid]['chrom'], bp={f: fb[f] for f in s3 + ac}, consecutive_run_pairs_Sat03_AC=adj,
                         assoc_edges=[f"{r['edge']} x{r['observed']}" for r in aloc if r['locus_id'] == lid and any(t in r['edge'] for t in ('6205', '10332', 'Micro', 'LowC'))]))
near = []
for m in loci:
    if not m['dominant_family'].endswith('Sat03'): continue
    for o in loci:
        if o['chrom'] != m['chrom'] or o['locus_id'] == m['locus_id']: continue
        if not ('Micro' in o['dominant_family'] or 'LowC' in o['dominant_family']): continue
        d = max(0, max(int(o['start0']), int(m['start0'])) - min(int(o['end']), int(m['end'])))
        if d <= 100000: near.append(dict(sat03_locus=m['locus_id'], ac_locus=o['locus_id'], ac_family=o['dominant_family'], distance_bp=d, chrom=m['chrom']))
BRIDGE = dict(ac_runs=acdet, ac_runs_per_unit=dict(collections.Counter(d['unit'] for d in acdet)), units_with_ac_run=len({d['unit'] for d in acdet if d['unit']}), units_total=len(u0),
              acseq_seeds_per_unit=dict(sorted(((str(k_), v) for k_, v in acunit.items()), key=lambda kv: kv[0])), loci_with_Sat03_and_AC_family=both, sat03_loci_with_AC_locus_within_100kb=near)

# ---------------------------------------------------------------- links (pairwise)
famsets = {k: set(S03.get(LOCI[k], {}).get('fams', {})) for k in LOCI}
lets = {k: set(S03.get(LOCI[k], {}).get('letters', {})) - {'unlabelled'} for k in LOCI}
partn = {k: set(p['name'] for p in L2BY[LOCI[k]]) for k in LOCI}
edg = {k: set(r['edge'] for r in aloc if r['locus_id'] == LOCI[k]) for k in LOCI}
v4m = {k: set(r['v4_match'] for r in ECOP if r['locus'] == LOCI[k] and r['v4_match']) for k in LOCI}
comms = {k: set(c for c, _ in H4[k][0]['top']) for k in LOCI}
links = []
for x, y in (('A', 'B'), ('A', 'C'), ('B', 'C')):
    P = f'{x}-{y}'
    links += [
        dict(pair=P, scale='H2 family', what='shared satellite family (confident step-03 copies)', **{x: len(famsets[x]), y: len(famsets[y])},
             evidence=f"shared: {sorted(famsets[x] & famsets[y])[:8] or 'none'}", state='OBS' if famsets[x] & famsets[y] else 'ABS (75 % family clustering)'),
        dict(pair=P, scale='S6 letter', what='shared letters', **{x: len(lets[x]), y: len(lets[y])}, evidence=f"shared: {sorted(lets[x] & lets[y])[:8] or 'none'}",
             state='OBS' if lets[x] & lets[y] else 'ABS'),
        dict(pair=P, scale='H4 community', what='shared monomer community / graph path', **{x: sorted(comms[x], key=int), y: sorted(comms[y], key=int)},
             evidence=f"shared communities {sorted(comms[x] & comms[y], key=int) or 'none'}; letter-graph path {paths[P]['path']} (length {paths[P]['path_length']}, weights {paths[P]['path_edge_weights']})",
             state='OBS' if comms[x] & comms[y] else ('OBS path' if paths[P]['path'] else 'ABS (no path in the letter graph)')),
        dict(pair=P, scale='S3 E', what='shared E families (v4 catalogue match)', **{x: sorted(v4m[x])[:6], y: sorted(v4m[y])[:6]},
             evidence=f"shared v4 elements: {sorted(v4m[x] & v4m[y]) or 'none'} (escan_v2 copies matched with the v4 same-family rules)",
             state='OBS' if v4m[x] & v4m[y] else ('ABS (A has 0 interruptions)' if 'A' in (x, y) else 'ABS')),
        dict(pair=P, scale='L2 parts', what='shared TE / RTE / insert part names', **{x: len(partn[x]), y: len(partn[y])}, evidence=f"shared: {sorted(partn[x] & partn[y])[:10] or 'none'}",
             state='OBS' if partn[x] & partn[y] else 'OBS none shared'),
        dict(pair=P, scale='X1 adjacency', what='shared per-locus edges', **{x: len(edg[x]), y: len(edg[y])}, evidence=f"shared: {sorted(edg[x] & edg[y])[:6] or 'none'}",
             state='OBS' if edg[x] & edg[y] else 'OBS none shared'),
    ]
links.append(dict(pair='A-B', scale='direction', what='which branch derives from which', A='-', B='-', evidence='no test in any source table; C (bridge) shows co-occurrence in one locus, not order', state='TODO (not testable from architecture)'))

# ---------------------------------------------------------------- rows, tree, paths, output
ROWS = list(v1['rows'])
ROWS.insert([r['id'] for r in ROWS].index('H3') + 1, dict(id='H4', order=0, group='homology', label='H4 monomer community',
            definition='Louvain community of letters in the transition graph of consecutive confident copies (monomer_graph_<G>_letter); copies of the locus per community.'))
for i, r in enumerate(ROWS): r['order'] = i + 1
tree = v1['tree']; tree = dict(nodes=tree['nodes'] + [dict(id='monomer community', label='H4 monomer community', layer='homology')],
                               edges=tree['edges'] + [dict(**{'from': 'monomer variant'}, to='monomer community', relation='member_of'), dict(**{'from': 'monomer community'}, to='family', relation='spans')])
nodeRows = {'motif': ['S1'], 'tract': ['S2'], 'E': ['S3'], 'module': ['S4', 'S4b'], 'monomer': ['S5'], 'monomer variant': ['S6'], 'monomer community': ['H4'], 'subfamily': ['H1'],
            'family': ['H2'], 'superfamily': ['H3'], 'runs': ['L1'], 'parts': ['L2', 'M1'], 'composite unit': ['L3'], 'unit type': ['L4'], 'geometry variant': ['L4'],
            'class': ['L5', 'X1', 'Q2'], 'chromosome': ['X2'], 'genome': ['X3', 'Q1']}
order = ['motif', 'tract', 'E', 'module', 'monomer', 'monomer variant', 'monomer community', 'subfamily', 'family', 'superfamily', 'runs', 'parts', 'composite unit',
         'unit type', 'geometry variant', 'class', 'chromosome', 'genome']
P_ = {lid: [dict(node=n, state='/'.join(dict.fromkeys(cells[lid][r]['state'] for r in nodeRows[n])), rows=nodeRows[n]) for n in order] for lid in LOCI.values()}
for lid in LOCI.values():
    for r in ROWS:
        cells[lid][r['id']]['genome'] = GENOME.get(r['id'], {}).get('placement', {}).get(lid)
locC = dict(id=lidC, label='C: bridge locus (MacSat03 composite units + MacSatMicro_AC runs, candidate centromere)', species='Clarias macrocephalus (Mac)', chrom=chC, start=sC, end=eC,
            span_kb=round((eC - sC) / 1000, 1), **{'class': f"{mC['arch_class']} ({L5[lidC]['class_subtype']})"}, branch='bridge: composite P with short Micro_AC runs', dominant_family=mC['dominant_family'])
out = dict(
    version='locus_ladder v2 (v4.9 coordinates; architecture_v49 2026-11-20; E scan of A and C = escan_v2 with compound_scan_v4 + epm_modules functions, local statistics; exploratory v4 E catalogue)',
    generated=datetime.datetime.now().strftime('%Y-%m-%d %H:%M'), sources=sorted(set(v1['sources']) | {v.format(G='Mac') if '{G}' in v else v for v in SRC.values()}),
    loci=v1['loci'] + [locC], rows=ROWS, cells={lid: {r['id']: cells[lid][r['id']] for r in ROWS} for lid in LOCI.values()},
    links=links, genome={r['id']: {k_: v for k_, v in GENOME.get(r['id'], {}).items()} for r in ROWS if r['id'] in GENOME},
    communities=dict(nodes=cnodes, edges=cedge_list, locus_paths=paths, genome_wide=gw, note='communities touching A/B/C (top 5 per locus by copies) + top 20 by letter nodes; edges = summed kept letter-graph edges between them'),
    bridge=BRIDGE, escan=dict(summary={k: ES['summary'][k] for k in ('A', 'C', 'B_repro')}, controls=CTL, catalogue_match=CATM,
                              controls_A=ESC, elements_C=eleC, modules_B_check=[r for r in MOD if r['locus'] == LOCI['B'] and r['module_call'] != 'no module support']),
    tree=tree, paths=P_)
jp = os.path.join(OUT, 'LOCUS_LADDER_v2_2026-11-23.json')
with open(jp, 'w', encoding='utf-8') as fh: json.dump(out, fh, ensure_ascii=False, separators=(',', ':'), default=str)
tp = os.path.join(OUT, 'LOCUS_LADDER_v2_2026-11-23.tsv')
with open(tp, 'w', encoding='utf-8', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['locus_id', 'row', 'order', 'group', 'label', 'state', 'value', 'measures', 'source', 'unknown', 'next_test', 'branch_node', 'genome_placement'])
    for lid in LOCI.values():
        for r in ROWS:
            c = cells[lid][r['id']]
            w.writerow([lid, r['id'], r['order'], r['group'], r['label'], c['state'], c['value'], json.dumps(c['measures'], ensure_ascii=False, default=str), c['source'], c['unknown'], c['next_test'], c['branch_node'],
                        json.dumps(c.get('genome'), ensure_ascii=False, default=str)])
print('wrote', jp, os.path.getsize(jp), 'bytes;', tp, os.path.getsize(tp), 'bytes')
for lid in LOCI.values(): print(lid, dict(collections.Counter(cells[lid][r['id']]['state'] for r in ROWS)))
