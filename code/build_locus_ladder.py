"""build_locus_ladder.py (2026-11-23): one-locus multiscale ladder (completion matrix) for two Mac loci, v4.9 coordinates.
A = Mac_SAT00626 (C_mac_LG08, MacSat03 + RTE + ~6-kb insert, class P); B = Mac_SAT01513 (C_mac_LG22, MacSatMicro_AC, class S).
DATA ONLY: every number is read from a source table at run time (paths in SRC); cells hold state / value / measures / source /
unknown / next_test / branch_node. States follow SatChain_Multiscale_Supermatrix_SPEC_v1.md (FIG OBS VAL ABS UNR TODO NA).
Read-only on every source; writes only RESULTS/LOCUS_LADDER_2026-11-23.{json,tsv} in this lane.
usage: python -I build_locus_ladder.py   (no arguments)"""
import csv, gzip, json, os, collections, statistics as st, datetime

V = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'
AR = V + 'architecture_v49/'
X = V + 'extras/'
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), 'RESULTS')
SRC = {
    'loci': AR + 'loci.tsv', 'l5': AR + 'level5_loci.tsv', 'axes': AR + 'axes_loci.tsv', 'pid': AR + 'P_I_decision_table.tsv',
    'l1': AR + 'level1_runs.tsv', 'l2': AR + 'level2_parts.tsv', 'l3': AR + 'level3_units.tsv', 'l4': AR + 'level4_unit_types.tsv',
    'geom': AR + 'geometry_types.tsv', 'geomshared': AR + 'geometry_shared_across_loci.tsv', 'core': AR + 'core_units_across_loci.tsv',
    'feat': AR + 'features.tsv', 'aloc': AR + 'assoc_edges_per_locus_fine.tsv', 'agen': AR + 'assoc_edges_fine.tsv',
    'uperiod': AR + 'unit_period.tsv', 'ublocks': AR + 'unit_blocks_summary.tsv', 'mech': AR + 'mechanism_observations.tsv',
    'cen': AR + 'candidate_centromere_arrays.tsv', 'lsweep': AR + 'levels_sweep.tsv', 'mism': AR + 'mismatch_check.tsv',
    'fam': V + 'denovo_final_v49/Mac/families.tsv', 'sub': V + 'denovo_final_v49/Mac/subfamilies.tsv',
    'let': V + 'denovo_final_v49/Mac/letters.tsv', 'xw': V + 'denovo_final_v49/Mac/name_crosswalk.tsv',
    'step03': V + 'out/fClaHyb_Mac_satellites/03_monomer_copies.tsv',
    'ms': X + 'thursday_multiscale_2026-11-23/RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz',
    'dom': X + 'thursday_multiscale_2026-11-23/RESULTS/DOMAINS_Mac_2026-11-23.tsv',
    'scales': X + 'E_period_modules_2026-11-23/RESULTS/SAT_E_SCALES_v2_2026-11-23.tsv',
    'mtr': X + 'E_period_modules_2026-11-23/RESULTS/MODULE_TEST_RUNS_2026-11-23.tsv',
    'eper': X + 'E_period_modules_2026-11-23/RESULTS/E_PERIOD_TABLE_2026-11-23.tsv.gz',
    'e71test': X + 'E_hierarchy_E71_2026-11-23/RESULTS/E71_ARRAY_TEST_2026-11-23.tsv',
    'e71ph3': X + 'E_hierarchy_E71_2026-11-23/RESULTS/E71_ARRAY_POSTHOC3_2026-11-23.tsv',
    'e71ctl': X + 'E_hierarchy_E71_2026-11-23/RESULTS/E71_ARRAY_CONTROLS_SUMMARY_2026-11-23.tsv',
    'puarr': X + 'E_hierarchy_E71_2026-11-23/RESULTS/PERIODIC_UNIT_ARRAYS_2026-11-23.tsv',
    'cscan': V + 'code/compound_scan_v4.py', 'cregions': X + 'compounds_v4/Mac_regions.tsv',
    'gaps': 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_Mac/fClaHyb_Mac_genome/fClaHyb_Mac_LG.gaps.fromFASTA.bed',
    'coordchk': X + 'thursday_multiscale_2026-11-23/RESULTS/COORDINATE_CHECKS_2026-11-23.tsv',
    'libpair': V + 'run/library_pair_check/log.txt',
    'libcat': V + 'run/library_release/SatChain_satellite_library_v1.0.1/SatChain_catalog.tsv',
}


def rows(p):
    op = gzip.open if p.endswith('.gz') else open
    with op(p, 'rt', encoding='utf-8') as fh:
        return list(csv.DictReader([l for l in fh if not l.startswith('#')], delimiter='\t'))


def med(x): return round(st.median(x), 1) if x else None


def ov(a, b, c, d): return max(0, min(b, d) - max(a, c))


LOCI = {'A': 'Mac_SAT00626', 'B': 'Mac_SAT01513'}
T = {k: {} for k in LOCI}            # per-locus extracted data
loci = rows(SRC['loci']); LOC = {m['locus_id']: m for m in loci}
L5 = {m['locus_id']: m for m in rows(SRC['l5'])}
AX = {m['locus_id']: m for m in rows(SRC['axes'])}
l1 = rows(SRC['l1']); l2 = rows(SRC['l2']); l3 = rows(SRC['l3']); l4 = rows(SRC['l4']); geom = rows(SRC['geom'])
feat = rows(SRC['feat']); aloc = rows(SRC['aloc']); agen = rows(SRC['agen'])
UP = {r['locus_id']: r for r in rows(SRC['uperiod'])}; UB = {r['locus_id']: r for r in rows(SRC['ublocks'])}
MECH = {r['locus_id']: r for r in rows(SRC['mech'])}; MISM = {r['locus_id']: r for r in rows(SRC['mism'])}
CEN = rows(SRC['cen'])
FAM = {r['family']: r for r in rows(SRC['fam'])}; SUB = {r['subfamily']: r for r in rows(SRC['sub'])}
XW = {r['name_final']: r for r in rows(SRC['xw']) if r['genome'] == 'Mac'}
MS = [r for r in rows(SRC['ms']) if r['locus_id'] in LOCI.values()]
DOM = {r['locus_id']: r for r in rows(SRC['dom'])}
SCALES = [r for r in rows(SRC['scales']) if r['SAT_array'] == LOCI['B']]
MTR = [r for r in rows(SRC['mtr']) if r['SAT_array'] == LOCI['B']]
EPER = rows(SRC['eper'])
E71T = rows(SRC['e71test']); E71P = rows(SRC['e71ph3'])[0]; E71C = rows(SRC['e71ctl'])
PU = [r for r in rows(SRC['puarr']) if r['SAT_array'] == LOCI['B']]
CREG = rows(SRC['cregions'])
SP = {(r['subfamily_1'], r['subfamily_2']): r['substitution_differences'] for r in rows(V + 'denovo_final_v49/Mac/subfamily_pairs.tsv')}
GAPS = [l.rstrip('\n').split('\t') for l in open(SRC['gaps'], encoding='utf-8') if l.strip()]
GSHARED = rows(SRC['geomshared']); CORE = rows(SRC['core'])

# step-03 monomer copies, streamed (813 MB file; only the two arrays kept as counters)
s03 = {k: collections.Counter() for k in LOCI}; s03len = {k: [] for k in LOCI}; s03fam = {k: collections.Counter() for k in LOCI}
s03cls = {k: set() for k in LOCI}; s03ge100 = {k: 0 for k in LOCI}; s03period = {k: set() for k in LOCI}
inv = {v: k for k, v in LOCI.items()}
with open(SRC['step03'], encoding='utf-8') as fh:
    h = fh.readline().rstrip('\n').split('\t'); ix = {c: i for i, c in enumerate(h)}
    for line in fh:
        f = line.split('\t', 23)
        k = inv.get(f[ix['array_id']])
        if not k: continue
        idn = float(f[ix['best_alignment_identity']]); ln = int(f[ix['observed_length_bp']])
        s03[k]['all'] += 1; s03cls[k].add(f[ix['monomer_class']]); s03period[k].add(f[ix['expected_period_bp']])
        if idn >= 80:
            s03[k]['conf'] += 1; s03len[k].append(ln); s03fam[k][f[ix['family_id']]] += 1
            if ln >= 100: s03ge100[k] += 1

for k, lid in LOCI.items():
    m = LOC[lid]; ch, s, e = m['chrom'], int(m['start0']), int(m['end'])
    t = T[k]; t.update(chrom=ch, s=s, e=e, m=m, l5=L5[lid], ax=AX[lid])
    t['r1'] = [r for r in l1 if r['locus_id'] == lid]; t['r2'] = [r for r in l2 if r['locus_id'] == lid]
    t['r3'] = [r for r in l3 if r['locus_id'] == lid]; t['r4'] = [r for r in l4 if r['locus_id'] == lid]
    t['g'] = [r for r in geom if r['locus_id'] == lid]; t['f'] = [r for r in feat if r['locus_id'] == lid]
    t['ae'] = sorted([r for r in aloc if r['locus_id'] == lid], key=lambda r: -int(r['observed']))
    ms = [r for r in MS if r['locus_id'] == lid and r['chrom'] == ch]
    inside = lambda r: ov(int(r['start0']), int(r['end']), s, e) > 0
    t['ac'] = [r for r in ms if r['layer'] == 'ACSEQ' and inside(r)]
    t['mono'] = [r for r in ms if r['layer'] == 'MONO' and inside(r)]
    t['E_ms'] = [r for r in ms if r['layer'] == 'E' and inside(r)]
    t['eper'] = [r for r in EPER if r['SAT_array'] == lid]
    t['eper_win'] = [r for r in EPER if r['LG'] == ch and ov(int(r['E_start']), int(r['E_end']), s - 20000, e + 20000) > 0]
    t['creg'] = [r for r in CREG if r['chrom'] == ch and ov(int(r['start0']), int(r['end']), s - 20000, e + 20000) > 0]
    gl = [(int(g[1]), int(g[2])) for g in GAPS if g[0] == ch]
    t['gaps_in'] = [g for g in gl if ov(g[0], g[1], s, e) > 0]
    up = [s - b for a, b in gl if b <= s]; dn = [a - e for a, b in gl if a >= e]
    t['gap_up'] = min(up) if up else None; t['gap_dn'] = min(dn) if dn else None
    t['chrom_loci'] = sorted([x for x in loci if x['chrom'] == ch], key=lambda x: int(x['start0']))
    t['cen'] = [c for c in CEN if c['chrom'] == ch]
    # AC tracts: overlap with runs and with L2 part kinds
    runs = [(int(r['start0']), int(r['end'])) for r in t['r1']]
    parts = [(int(r['start0']), int(r['end']), r['kind']) for r in t['r2']]
    loc_ac = collections.Counter()
    for r in t['ac']:
        a, b = int(r['start0']), int(r['end'])
        if any(ov(a, b, x, y) for x, y in runs): loc_ac['overlaps run'] += 1
        else:
            ks = sorted(set(kk for x, y, kk in parts if ov(a, b, x, y)))
            loc_ac['in part ' + '+'.join(ks) if ks else 'between runs, no L2 part'] += 1
    t['ac_where'] = loc_ac

A, B = T['A'], T['B']


def l1sum(t):
    bp = [int(r['bp']) for r in t['r1']]
    return dict(n_runs=len(bp), run_bp=sum(bp), run_bp_median=med(bp), run_bp_min=min(bp), run_bp_max=max(bp),
                copies=sum(int(r['copies']) for r in t['r1']), families=dict(collections.Counter(r['family'] for r in t['r1'])),
                strand_rel=dict(collections.Counter(r['strand_relative_to_satellite'] for r in t['r1'])),
                runs_with_minority_strand=sum(float(r['minority_strand_share'] or 0) > 0 for r in t['r1']))


def l2sum(t):
    kb = collections.defaultdict(int)
    for r in t['r2']: kb[r['kind']] += int(r['bp'])
    return dict(n_parts=len(t['r2']), by_kind=dict(collections.Counter(r['kind'] for r in t['r2'])), bp_by_kind=dict(kb))


def acsum(t):
    ns = [float(r['status'][2:]) for r in t['ac']]
    return dict(tracts=len(t['ac']), tract_bp=sum(int(r['end']) - int(r['start0']) for r in t['ac']),
                by_motif=dict(collections.Counter(r['label'] for r in t['ac'])), n_units_median=med(ns), n_units_max=max(ns) if ns else None)


def s03sum(k):
    L = s03len[k]
    return dict(step03_copies_all=s03[k]['all'], confident_copies_ge80=s03[k]['conf'], confident_ge100bp=s03ge100[k],
                confident_len_min=min(L) if L else None, confident_len_max=max(L) if L else None, monomer_classes=len(s03cls[k]),
                array_expected_period_bp=sorted(s03period[k]))


# ---------------------------------------------------------------- rows
ROWS = [
    ('S1', 'sequence', 'Primitive motif / period', 'Shortest repeating sequence unit and its period (bp).'),
    ('S2', 'sequence', 'Micro- / minisatellite tracts', '(motif)n tracts: counts, n (motif units), tract lengths, placement.'),
    ('S3', 'sequence', 'E interruptions', 'Short recurring non-motif sequences (E) inside (motif)n: copies, families, status.'),
    ('S4', 'module', 'Compound (motif)n-E module', 'E-to-E spacing, tract n and the module test (per run).'),
    ('S4b', 'module', 'E71 array-level order (sub-row)', 'Larger recurring block order of E71 units over one array (B only).'),
    ('S5', 'sequence', 'Satellite monomer', 'Monomer >= 100 bp: unit bp, confident copies, identity, strand.'),
    ('S6', 'homology', 'Monomer variants / letters', 'Copy variants and letters below the subfamily.'),
    ('H1', 'homology', 'Subfamily', 'Subfamily (V1, V2...) and split support (silhouette, diagnostic positions).'),
    ('H2', 'homology', 'Family', 'Family name, v4.8 name / crosswalk, size.'),
    ('H3', 'homology', 'Superfamily / cross-family', 'Grouping above family; cross-family ambiguity.'),
    ('L1', 'physical', 'L1 tandem runs', 'Runs of record (level1_runs).'),
    ('L2', 'physical', 'L2 annotated parts', 'TE, RTE, insert, de novo types, unannotated stretches (level2_parts).'),
    ('M1', 'physical', 'Run-part overlap / interruption content', 'Interruption classes, gaps, overlap of runs with parts (features.tsv).'),
    ('L3', 'composite', 'L3 composite units', 'Recurring units: n, lengths, regularity, gap units, unit period.'),
    ('L4', 'composite', 'L4 unit types + geometry groups', 'Unit types (T1...) and geometry groups (g1...), units outside groups.'),
    ('L5', 'classification', 'L5 locus class', 'Class, subtype, A/B/C/D axes, margin, runner-up.'),
    ('X1', 'association', 'Adjacency / association', 'Observed per-locus ordered edges; genome-scope z as context only.'),
    ('X2', 'context', 'Chromosome context', 'Other loci on the chromosome, position, candidate centromere interval.'),
    ('X3', 'context', 'Genome / species comparison', 'Same family in other loci; Gar counterpart.'),
    ('Q1', 'evidence', 'Assembly / gap QC', 'FASTA N-gaps in and near the locus (gaps.fromFASTA.bed).'),
    ('Q2', 'evidence', 'Reproducibility / version', 'Run of record, threshold-sweep stability, axes margin.'),
]
cells = {'A': {}, 'B': {}}


def cell(k, row, state, value, measures, source, unknown, next_test, node):
    cells[k][row] = dict(state=state, value=value, measures=measures, source=source, unknown=unknown, next_test=next_test, branch_node=node)


mA, mB = A['m'], B['m']
acA, acB = acsum(A), acsum(B)
dA = DOM[LOCI['A']]
sA, sB = s03sum('A'), s03sum('B')

# S1
cell('A', 'S1', 'OBS',
     f"Two periods: MacSat03 monomer {mA['unit_bp_mode']} bp (unit_bp_mode) in the runs; dinucleotide (AC)n/(AG)n/(AT)n tracts (period 2) outside the runs ({A['ac_where'].get('in part INS', 0)} in ~6-kb insert parts, {A['ac_where'].get('in part RTE', 0)} in RTE parts, {A['ac_where'].get('overlaps run', 0)} touching a run)",
     dict(monomer_period_bp=int(mA['unit_bp_mode']), dinucleotide_tracts_in_span=acA['tracts'], tracts_by_motif=acA['by_motif']),
     f"{SRC['loci']} [unit_bp_mode, row locus_id={LOCI['A']}]; {SRC['ms']} [layer=ACSEQ, locus_id={LOCI['A']}, start0/end inside locus span]",
     'Minimal primitive period of the MacSat03 monomer itself (internal sub-periodicity) not measured; the minimal-period scan (E_MINIMAL_PERIOD_v2) covers E copies only',
     'Run the minimal-primitive-period / lag-identity scan (epm_scales_v2 logic) on the 410 confident MacSat03 copies of this locus',
     'motif')
cnt = collections.Counter((r['primitive_motif'], r['minimal_primitive_period_bp']) for r in SCALES)
cell('B', 'S1', 'OBS',
     f"(AC)n, period 2 bp: primitive motif AC / minimal period 2 in {cnt[('AC', '2')]} of {len(SCALES)} SAT_run x E rows; step-03 unit {mB['unit_bp_mode']} bp (= (AC)4 reading)",
     dict(rows_AC_period2=cnt[('AC', '2')], rows_total=len(SCALES), other={f'{a}/{b}': n for (a, b), n in cnt.items() if (a, b) != ('AC', '2')},
          unit_bp_mode=int(mB['unit_bp_mode'])),
     f"{SRC['scales']} [primitive_motif, minimal_primitive_period_bp; SAT_array={LOCI['B']}]; {SRC['loci']} [unit_bp_mode]",
     '', '', 'motif')

# S2
cell('A', 'S2', 'OBS',
     f"{acA['tracts']} dinucleotide tracts >= 20 bp in the locus span ({acA['tract_bp']} bp; (AC)n {acA['by_motif'].get('(AC)n', 0)}), n median {acA['n_units_median']}, max {acA['n_units_max']}; domain test: (AC)n inside Sat03 runs {dA['inside_share']} vs NEG- {dA['NEG_inside_share_mean']} (P {dA['NEG_inside_share_P']}), same-reading share {dA['A_same_orientation_share']} (binomial P {dA['A_orientation_binom_P']})",
     dict(tracts=acA['tracts'], tract_bp=acA['tract_bp'], by_motif=acA['by_motif'], n_median=acA['n_units_median'], n_max=acA['n_units_max'],
          placement=dict(A['ac_where']), domain_window_n_A=int(dA['n_A']), domain_A_bp=int(dA['A_bp']), inside_share=float(dA['inside_share']),
          NEG_inside_mean=float(dA['NEG_inside_share_mean']), same_reading_share=float(dA['A_same_orientation_share']),
          domain_class=dA['domain_class'], NEG_same_class_share=float(dA['NEG_same_class_share'])),
     f"{SRC['ms']} [layer=ACSEQ, status n=; inside {A['chrom']}:{A['s']}-{A['e']}]; {SRC['dom']} [row locus_id={LOCI['A']}; window +-20 kb]; placement vs {SRC['l1']} + {SRC['l2']}",
     "'Alternating' domain class is not specific vs NEG- (same-class share 1.0); scan misses tracts < 20 bp and imperfect tracts",
     'Rescan with an imperfect-tract detector (TRF / period-2 HMM) to include < 20 bp and interrupted tracts', 'tract')
nb = [float(r['tract_n_median']) for r in SCALES if r['tract_n_median']]
cell('B', 'S2', 'OBS',
     f"{acB['tracts']} dinucleotide tracts >= 20 bp in the span ({acB['tract_bp']} bp; (AC)n {acB['by_motif'].get('(AC)n', 0)}), n median {acB['n_units_median']}, max {acB['n_units_max']}; tract n between E copies per run x E: median {med(nb)}",
     dict(tracts=acB['tracts'], tract_bp=acB['tract_bp'], by_motif=acB['by_motif'], n_median=acB['n_units_median'], n_max=acB['n_units_max'],
          placement=dict(B['ac_where']), between_E_tract_n_median=med(nb), run_x_E_rows_with_tract_n=len(nb)),
     f"{SRC['ms']} [layer=ACSEQ inside {B['chrom']}:{B['s']}-{B['e']}]; {SRC['scales']} [tract_n_median]",
     'Locus not in the Sat03 / AC domain test (only MacSat03 / GarSat03-dominated loci)', '', 'tract')

# S3
E_A_win = A['eper_win']; creg_A = A['creg']
cell('A', 'S3', 'TODO',
     f"No E calls in the locus window ({len(E_A_win)} rows of E_PERIOD_TABLE in {A['chrom']}:{A['s'] - 20000}-{A['e'] + 20000}) because the window was never scanned: compound_scan_v4 step 0 scans only runs of record of Micro/LowC families; {len(creg_A)} compound-scan regions overlap the window; the locus has only MacSat03 runs",
     dict(E_calls_in_window=len(E_A_win), compound_scan_regions_in_window=len(creg_A), AC_tracts_in_span=acA['tracts'], domain_n_E=int(dA['n_E'])),
     f"{SRC['eper']} [LG={A['chrom']}, E_start/E_end in window]; {SRC['cregions']} [chrom, start0, end]; {SRC['cscan']} [docstring step 0 'Regions']; {SRC['dom']} [n_E]",
     f"Whether the {acA['by_motif'].get('(AC)n', 0)} (AC)n tracts between Sat03 runs carry recurring E interruptions is unknown (not ABS: no scan ran there); most lie inside the ~6-kb insert parts, so any E there may be insert sequence",
     'Run compound_scan_v4 (or the HMM E library once PASS families exist) on the sequence-scan (AC)n tracts of this window; report E per tract and NEG- shuffled tracts',
     'E')
eB = B['eper']
cell('B', 'S3', 'OBS',
     f"{len(eB)} provisional v4 E copies, {len(set(r['E_family'] for r in eB))} E families (top Mac_AC_E71 {sum(r['E_family'] == 'Mac_AC_E71' for r in eB)}, E3 {sum(r['E_family'] == 'Mac_AC_E3' for r in eB)}, E90 {sum(r['E_family'] == 'Mac_AC_E90' for r in eB)}); verdicts: non-periodic insert {sum(r['nested_periodicity_verdict'].startswith('E family') for r in eB)}, host-motif tract {sum(r['nested_periodicity_verdict'].startswith('host') for r in eB)}, periodic variant {sum(r['nested_periodicity_verdict'].startswith('periodic') for r in eB)}",
     dict(copies=len(eB), families=len(set(r['E_family'] for r in eB)), top=dict(collections.Counter(r['E_family'] for r in eB).most_common(6)),
          E_status=dict(collections.Counter(r['E_status'] for r in eB)), hmm_v1_status=dict(collections.Counter(r['hmm_v1_status'] for r in eB)),
          block_class=dict(collections.Counter(r['block_class'] for r in eB)),
          periodic_unit_arrays={r['old_E_id_alias']: r['support_share'] for r in PU if r['support_share']}),
     f"{SRC['eper']} [SAT_array={LOCI['B']}: E_family, E_status, hmm_v1_status, nested_periodicity_verdict, block_class]; {SRC['puarr']} [SAT_array={LOCI['B']}]",
     'All E families provisional: HMM lane 0 PASS (E71 / E90 models FAIL, 174 copies not in the HMM lane); no E homology across loci',
     'Redo on v4.9b with validated E-family HMMs; count E copies per family after the model filter', 'E')

# S4
e90 = [r for r in MTR if r['E_family'] == 'Mac_AC_E90'][0]
mc = collections.Counter(r['module_call'] for r in MTR)
cell('A', 'S4', 'TODO',
     f"No (motif)n-E module test: no E calls (S3 TODO); the (AC)n tracts sit in the spacer (mostly inside the ~6-kb insert: {A['ac_where'].get('in part INS', 0)} of {acA['tracts']} dinucleotide tracts) but modules were never tested",
     dict(module_tests=0), f"{SRC['mtr']} [no rows SAT_array={LOCI['A']}]; {SRC['scales']} [no rows]",
     'Whether the (AC)n tracts of the spacers form compound modules is unknown',
     'After the S3 scan: module test (epm_modules: S vs NEG-uniform / NEG-phase, +-2 bp shift) on any E family with >= 3 copies in one tract cluster',
     'module')
cell('B', 'S4', 'OBS',
     f"{len(MTR)} run x E module tests: {mc.get('module support', 0)} module support (Mac_AC_E90 in run {e90['SAT_run']}: {e90['copies']} copies, start-to-start {e90['module_length_start_to_start_median']} bp, tract (AC){e90['motif_units_in_tract_median']} / {e90['intervening_tract_median']} bp, S {e90['S_obs']}, q {e90['q_BH']}, shift-robust {e90['shift_robust_share']}), {mc.get('module call, not shift-stable', 0)} not shift-stable (Mac_AC_E3), {mc.get('no module support', 0)} no support (incl. 9 E71 runs)",
     dict(tests=len(MTR), calls=dict(mc), E90=dict(run=e90['SAT_run'], copies=int(e90['copies']), start_to_start_bp=float(e90['module_length_start_to_start_median']),
          tract_bp=float(e90['intervening_tract_median']), tract_n=float(e90['motif_units_in_tract_median']), S=float(e90['S_obs']), q=float(e90['q_BH']),
          shift_robust=float(e90['shift_robust_share']), E_model_status=e90['E_model_status']),
          untested_lt3_copies=sum(r['module_call'].startswith('not tested') for r in SCALES)),
     f"{SRC['mtr']} [SAT_array={LOCI['B']}: module_call, S_obs, q_BH, shift_robust_share]; {SRC['scales']} [module_call]",
     f"E90 model FAILs the HMM lane; {sum(r['module_call'].startswith('not tested') for r in SCALES)} run x E rows untested (< 3 copies); POS- power 0.15 at 3-4 copies (no support in small runs = low power)",
     'Redo on v4.9b with validated E models; pool small runs per array (array-level module test) to raise power', 'module')
ph3 = E71P
cell('B', 'S4b', 'UNR',
     f"E71 array (74 units + 5 junction tokens): short-spacing test unsupported; predeclared array test unsupported with POS-planted recall 0/20 in every group (design failure); post-hoc 3 order-excess Z {ph3['Z_obs']} (P {ph3['P_NEG_phase']} vs NEG-phase, shift robust {ph3['shift_robust_share']}) = supported post hoc",
     dict(predeclared=[r['status'] for r in E71T if r['test'] == 'array_architecture_test'][0], posthoc3_Z=float(ph3['Z_obs']), posthoc3_P=float(ph3['P_NEG_phase']),
          POS_called={r['control']: r['called'] for r in E71C if r['control'].startswith('POS')}),
     f"{SRC['e71test']} [test, status]; {SRC['e71ph3']} [Z_obs, P_NEG_phase, status]; {SRC['e71ctl']} [control, called]",
     'Conflicting models: predeclared design could not detect a planted block; the supporting test was chosen after looking',
     'Predeclare post-hoc rule 3 and apply it to a second E71 array (or the v4.9b E71 calls) with >= 20 controls', 'module')
cell('A', 'S4b', 'NA', 'E71 array-level test applies to E71 arrays; no E71 calls in this locus window (window not scanned, see S3)',
     {}, f"{SRC['e71test']}", '', '', 'module')

# S5
idsA = [float(r['status'].split('=')[1]) for r in A['mono'] if r['family'] == 'MacSat03']
cell('A', 'S5', 'OBS',
     f"MacSat03 monomer {mA['unit_bp_mode']} bp; step-03 copies {sA['step03_copies_all']} (confident >= 80 % identity {sA['confident_copies_ge80']}, of which MacSat03 {s03fam['A']['MacSat03']}); locus mean identity {mA['mean_identity']}; all 24 runs on + (strand_major {mA['strand_major']}, minority-strand run share {mA['strand_minor_run_share']})",
     dict(unit_bp=int(mA['unit_bp_mode']), **sA, confident_by_family_top=dict(s03fam['A'].most_common(5)), mean_identity=float(mA['mean_identity']),
          MacSat03_confident_identity_median=med(idsA), top_unit_cov=float(mA['top_unit_cov'])),
     f"{SRC['step03']} [array_id={LOCI['A']}; best_alignment_identity >= 80, observed_length_bp, family_id] (streamed); {SRC['loci']} [unit_bp_mode, mean_identity, strand_major]; {SRC['ms']} [layer=MONO]",
     f"{sA['confident_copies_ge80'] - s03fam['A']['MacSat03']} confident copies are assigned to {len(s03fam['A']) - 1} other families at ~23 copies each (one per composite unit): spacer-derived classes or real MacSat03 variants is not resolved",
     'Map the ~23-copy non-MacSat03 classes onto L2 parts (RTE / TE / insert coordinates) to see whether they sit in the spacer', 'monomer')
cell('B', 'S5', 'ABS',
     f"No satellite monomer >= 100 bp: step-03 confident copies {sB['confident_copies_ge80']} (of {sB['step03_copies_all']}), length {sB['confident_len_min']}-{sB['confident_len_max']} bp, 0 >= 100 bp; SAT_E_SCALES v2 'no monomer >= 100 bp' in {sum(r['module_vs_monomer_ge100'] == 'no monomer >= 100 bp' for r in SCALES)}/{len(SCALES)} rows",
     dict(**sB, confident_by_family=dict(s03fam['B'].most_common(6)), unit_bp_mode=int(mB['unit_bp_mode'])),
     f"{SRC['step03']} [array_id={LOCI['B']}] (streamed); {SRC['scales']} [module_vs_monomer_ge100, run_step03_bp_in_classes_ge100]",
     'Applicability: step-03 decomposition ran at array expected period 40 bp; a >= 100 bp higher-order unit would need a separate long-period search',
     '', 'monomer')

# S6
mechA = MECH[LOCI['A']]
cell('A', 'S6', 'OBS',
     f"One letter in all 24 runs (MacSat03.V3.L01; MacSat03.V3 has {SUB['MacSat03.V3']['n_letters']} letters genome-wide); copy-variant order not measurable: sampled copies with variant {mechA['sampled_copies_with_variant']}",
     dict(letters_in_runs=dict(collections.Counter(r['letter'] for r in A['r1'])), V3_letters_genome=int(SUB['MacSat03.V3']['n_letters']),
          sampled_copies_with_variant=int(mechA['sampled_copies_with_variant']), length_forms_V3=SUB['MacSat03.V3']['length_forms']),
     f"{SRC['l1']} [letter]; {SRC['sub']} [MacSat03.V3: n_letters, length_forms]; {SRC['mech']} [sampled_copies_with_variant]",
     'Copy-level variant states along the array not measured (0 sampled variant copies)',
     'Call diagnostic positions per copy (11 MacSat03 diagnostic positions) on the 410 copies and test variant order along the array (same-as-next vs shuffled)',
     'monomer variant')
cell('B', 'S6', 'NA', 'Simple-repeat families are not split into letters (MacSatMicro_AC: 1 subfamily, 1 letter, status simple repeat, 0 diagnostic positions); E sequence variants are recorded at S3/S4',
     dict(n_letters=int(FAM['MacSatMicro_AC']['n_letters']), status=FAM['MacSatMicro_AC']['status']),
     f"{SRC['fam']} [MacSatMicro_AC: status, n_letters, diagnostic_positions]", '', '', 'monomer variant')

# H1
f3 = FAM['MacSat03']
cell('A', 'H1', 'UNR',
     f"Subfamily MacSat03.V3 ({mA['variant1_share']} of locus copies; V3 = {SUB['MacSat03.V3']['confident_bp']} bp in {SUB['MacSat03.V3']['n_arrays']} arrays genome-wide); family split weak: silhouette {f3['silhouette']} (flat over k: {f3['silhouette_by_k']}), {f3['diagnostic_positions']} diagnostic positions, positional status {f3['positional_status']}",
     dict(subfamily='MacSat03.V3', share=float(mA['variant1_share']), variant2=mA['variant2'], variant2_share=float(mA['variant2_share']),
          silhouette=float(f3['silhouette']), diagnostic_positions=int(f3['diagnostic_positions']), positional_status=f3['positional_status'],
          V3_vs_V1_substitutions=int(SP[('MacSat03.V1','MacSat03.V3')]), V3_vs_V2_substitutions=int(SP[('MacSat03.V2','MacSat03.V3')])),
     f"{SRC['loci']} [variant1, variant1_share, variant2]; {SRC['sub']} [MacSat03.V3]; {SRC['fam']} [MacSat03: silhouette, silhouette_by_k, positional_status]; {V}denovo_final_v49/Mac/subfamily_pairs.tsv [substitution_differences]",
     'V1/V2/V3 separated by substitutions only with weak positional support; the subfamily boundary is not stable over k',
     'Bootstrap / held-out copy test of the V1-V2-V3 split (class_copy_agreement on resampled copies) and per-copy V3 assignment in this locus',
     'subfamily')
cell('B', 'H1', 'NA', 'Simple-repeat family: one subfamily by construction (MacSatMicro_AC.V1, share 1.0 of family bp)',
     dict(subfamilies=mB['subfamilies']), f"{SRC['sub']} [MacSatMicro_AC.V1]; {SRC['loci']} [subfamilies]", '', '', 'subfamily')

# H2
x3 = XW['MacSat03']; xm = XW['MacSatMicro_AC']
cell('A', 'H2', 'OBS',
     f"MacSat03 (family share {mA['dominant_family_share']} of run bp); v4.8 name kept (partners {x3['v48_partners']}); family {f3['confident_bp']} bp, {f3['n_arrays']} arrays, {f3['n_classes']} classes; v4.6 call family {mA['v46_family']}",
     dict(family='MacSat03', share=float(mA['dominant_family_share']), v48_partners=x3['v48_partners'], family_bp=int(f3['confident_bp']),
          family_arrays=int(f3['n_arrays']), rep_length_bp=int(f3['rep_length_bp']), v46_family=mA['v46_family']),
     f"{SRC['loci']} [dominant_family, dominant_family_share, v46_family]; {SRC['xw']} [name_final=MacSat03]; {SRC['fam']} [MacSat03]",
     '', '', 'family')
fm = FAM['MacSatMicro_AC']
cell('B', 'H2', 'OBS',
     f"Mixed families (axis C = mixed families): MacSatMicro_AC {mB['dominant_family_share']} of run bp, + MacSatLowC_AC, MacSat30052 ({mB['families']}); v4.8 partners of MacSatMicro_AC {xm['v48_partners']}; v4.6 call family {mB['v46_family']}",
     dict(families=mB['families'], dominant_share=float(mB['dominant_family_share']), v48_partners=xm['v48_partners'],
          MacSatMicro_AC_bp=int(fm['confident_bp']), MacSatMicro_AC_arrays=int(fm['n_arrays']), v46_family=mB['v46_family'],
          MacSat30052=dict(rep=FAM['MacSat30052']['representative'], rep_bp=int(FAM['MacSat30052']['rep_length_bp']), crosswalk=XW['MacSat30052']['decision'])),
     f"{SRC['loci']} [families, dominant_family_share, v46_family]; {SRC['xw']} [MacSatMicro_AC, MacSat30052]; {SRC['fam']}",
     f"v4.6 locus family label {mB['v46_family']} differs from v4.9 dominant family MacSatMicro_AC (crosswalk of the locus label not checked)",
     'Check the v4.6 -> v4.9 locus-label crosswalk (why MacSat01 at v4.6)', 'family')

# H3
cell('A', 'H3', 'TODO',
     f"No superfamily tier exists in the v4.9 de novo output (families / subfamilies / letters only). Cross-family context: {len(s03fam['A']) - 1} non-MacSat03 families among confident step-03 copies; v4.8 partner MacSat10002 0.04; library catalogue: homolog GarSat284 (0.829)",
     dict(other_families_confident=len(s03fam['A']) - 1),
     f"missing file: superfamily table in {V}denovo_final_v49/Mac/ (not produced); {SRC['step03']} [family_id]; {SRC['xw']}; {SRC['libcat']} [notes]",
     'Superfamily membership of MacSat03 not computed', 'Build a superfamily tier (all-vs-all family representatives, e.g. 60-70 % identity / shared k-mer core) in a v4.9b step', 'superfamily')
cell('B', 'H3', 'TODO',
     'No superfamily tier exists in the v4.9 de novo output. Cross-family ambiguity measured only as v4.8 partners: MacSatMicro_AC 0.96 / MacSatLowC_AC 0.03; MacSatLowC_AC has MacSatMicro_AC 0.14',
     dict(MacSatLowC_AC_v48=XW['MacSatLowC_AC']['v48_partners']),
     f"missing file: superfamily table in {V}denovo_final_v49/Mac/ (not produced); {SRC['xw']} [v48_partners]",
     'Whether Micro_AC / LowC_AC / MacSat30052 form one AC-rich superfamily is not computed', 'Same superfamily step; for simple repeats use motif canonical form + E content as a separate axis', 'superfamily')

# L1
s1A, s1B = l1sum(A), l1sum(B)
cell('A', 'L1', 'OBS', f"{s1A['n_runs']} MacSat03.V3 runs, {s1A['run_bp']} bp ({s1A['copies']} copies), run length median {s1A['run_bp_median']} ({s1A['run_bp_min']}-{s1A['run_bp_max']}) bp, all + relative strand",
     s1A, f"{SRC['l1']} [locus_id={LOCI['A']}: bp, copies, family, strand_relative_to_satellite]", '', '', 'runs')
cell('B', 'L1', 'OBS', f"{s1B['n_runs']} runs, {s1B['run_bp']} bp ({s1B['copies']} copies), median {s1B['run_bp_median']} ({s1B['run_bp_min']}-{s1B['run_bp_max']}) bp; families {s1B['families']}; strand {s1B['strand_rel']}; {mB['n_strand_switches']} strand switches",
     dict(s1B, strand_switches=int(mB['n_strand_switches'])), f"{SRC['l1']} [locus_id={LOCI['B']}]; {SRC['loci']} [n_strand_switches]", '', '', 'runs')

# L2
s2A, s2B = l2sum(A), l2sum(B)
cell('A', 'L2', 'OBS', f"{s2A['n_parts']} parts: RTE {s2A['by_kind'].get('RTE')}, TE {s2A['by_kind'].get('TE')} (TE_00000493 / TE_00003409 / TE_00000966), ~6-kb insert {s2A['by_kind'].get('INS')}; bp RTE {s2A['bp_by_kind'].get('RTE')}, TE {s2A['bp_by_kind'].get('TE')}, insert {s2A['bp_by_kind'].get('INS')}; no unannotated parts",
     s2A, f"{SRC['l2']} [locus_id={LOCI['A']}: kind, name, bp]", 'EDTA TE labels provisional (TE identity check applied, these 3 ids = EDTA provisional)', '', 'parts')
cell('B', 'L2', 'OBS', f"{s2B['n_parts']} parts: unannotated {s2B['by_kind'].get('UNANN')}, de novo types U01-U04 {s2B['by_kind'].get('UTYPE')}, TE {s2B['by_kind'].get('TE')}, deviation {s2B['by_kind'].get('DEV')}, ncRNA {s2B['by_kind'].get('NCRNA')}; no RTE / insert parts",
     s2B, f"{SRC['l2']} [locus_id={LOCI['B']}]", f"De novo types U01-U04 'kind not called' ({s2B['bp_by_kind'].get('UTYPE')} bp)", 'Annotate U01-U04 (BLAST vs TE library / genes / E library) and call their kind', 'parts')

# M1
def m1(t):
    ints = [r for r in t['f'] if r['kind'] == 'INT']
    runs = [(int(r['start0']), int(r['end'])) for r in t['r1']]
    ovbp = sum(ov(int(p['start0']), int(p['end']), a, b) for p in t['r2'] for a, b in runs)
    return dict(interruptions=len(ints), int_classes=dict(collections.Counter(r['label'] for r in ints)), int_bp_median=med([int(r['bp']) for r in ints]),
                assembly_gaps=int(t['m']['n_assembly_gaps']), run_part_overlap_bp=ovbp)
mA1, mB1 = m1(A), m1(B)
cell('A', 'M1', 'OBS', f"{mA1['interruptions']} interruptions, all TE_insertion, median {mA1['int_bp_median']} bp (interruption regularity {mA['interruption_regularity']}, same-sequence share {mA['same_sequence_share']}); run-part overlap {mA1['run_part_overlap_bp']} bp; assembly gaps {mA1['assembly_gaps']}",
     mA1, f"{SRC['feat']} [locus_id={LOCI['A']}, kind=INT]; {SRC['l1']} x {SRC['l2']} coordinate overlap; {SRC['loci']} [n_assembly_gaps, interruption_regularity]", '', '', 'parts')
cell('B', 'M1', 'OBS', f"{mB1['interruptions']} interruptions: {mB1['int_classes']}; median {mB1['int_bp_median']} bp; run-part overlap {mB1['run_part_overlap_bp']} bp; assembly gaps {mB1['assembly_gaps']}",
     mB1, f"{SRC['feat']} [locus_id={LOCI['B']}, kind=INT]; {SRC['l1']} x {SRC['l2']}", 'Gene context (intron / CDS) of the interruptions is an annotation overlap; the gene(s) are not named here', 'Name the host gene(s) from the functional annotation for the intron / exon_CDS interruptions', 'parts')

# L3
def l3s(t):
    ub = [int(r['unit_bp']) for r in t['r3']]; up = UP[t['m']['locus_id']]
    return dict(units=len(ub), unit_bp_median=med(ub), unit_bp_min=min(ub), unit_bp_max=max(ub), gap_units=sum(r['has_gap'] == '1' for r in t['r3']),
                with_RTE=sum(r['has_RTE'] == '1' for r in t['r3']), with_insert=sum(r['has_insert'] == '1' for r in t['r3']),
                regularity=float(t['m']['unit_regularity']), unit_period_bp=int(up['unit_period_bp']), period_R=float(up['unit_period_strength_R']),
                period_null_R=float(up['null_R']), period_z=float(up['z']), periodic=int(up['periodic']))
l3A, l3B = l3s(A), l3s(B)
cell('A', 'L3', 'OBS', f"{l3A['units']} units, median {l3A['unit_bp_median']} bp ({l3A['unit_bp_min']}-{l3A['unit_bp_max']}; IQR {A['l5']['L3_unit_bp_IQR']}), regularity {l3A['regularity']}; all with RTE and insert; 0 gap units; unit period {l3A['unit_period_bp']} bp, R {l3A['period_R']} vs null {l3A['period_null_R']} (z {l3A['period_z']})",
     l3A, f"{SRC['l3']} [locus_id={LOCI['A']}]; {SRC['uperiod']}; {SRC['l5']} [L3_unit_bp_IQR]", '', '', 'composite unit')
cell('B', 'L3', 'OBS', f"{l3B['units']} units, median {l3B['unit_bp_median']} bp ({l3B['unit_bp_min']}-{l3B['unit_bp_max']}), regularity {l3B['regularity']}; 0 gap units; not periodic (period {l3B['unit_period_bp']} bp, R {l3B['period_R']} < 0.5)",
     l3B, f"{SRC['l3']} [locus_id={LOCI['B']}]; {SRC['uperiod']}", '', '', 'composite unit')

# L4
def l4s(t):
    g = t['g']
    return dict(unit_types=len(t['r4']), singleton_types=sum(r['n_units'] == '1' for r in t['r4']),
                types_top={r['unit_type']: int(r['n_units']) for r in t['r4'][:4]}, geometry_groups=len(g),
                geometry={r['geometry']: int(r['n_units']) for r in g[:6]}, singleton_groups=sum(r['n_units'] == '1' for r in g),
                units_in_groups=sum(int(r['n_units']) for r in g), units_in_groups_ge2=sum(int(r['n_units']) for r in g if int(r['n_units']) >= 2))
l4A, l4B = l4s(A), l4s(B)
cell('A', 'L4', 'OBS', f"1 unit type (T1, 23/23 units, modal string share {A['r4'][0]['modal_string_share']}); geometry g1 {l4A['geometry'].get('g1')}, g2 {l4A['geometry'].get('g2')}, g3 {l4A['geometry'].get('g3')}, g4 {l4A['geometry'].get('g4')} (single unit, insert ~414 bp instead of ~6,019 bp); every unit is in a group",
     l4A, f"{SRC['l4']}; {SRC['geom']} [locus_id={LOCI['A']}: geometry, n_units, geometry_string]", 'g4 = one unit with a short insert: boundary/annotation effect or real deletion not checked', 'Inspect the g4 unit insert BLAST hit (length 414 bp vs 6,019 bp) against the FASTA', 'unit type')
cell('B', 'L4', 'OBS', f"{l4B['unit_types']} unit types ({l4B['singleton_types']} singletons; T1 {l4B['types_top'].get('T1')}, T2 {l4B['types_top'].get('T2')}); {l4B['geometry_groups']} geometry groups ({l4B['singleton_groups']} single-unit), {l4B['units_in_groups_ge2']} of {l3B['units']} units in groups of >= 2",
     l4B, f"{SRC['l4']}; {SRC['geom']} [locus_id={LOCI['B']}]", 'Type count sensitive to TYPE_CUT (unit_type_count_stability 0.39 / 0.33 at 0.2 / 0.5, all loci)', '', 'geometry variant')

# L5
def l5s(t):
    l5, ax, m = t['l5'], t['ax'], t['m']
    return dict(arch_class=l5['arch_class'], subtype=l5['class_subtype'], margin=float(l5['margin']), nearest_boundary=m['nearest_boundary'],
                axis_A=ax['axis_A_organisation'], A_second=ax['A_second'], axis_B=ax['axis_B_interruptions'], B_second=ax['B_second'],
                axis_C=ax['axis_C_content'], C_second=ax['C_second'], axis_D=ax['axis_D_orientation'], sweep=m['sweep_classes'], sweep_stability=float(m['sweep_stability']))
l5A, l5B = l5s(A), l5s(B)
cell('A', 'L5', 'OBS', f"P ({A['l5']['class_name']}), subtype P.te; margin {l5A['margin']} (nearest {l5A['nearest_boundary']}); axes A {l5A['axis_A']} (2nd {l5A['A_second']}), B {l5A['axis_B']}, C {l5A['axis_C']}, D {l5A['axis_D']}; P_I_decision grammar z {A['l5']['grammar_z']}",
     l5A, f"{SRC['l5']}; {SRC['axes']}; {SRC['loci']} [nearest_boundary, sweep_classes]; {SRC['pid']} [locus_id={LOCI['A']}]", '', '', 'class')
cell('B', 'L5', 'OBS', f"S (scattered); margin {l5B['margin']} (nearest {l5B['nearest_boundary']}); axes A {l5B['axis_A']} (2nd {l5B['A_second']}), B {l5B['axis_B']}, C {l5B['axis_C']}, D {l5B['axis_D']} ({mB['n_strand_switches']} switches)",
     l5B, f"{SRC['l5']}; {SRC['axes']}; {SRC['loci']}", 'Not in P_I_decision_table (S class)', '', 'class')

# X1
def zof(edge):
    for r in agen:
        if r['genome'] == 'Mac' and r['scope'] == 'all' and r['edge'] == edge: return float(r['z_order'])
cell('A', 'X1', 'OBS', '; '.join(f"{r['edge']} x{r['observed']} (genome z_order {zof(r['edge'])})" for r in A['ae']),
     dict(edges=len(A['ae']), top={r['edge']: int(r['observed']) for r in A['ae']}),
     f"{SRC['aloc']} [locus_id={LOCI['A']}: edge, observed]; genome context {SRC['agen']} [genome=Mac, scope=all: z_order]",
     'Genome z pools 3 loci (n_loci 3); z is order-null enrichment, not homology', '', 'class')
cell('B', 'X1', 'OBS', '; '.join(f"{r['edge']} x{r['observed']} (genome z_order {zof(r['edge'])})" for r in B['ae'][:5]) + f"; {len(B['ae'])} edges in total",
     dict(edges=len(B['ae']), top={r['edge']: int(r['observed']) for r in B['ae'][:8]}),
     f"{SRC['aloc']} [locus_id={LOCI['B']}]; {SRC['agen']} [scope=all: z_order]", 'Strand null uninformative for intron/CDS tokens (z_strand 0)', '', 'class')

# X2
def x2(t):
    lid = t['m']['locus_id']; cl = t['chrom_loci']
    return dict(chrom=t['chrom'], loci_on_chrom=len(cl), rank_by_start=[x['locus_id'] for x in cl].index(lid) + 1,
                classes_on_chrom=dict(collections.Counter(x['arch_class'] for x in cl)),
                dominant_families_on_chrom=sorted(set(x['dominant_family'] for x in cl)),
                candidate_centromere_interval=[f"{c['candidate_centromere_interval']} ({c['locus_id']}, {c['dominant_family']})" for c in t['cen']],
                distance_to_chromosome_end_bp=int(t['ax']['distance_to_chromosome_end_bp']), candidate_centromere_array=int(t['m']['candidate_centromere_array']))
x2A, x2B = x2(A), x2(B)
cell('A', 'X2', 'OBS', f"{A['chrom']}: locus {x2A['rank_by_start']} of {x2A['loci_on_chrom']} classified loci; candidate centromere array = 1, inside interval {x2A['candidate_centromere_interval'][0]}; {x2A['distance_to_chromosome_end_bp']} bp to the nearer chromosome end; LG08 also carries S-class AC-rich locus Mac_SAT00652 (MacSatLowC_AC, 42.34 Mb)",
     x2A, f"{SRC['loci']} [chrom={A['chrom']}]; {SRC['cen']}; {SRC['axes']} [distance_to_chromosome_end_bp]",
     'Candidate centromere = sequence/position candidate only (no CENP-A / Hi-C test); the interval source is the candidate table, not a synteny test in this lane', 'Synteny-based centromere interval check vs Gar LG18 / C. fuscus', 'chromosome')
cell('B', 'X2', 'OBS', f"{B['chrom']}: first of {x2B['loci_on_chrom']} loci, {x2B['distance_to_chromosome_end_bp']} bp from the chromosome start; not a candidate centromere array (LG22 candidate: {x2B['candidate_centromere_interval'][0]}); neighbours Mac_SAT01514 (S, MacSatMicro_AC, 557,751) and Mac_SAT01515 (S, MacSatMicro_AG); MacSat03 P-class locus Mac_SAT01548 at 19.57 Mb",
     x2B, f"{SRC['loci']} [chrom={B['chrom']}]; {SRC['cen']}; {SRC['axes']}", f"Gene-rich context ({mB1['int_classes'].get('other:intron')} intron + {mB1['int_classes'].get('other:exon_CDS')} CDS interruptions) suggests a genic subtelomeric region; not tested against gene density", 'Gene density / distance-to-end comparison vs other S loci', 'chromosome')

# X3
nMac03 = sum(x['genome'] == 'Mac' and x['dominant_family'] == 'MacSat03' for x in loci)
nRTE = sum(x['genome'] == 'Mac' and x['n_units_with_RTE'] not in ('', '0') for x in loci)
nMicro = sum(x['genome'] == 'Mac' and 'MacSatMicro_AC:' in x['families'] for x in loci)
nMicroDom = sum(x['genome'] == 'Mac' and x['dominant_family'] == 'MacSatMicro_AC' for x in loci)
coreA = [r for r in CORE if r['loci'] == LOCI['A']]
cell('A', 'X3', 'UNR', f"MacSat03 dominates {nMac03} Mac loci; {nRTE} Mac loci have RTE units; core string unique to this locus ({coreA[0]['n_loci'] if coreA else '?'} locus). Gar counterpart conflicting: Thursday lane pairs it with Gar_SAT01084 (GarSat03, P, LG18, {LOC['Gar_SAT01084']['n_units_with_RTE']} RTE units); library pair check MacSat03 vs GarSat284 = not_supported, while the catalogue notes 'homolog GarSat284 (0.829, shared)' and GarSat115 lists MacSat03 (0.839)",
     dict(MacSat03_dominant_loci=nMac03, Mac_loci_with_RTE_units=nRTE, Gar_structural_match='Gar_SAT01084', pair_check_MacSat03_GarSat284='not_supported'),
     f"{SRC['loci']} [dominant_family, n_units_with_RTE]; {SRC['core']}; {X}thursday_multiscale_2026-11-23/RESULTS/REPORT_thursday_multiscale_2026-11-23.txt; {SRC['libpair']}; {SRC['libcat']} [notes]",
     'Which Gar family is the MacSat03 counterpart (GarSat03 vs GarSat284 vs GarSat115) is not settled', 'Pairwise library check MacSat03 vs GarSat03 and vs GarSat115 (same library_pair_check rule)', 'genome')
cell('B', 'X3', 'UNR', f"MacSatMicro_AC present in {nMicro} Mac loci (dominant in {nMicroDom}); B geometry strings shared with up to 22 loci; Gar counterpart not settled: library pair MacSatMicro_AC vs GarSatMicro_ACAC = not_supported (null pct 55) while the catalogue notes 'homolog GarSatMicro_ACAC (0.946, shared)'; no Gar locus matched to B; E families not compared across species",
     dict(MicroAC_loci=nMicro, MicroAC_dominant=nMicroDom, pair_check='not_supported'),
     f"{SRC['loci']} [families]; {SRC['geomshared']}; {SRC['libpair']}; {SRC['libcat']}",
     'Gar locus with the same AC + E-module organisation not searched', 'Search Gar AC arrays for E90 / E71 / E3 homologs (Gar E table) and match a Gar S-class AC locus', 'genome')

# Q1
cc = {r['check']: r for r in rows(SRC['coordchk']) if r['species'] == 'Mac'}
cell('A', 'Q1', 'OBS', f"0 FASTA N-gaps in the locus; nearest gaps {A['gap_up']} bp upstream and {A['gap_dn']} bp downstream; Mac gap BED verified 320/320 N",
     dict(gaps_in_locus=len(A['gaps_in']), nearest_up_bp=A['gap_up'], nearest_down_bp=A['gap_dn']),
     f"{SRC['gaps']} [chrom={A['chrom']}]; {SRC['coordchk']} [Mac GAP checks PASS]",
     'Read-level support of the 23 composite units (collapse / expansion) not tested', 'Spanning HiFi/ONT read check of unit count (reads crossing >= 3 units) on the parental read sets', 'genome')
cell('B', 'Q1', 'OBS', f"0 FASTA N-gaps in the locus; nearest gaps {B['gap_up']} bp upstream (276,983-277,183) and {B['gap_dn']} bp downstream",
     dict(gaps_in_locus=len(B['gaps_in']), nearest_up_bp=B['gap_up'], nearest_down_bp=B['gap_dn']),
     f"{SRC['gaps']} [chrom={B['chrom']}]; {SRC['coordchk']}", f"Read-level support of the E71 array and long (AC)n tracts (max n {acB['n_units_max']}) not tested", 'Spanning-read check of the E71 array (368,996-373,543) and the longest (AC)n tract', 'genome')

# Q2
cell('A', 'Q2', 'OBS', f"Run of record v4.9 architecture_v49 (2026-11-20); class sweep {l5A['sweep']} (stability {l5A['sweep_stability']}), margin {l5A['margin']}, not borderline; mismatch check: '{MISM[LOCI['A']]['reasons']}'; v4.9b stopped at gdefs (no rerun)",
     dict(sweep=l5A['sweep'], sweep_stability=l5A['sweep_stability'], margin=l5A['margin'], borderline=int(mA['borderline'])),
     f"{SRC['loci']} [sweep_classes, sweep_stability, borderline]; {SRC['mism']}; {AR}PROVENANCE.txt", 'Not reproduced on v4.9b', 'Rerun architecture on v4.9b and diff class / units', 'class')
cell('B', 'Q2', 'OBS', f"Run of record v4.9 architecture_v49 (2026-11-20); class sweep {l5B['sweep']} (stability {l5B['sweep_stability']}), margin {l5B['margin']}; E / module layers = exploratory v4 catalogue (2026-11-23), pending v4.9b",
     dict(sweep=l5B['sweep'], sweep_stability=l5B['sweep_stability'], margin=l5B['margin'], borderline=int(mB['borderline'])),
     f"{SRC['loci']}; {SRC['mism']}; {X}E_period_modules_2026-11-23/WORKLINE_RECEIPT.md", 'E/module results not reproduced on v4.9b', 'Rerun E period + module lanes on v4.9b', 'class')

# ---------------------------------------------------------------- links
sharedTE = set(r['name'] for r in A['r2']) & set(r['name'] for r in B['r2'])
sharedEdges = set(r['edge'] for r in A['ae']) & set(r['edge'] for r in B['ae'])
gA = set(r['geometry_string'] for r in GSHARED if LOCI['A'] in r['loci']); gB = set(r['geometry_string'] for r in GSHARED if LOCI['B'] in r['loci'])
famA = set(s03fam['A']); famB = set(s03fam['B'])
l1548 = LOC['Mac_SAT01548']; l1029 = LOC['Mac_SAT01029']; l652 = LOC['Mac_SAT00652']
te1548 = set(r['name'] for r in l2 if r['locus_id'] == 'Mac_SAT01548') & set(r['name'] for r in A['r2'])
links = [
    dict(scale='H2 family / S5 monomer', what='shared satellite family', A=sorted(famA)[:6] + ['...'], B=sorted(famB),
         evidence=f"no family id in common among confident step-03 copies ({len(famA)} A families, {len(famB)} B families); same v4.9 75 % family clustering for all classes ({SRC['step03']}, {SRC['fam']})",
         state='ABS (full-length unit homology at 75 %; 226 bp vs 7-42 bp units, so short shared sub-motifs are not covered)'),
    dict(scale='H1 subfamily / S6 letter', what='shared subfamily / letter', A='MacSat03.V3 / .L01', B='MacSatMicro_AC.V1 / .L01 (+ LowC_AC, MacSat30052)',
         evidence='follows from the family result', state='ABS (same applicability as family)'),
    dict(scale='H3 superfamily', what='shared superfamily', A='not computed', B='not computed', evidence='no superfamily table in denovo_final_v49', state='TODO (missing superfamily tier)'),
    dict(scale='S2 tract', what='shared (motif)n tract types', A=acA['by_motif'], B=acB['by_motif'],
         evidence=f"same sequence scan (perfect lag-2 >= 20 bp) in both: (AC)n, (AG)n, (AT)n in both; A tracts lie between Sat03 runs (inside share {dA['inside_share']}, placement {dict(A['ac_where'])}); B tracts form the runs ({SRC['ms']} ACSEQ; {SRC['dom']})",
         state='OBS (shared motif types; no homology test of the tracts)'),
    dict(scale='S3 E / S4 module', what='shared E families / modules', A='none called (window not scanned)', B=f"{len(set(r['E_family'] for r in eB))} E families, E90 module",
         evidence=f"compound_scan_v4 regions = Micro/LowC runs only; {len(creg_A)} regions in the A window ({SRC['cscan']}, {SRC['cregions']})", state='TODO (A side untested)'),
    dict(scale='L2 parts', what='shared TE / RTE / insert families', A=sorted(set(r['name'] for r in A['r2'])), B=f"{len(set(r['name'] for r in B['r2']))} part names (DNA/DTC, DTM, Helitron, Gypsy...)",
         evidence=f"shared part names: {sorted(sharedTE) or 'none'}; RTE / insert BLAST hits (genome-wide, merged >= 300 bp) present in A, absent in B ({SRC['l2']}, {SRC['feat']})",
         state='OBS none shared by id (EDTA ids provisional); RTE/insert absence in B = ABS (genome-wide BLAST scan)'),
    dict(scale='X1 adjacency', what='shared per-locus edges', A=len(A['ae']), B=len(B['ae']), evidence=f"edges in common: {sorted(sharedEdges) or 'none'} ({SRC['aloc']})", state='OBS none shared'),
    dict(scale='L3/L4 composite', what='shared core / geometry strings', A=len(gA), B=len(gB),
         evidence=f"geometry strings in common: {sorted(gA & gB) or 'none'}; A core string unique (1 locus), B core 'unannot' shared by 11 S/P.sp loci ({SRC['geomshared']}, {SRC['core']})", state='OBS none shared'),
    dict(scale='L5 class', what='class / axes', A=f"P.te (A {l5A['axis_A']}, B {l5A['axis_B']}, C {l5A['axis_C']})", B=f"S (A {l5B['axis_A']}, B {l5B['axis_B']}, C {l5B['axis_C']})",
         evidence='different on all three axes; D one strand vs strand switches', state='OBS'),
    dict(scale='X2 chromosome', what='each branch on the other locus chromosome', A=f"LG08 also has S-class AC-rich Mac_SAT00652 ({l652['dominant_family']}, {l652['start0']}-{l652['end']})",
         B=f"LG22 also has MacSat03 P.te locus Mac_SAT01548 ({l1548['start0']}-{l1548['end']}, ~19 Mb from B) sharing TE ids {sorted(te1548)} with A",
         evidence=f"{SRC['loci']}; {SRC['l2']}", state='OBS co-occurrence; non-random placement not tested'),
    dict(scale='X3 genome', what='bridge locus with both families', A='MacSat03', B='MacSatMicro_AC',
         evidence=f"Mac_SAT01029 ({l1029['chrom']}, {l1029['arch_class']}, candidate centromere {l1029['candidate_centromere_array']}): {l1029['families']} - the only Mac locus with both families in loci.tsv ({SRC['loci']})",
         state='OBS (one locus; no order / adjacency test of the two families inside it)'),
    dict(scale='X3 species', what='Gar counterparts', A='Gar_SAT01084 (GarSat03, structural match only)', B='none matched',
         evidence=f"{SRC['libpair']}: MacSat03 vs GarSat284 not_supported; MacSatMicro_AC vs GarSatMicro_ACAC not_supported", state='UNR (A) / TODO (B)'),
    dict(scale='direction', what='which branch derives from which', A='-', B='-', evidence='no test exists in any source table; architecture alone cannot order the branches (spec section 0)', state='TODO (not testable from architecture)'),
]

# ---------------------------------------------------------------- tree + paths
nodes = [('motif', 'primitive motif', 'sequence'), ('tract', '(motif)n tract', 'sequence'), ('E', 'E interruption', 'sequence'),
         ('module', '(motif)n-E module', 'module'), ('monomer', 'satellite monomer', 'sequence'), ('monomer variant', 'variant / letter', 'homology'),
         ('subfamily', 'subfamily', 'homology'), ('family', 'family', 'homology'), ('superfamily', 'superfamily', 'homology'),
         ('runs', 'L1 tandem runs', 'physical'), ('parts', 'L2 parts (TE / RTE / insert / unannotated)', 'physical'),
         ('composite unit', 'L3 composite unit', 'composite'), ('unit type', 'L4 unit type', 'composite'), ('geometry variant', 'L4 geometry group', 'composite'),
         ('class', 'L5 locus class', 'classification'), ('chromosome', 'chromosome context', 'context'), ('genome', 'genome / species', 'context')]
edges = [('motif', 'tract', 'repeats'), ('tract', 'E', 'interrupted_by'), ('tract', 'module', 'part_of'), ('E', 'module', 'part_of'),
         ('motif', 'runs', 'forms (micro arrays)'), ('monomer', 'runs', 'repeats'), ('monomer', 'monomer variant', 'variant_of'),
         ('monomer variant', 'subfamily', 'member_of'), ('subfamily', 'family', 'member_of'), ('family', 'superfamily', 'member_of'),
         ('module', 'parts', 'overlaps'), ('module', 'composite unit', 'part_of'), ('runs', 'composite unit', 'part_of'), ('parts', 'composite unit', 'part_of'),
         ('composite unit', 'unit type', 'classified_as'), ('unit type', 'geometry variant', 'variant_of'), ('runs', 'class', 'classified_as'),
         ('parts', 'class', 'classified_as'), ('unit type', 'class', 'classified_as'), ('class', 'chromosome', 'located_on'), ('family', 'genome', 'compared_in'),
         ('chromosome', 'genome', 'part_of')]
rowsByNode = collections.defaultdict(list)
for r in ROWS: pass
nodeRows = {'motif': ['S1'], 'tract': ['S2'], 'E': ['S3'], 'module': ['S4', 'S4b'], 'monomer': ['S5'], 'monomer variant': ['S6'], 'subfamily': ['H1'],
            'family': ['H2'], 'superfamily': ['H3'], 'runs': ['L1'], 'parts': ['L2', 'M1'], 'composite unit': ['L3'], 'unit type': ['L4'],
            'geometry variant': ['L4'], 'class': ['L5', 'X1', 'Q2'], 'chromosome': ['X2'], 'genome': ['X3', 'Q1']}
order = ['motif', 'tract', 'E', 'module', 'monomer', 'monomer variant', 'subfamily', 'family', 'superfamily', 'runs', 'parts', 'composite unit',
         'unit type', 'geometry variant', 'class', 'chromosome', 'genome']
paths = {}
for k in LOCI:
    p = []
    for n in order:
        sts = [cells[k][r]['state'] for r in nodeRows[n]]
        p.append(dict(node=n, state='/'.join(dict.fromkeys(sts)), rows=nodeRows[n]))
    paths[LOCI[k]] = p

out = dict(
    version='locus_ladder v1 (v4.9 coordinates; architecture_v49 2026-11-20; E lanes = exploratory v4 catalogue 2026-11-23)',
    generated=datetime.datetime.now().strftime('%Y-%m-%d %H:%M'),
    sources=sorted(set(SRC.values())),
    loci=[dict(id=LOCI['A'], label='A: composite satellite branch (MacSat03 + RTE LINE + ~6-kb insert)', species='Clarias macrocephalus (Mac)', chrom=A['chrom'],
               start=A['s'], end=A['e'], span_kb=round((A['e'] - A['s']) / 1000, 1), **{'class': f"{mA['arch_class']} ({A['l5']['class_subtype']})"},
               branch='composite / periodic (P.te)', dominant_family=mA['dominant_family']),
          dict(id=LOCI['B'], label='B: compound / interrupted branch (MacSatMicro_AC, (AC)n-E modules)', species='Clarias macrocephalus (Mac)', chrom=B['chrom'],
               start=B['s'], end=B['e'], span_kb=round((B['e'] - B['s']) / 1000, 1), **{'class': mB['arch_class']},
               branch='scattered micro / compound (S)', dominant_family=mB['dominant_family'])],
    rows=[dict(id=i, order=n + 1, group=g, label=l, definition=d) for n, (i, g, l, d) in enumerate(ROWS)],
    cells={LOCI[k]: {r[0]: cells[k][r[0]] for r in ROWS} for k in LOCI},
    links=links,
    tree=dict(nodes=[dict(id=a, label=b, layer=c) for a, b, c in nodes], edges=[dict(**{'from': a}, to=b, relation=c) for a, b, c in edges]),
    paths=paths,
)
os.makedirs(OUT, exist_ok=True)
jp = os.path.join(OUT, 'LOCUS_LADDER_2026-11-23.json')
with open(jp, 'w', encoding='utf-8') as fh: json.dump(out, fh, ensure_ascii=False, separators=(',', ':'), default=str)
tp = os.path.join(OUT, 'LOCUS_LADDER_2026-11-23.tsv')
with open(tp, 'w', encoding='utf-8', newline='') as fh:
    w = csv.writer(fh, delimiter='\t', lineterminator='\n')
    w.writerow(['locus_id', 'row', 'order', 'group', 'label', 'state', 'value', 'measures', 'source', 'unknown', 'next_test', 'branch_node'])
    for k in LOCI:
        for n, (i, g, l, d) in enumerate(ROWS):
            c = cells[k][i]
            w.writerow([LOCI[k], i, n + 1, g, l, c['state'], c['value'], json.dumps(c['measures'], ensure_ascii=False, default=str), c['source'], c['unknown'], c['next_test'], c['branch_node']])
print('wrote', jp, os.path.getsize(jp), 'bytes;', tp, os.path.getsize(tp), 'bytes')
for k in LOCI:
    print(LOCI[k], dict(collections.Counter(cells[k][r[0]]['state'] for r in ROWS)))
