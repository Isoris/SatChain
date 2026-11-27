"""inspect_array_checks.py (plot inspection 2026-11-17; reads architecture_2026-11-17 + denovo_final tables, writes plot_inspection_2026-11-17/checks).
Q  candidate centromere arrays: subfamily / letter vs composite unit (satellite part, spacer part, unit), strands, RTE orientation
R  satellite-run length vs spacer length regularity (P / I, both genomes)
S  spacer TE composition shared between loci (Jaccard of TE family sets in interruptions)
T  5S gene arrays next to satellite runs; families per locus
U  strand switches vs assembly gaps; inverted runs near locus edges
W  twin loci: identical feature strings in different chromosomes"""
import csv, os, collections, statistics as st, itertools, random
V = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))).replace(os.sep, '/')   # v4.9 copy 2026-11-18: root = parent of code/ (was the v4.8 tree); A = V + '/architecture_2026-11-17'; O = V + '/plot_inspection_2026-11-17/checks'
random.seed(2)
out = open(O + '/QRSTUW_report.txt', 'w', newline='\n')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); out.write(s + '\n')
loci = list(csv.DictReader(open(A + '/loci.tsv'), delimiter='\t')); L = {r['locus_id']: r for r in loci}
units = collections.defaultdict(list)
for r in csv.DictReader(open(A + '/composite_units.tsv'), delimiter='\t'): units[r['locus_id']].append(r)
feats = collections.defaultdict(list)
for r in csv.DictReader(open(A + '/features.tsv'), delimiter='\t'): feats[r['locus_id']].append(r)
med = lambda x: st.median(x) if x else float('nan')
def cv(x): return st.pstdev(x) / st.mean(x) if len(x) > 1 and st.mean(x) else float('nan')
def mad_cv(x):
    if len(x) < 3: return float('nan')
    m = st.median(x); return 1.4826 * st.median([abs(v - m) for v in x]) / m if m else float('nan')
# letters per array from the definitions
let = {}
for G in ('Gar', 'Mac'):
    c = collections.defaultdict(collections.Counter)
    for r in csv.DictReader(open(f'{V}/denovo_final_2026-11-17/{G}/classes_families.tsv'), delimiter='\t'):
        c[r['array_id']][r['letter']] += int(r['good_bp'] or 0)
    let.update(c)
say('=== Q candidate centromere arrays (one per chromosome): unit anatomy')
say('genome\tchrom\tlocus\tclass\tdominant_subfamily(share)\ttop_letter(share)\tstrand\tn_units\tsat_kb_median\tspacer_kb_median\tunit_kb_median\tsat_cv\tspacer_cv\tRTE_units\tRTE_rel\ttypeII\ttop_TE\tgaps\tstrand_switches')
Q = []
with open(O + '/Q_candidate_centromere_unit_anatomy.tsv', 'w', newline='\n') as fh:
    hdr = 'genome\tchrom\tlocus\tclass\tdominant_subfamily\tsubfamily_share\ttop_letter\tletter_share\tstrand\tn_units\tsat_bp_median\tspacer_bp_median\tunit_bp_median\tsat_robust_cv\tspacer_robust_cv\tunits_with_RTE\tRTE_rel_strand\tunits_type_II\ttop_TE\tassembly_gaps\tstrand_switches\n'
    fh.write(hdr)
    for r in loci:
        if r['candidate_centromere_array'] != '1': continue
        u = [x for x in units[r['locus_id']] if x['has_gap'] == '0' and int(x['interruption_bp']) > 0]
        sat = [int(x['sat_bp']) for x in u]; sp = [int(x['interruption_bp']) for x in u]; ub = [int(x['unit_bp']) for x in u]
        lc = let.get(r['locus_id'], collections.Counter()); tl = lc.most_common(1)[0] if lc else ('NA', 0); ls = tl[1] / max(1, sum(lc.values()))
        row = [r['genome'], r['chrom'].split('_')[-1], r['locus_id'], r['arch_class'], r['variant1'], r['variant1_share'], tl[0], f'{ls:.2f}', r['strand_major'], len(u), med(sat), med(sp), med(ub),
               f'{mad_cv(sat):.2f}', f'{mad_cv(sp):.2f}', r['n_units_with_RTE'], r['RTE_rel_strand'], r['units_type_II'], r['top_TE'], r['n_assembly_gaps'], r['n_strand_switches']]
        fh.write('\t'.join(str(x) for x in row) + '\n'); Q.append(row)
        say('\t'.join(str(x) for x in row[:4]) + f"\t{row[4]}({row[5]})\t{row[6].split('.', 1)[-1]}({row[7]})\t" + '\t'.join(str(x) for x in row[8:10]) + f"\t{row[10] / 1e3 if row[10] == row[10] else 0:.1f}\t{row[11] / 1e3 if row[11] == row[11] else 0:.1f}\t{row[12] / 1e3 if row[12] == row[12] else 0:.1f}\t" + '\t'.join(str(x) for x in row[13:]))
say('\n=== Q2 by dominant subfamily (candidate centromere arrays with >= 4 units)')
by = collections.defaultdict(list)
for row in Q:
    if row[9] >= 4: by[(row[0], row[4])].append(row)
for k, v in sorted(by.items()):
    say(f"  {k[0]} {k[1]}: {len(v)} arrays ({','.join(x[1] for x in v)}); sat kb {min(x[10] for x in v) / 1e3:.1f}-{max(x[10] for x in v) / 1e3:.1f}; spacer kb {min(x[11] for x in v) / 1e3:.1f}-{max(x[11] for x in v) / 1e3:.1f}; unit kb {min(x[12] for x in v) / 1e3:.1f}-{max(x[12] for x in v) / 1e3:.1f}; "
        f"strands {''.join(x[8] for x in v)}; RTE units {[x[15] for x in v]}; type II {[x[17] for x in v]}")
say('\n=== R regularity of the satellite part vs the spacer part (robust CV = 1.4826 MAD / median), loci with >= 5 gap-free units, unit > 60 bp')
R = collections.defaultdict(list)
with open(O + '/R_sat_vs_spacer_regularity.tsv', 'w', newline='\n') as fh:
    fh.write('genome\tlocus\tchrom\tclass\tcandidate_centromere\tdominant_family\tn_units\tsat_bp_median\tspacer_bp_median\tsat_robust_cv\tspacer_robust_cv\n')
    for r in loci:
        u = [x for x in units[r['locus_id']] if x['has_gap'] == '0' and int(x['interruption_bp']) > 0]
        if len(u) < 5 or r['unit_scale'].startswith('micro') or r['arch_class'] in 'G': continue
        sat = [int(x['sat_bp']) for x in u]; sp = [int(x['interruption_bp']) for x in u]
        a, b = mad_cv(sat), mad_cv(sp); R[(r['genome'], r['arch_class'])].append((a, b, r['locus_id']))
        fh.write(f"{r['genome']}\t{r['locus_id']}\t{r['chrom']}\t{r['arch_class']}\t{r['candidate_centromere_array']}\t{r['dominant_family']}\t{len(u)}\t{med(sat)}\t{med(sp)}\t{a:.3f}\t{b:.3f}\n")
for k, v in sorted(R.items()):
    say(f"  {k[0]} class {k[1]}: {len(v)} loci; satellite-part robust CV median {med([x[0] for x in v]):.2f}; spacer-part robust CV median {med([x[1] for x in v]):.2f}; loci where the spacer is steadier than the satellite part: {sum(1 for x in v if x[1] < x[0])}")
say('\n=== S spacer content shared between candidate centromere loci: TE families inside interruptions (features INT rows, sublabel), Jaccard >= 0.5')
te = {}
for r in loci:
    if r['candidate_centromere_array'] != '1': continue
    c = collections.Counter()
    for x in feats[r['locus_id']]:
        if x['kind'].startswith('TE') or x['level'] == 'fine':
            if x['kind'] not in ('RUN', 'RUN_GENE', 'INT', 'GAP') and x['label']: c[x['label'] + '|' + x['sublabel']] += int(x['bp'])
    tot = sum(c.values()); te[r['locus_id']] = {k for k, v in c.items() if tot and v / tot >= 0.05}
kinds = collections.Counter(x['kind'] + '/' + x['level'] for v in feats.values() for x in v); say('  feature kinds: ' + str(dict(kinds)))
ids = [k for k, v in te.items() if v]
grp = []
for a, b in itertools.combinations(ids, 2):
    j = len(te[a] & te[b]) / len(te[a] | te[b])
    if j >= 0.5: grp.append((a, b, j))
# connected components
par = {i: i for i in ids}
def find(x):
    while par[x] != x: par[x] = par[par[x]]; x = par[x]
    return x
for a, b, j in grp: par[find(a)] = find(b)
comp = collections.defaultdict(list)
for i in ids: comp[find(i)].append(i)
for c in sorted(comp.values(), key=len, reverse=True):
    sh = set.intersection(*[te[i] for i in c]) if len(c) > 1 else te[c[0]]
    say(f"  group of {len(c)}: " + ', '.join(f"{L[i]['genome']} {L[i]['chrom'].split('_')[-1]} {L[i]['variant1']}" for i in c) + f"\n      shared elements (>= 5 % of spacer annotation in every member): {sorted(sh)[:8]}")
say('\n=== T gene-array runs and satellite runs in one locus (5S next to satellites)')
for r in loci:
    runs = [x for x in feats[r['locus_id']] if x['level'] == 'coarse' and x['kind'] in ('RUN_SAT', 'RUN_GENE')]
    g = [x for x in runs if x['kind'] == 'RUN_GENE']; s = [x for x in runs if x['kind'] == 'RUN_SAT']
    if g and s and sum(int(x['bp']) for x in s) >= 20000 and sum(int(x['bp']) for x in g) >= 20000:
        gs = collections.Counter(); ss = collections.Counter()
        for x in g: gs[x['label'] + ':' + x['sublabel']] += int(x['bp'])
        for x in s: ss[x['label'] + ':' + x['sublabel']] += int(x['bp'])
        say(f"  {r['genome']} {r['chrom']} {r['locus_id']} class {r['arch_class']} cen {r['candidate_centromere_array']}: gene runs {dict(gs.most_common(3))}; satellite runs {dict(ss.most_common(3))}")
say('\n=== U strand switches and assembly gaps (all loci with >= 1 strand switch, unit > 60 bp)')
n_sw = n_gap = 0; edge = []
with open(O + '/U_strand_switches.tsv', 'w', newline='\n') as fh:
    fh.write('genome\tlocus\tchrom\tclass\tcandidate_centromere\tswitch_between_bp\tdistance_between_runs_bp\tassembly_gap_between\twhat_lies_between\trelative_position_in_locus\n')
    for r in loci:
        if r['unit_scale'].startswith('micro'): continue
        fs = sorted([x for x in feats[r['locus_id']] if x['level'] == 'coarse' or x['kind'] == 'GAP'], key=lambda x: int(x['start0']))
        runs = [x for x in fs if x['kind'] in ('RUN_SAT', 'RUN_GENE') and x['strand'] in ('+', '-')]
        for a, b in zip(runs, runs[1:]):
            if a['strand'] != b['strand']:
                between = [x for x in fs if int(x['start0']) >= int(a['end']) - 5 and int(x['end']) <= int(b['start0']) + 5]
                gap = any(x['kind'] == 'GAP' for x in between); n_sw += 1; n_gap += gap
                rel = (int(a['end']) - int(r['start0'])) / max(1, int(r['span_bp']))
                fh.write(f"{r['genome']}\t{r['locus_id']}\t{r['chrom']}\t{r['arch_class']}\t{r['candidate_centromere_array']}\t{a['end']}-{b['start0']}\t{int(b['start0']) - int(a['end'])}\t{int(gap)}\t{';'.join(sorted(set(x['kind'] + ':' + x['label'] for x in between)))[:120]}\t{rel:.3f}\n")
                edge.append(min(rel, 1 - rel))
say(f'  strand switches between consecutive runs: {n_sw}; with an assembly gap between the two runs: {n_gap}; switches within the outer 10 % of the locus: {sum(1 for e in edge if e <= 0.1)} (expected 20 % = {0.2 * len(edge):.0f})')
say('\n=== W twin loci: same feature string in different loci')
fsr = list(csv.DictReader(open(A + '/feature_strings.tsv'), delimiter='\t')); say('  feature_strings columns: ' + ', '.join(fsr[0].keys()))
out.close()
