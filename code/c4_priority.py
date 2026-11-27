"""c4_priority.py (2026-11-21, compounds_v4 step 6): report on the priority loci GT15 (Mac E1 array), GT72 (Mac 424-kb module compound),
Gar AG:258 (v4 block AG:242, LG12) and the Mac LG24 AC 11090 / 11091 region (v4 blocks AC:10563-10570, 304-329 kb).
Per locus: v4 blocks, modules and boundaries (de novo vs guided), element order and variants, copy-number range, tract lengths,
calibrated test results, sweep stability (modules per junction-rule setting), genome-wide occurrences of the distinctive queries.
LG24 question (do the neighbouring compounds form one larger structural region?): for every gap between consecutive v4 blocks of the
region: length, sequence, periodicity, pairwise identity with the other gaps (edlib, global, either strand), guided element hits
inside the gap; element composition per block; element-order similarity of adjacent blocks (token alignment score per token, the
scanner's scores; NEG- = the same tokens shuffled, 500 times); and whether the sweep joins the blocks (WIN 8 kb).
Outputs extras/compounds_v4/priority/{priority_loci.tsv, LG24_gaps.tsv, LG24_blocks.tsv, PRIORITY_REPORT.txt}. usage: c4_priority.py"""
import sys, os, collections, random, statistics as st
import edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c4_common as C
S = C.scanner(); rng = random.Random(24); OUT = f'{C.C4}/priority'; os.makedirs(OUT, exist_ok=True)
rd = lambda p: C.io.rows(p) if os.path.exists(p) else []
cat = rd(f'{C.C4}/catalogue/catalogue_all.tsv') if False else []
# catalogue_all.tsv has a '#' header block
p = f'{C.C4}/catalogue/catalogue_all.tsv'
if os.path.exists(p):
    L = [l.rstrip('\n').split('\t') for l in open(p, encoding='utf-8') if not l.startswith('#')]; cat = [dict(zip(L[0], x)) for x in L[1:]]
gb, gs, gt, ge, gg = (rd(f'{C.C4}/guided/{n}.tsv') for n in ('boundaries', 'summary', 'tracts', 'elements', 'genome'))
occ = rd(f'{C.C4}/guided/occurrences.tsv'); sw = rd(f'{C.C4}/sweep/priority.tsv')
TXT = []; ROWS = []
for name, G, motif, ch, lo, hi, role in C.PRIORITY:
    rows = [r for r in cat if r['genome'] == G and r['motif'] == motif and r['chrom'] == ch and int(r['end']) > lo and int(r['start0']) < hi]
    TXT.append(f'== {name} ({G} ({motif})n, {ch}:{lo:,}-{hi:,}; {role})')
    for r in rows:
        TXT.append(f"  block {r['block']} {int(r['start0']):,}-{int(r['end']):,} ({r['length_bp']} bp): {r['modules']} modules ({r['module_source']}); boundaries {r['module_boundaries'] or '-'}; module bp {r['module_lengths_bp']}")
        TXT.append(f"    elements {r['elements_v4']}")
        TXT.append(f"    order {r['element_order'][:400]}")
        TXT.append(f"    copy number per module {r['copy_number_range_per_element_across_modules']}; tracts (units, min-median-max) {r['tract_length_units_min_median_max']}")
        TXT.append(f"    tests: order {r['order_test']} P {r['P_order']} q_cal {r['q_order_calibrated']}; variant {r['variant_test']} P {r['P_variant']} q_cal {r['q_variant_calibrated']}; stability {r['stability_score']}; guided recall/precision {r['guided_boundary_recall']}/{r['guided_boundary_precision']}, element recall {r['guided_element_recall']} -> {r['class']} ({r['reasons']})")
        ROWS.append([name] + [r[k] for k in ('genome', 'motif', 'block', 'chrom', 'start0', 'end', 'modules', 'module_source', 'module_boundaries', 'module_lengths_bp', 'elements_v4', 'element_order', 'copy_number_range_per_element_across_modules', 'tract_length_units_min_median_max', 'P_order', 'q_order_calibrated', 'P_variant', 'q_variant_calibrated', 'stability_score', 'guided_boundary_recall', 'guided_boundary_precision', 'class', 'reasons')])
    g = [x for x in gs if x['locus'] == name]
    for x in g: TXT.append(f"  guided ({x['boundary_source']}): de novo boundaries {x['de_novo_boundaries']}, guided {x['guided_boundaries']}, recall {x['boundary_recall']}, precision {x['boundary_precision']}; NEG- shuffled boundary hits {x['NEG_shuffled_boundary_hits_mean3']}; element copies {x['found_by_guided']}/{x['de_novo_element_copies']} found, guided-only hits {x['guided_only_element_hits']}")
    dis = [x for x in gb if x['locus'] == name and x['result'] != 'agree']
    for x in [x for x in dis if x['side'] == 'de novo']: TXT.append(f"    boundary de novo at {int(x['position']):,}: {x['result']} (nearest {x['distance_to_other_method_bp']} bp)")
    go = [x for x in dis if x['side'] != 'de novo']
    if go: TXT.append(f"    guided-only boundary hits: {len(go)} (first: " + ', '.join(f"{int(x['position']):,}" for x in go[:8]) + (' ...' if len(go) > 8 else '') + ')')
    tr = [float(x['motif_units']) for x in gt if x['locus'] == name and float(x['gap_bp']) > 0]
    if tr: TXT.append(f"  guided tracts between consecutive hits: {len(tr)}, motif units min {min(tr):.0f} / median {st.median(tr):.0f} / max {max(tr):.0f}")
    for x in [x for x in ge if x['locus'] == name]: TXT.append(f"    element {x['element_v4']} {x['reference'][:160]} (k {x['edit_budget']}): de novo {x['de_novo_copies']}, guided {x['guided_hits_all']}, recall {x['recall']}, guided-only {x['guided_only_hits']} (in blocks {x['guided_only_in_blocks']}); NEG- shuffled {x['NEG_shuffled_hits_mean3']}")
    for x in [x for x in gg if x['locus'] == name]: TXT.append(f"    genome-wide {x['query']} ({x['set']}): {x['genome_hits']} hits, {x['in_locus']} in locus, {x['same_chrom_within_1Mb']} within 1 Mb, {x['elsewhere']} elsewhere on {x['chromosomes']} chromosomes")
    s_ = [x for x in sw if x['locus'] == name]
    if s_: TXT.append('  sweep (most modules in one block): ' + '; '.join(f"{x['setting']} {x['max_modules']}" for x in s_))
    TXT.append('')

# ---- LG24 ----
name, G, motif, ch, lo, hi, role = C.PRIORITY[3]
T = C.load(G, C.C4); fa = C.io.Fasta(C.FASTA.format(G=G))
bl = sorted(C.blocks_in(T, motif, ch, lo, hi), key=lambda r: int(r['start0'])); bl = [b for b in bl if int(b['length_bp']) >= 250]
gaps = [(a, b, int(a['end']), int(b['start0'])) for a, b in zip(bl, bl[1:])]
gseq = [fa.get(ch, x, y).upper() for _, _, x, y in gaps]
def ident(a, b):
    if not a or not b: return 0.0
    best = 0
    for q in (b, C.sq.rc(b)): best = max(best, 100 * (1 - edlib.align(a, q, mode='NW')['editDistance'] / max(len(a), len(b))))
    return round(best, 1)
GR = []
for k, ((a, b, x, y), q) in enumerate(zip(gaps, gseq)):
    ids = [ident(q, r) for j, r in enumerate(gseq) if j != k]
    hits = [o for o in occ if o['locus'] == name and int(o['start0']) >= x - 5 and int(o['end']) <= y + 5]
    GR.append((a['block'], b['block'], x, y, y - x, round(S['periodicity'](q), 2) if len(q) > 13 else '', max(ids) if ids else '', ';'.join(f"{o['query'].split('_')[-1]}@{o['start0']}" for o in hits), q))
C.io.write_table(f'{OUT}/LG24_gaps.tsv', GR, C.TAB.join(['block_before', 'block_after', 'gap_start0', 'gap_end', 'gap_bp', 'periodicity', 'best_identity_to_another_gap_pct', 'guided_hits_in_gap', 'sequence']))
cop = collections.defaultdict(list)
for r in T['element_copies']:
    if r['motif'] == motif and r['chrom'] == ch: cop[r['block']].append(r)
def toks(b):
    cs = sorted(cop.get(b['block'], []), key=lambda r: int(r['start0'])); out = []
    for r in cs:
        e = r['element'].split('_')[-1]
        if not out or out[-1] != e: out.append(e)
    return out
BR = []
for k, b in enumerate(bl):
    tk = toks(b); comp = collections.Counter(r['element'].split('_')[-1] for r in cop.get(b['block'], []))
    row = [b['block'], b['start0'], b['end'], b['length_bp'], b['modules'], len(tk), '; '.join(f'{e}:{n}' for e, n in comp.most_common(6))]
    if k + 1 < len(bl):
        t2 = toks(bl[k + 1])
        if tk and t2:
            sc = S['nw'](tk, t2) / ((len(tk) + len(t2)) / 2); null = []
            for _ in range(500):
                a_ = rng.sample(tk, len(tk)); b_ = rng.sample(t2, len(t2)); null.append(S['nw'](a_, b_) / ((len(tk) + len(t2)) / 2))
            P = (1 + sum(v >= sc for v in null)) / 501; row += [bl[k + 1]['block'], round(sc, 3), round(st.median(null), 3), round(P, 4)]
        else: row += [bl[k + 1]['block'], '', '', '']
    else: row += ['', '', '', '']
    BR.append(row)
C.io.write_table(f'{OUT}/LG24_blocks.tsv', BR, C.TAB.join(['block', 'start0', 'end', 'length_bp', 'modules', 'tokens', 'element_composition_top6', 'next_block', 'order_score_vs_next_per_token', 'NEG_shuffled_median', 'P_order_similarity']))
TXT.append('== LG24 region: one larger structural region?')
for g in GR: TXT.append(f'  gap {g[0]}->{g[1]} {g[2]:,}-{g[3]:,} ({g[4]} bp), periodicity {g[5]}, best identity to another gap {g[6]} %, guided hits {g[7] or "-"}')
for b in BR: TXT.append(f'  block {b[0]} {int(b[1]):,}-{int(b[2]):,} ({b[3]} bp, {b[4]} modules, {b[5]} tokens): {b[6]}; order vs next {b[7]}: {b[8]} (NEG- {b[9]}, P {b[10]})')
sw24 = {x['setting']: x for x in sw if x['locus'] == name}
for k in ('reference', 'WIN 8 kb', 'long + wide', 'loose corner'):
    if k in sw24: TXT.append(f"  sweep {k}: {sw24[k]['blocks_and_modules']}")
open(f'{OUT}/PRIORITY_REPORT.txt', 'w', encoding='utf-8').write('compounds_v4 priority loci (2026-11-21; code/c4_priority.py). Architecture only; no mechanism inferred.\n\n' + '\n'.join(TXT) + '\n')
C.io.write_table(f'{OUT}/priority_loci.tsv', ROWS, C.TAB.join(['locus', 'genome', 'motif', 'block', 'chrom', 'start0', 'end', 'modules', 'module_source', 'module_boundaries', 'module_lengths_bp', 'elements_v4', 'element_order', 'copy_number_range', 'tract_units', 'P_order', 'q_order_cal', 'P_variant', 'q_variant_cal', 'stability', 'guided_recall', 'guided_precision', 'class', 'reasons']))
print('\n'.join(TXT))
