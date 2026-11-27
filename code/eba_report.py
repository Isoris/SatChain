"""eba_report.py (2026-11-22) - builds E_BOUNDARY_AUDIT_2026-11-22.tsv (one row per element family / copy class / check) from the
READ-ONLY audit tables in extras/E_boundary_audit_2026-11-22/RESULTS (eba_audit.py, eba_edge_rule_check.py). Columns: item, genome,
element_family, copy_class, n, old_boundary, new_boundary, sequence_evidence, ambiguity_flag, confidence, note. All provisional
pending the v4.9b catalogue. ambiguity_flag: none / sequence ambiguity (period continuation) / length variant or consensus edge /
definition effect / implementation property / implementation error. usage: python -E -P eba_report.py"""
import csv, collections, numpy as np
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/E_boundary_audit_2026-11-22'; R = f'{OUT}/RESULTS'
rd = lambda f: list(csv.DictReader(open(f'{R}/{f}'), delimiter='\t'))
T = []
def add(item, genome, fam, cls, n, old, new, ev, flag, conf, note=''):
    T.append(dict(item=item, genome=genome, element_family=fam, copy_class=cls, n=n, old_boundary=old, new_boundary=new,
                  sequence_evidence=ev, ambiguity_flag=flag, confidence=conf, note=note))
# item 1
i1 = rd('item1_15bp_copies.tsv'); g = collections.defaultdict(list)
for r in i1: g[(r['v4_element'] or 'no cluster', r['v4_member'], r['prototype_id'], r['v3_element'])].append(r)
for (e4, mem, p, e3), rs in g.items():
    ok = all(r['genome_matches'] == 'True' for r in rs) and all(r['v3_variants'] == r['v4_variants'] for r in rs if e4 == 'Mac_AC_E90')
    add(1, 'Mac', e4, f'member {mem or "-"}; prototype {p or "-"}; v3 {e3 or "-"}', len(rs),
        'v3/prototype: ' + ', '.join(f"{r['start0']}-{r['end']}" for r in rs[:12]) + (' ...' if len(rs) > 12 else ''),
        'v4: identical coordinates', f"{rs[0]['seq_motif_reading']} (motif reading); v4 variants '{rs[0]['v4_variants']}' = v3 '{rs[0]['v3_variants']}'",
        'none' if e4 == 'Mac_AC_E90' else 'definition effect', 'high',
        ('ids, coordinates, sequences and per-copy variants preserved' if ok else 'CHECK') if e4 == 'Mac_AC_E90' else
        '15-bp core fused with a neighbouring short element (intervening (AC)n < 12 bp), so it is a separate interruption/family; not split by v4')
# item 2 + 6 per family
for r in rd('item2_6_families.tsv'):
    n0 = int(r['copies_identity_at_d0']) or 1
    l1 = (sum(int(r[f'lost_{s}{d:+d}']) for s in 'LR' for d in (-1, 1))) / (4 * n0)
    l3 = (sum(int(r[f'lost_{s}{d:+d}']) for s in 'LR' for d in (-3, 3))) / (4 * n0)
    v1 = (sum(int(r[f'varch_{s}{d:+d}']) for s in 'LR' for d in (-1, 1))) / (4 * n0)
    ml = int(r['left_jitter_motif_like']) + int(r['right_jitter_motif_like']); nm = int(r['left_jitter_non_motif']) + int(r['right_jitter_non_motif'])
    ex = (float(r['share_left_edge_exact']) + float(r['share_right_edge_exact'])) / 2
    flag = 'none' if ml + nm == 0 else ('sequence ambiguity (period continuation)' if ml >= nm else 'length variant or consensus edge')
    conf = 'high' if ex >= .8 and l1 <= .15 else 'medium' if ex >= .5 and l1 <= .3 else 'low'
    add('2+6', r['genome'], r['element'], f"all copies (audited {r['copies_audited']} of {r['copies']}; {r['member_clusters']} member clusters)", r['copies_audited'],
        'scanner edge = first period break of the flanking tract (exact for all copies, edge_rule_check)',
        f"reference-implied edge: exact left {r['share_left_edge_exact']} / right {r['share_right_edge_exact']}; mean |jitter| {r['mean_abs_left_jitter_bp']}/{r['mean_abs_right_jitter_bp']} bp",
        f"ref {r['reference']}; ref terminal motif-like bp {r['ref_left_motif_like_bp']}/{r['ref_right_motif_like_bp']}; jitter edges motif-like {ml}, non-motif {nm}; "
        f"several equal placements {r['copies_with_several_equal_placements']}; copies >= 80 % to v4 reference {r['copies_ge80_to_v4_reference']}",
        flag, conf, f'shift: identity lost {l1:.2f} at +-1 bp, {l3:.2f} at +-3 bp; variant call changed {v1:.2f} at +-1 bp')
# item 3 per copy
for r in rd('item3_E1_loci.tsv'):
    sets = '+'.join(k for k, nm_ in (('P', 'prototype67'), ('V4', 'v4_E71'), ('RX', 'regex69'), ('SV', 'survey')) if r[k]) or '-'
    sets = '+'.join(nm_ for k, nm_ in (('P', 'prototype67'), ('V4', 'v4_E71'), ('RX', 'regex69'), ('SV', 'survey84')) if r[k])
    if r['in_junction'] == 'True': cls, flag, note = 'E1 inside the 47-bp recurring junction', 'definition effect', 'junction (> 40 bp) is a module boundary, not an interruption: E1 copy not counted by clustering'
    elif r['in_array_368.9-373.6kb'] != 'True':
        cls = 'outside the array'; flag = 'definition effect'
        note = 'v4 E71 member at 80 % identity, 4 edits from E1 (beyond survey k=2)' if r['V4'] else 'survey 1-2 edits, single copy elsewhere (not in an (AC)n block)'
    elif not r['v4_interruption']: cls, flag, note = 'array edge, outside v4 block', 'implementation error (survey, minor)', 'two overlapping survey hits on ONE internally duplicated 37-bp E1 variant (368,948-368,985): counted twice'
    elif not r['RX']: cls, flag, note = 'E copy, regex miss', 'definition effect', '1 edit (e.g. 370,749 AAATGTGT...) outside the regex pattern'
    else: cls, flag, note = 'E copy, all methods', 'sequence ambiguity (period continuation)' if r['P'] and r['RX'] and r['P'] != r['RX'] else 'none', 'edge bases G/A/AG differ by 1-3 bp between regex and cluster calls'
    add(3, 'Mac', 'Mac_AC_E71 (= E1)', cls, 1, f"prototype {r['P'] or '-'}; regex {r['RX'] or '-'}", f"v4 {r['V4'] or '-'}; survey {r['SV'] or '-'} ({r['SV_edits'] or '-'} edits)",
        f"{r['chrom']}:{r['start0']}-{r['end']}; called by {sets}; edits to E1 {r['genome_edits_best_strand']}", flag, 'high', note)
# item 4 per family x genome
o4 = rd('item4_occurrences.tsv'); g = collections.defaultdict(list)
for r in o4: g[(r['genome'], r['element'], r['group'])].append(r)
for (G, e, grp), rs in sorted(g.items()):
    cont = np.mean([r['left_continued'] == 'True' or r['right_continued'] == 'True' for r in rs]); sl = np.mean([int(r['left_slide_bp']) + int(r['right_slide_bp']) for r in rs])
    add(4, G, e, grp, len(rs), 'E-survey match edges (edlib)', f'edge can slide {sl:.2f} bp on average (both edges)',
        f"terminal motif L {rs[0]['left_terminal'] or 'none'} / R {rs[0]['right_terminal'] or 'none'}; flank continues it in {cont:.2f} of occurrences; "
        f"several equal placements {np.mean([int(r['placements']) > 1 for r in rs]):.2f}; terminal_edit class {np.mean([r['cls'] == 'terminal_edit' for r in rs]):.2f}",
        'sequence ambiguity (period continuation)' if sl >= 1 else 'none', 'medium',
        'control behaves like a continuation family: its own (AAATC)n substrate' if e == 'Gar_AC_E23' and G == 'Gar' else '')
# item 5 + integrity
for f, item in (('item5_separation.tsv', 5), ('A_integrity.tsv', '1/5 integrity'), ('edge_rule_check.tsv', '2 edge rule')):
    for r in rd(f):
        v = r.get('value', r.get('failures'))
        flag = 'none'
        if 'junction groups whose sequence holds' in r['check']: flag = 'definition effect'
        elif 'split families' in r['check']: flag = 'none'
        add(item, r['genome'], '-', r['check'], r.get('n', r.get('copies')), '-', '-', str(v), flag, 'high',
            'expected: v4 splits 45/60 v3 families' if 'split families' in r['check'] else '')
# item 6 summaries
fam = rd('item2_6_families.tsv'); ct = rd('item6_controls.tsv'); mo = rd('item6_module_order.tsv'); alt = rd('item6_alt_decomposition.tsv')
for G in ('Gar', 'Mac'):
    for lo, hi in ((5, 11), (12, 19), (20, 40)):
        f = [r for r in fam if r['genome'] == G and lo <= int(r['ref_bp']) <= hi]; n0 = sum(int(r['copies_identity_at_d0']) for r in f)
        y = {d: sum(int(r[f'lost_{s}{d:+d}']) for r in f for s in 'LR') / (2 * n0) for d in (-5, -3, -2, -1, 1, 2, 3, 5)}
        add(6, G, f'reference {lo}-{hi} bp ({len(f)} families)', 'genomic copies, single-edge shift', n0, 'scanner edges', 'edges shifted -5..+5 bp',
            'identity lost: ' + ', '.join(f'{d:+d}: {v:.2f}' for d, v in y.items()), 'none', 'high')
    for k in ('NEG- random genome', 'NEG- shuffled copy', 'cross-family copy'):
        v = [r for r in ct if r['genome'] == G and r['control'] == k]
        add(6, G, 'controls', k, len(v), 'scanner-length window', 'any shift -5..+5',
            f"false identity at scanner edges {np.mean([r['identity_at_scanner_edges'] == 'True' for r in v]):.3f}, at any shift {np.mean([r['identity_at_any_shift'] == 'True' for r in v]):.3f}", 'none', 'high')
    for k in ('trim motif-like ends', '+1 motif unit both ends'):
        v = [r for r in alt if r['genome'] == G and r['kind'] == k]
        add(6, G, 'alternative decomposition', k, len(v), 'E as called', k, f"kept {np.mean([r['retained'] == 'True' for r in v]):.2f}, relabelled {np.mean([r['relabelled'] == 'True' for r in v]):.3f}", 'sequence ambiguity (period continuation)', 'medium')
    f = [r for r in mo if r['genome'] == G]
    add(6, G, f'CONFIRMED + CANDIDATE blocks ({len(f)})', 'module order, uniform shift of both edges', len(f), 'tokens at d0 (re-labelled)', 'd = -3..+3',
        '; '.join(f"d{d:+d}: identical {np.mean([r[f'order_same_d{d:+d}'] == 'True' for r in f]):.2f}, median tokens kept in order {np.median([float(r[f'order_kept_share_d{d:+d}']) for r in f if r[f'order_kept_share_d{d:+d}']]):.2f}, mean out-of-order tokens {np.mean([int(r[f'order_conflicts_d{d:+d}']) for r in f]):.2f}" for d in (-2, -1, 1, 2)),
        'none', 'medium', 'tokens are lost (copy number) far more often than re-ordered')
    for r in f:
        if r['cls'] == 'CONFIRMED':
            add(6, G, f"block {r['motif']}:{r['block']} (CONFIRMED)", 'module order', r['copies'], f"{r['tokens_stored']} stored tokens", 'd = -1 / +1',
                f"tokens kept in order {r['order_kept_share_d-1']} / {r['order_kept_share_d+1']}; out-of-order tokens {r['order_conflicts_d-1']} / {r['order_conflicts_d+1']}", 'none', 'medium')
with open(f'{OUT}/E_BOUNDARY_AUDIT_2026-11-22.tsv', 'w', newline='\n') as fh:
    fh.write('# E_BOUNDARY_AUDIT_2026-11-22 (READ-ONLY audit of compounds_v4; provisional pending catalogue v4.9b). Gar = C. gariepinus, Mac = C. macrocephalus.\n')
    w = csv.DictWriter(fh, fieldnames=list(T[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(T)
print('rows', len(T), collections.Counter(str(t['item']) for t in T))
