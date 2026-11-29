"""HOR calls against the E layers (decision HOR5), planted relations only:   python -B -P -X utf8 tests/test_hor_e_reconcile.py
The three examples of the decision and their negatives, on hor_e_reconcile.relate() and through the command line:
 POS-1 (CA)n-E1 repeated many times, slot test fails, HOR unit = 2 x module period   -> same_structure_as, E_MODULE_EXPLAINED, not counted
 POS-2 (CA)n-E1 alternating with (CA)n-E2, slot test passes                          -> higher_order_of, candidate, counted only when SUPPORTED
 POS-3 a 30-bp monomer family with A-B order, no E feature                            -> none, NO_E_OVERLAP
 POS-4 a simple (CA)n harmonic: the exact tracts cover the span, slot test fails      -> contained_in, E_MODULE_EXPLAINED
 NEG-5 an E element on 30 % of the span                                               -> overlaps: a coordinate overlap is not equivalence
 NEG-6 full E cover, slot test not testable, unrelated period, two elements           -> unresolved_relation, not counted
 NEG-7 full E cover of ONE module but the slot test passes                            -> overlaps (not explained by the module), counted when SUPPORTED
A tier-S call is held by the HOR stage (SUPPORTED_PROVISIONAL), so it is never counted here whatever the relation."""
import csv, os, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.abspath(os.path.join(HERE, '..', 'code')); sys.path.insert(0, CODE)
import hor_e_reconcile as R


def call(rid, a, b, order, unit, copy, slot, st='SUPPORTED_PROVISIONAL', chrom='c'):
    return dict(run_id=rid, chrom=chrom, call_start0=str(a), call_end=str(b), hor_order=str(order), unit_bp_genomic_median=str(unit), median_copy_bp=str(copy), slot_evidence=slot, evidence_status=st,
                decision_label='SUPPORTED' if st == 'SUPPORTED' else 'CANDIDATE', promotion_hold='tier_S_report_only' if copy < 60 and st != 'SUPPORTED' else '', array_type='satellite', unit_bp_agree='yes', call_scope='run')


def modules(a, b, period, names, motif='CA', tract=0.6, layer_module=True, chrom='c'):
    """E features of a compound stretch a..b: one module per `period` bp, each = an exact motif tract (share `tract` of the module) + one E element (names in turn)"""
    F = []; i = 0; s = a
    while s + period <= b:
        t = int(period * tract); nm = names[i % len(names)]
        F.append(dict(layer='motif_tract', start0=s, end=s + t, feature_id=f'T{s}', motif=motif, name='', module_period_bp='', chrom=chrom))
        F.append(dict(layer='E_element', start0=s + t, end=s + period, feature_id=f'{nm}|{chrom}:{s + t}', motif=motif, name=nm, module_period_bp='', chrom=chrom))
        s += period; i += 1
    F.append(dict(layer='compound_block', start0=a, end=s, feature_id=f'B{a}', motif=motif, name='', module_period_bp='', chrom=chrom))
    if layer_module: F.append(dict(layer='compound_module', start0=a, end=s, feature_id=f'M{a}', motif=motif, name='', module_period_bp=str(period), chrom=chrom))
    return F


def main():
    assert R.multiple_of(96, 48) == 2 and R.multiple_of(97, 48) == 2 and R.multiple_of(110, 48) == 0 and R.multiple_of(48, 48) == 1 and R.multiple_of(0, 48) == 0
    assert R.union_bp([(0, 10), (5, 20), (30, 40)]) == 30 and R.unit_tier(30) == 'S' and R.unit_tier(212) == 'M'
    C = {}; F = {}
    C[1] = call('H1', 1000, 5800, 2, 96, 48, 'fails'); F[1] = modules(1000, 5800, 48, ['E1'])                                   # POS-1 the module repeated
    C[2] = call('H2', 10000, 14800, 2, 96, 48, 'passes', st='SUPPORTED'); F[2] = modules(10000, 14800, 48, ['E1', 'E2'])          # POS-2 E1 / E2 alternation, written SUPPORTED to see the count
    C[3] = call('H3', 20000, 23000, 2, 60, 30, 'passes'); F[3] = []                                                             # POS-3 no E feature
    C[4] = call('H4', 30000, 31200, 3, 78, 26, 'fails'); F[4] = [dict(layer='motif_tract', start0=30000, end=31150, feature_id='T30000', motif='CA', name='', module_period_bp='', chrom='c')]   # POS-4 primitive harmonic
    C[5] = call('H5', 40000, 44000, 2, 300, 150, 'passes', st='SUPPORTED'); F[5] = modules(40000, 41200, 48, ['E1'])              # NEG-5 E on 30 % of the span
    C[6] = call('H6', 50000, 54800, 5, 265, 53, 'not_testable'); F[6] = modules(50000, 54800, 48, ['E1', 'E2'])                    # NEG-6 nothing decides
    C[7] = call('H7', 60000, 64800, 2, 96, 48, 'passes', st='SUPPORTED'); F[7] = modules(60000, 64800, 48, ['E1'])                 # NEG-7 one module, differentiated slots
    X = {k: R.relate(C[k], F[k]) for k in C}
    want = {1: ('same_structure_as', 'E_MODULE_EXPLAINED', 'no'), 2: ('higher_order_of', 'HIGHER_ORDER_OF_E_MODULES_CANDIDATE', 'yes'), 3: ('none', 'NO_E_OVERLAP', 'no'), 4: ('contained_in', 'E_MODULE_EXPLAINED', 'no'),
            5: ('overlaps', 'OVERLAP_NOT_EQUIVALENT', 'yes'), 6: ('unresolved_relation', 'UNRESOLVED_RELATION', 'no'), 7: ('overlaps', 'OVERLAP_NOT_EQUIVALENT', 'yes')}
    for k, w in want.items(): assert (X[k]['relation'], X[k]['e_reconciliation'], X[k]['counted_as_independent_structure']) == w, (k, X[k])
    assert X[1]['period_relation'] == 'hor_unit_is_2x_module_period_48bp' and X[1]['E_elements_distinct'] == 1 and X[1]['E_cover_share'] == 1.0 and X[1]['unit_tier'] == 'S' and X[1]['E_elements_per_hor_unit'] == 2.0
    assert X[2]['E_elements_distinct'] == 2 and X[2]['link_type'] == 'higher_order_of' and X[2]['linked_E_ids'].startswith('T10000') and '... ' in X[2]['linked_E_ids']
    assert X[4]['motif_tract_share'] > 0.9 and X[4]['period_relation'] == 'hor_unit_is_39x_primitive_motif_CA' and 0.29 < X[5]['E_cover_share'] < 0.31
    # the same call explained by the module is not counted even when its status were SUPPORTED; a held tier-S call is never counted
    assert R.relate(dict(C[1], evidence_status='SUPPORTED'), F[1])['counted_as_independent_structure'] == 'no' and R.relate(dict(C[2], evidence_status='SUPPORTED_PROVISIONAL'), F[2])['counted_as_independent_structure'] == 'no'
    assert R.relate(C[1], [f for f in F[1] if f['layer'] != 'compound_module'])['relation'] == 'unresolved_relation'           # without a tested module period nothing names the structure (tracts cover 58 %, below the tract limit)
    assert R.relate(dict(C[1], slot_evidence='not_testable'), F[1])['relation'] == 'unresolved_relation'                         # an untested slot pattern explains nothing
    # ---- command line on a planted feature table (with layers that must be ignored)
    T = tempfile.mkdtemp(prefix='hor_e_test_'); pc = os.path.join(T, 'hor_calls_T.tsv'); pl = os.path.join(T, 'feature_layers_T.tsv')
    cols = list(C[1])
    with open(pc, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(C[k] for k in sorted(C)); w.writerow(dict(C[1], run_id='H0', hor_order='', call_start0='', call_end=''))
    FC = ['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'layer', 'feature_id', 'bp', 'strand', 'feature_class', 'library', 'library_id', 'evidence_label', 'evidence_label_overlap', 'status', 'motif', 'unit_bp',
          'size_bin_legacy_v49', 'size_bin_design', 'source', 'source_row', 'detail']
    with open(pl, 'w', newline='', encoding='utf-8') as fh:
        fh.write('\t'.join(FC) + '\n')
        def row(layer, c, s, e, fid, motif='', detail=''): fh.write('\t'.join(str(dict(genome='T', chrom=c, start0=s, end=e, layer=layer, feature_id=fid, bp=e - s, motif=motif, detail=detail).get(k, '')) for k in FC) + '\n')
        for k in sorted(F):
            for f in F[k]: row(f['layer'], 'c', f['start0'], f['end'], f['feature_id'], f['motif'], ';'.join(x for x in (f"scan_name={f['name']}" if f['name'] else '', f"module_period_bp={f['module_period_bp']}" if f['module_period_bp'] else '') if x))
        row('monomer_run', 'c', 1000, 5800, 'RUN1'); row('gap', 'c', 3000, 3000, 'GAP1'); row('E_element', 'other', 1000, 5800, 'E9|other:1000', 'CA', 'scan_name=E9')      # ignored: other layers, other chromosome
    r = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(CODE, 'hor_e_reconcile.py'), '--genome', 'T', '--calls', pc, '--layers', pl, '--dest', T], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    out = {x['run_id']: x for x in csv.DictReader(open(os.path.join(T, 'hor_e_reconcile_T.tsv')), delimiter='\t')}
    assert sorted(out) == [f'H{k}' for k in range(1, 8)] and all((out[f'H{k}']['relation'], out[f'H{k}']['e_reconciliation'], out[f'H{k}']['counted_as_independent_structure']) == w for k, w in want.items()), out
    cnt = list(csv.DictReader(open(os.path.join(T, 'hor_e_counts_T.tsv')), delimiter='\t'))
    assert sum(int(x['calls']) for x in cnt) == 7 and sum(int(x['calls']) for x in cnt if x['counted_as_independent_structure'] == 'yes') == 3
    r = subprocess.run([sys.executable, '-B', '-P', '-X', 'utf8', os.path.join(CODE, 'hor_e_reconcile.py'), '--genome', 'T', '--calls', pc, '--layers', pl + '.absent', '--dest', T], capture_output=True, text=True)
    assert r.returncode != 0 and 'stage rejoin must run' in r.stderr                                                                   # an absent E table is an error, never 'no E overlap'
    print('test_hor_e_reconcile: all assertions passed; work dir', T)


if __name__ == '__main__': main()
