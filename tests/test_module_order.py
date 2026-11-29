"""tests of the ordered-token engine (code/module_order.py; decisions AR4, AR5) on planted strings and planted loci only:
python -B -P -X utf8 tests/test_module_order.py
 T1 the engine's own self-test (numpy score = traceback score; collapse; POS- copied block order; NEG- same composition in random order;
    NEG- one family inserted independently = degenerate null, not tested; nothing joined across an assembly gap; controls deterministic)
 T2 the controls enter the architecture control table with the per-cell rule, and their thresholds are in the fingerprint
 T3 through the evidence layer: one row architecture_order_recurrence per locus with a status of the vocabulary; the locus made of ONE
    element inserted independently (the AR2 hard negative) is never supported by order
 T4 end to end without a genome sequence: POS- a module order copied six times passes; NEG- the same elements in random order does not"""
import os, sys, tempfile, random
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
import numpy as np
import module_order as MO, arch_planted as AP, arch_evidence as AE, arch_block_homology as B, evidence_status as ES


def main():
    MO.selftest()                                                                                              # T1
    # ---- T2
    REC = MO.control_records(reps=6, quick=True, seed=4); CT = AP.controls_table(REC); rows = [r for r in CT if r['method'] == MO.METHOD]
    assert rows and all(r['structure'] == MO.STRUCTURE and r['method_validation'] in ES.METHOD_VALIDATION and 'weakest_pos_cell_n' in r for r in rows), rows
    al = next(r for r in rows if str(r['size']) == 'all'); assert al['neg_cases'] >= 2 and al['worst_neg_called'] <= al['worst_neg_n'] * ES.MAX_FALSE + 1e-9, al
    NC = [r for r in AP.neg_category_table(REC) if r['method'] == MO.METHOD]; assert {r['neg_case'] for r in NC} == {'NEG-same-composition-random-order', 'NEG-one-family-independent-insertions'}
    assert all(r['called'] == 0 for r in NC if r['neg_case'] == 'NEG-one-family-independent-insertions')       # degenerate null: never a call
    inv = AP.claim_control_inventory(); assert inv[MO.STRUCTURE]['POS'] == ['POS-copied-module-order'] and len(inv[MO.STRUCTURE]['NEG']) == 2
    fp = AP.fingerprint(); old = MO.TH['ALPHA']; MO.TH['ALPHA'] = 0.02
    try: assert AP.fingerprint() != fp
    finally: MO.TH['ALPHA'] = old
    # ---- T3
    rng = random.Random(8); D = tempfile.mkdtemp(prefix='order_evidence_'); loci = []

    def as_arch(loc, lid):
        el = []; pos = 0
        for s, e, fam in loc['runs']:
            if s > pos: el.append(dict(kind='int', bp=s - pos, seq=loc['seq'][pos:s].encode()))
            el.append(dict(kind='run', family='SynSatA', bp=e - s, strand='+', seq=loc['seq'][s:e].encode())); pos = e
        return AP.assemble(el, locus_id=lid)
    for i, loc in enumerate((B.plant_neg_insertions(rng, 10, 0, 3000, AP.MONO), B.plant_pos(rng, 2, 0, 0, 3000, AP.MONO))): loci.append(as_arch(loc, f'SYN_L{i + 1:04d}'))
    AP.write_arch_dir(loci, D); LOC, rows, EDG, PAIRS = AE.evidence_rows(D, CT, [], None, np.random.default_rng(1), None, 'genome FASTA not given')
    S = {r['locus_id']: r for r in rows if r['structure'] == MO.STRUCTURE}
    assert set(S) == {l['locus_id'] for l in LOC} and all(r['evidence_status'] in ES.STATUS and r['status_reason'] and r['method'] == MO.METHOD for r in S.values()), S
    assert S['SYN_L0001']['evidence_status'] in ('NOT_TESTED', 'UNRESOLVED') and S['SYN_L0001']['test_passed'] != 'yes', S['SYN_L0001']      # NEG- one element, independent insertions
    assert S['SYN_L0002']['evidence_status'] == 'NOT_TESTED', S['SYN_L0002']                                                               # too few tokens: never an absence
    assert MO.STRUCTURE in AE.STRUCTURES and 'unit_composition_similarity' in AE.STRUCTURES and 'unit_grammar' not in AE.STRUCTURES
    # ---- T4 (2026-11-29, decision AR4 item "end-to-end order positive"): through write_arch_dir -> features.tsv -> evidence_rows, WITHOUT a genome
    #         sequence: POS- four different elements in the same order, six copies -> the order test runs and passes (status SUPPORTED*, never
    #         above what the control cells allow); NEG- the same elements in random order -> tested, not passed, never an absence
    def order_locus(lid, order):
        sq = {m: bytes(rng.choice(b'ACGT') for _ in range(400)) for m in set(order)}; el = [dict(kind='run', family='SynSatA', bp=1200, strand='+')]
        for m in order: el += [dict(kind='int', bp=400, seq=sq[m], parts=[(0, 400, 'TE', f'SynTE{m + 1}', f'SynTE{m + 1}', '+')]), dict(kind='run', family='SynSatA', bp=1200, strand='+')]
        return AP.assemble(el, locus_id=lid)
    po = [m for _ in range(6) for m in range(4)]; ne = list(po); random.Random(5).shuffle(ne); D4 = tempfile.mkdtemp(prefix='order_e2e_')
    AP.write_arch_dir([order_locus('SYN_L0101', po), order_locus('SYN_L0102', ne)], D4)
    _, rows4, _, _ = AE.evidence_rows(D4, CT, [], None, np.random.default_rng(1), None, 'genome FASTA not given'); S4 = {r['locus_id']: r for r in rows4 if r['structure'] == MO.STRUCTURE}
    p4, n4 = S4['SYN_L0101'], S4['SYN_L0102']
    assert p4['tested'] in (1, '1', True, 'yes') and p4['test_passed'] == 'yes' and p4['evidence_status'] in ('SUPPORTED', 'SUPPORTED_PROVISIONAL') and 'labels=4' in p4['measured'], p4
    assert (p4['evidence_status'] == 'SUPPORTED') == (p4['method_validation'] == 'VALIDATED'), p4
    assert n4['test_passed'] == 'no' and n4['evidence_status'] == 'UNRESOLVED', n4
    print('test_module_order: all assertions passed')


if __name__ == '__main__': main()
