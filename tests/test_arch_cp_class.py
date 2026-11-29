"""unit tests of arch_cp_class.assess on planted loci (no pipeline data, no genome): python -B -P -X utf8 tests/test_arch_cp_class.py
Cases: a copied composite unit -> P (status follows the method validation); the same element inserted independently -> not P, flag
same_element_not_same_unit; a continuous array with short unrelated interruptions -> C; a sparse locus -> other; three copied
units -> not P, flag P_candidate (below the validated domain of decision AR1); a gene array -> gene array; a composite-periodic
part inside a longer array -> mixed; an assembly gap that removes pairs -> uncertain; controls of other thresholds are refused."""
import os, random, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
import arch_block_homology as B, arch_cp_class as CP


def obj(loc, src=''): loc = dict(loc); loc['start0'] = 0; loc['end'] = len(loc['seq']); loc['source_class'] = src; return loc


def main():
    rng = random.Random(11)
    # ---- POS: 8 copied units, long spacer so that occupancy is low: P by evidence, never by occupancy
    loc = obj(B.plant_pos(rng, 8, 5, 10, 6000, 200))
    cls, flag, r = CP.assess(loc); assert cls == 'P' and r['claim_status'] == 'SUPPORTED_PROVISIONAL' and r['P_cov'] > 0.8 and r['O'] < 0.5 and flag == '', (cls, flag, r)
    cls, flag, r = CP.assess(loc, validation='VALIDATED'); assert cls == 'P' and r['claim_status'] == 'SUPPORTED'
    cls, flag, r = CP.assess(loc, validation='FAILED_VALIDATION'); assert cls == 'P' and r['claim_status'] == 'SUPPORTED_PROVISIONAL'
    # ---- NEG (AR2): independent insertions of one element: not P; the flag says why
    loc = obj(B.plant_neg_insertions(rng, 8, 0, 6000, 200))
    cls, flag, r = CP.assess(loc, validation='VALIDATED', power=lambda rec: 0.95)
    assert cls != 'P' and 'same_element_not_same_unit' in flag and r['claim_status'] == 'NOT_DETECTED_WITH_VALIDATED_POWER', (cls, flag, r['claim_status'])
    cls, flag, r = CP.assess(loc, validation='VALIDATED', power=lambda rec: 0.50); assert r['claim_status'] == 'UNRESOLVED'       # no power in the cell: never absence
    # ---- continuous array: long blocks, short unrelated interruptions -> C
    mono = B.rseq(rng, 200); parts = [('sat', ''.join(B.array(rng, mono, 150)))]
    for _ in range(5): parts += [('int', B.rseq(rng, rng.randint(100, 400))), ('sat', ''.join(B.array(rng, mono, 150)))]
    cls, flag, r = CP.assess(obj(B.build(parts, 200))); assert cls == 'C' and r['O'] > 0.9 and not r['claim_passed'], (cls, r['O'])
    # ---- sparse locus: short blocks, long unrelated spacers -> other
    parts = [('sat', ''.join(B.array(rng, mono, 4)))]
    for _ in range(5): parts += [('int', B.rseq(rng, 9000)), ('sat', ''.join(B.array(rng, mono, 4)))]
    cls, flag, r = CP.assess(obj(B.build(parts, 200))); assert cls == 'other' and r['O'] < 0.3, (cls, r['O'])
    # ---- three copied units: below the validated domain -> not P, P_candidate, NOT_TESTED
    cls, flag, r = CP.assess(obj(B.plant_pos(rng, 3, 0, 0, 6000, 200))); assert cls != 'P' and flag == 'P_candidate' and r['claim_status'] == 'NOT_TESTED', (cls, flag, r['claim_status'])
    # ---- gene array keeps out of the satellite classes whatever its structure
    cls, flag, r = CP.assess(obj(B.plant_pos(rng, 8, 0, 0, 3000, 200), 'G')); assert cls == 'gene array'
    # ---- a composite-periodic part (5 units) at the start of a long continuous array -> mixed (claim passed, coverage below P_COV)
    loc = B.plant_pos(rng, 5, 0, 0, 3000, 200); tail = ''.join(B.array(rng, loc['seq'][:200], 400)); n = len(loc['seq'])
    loc['seq'] += B.rseq(rng, 20000) + tail; loc['runs'].append((n + 20000, n + 20000 + len(tail), 'OtherSat'))
    cls, flag, r = CP.assess(obj(loc)); assert cls == 'mixed' and r['claim_passed'] and r['P_cov'] < 0.5, (cls, r['P_cov'])
    # ---- gaps that remove the pairs of a locus with >= 4 units -> uncertain (the gap prevents the decision)
    loc = B.plant_pos(rng, 5, 0, 0, 3000, 200); U, _ = B.units_of(loc, B.TH); loc['gaps'] = [(u['blk_end'] + 100, u['blk_end'] + 300) for u in U[1::2]]
    cls, flag, r = CP.assess(obj(loc)); assert cls == 'uncertain' and r['claim_status'] == 'NOT_TESTED' and r['n_units'] == 5, (cls, r['claim_status'], r['n_adjacent_pairs'])
    # ---- controls made with other thresholds are not the controls of this run
    d = tempfile.mkdtemp(); open(os.path.join(d, 'abh_controls.tsv'), 'w').write('kind\tcategory\tunits\tmonomer_bp\tspacer_bp\tdivergence_pct\tunit_jitter_pct\tcalled\tn\trate\nPOS\tPOS-copied-unit\t4\t200\t500\t0\t0\t10\t10\t1.000\nPOS\tPOS-copied-unit\t4\t200\t500\t10\t20\t7\t10\t0.700\n')
    open(os.path.join(d, 'abh_validation.txt'), 'w').write("method ABH_v1\nthresholds {'other': 1}\nvalidation VALIDATED\n"); v, p, why = CP.load_power(d); assert v == 'PROVISIONAL' and p is None and 'other thresholds' in why
    open(os.path.join(d, 'abh_validation.txt'), 'w').write(f"method ABH_v1\nthresholds {B.TH}\nvalidation VALIDATED\n"); v, p, why = CP.load_power(d)
    assert v == 'VALIDATED' and p(dict(n_units=4, monomer_bp=200, int_bp_median=600)) == 0.7                                 # the weakest cell of the size class
    assert CP.load_power(tempfile.mkdtemp())[0] == 'PROVISIONAL'
    # ---- 2026-11-29: the status of the claim comes from the evidence layer when its row is given; a disagreement is never hidden
    rngE = random.Random(21); locE = B.plant_pos(rngE, 8, 5, 10, 3000, 200); locE.update(start0=0, end=len(locE['seq']), source_class='P')
    c1, f1, r1 = CP.assess(locE, 'PROVISIONAL', None, evidence=dict(tested='yes', test_passed='yes', evidence_status='SUPPORTED', method_validation='VALIDATED'))
    assert r1['claim_status'] == 'SUPPORTED' and r1['method_validation'] == 'VALIDATED' and r1['claim_status_source'] == 'evidence layer' and 'disagrees_with_evidence_layer' not in f1, (c1, f1, r1['claim_status'])
    c2, f2, r2 = CP.assess(locE, 'VALIDATED', None, evidence=dict(tested='yes', test_passed='no', evidence_status='UNRESOLVED', method_validation='VALIDATED'))
    assert r2['claim_status'] == 'UNRESOLVED' and 'disagrees_with_evidence_layer' in f2 and c2 != 'P', (c2, f2)
    c3, f3, r3 = CP.assess(locE, 'VALIDATED', None); assert r3['claim_status_source'] == 'controls given to this script' and r3['claim_status'] == 'SUPPORTED'
    print('test_arch_cp_class: all assertions passed')


if __name__ == '__main__': main()
