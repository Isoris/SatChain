"""unit tests of arch_block_homology.py and evidence_status.method_validation_strict on planted loci (no pipeline data):
python -B -P -X utf8 tests/test_arch_block_homology.py
Cases: junction phase read from a window; a copied composite unit (every test passes, claim passed); the same element inserted
independently (sequence matches, junction phases do not: claim not passed) -- the hard negative of decision AR2; truncated
copies (extent differs); unrelated spacers; fewer than four units (NOT_TESTED, observations kept); an assembly gap inside a unit
(that pair is not testable, nothing is bridged); the per-category validation rule of decision AR1; a small control grid."""
import os, random, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
import arch_block_homology as B, evidence_status as ES


def main():
    rng = random.Random(3); T = B.TH
    # ---- phase of a junction window
    mono = B.rseq(rng, 200); arr = mono * 6
    for cut in (400, 437, 599, 801):
        assert B.phase(arr[cut - 40:cut], mono * 3, 200, 'left', T) == cut % 200 and B.phase(arr[cut:cut + 40], mono * 3, 200, 'right', T) == cut % 200
    assert B.phase(B.rseq(rng, 40), mono * 3, 200, 'left', T) is None and B.phase('ACGT', mono * 3, 200, 'left', T) is None
    assert B.circ(199, 0, 200) == 1 and B.circ(5, 195, 200) == 10

    # ---- POS: a copied composite unit, 6 units, 5 % divergence, 10 % jitter
    loc = B.plant_pos(rng, 6, 5, 10, 3000, 200); rows, rec = B.measure(loc); t, claim = B.tests(rec)
    assert rec['n_units'] == 6 and rec['n_adjacent_pairs'] == 5 and rec['pairs_same_interruption_extent'] == 5 and rec['pairs_shared_junction_phase'] == 5, rec
    assert rec['P_junction_phase'] < 1e-6 and t['ABH1']['passed'] and t['ABH2']['passed'] and claim['passed'] and claim['tested'], (rec, t)
    assert all(r['orientation'] == '+' for r in rows if r['lag'] == 1) and t['ORI']['tested'] and t['ORI']['passed'] and rec['lag2_same_extent'] == rec['lag2_pairs'] == 4
    assert t['PGS']['tested']                                                                  # period test of AR3 is computed beside the rule

    # ---- NEG (AR2 hard negative): the same element inserted 6 times independently: sequences match, junction phases do not
    loc = B.plant_neg_insertions(rng, 6, 0, 3000, 200); rows, rec = B.measure(loc); t, claim = B.tests(rec)
    assert rec['pairs_same_interruption_extent'] == rec['n_adjacent_pairs'] == 5 and t['ABH1']['passed'], rec     # the sequence layer alone WOULD call it
    assert rec['pairs_shared_junction_phase'] <= 1 and not t['ABH2']['passed'] and not claim['passed'] and claim['tested'], rec
    # ---- NEG: regular spacing, unrelated phase
    loc = B.plant_neg_insertions(rng, 8, 5, 3000, 200, regular=True); _, rec = B.measure(loc); t, claim = B.tests(rec); assert not claim['passed'], rec
    # ---- NEG: truncated copies on random strands: extents differ
    loc = B.plant_neg_insertions(rng, 8, 0, 3000, 200, truncated=True); _, rec = B.measure(loc); t, claim = B.tests(rec)
    assert rec['pairs_same_interruption_extent'] < rec['n_adjacent_pairs'] and not claim['passed'], rec
    # ---- NEG: unrelated spacers at regular units: junction phases coincide (same construction as POS) but no sequence homology
    loc = B.plant_neg_unrelated(rng, 6, 10, 3000, 200); _, rec = B.measure(loc); t, claim = B.tests(rec)
    assert rec['pairs_matching_interruption_sequence'] == 0 and not t['ABH1']['passed'] and not claim['passed'], rec

    # ---- domain (AR1): three units are NOT_TESTED, their observations stay
    loc = B.plant_pos(rng, 3, 0, 0, 1000, 200); rows, rec = B.measure(loc); t, claim = B.tests(rec)
    assert rec['n_units'] == 3 and rec['pairs_same_interruption_extent'] == 2 and not claim['tested'] and not claim['passed'] and 'validated domain' in claim['reason']
    assert ES.status(claim['tested'], claim['passed'], 'VALIDATED') == 'NOT_TESTED'

    # ---- assembly gap inside one unit: its pairs are not testable; nothing is joined across it
    loc = B.plant_pos(rng, 7, 0, 0, 2000, 200); U, _ = B.units_of(loc, T); g = U[3]; loc['gaps'] = [(g['blk_end'] + 500, g['blk_end'] + 700)]
    rows, rec = B.measure(loc); adj = {r['unit_i']: r['testable'] for r in rows if r['lag'] == 1}
    assert adj[2] == 0 and adj[3] == 0 and adj[0] == 1 and adj[4] == 1 and rec['n_adjacent_pairs'] == 4, adj
    assert all(not r['testable'] for r in rows if r['lag'] == 2 and r['unit_i'] in (1, 2, 3))

    # ---- AR1: every POS- cell and every NEG- category must pass on its own
    v, bad = ES.method_validation_strict({'a': (19, 20), 'b': (17, 20)}, {'n1': (0, 100), 'n2': (5, 100)}); assert v == 'VALIDATED' and not bad
    v, bad = ES.method_validation_strict({'a': (20, 20), 'b': (15, 20)}, {'n1': (0, 100)}); assert v == 'FAILED_VALIDATION' and len(bad) == 1 and bad[0].startswith('POS b')
    v, bad = ES.method_validation_strict({'a': (20, 20)}, {'n1': (0, 100), 'n2': (9, 100)}); assert v == 'FAILED_VALIDATION' and bad[0].startswith('n2')   # pooled 4.5 % would have passed
    assert ES.method_validation(20, 20, 9, 200) == 'VALIDATED'                                  # the pooled helper is unchanged
    assert ES.method_validation_strict({}, {'n': (0, 1)})[0] == 'PROVISIONAL' and ES.method_validation_strict({'a': (1, 1)}, {'n': (0, 0)})[0] == 'PROVISIONAL'

    # ---- a small control grid end to end (2 reps per cell: wiring, not a validation)
    pos, neg, val, failing = B.run_controls(reps=2, grid=dict(units=(4, 6), div=(0, 10), jit=(0, 20), spacer=(500,), mono=(200,)))
    assert len(pos) == 8 and len(neg) == 8 and val in ES.METHOD_VALIDATION and isinstance(failing, list)
    assert B.run_controls(reps=1, grid=dict(units=(4,), div=(0,), jit=(0,), spacer=(500,), mono=(200,)))[0] == B.run_controls(reps=1, grid=dict(units=(4,), div=(0,), jit=(0,), spacer=(500,), mono=(200,)))[0]
    # ---- monomer length unknown: the junction test is not tested (never a negative)
    loc = B.plant_pos(rng, 6, 0, 0, 2000, 200); loc['monomer_bp'] = 1; _, rec = B.measure(loc); t, claim = B.tests(rec)
    assert not t['ABH2']['tested'] and not claim['tested'] and 'monomer length' in t['ABH2']['reason']

    # ---- through the evidence layer: a synthetic architecture folder + the planted sequence -> three structures with a status each
    import tempfile, numpy as np
    import arch_planted as AP, arch_evidence as AE
    D = tempfile.mkdtemp(prefix='abh_evidence_'); loci = []

    def as_arch(loc, lid):
        """a planted locus of arch_block_homology (satellite sequence present, phase continuous) in the form arch_planted writes to disk"""
        el = []; pos = 0
        for s, e, fam in loc['runs']:
            if s > pos: el.append(dict(kind='int', bp=s - pos, seq=loc['seq'][pos:s].encode()))
            el.append(dict(kind='run', family='SynSatA', bp=e - s, strand='+', seq=loc['seq'][s:e].encode())); pos = e
        return AP.assemble(el, locus_id=lid)
    for i, loc in enumerate((B.plant_pos(rng, 8, 5, 10, 3000, AP.MONO), B.plant_neg_unrelated(rng, 8, 10, 3000, AP.MONO), B.plant_pos(rng, 2, 0, 0, 3000, AP.MONO), B.plant_neg_insertions(rng, 8, 0, 3000, AP.MONO))):
        loci.append(as_arch(loc, f'SYN_L{i + 1:04d}'))
    AP.write_arch_dir(loci, D); byid = {l['locus_id']: l for l in loci}

    class G:                                                              # the planted loci share coordinates: serve the sequence of the locus being measured
        def __call__(self, chrom, a, b): l = byid[self.cur]; return l['seq'][a - l['lo']: b - l['lo']]
    g = G(); orig = B.locus_from_features
    def lff(L, fr, getter): g.cur = L['locus_id']; return orig(L, fr, getter)
    B.locus_from_features = lff
    try: LOC, rows, EDG, PAIRS = AE.evidence_rows(D, [], [], None, np.random.default_rng(1), {'SYN': g})
    finally: B.locus_from_features = orig
    S = {(r['locus_id'], r['structure']): r for r in rows}
    assert len(rows) == len(LOC) * len(AE.STRUCTURES) and all(r['evidence_status'] in ES.STATUS and r['status_reason'] for r in rows)
    assert S[('SYN_L0001', 'repeated_composite_unit_sequence')]['evidence_status'] == 'SUPPORTED_PROVISIONAL' and S[('SYN_L0001', 'shared_junction_architecture')]['test_passed'] == 'yes', S[('SYN_L0001', 'repeated_composite_unit_sequence')]
    assert S[('SYN_L0002', 'adjacent_interruptions_same_extent')]['test_passed'] == 'no' and S[('SYN_L0002', 'repeated_composite_unit_sequence')]['evidence_status'] == 'UNRESOLVED'
    assert S[('SYN_L0004', 'adjacent_interruptions_same_extent')]['test_passed'] == 'yes' and S[('SYN_L0004', 'shared_junction_architecture')]['test_passed'] == 'no' and S[('SYN_L0004', 'repeated_composite_unit_sequence')]['evidence_status'] == 'UNRESOLVED'   # AR2 hard negative through the evidence layer
    assert S[('SYN_L0003', 'repeated_composite_unit_sequence')]['evidence_status'] == 'NOT_TESTED' and 'validated domain' in S[('SYN_L0003', 'repeated_composite_unit_sequence')]['status_reason']
    assert PAIRS and {'genome', 'locus_id', 'unit_i', 'unit_j', 'lag', 'testable'} <= set(PAIRS[0]) and sum(1 for x in PAIRS if x['locus_id'] == 'SYN_L0001' and x['lag'] == 1) == 7
    LOC2, rows2, _, P2 = AE.evidence_rows(D, [], [], None, np.random.default_rng(1), None, 'genome FASTA not available')
    assert not P2 and all(r['evidence_status'] == 'NOT_TESTED' and 'FASTA' in r['status_reason'] for r in rows2 if r['method'].startswith('abh.'))
    print('test_arch_block_homology: all assertions passed')


if __name__ == '__main__': main()
