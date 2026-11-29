"""tests of code/multi_family_units.py (decision AR6: the order-aware score of a multi-family run beside its lag motif), on a planted
catalogue only:  python -B -P -X utf8 tests/test_multi_family_units.py
 T1 POS- a run made of a four-family unit (one family on the opposite strand) copied 12 times: motif period 4 copies, lag match 1,
    one family on the opposite strand, and the order score of the shared engine (module_order.py) is tested and passes
 T2 NEG- the same copies (same composition, same strands) in random order: no motif period, and the order score does not pass
 T3 NEG- copies under 80 % identity are not read (a run left with fewer than 4 confident copies is not described); a copy whose
    midpoint lies outside every run is ignored; a run that is not a higher-order-unit run is not read
 T4 the detector table holds one row per run x family, and the same input gives the same output twice (seeded null)"""
import os, sys, csv, random, tempfile, hashlib, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
import multi_family_units as MFU

G = 'SYN'; UNIT = [('A', '+'), ('B', '+'), ('C', '-'), ('D', '+')]; LEN = 100


def write(p, cols, rows):
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in rows: w.writerow([r.get(c, '') for c in cols])


def copies(chrom, start, order, ident=95.0):
    out = []; pos = start
    for cls, st in order:
        out.append(dict(array_id='ARR1', chrom=chrom, genomic_start_0based=pos, genomic_end=pos + LEN, strand=st, monomer_class=cls, best_alignment_identity=ident)); pos += LEN
    return out, pos


def build(root):
    rng = random.Random(11); pos_order = UNIT * 12; neg_order = list(pos_order); rng.shuffle(neg_order); runs = []; cp = []
    def run(chrom, start, end, call, lid): runs.append(dict(genome=G, chrom=chrom, start0=start, end=end, bp=end - start, family='SynFam', level1_call=call, locus_id=lid, arch_class='SYN'))
    c, e = copies('chr1', 1000, pos_order); cp += c; run('chr1', 1000, e, 'tandem run of a higher-order unit', 'SYN_POS')
    c, e = copies('chr1', 20000, neg_order); cp += c; run('chr1', 20000, e, 'tandem run of a higher-order unit', 'SYN_NEG_ORDER')
    c, e = copies('chr2', 500, UNIT * 6, ident=70.0); c3, _ = copies('chr2', 500, UNIT[:3]); cp += c[3:] + c3; run('chr2', 500, e, 'tandem run of a higher-order unit', 'SYN_NEG_LOWID')
    c, e = copies('chr3', 100, UNIT * 12); cp += c; run('chr3', 100, e, 'tandem run of one family', 'SYN_NEG_OTHER_CALL')
    c, _ = copies('chr1', 90000, UNIT * 12); cp += c                                                # outside every run
    D = os.path.join(root, 'arch'); write(os.path.join(D, 'level1_runs.tsv'), list(runs[0].keys()), runs)
    write(os.path.join(root, f'new03_{G}', '03_monomer_copies.tsv'), list(cp[0].keys()), cp)
    write(os.path.join(root, 'defs', G, 'classes_families.tsv'), ['array_id', 'monomer_class', 'family', 'subfamily', 'letter'], [])
    open(os.path.join(root, 'defs', G, 'family_representatives.fa'), 'w').close()
    return D


def run_once(root, D):
    old = sys.argv; sys.argv = ['multi_family_units.py', D, '--root', root, '--defs', os.path.join(root, 'defs')]
    try:
        with contextlib.redirect_stdout(io.StringIO()): MFU.main()
    finally: sys.argv = old
    rd = lambda n: list(csv.DictReader(open(os.path.join(D, n), newline=''), delimiter='\t'))
    md5 = lambda n: hashlib.md5(open(os.path.join(D, n), 'rb').read()).hexdigest()
    return rd('multi_family_units.tsv'), rd('detector_multi_family_units.tsv'), (md5('multi_family_units.tsv'), md5('detector_multi_family_units.tsv'))


def main():
    root = tempfile.mkdtemp(prefix='mfu_test_'); D = build(root); OUT, DET, h1 = run_once(root, D); R = {r['locus_id']: r for r in OUT}
    assert set(R) == {'SYN_POS', 'SYN_NEG_ORDER'}, sorted(R)                                                                       # T3
    p = R['SYN_POS']                                                                                                                 # T1
    assert p['confident_copies'] == '48' and p['n_families'] == '4' and p['motif_period_copies'] == '4' and float(p['motif_lag_match']) == 1.0, p
    assert p['families_on_opposite_strand'] == '1' and p['motif_bp'] == '400' and len(p['motif'].split()) == 4 and sum(x.endswith('-') for x in p['motif'].split()) == 1, p
    assert p['order_tested'] == 'yes' and p['order_passed'] == 'yes' and int(p['order_tokens']) == 48 and int(p['order_labels']) == 4, p
    n = R['SYN_NEG_ORDER']                                                                                                           # T2
    assert n['confident_copies'] == '48' and n['n_families'] == '4' and n['motif_period_copies'] == '' and n['motif'] == '', n
    assert n['order_passed'] != 'yes', n
    d = [r for r in DET if r['locus'] == 'SYN_POS']                                                                                  # T4
    assert len(d) == 4 and all(r['confidence'] == 'clear' and r['count'] == '12' for r in d) and sum('opposite strand' in r['evidence'] for r in d) == 1, d
    assert all(r['confidence'] == 'weak' for r in DET if r['locus'] == 'SYN_NEG_ORDER') and {r['locus'] for r in DET} == set(R)
    _, _, h2 = run_once(root, D); assert h1 == h2, 'output differs between two runs of the same input'
    print('test_multi_family_units: all assertions passed')


if __name__ == '__main__':
    main()
