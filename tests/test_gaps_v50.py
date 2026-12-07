"""assembly gaps as hard stops (decision HOR10), synthetic intervals and arrays only:   python -B -P -X utf8 tests/test_gaps_v50.py
The six cases of the decision, on every reader of the gap BED that this lane owns:
 (a) N interval between two runs            (b) N interval overlapping a run / copy boundary
 (c) zero-length contig join at a copy / run / locus boundary (also between two abutting objects)
 (d) resolved DNA between two runs, no gap: joined (the NEG- of the gap test)      (e) sub-units contiguous across no gap: one object
 (f) an orientation change at a gap: a segment boundary, never a flip, never an inversion call
plus the planted multi-Mb N block (Gar LG15 1,806,486-4,039,272 of assembly v1.0.1: 2,232,786 N): nothing is joined across it and
every length says whether N is in it.
Readers tested: 1 locus_table.gap_between / cluster   2 gaps.Gaps (between, blocks, gaps_in, n_bp, pieces, from_intervals; 0-0 and L-L rows;
exact look-back)   3 56_path_hmm.paths (runs end at a gap)   4 59e_interruptions.classify (the function text of the script, with stub
tracks)   5 chains.build_chains   6 53b_topology_compare.build_path   7 hor_strand_v50.array_reading (array segments, strand change
across a gap)   8 hor_units_v50.block_class (gap-associated orientation change is class c, not a reversed block).
The gap guard of the two HOR readings on a run that holds a join is in tests/test_hor_v50.py (run T_E009)."""
import argparse, ast, bisect, collections, csv, importlib.util, os, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.abspath(os.path.join(HERE, '..', 'code')); sys.path.insert(0, CODE)
import numpy as np
import locus_table as L
from gaps import Gaps
N0, N1 = 1806486, 4039272        # the planted multi-Mb N block (coordinates of the Gar LG15 block, on a synthetic chromosome)


def load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(CODE, fn)); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def functions_of(fn, names, ns):
    """the named functions of a module-level script, compiled from its own text into ns (the script itself reads project files when imported)"""
    tree = ast.parse(open(os.path.join(CODE, fn), encoding='utf-8').read()); body = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
    assert {n.name for n in body} == set(names), (fn, names); exec(compile(ast.Module(body=body, type_ignores=[]), fn, 'exec'), ns); return ns


def main():
    T = tempfile.mkdtemp(prefix='gaps_v50_test_')
    # ---- 1 locus_table (the downstream bug of decision HOR10)
    gb = L.gap_between
    assert gb([(150, 170)], 100, 200) and gb([(100, 200)], 100, 200)                                    # (a) (b)
    assert not gb([(50, 100)], 100, 200) and not gb([(300, 400)], 100, 200) and not gb([], 100, 200)     # (d) NEG-: N ends where the space starts / lies elsewhere / no gap
    assert gb([(150, 150)], 100, 200) and gb([(100, 100)], 100, 200) and gb([(200, 200)], 100, 200)      # (c) join inside, at the left object's end, at the right object's start
    assert gb([(100, 100)], 100, 100) and not gb([(99, 99)], 100, 100) and not gb([(101, 101)], 100, 100)  # (c) abutting objects and its NEG-
    assert gb([(0, 0), (150, 150), (900, 900)], 100, 200) and not gb([(0, 0), (900, 900)], 100, 200)
    O = lambda c, s, e: dict(chrom=c, start0=s, end=e)
    objs = [O('c', 0, 100), O('c', 100, 200), O('c', 250, 300), O('c', 320, 400), O('d', 0, 50)]
    n = lambda gaps: [len(x) for x in L.cluster(objs, 60, gaps)]
    assert n({}) == [4, 1], n({})                                                                        # (d) (e) no gap: one locus per chromosome
    assert n({'c': [(100, 100)]}) == [1, 3, 1]                                                           # (c) join between abutting objects
    assert n({'c': [(210, 240)]}) == [2, 2, 1] and n({'c': [(300, 300)]}) == [3, 1, 1] and n({'c': [(0, 0), (400, 400)]}) == [4, 1]
    big = [O('c', N0 - 5000, N0), O('c', N1, N1 + 5000), O('c', N1 + 6000, N1 + 9000)]                   # multi-Mb N block: never one locus, whatever the join distance
    assert [len(x) for x in L.cluster(big, 5_000_000, {'c': [(N0, N1)]})] == [1, 2] and [len(x) for x in L.cluster(big, 5_000_000, {})] == [3]

    # ---- 2 gaps.Gaps: the semantics every reader should call
    bed = os.path.join(T, 'gaps.bed'); CL = 9_000_000
    rows = [('c', 0, 0), ('c', 1000, 1200), ('c', 5000, 5000), ('c', N0, N1), ('c', CL, CL), ('d', 0, 0), ('d', 300, 300), ('e', 100, 12_000_100), ('e', 12_500_000, 12_500_000)]
    open(bed, 'w', newline='\n').write('# gap BED of the test\n' + ''.join(f'{c}\t{a}\t{b}\n' for c, a, b in rows))
    G = Gaps(bed)
    assert G.count() == 7 and G.n_joins() == 4 and (0, 0) not in G.iv['c'] and (CL, CL) in G.iv['c']     # 0-0 = chromosome start, dropped; L-L kept as a join that no pair of objects can straddle
    assert G.between('c', 900, 1000) is False and G.between('c', 900, 1001) and G.blocks('c', 900, 1000) is False      # (a) N starting where the space ends is not in the space
    assert G.blocks('c', 1100, 1300) and G.blocks('c', 800, 1100) and G.between('c', 1150, 1160)          # (b) N overlapping either boundary, or holding the stretch
    assert G.blocks('c', 4000, 5000) and G.blocks('c', 5000, 6000) and G.blocks('c', 5000, 5000) and not G.between('c', 4000, 5000) and not G.between('c', 5000, 6000)   # (c) closed vs open
    assert G.between('c', 4999, 5001) and not G.blocks('c', 5001, 6000) and not G.blocks('c', 4000, 4999)
    assert not G.blocks('c', 1200, 5000 - 1) and not G.blocks('c', 6000, 7000) and not G.blocks('x', 0, 10 ** 9) and not G.blocks('c', 7000, 6000)   # (d) (e) no gap: nothing blocks
    assert G.blocks('c', N0 - 10, N1 + 10) and G.blocks('c', N0 + 5, N0 + 6) and G.blocks('c', N1 - 1, N1 + 500) and not G.blocks('c', N1, N1 + 500) and not G.blocks('c', N0 - 500, N0)
    assert G.n_bp('c', 0, CL) == 200 + (N1 - N0) and G.n_bp('c', N0 + 10, N0 + 110) == 100 and G.n_bp('c', 4000, 6000) == 0 and G.n_bp('c', 1100, 1300) == 100   # a join carries no base
    assert G.pieces('c', 900, 5200) == [(900, 1000), (1200, 5000), (5000, 5200)] and G.pieces('c', N0 - 3, N1 + 4) == [(N0 - 3, N0), (N1, N1 + 4)] and G.pieces('c', 6000, 7000) == [(6000, 7000)]
    assert G.gaps_in('c', 900, 5000) == [(1000, 1200), (5000, 5000)] and G.gaps_in('c', 6000, 7000) == []
    assert G.blocks('e', 11_999_000, 12_100_000) and G.blocks('e', 12_000_000, 12_000_050) and not G.blocks('e', 12_000_100, 12_400_000) and G.n_bp('e', 0, 13_000_000) == 12_000_000   # exact look-back: an N block longer than 10 Mb
    G2 = Gaps.from_intervals({'c': [(0, 0), (1000, 1200), (5000, 5000), (N0, N1)], 'd': [(300, 300)]})    # the same object from intervals in memory (gap layer of a feature table)
    assert all(G2.blocks('c', a, b) == G.blocks('c', a, b) for a, b in ((900, 1000), (4000, 5000), (5000, 6000), (5000, 5000), (N0 - 10, N1 + 10), (6000, 7000)))
    assert Gaps.from_intervals({'c': [(5000, 5001)]}).blocks('c', 4000, 5000) is False                   # WHY a join must not be widened to 1 bp: the left side no longer sees it
    assert Gaps(bed, include_joins=False).n_joins() == 0

    # ---- 3 step 56: a path (and so a run) ends at a gap; a copy on a gap is dropped; a join on a tile boundary stops the chain
    M56 = load('satchain_56_path_hmm', '56_path_hmm.py'); d56 = os.path.join(T, 'p56'); os.makedirs(d56)
    cp = [('A1', 100 + 100 * i, 200 + 100 * i) for i in range(8)] + [('A1', 1150, 1250)] + [('A1', 1300 + 100 * i, 1400 + 100 * i) for i in range(4)]     # tiles 100..900 | one tile on the N interval | 1300..1700
    cp += [('A1', 4600 + 100 * i, 4700 + 100 * i) for i in range(8)]                                    # tiles 4600..5400: the join at 5000 is exactly on a tile boundary
    cp += [('A2', N0 - 1000 + 100 * i, N0 - 900 + 100 * i) for i in range(10)] + [('A2', N1 + 100 * i, N1 + 100 + 100 * i) for i in range(10)]             # one candidate array around the multi-Mb N block
    cp += [('A3', 6000 + 100 * i, 6100 + 100 * i) for i in range(10)]                                   # (e) contiguous copies, no gap
    open(os.path.join(d56, '02_satellite_arrays.tsv'), 'w', newline='\n').write('array_id\tchrom\tperiod_mode_bp\n' + ''.join(f'{a}\tc\t100\n' for a in ('A1', 'A2', 'A3')))
    open(os.path.join(d56, '03_monomer_copies.tsv'), 'w', newline='\n').write('array_id\tchrom\tgenomic_start_0based\tgenomic_end\tbest_alignment_identity\tcomplete_or_truncated\n' +
                                                                             ''.join(f'{a}\tc\t{s}\t{e}\t95.0\tcomplete\n' for a, s, e in cp))
    P, _ = M56.paths([d56], 80, 65, 0.5, G, 'unit')
    seg = lambda aid: [(k[1], v[2][0][0], v[2][-1][1]) for k, v in sorted(P.items()) if k[0] == aid]
    assert seg('A1') == [(1, 100, 900), (2, 1300, 5000), (3, 5000, 5400)], seg('A1')                     # (a) (b) the tile on the N interval is dropped; (c) the join at 5000 separates two tiles
    assert seg('A2') == [(1, N0 - 1000, N0), (2, N1, N1 + 1000)] and seg('A3') == [(1, 6000, 7000)], (seg('A2'), seg('A3'))   # multi-Mb N block; (e) no gap: one path
    for k, v in P.items(): assert not G.between(v[0], v[2][0][0], v[2][-1][1]), k                       # no path holds an N interval or a join (segment 2 of A1 holds the untiled stretch 1700-4600: resolved DNA, case d)
    assert len(M56.paths([d56], 80, 65, 0.5, None, 'unit')[0]) == 3                                     # NEG-: without the gap object one path per array

    # ---- 4 59e: no interruption across a gap (the function text of the script; stub annotation tracks)
    ns = dict(collections=collections, bisect=bisect, GAPS=G, intr=collections.defaultdict(dict), te={}, kte={}, other={k: {} for k in ('exon_CDS', 'gene', 'ncRNA', 'SSR')}, TEML={}, KML={},
              OML={k: {} for k in ('exon_CDS', 'gene', 'ncRNA', 'SSR')}, G='T', MINLEN=500, OWN=0.8, FAM=lambda r: r['family'], AID=lambda r: r['array_id'],
              H54=__import__('step54_hist'), S54=dict(known={}, spans={}, searched=None))      # 2026-12-04 (lane WL45 L13): classify() also writes the two report-only columns of the v4.5 insertion set (empty set here)
    functions_of('59e_interruptions.py', ('own', 'maxlen', 'cover', 'classify'), ns); cl = ns['classify']
    R = lambda rid, s, e, c='c': dict(run_id=rid, chrom=c, start0=str(s), end=str(e), family='F', array_id='A')
    assert cl(R('a', 500, 900), R('b', 1300, 1700), 0.5, '0.3', 50000) == 'refused'                      # (a) N interval between two runs
    assert cl(R('a', 500, 1100), R('b', 1300, 1700), 0.5, '0.3', 50000) == 'refused'                     # (b) N interval overlapping the left run's end
    assert cl(R('a', 4000, 4900), R('b', 5000, 5400), 0.5, '0.3', 50000) == 'refused' and cl(R('a', 4000, 5000), R('b', 5100, 5400), 0.5, '0.3', 50000) == 'refused'   # (c) join at the right start / the left end
    x = cl(R('a', 6000, 6400), R('b', 6900, 7400), 0.5, '0.3', 50000); assert isinstance(x, list) and x[8] == 500 and x[17] == 'unannotated', x       # (d) resolved DNA: an interruption, classified
    assert cl(R('a', 6000, 6400), R('b', 6400, 7400), 0.5, '0.3', 50000) is None                         # (e) abutting runs, no gap: nothing between them
    assert cl(R('a', N0 - 900, N0), R('b', N1, N1 + 900), 0.5, '0.3', 10 ** 7) == 'refused'               # multi-Mb N block is never an interruption or a spacer
    ns['GAPS'] = None; assert isinstance(cl(R('a', 500, 900), R('b', 1300, 1700), 0.5, '0.3', 50000), list)      # NEG-: without the gap object the same pair is an interruption

    # ---- 5 chains.py (stage `chains`, not enabled): no link across a gap
    import chains as CH
    cr = [dict(run_id=f'r{i}', chrom='c', start0=str(s), end=str(e), array_id='A', family='F', element_class='satellite') for i, (s, e) in enumerate(((500, 900), (1300, 1700), (4000, 5000), (5000, 5400), (6000, 6400), (6900, 7400)))]
    c1, j1, s1 = CH.build_chains(cr, max_gap=50000, min_runs=1, gaps=G); c0, j0, s0 = CH.build_chains(cr, max_gap=50000, min_runs=1, gaps=None)
    assert [c['n_runs'] for c in c1] == [1, 2, 3] and s1['links_refused_at_gaps'] == 2 and [c['n_runs'] for c in c0] == [6], ([c['n_runs'] for c in c1], s1)
    assert all(not G.blocks('c', j['left_end'], j['right_start0']) for j in j1)

    # ---- 6 53b: a gap or join between neighbouring copies breaks the path
    M53 = load('satchain_53b_topology', '53b_topology_compare.py')
    assert M53._between_closed(G, 'c', 4900, 5000) and not M53._between_closed(G, 'c', 6000, 7000)

    # ---- 7 orientation reading: array segments are cut at gaps; a strand change across a gap is not a flip (f)
    import hor_strand_v50 as HS
    def run(rid, aid, s, e, sd): return (dict(run_id=rid, chrom='c', start0=str(s), end=str(e), array_id=aid, array_id_v46=aid, unit_bp='100', family='F'),
                                          dict(run_id=rid, strand_pattern_class='single_strand', orient_plus=30 if sd == '+' else 0, orient_minus=0 if sd == '+' else 30, orient_confident=30, gap_in_run='no'))
    spec = [run('x1', 'X', 200, 900, '+'), run('x2', 'X', 1300, 4000, '+'), run('x3', 'X', 4200, 5000, '+'), run('x4', 'X', 5000, 5600, '-'), run('x5', 'X', 5900, 6500, '-'),     # N at 1000-1200; join at 5000 between abutting runs
            run('y1', 'Y', N0 - 4000, N0, '+'), run('y2', 'Y', N1, N1 + 4000, '-'),                                                                                         # the multi-Mb N block inside one candidate array
            run('z1', 'Z', 7000, 7600, '+'), run('z2', 'Z', 7600, 8200, '-'), run('z3', 'Z', 8500, 9000, '-')]                                                               # NEG-: the same layout, no gap: one segment, one flip
    cat = [a for a, _ in spec]; OUT = [b for _, b in spec]; ad = os.path.join(T, 'arr'); os.makedirs(ad)
    HS.array_reading(argparse.Namespace(controls='', dest=ad, interruptions='', gaps=bed, copies=[]), 'T', cat, OUT)
    A = {r['array_segment']: r for r in csv.DictReader(open(os.path.join(ad, 'hor_strand_arrays_T.tsv')), delimiter='\t')}
    assert sorted(A) == ['X', 'X|s2', 'X|s3', 'Y', 'Y|s2', 'Z'], sorted(A)
    assert A['X']['run_ids'] == 'x1' and A['X|s2']['run_ids'] == 'x2,x3' and A['X|s3']['run_ids'] == 'x4,x5'             # (a) cut at the N interval; (c) cut at the join between abutting runs; (d) x2-x3 and x4-x5 joined
    assert A['X|s2']['interruption_labels'] == 'untiledx1' and A['X|s2']['n_flips'] == '0' and A['X|s3']['n_flips'] == '0'
    e = A['X|s3']; assert e['gap_boundary_before'] == 'yes' and e['gap_boundary_strand_change'] == 'yes' and 'not an inversion call' in e['gap_boundary_note'] and e['array_pattern_class'] == 'single_strand', e   # (f)
    assert A['X|s2']['gap_boundary_strand_change'] == 'no' and A['X']['gap_boundary_before'] == ''
    e = A['Y|s2']; assert e['gap_boundary_strand_change'] == 'yes' and e['array_pattern_class'] == 'single_strand' and A['Y']['array_pattern_class'] == 'single_strand'       # multi-Mb N block: two segments, no flip
    assert all(r['segment_N_bp'] == '0' and r['gap_rows_in_segment'] == '0' and r['segment_nonN_bp'] == r['segment_bp_total'] for r in A.values())                         # every segment length is N-free, and says so
    assert int(A['Y']['end']) - int(A['Y']['start0']) == 4000 and int(A['Y|s2']['start0']) == N1
    assert A['Z']['array_pattern_class'] == 'one_flip' and A['Z']['n_flips'] == '1' and A['Z']['runs'] == '3'                # NEG-: without a gap the strand change IS one flip of one segment
    ad0 = os.path.join(T, 'arr0'); os.makedirs(ad0); HS.array_reading(argparse.Namespace(controls='', dest=ad0, interruptions='', gaps='', copies=[]), 'T', cat, OUT)
    A0 = {r['array_segment']: r for r in csv.DictReader(open(os.path.join(ad0, 'hor_strand_arrays_T.tsv')), delimiter='\t')}
    assert sorted(A0) == ['X', 'Y', 'Z'] and A0['X']['n_flips'] == '1' and A0['Y']['n_flips'] == '1' and A0['X']['gap_rows_in_segment'] == 'table_not_given'   # NEG-: without the gap BED the cuts are not made (why the BED must be given)

    # ---- 8 whole-unit comparison: a reversed block behind a gap is gap-associated (class c), not a reversed block (class a); the mechanism is never decided
    import hor_units_v50 as HU, hor_detect_v50 as H
    g = np.random.default_rng(3); unit = H._str(g.integers(0, 4, 400).astype(np.uint8)); left = unit * 6; right = HU.rc(unit) * 6
    b_gap = HU.block_class(left, right, 0, 500, 400); b_far = HU.block_class(left, right, 10 ** 6, 500, 400); b_same = HU.block_class(left, unit * 6, 10 ** 6, 500, 400)
    assert b_gap['block_class'] == 'gap_or_contig_boundary_associated' and b_far['block_class'] == 'reversed_block_sequence_supported' and b_same['block_class'] == 'compatible_with_orientation_assignment_artifact'
    assert all(b['mechanism'] == 'unresolved' and b['assembly_error_possible'] == 'yes' for b in (b_gap, b_far, b_same))
    print('test_gaps_v50: all assertions passed; work dir', T)


if __name__ == '__main__': main()
