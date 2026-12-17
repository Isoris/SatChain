"""test_n_series.py (2026-12-17, branch n-series): the N-series stages on SYNTHETIC data with PLANTED TRUTH. No genome of the project is read.
sections (--only inventory,joint,n06a,n03,e2e; default all):
  inventory  the ported E inventory on a two-genome mini run tree written here: every check PASSES, a copy on the - strand is re-extracted,
             chains and links close; NEG- a shifted coordinate makes the re-extraction check FAIL (the check can fail)
  joint      joint E library: the planted groups are recovered; the rule is the scan's (MATCH 80, NEST 90, ratio 0.5); 80 % joins and 75 % does not;
             ADDING A GENOME NEVER CHANGES EARLIER ROWS (crosswalk and long counts, A -> A+B -> A+B+C); EVERY COPY IS ASSIGNED ONCE;
             NEG- an unrelated entry founds its own joint entry; a copy without an entry is reported UNASSIGNED, never dropped
  n06a       closed forms: 4^-L; iid and order-1 Markov probabilities sum to 1 over all sequences of a length; the expected number of
             matches equals an EXHAUSTIVE enumeration; DUST / linguistic complexity / entropy on known strings; the distance to a pure
             host-motif string against an independent dynamic-programming edit distance, every phase
  n03        Shannon / effective diversity / Simpson on planted multiplicities; mean pairwise distance by hand; pair similarity (global,
             nested, strand, denominators)
  e2e        the four stage CLIs on the mini run tree, outputs under a SEPARATE out root (the run tree is not written): planted sharing
             (shared / only / CANDIDATE), denominator closure of n03, GraphML with the cut and the denominator stored
usage: python -B -P -X utf8 tests/test_n_series.py [--only joint,n06a] [--keep]"""
import argparse, collections, csv, gzip, hashlib, itertools, math, os, random, shutil, subprocess, sys, tempfile, time
import xml.etree.ElementTree as ET
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE); CODE = os.path.join(ROOT, 'code'); sys.path.insert(0, CODE)
from n_series.common import rc, read_tsv, write_tsv
from n_series import e_joint_library as J, n06a_specificity as N6, n03_characterise as N3, n00_inventory as N0

ap = argparse.ArgumentParser(); ap.add_argument('--only', default=''); ap.add_argument('--keep', action='store_true'); A = ap.parse_args()
ONLY = {x for x in A.only.split(',') if x}; T0 = time.time(); RES = []; PY = [sys.executable, '-B', '-P', '-X', 'utf8']
def want(s): return not ONLY or s in ONLY
def check(name, ok, detail=''):
    RES.append((name, bool(ok))); print(('PASS  ' if ok else 'FAIL  ') + name + (f'   [{detail}]' if detail and not ok else ''), flush=True)
def near(a, b, tol=1e-12): return abs(a - b) <= tol * max(1.0, abs(a), abs(b))
def rand(rng, n): return ''.join(rng.choice('ACGT') for _ in range(n))
def mutate(rng, s, k):
    s = list(s)
    for i in rng.sample(range(len(s)), k): s[i] = rng.choice('ACGT'.replace(s[i], ''))
    return ''.join(s)


# ------------------------------------------------------------------------------------------------ the mini run tree (planted truth)
SA = 'TTGACGGATCCGTAAG'; SA1 = 'TTGACGGATCCGTTAG'; SB = 'GGCTTAGCCTGA'; SC = 'CGTTGACCTAGGCATTCA'; SX = 'TGCATCGATCA'   # SA1 = SA with one substitution (planted variant)
def build_genome(G, blocks, seed):
    """blocks = [(strand, [('T', units) | ('E', entry, seq) | ('X', seq)])] on one chromosome -> (fasta sequence, table rows)"""
    rng = random.Random(seed); chrom = f'chr{G}'; seq = rand(rng, 300); T = collections.defaultdict(list); ecount = collections.Counter(); eseq = {}
    for b, (strand, items) in enumerate(blocks):
        reading = ''; spans = []
        for it in items:
            s = 'AC' * it[1] if it[0] == 'T' else it[-1]; spans.append((it, len(reading), len(reading) + len(s))); reading += s
        start = len(seq); L = len(reading); seq += (reading if strand == '+' else rc(reading)) + rand(rng, 400)
        n_int = 0
        for it, p, q in spans:
            if it[0] == 'T': continue
            a, e = (start + p, start + q) if strand == '+' else (start + L - q, start + L - p); n_int += 1
            T['interruptions'].append(dict(genome=G, motif='AC', block=b, chrom=chrom, start0=a, end=e, flank_strand=strand, sequence_motif_reading=it[-1], module_in_block=0))
            if it[0] == 'E':
                ecount[it[1]] += 1; eseq.setdefault(it[1], it[2])
                T['element_copies'].append({'genome': G, 'motif': 'AC', 'element': it[1], 'block': b, 'chrom': chrom, 'start0': a, 'end': e, 'flank_strand': strand, 'cluster': 'c0', 'divergence_pct': '0.0' if it[2] == eseq[it[1]] else '6.2',
                                            'variants_position_ref>alt (negative = motif side before the element, >length = after)': '', 'sequence_motif_reading': it[2]})
        T['compounds'].append(dict(genome=G, motif='AC', block=b, chrom=chrom, start0=start, end=start + L, length_bp=L, tracts=sum(1 for it in items if it[0] == 'T'), point_changes=0, short_interruptions=n_int, modules=1, module_boundaries=0,
                                   compound_type='', **{'class': 'compound'}, note=''))
        T['regions'].append(dict(genome=G, motif='AC', region=b, chrom=chrom, start0=start - 100, end=start + L + 100))
    for e, n in ecount.items(): T['elements'].append(dict(genome=G, motif='AC', element=e, copies=n, reference_bp=len(eseq[e]), reference_sequence=eseq[e], status='element', note=''))
    return chrom, seq, T


def write_tree(d):
    """<d>/run = the mini run root (epath tables), <d>/genome = FASTA + .fai. Planted: E_a shared by Ta and Tb (Tb reference = 1 substitution),
    E_b only in Ta but with one OPEN SLOT of the same sequence in Tb (CANDIDATE), E_c only in Tb; one copy block of Ta on the - strand."""
    spec = {'Ta': [('+', [('T', 10), ('E', 'Ta_AC_E1', SA), ('T', 8), ('E', 'Ta_AC_E2', SB), ('T', 8), ('E', 'Ta_AC_E1', SA1), ('T', 9), ('E', 'Ta_AC_E2', SB), ('T', 10)]),
                   ('-', [('T', 10), ('E', 'Ta_AC_E1', SA), ('T', 9), ('X', SX), ('T', 9), ('E', 'Ta_AC_E1', SA), ('T', 10)]), ('+', [('T', 12)])],
            'Tb': [('+', [('T', 10), ('E', 'Tb_AC_E1', SA1), ('T', 8), ('E', 'Tb_AC_E2', SC), ('T', 8), ('E', 'Tb_AC_E1', SA1), ('T', 10)]),
                   ('+', [('T', 10), ('E', 'Tb_AC_E2', SC), ('T', 9), ('X', SB), ('T', 9), ('E', 'Tb_AC_E1', SA), ('T', 10)])]}
    cmp_ = f'{d}/run/epath/compounds'; os.makedirs(cmp_); os.makedirs(f'{d}/run/epath/library'); os.makedirs(f'{d}/genome'); fasta = {}; lib = []
    cols = dict(elements=['genome', 'motif', 'element', 'copies', 'reference_bp', 'reference_sequence', 'status', 'note'],
                element_copies=['genome', 'motif', 'element', 'block', 'chrom', 'start0', 'end', 'flank_strand', 'cluster', 'divergence_pct', 'variants_position_ref>alt (negative = motif side before the element, >length = after)', 'sequence_motif_reading'],
                interruptions=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'flank_strand', 'sequence_motif_reading', 'module_in_block'],
                compounds=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'length_bp', 'tracts', 'point_changes', 'short_interruptions', 'modules', 'module_boundaries', 'compound_type', 'class', 'note'],
                regions=['genome', 'motif', 'region', 'chrom', 'start0', 'end'], module_boundaries=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'length_bp'])
    for k, (G, blocks) in enumerate(spec.items()):
        chrom, seq, T = build_genome(G, blocks, 100 + k); fa = f'{d}/genome/{G}.fa'; fasta[G] = fa
        with open(fa, 'w', newline='\n') as fh: fh.write(f'>{chrom}\n' + '\n'.join(seq[i:i + 60] for i in range(0, len(seq), 60)) + '\n')
        with open(fa + '.fai', 'w', newline='\n') as fh: fh.write(f'{chrom}\t{len(seq)}\t{len(chrom) + 2}\t60\t61\n')
        for t, c in cols.items(): write_tsv(f'{cmp_}/{G}_{t}.tsv', T.get(t, []), c)
        lib += [dict(library_id=f"{G}_E_AC_{hashlib.sha1(e['reference_sequence'].encode()).hexdigest()[:8]}", entry_type='E_element', genome=G, scan_name=e['element']) for e in T['elements']]
    write_tsv(f'{d}/run/epath/library/E_library.tsv', lib, ['library_id', 'entry_type', 'genome', 'scan_name'])
    return f'{d}/run', fasta


TMP = tempfile.mkdtemp(prefix='satchain_test_n_series_')
try:
    RUN, FA = write_tree(TMP)
    # ============================================================================================ inventory
    if want('inventory'):
        o = f'{TMP}/inv'; ck = N0.build(RUN, ['Ta', 'Tb'], FA, '', o, expected_total=11, log=lambda *x: None); cp = read_tsv(f'{o}/E_copies.tsv.gz')
        check('inventory: no check FAILS on the planted tree (11 copies)', not [c for c in ck if c['result'] == 'FAIL'] and len(cp) == 11, [c['check'] for c in ck if c['result'] == 'FAIL'])
        check('inventory: copies on the - strand are re-extracted as the reverse complement', sum(1 for c in cp if c['strand'] == '-' and c['extraction_equal'] == 'True' and rc(c['sequence_genome_plus']) == c['sequence_reading']) == 2)
        check('inventory: the period table is absent in the mini tree -> an INFO row, not a PASS', any(c['check'] == 'parent_join_period_table' and c['result'] == 'INFO' for c in ck))
        ch = read_tsv(f'{o}/E_chains.tsv'); lk = read_tsv(f'{o}/E_chain_links.tsv.gz')
        check('inventory: links = copies - chains; the non-E interruption is counted between two copies, not a break', len(lk) == len(cp) - len(ch) and sum(int(l['intervening_nonE_interruptions']) for l in lk) == 2, (len(lk), len(cp), len(ch)))
        om = {(r['haplotype'], r['host_motif']): r for r in read_tsv(f'{o}/eligible_opportunities_by_motif.tsv')}
        check('inventory: eligible slots = short interruptions (Ta 7, Tb 6); the plain tract is a block without a slot', om[('Ta', 'AC')]['eligible_slots'] == '7' and om[('Tb', 'AC')]['eligible_slots'] == '6' and om[('Ta', 'AC')]['blocks'] == '3' and om[('Ta', 'AC')]['blocks_with_slots'] == '2')
        var = read_tsv(f'{o}/E_variants.tsv'); check('inventory: exact variants (Ta_AC_E1 has two: 3 copies + 1)', sorted(int(v['copies']) for v in var if v['entry_id'] == 'Ta_AC_E1') == [1, 3])
        # NEG-: one coordinate shifted by one base
        bad = f'{TMP}/run_bad'; shutil.copytree(RUN, bad); p = f'{bad}/epath/compounds/Ta_element_copies.tsv'; rows = read_tsv(p); rows[0]['start0'] = int(rows[0]['start0']) + 1; rows[0]['end'] = int(rows[0]['end']) + 1; write_tsv(p, rows, list(rows[0].keys()))
        ck2 = N0.build(bad, ['Ta', 'Tb'], FA, '', f'{TMP}/inv_bad', log=lambda *x: None)
        check('inventory NEG-: a copy shifted by one base FAILS the re-extraction check', any(c['check'] == 'sequence_reextraction_equal' and c['genome'] == 'Ta' and c['result'] == 'FAIL' and c['n_fail'] == 1 for c in ck2))

    # ============================================================================================ joint library
    if want('joint'):
        rule = J.Rule(); rng = random.Random(7); scan = open(os.path.join(CODE, 'e_compound_scan.py'), encoding='utf-8').read()
        check('joint: the rule is the scan\'s: MATCH = 80, NEST = 90 (taken from e_compound_scan.py), nested length ratio 0.5 as written there', rule.MATCH == 80.0 and rule.NEST == 90.0 and 'len(sh) / len(lo) < 0.5' in scan and J.NEST_MIN_RATIO == 0.5)
        S1, S2, S3, S4 = (rand(rng, 20) for _ in range(4))
        def ent(G, i, s, n): return dict(entry_id=f'{G}_AC_E{i}', genome=G, motif='AC', reference=s, copies=n, state='element')
        EN = {'A': [ent('A', 1, S1, 9), ent('A', 2, S2, 5)], 'B': [ent('B', 1, mutate(rng, S1, 2), 7), ent('B', 2, S3, 6), ent('B', 3, S2[2:16], 3)], 'C': [ent('C', 1, mutate(rng, S3, 1), 8), ent('C', 2, S4, 4), ent('C', 3, mutate(rng, S1, 3), 2)]}
        CP = {G: [dict(copy_key=f"{e['entry_id']}|chr:{1000 * k + j}-{1000 * k + j + 20}", genome=G, entry_id=e['entry_id'], motif='AC', seq=e['reference'], slot=('AC', '0', str(1000 * k + j), str(1000 * k + j + 20))) for k, e in enumerate(es) for j in range(e['copies'])] for G, es in EN.items()}
        SL = {G: [dict(genome=G, motif='AC', seq=c['seq'], slot=c['slot'], chrom='chr', start0=c['slot'][2], end=c['slot'][3]) for c in cs] for G, cs in CP.items()}
        SL['A'].append(dict(genome='A', motif='AC', seq=S3, slot=('AC', '9', '1', '21'), chrom='chr', start0='1', end='21'))      # an open slot of A that equals the entry B founds later
        import copy
        def lib(order):
            e = copy.deepcopy(EN); f, xw, lk = J.build_joint(e, order, rule); pc = J.assign_copies(CP, e, f, order, rule); hit, sc, no, nh = J.open_slots(SL, CP, f, order, rule); E, C = J.tables(f, xw, pc, hit, sc, order); return f, xw, lk, pc, E, C
        f3, x3, l3, p3, E3, C3 = lib(['A', 'B', 'C']); grp = {frozenset(e for _, e in g) for g in J.partition(x3)}
        truth = {frozenset({'A_AC_E1', 'B_AC_E1', 'C_AC_E3'}), frozenset({'A_AC_E2', 'B_AC_E3'}), frozenset({'B_AC_E2', 'C_AC_E1'}), frozenset({'C_AC_E2'})}
        check('joint: the planted groups are recovered (shared by 3, nested member, founder in the second genome, unrelated entry alone)', grp == truth, grp ^ truth)
        rel = {r['entry_id']: r['relation'] for r in x3}; check('joint: relations are typed (global, nested, founder)', rel['B_AC_E1'] == 'global' and rel['B_AC_E3'] == 'nested' and rel['A_AC_E1'] == 'founder' and rel['C_AC_E2'] == 'founder')
        sh = {r['joint_id']: r['sharing_class'] for r in E3}; check('joint: sharing classes A+B+C, A+B, B+C, C_only', sorted(sh.values()) == ['A+B', 'A+B+C', 'B+C', 'C_only'], sh)
        f1, x1, _, p1, E1, C1 = lib(['A']); f2, x2, _, p2, E2, C2 = lib(['A', 'B'])
        key = lambda rows: {tuple(sorted(r.items())) for r in rows}
        check('joint INVARIANT: adding a genome never changes the crosswalk rows of the genomes already in the library (A -> A+B -> A+B+C)', key(x1) <= key(x2) <= key(x3) and len(x1) == 2 and len(x2) == 5 and len(x3) == 8)
        check('joint INVARIANT: the long counts (joint entry x genome) of earlier genomes are unchanged', key(C1) <= key(C2) and key([r for r in C2]) <= key(C3), (len(C1), len(C2), len(C3)))
        check('joint INVARIANT: copy rows of earlier genomes are unchanged', key(p1) <= key(p2) <= key(p3))
        check('joint INVARIANT: joint ids of earlier founders are unchanged (ids are given in founding order)', [(f['joint_id'], f['founder_entry']) for f in f1['AC']] == [(f['joint_id'], f['founder_entry']) for f in f3['AC']][:2])
        n = sum(len(v) for v in CP.values()); kc = collections.Counter((c['genome'], c['copy_key']) for c in p3)
        check('joint INVARIANT: every copy is assigned exactly once', len(p3) == n and all(v == 1 for v in kc.values()) and all(c['joint_id'] for c in p3) and sum(r['copies'] for r in C3) == n, (len(p3), n))
        ca = {(r['joint_id'], r['genome']): r for r in C3}; jb = next(r['joint_id'] for r in x3 if r['entry_id'] == 'B_AC_E2'); jc = next(r['joint_id'] for r in x3 if r['entry_id'] == 'C_AC_E2')
        check('joint: an open slot gives CANDIDATE (never PRESENT); no slot match gives NOT_DETECTED_IN_SCANNED_SLOTS', ca[(jb, 'A')]['detection_status'].startswith('CANDIDATE') and ca[(jb, 'A')]['copies'] == 0 and ca[(jc, 'A')]['detection_status'] == 'NOT_DETECTED_IN_SCANNED_SLOTS')
        # boundary of the rule: 4 substitutions in 20 bp = 80 % joins, 5 = 75 % does not; NEG- a reverse complement does not join on a strand-defined motif
        q = rand(rng, 20); m4 = mutate(rng, q, 4); m5 = mutate(rng, q, 5)
        check('joint: 80 % joins, 75 % does not (identity over the longer sequence)', rule.match(m4, q) is not None and rule.match(m4, q)[1] == 80.0 and rule.match(m5, q) is None)
        check('joint: strand-aware. A reverse complement does not join in the motif reading of AC; it joins on the - strand for a motif that is its own reverse complement (AT)',
              rule.match(rc(q), q, J.is_self_rc('AC')) is None and rule.match(rc(q), q, J.is_self_rc('AT'))[2] == '-' and J.is_self_rc('AT') and J.is_self_rc('AATT') and not J.is_self_rc('AC') and not J.is_self_rc('AAG'))
        e = copy.deepcopy(EN); fo, xo, _ = J.build_joint(e, ['A'], rule); orphan = dict(CP); orphan['A'] = CP['A'] + [dict(copy_key='A_AC_E9|chr:5-25', genome='A', entry_id='A_AC_E9', motif='AC', seq=S4, slot=('AC', '0', '5', '25'))]
        po = J.assign_copies(orphan, e, fo, ['A'], rule); check('joint NEG-: a copy whose entry is missing is reported UNASSIGNED (not dropped, not given an entry)', len(po) == len(CP['A']) + 1 and sum(1 for c in po if not c['joint_id'] and c['assignment'].startswith('UNASSIGNED')) == 1)
        # [2026-12-18 fix] the founder rule IS order dependent (here C>B>A gives 5 groups: B_AC_E1 and C_AC_E3, 2 and 3 substitutions from S1, can be
        # < 80 % apart). The audit must REPORT that, measured independently here: the reverse-order library rebuilt and its partition compared.
        au = J.order_audit(copy.deepcopy(EN), ['A', 'B', 'C'], rule, x3)[0]; _, xr, _ = J.build_joint(copy.deepcopy(EN), ['C', 'B', 'A'], rule); pa_, pb_ = J.partition(x3), J.partition(xr)
        check('joint: the order audit reports the reverse order as an independent rebuild gives it (groups identical / only in one order)',
              au['joint_entries_a'] == 4 and au['joint_entries_b'] == len(pb_) and au['groups_identical'] == len(pa_ & pb_) and au['groups_only_a'] == len(pa_ - pb_) and au['groups_only_b'] == len(pb_ - pa_), au)

    # ============================================================================================ n06a closed forms
    if want('n06a'):
        rng = random.Random(11); U = {b: 0.25 for b in 'ACGT'}; TU = {(a, b): 0.25 for a in 'ACGT' for b in 'ACGT'}
        check('n06a: uniform = 4^-L; iid and Markov with uniform parameters reduce to it', N6.p_uniform('ACGTACGTACGT') == 4.0 ** -12 and near(N6.p_iid('ACGTAC', U), 4.0 ** -6) and near(N6.p_markov1('ACGTAC', U, TU)[0], 4.0 ** -6))
        check('n06a: iid closed form (product of frequencies; a base outside the model gives 0)', near(N6.p_iid('ACAC', dict(A=0.5, C=0.5)), 0.0625) and N6.p_iid('ACGC', dict(A=0.5, C=0.5)) == 0.0)
        mono, di = N6.counts_of(b'ACACACNNacac'); f, T = N6.model_from_counts(mono, di)
        check('n06a: counts skip N and pairs that touch N, case free; a pure (AC)n tract gives the deterministic chain', mono == dict(A=5, C=5, G=0, T=0) and di[('A', 'C')] == 5 and di[('C', 'A')] == 3 and di[('C', 'C')] == 0 and T == {('A', 'C'): 1.0, ('C', 'A'): 1.0} and f['A'] == 0.5)
        check('n06a: Markov closed form on the host chain: (AC)3 has P = f(A); one unseen transition gives P = 0 and is counted', N6.p_markov1('ACACAC', f, T) == (0.5, 0) and N6.p_markov1('ACCA', f, T) == (0.0, 1) and N6.p_markov1('ACGTAC', f, T)[1] == 3)      # [2026-12-18 fix] ACGTAC has 3 unseen transitions (CG, GT, TA), not 2
        w = [rng.random() + 0.05 for _ in range(4)]; fr = {b: x / sum(w) for b, x in zip('ACGT', w)}; Tr = {}
        for a in 'ACGT':
            w = [rng.random() + 0.05 for _ in range(4)]
            for b, x in zip('ACGT', w): Tr[(a, b)] = x / sum(w)
        allseq = [''.join(x) for x in itertools.product('ACGT', repeat=5)]
        check('n06a: probabilities sum to 1 over all 4^5 sequences (iid and order-1 Markov, random parameters)', near(sum(N6.p_iid(s, fr) for s in allseq), 1.0, 1e-9) and near(sum(N6.p_markov1(s, fr, Tr)[0] for s in allseq), 1.0, 1e-9))
        tot = 0; n8 = 0
        for x in itertools.product('ACGT', repeat=8):
            s = ''.join(x); n8 += 1; tot += sum(1 for i in range(6) if s[i:i + 3] == 'ACG')
        check('n06a: expected matches = windows x probability equals the EXHAUSTIVE mean over all 4^8 sequences (ACG in 8 bp: 6 x 4^-3)', near(tot / n8, N6.windows([8], 3) * N6.p_uniform('ACG')) and N6.windows([8], 3) == 6)
        check('n06a: windows and callable runs (N breaks a run; a run shorter than L holds no window)', list(N6.acgt_runs(b'ACGTNNACGnA')) == [4, 3, 1] and N6.windows([4, 3, 1], 3) == 3 and N6.windows([10, 3], 4) == 7)
        check('n06a: both strands: n x (P(s) + P(rc s)); a sequence that is its own reverse complement is counted once', near(N6.expected_both_strands(100, 0.1, 0.2, False), 30.0) and near(N6.expected_both_strands(100, 0.1, 0.1, True), 10.0))
        check('n06a: DUST closed forms: a homopolymer of L gives (L - 2) / 2; all triplets distinct gives 0; shorter than 4 bp is empty', N6.dust('A' * 8) == 3.0 and N6.dust('ACGTTGCA') == 0.0 and N6.dust('ACG') == '')
        check('n06a: linguistic complexity: ACGT = 1; AAAA = 4 / 10; entropy ACGT = 2 bits; (AC)n has period 2 with share 1', N6.linguistic_complexity('ACGT') == 1.0 and near(N6.linguistic_complexity('AAAA'), 0.4) and near(N6.entropy_bits('ACGT'), 2.0) and N6.best_period('ACACACAC') == (2, 1.0))
        def lev(a, b):
            d = list(range(len(b) + 1))
            for i in range(1, len(a) + 1):
                p = d[:]; d[0] = i
                for j in range(1, len(b) + 1): d[j] = min(p[j] + 1, d[j - 1] + 1, p[j - 1] + (a[i - 1] != b[j - 1]))
            return d[-1]
        ok = True
        for _ in range(300):
            m = rand(rng, rng.randint(1, 5)); s = rand(rng, rng.randint(5, 24)); r = N6.motif_distance(s, m); ts = [N6.motif_string(m, k, len(s)) for k in range(len(m))]
            ok &= r['min_edit'] == min(lev(s, t) for t in ts) and r['min_hamming'] == min(sum(x != y for x, y in zip(s, t)) for t in ts) and r['min_edit'] <= r['min_hamming'] and N6.motif_distance(s, m, 0)['edit'] == lev(s, ts[0])
        check('n06a: distance to the host motif = an independent dynamic-programming edit distance, minimum over every phase (300 random cases)', ok)
        check('n06a: phase-aware: a pure tract has distance 0 in ITS phase; in the other phase one shift costs 2 edits and every base is a substitution',
              N6.motif_distance('ACACAC', 'AC') == dict(min_edit=0, min_edit_phase=0, min_hamming=0, min_hamming_phase=0) and N6.motif_distance('CACACA', 'AC')['min_edit_phase'] == 1 and N6.motif_distance('ACACAC', 'AC', 1) == dict(edit=2, hamming=6)
              and N6.motif_distance('ACATAC', 'AC')['min_edit'] == 1)
        check('n06a: length classes are the bins of the scan', [N6.length_class(L, (5, 9, 13, 21, 41)) for L in (4, 5, 8, 9, 12, 13, 20, 21, 40)] == ['<05', '05-08', '05-08', '09-12', '09-12', '13-20', '13-20', '21-40', '21-40'])

    # ============================================================================================ n03 measures
    if want('n03'):
        d = N3.diversity([1, 1, 1, 1]); check('n03: four equal variants: H = ln 4, effective diversity 4, Simpson 0.25, coverage 0', near(d['shannon'], math.log(4)) and near(d['effective'], 4.0) and near(d['simpson'], 0.25) and d['goods_coverage'] == 0.0 and d['richness'] == 4)
        d = N3.diversity([6]); check('n03: one variant: H = 0, effective diversity 1, Simpson 1 (monomorphic)', d['shannon'] == 0 and d['effective'] == 1.0 and d['simpson'] == 1.0 and d['dominant_fraction'] == 1.0)
        mp = N3.mean_pairwise([('AAAA', 2), ('AAAT', 1)]); check('n03: mean pairwise distance over ALL copy pairs (2 + 1 copies: distances 0, 1, 1)', near(mp[0], 2 / 3) and near(mp[1], (2 / 4) / 3) and mp[2] == 3 and N3.mean_pairwise([('AAAA', 1)]) == ('', '', 0))
        check('n03: edits against the reference are typed (substitution, base only in the copy, base only in the reference)', N3.align_counts('ACGT', 'ACGT') == (0, 0, 0, 0) and N3.align_counts('ACTT', 'ACGT') == (1, 1, 0, 0) and N3.align_counts('ACGGT', 'ACGT') == (1, 0, 1, 0) and N3.align_counts('ACT', 'ACGT') == (1, 0, 0, 1))
        rg_ = random.Random(5); bal = True
        for _ in range(300):
            q_, r_ = rand(rg_, rg_.randint(5, 30)), rand(rg_, rg_.randint(5, 30)); d_ = N3.edit_counts(q_, r_)
            bal = bal and d_['identical'] + d_['substitutions'] + d_['deletions'] == len(r_) and d_['identical'] + d_['substitutions'] + d_['insertions'] == len(q_)
        d_ = N3.edit_counts('ACGGTA', 'ACGTA')
        check('n03: per-copy absolute counts (edit_counts): identical + substitutions + deletions = reference length, + insertions = copy length (300 random pairs); ACGGTA vs ACGTA = 5 identical, 1 insertion',
              bal and d_['identical'] == 5 and d_['insertions'] == 1 and d_['deletions'] == 0 and d_['edit_distance'] == 1)
        rng = random.Random(3); q = rand(rng, 20); m2 = mutate(rng, q, 2); ns = N3.scan_namespace(); g = ns['gid']
        r = N3.pair_similarity(m2, q, 80.0, 90.0, g); check('n03 L1: a planted pair (2 substitutions in 20 bp) is a global edge, identity 90 over the LONGER length (20 bp)', r == ('global', 90.0, 2, 20, '+'), r)
        r = N3.pair_similarity(rc(m2), q, 80.0, 90.0, g); check('n03 L1: both strands are screened and the strand is stored', r is not None and r[4] == '-' and r[0] == 'global')
        r = N3.pair_similarity(q[3:15], q, 80.0, 90.0, g); check('n03 L1: a nested pair has its own type and the SHORTER length as denominator', r == ('nested', 100.0, 0, 12, '+'), r)
        check('n03 L1 NEG-: unrelated sequences give no edge; a 75 % pair is below the cut', N3.pair_similarity(rand(rng, 20), q, 80.0, 90.0, g) is None and N3.pair_similarity(mutate(rng, q, 5), q, 80.0, 90.0, g) is None)

    # ============================================================================================ the four stage CLIs on the mini tree
    if want('e2e'):
        OUT = f'{TMP}/overlay'; before = sorted((r, sorted(f)) for r, _, f in os.walk(RUN)); fa = [f'{G}={p}' for G, p in FA.items()]; logs = {}
        env = dict(os.environ, PYTHONHASHSEED='0')
        def run(script, *args):
            r = subprocess.run(PY + [os.path.join(CODE, 'n_series', script), '--run', RUN, '--out', OUT, '--genomes', 'Ta', 'Tb'] + list(args), capture_output=True, text=True, env=env); logs[script] = r.stdout[-600:] + r.stderr[-600:]; return r.returncode
        rcs = [run('n00_inventory.py', '--fasta', *fa, '--expected-total=11'), run('e_joint_library.py', '--pooled-check'), run('n06a_specificity.py', '--fasta', *fa), run('n03_characterise.py', '--fasta', *fa)]
        check('e2e: the four stage commands end with exit 0 on the planted tree', rcs == [0, 0, 0, 0], (rcs, logs))
        check('e2e: the run tree that is READ was not written (all outputs under the separate out root)', before == sorted((r, sorted(f)) for r, _, f in os.walk(RUN)))
        if rcs == [0, 0, 0, 0]:
            fails = [(s, c['check']) for s in ('n_series/n00_inventory', 'epath/joint_library', 'n_series/n06a', 'n_series/n03') for c in read_tsv(f'{OUT}/{s}/CHECKS.tsv') if c['result'] == 'FAIL']
            check('e2e: no FAIL row in the CHECKS table of any stage', not fails, fails)
            JE = read_tsv(f'{OUT}/epath/joint_library/E_joint_entries.tsv'); XW = {r['entry_id']: r['joint_id'] for r in read_tsv(f'{OUT}/epath/joint_library/E_joint_crosswalk.tsv')}; CN = {(r['joint_id'], r['genome']): r for r in read_tsv(f'{OUT}/epath/joint_library/E_joint_counts.tsv')}
            check('e2e joint: planted sharing recovered (E_a shared by Ta and Tb; E_b Ta only; E_c Tb only)', XW['Ta_AC_E1'] == XW['Tb_AC_E1'] and sorted(r['sharing_class'] for r in JE) == ['Ta+Tb', 'Ta_only', 'Tb_only'], [(r['joint_id'], r['sharing_class']) for r in JE])
            check('e2e joint: the Ta-only entry has an open slot of the same sequence in Tb -> CANDIDATE; the Tb-only entry is NOT_DETECTED in Ta', CN[(XW['Ta_AC_E2'], 'Tb')]['detection_status'].startswith('CANDIDATE') and CN[(XW['Ta_AC_E2'], 'Tb')]['open_slots_matching'] == '1'
                  and CN[(XW['Tb_AC_E2'], 'Ta')]['detection_status'] == 'NOT_DETECTED_IN_SCANNED_SLOTS')
            JC = read_tsv(f'{OUT}/epath/joint_library/E_joint_copies.tsv.gz'); check('e2e joint: 11 copies, each assigned once', len(JC) == 11 and len({(c['genome'], c['copy_key']) for c in JC}) == 11 and all(c['joint_id'] for c in JC))
            PC = read_tsv(f'{OUT}/epath/joint_library/E_joint_pooled_check.tsv'); check('e2e joint: the pooled clustering (scan cluster() on the pooled slots) agrees with the founder rule on the planted tree', PC[-1]['host_motif'] == 'ALL' and PC[-1]['share_copies_in_majority_joint'] == '1.0', PC[-1])
            S6 = {r['entry_id']: r for r in read_tsv(f'{OUT}/n_series/n06a/N06a_entry_specificity.tsv')}; e = S6['Ta_AC_E1']
            check('e2e n06a: one row per entry; uniform = 4^-16; slots of the same length counted from the tree (SA: 4 Ta slots of 16 bp); joint id carried', len(S6) == 4 and near(float(e['p_exact_uniform']), 4.0 ** -16, 1e-5) and e['search_slots_same_length'] == '4' and e['joint_id'] == XW['Ta_AC_E1'] and e['search_slots_of_motif'] == '7')
            check('e2e n06a: the host tract of the planted tree is pure (AC)n, so the host Markov model gives P = 0 with unseen transitions for a non-tract entry', float(e['p_exact_markov1_host']) == 0.0 and int(e['host_markov1_unseen_transitions']) > 0 and e['host_phase_modal'] == '0')
            Aq = {r['entry_id']: r for r in read_tsv(f'{OUT}/n_series/n03/N03_A_entry_summary.tsv')}; CV = read_tsv(f'{OUT}/n_series/n03/N03_C_variants.tsv'); BC = read_tsv(f'{OUT}/n_series/n03/N03_B_entry_x_chromosome.tsv')
            BL = read_tsv(f'{OUT}/n_series/n03/N03_B_entry_x_locus.tsv'); BA = read_tsv(f'{OUT}/n_series/n03/N03_B_entry_x_array.tsv'); ok = True
            for eid, r in Aq.items():
                n = int(r['n_copies']); ok &= n == sum(int(v['multiplicity']) for v in CV if v['entry_id'] == eid) == sum(int(v['copies']) for v in BC if v['entry_id'] == eid) == sum(int(v['copies']) for v in BL if v['entry_id'] == eid) == sum(int(v['copies']) for v in BA if v['entry_id'] == eid)
            check('e2e n03 DENOMINATOR CLOSURE: per entry, variants, chromosomes, loci and arrays each sum to the copies; totals = 11 copies', ok and sum(int(r['n_copies']) for r in Aq.values()) == 11 and len(CV) == sum(int(r['n_variants']) for r in Aq.values()))
            a1 = Aq['Ta_AC_E1']; check('e2e n03 A: planted repertoire of Ta_AC_E1 (4 copies: 3 + 1): 2 variants, dominant 0.75, Simpson 0.625, 3 of 4 identical to the reference, mean pairwise distance 0.5',
                                         a1['n_variants'] == '2' and float(a1['dominant_variant_fraction']) == 0.75 and near(float(a1['simpson_concentration']), 0.625) and float(a1['reference_identical_fraction_whole_sequence']) == 0.75 and near(float(a1['mean_pairwise_edit_distance']), 0.5), a1)
            check('e2e n03 A: the similar entry of the other genome is found (Ta_AC_E1 ~ Tb_AC_E1, 1 substitution in 16 bp = 93.75 %)', a1['nearest_entry_other_haplotype'] == 'Tb_AC_E1' and a1['nearest_identity_other_haplotype'] == '93.75' and Aq['Ta_AC_E2']['nearest_entry_other_haplotype'] == '')
            g = ET.parse(f'{OUT}/n_series/n03/L1_sequence_similarity.graphml').getroot(); nsx = {'g': 'http://graphml.graphdrawing.org/xmlns'}; keys = {k.get('id'): k.get('attr.name') for k in g.findall('g:key', nsx)}
            gd = {keys[d.get('key')]: d.text for d in g.find('g:graph', nsx).findall('g:data', nsx)}; nn = g.find('g:graph', nsx).findall('g:node', nsx); ee = g.find('g:graph', nsx).findall('g:edge', nsx)
            et = collections.Counter(next(d.text for d in e_.findall('g:data', nsx) if keys[d.get('key')] == 'edge_type') for e_ in ee)
            check('e2e n03 L1: GraphML parses; nodes = 4 entries + 3 joint entries; 1 similarity edge + 4 membership edges; the cut and the denominator are stored in the graph', len(nn) == 7 and et == {'similarity_global': 1, 'joint_membership': 4} and gd.get('cut_global_pct') == '80.0'
                  and 'longer' in gd.get('denominator_global', '') and 'shorter' in gd.get('denominator_nested', '') and gd.get('pairs_screened') == '6', (len(nn), dict(et), gd))
            inv = {r['item']: r['value'] for r in read_tsv(f'{OUT}/n_series/n03/L1_graph_inventory.tsv')}
            check('e2e n03 L1: every pair is accounted for (screened = not comparable + below the cut + edges)', int(inv['pairs screened (all unordered pairs of entries)']) == 6 == int(inv['pairs not comparable (length ratio < 0.5)']) + int(inv['pairs compared, below the cut']) + int(inv['edges similarity_global']) + int(inv['edges similarity_nested']), inv)
            st = {r['status'] for s in ('n_series/n06a', 'n_series/n03') for f in ('analysis_registry.tsv', 'results.tsv') for r in read_tsv(f'{OUT}/{s}/{f}')}
            check('e2e contract: the result rows carry the contract fields and only the status COMPUTED; P and q are empty (not measured)', st == {'COMPUTED'} and all(r['p'] == '' and r['q'] == '' and r['input_manifest_hash'] for r in read_tsv(f'{OUT}/n_series/n03/results.tsv')))
finally:
    if not A.keep: shutil.rmtree(TMP, ignore_errors=True)
n = len(RES); k = sum(ok for _, ok in RES)
print(f'test_n_series: {k} of {n} checks passed, {n - k} failed; {time.time() - T0:.0f} s; sections {",".join(sorted(ONLY)) or "all"}' + (f'; kept {TMP}' if A.keep else ''))
sys.exit(0 if k == n and n else 1)
