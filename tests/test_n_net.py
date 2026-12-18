"""test_n_net.py (2026-12-18, branch n-series-net): claims of the N01 / N02 stages and the graph layers L2-L5 (code/n_series/n01, n02, graphs).
Synthetic claims always run; --real <overlay root> adds the checks on the outputs of the final data. Rows NET01.. are written into
tests/CLAIMS_RESULTS.tsv (a row with the same id is replaced; every other row is left as it is).
usage: python -B -X utf8 tests/test_n_net.py [--real <root that holds n_series/>] [--no-write]"""
import argparse, collections, csv, gzip, itertools, os, random, sys, tempfile
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [os.path.join(ROOT, 'code', 'n_series', d) for d in ('n01', 'n02', 'graphs')]
import numpy as np
import n01_core as K
import net_common as NC

ROWS = []


def claim(cid, text, how, ok, detail):
    ROWS.append(dict(id=cid, claim=text, how_tested=how, result='PASS' if ok else 'FAIL', detail=detail)); print(f'{cid} {"PASS" if ok else "FAIL"}  {text} | {detail}')


# ------------------------------------------------------------------------------------------------------------ fixtures
def mini_copies():
    """two blocks of stratum (G, AC). Block b1: chain b1.M0 + strand A A B C (genome order); block b2: chain b2.M0 - strand
    genome order C B A (reading order A B C), then a mixed copy D, then + copy A. Hand-counted truth in test_mini"""
    rows = []
    def add(run, chain, pos, ent, strand, s):
        rows.append(dict(copy_id=f'{ent}|chr1:{s}-{s + 10}', haplotype='G', host_motif='AC', entry_id=ent, entry_state='element', run_id=run, locus_id='L' + run,
                         chain_id=chain, chain_pos=pos, strand=strand, chrom='chr1', start0=s, end=s + 10))
    for i, (e, st) in enumerate([('A', '+'), ('A', '+'), ('B', '+'), ('C', '+')]): add('b1', 'b1.M0', i + 1, e, st, 100 + 30 * i)
    for i, (e, st) in enumerate([('C', '-'), ('B', '-'), ('A', '-'), ('D', 'mixed'), ('A', '+')]): add('b2', 'b2.M0', i + 1, e, st, 1000 + 25 * i)
    return rows


def test_mini():
    cs = mini_copies(); inc = K.unit_incidence(cs, 'block')[('G', 'AC')]
    segs, links = K.oriented_segments(cs)
    tr = collections.Counter((l['from_entry'], l['to_entry']) for l in links if l['link_class'] == 'oriented')
    cls = collections.Counter(l['link_class'] for l in links)
    ok = (inc['b1'] == collections.Counter(A=2, B=1, C=1) and inc['b2'] == collections.Counter(A=2, B=1, C=1, D=1)
          and tr == collections.Counter({('A', 'A'): 1, ('A', 'B'): 2, ('B', 'C'): 2}) and cls == collections.Counter(oriented=5, excluded_mixed_orientation=2)
          and [g['toks'] for g in segs] == [['A', 'A', 'B', 'C'], ['A', 'B', 'C'], ['A']]
          and sorted(l['gap_bp'] for l in links if l['chain_id'] == 'b2.M0') == [15, 15, 15, 15])
    claim('NET01', 'Manual mini fixture: co-occurrence, multiplicity, direction (- strand read reversed), gaps and the mixed-orientation exclusion are counted as by hand',
          'unit: 2 blocks, 9 copies, one - chain, one mixed copy (tests/test_n_net.py mini_copies)', ok,
          f'multiplicity b1 {dict(inc["b1"])}, b2 {dict(inc["b2"])}; transitions {dict(tr)}; link classes {dict(cls)}')


def test_margins():
    rng = random.Random(3); rows = [set(rng.sample(range(40), rng.randint(1, 6))) for _ in range(200)]
    rs0 = [len(r) for r in rows]; cs0 = collections.Counter(i for r in rows for i in r); okc = True; n = 0
    for tab in K.curveball_serial(rows, 50, 400, rng):
        n += 1; okc &= [len(r) for r in tab] == rs0 and collections.Counter(i for r in tab for i in r) == cs0
    segs = [np.array(rng.choices(range(6), k=rng.randint(2, 9))) for _ in range(60)]
    tok = np.concatenate(segs); seg = np.concatenate([np.full(len(t), i) for i, t in enumerate(segs)])
    nprng = np.random.default_rng(1); oks = True
    for _ in range(30):
        o = np.lexsort((nprng.random(len(tok)), seg)); z = tok[o]
        oks &= all(sorted(z[seg == i].tolist()) == sorted(t.tolist()) for i, t in enumerate(segs))
    oke = True
    for _ in range(300):
        s = rng.choices('ABCD', k=rng.randint(4, 14)); z = K.euler_shuffle(s, rng)
        oke &= collections.Counter(zip(s, s[1:])) == collections.Counter(zip(z, z[1:])) and z[0] == s[0] and z[-1] == s[-1]
    claim('NET02', 'Null margins preserved: curveball keeps every block size and entry occupancy; segment permutation keeps every segment multiset; '
          'Euler shuffle keeps every first-order transition count and the first / last token', 'unit: 50 serial curveball tables of a 200 x 40 table; 30 segment draws; 300 Euler draws',
          okc and oks and oke and n == 50, f'curveball {okc} ({n} tables), segment multisets {oks}, Euler transitions {oke}')


def test_euler_uniform():
    from scipy.stats import chisquare
    s = list('AABABBAB'); target = collections.Counter(zip(s, s[1:]))
    space = sorted({p for p in set(itertools.permutations(s)) if p[0] == s[0] and collections.Counter(zip(p, p[1:])) == target})
    rng = random.Random(11); draws = collections.Counter(tuple(K.euler_shuffle(s, rng)) for _ in range(20000))
    obs = [draws[p] for p in space]; p = chisquare(obs).pvalue if len(space) > 1 else 1.0
    claim('NET03', 'Euler (first-order) null draws uniformly among the orders with the same transition counts', f'unit: {s}, exact enumeration of the {len(space)} valid orders, 20,000 draws, chi-square',
          set(draws) <= set(space) and p > 0.001, f'orders seen {len(draws)} of {len(space)}; chi-square P {p:.3g}')


def synthetic_table(seed, units=300, ents=25, plant=None):
    rng = np.random.default_rng(seed); pr = rng.uniform(0.03, 0.25, ents); X = rng.random((units, ents)) < pr
    if plant:
        a, b, k = plant; idx = rng.choice(units, k, replace=False); X[idx, a] = True; X[idx, b] = True
    rows = [set(np.nonzero(r)[0].tolist()) for r in X]; rows = [r if r else {int(rng.integers(ents))} for r in rows]
    return rows


def test_planted():
    rows = synthetic_table(5, plant=(0, 1, 25)); occ = collections.Counter(i for r in rows for i in r); el = sorted(i for i in occ if occ[i] >= 5)
    R = K.pair_association(rows, 25, el, B=999, seed=7); k = [j for j, (a, b) in enumerate(R['pairs'].tolist()) if (a, b) == (0, 1)][0]
    q = NC.bh(R['p_upper'].tolist()); others = sum(1 for j, x in enumerate(q) if x <= 0.05 and j != k)
    claim('NET04', 'A planted association is recovered: entries 0 and 1 together in 25 extra blocks of a 300 x 25 independent table are called by the max-T rule (FWER 0.05, search replayed over all pairs)',
          'unit: pair_association (curveball, serial Besag-Clifford), B 999', R['p_maxT'][k] <= 0.05 and int((R['p_maxT'] <= 0.05).sum()) - 1 <= 1,
          f'planted pair: obs {R["obs"][k]}, null mean {R["null_mean"][k]:.1f}, P {R["p_upper"][k]:.4f}, q {q[k]:.4f}, max-T P {R["p_maxT"][k]:.4f}; other pairs called by max-T {int((R["p_maxT"] <= 0.05).sum()) - 1} of {len(q) - 1}; BH on the MC P called {others + (q[k] <= 0.05)} (floor 1/(B+1) above alpha/m: why max-T is the call rule); with the first pass criterion (BH q <= 0.05) this claim FAILED; call rule and criterion were both changed to max-T on 2026-12-18, before any real-data result')
    # planted transition
    rng = random.Random(9); segs = []
    for _ in range(150):
        s = rng.choices(range(8), k=rng.randint(3, 8))
        if rng.random() < 0.4: i = rng.randrange(len(s) - 1); s[i], s[i + 1] = 2, 5
        segs.append(np.array(s))
    codes = [a * 8 + b for a in range(8) for b in range(8) if a != b]; obs, null = K.segment_perm_null(segs, 8, codes, B=999, seed=3)
    p = K.mc_p(obs, null); q = NC.bh(p.tolist()); j = codes.index(2 * 8 + 5)
    lam = K.expected_transitions(segs, 8)[[c // 8 for c in codes], [c % 8 for c in codes]]; pm = K.maxT_p(K.poisson_T(obs, lam), K.poisson_T(null, lam[None, :]))
    claim('NET05', 'A planted directed transition 2 -> 5 (40 % of 150 segments) is recovered against the segment-multiset permutation null',
          'unit: segment_perm_null, B 999, max-T over the 56 directed pairs', pm[j] <= 0.05 and int((pm <= 0.05).sum()) - 1 <= 1, f'obs {obs[j]}, null mean {null[:, j].mean():.1f}, P {p[j]:.4f}, max-T P {pm[j]:.4f}, BH q {q[j]:.4f}; other max-T calls {int((pm <= 0.05).sum()) - 1}; with the first pass criterion (BH q <= 0.05) this claim FAILED, criterion changed with the call rule on 2026-12-18')


def test_null_uniform():
    """data drawn FROM the null (a long curveball walk from an independent table): the P values must not be anti-conservative"""
    ps = []; rng = random.Random(2)
    for sd in range(4):
        rows = synthetic_table(100 + sd, units=200, ents=20); cur = [set(r) for r in rows]; K.curveball_trades(cur, 20000, rng)
        occ = collections.Counter(i for r in cur for i in r); el = sorted(i for i in occ if occ[i] >= 5)
        ps += K.pair_association(cur, 20, el, B=499, seed=sd)['p_upper'].tolist()
    ps = np.array(ps); rates = {a: float((ps <= a).mean()) for a in (0.01, 0.05, 0.1, 0.25, 0.5)}
    se = {a: np.sqrt(a * (1 - a) / len(ps)) * 3 for a in rates}          # pairs of one table are dependent: 3 SE as the tolerance
    ok = all(rates[a] <= a + max(se[a], 0.01) for a in rates)
    segs = [np.array(random.Random(s).choices(range(6), k=random.Random(s + 1).randint(2, 8))) for s in range(200)]
    codes = [a * 6 + b for a in range(6) for b in range(6)]; obs, null = K.segment_perm_null(segs, 6, codes, B=499, seed=4)
    # replace the observed by an exact null draw: then its P is uniform (discrete, conservative)
    nprng = np.random.default_rng(9); tok = np.concatenate(segs); seg = np.concatenate([np.full(len(t), i) for i, t in enumerate(segs)])
    pt = []
    for r in range(20):
        o = np.lexsort((nprng.random(len(tok)), seg)); ob = K.transition_counts(tok[o], seg, 6)[codes]; pt += ((null >= ob).sum(axis=0) + 1).tolist()
    pt = np.array(pt) / 500; rt = {a: float((pt <= a).mean()) for a in (0.05, 0.25, 0.5)}
    okt = all(rt[a] <= a + 3 * np.sqrt(a * (1 - a) / len(pt)) for a in rt)
    claim('NET06', 'A null-only matrix gives P values that are uniform or conservative (no anti-conservative tail): pair test and transition test',
          'unit: 4 tables drawn from the curveball null (pairs, B 499); 20 exact draws of the segment-permutation null (36 transitions, B 499)', ok and okt,
          f'pair P rates {{alpha: share <= alpha}} {{{", ".join(f"{a}: {v:.3f}" for a, v in rates.items())}}} (n {len(ps)}); '
          f'transition {{{", ".join(f"{a}: {v:.3f}" for a, v in rt.items())}}} (n {len(pt)})')


def test_fwer():
    """family-wise error of the CALL RULE on null-only tables, upper and lower tail, pairs and transitions"""
    rng = random.Random(77); up = lo = bh = tu = tl = tb = 0; n = 100
    for r in range(n):
        cur = synthetic_table(1000 + r, units=80, ents=10); K.curveball_trades(cur, 4000, rng)
        occ = collections.Counter(i for x in cur for i in x); el = sorted(i for i in occ if occ[i] >= 5); R = K.pair_association(cur, 10, el, B=199, seed=r)
        up += bool((R['p_maxT'] <= 0.05).any()); lo += bool((R['p_maxT_lower'] <= 0.05).any()); bh += min(NC.bh(R['p_upper'].tolist())) <= 0.05
        segs = [np.array(rng.choices(range(6), k=rng.randint(2, 8))) for _ in range(60)]; codes = [a * 6 + b for a in range(6) for b in range(6) if a != b]
        obs, null = K.segment_perm_null(segs, 6, codes, B=199, seed=r); lam = K.expected_transitions(segs, 6)[[c // 6 for c in codes], [c % 6 for c in codes]]
        tu += bool((K.maxT_p(K.poisson_T(obs, lam), K.null_max(null, lam, K.poisson_T)) <= 0.05).any())
        tl += bool((K.maxT_p(K.poisson_Tlow(obs, lam), K.null_max(null, lam, K.poisson_Tlow)) <= 0.05).any()); tb += min(NC.bh(K.mc_p(obs, null).tolist())) <= 0.05
        if r == 0: same = np.array_equal(K.null_max(null, lam, K.poisson_T, 7)[:, 0], K.poisson_T(null, lam[None, :]).max(axis=1))
    lim = 0.05 + 3 * np.sqrt(0.05 * 0.95 / n)
    claim('NET11', 'The max-T call rule keeps the family-wise error: null-only families with >= 1 call are at most 0.05 + 3 SE, each tail, pairs and transitions',
          f'unit: {n} tables drawn from the curveball null (80 x 10) and {n} segment sets, B 199', same and all(x / n <= lim for x in (up, lo, tu, tl)),
          f'families with a call of {n}: pairs upper {up}, lower {lo} (BH on the same P, upper: {bh}); transitions upper {tu}, lower {tl} (BH upper: {tb}); limit {lim:.3f}')


# ------------------------------------------------------------------------------------------------------------ real outputs
def test_resume(inv):
    """n01_inference: uninterrupted run against a run with half of its checkpoints removed and one damaged (small strata of the real inventory, B 99)"""
    import n01_inference as I
    strata = {('Gar', 'ACACT'), ('Gar', 'ACC'), ('Mac', 'ACT'), ('Mac', 'AACCCT')}; msg = []
    with tempfile.TemporaryDirectory() as d:
        a, b = f'{d}/a', f'{d}/b'; I.build(inv, a, 99, 49, log=lambda *x: None, strata=strata)
        os.makedirs(b + '/_checkpoint'); fs = sorted(os.listdir(a + '/_checkpoint'))
        for f in fs[::2]: open(f'{b}/_checkpoint/{f}', 'wb').write(open(f'{a}/_checkpoint/{f}', 'rb').read())
        bad = f'{b}/_checkpoint/{fs[0]}'; x = open(bad, 'rb').read(); open(bad, 'wb').write(x[:len(x) // 2])
        I.build(inv, b, 99, 49, log=msg.append, strata=strata)
        out = sorted(f for f in os.listdir(a) if f.endswith(('.tsv', '.gz', '.json'))); diff = [f for f in out if open(f'{a}/{f}', 'rb').read() != open(f'{b}/{f}', 'rb').read()]
    claim('NET12', 'A resumed inference run equals an uninterrupted one: every output file is byte-identical; a damaged checkpoint is recomputed, not used',
          'real inventory, 4 small strata, B 99 / 49: half of the family checkpoints kept, one of them truncated', len(out) == 9 and not diff, f'{len(out)} files, different {diff}; {msg[-1].split(";")[0]}')


def test_tokens(inv):
    """--copy-tokens: an identity table changes nothing; a copy left out breaks its chain; a table that does not cover the inventory is refused"""
    import n01_inference as I, n01_descriptors as DS
    cs = [dict(copy_id=f'c{i}', haplotype='G', host_motif='AC', run_id='b', chain_id='ch', chain_pos=i + 1, entry_id='L', entry_state='element', strand='+', start0=20 * i, end=20 * i + 10, locus_id='l', chrom='1') for i in range(4)]
    with tempfile.TemporaryDirectory() as d:
        import copy
        raw = copy.deepcopy(cs)

        def table(rows, f): NC.write_tsv(f'{d}/{f}', rows, list(NC.TOKEN_COLS)); return f'{d}/{f}'
        toy = {'copies': cs}; NC.apply_tokens(toy, table([dict(copy_id=f'c{i}', token_id='' if i == 2 else f'T{i % 2}', token_state='element', token_reference_bp=10) for i in range(4)], 'toy.tsv'))
        _, lk = K.oriented_segments(toy['copies']); drop = [(l['from_copy'], l['to_copy']) for l in lk] == [('c0', 'c1')] and len(toy['copies']) == 3
        NC.apply_tokens(neu := {'copies': raw}, f'{d}/toy.tsv', neutral=True); sg, _ = K.oriented_segments(neu['copies']); neutral = [g['toks'] for g in sg] == [['T0', 'T1', 'G_AC_unassigned', 'T1']] and raw[2]['entry_state'] == 'unassigned'
        try: NC.apply_tokens({'copies': list(cs)}, table([dict(copy_id='c0', token_id='T', token_state='element', token_reference_bp=10)], 'part.tsv')); refused = False
        except SystemExit: refused = True
        ref = {e['entry_id']: e['reference_bp'] for e in NC.read_tsv(os.path.join(inv, 'E_entries.tsv'))}
        idt = table([dict(copy_id=r['copy_id'], token_id=r['entry_id'], token_state=r['entry_state'], token_reference_bp=ref[r['entry_id']]) for r in NC.read_tsv(os.path.join(inv, 'E_copies.tsv.gz'), keep=('copy_id', 'entry_id', 'entry_state'))], 'identity.tsv')
        strata = {('Gar', 'ACC'), ('Mac', 'ACT')}; quiet = lambda *x: None; diff = []; n = 0
        for nm, run in (('d', lambda o, t: DS.build(inv, o, log=quiet, tokens=t)), ('i', lambda o, t: I.build(inv, o, 99, 49, log=quiet, strata=strata, tokens=t))):
            run(f'{d}/{nm}0', ''); run(f'{d}/{nm}1', idt)
            for f in sorted(os.listdir(f'{d}/{nm}0')):
                if f.endswith(('.tsv', '.gz')): n += 1; diff += [f] if NC.read_tsv(f'{d}/{nm}0/{f}') != NC.read_tsv(f'{d}/{nm}1/{f}') else []
    claim('NET13', 'A copy-to-token table replaces the library entries: an identity table gives the same tables, a copy left out breaks its chain (its neighbours are not adjacent), a table that misses copies is refused',
          'real inventory: all descriptors, inference on 2 small strata (B 99 / 49); toy chain of 4 copies', drop and neutral and refused and n == 21 and not diff, f'{n} tables, different {diff}; chain broken {drop}; neutral token keeps the place {neutral}; partial table refused {refused}')


def test_real(root, inv='', tokens='', tag=''):
    n0 = len(ROWS); want = sum(1 for r in NC.read_tsv(tokens) if r['token_id']) if tokens else 99872
    import networkx as nx
    g = os.path.join(root, 'n_series', 'graphs'); n1 = os.path.join(root, 'n_series', 'n01')
    dup = {}; tot = 0
    for f, key in (('edges_cooccurrence.tsv', ('layer', 'source', 'target')), ('edges_transition.tsv', ('layer', 'source', 'target')),
                   ('edges_context.tsv', ('layer', 'source', 'target')), ('composition_incidence.tsv', ('layer', 'source', 'target'))):
        rows = NC.read_tsv(os.path.join(g, f)); c = collections.Counter(tuple(r[k] for k in key) for r in rows); tot += len(rows)
        d = sum(v - 1 for v in c.values() if v > 1)
        if f == 'edges_cooccurrence.tsv': d += sum(1 for r in rows if r['source'] >= r['target'])   # canonical unordered pair: source < target
        dup[f] = d
    claim('NET07', 'No duplicate edges: one row per layer x endpoints (unordered pairs stored once, source < target; directed pairs once per direction)',
          'real: the four edge tables of n_series/graphs', not any(dup.values()), f'{tot} edges; duplicates or non-canonical {dup}')
    den = collections.defaultdict(dict)
    for r in NC.read_tsv(os.path.join(n1, 'n01_denominators.tsv')): den[(r['haplotype'], r['host_motif'])][r['denominator_id']] = int(r['value'])
    bad = []
    for s, d in den.items():
        if d['D_pairs_observed'] + d['D_pairs_zero'] != d['D_pairs_possible']: bad.append((s, 'pairs'))
        if d['D_links_oriented'] + d['D_links_excluded_mixed_orientation'] + d['D_links_excluded_strand_switch'] != d['D_links_total']: bad.append((s, 'links'))
        if d['D_copies_in_segments'] + d['D_copies_mixed_orientation'] != d['D_copies']: bad.append((s, 'copies'))
    pairs = NC.read_tsv(os.path.join(n1, 'n01_pairs.tsv')); pc = collections.Counter((r['haplotype'], r['host_motif']) for r in pairs)
    bad += [(s, 'pair rows') for s, d in den.items() if pc[s] != d['D_pairs_observed']]
    trip = collections.Counter();
    for r in NC.read_tsv(os.path.join(n1, 'n01_triplets.tsv')): trip[(r['haplotype'], r['host_motif'])] += int(r['n'])
    bad += [(s, 'triplet windows') for s, d in den.items() if trip[s] != d['D_triplet_windows']]
    ed = NC.read_tsv(os.path.join(g, 'edges_cooccurrence.tsv')); ec = collections.Counter((r['haplotype'], r['host_motif']) for r in ed)
    bad += [(s, 'L2 edges') for s, d in den.items() if ec[s] != d['D_pairs_observed']]
    tr = NC.read_tsv(os.path.join(g, 'edges_transition.tsv')); tc = collections.Counter()
    for r in tr: tc[(r['haplotype'], r['host_motif'])] += int(r['weight'])
    bad += [(s, 'L3 weights') for s, d in den.items() if tc[s] != d['D_links_oriented']]
    cp = sum(int(r['value']) for r in NC.read_tsv(os.path.join(n1, 'n01_pooled.tsv')) if r['scope'].startswith('pooled') and r['quantity'] == 'copies')
    claim('NET08', 'Denominator closure: observed + zero pairs = possible pairs; oriented + excluded links = links; copies in segments + mixed = copies; '
          'pair rows, triplet windows, L2 edges and L3 edge weights equal their denominators', f'real: n01_denominators.tsv against the tables and graph edges, {len(den)} strata',
          not bad and cp == want, f'{len(bad)} failures {bad[:6]}; pooled copies {cp} (expected {want})')
    rt = []
    for f in sorted(os.listdir(g)):
        if not f.endswith('.graphml'): continue
        G1 = nx.read_graphml(os.path.join(g, f)); tmp = os.path.join(tempfile.gettempdir(), 'rt_' + f); nx.write_graphml(G1, tmp); G2 = nx.read_graphml(tmp); os.remove(tmp)
        same = (sorted(G1.nodes) == sorted(G2.nodes) and sorted(G1.edges) == sorted(G2.edges)
                and all(G1.nodes[n] == G2.nodes[n] for n in G1.nodes) and all(G1.edges[e] == G2.edges[e] for e in G1.edges))
        lay = f.split('_')[0]; edges = [r for r in NC.read_tsv(os.path.join(g, {'L2': 'edges_cooccurrence.tsv', 'L3': 'edges_transition.tsv', 'L4': 'composition_incidence.tsv', 'L5': 'edges_context.tsv'}[lay]))]
        rt.append((f, same, G1.number_of_edges() == len(edges), G1.number_of_nodes(), G1.number_of_edges(), len(edges)))
    claim('NET09', 'GraphML round trip: every layer reads back with the same nodes, edges and attributes, and holds exactly the rows of its edge table',
          'real: networkx read -> write -> read of every n_series/graphs/*.graphml', bool(rt) and all(x[1] and x[2] for x in rt),
          '; '.join(f'{x[0]} nodes {x[3]} edges {x[4]} / table {x[5]} same {x[1]}' for x in rt))
    inf = os.path.join(n1, 'inference', 'n01_strata_support.tsv')
    if os.path.exists(inf):
        sup = NC.read_tsv(inf); el = [r for r in sup if r['eligibility'] == 'ELIGIBLE']
        okp = all(r['null_id'] for r in sup) and all(r['family_id'] and r['min_attainable_p'] for r in el)
        claim('NET10', 'Every eligible test family names its null, family id and smallest attainable P; ineligible strata carry a reason',
              'real: n01_strata_support.tsv', okp and all(r['reason'] for r in sup if r['eligibility'] == 'INELIGIBLE'), f'{len(sup)} family rows, {len(el)} eligible')

    for r in ROWS[n0:]:
        if tag: r['id'] += tag; r['how_tested'] += f' [{os.path.basename(root.rstrip("/"))}]'


def write_claims(path):
    """replace or append the rows of this test; every other line keeps its bytes (no re-quoting)"""
    with open(path, encoding='utf-8', newline='') as fh: lines = fh.read().splitlines(keepends=True)
    cols = lines[0].rstrip('\r\n').split('\t'); nl = '\r\n' if lines[0].endswith('\r\n') else '\n'
    new = {r['id']: '\t'.join(' '.join(str(r.get(c, '')).split()) for c in cols) + nl for r in ROWS}
    if not lines[-1].endswith('\n'): lines[-1] += nl
    out = [new.pop(l.split('\t', 1)[0], l) for l in lines] + list(new.values())
    with open(path, 'w', encoding='utf-8', newline='') as fh: fh.write(''.join(out))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--real', default=''); ap.add_argument('--inv', default='', help='canonical inventory folder: adds the resume check'); ap.add_argument('--no-write', action='store_true'); ap.add_argument('--only', default='')
    ap.add_argument('--copy-tokens', default='', help='the table the --real outputs were made with'); ap.add_argument('--tag', default='', help='suffix of the claim ids of --real (a second set of outputs)')
    A = ap.parse_args()
    for t in (test_mini, test_margins, test_euler_uniform, test_planted, test_null_uniform, test_fwer):
        if not A.only or t.__name__ in A.only.split(','): t()
    if A.inv and (not A.only or 'test_resume' in A.only.split(',')): test_resume(A.inv)
    if A.inv and (not A.only or 'test_tokens' in A.only.split(',')): test_tokens(A.inv)
    if A.real: test_real(A.real, A.inv, A.copy_tokens, A.tag)
    if not A.no_write: write_claims(os.path.join(ROOT, 'tests', 'CLAIMS_RESULTS.tsv'))
    sys.exit(1 if any(r['result'] == 'FAIL' for r in ROWS) else 0)
