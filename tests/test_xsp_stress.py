"""test_xsp_stress.py (SatChain v5.0, 2026-11-27): stress test of the cross-species step (code/xsp_library.py) on planted controls.
It MEASURES the step; it does not tune it (no threshold, no joining rule is changed here).

usage: python -B -P -X utf8 tests/test_xsp_stress.py [--out <dir for the measurement tables>] [--scale] [--real <xsp genomes dir>]
  default         planted cases, expected answers asserted, about 1 minute
  --scale         + 4,000 families per genome with planted pairs inside (time, memory, cap losses); several minutes
  --real DIR      + the real-case regression: DIR/<G>/units.tsv (export of the v4.9b definitions) against tests/xsp_real_regression.tsv

Planted controls (POS- = planted relation that must be found; NEG- = no relation, must stay apart). Expected answers are written next to
each case BEFORE the numbers (see EXPECT). A case marked KNOWN_LIMITATION records behaviour of the current code that the stress test found
and that is reported to the author (not fixed here because it is a threshold or the joining rule): the test prints it and checks that it
is still what it was, so a later change shows up.

2026-11-27 (collinear reading added to xsp_library.py): the default reading is checked byte-identical against the md5 of the code before
the change (DEFAULT_MD5), the added columns are checked present, and the collinear reading is checked on a fresh planted set (seed 31337):
it joins the stretched POS- pairs and no NEG- pair; id_edge_reading = collinear reproduces global_id_if_collinear.

Mutation models
  uniform   substitutions at a rate spread over the whole unit, plus indel events of 1-3 bp (indel bases = 2 % of the unit)
  block     the same number of substitutions concentrated in half of the unit (the other half conserved), as satellite consensuses often are"""
import argparse, collections, contextlib, csv, hashlib, io, itertools, json, os, random, shutil, sys, tempfile, time
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(os.path.dirname(HERE), 'code'); sys.path.insert(0, CODE)
import xsp_library as x, sizerule

S = x.settings()
RULE = [('near_identical', S['near']), ('related_variant', S['variant']), ('homologous_family', S['family'])]
RANKS = {'none': 0, 'broad_lineage': 1, 'homologous_family': 2, 'related_variant': 3, 'near_identical': 4, 'same_motif': 4}
FAILS, KNOWN, ROWS = [], [], collections.defaultdict(list)


def check(ok, what):
    if not ok: FAILS.append(what)
    return ok


def known(cond, what):
    """a recorded limitation of the current code: cond = the limitation is still present"""
    KNOWN.append(('present' if cond else 'NO LONGER PRESENT (behaviour changed: update the report)', what))


# ------------------------------------------------------------------ generators
def rand(n, gc, rng):
    return ''.join(rng.choice('GC') if rng.random() < gc else rng.choice('AT') for _ in range(n))


def mutate(s, sub, rng, indel=0.0, model='uniform', block_frac=0.5, gc=0.5):
    n = len(s); L = list(s); ns = round(sub * n)
    if model == 'uniform': pos = rng.sample(range(n), ns)
    else:
        w = int(n * block_frac); st = rng.randrange(n); win = [(st + i) % n for i in range(w)]; pos = rng.sample(win, min(ns, w))
    for p in pos: L[p] = rng.choice([b for b in 'ACGT' if b != L[p]])
    ni = round(indel * n); done = 0
    while done < ni:
        ln = min(rng.randint(1, 3), ni - done); p = rng.randrange(len(L))
        if rng.random() < 0.5: L[p:p] = list(rand(ln, gc, rng))
        else: del L[p:p + ln]
        done += ln
    return ''.join(L)


def insert(s, L, rng, dup=False, at=None, gc=0.5):
    at = len(s) // 2 if at is None else at
    seg = s[at - L:at] if dup else rand(L, gc, rng)
    return s[:at] + seg + s[at:]


def rotate(s, r): return s[r:] + s[:r]


def expected_type(idt, recip_eff, cov):
    for name, (i, c) in RULE:
        if idt >= i and recip_eff >= c and cov >= c: return name
    if idt >= S['lineage'][0] and cov >= S['lineage'][1]: return 'broad_lineage'
    return 'none'


def U(g, lid, seq, level='family', parent='', family=None, conf=1000):
    c = x.canon(seq); p = sizerule.primitive(c)
    m = sizerule.canonical(p) if len(p) <= S['motif_max'] else ''
    return dict(genome=g, local_id=lid, level=level, parent=parent, family=family or lid, sequence_type='complex', length_bp=len(c), confident_bp=conf,
                n_arrays=1, representative='x|C01', motif=m, sequence_md5=hashlib.md5(c.encode()).hexdigest(), sequence=c)


def pairx(a, b, ga='A', gb='B', added=False):
    return x.pair(U(ga, 'a', a), U(gb, 'b', b), S, added=added)


def share(a, b):
    ka, kb = x.kmers(x.canon(a), S['k']), x.kmers(x.canon(b), S['k'])
    return len(ka & kb) / min(len(ka), len(kb)) if ka and kb else 0.0


def write_genome(gdir, G, rows):
    os.makedirs(os.path.join(gdir, G), exist_ok=True); x.wr(os.path.join(gdir, G, 'units.tsv'), x.UCOLS, rows)


def update(lib, gdir, *add):
    with contextlib.redirect_stdout(io.StringIO()) as f:
        x.cmd_update(argparse.Namespace(lib=lib, genomes_dir=gdir, add=list(add), rebuild_if_changed=False))
    return f.getvalue()


def rd(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter='\t')) if os.path.exists(p) else []


def gid_map(lib): return {(r['genome'], r['local_id']): r for r in rd(os.path.join(lib, 'global_ids.tsv')) if r['level'] == 'family'}


def edge_map(lib):
    d = {}
    for r in rd(os.path.join(lib, 'edges.tsv')): d[frozenset([(r['genome_a'], r['id_a'], r['level_a']), (r['genome_b'], r['id_b'], r['level_b'])])] = r
    return d


# ------------------------------------------------------------------ 1. divergence curve
DIVS = (2, 5, 10, 15, 20, 25, 30, 35); LENS = (100, 225, 700)


def t_divergence(reps):
    """EXPECT: measured identity ~ 100 - substitution % - 2 (indels), slightly higher at high divergence (edit distance finds cheaper paths);
    each edge type = the type its (identity, coverage) gives by the rule; with k = 8 and min_shared 0.15 the prefilter keeps a pair only
    while ~0.15 of the 8-mers survive, i.e. uniform divergence <~ 20 % (0.8^8 = 0.17), so uniform pairs at >= 25 % never reach the alignment."""
    rng = random.Random(101)
    for model in ('uniform', 'block'):
        for L in LENS:
            for d in DIVS:
                for rep in range(reps):
                    a = rand(L, 0.5, rng); b = mutate(a, d / 100, rng, indel=0.02, model=model)
                    e = pairx(a, b); sh = share(a, b)
                    idt, cov, *_ = x.circ_align(*(sorted((x.canon(a), x.canon(b)), key=len)))
                    la, lb = sorted((len(a), len(b))); mult = round(lb / la); ism = 2 <= mult <= 8 and abs(lb - mult * la) <= 0.15 * la
                    et = e['edge_type'] if e else 'none'
                    exp = expected_type(idt, min(1, la * mult / lb) if ism else la / lb, min(1.0, cov))
                    check(et == exp, f'divergence {model} L{L} d{d} rep{rep}: edge {et}, rule says {exp} at identity {idt:.1f}')
                    reach = sh >= S['min_shared']
                    ROWS['divergence'].append(dict(model=model, length=L, planted_sub_pct=d, planted_indel_pct=2, rep=rep, measured_identity=round(idt, 2),
                                                   coverage_of_shorter=round(min(1.0, cov), 3), edge_by_alignment=et, kmer8_share=round(sh, 3),
                                                   passes_prefilter='yes' if reach else 'no', edge_through_step=et if reach else 'none (prefilter)'))
    # the limitation: uniform divergence 25 % at 225 bp reaches the family cut by identity but not the alignment
    u = [r for r in ROWS['divergence'] if r['model'] == 'uniform' and r['planted_sub_pct'] >= 25 and r['edge_by_alignment'] in ('homologous_family', 'broad_lineage')]
    lost = [r for r in u if r['passes_prefilter'] == 'no']
    known(len(u) > 0 and len(lost) / len(u) > 0.5, f'PREFILTER: {len(lost)} of {len(u)} uniform pairs at >= 25 % substitutions with a family / lineage edge by alignment '
                                                    f'never reach the alignment (k = {S["k"]}, min_shared = {S["min_shared"]})')


# ------------------------------------------------------------------ 2. rotation and strand
def t_rotation():
    """EXPECT: identical answers for any start and either strand: exactly identical through export (canon), and the same identity
    (+- 1 point, an indel at the cut of the linear query can cost one edit) and edge type when pair() gets raw rotated sequences."""
    rng = random.Random(202); n_same = n = 0; worst = 0.0
    for L in LENS:
        for d in DIVS:
            for rep in range(3):
                a = rand(L, 0.5, rng); b = mutate(a, d / 100, rng, indel=0.02, model='block')
                e0 = pairx(a, b)
                for r in (rng.randrange(1, len(b)), rng.randrange(1, len(b))):
                    for strand in '+-':
                        b2 = rotate(b, r); b2 = b2 if strand == '+' else x.rc(b2)
                        check(x.canon(b2) == x.canon(b), 'canon not rotation / strand free')
                        e1 = pairx(a, b2); n += 1
                        raw = x.pair(dict(genome='A', local_id='a', length_bp=len(a), sequence=a), dict(genome='B', local_id='b', length_bp=len(b2), sequence=b2), S, added=False)
                        t0 = e0['edge_type'] if e0 else 'none'; t1 = e1['edge_type'] if e1 else 'none'; t2 = raw['edge_type'] if raw else 'none'
                        i0 = e0['identity'] if e0 else None; i2 = raw['identity'] if raw else None
                        dlt = abs(i0 - i2) if (i0 is not None and i2 is not None) else 0.0; worst = max(worst, dlt)
                        check(t0 == t1 and (e0 or {}).get('identity') == (e1 or {}).get('identity'), f'rotation via canon changed the answer L{L} d{d}')
                        same = t0 == t2 and dlt <= 1.0; n_same += same
                        ROWS['rotation'].append(dict(length=L, planted_sub_pct=d, rotation=r, strand=strand, edge_unrotated=t0, identity_unrotated=i0,
                                                     edge_canon=t1, edge_raw_rotated=t2, identity_raw_rotated=i2, abs_identity_difference=round(dlt, 2)))
    # DEFECT found by this test (reported, not fixed: the fix is a choice of identity definition for the author): the identity of a pair
    # depends on where the shorter unit is cut (its canonical rotation): an indel that falls at the cut costs nothing, elsewhere it costs its
    # length. Through export every unit is canonical, so a given pair always gets the same answer, but two equally diverged pairs can get
    # different edges. Real case: GarSat115-MacSat03 = 62.3 to 77.7 % over the cuts of GarSat115; the step reads 76.6 (homologous_family).
    known(n_same < n, f'CUT DEPENDENCE: {n - n_same} of {n} raw rotated / reverse-complemented pairs change edge type or identity by > 1 point '
                      f'(worst {worst:.2f} points): the identity depends on the cut of the shorter unit')
    ROWS['summary'].append(dict(case='POS- rotation / strand', result=f'{n_same} of {n} raw rotated pairs same type and identity within 1 point; worst identity difference {worst:.2f}; canon path identical'))


# ------------------------------------------------------------------ 3. length variants
def t_length():
    """EXPECT: n-mer of the unit (copies 3 % diverged), n = 2..8: length_multiple = n, edge near / variant; n = 10 is outside the rule:
    no multiple, at most broad_lineage. Insertion of 10 / 20 / 30 % at one site: identity ~ 1 - ins / (L + ins) = 90.9 / 83.3 / 76.9 ->
    related_variant / homologous_family / homologous_family (reciprocal coverage 0.91 / 0.83 / 0.77)."""
    rng = random.Random(303); a = rand(225, 0.5, rng)
    for n in (2, 3, 4, 5, 6, 7, 8, 10):
        big = ''.join(mutate(a, 0.03, rng) for _ in range(n)); e = pairx(a, big); et = e['edge_type'] if e else 'none'
        ok = (e and e['length_multiple'] == n and et in ('near_identical', 'related_variant')) if n <= 8 else (et in ('none', 'broad_lineage'))
        check(ok, f'n-mer {n}x: {e}')
        ROWS['length'].append(dict(case=f'POS- {n}-mer', identity=e and e['identity'], edge=et, length_multiple=e and e['length_multiple'],
                                   reciprocal_coverage=e and e['reciprocal_coverage'], kmer8_share=round(share(a, big), 3)))
    # measured: the identity counts the inserted bases fully, partly or not at all depending on the cut of the shorter unit (see the
    # rotation case), so the edge is bounded by the reciprocal coverage (0.91 -> variant at most; 0.83, 0.77 -> family / variant) and must be
    # at least homologous_family. A tandem internal duplication can cost nothing at all (identity 100 at 20 and 30 %).
    for f, cap in ((0.10, 'near_identical'), (0.20, 'related_variant'), (0.30, 'homologous_family')):
        for dup in (False, True):
            b = insert(a, round(f * 225), rng, dup=dup); e = pairx(a, b); et = e['edge_type'] if e else 'none'
            check(RANKS['homologous_family'] <= RANKS[et] <= RANKS[cap], f'insertion {f:.0%} dup={dup}: {et}, expected homologous_family .. {cap}')
            ROWS['length'].append(dict(case=f'POS- one {"duplication" if dup else "insertion"} of {f:.0%}', identity=e and e['identity'], edge=et, length_multiple=e and e['length_multiple'],
                                       reciprocal_coverage=e and e['reciprocal_coverage'], kmer8_share=round(share(a, b), 3)))


# ------------------------------------------------------------------ 4. NEG- controls
def t_neg(npairs):
    """EXPECT: random units of the same length (225) and the same GC never get an edge above broad_lineage, at 50 % and 30 % GC; and none
    passes the prefilter. AT-rich / low-complexity units (shared composition, unrelated order) may pass the prefilter; they must still never
    get an edge above broad_lineage. (AC)n-like units: same_motif only with the same primitive motif ((AC)n = (GT)n = (CA)n), nothing with (AG)n."""
    rng = random.Random(404)
    for label, gc in (('NEG- random GC50', 0.5), ('NEG- random GC30 (GarSat03-like)', 0.305), ('NEG- AT-rich GC20', 0.2), ('NEG- AT-rich GC10', 0.1)):
        cnt = collections.Counter(); reach = 0; ids = []
        for _ in range(npairs):
            a, b = rand(225, gc, rng), rand(225, gc, rng); e = pairx(a, b); et = e['edge_type'] if e else 'none'; cnt[et] += 1
            reach += share(a, b) >= S['min_shared']; ids.append(x.circ_align(x.canon(a), x.canon(b))[0])
        above = sum(v for k, v in cnt.items() if RANKS[k] > RANKS['broad_lineage'])
        check(above == 0, f'{label}: {above} of {npairs} pairs above broad_lineage')
        ids.sort()
        ROWS['neg'].append(dict(case=label, pairs=npairs, edges=dict(cnt), above_lineage=above, pass_prefilter=reach, identity_median=round(ids[len(ids) // 2], 1),
                                identity_max=round(ids[-1], 1), identity_p95=round(ids[int(0.95 * len(ids))], 1)))
    # low complexity: shared composition, unrelated order: random words over a 3-letter / skewed alphabet and short-motif mosaics
    for label, gen in (('NEG- low-complexity AAT/ATT mosaic', lambda: ''.join(rng.choice(['AAT', 'ATT', 'AAAT', 'TTA']) for _ in range(70))[:225]),
                       ('NEG- A/T only', lambda: ''.join(rng.choice('AT') for _ in range(225)))):
        cnt = collections.Counter(); reach = 0; ids = []
        for _ in range(npairs):
            a, b = gen(), gen(); e = pairx(a, b); et = e['edge_type'] if e else 'none'; cnt[et] += 1; reach += share(a, b) >= S['min_shared']
            ids.append(x.circ_align(x.canon(a), x.canon(b))[0])
        above = sum(v for k, v in cnt.items() if RANKS[k] > RANKS['broad_lineage']); ids.sort()
        ROWS['neg'].append(dict(case=label, pairs=npairs, edges=dict(cnt), above_lineage=above, pass_prefilter=reach, identity_median=round(ids[len(ids) // 2], 1),
                                identity_max=round(ids[-1], 1), identity_p95=round(ids[int(0.95 * len(ids))], 1)))
        known(above > 0, f'{label}: {above} of {npairs} unrelated low-complexity pairs get an edge above broad_lineage (types {dict(cnt)}); '
                         f'{reach} pass the prefilter')
    # tandem (AC)n-like through the step
    d = tempfile.mkdtemp(prefix='xsps_'); g = os.path.join(d, 'g'); lib = os.path.join(d, 'lib')
    try:
        write_genome(g, 'A', [U('A', 'A_AC', 'AC' * 112), U('A', 'A_AG', 'AG' * 112), U('A', 'A_AAT', 'AAT' * 75)])
        impure = list('GT' * 112)
        for p in (20, 90, 150): impure[p] = 'A'
        write_genome(g, 'B', [U('B', 'B_CA', 'CA' * 113), U('B', 'B_GT_impure', ''.join(impure)), U('B', 'B_ATT', 'ATT' * 75), U('B', 'B_AGG', 'AGG' * 75)])
        update(lib, g, 'A'); update(lib, g, 'B'); E = edge_map(lib); G = gid_map(lib)
        got = {(next(iter(k - {k_ for k_ in k if k_[0] == 'B'}))[1], next(iter(k - {k_ for k_ in k if k_[0] == 'A'}))[1]): (v['edge_type'], v['identity']) for k, v in E.items()}
        check(got.get(('A_AC', 'B_CA'), ('',))[0] == 'same_motif', f'(AC)n vs (CA)n: {got}')
        check(got.get(('A_AAT', 'B_ATT'), ('',))[0] == 'same_motif', '(AAT)n vs (ATT)n (reverse complement) not same_motif')
        check(not any(k in got for k in (('A_AG', 'B_CA'), ('A_AC', 'B_AGG'), ('A_AG', 'B_AGG'))), f'motif false edge: {got}')
        ROWS['summary'].append(dict(case='NEG-/POS- simple motifs', result=f'edges {got}; global ids: ' + ', '.join(f'{k[1]}={v["global_id"]}' for k, v in sorted(G.items()))))
        known(('A_AC', 'B_GT_impure') not in got or got[('A_AC', 'B_GT_impure')][0] != 'same_motif',
              f'(AC)n vs an (AC)n with 3 substitutions: {got.get(("A_AC", "B_GT_impure"), "no edge")} (an impure motif repeat leaves the motif path and needs the k-mer path; '
              f'the (AC)n unit is not in the k-mer index because it has a motif)')
        fam = {k[1]: v['global_id'] for k, v in G.items()}
        ROWS['summary'].append(dict(case='impure (AC)n global id', result=f'A_AC {fam.get("A_AC")} vs B_GT_impure {fam.get("B_GT_impure")}; B_CA {fam.get("B_CA")}'))
    finally: shutil.rmtree(d, ignore_errors=True)


# ------------------------------------------------------------------ 5. founder / chaining / ambiguity
def chain_triplet(rng, L=225):
    """A, B, C with A-B ~ 80, B-C ~ 80, A-C ~ 65 (block model: B differs from A in one half, C from B in the other half)"""
    while True:
        A = rand(L, 0.4, rng); h = L // 2
        Bl = list(A)
        for p in rng.sample(range(0, h), round(0.20 * L)): Bl[p] = rng.choice([c for c in 'ACGT' if c != Bl[p]])
        B = ''.join(Bl); Cl = list(B)
        for p in rng.sample(range(h, L), round(0.20 * L)): Cl[p] = rng.choice([c for c in 'ACGT' if c != Cl[p]])
        C = ''.join(Cl)
        ab, bc, ac = (x.circ_align(p, q)[0] for p, q in ((A, B), (B, C), (A, C)))
        if 78 <= ab <= 83 and 78 <= bc <= 83 and 60 <= ac <= 70 and min(share(A, B), share(B, C)) >= S['min_shared']: return A, B, C, (ab, bc, ac)


def t_founder():
    """EXPECT
      chaining   A-B 80, B-C 80, A-C 65, added A, B, C: B joins A's global family (founder linked); C does NOT (its only family-level link
                 is to B, a non-founder, and 1 of 2 members is not 'more than half and at least two') -> C new, with A's id in also_links.
      ambiguity  two Gar families G1, G2 (unrelated to each other) each ~76 % to one Mac family M: M gets status 'ambiguous' (two founders,
                 same rank, identity within 2 points), its global id = the better one, the other in also_links; not silently 'assigned'.
      subfamily  a Mac family M2 76 % to a SUBFAMILY of Gar family G3 only (G3's family representative unrelated): an edge family-subfamily is
                 written; M2 gets a NEW global id (only family-family edges assign ids) and nothing in also_links."""
    rng = random.Random(505); d = tempfile.mkdtemp(prefix='xsps_'); res = {}
    try:
        A, B, C, ids = chain_triplet(rng)
        g = os.path.join(d, 'g1'); lib = os.path.join(d, 'lib1')
        for G, s in (('A', A), ('B', B), ('C', C)): write_genome(g, G, [U(G, f'{G}Sat01', s)])
        for G in 'ABC': update(lib, g, G)
        gm = gid_map(lib); E = edge_map(lib)
        ga, gb, gc_ = (gm[(G, f'{G}Sat01')] for G in 'ABC')
        check(ga['global_id'] == gb['global_id'] and gc_['global_id'] != ga['global_id'], f'chaining: A {ga["global_id"]} B {gb["global_id"]} C {gc_["global_id"]} {gc_["status"]}')
        res['chaining'] = (f'planted identities A-B {ids[0]:.1f} B-C {ids[1]:.1f} A-C {ids[2]:.1f}; edges: ' + '; '.join(f'{"-".join(sorted(t[0] for t in k))} {v["edge_type"]} {v["identity"]}' for k, v in E.items())
                           + f'; global ids A {ga["global_id"]} B {gb["global_id"]} ({gb["status"]}) C {gc_["global_id"]} ({gc_["status"]}; also_links {gc_["also_links"] or "-"})')
        # order C, B, A of the same three: C founder, B joins C, A links to B only -> A new
        lib2 = os.path.join(d, 'lib1r')
        for G in 'CBA': update(lib2, g, G)
        gm2 = gid_map(lib2); res['chaining reversed'] = ' '.join(f'{G} {gm2[(G, G + "Sat01")]["global_id"]} ({gm2[(G, G + "Sat01")]["status"]})' for G in 'CBA')
        # ambiguity
        while True:
            M = rand(225, 0.4, rng); h = 112
            G1 = list(M); G2 = list(M)
            for p in rng.sample(range(0, h), 52): G1[p] = rng.choice([c for c in 'ACGT' if c != G1[p]])
            for p in rng.sample(range(h, 225), 52): G2[p] = rng.choice([c for c in 'ACGT' if c != G2[p]])
            G1, G2 = ''.join(G1), ''.join(G2)
            i1, i2, i12 = x.circ_align(M, G1)[0], x.circ_align(M, G2)[0], x.circ_align(G1, G2)[0]
            if 75.5 <= i1 <= 78 and 75.5 <= i2 <= 78 and abs(i1 - i2) < 1.5 and i12 < 70 and min(share(M, G1), share(M, G2)) >= S['min_shared']: break
        # subfamily-only
        G3fam = rand(225, 0.4, rng); G3sub = rand(225, 0.4, rng); M2 = list(G3sub)
        for p in rng.sample(range(0, 112), 52): M2[p] = rng.choice([c for c in 'ACGT' if c != M2[p]])
        M2 = ''.join(M2)
        g = os.path.join(d, 'g2'); lib = os.path.join(d, 'lib2')
        write_genome(g, 'Gar', [U('Gar', 'G1', G1, conf=900), U('Gar', 'G2', G2, conf=800), U('Gar', 'G3', G3fam, conf=700),
                                U('Gar', 'G3.V2', G3sub, level='subfamily', parent='G3', family='G3')])
        write_genome(g, 'Mac', [U('Mac', 'M', M, conf=900), U('Mac', 'M2', M2, conf=500)])
        update(lib, g, 'Gar'); update(lib, g, 'Mac'); gm = gid_map(lib); E = edge_map(lib)
        m = gm[('Mac', 'M')]; m2 = gm[('Mac', 'M2')]
        check(m['status'] == 'ambiguous' and m['also_links'], f'ambiguity: M {m}')
        res['ambiguity'] = (f'M-G1 {i1:.1f}, M-G2 {i2:.1f}, G1-G2 {i12:.1f}; M -> {m["global_id"]} status {m["status"]} also_links {m["also_links"]}; '
                            f'G1 {gm[("Gar", "G1")]["global_id"]}, G2 {gm[("Gar", "G2")]["global_id"]}; edges M: '
                            + '; '.join(f'{v["id_a"]} {v["edge_type"]} {v["identity"]} ambiguous={v["ambiguous"]}' for k, v in E.items() if v['id_b'] == 'M'))
        sub_e = [v for v in E.values() if v['id_b'] == 'M2']
        check(m2['status'] == 'new' and any(v['id_a'] == 'G3.V2' and v['level_a'] == 'subfamily' for v in sub_e), f'subfamily-only: {m2} {sub_e}')
        res['subfamily only'] = (f'M2 edges: ' + '; '.join(f'{v["id_a"]} ({v["level_a"]}) {v["edge_type"]} {v["identity"]}' for v in sub_e)
                                 + f'; M2 global id {m2["global_id"]} status {m2["status"]} also_links "{m2["also_links"]}"')
        known(m2['status'] == 'new' and not m2['also_links'], 'SUBFAMILY-ONLY: a family whose only homologous_family link is to a subfamily / letter of another genome gets a new '
                                                              'global id and no also_links entry (the link stays only in edges.tsv)')
    finally: shutil.rmtree(d, ignore_errors=True)
    for k, v in res.items(): ROWS['summary'].append(dict(case=f'founder rule: {k}', result=v))


# ------------------------------------------------------------------ 6. order dependence
def three_genomes(rng, n_private=15):
    """A, B, C: 5 families shared by all three (90-95 %), one chain (A-B-C, 80/80/65), one ambiguous Mac-like family (C 76 % to two A
    families), private families"""
    rows = {G: [] for G in 'ABC'}; truth = []
    for i in range(5):
        s = rand(225, 0.4, rng)
        for G in 'ABC': rows[G].append(U(G, f'{G}_sh{i}', mutate(s, 0.05, rng, model='block'), conf=5000 - i))
        truth.append(('shared', [f'{G}_sh{i}' for G in 'ABC']))
    A, B, C, _ = chain_triplet(rng)
    for G, s in zip('ABC', (A, B, C)): rows[G].append(U(G, f'{G}_ch', s, conf=3000))
    for G in 'ABC':
        for i in range(n_private): rows[G].append(U(G, f'{G}_p{i}', rand(rng.choice((180, 225, 360)), 0.4, rng), conf=100 + i))
    return rows


def partition(lib):
    p = collections.defaultdict(set)
    for (G, lid), r in gid_map(lib).items(): p[r['global_id']].add(lid)
    return {frozenset(v) for v in p.values()}


def t_order():
    """EXPECT: the 5 shared families form one global family of 3 in every order; private families stay alone; the chain A-B-C splits
    depending on which genome comes first or second (the founder rule): with B first, A and C both join B (each 80 % to the founder),
    otherwise the end genome added last is left out. So exactly the chain families change; nothing else."""
    rng = random.Random(606); d = tempfile.mkdtemp(prefix='xsps_'); g = os.path.join(d, 'g')
    try:
        rows = three_genomes(rng)
        for G in 'ABC': write_genome(g, G, rows[G])
        parts = {}
        for order in itertools.permutations('ABC'):
            lib = os.path.join(d, 'lib_' + ''.join(order))
            for G in order: update(lib, g, G)
            parts[''.join(order)] = partition(lib)
        allsets = set().union(*parts.values()); common = set.intersection(*[set(p) for p in parts.values()])
        varying = sorted({lid for s in allsets - common for lid in s})
        shared_ok = all(any({f'{G}_sh{i}' for G in 'ABC'} == s for s in p) for p in parts.values() for i in range(5))
        check(shared_ok, 'order: the 5 shared families are not one 3-genome global family in every order')
        check(set(varying) <= {'A_ch', 'B_ch', 'C_ch'}, f'order: families outside the planted chain depend on the order: {varying}')
        for o, p in parts.items():
            ch = sorted([sorted(s) for s in p if s & {'A_ch', 'B_ch', 'C_ch'}])
            ROWS['order'].append(dict(order=o, chain_partition=' | '.join('+'.join(s) for s in ch), n_global_families=len(p)))
        ROWS['summary'].append(dict(case='order (3 synthetic genomes, 6 orders)', result=f'families whose grouping depends on the order: {varying or "none"} '
                                                                                         f'of {len({lid for s in allsets for lid in s})}'))
    finally: shutil.rmtree(d, ignore_errors=True)


# ------------------------------------------------------------------ 6b. the default reading is unchanged by the collinear columns (2026-11-27)
OLD_ECOLS = ['genome_a', 'id_a', 'genome_b', 'id_b', 'level_a', 'level_b', 'edge_type', 'identity', 'reciprocal_coverage', 'coverage_of_shorter', 'length_a', 'length_b',
             'length_multiple', 'strand', 'rotation_bp', 'shared_kmer_share', 'copy_support', 'method', 'ambiguous', 'release']
OLD_GCOLS = ['global_id', 'genome', 'local_id', 'level', 'local_family', 'status', 'founder', 'evidence', 'also_links', 'release_added', 'successor']
# md5 of edges.tsv / global_ids.tsv / bridges.tsv projected on the columns of the code BEFORE the collinear reading was added
# (xsp_library.py md5 57387fcb34d3a6058272f69032c704cd, 2026-11-27), on the three synthetic genomes of t_order (seed 606), order A, B, C
DEFAULT_MD5 = {'edges.tsv': '6614586fc205dd18d7e69e97b7cd8a0a', 'global_ids.tsv': 'a765114b8df635f2b28d350e971f6893', 'bridges.tsv': 'dd682747683abf8baede18b115146901'}


def projected_md5(lib):
    out = {}
    for f, cols in (('edges.tsv', OLD_ECOLS), ('global_ids.tsv', OLD_GCOLS), ('bridges.tsv', ['release', 'genome', 'local_id', 'links', 'note'])):
        rows = rd(os.path.join(lib, f)); txt = '\t'.join(cols) + '\n' + ''.join('\t'.join(r.get(c, '') for c in cols) + '\n' for r in rows)
        out[f] = hashlib.md5(txt.encode()).hexdigest()
    return out


def t_default_unchanged():
    """EXPECT: with the default settings (id_edge_reading = standard) the columns and rows of the code before 2026-11-27 are byte-identical"""
    rng = random.Random(606); d = tempfile.mkdtemp(prefix='xsps_'); g = os.path.join(d, 'g'); lib = os.path.join(d, 'lib')
    try:
        rows = three_genomes(rng)
        for G in 'ABC': write_genome(g, G, rows[G])
        for G in 'ABC': update(lib, g, G)
        got = projected_md5(lib)
        print('  default-reading md5:', got)
        if DEFAULT_MD5: check(got == DEFAULT_MD5, f'default reading changed: {got} vs {DEFAULT_MD5}')
        ROWS['summary'].append(dict(case='default reading unchanged', result=str(got == DEFAULT_MD5) if DEFAULT_MD5 else f'md5 {got}'))
        return lib, d
    except Exception:
        shutil.rmtree(d, ignore_errors=True); raise


def t_collinear(lib):
    """EXPECT (collinear reading, added 2026-11-27):
      columns   edges.tsv has the 11 added columns, global_ids.tsv has global_id_if_collinear / status_if_collinear, filled on every row
      fresh set a planted set with a seed never used for tuning (seed 31337): collinear reading joins >= 90 % of the stretched POS- pairs
                (10-20 % substitutions + one or two insertion / duplication events), at least as many as the standard reading on the
                '20 % + 25 bp' cells, and joins NO NEG- pair (random, AT-rich, low-complexity mosaics, A/T only, shuffled)
      full count identity_full_count (rotation window) is within 0.5 points of the exact minimum over every rotation in >= 95 % of pairs
      switch    id_edge_reading = collinear gives, in global_id, the grouping that the standard run wrote in global_id_if_collinear"""
    E = rd(os.path.join(lib, 'edges.tsv')); Gr = rd(os.path.join(lib, 'global_ids.tsv'))
    miss = [c for c in x.ECOLS if c not in E[0]] + [c for c in ('global_id_if_collinear', 'status_if_collinear') if c not in Gr[0]]
    check(not miss, f'added columns missing: {miss}')
    check(all(r['global_id_if_collinear'] for r in Gr), 'global_id_if_collinear empty on some rows')
    check(all(r['edge_type_collinear'] for r in E), 'edge_type_collinear empty on some edges')
    P, N = x.planted_set(31337, reps=5); St = collections.Counter(); Co = collections.Counter(); Nt = collections.Counter(); neg_c = neg_s = 0
    for name, fam_, a, b in P:
        e = pairx(a, b, added=True)
        if not fam_ or ('insertion' not in name and 'duplication' not in name): continue
        Nt[name] += 1; Co[name] += bool(e and RANKS.get(e['edge_type_collinear'], 0) >= 2); St[name] += bool(e and RANKS[e['edge_type']] >= 2)
    for name, a, b in N:
        e = pairx(a, b, added=True); neg_c += bool(e and RANKS.get(e['edge_type_collinear'], 0) >= 2); neg_s += bool(e and RANKS[e['edge_type']] >= 2)
    rec = sum(Co.values()) / sum(Nt.values()); rec_s = sum(St.values()) / sum(Nt.values())
    c25 = sum(v for k, v in Co.items() if '20 %' in k and '25 bp' in k); s25 = sum(v for k, v in St.items() if '20 %' in k and '25 bp' in k)
    check(rec >= 0.9, f'collinear recall on stretched POS- (fresh set) {rec:.3f} < 0.9')
    check(c25 >= s25, f'collinear reading joins fewer 20 % + 25 bp pairs than the standard ({c25} vs {s25})')
    check(neg_c == 0, f'collinear reading joined {neg_c} of {len(N)} NEG- pairs (fresh set)')
    ROWS['summary'].append(dict(case='collinear reading, fresh planted set (seed 31337)', result=f'stretched POS- joined: collinear {rec:.3f}, standard {rec_s:.3f}; '
                                f'20 % + 25 bp: collinear {c25}, standard {s25} of {sum(v for k, v in Nt.items() if "20 %" in k and "25 bp" in k)}; NEG- joined: collinear {neg_c}, standard {neg_s} of {len(N)}'))
    # full count against the exact minimum over every rotation
    rng = random.Random(77); dif = []
    for _ in range(40):
        a = rand(225, 0.4, rng); b = insert(mutate(a, rng.choice((0.05, 0.15, 0.25)), rng, indel=0.02), rng.choice((0, 5, 13, 25)), rng, at=rng.randrange(40, 180))
        e = pairx(a, b, added=True)
        if not e: continue
        q, t = sorted((x.canon(a), x.canon(b)), key=len); Q = q if e['strand'] == '+' else x.rc(q)
        ex = min(x.edlib.align(Q, t[r:] + t[:r], mode='NW')['editDistance'] for r in range(len(t))); exact = 100 * (1 - ex / max(len(Q), len(t)))
        dif.append(e['identity_full_count'] - exact)
    good = sum(1 for d_ in dif if abs(d_) <= 0.5) / len(dif)
    check(good >= 0.95, f'identity_full_count within 0.5 of the exact value in only {good:.2f} of pairs (max diff {max(dif):.2f})')
    ROWS['summary'].append(dict(case='identity_full_count vs exact minimum over rotations', result=f'{good:.2f} of {len(dif)} pairs within 0.5 points; max difference {max(dif):.2f}'))
    # switch: id_edge_reading = collinear
    d = tempfile.mkdtemp(prefix='xsps_'); g = os.path.join(d, 'g'); l1, l2 = os.path.join(d, 'std'), os.path.join(d, 'col'); old = x.settings
    try:
        rows = three_genomes(random.Random(606))
        for G in 'ABC': write_genome(g, G, rows[G])
        for G in 'ABC': update(l1, g, G)
        x.settings = lambda: dict(old(), id_edge_reading='collinear')
        for G in 'ABC': update(l2, g, G)
        def part(lib_, col):
            p = collections.defaultdict(set)
            for r in rd(os.path.join(lib_, 'global_ids.tsv')):
                if r['level'] == 'family': p[r[col]].add(r['local_id'])
            return {frozenset(v) for v in p.values()}
        check(part(l2, 'global_id') == part(l1, 'global_id_if_collinear'), 'id_edge_reading = collinear does not reproduce global_id_if_collinear')
        check(part(l2, 'global_id') == part(l2, 'global_id_if_collinear'), 'collinear run: side column differs from global_id')
    finally:
        x.settings = old; shutil.rmtree(d, ignore_errors=True)


# ------------------------------------------------------------------ 7. stretch: one insertion / internal duplication
def t_stretch(reps):
    """EXPECT (author's 'stretching'): one site with an insertion of L bp in a unit of 225 bp, plus s % substitutions. The step's identity
    counts every inserted base: identity ~ 100 * (1 - (s*225 + L) / (225 + L)). Substitutions alone at 15 % keep homologous_family (85 %
    ~ boundary of variant); one 25-bp insertion on top drops identity to ~76.5 -> still family; at 20 % substitutions + 25 bp -> ~72 -> broad_lineage
    although the substitution level alone (~80) is family. This is measured and reported (KNOWN_LIMITATION), not changed."""
    rng = random.Random(707)
    for sub in (5, 10, 15, 20):
        for L in (0, 5, 10, 15, 25):
            for dup in ((False,) if L == 0 else (False, True)):
                for rep in range(reps):
                    a = rand(225, 0.4, rng); b0 = mutate(a, sub / 100, rng, model='uniform')
                    b = insert(b0, L, rng, dup=dup, at=rng.randrange(40, 180)) if L else b0
                    e0 = pairx(a, b0); e = pairx(a, b)
                    t0 = e0['edge_type'] if e0 else 'none'; t1 = e['edge_type'] if e else 'none'
                    ROWS['stretch'].append(dict(sub_pct=sub, insertion_bp=L, kind='duplication' if dup else ('insertion' if L else '-'), rep=rep,
                                                identity_without=e0 and e0['identity'], edge_without=t0, identity_with=e and e['identity'], edge_with=t1,
                                                reciprocal_coverage_with=e and e['reciprocal_coverage'], kmer8_share_with=round(share(a, b), 3)))
    drops = [r for r in ROWS['stretch'] if r['insertion_bp'] and RANKS[r['edge_without']] >= RANKS['homologous_family'] > RANKS[r['edge_with']]]
    known(len(drops) > 0, f'STRETCH: {len(drops)} planted pairs are homologous_family or closer by substitutions alone and fall below the family cut '
                          f'with ONE insertion / duplication event (e.g. ' + '; '.join(f'{r["sub_pct"]} % subs + {r["insertion_bp"]} bp {r["kind"]}: {r["identity_without"]} -> {r["identity_with"]}'
                                                                                  for r in drops[:3]) + ')')


# ------------------------------------------------------------------ 8. scale (optional)
def t_scale(nfam=4000, out=None):
    """EXPECT: 4,000 families per genome (plus their subfamily and letter units: 1 + 1 + 1 per family, as the real library has ~3 units per
    family) with 100 planted pairs (90-95 % block model) and 50 at ~80 %: every planted pair is found; time and memory recorded; the per-level
    candidate cap (40) loses no planted pair. A crowd of 300 AT-rich families per genome makes the cap bite on purpose."""
    import psutil; rng = random.Random(808); d = tempfile.mkdtemp(prefix='xsps_'); g = os.path.join(d, 'g'); lib = os.path.join(d, 'lib'); res = {}
    try:
        rows = {'Gar': [], 'Mac': []}; planted = []
        for i in range(nfam):
            for G in ('Gar', 'Mac'):
                if i < 150:
                    pass
                else:
                    s = rand(rng.choice((150, 180, 213, 226, 360, 700)), 0.2 if i < 450 else 0.4, rng)
                    rows[G].append(U(G, f'{G}F{i}', s, conf=nfam - i))
                    rows[G].append(U(G, f'{G}F{i}.V1', mutate(s, 0.03, rng), 'subfamily', f'{G}F{i}', f'{G}F{i}'))
                    rows[G].append(U(G, f'{G}F{i}.V1.L01', mutate(s, 0.03, rng), 'letter', f'{G}F{i}.V1', f'{G}F{i}'))
            if i < 150:
                s = rand(226, 0.3 if i % 2 else 0.4, rng); t = mutate(s, 0.06 if i < 100 else 0.20, rng, model='block', indel=0.01)
                for G, q in (('Gar', s), ('Mac', t)):
                    rows[G].append(U(G, f'{G}F{i}', q, conf=nfam - i)); rows[G].append(U(G, f'{G}F{i}.V1', mutate(q, 0.03, rng), 'subfamily', f'{G}F{i}', f'{G}F{i}'))
                    rows[G].append(U(G, f'{G}F{i}.V1.L01', mutate(q, 0.03, rng), 'letter', f'{G}F{i}.V1', f'{G}F{i}'))
                planted.append((f'GarF{i}', f'MacF{i}'))
        for G in rows: write_genome(g, G, rows[G])
        pr = psutil.Process(); t0 = time.time(); m0 = pr.memory_info().rss
        update(lib, g, 'Gar'); t1 = time.time(); update(lib, g, 'Mac'); t2 = time.time(); m1 = pr.memory_info().rss
        gm = gid_map(lib); found = sum(gm[('Gar', a)]['global_id'] == gm[('Mac', b)]['global_id'] for a, b in planted)
        # cap: recompute the fast pass for the Mac family units and count candidates beyond the cap
        lost = cap_losses(rd(os.path.join(lib, 'units.tsv')), 'Mac', planted_pairs={(b, a) for a, b in planted})
        res = dict(families_per_genome=nfam, units_per_genome=len(rows['Gar']), wall_s_first=round(t1 - t0, 1), wall_s_second=round(t2 - t1, 1),
                   rss_growth_MB=round((m1 - m0) / 2**20), planted_pairs=len(planted), planted_pairs_same_global_id=found, **lost)
        check(found == len(planted), f'scale: {found} of {len(planted)} planted pairs share a global id')
        check(lost['planted_lost_to_cap'] == 0, f'scale: planted pairs lost to the cap: {lost}')
    finally: shutil.rmtree(d, ignore_errors=True)
    ROWS['scale'].append(res)


def cap_losses(units, G, planted_pairs=None):
    """the fast pass of cmd_update replayed for the units of genome G against the units of the other genomes: how many candidates each
    unit has per level before the cap, and how many of the cut ones would have given an edge"""
    lib = [u for u in units if u['genome'] != G]; new = [u for u in units if u['genome'] == G]
    index = collections.defaultdict(list); ksets = {}
    for i, r in enumerate(lib):
        if r['motif']: continue
        ks = x.kmers(r['sequence'], S['k']); ksets[i] = ks
        for k_ in ks: index[k_].append(i)
    over = cut_edges = cut_fam_edges = cut_fam_long = planted_lost = over_long = 0; worst = (0, ''); long_ex = []
    for r in new:
        if r['motif']: continue
        ks = x.kmers(r['sequence'], S['k']); hit = collections.Counter()
        for k_ in ks:
            for i in index.get(k_, ()): hit[i] += 1
        cands = sorted(((i, n / min(len(ks), len(ksets[i]))) for i, n in hit.items() if n / min(len(ks), len(ksets[i])) >= S['min_shared']), key=lambda kv: (-kv[1], kv[0]))
        seen = collections.Counter(); cut = []
        for i, sh in cands:
            if seen[lib[i]['level']] < S['max_candidates']: seen[lib[i]['level']] += 1
            else: cut.append(i)
        if len(cands) > worst[0]: worst = (len(cands), r['local_id'])
        if cut:
            over += 1; over_long += int(r['length_bp']) >= 100
            for i in cut:
                v = x.pair(lib[i], r, S, added=False)
                if v:
                    cut_edges += 1; fe = lib[i]['level'] == 'family' and r['level'] == 'family' and RANKS[v['edge_type']] >= 2; cut_fam_edges += fe
                    if fe and min(int(lib[i]['length_bp']), int(r['length_bp'])) >= 100:
                        cut_fam_long += 1
                        if len(long_ex) < 8: long_ex.append(f'{r["local_id"]}-{lib[i]["local_id"]} {v["edge_type"]} {v["identity"]}')
                    if planted_pairs and (r['local_id'], lib[i]['local_id']) in planted_pairs: planted_lost += 1
    return dict(units_over_cap=over, units_ge100bp_over_cap=over_long, edges_lost_to_cap=cut_edges, family_level_family_edges_lost_to_cap=cut_fam_edges,
                of_which_both_units_ge100bp=cut_fam_long, examples_ge100bp=';'.join(long_ex) or '-', planted_lost_to_cap=planted_lost, most_candidates=f'{worst[0]} ({worst[1]})')


# ------------------------------------------------------------------ 9. real-case regression
REAL = [('Gar', 'GarSat03', 'Mac', 'MacSat03'), ('Gar', 'GarSat04', 'Mac', 'MacSat06'), ('Gar', 'GarSat04', 'Mac', 'MacSat20001'),
        ('Mac', 'MacSat03', 'Gar', 'GarSat115'), ('Gar', 'GarSat03', 'Gar', 'GarSat04'), ('Gar', 'GarSat03', 'Gar', 'GarSat115'), ('Gar', 'GarSat03', 'Mac', 'MacSat162')]


def t_real(gdir):
    """compares pair() on the exported v4.9b family representatives with tests/xsp_real_regression.tsv (known answers, not tuned)"""
    reg = {(r['genome_a'], r['id_a'], r['genome_b'], r['id_b']): r for r in rd(os.path.join(HERE, 'xsp_real_regression.tsv'))}
    un = {}
    for G in ('Gar', 'Mac'):
        for r in rd(os.path.join(gdir, G, 'units.tsv')):
            if r['level'] == 'family': un[(G, r['local_id'])] = r
    for ga, a, gb, b in REAL:
        if (ga, a) not in un or (gb, b) not in un: FAILS.append(f'real: {ga}:{a} or {gb}:{b} missing in {gdir}'); continue
        e = x.pair(un[(ga, a)], un[(gb, b)], S); et = e['edge_type'] if e else 'none'; idt = e['identity'] if e else x.circ_align(*sorted((un[(ga, a)]['sequence'], un[(gb, b)]['sequence']), key=len))[0]
        ec = e['edge_type_collinear'] if e else 'none'
        exp = reg.get((ga, a, gb, b))
        if exp: check(et == exp['edge_type'] and abs(float(idt) - float(exp['identity'])) < 0.01, f'real {a}-{b}: {et} {idt}, regression {exp["edge_type"]} {exp["identity"]}')
        if exp and exp.get('edge_type_collinear'): check(ec == exp['edge_type_collinear'], f'real {a}-{b}: collinear {ec}, regression {exp["edge_type_collinear"]}')
        ROWS['real'].append(dict(genome_a=ga, id_a=a, genome_b=gb, id_b=b, edge_type=et, identity=round(float(idt), 2), edge_type_collinear=ec,
                                 **({c: e[c] for c in ('identity_full_count', 'identity_gap_compressed', 'identity_blocks', 'gap_events', 'largest_gap_event_bp', 'collinear_chain',
                                                       'collinear_cover_shorter', 'collinear_cover_longer', 'kendall_tau', 'collinear_rule_pass')} if e else {}),
                                 regression='same' if exp and et == exp['edge_type'] else ('no row' if not exp else 'DIFFERS')))


def dump(out):
    os.makedirs(out, exist_ok=True)
    for k, rows in ROWS.items():
        if not rows: continue
        cols = list(dict.fromkeys(c for r in rows for c in r))
        x.wr(os.path.join(out, f'stress_{k}.tsv'), cols, rows)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--out', default=''); ap.add_argument('--scale', action='store_true'); ap.add_argument('--real', default='')
    ap.add_argument('--reps', type=int, default=5); ap.add_argument('--neg-pairs', type=int, default=150); ap.add_argument('--scale-families', type=int, default=4000)
    a = ap.parse_args(); t0 = time.time()
    for name, fn in (('divergence', lambda: t_divergence(a.reps)), ('rotation', t_rotation), ('length', t_length), ('neg', lambda: t_neg(a.neg_pairs)),
                     ('founder', t_founder), ('order', t_order), ('stretch', lambda: t_stretch(a.reps))):
        t = time.time(); fn(); print(f'  {name}: {time.time() - t:.1f} s', flush=True)
    t = time.time(); lib, dd = t_default_unchanged()
    try: t_collinear(lib)
    finally: shutil.rmtree(dd, ignore_errors=True)
    print(f'  default unchanged + collinear reading: {time.time() - t:.1f} s', flush=True)
    if a.real: t_real(a.real)
    if a.scale: t = time.time(); t_scale(a.scale_families); print(f'  scale: {time.time() - t:.1f} s; {ROWS["scale"]}', flush=True)
    if a.out: dump(a.out)
    for r in ROWS['summary']: print(f'  {r["case"]}: {r["result"]}')
    for st, w in KNOWN: print(f'  KNOWN_LIMITATION [{st}]: {w}')
    print(f'test_xsp_stress: {"FAILED " + str(len(FAILS)) if FAILS else "all passed"} ({time.time() - t0:.0f} s)')
    for f in FAILS[:30]: print('  FAIL', f)
    sys.exit(1 if FAILS else 0)


if __name__ == '__main__':
    main()
