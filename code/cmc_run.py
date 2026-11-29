"""cmc_run.py (SatChain v5.0; NEW 2026-11-29; spec SatChain_compound_module_conservation_spec_v1.0 + decisions addendum v1.1):
CONSERVATION OF HOMOLOGOUS COMPOUND-REPEAT MODULES. Read-only downstream of the compound scan: no scan table is changed.

Question: when homologous compound modules recur (same array, other arrays, other chromosomes, other species), which parts of
their organisation are kept (element composition, relative ORDER, adjacency, tract spacing, element sequence, orientation)?

Objects (0-based half-open coordinates):
  occurrence   one short interruption of a (motif)n block (<G>_interruptions.tsv); it carries an element name when the scan
               clustered it (<G>_element_copies.tsv), else it stays in the path as an unassigned occurrence (never matched,
               but it breaks adjacency: nothing is bridged).
  module       one physical unit, with its provenance in column unit_source:
                 junction_boundary  segment of a block between the scan's recurring long breaks (module_in_block)
                 anchor_cut         block cut before each copy of the anchor element of the scan's order test (<G>_tests.tsv).
                                    The anchor was chosen by an ORDER statistic: order conservation between anchor_cut modules of
                                    ONE block is circular and is summarised apart (stratum within_array).
                 whole_block        the block, when it has neither
               first / last anchor_cut pieces and pieces next to an assembly gap are flagged (full_module = no).
  element group  homology of elements, from sequence only: the scan's element (>= 80 % identity clustering inside one genome);
               between genomes two elements of one motif are linked when each is the other's best hit at >= X_ID identity over
               the longer reference. Not eligible as evidence of module homology: elements not above chance, low-complexity
               references (share of bases equal to the base 1-3 bp before >= LC_MAX) and ubiquitous elements (in more than
               UBIQ of the compound blocks of their genome and motif). They are still matched and measured.
  module pair  compared when the two modules share >= MIN_SHARED distinct eligible element groups and their eligible-element
               multiset Dice is >= MIN_DICE (order is not used). Homology group = connected component of accepted pairs, with
               its coherence (accepted pairs / all pairs); only accepted pairs are measured, so chaining adds no comparison.
Correspondence of occurrences inside a pair: maximum-weight one-to-one assignment, weight = identity x smaller coverage of the
global alignment of the two copies, candidates = same element group and weight >= MIN_W. Copies of one module with the same
element group and the same sequence cannot be told apart: S_order is given three ways (cmc_metrics.match_fast): resolved pairs
only (S_order, PRIMARY), interchangeable copies paired in order (S_order_max) and in reverse order (S_order_min).
Orientation: each module is read in the motif's + reading (turned when most of its tracts are on the - strand); an element's
strand = the strand of its flanking tract relative to that reading. Limit: the scan clusters interruptions in the motif reading
only, so an element inverted against its own tract is a different element here.

Tokens: consecutive copies of one element inside a module are ONE occurrence (token; copies kept in the inventory), as in the
scan's order test; otherwise a run of identical copies would make every pairing interchangeable.

Outputs (<out>): input_manifest.tsv, element_homology.tsv, module_inventory.tsv, module_homology_groups.tsv,
module_pair_conservation.tsv, occurrence_correspondence.tsv.gz, matched_tracts.tsv.gz, element_multiplicity.tsv.gz,
conservation_summary.tsv, cross_chromosome_examples.tsv, validation_report.md, _checkpoint/ (one unit per homology group).
usage: cmc_run.py [--genomes Gar Mac] [--compounds DIR] [--out DIR] [--exclude-bed BED] [--min-shared 3] [--min-dice 0.5]
                  [--min-weight 0.8] [--max-pairs 2000] [--fresh]"""
import argparse, collections, csv, gzip, itertools, os, statistics, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, layers_common as LC, checkpoint as CK, cmc_metrics as C

TOKENS = True; X_ID = 0.80; LC_MAX = 0.75; UBIQ = 0.10; MIN_EL = 3; SEED = 1; N_PERM = 200; INDEX_CAP = 3000
PAIR_COLS = ['pair_id', 'homology_group', 'module_A', 'module_B', 'stratum', 'unit_source_A', 'unit_source_B', 'both_full', 'shared_eligible_groups', 'eligible_dice',
             'n_A', 'n_B', 'm', 'm_resolved', 'n_ambiguous_matches', 'S_composition', 'jaccard_multiset', 'unmatched_A', 'unmatched_B',
             'm_order', 'N_order_pairs', 'N_concordant', 'N_discordant', 'S_order', 'Kendall_tau', 'S_order_max', 'S_order_min',
             'E_A', 'E_B', 'C_shared_edges', 'edges_total_A', 'edges_total_B', 'evaluable_edge_fraction', 'S_adjacency', 'S_adjacency_strict', 'LCS', 'S_LCS',
             'n_tracts', 'n_tracts_scored', 'spacing_similarity_median', 'spacing_similarity_q25', 'spacing_similarity_q75',
             'n_elements_aligned', 'identity_median', 'identity_q25', 'identity_q75',
             'n_oriented_pairs', 'global_flip', 'n_concordant_orientation', 'S_orientation', 'orientation_informative', 'P_orientation', 'P_order_shuffle', 'distance_bp']


def f(x): return '' if x is None else (f'{x:.4f}' if isinstance(x, float) else str(x))
def lowc(s): return max((sum(1 for i in range(p, len(s)) if s[i] == s[i - p]) / (len(s) - p) for p in (1, 2, 3) if len(s) > p), default=1.0)
def ident(a, b):
    import edlib
    return 1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b))


def tokens(sg):
    """consecutive occurrences of ONE element collapsed into one token: start of the first, end of the last, the most frequent
    copy sequence, the majority strand, copies = number of collapsed occurrences. Occurrences without an element stay single."""
    out = []
    for o in sg:
        if out and o['el'] and out[-1]['el'] == o['el']: out[-1]['_m'].append(o)
        else: out.append(dict(o, _m=[o]))
    for t_ in out:
        m = t_.pop('_m'); t_['e'] = m[-1]['e']; t_['copies'] = len(m)
        t_['seq'] = collections.Counter(x['seq'] for x in m).most_common(1)[0][0]; t_['strand'] = 1 if sum(x['strand'] for x in m) >= 0 else -1
    return out


def load_genome(G, CD, SRC, excl, gaps):
    """-> modules {module_id: dict}, elements {name: row}. One module = ordered occurrences in genome coordinates."""
    P = lambda n: os.path.join(CD, f'{G}_{n}.tsv')
    els = {r['element']: r for r in LC.rd(P('elements'))}; cop = LC.rd(P('element_copies')); ints = LC.rd(P('interruptions')); cmp_ = LC.rd(P('compounds')); tst = LC.rd(P('tests'))
    for n, t in (('elements', els), ('element_copies', cop), ('interruptions', ints), ('compounds', cmp_), ('tests', tst)): SRC.add(G, f'compound scan: {n}', P(n), rows_in_file=len(t))
    name = {(r['motif'], r['block'], r['start0'], r['end']): r['element'] for r in cop}
    anchor = {}
    for r in tst:
        a = r.get('joint_anchor') or r.get('anchor')
        if a: anchor[(r['motif'], r['block'])] = a if a.startswith(G + '_') else f"{G}_{r['motif']}_{a}"      # the tests table writes the short name (E57)
    blk = {(r['motif'], r['block']): r for r in cmp_}
    occ = collections.defaultdict(list); found = set()
    for r in ints:
        k = (r['motif'], r['block'], r['start0'], r['end']); e = name.get(k)
        if e: found.add(k)
        occ[(r['motif'], r['block'])].append(dict(s=int(r['start0']), e=int(r['end']), strand=1 if r['flank_strand'] == '+' else -1, seq=r['sequence_motif_reading'], el=e, mib=int(r.get('module_in_block') or 0)))
    missing = len(set(name) - found)
    mods = {}
    for (motif, b), oc in occ.items():
        if not any(o['el'] for o in oc): continue
        oc.sort(key=lambda o: o['s']); br = blk.get((motif, b), {}); chrom = br.get('chrom', '')
        if int(br.get('modules') or 1) > 1:
            parts = [(k, list(g), 'junction_boundary', '') for k, g in itertools.groupby(oc, key=lambda o: o['mib'])]
        elif anchor.get((motif, b)) and sum(1 for o in oc if o['el'] == anchor[(motif, b)]) >= 2:
            an = anchor[(motif, b)]; cuts = [i for i, o in enumerate(oc) if o['el'] == an and (i == 0 or oc[i - 1]['el'] != an)]
            segs = ([oc[:cuts[0]]] if cuts[0] > 0 else []) + [oc[cuts[i]:(cuts[i + 1] if i + 1 < len(cuts) else len(oc))] for i in range(len(cuts))]
            lead = 1 if cuts[0] > 0 else 0
            parts = [(k, sg, 'anchor_cut', 'leading_fragment' if (lead and k == 0) else 'last_piece' if k == len(segs) - 1 else '') for k, sg in enumerate(segs)]
        else: parts = [(0, oc, 'whole_block', '')]
        for k, sg, src, flag in parts:
            if not sg: continue
            n_occ = len(sg)
            if TOKENS: sg = tokens(sg)                                                                  # consecutive copies of one element = one token (a nested small tandem), as in the scan's order test
            mid = f'{G}|{motif}|{b}|{k}'; lo, hi = sg[0]['s'], sg[-1]['e']
            pos = sum(1 for o in sg if o['strand'] > 0); turn = pos * 2 < len(sg)                        # most tracts on the - strand: read the module the other way
            ids = [f'{mid}|{i}' for i in range(len(sg))]
            tr = [None if gaps.q(chrom, sg[i]['e'], sg[i + 1]['s']) else max(0, sg[i + 1]['s'] - sg[i]['e']) for i in range(len(sg) - 1)]
            st = [o['strand'] for o in sg]
            if turn: ids, st, tr = C.orient(ids, st, tr)
            o_of = dict(zip([f'{mid}|{i}' for i in range(len(sg))], sg))
            flags = [x for x in (flag, 'assembly_gap_inside' if gaps.q(chrom, lo, hi) else '', 'excluded_interval' if excl.q(chrom, lo, hi) else '') if x]
            mods[mid] = dict(id=mid, genome=G, species=sc5.species(G), motif=motif, block=b, chrom=chrom, start0=lo, end=hi, unit_source=src, turned=int(turn),
                             path=ids, strands=st, tracts=tr, occ=o_of, flags=flags, n_occ=n_occ, full=int(not flags), array_id=f'{G}|{motif}|{b}')
    return mods, els, missing


def load_all(GEN, CD, SRC, excl):
    """every genome: modules, elements, element copies not found among the interruptions."""
    MOD, EL, miss = {}, {}, {}
    for G in GEN:
        gaps = LC.Index(); gp = sc5.gaps(G)
        for ln in open(gp, encoding='utf-8'):
            p = ln.split('\t')
            if len(p) >= 3 and int(p[2]) > int(p[1]): gaps.add(p[0], int(p[1]), int(p[2]))
        gaps.finish(); SRC.add(G, 'assembly gaps', gp)
        m, e, miss[G] = load_genome(G, CD, SRC, excl, gaps); MOD.update(m)
        for k, r in e.items(): EL[(G, k)] = r
    return MOD, EL, miss


def element_groups(EL, MOD):
    """element groups from sequence only (no threshold of the pair rule enters here). Returns grp {(G, element): group},
    xlink {(G, element): (G2, element2, identity)}, lcv {(G, element): low-complexity share}, ubv {(G, element): share of the
    compound blocks of its genome and motif that hold it}."""
    inblk = collections.defaultdict(set); arrays = collections.defaultdict(set)
    for m in MOD.values():
        arrays[(m['genome'], m['motif'])].add(m['array_id'])
        for o in m['occ'].values():
            if o['el']: inblk[(m['genome'], o['el'])].add(m['array_id'])
    grp = {k: f'{k[0]}:{k[1]}' for k in EL}; xlink = {}
    by_motif = collections.defaultdict(lambda: collections.defaultdict(list))
    for (G, e), r in EL.items(): by_motif[r['motif']][G].append((e, r['reference_sequence']))
    for motif, d in by_motif.items():
        for G1, G2 in itertools.combinations(sorted(d), 2):
            best1, best2 = {}, {}
            for e1, s1 in d[G1]:
                for e2, s2 in d[G2]:
                    if min(len(s1), len(s2)) / max(len(s1), len(s2)) < X_ID: continue
                    i = ident(s1, s2)
                    if i >= X_ID:
                        if i > best1.get(e1, (0, ''))[0]: best1[e1] = (i, e2)
                        if i > best2.get(e2, (0, ''))[0]: best2[e2] = (i, e1)
            for e1, (i, e2) in best1.items():
                if best2.get(e2, (0, ''))[1] == e1: xlink[(G1, e1)] = (G2, e2, i); xlink[(G2, e2)] = (G1, e1, i)
    for k, (G2, e2, i) in xlink.items():                                    # reciprocal best pairs share one group name (the smaller key)
        a_, b_ = sorted([k, (G2, e2)]); grp[k] = grp[(G2, e2)] = f'X:{a_[0]}:{a_[1]}={b_[0]}:{b_[1]}'
    lcv = {k: lowc(r['reference_sequence']) for k, r in EL.items()}
    ubv = {k: len(inblk[k]) / max(1, len(arrays[(k[0], EL[k]['motif'])])) for k in EL}
    return grp, xlink, lcv, ubv


def eligibility(EL, lcv, ubv, P):
    """{(G, element): list of reasons why it is NOT evidence of module homology} (empty list = eligible)."""
    return {k: [w for w, bad in (('not above chance', r['status'] != 'element'), ('low-complexity reference', lcv[k] >= P['LC_MAX']), ('ubiquitous', ubv[k] > P['UBIQ'])) if bad] for k, r in EL.items()}


def prepare(MOD, grp, why, P):
    """per module: element group and sequence of every occurrence, eligible-group counts, use flag (under parameters P)."""
    for m in MOD.values():
        G = m['genome']
        m['groups'] = {i: (grp.get((G, o['el'])) if o['el'] else None) for i, o in m['occ'].items()}
        m['seqs'] = {i: o['seq'] for i, o in m['occ'].items()}
        m['elig'] = collections.Counter(m['groups'][i] for i, o in m['occ'].items() if o['el'] and (G, o['el']) in why and not why[(G, o['el'])])
        m['use'] = int(sum(m['elig'].values()) >= MIN_EL and len(m['elig']) >= P['MIN_SHARED'] and 'excluded_interval' not in m['flags'])


def pair_rule(A, B, P):
    """(accepted, shared distinct eligible groups, eligible multiset Dice). Order is not used."""
    ex, ey = A['elig'], B['elig']; n = len(set(ex) & set(ey)); d = sum(ex.values()) + sum(ey.values())
    dice = 2 * sum((ex & ey).values()) / d if d else 0.0
    return (n >= P['MIN_SHARED'] and dice >= P['MIN_DICE']), n, dice


def propose(MOD, P):
    """accepted module pairs {(x, y): (shared, dice)}, homology groups (connected components), members, skipped index groups."""
    index = collections.defaultdict(list)
    for m in MOD.values():
        if m['use']:
            for g in m['elig']: index[g].append(m['id'])
    skipped = {g: len(v) for g, v in index.items() if len(v) > INDEX_CAP}
    shared = collections.Counter()
    for g, v in index.items():
        if len(v) > INDEX_CAP: continue
        for x, y in itertools.combinations(sorted(v), 2): shared[(x, y)] += 1
    pairs = {}
    for (x, y), n in shared.items():
        if n < P['MIN_SHARED']: continue
        ok, n2, dice = pair_rule(MOD[x], MOD[y], P)
        if ok: pairs[(x, y)] = (n2, dice)
    par = {}
    def find(x):
        while par.setdefault(x, x) != x: par[x] = par[par[x]]; x = par[x]
        return x
    for x, y in pairs: par[find(x)] = find(y)
    comp = collections.defaultdict(list)
    for q in sorted(pairs): comp[find(q[0])].append(q)
    members = collections.defaultdict(set)
    for root, pl in comp.items():
        for x, y in pl: members[root].update((x, y))
    return pairs, comp, members, skipped


def weight(sa, sb, cache):
    k = (sa, sb) if sa <= sb else (sb, sa)
    if k not in cache: r = C.element_alignment(*k); cache[k] = 0.0 if r['identity'] is None else r['identity'] * min(r['coverage_A'], r['coverage_B'])
    return cache[k]


def measure(A, B, P, cache, n_perm=None):
    """every measurement of one module pair. Returns (record, weights, max pairing, ambiguous ids)."""
    n_perm = N_PERM if n_perm is None else n_perm; x, y = A['id'], B['id']; w = {}
    byg = collections.defaultdict(list)
    for j in B['path']:
        if B['groups'][j]: byg[B['groups'][j]].append(j)
    for i in A['path']:
        g = A['groups'][i]
        if g:
            for j in byg.get(g, ()):
                ww = weight(A['seqs'][i], B['seqs'][j], cache)
                if ww >= P['MIN_W']: w[(i, j)] = ww
    ca = {i: (A['groups'][i], A['seqs'][i]) for i in A['path'] if A['groups'][i]}; cb = {j: (B['groups'][j], B['seqs'][j]) for j in B['path'] if B['groups'][j]}
    mx, res, mn, amb = C.match_fast(A['path'], B['path'], w, 0.0, ca, cb)
    meta = lambda m: dict(species=m['species'], haplotype=m['genome'], chrom=m['chrom'], array_id=m['array_id'])
    r = C.compare_modules(dict(path=A['path'], tracts=A['tracts'], seqs=A['seqs'], strands=A['strands'], groups={i: g for i, g in A['groups'].items() if g}, meta=meta(A)),
                          dict(path=B['path'], tracts=B['tracts'], seqs=B['seqs'], strands=B['strands'], groups={i: g for i, g in B['groups'].items() if g}, meta=meta(B)), mx, amb)
    r['S_order_max'] = r['S_order']; r['S_order_min'] = C.order(A['path'], B['path'], mn)['S_order']
    r.update(C.order(A['path'], B['path'], res)); r['m_resolved'] = len(res)
    st = collections.defaultdict(lambda: ([], [])); sa = dict(zip(A['path'], A['strands'])); sb = dict(zip(B['path'], B['strands']))
    for i, j in mx.items(): st[A['groups'][i]][0].append(sa[i]); st[A['groups'][i]][1].append(sb[j])
    ot = C.orientation_test(list(st.values()), n_perm=n_perm, seed=CK.seed_of(f'{x}|{y}', SEED))
    r['orientation_informative'] = ot['informative']; r['P_orientation'] = ot['P_empirical']
    pr = [i for i in A['path'] if i in res]; rb = set(res.values())             # the shuffle only needs the resolved elements
    r['P_order_shuffle'] = C.order_permutation_test(pr, [j for j in B['path'] if j in rb], res, n_perm=n_perm, seed=CK.seed_of(f'{x}|{y}|o', SEED))['P_empirical']
    r['distance_bp'] = max(0, max(A['start0'], B['start0']) - min(A['end'], B['end'])) if (A['genome'], A['chrom']) == (B['genome'], B['chrom']) else None
    return r, w, mx, amb


def params(a=None, **kw):
    P = dict(MIN_SHARED=3, MIN_DICE=0.5, MIN_W=0.8, LC_MAX=LC_MAX, UBIQ=UBIQ)
    if a is not None: P.update(MIN_SHARED=a.min_shared, MIN_DICE=a.min_dice, MIN_W=a.min_weight)
    P.update(kw); return P


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genomes', nargs='*'); ap.add_argument('--compounds', default=''); ap.add_argument('--out', default=''); ap.add_argument('--exclude-bed', default='')
    ap.add_argument('--min-shared', type=int, default=3); ap.add_argument('--min-dice', type=float, default=0.5); ap.add_argument('--min-weight', type=float, default=0.8)
    ap.add_argument('--max-pairs', type=int, default=2000); CK.add_args(ap)
    a = ap.parse_args(); R = sc5.run_root(); CD = a.compounds or f'{R}/epath/compounds'; OUT = a.out or f'{R}/epath/module_conservation'
    GEN = a.genomes or sc5.genomes(); os.makedirs(OUT, exist_ok=True); SRC = LC.Sources(R)
    excl = LC.Index()
    if a.exclude_bed:
        n = 0
        for ln in open(a.exclude_bed, encoding='utf-8'):
            if ln.strip() and not ln.startswith('#'): c, s, e = ln.split('\t')[:3]; excl.add(c, int(s), int(e)); n += 1
        SRC.add('all', 'excluded intervals', a.exclude_bed, rows_in_file=n, note='modules overlapping these intervals are listed and not compared')
    excl.finish()

    # ---- modules, element groups, eligibility, candidate pairs (order never used)
    P = params(a); MOD, EL, miss = load_all(GEN, CD, SRC, excl)
    grp, xlink, lcv, ubv = element_groups(EL, MOD); why = eligibility(EL, lcv, ubv, P); elig = {k: not v for k, v in why.items()}
    erows = []
    for (G, e), r in sorted(EL.items()):
        x = xlink.get((G, e))
        erows.append(dict(genome=G, motif=r['motif'], element=e, element_group=grp[(G, e)], reference_bp=r['reference_bp'], reference_sequence=r['reference_sequence'], copies=r['copies'],
                          scan_status=r['status'], low_complexity_share=f'{lcv[(G, e)]:.3f}', share_of_compound_blocks=f'{ubv[(G, e)]:.4f}', eligible_for_module_homology='yes' if elig[(G, e)] else 'no',
                          not_eligible_reason='; '.join(why[(G, e)]), other_genome_element=f'{x[0]}:{x[1]}' if x else '', other_genome_identity=f'{x[2]:.3f}' if x else ''))
    LC.wr(os.path.join(OUT, 'element_homology.tsv'), list(erows[0]), erows, comments=[f'# element groups from sequence only; between genomes: reciprocal best hit at >= {X_ID} identity over the longer reference',
                                                                                    f'# not eligible as evidence of module homology: status not "element", low-complexity share >= {P["LC_MAX"]}, or in > {P["UBIQ"]} of compound blocks'])
    prepare(MOD, grp, why, P); pairs, comp, members, skipped_groups = propose(MOD, P)
    print(f'modules {len(MOD)}, used {sum(m["use"] for m in MOD.values())}; accepted pairs {len(pairs)} in {len(comp)} homology groups; largest group {max((len(v) for v in members.values()), default=0)} modules', flush=True)
    gid = {root: f'CMH{n + 1:05d}' for n, root in enumerate(sorted(comp, key=lambda r: (-len(members[r]), min(members[r]))))}

    # ---- measurements, one checkpoint unit per homology group
    fp = dict(step='cmc_run', seed=SEED, tokens=TOKENS, genomes=GEN, P=P, max_pairs=a.max_pairs, X_ID=X_ID, N_PERM=N_PERM,
              exclude=CK.md5_of(a.exclude_bed) if a.exclude_bed else 'none', code={n: CK.md5_of(os.path.join(os.path.dirname(os.path.abspath(__file__)), n)) for n in ('cmc_run.py', 'cmc_metrics.py')},
              inputs={f'{G}_{n}': CK.md5_of(os.path.join(CD, f'{G}_{n}.tsv')) for G in GEN for n in ('elements', 'element_copies', 'interruptions', 'compounds', 'tests')})
    cp = CK.Checkpoint(OUT, 'cmc_pairs', fp, fresh=True if a.fresh else None); acache = {}
    for root in sorted(comp, key=lambda r: gid[r]):
        key = gid[root]
        if cp.done(key): continue
        pl = comp[root]; sampled = 0
        if len(pl) > a.max_pairs:
            import random
            pl = sorted(random.Random(CK.seed_of(key, SEED)).sample(pl, a.max_pairs)); sampled = 1
        out = []
        for x, y in pl:
            A, B = MOD[x], MOD[y]; r, w, mx, amb = measure(A, B, P, acache)
            row = {c: f(r.get(c)) for c in PAIR_COLS}
            row.update(pair_id=f'{x}~{y}', homology_group=key, module_A=x, module_B=y, unit_source_A=A['unit_source'], unit_source_B=B['unit_source'], both_full=str(int(A['full'] and B['full'])),
                       shared_eligible_groups=str(pairs[(x, y)][0]), eligible_dice=f'{pairs[(x, y)][1]:.4f}')
            corr = [[f'{x}~{y}', i, j, A['groups'][i], f'{w[(i, j)]:.4f}' if (i, j) in w else '', 'interchangeable' if (i in amb or j in amb) else 'resolved'] for i, j in mx.items()]
            trc = [[f'{x}~{y}', t_['edge_A'][0], t_['edge_A'][1], f(t_['length_A_bp']), f(t_['length_B_bp']), f(t_['absolute_difference_bp']), f(t_['log2_length_ratio']), f(t_['spacing_similarity'])] for t_ in r.get('_tracts', [])]
            mul = [[f'{x}~{y}', u['element_group'], u['count_A'], u['count_B'], u['difference_B_minus_A']] for u in r.get('_multiplicity', [])]
            out.append(dict(row=row, corr=corr, tracts=trc, mult=mul))
        cp.save(key, dict(pairs=out, sampled=sampled, accepted_pairs=len(comp[root])))
        if len(cp) % 200 == 0: print(f'  {len(cp)} of {len(comp)} homology groups done', flush=True)

    # ---- tables
    prow, crow, trow, mrow, ginfo = [], [], [], [], {}
    for key in cp.keys():
        v = cp.get(key); ginfo[key] = v
        for p in v['pairs']: prow.append(p['row']); crow += p['corr']; trow += p['tracts']; mrow += p['mult']
    LC.wr(os.path.join(OUT, 'module_pair_conservation.tsv'), PAIR_COLS, prow, comments=['# S_order = resolved pairs only (primary); S_order_max / S_order_min = interchangeable copies paired in order / in reverse order',
                                                                                        '# empty = not defined (never 0 or 1 by default); A and B are read in the motif + reading'])
    for n, cols, rows in (('occurrence_correspondence', ['pair_id', 'occurrence_A', 'occurrence_B', 'element_group', 'weight', 'state'], crow),
                          ('matched_tracts', ['pair_id', 'edge_from_A', 'edge_to_A', 'length_A_bp', 'length_B_bp', 'absolute_difference_bp', 'log2_length_ratio', 'spacing_similarity'], trow),
                          ('element_multiplicity', ['pair_id', 'element_group', 'count_A', 'count_B', 'difference_B_minus_A'], mrow)):
        with gzip.open(os.path.join(OUT, n + '.tsv.gz'), 'wt', encoding='utf-8', newline='') as h:
            wtr = csv.writer(h, delimiter='\t', lineterminator='\n'); wtr.writerow(cols); wtr.writerows(rows)
    in_group = {}
    for root, ms in members.items():
        for x in ms: in_group[x] = gid[root]
    inv = [dict(module=m['id'], genome=m['genome'], species=m['species'], motif=m['motif'], block=m['block'], chrom=m['chrom'], start0=m['start0'], end=m['end'], unit_source=m['unit_source'],
                read_on_minus_strand=m['turned'], interruptions=m['n_occ'], occurrences=len(m['path']), element_occurrences=sum(1 for g in m['groups'].values() if g), eligible_element_occurrences=sum(m['elig'].values()),
                eligible_element_groups=len(m['elig']), full_module='yes' if m['full'] else 'no', flags='; '.join(m['flags']), used='yes' if m['use'] else 'no', homology_group=in_group.get(m['id'], ''),
                element_path=' '.join((m['occ'][i]['el'] or '.') + (f"x{m['occ'][i].get('copies', 1)}" if m['occ'][i].get('copies', 1) > 1 else '') + ('' if s > 0 else '-') for i, s in zip(m['path'], m['strands']))) for m in sorted(MOD.values(), key=lambda m: (m['genome'], m['chrom'], m['start0']))]
    LC.wr(os.path.join(OUT, 'module_inventory.tsv'), list(inv[0]), inv, comments=[f'# used = >= {MIN_EL} eligible element occurrences in >= {a.min_shared} eligible groups and not in an excluded interval',
                                                                                 '# occurrences = tokens (consecutive copies of one element collapsed, xN = copies in the token); interruptions = before collapsing', '# element_path: scan element names in the motif + reading; "." = interruption without an element; trailing "-" = on the other tract strand'])
    grow = []
    for root in sorted(comp, key=lambda r: gid[r]):
        ms = sorted(members[root]); n = len(ms); k = gid[root]
        grow.append(dict(homology_group=k, modules=n, accepted_pairs=len(comp[root]), all_pairs=n * (n - 1) // 2, coherence=f'{len(comp[root]) / max(1, n * (n - 1) // 2):.3f}', pairs_measured=len(ginfo[k]['pairs']),
                         pairs_sampled='yes' if ginfo[k]['sampled'] else 'no', genomes=','.join(sorted({MOD[x]['genome'] for x in ms})), chromosomes=len({(MOD[x]['genome'], MOD[x]['chrom']) for x in ms}),
                         arrays=len({MOD[x]['array_id'] for x in ms}), motifs=','.join(sorted({MOD[x]['motif'] for x in ms})), members=' '.join(ms[:50]) + (' ...' if n > 50 else '')))
    if grow: LC.wr(os.path.join(OUT, 'module_homology_groups.tsv'), list(grow[0]), grow, comments=['# connected components of accepted module pairs; coherence = accepted / all pairs (low = chained group: read pairs, not the group)'])

    # ---- summary: pairs share modules, so each stratum is summarised per homology group first (median of group medians)
    def num(r, c): return float(r[c]) if r[c] != '' else None
    srow = []; sets = [('all pairs', lambda r: True), ('both modules full', lambda r: r['both_full'] == '1'), ('no anchor_cut module (order not used to cut)', lambda r: 'anchor_cut' not in (r['unit_source_A'], r['unit_source_B']))]
    for sname, keep in sets:
        for strat in ('within_array', 'between_arrays_same_chromosome', 'between_chromosomes', 'between_species'):
            rs = [r for r in prow if r['stratum'] == strat and keep(r)]
            for c in ('S_composition', 'S_order', 'S_order_min', 'S_order_max', 'S_adjacency', 'spacing_similarity_median', 'identity_median', 'S_orientation'):
                v = [x for x in (num(r, c) for r in rs) if x is not None]
                byg = collections.defaultdict(list)
                for r in rs:
                    if num(r, c) is not None: byg[r['homology_group']].append(num(r, c))
                gm = sorted(statistics.median(x) for x in byg.values())
                srow.append(dict(pair_set=sname, stratum=strat, measure=c, pairs=len(rs), pairs_with_value=len(v), homology_groups=len(byg), median_of_group_medians=f(C._q(gm, .5)), group_q25=f(C._q(gm, .25)),
                                 group_q75=f(C._q(gm, .75)), pair_median=f(C._q(sorted(v), .5)), pair_q25=f(C._q(sorted(v), .25)), pair_q75=f(C._q(sorted(v), .75))))
    if srow: LC.wr(os.path.join(OUT, 'conservation_summary.tsv'), list(srow[0]), srow, comments=['# descriptive; pairs of one homology group share modules and are not independent: read median_of_group_medians'])
    ex = [r for r in prow if r['stratum'] in ('between_chromosomes', 'between_species') and r['both_full'] == '1' and r['m_resolved'] != '' and int(r['m_resolved']) >= 4 and 'anchor_cut' not in (r['unit_source_A'], r['unit_source_B'])]
    ex.sort(key=lambda r: (-int(r['m_resolved']), -(num(r, 'S_order') or 0)))
    if ex: LC.wr(os.path.join(OUT, 'cross_chromosome_examples.tsv'), PAIR_COLS, ex[:500], comments=['# candidates for the cross-chromosome claim: full modules, >= 4 resolved shared elements, not cut by an order statistic; to be checked by eye and with long reads'])

    SRC.write(os.path.join(OUT, 'input_manifest.tsv'))
    used = [m for m in MOD.values() if m['use']]; cnt = collections.Counter(r['stratum'] for r in prow)
    rep = ['# cmc_run validation report', '', f'genomes: {", ".join(GEN)}; compound scan: {LC.norm(CD)}', f'parameters: {P}, X_ID {X_ID}, MIN_EL {MIN_EL}, N_PERM {N_PERM}, max pairs per group {a.max_pairs}, seed {SEED} (all proposals, none calibrated)', '',
           '## Inputs', *[f'- {G}: element copies not found among the interruptions (join by motif, block, start, end): {miss[G]}' for G in GEN],
           f'- elements: {len(EL)}; eligible for module homology: {sum(elig.values())}; linked between genomes (reciprocal best): {len(xlink) // 2}',
           f'- modules: {len(MOD)} ({dict(collections.Counter(m["unit_source"] for m in MOD.values()))}); used: {len(used)}; flagged not full: {sum(1 for m in MOD.values() if not m["full"])}; in excluded intervals: {sum(1 for m in MOD.values() if "excluded_interval" in m["flags"])}',
           f'- element groups too frequent to index (> {INDEX_CAP} modules; not used to propose pairs): {len(skipped_groups)}', '',
           '## Pairs', f'- accepted module pairs: {len(pairs)} in {len(comp)} homology groups; measured: {len(prow)} ({dict(cnt)})', f'- groups with sampled pairs: {sum(1 for v in ginfo.values() if v["sampled"])}',
           f'- pairs with interchangeable copies (n_ambiguous_matches > 0): {sum(1 for r in prow if r["n_ambiguous_matches"] not in ("", "0"))}',
           f'- pairs with an informative orientation test: {sum(1 for r in prow if r["orientation_informative"] == "1")}', '',
           '## Limits', '- module units come from the scan (junction boundaries, anchor cuts, whole blocks): discovery favours regular structures; estimates do not extend to undetected modules.',
           '- anchor_cut modules of one block were cut with an order statistic: their within-array order conservation is circular (see the third pair set of conservation_summary.tsv).',
           '- element inversion against its own tract is not visible (the scan clusters in the motif reading).', '- thresholds are proposals; no positive / negative control of the homology rule has been run yet.',
           '- pairwise values are not independent replicates.', '']
    open(os.path.join(OUT, 'validation_report.md'), 'w', encoding='utf-8', newline='\n').write('\n'.join(rep))
    cp.finish(); print('\n'.join(rep[2:14]))


if __name__ == '__main__': main()
