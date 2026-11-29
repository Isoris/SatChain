#!/usr/bin/env python3
"""arch_planted.py (SatChain v5.0, 2026-11-26; NEW): planted POS- / NEG- loci for the structure calls of the architecture layer, and the
measurement of every call on them. No pipeline data is read; nothing of the architecture scripts is edited.

HOW THE CALLS ARE REACHED (said aloud, because not every call is an importable function)
  imported, unchanged   array_architecture: TH, fcodes, cont, regularity, same_share, classify, mul, BCOMP
                        array_levels: analyse, subtype, period (called on in-memory feature rows of the features.tsv form)
                        feature_association_graph: tokens, orient, edges, flip
                        runpair_concordance: Piece, pieces_of, pos_values, distances, call, combine (signatures S1-S4)
  COPIED (inline code of a main() / process() that cannot be called on in-memory rows; each copy is named COPY and is checked
  against stored tables where a stored table exists)
                        unit_similarity()   = array_architecture.process(), the block that picks the reference interruption (median
                                              length) and measures the forward / reverse 13-mer containment of every interruption
                        arch_measure()      = the unit, regularity and recurrent_spacer lines of the same function
                        mfu_motif()         = multi_family_units.main(), the lag loop over the (family, strand) string of a run
                        assoc_test()        = feature_association_graph.main(), observed edges + the order and strand permutations
                                              (same random-number calls in the same order: with the same seed it reproduces
                                              assoc_edges_<level>.tsv)
  PROPOSED (new tests; new columns only, no class changes; each has its own planted controls)
                        period_given_spacers()  unit lengths against random insertion positions GIVEN the interruption lengths
                        orientation_p()         same orientation of the shared interruption sequence against a 0.5 coin

PLANTED CASES (prefix = what the case is for the claim 'a satellite block + one spacer repeats as a unit')
  POS-composite-unit                       k units; block of 200-bp monomers (copy-number jitter), one spacer sequence, copies of the
                                           spacer diverged (pairwise divergence 0-30 %; substitutions)
  POS-two-alternating-spacers              two spacer sequences, alternating
  POS-multi-family-unit-AB / -ABC          runs of two / three families in a fixed order
  NEG-unrelated-spacers-same-lengths       same blocks, every spacer an unrelated sequence of the same length (regular, not recurrent)
  NEG-unrelated-spacers-satellite-edges    as above, a share of every spacer is diverged monomers of the block (fuzzy run ends)
  NEG-same-spacer-irregular-positions      one spacer sequence, block lengths from random cut points (recurrent, not periodic)
  NEG-one-array-TE-insertions              one array, k insertions at random positions from a library of F element sequences,
                                           full length or truncated, random orientation
  NEG-shuffled-feature-order               the parts of a locus shuffled among its units (composition kept)
  NEG-part-order-shuffled-within-unit      every unit keeps its parts, their order is random
  association graph: POS-planted-adjacency (A -> B in n loci), NEG-composition-matched-random-order
  run pairs: POS-one-array-interrupted, NEG-two-arrays-of-one-family
Thresholds are never moved here: every call is made at the value of the script it belongs to.
usage: python -B -P -X utf8 arch_planted.py <out dir> [--reps 20] [--seed 1] [--quick]"""
import math
import os, sys, csv, math, random, argparse, collections, bisect, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import array_architecture as AA
import array_levels as AL
import feature_association_graph as FG
import evidence_status as ES

ACGT = np.frombuffer(b'ACGT', dtype=np.uint8)
UNIT_BINS = (3, 4, 6, 10, 20)
DIVS = (0, 5, 10, 15, 20, 30)
JITS = (0, 10, 20, 30)
SPACERS = (150, 1000, 6000)
BLOCK_BP = 3000; MONO = 200
DESIGN = dict(units_min=AA.TH['P_MIN_UNITS'], div_max=10, jit_max=20)     # the range in which a method is asked to work (author's question Q1)
PERIOD_Z = 3.0; GRAMMAR_Z = -3.0; P2_ALPHA = 0.05; PGS_ALPHA = 0.01; ORI_ALPHA = 0.01; ORI_MIN_N = 7


# ------------------------------------------------------------------------------------------------ sequences
def rseq(rng, n): return ACGT[rng.integers(0, 4, int(n))].tobytes()
def rcb(s): return s.translate(AA.BCOMP)[::-1]


def mut(rng, s, d):
    """substitutions at rate d (each changed base becomes one of the three others)"""
    if d <= 0 or not s: return s
    a = np.frombuffer(s, dtype=np.uint8).copy(); idx = np.nonzero(rng.random(len(a)) < d)[0]
    if len(idx): a[idx] = ACGT[(AA.LUT[a[idx]].astype(np.int64) + rng.integers(1, 4, len(idx))) % 4]
    return a.tobytes()


def tandem(rng, mono, bp, d=0.03):
    return b''.join(mut(rng, mono, d) for _ in range(int(bp) // len(mono) + 1))[:int(bp)]


def pair_copy(rng, master, div_pct):
    """a copy whose divergence from ANOTHER such copy is about div_pct % (each copy carries half of it)"""
    return mut(rng, master, div_pct / 200.0)


def broken_stick(rng, total, n, lo=MONO):
    """n block lengths from n - 1 uniform cut points of `total` bp (random insertion positions in one array); each >= lo"""
    free = max(0.0, total - n * lo); cuts = np.sort(rng.random(n - 1)) * free
    return [int(lo + x) for x in np.diff(np.concatenate([[0.0], cuts, [free]]))]


# ------------------------------------------------------------------------------------------------ a planted locus
def assemble(elems, lo=1_000_000, genome='SYN', locus_id='SYN_L0001', chrom='SYN_chr01'):
    """elems in order: dict(kind='run', family, bp, strand, seq?) / dict(kind='int', bp, seq?, parts?=[(rel_a, rel_b, kind, label,
    sublabel, strand)]). Sequence that is not given is N (it is never compared)."""
    pos = lo; runs, ints, chunks, order = [], [], [], []
    for e in elems:
        bp = int(e['bp']); s = e.get('seq'); chunks.append(s if s is not None else b'N' * bp); d = dict(e, start0=pos, end=pos + bp, bp=bp); d.pop('seq', None); pos += bp
        (runs if e['kind'] == 'run' else ints).append(d); order.append(d)
    return dict(genome=genome, locus_id=locus_id, chrom=chrom, lo=lo, hi=pos, seq=b''.join(chunks), runs=runs, ints=ints, order=order)


def getter(loc): return lambda c, a, b: loc['seq'][a - loc['lo']: b - loc['lo']]


def unit_similarity(good, get, chrom, T=AA.TH):
    """COPY of array_architecture.process() (reference interruption = the one of median length among those <= SEQ_MAX_BP; forward and
    reverse-complement containment of distinct forward SEQ_K-mers; orientation relative to the satellite). Sets seq_containment,
    seq_rel, is_reference_interruption on every unit and returns sim = [(containment, relative orientation)]"""
    sim = []
    if good:
        ok = [u for u in good if u['interruption_bp'] <= T['SEQ_MAX_BP']]
        if ok:
            ref = sorted(ok, key=lambda u: (u['interruption_bp'], u['unit_start0']))[len(ok) // 2]
            rs = get(chrom, ref['unit_end'] - ref['interruption_bp'], ref['unit_end']); RF = AA.fcodes(rs, T['SEQ_K']); RR = AA.fcodes(rs.translate(AA.BCOMP)[::-1], T['SEQ_K'])
            for u in good:
                if u['interruption_bp'] > T['SEQ_MAX_BP']: u['seq_containment'] = ''; u['seq_rel'] = '.'; continue
                if u is ref: cf, cr = 1.0, 0.0
                else: q = AA.fcodes(get(chrom, u['unit_end'] - u['interruption_bp'], u['unit_end']), T['SEQ_K']); cf, cr = AA.cont(q, RF), AA.cont(q, RR)
                o = '+' if cf >= cr else '-'; ss = AA.mul(u['sat_strand'], ref['sat_strand'])
                u['seq_containment'] = round(max(cf, cr), 3); u['seq_rel'] = AA.mul(o, ss) if ss != '.' else o; u['is_reference_interruption'] = int(u is ref)
    for u in good: sim.append((u.get('seq_containment') or 0.0, u.get('seq_rel', '.')))
    return sim


def arch_measure(loc, T=AA.TH):
    """COPY of the unit / regularity / recurrent_spacer lines of array_architecture.process(); the class comes from the imported
    classify(). Variant = family (a planted run has one subfamily)."""
    runs = loc['runs']; span = max(1, loc['hi'] - loc['lo']); runbp = sum(r['bp'] for r in runs); fam_bp = collections.Counter()
    for r in runs: fam_bp[r['family']] += r['bp']
    dom = fam_bp.most_common(1)[0][0]; dr = [r for r in runs if r['family'] == dom]; units = []
    for i in range(len(dr) - 1):
        x, y = dr[i], dr[i + 1]
        units.append(dict(unit_index=i + 1, unit_start0=x['start0'], unit_end=y['start0'], unit_bp=y['start0'] - x['start0'], sat_bp=x['bp'], interruption_bp=y['start0'] - x['end'], has_gap=0,
                          sat_strand=x.get('strand', '+')))
    good = [u for u in units if not u['has_gap'] and u['interruption_bp'] > 0]; sim = unit_similarity(good, getter(loc), loc['chrom'], T)
    int_bp = [u['interruption_bp'] for u in good]; med_int, reg = AA.regularity(int_bp, T['P_TOL']); ulen = [u['unit_bp'] for u in good]; med_unit, ureg = AA.regularity(ulen, T['P_TOL'])
    sseq = AA.same_share(sim, T); vs = fam_bp.most_common()
    m = dict(genome=loc['genome'], locus_id=loc['locus_id'], chrom=loc['chrom'], start0=loc['lo'], end=loc['hi'], span_bp=span, n_runs=len(runs), n_runs_eff=1 + len(loc['ints']), run_bp=runbp,
             rel_span=round(runbp / span, 3), gene_share=0.0, dominant_family=dom, variant2_share=round(vs[1][1] / runbp, 3) if len(vs) > 1 else 0.0, n_units=len(good), unit_bp_median=int(med_unit),
             unit_regularity=round(ureg, 3), interruption_bp_median=int(med_int), interruption_regularity=round(reg, 3), same_sequence_share=round(sseq, 3),
             seq_containment_median=round(float(np.median([x[0] for x in sim])), 3) if sim else '',
             recurrent_spacer=int(len(good) >= T['P_MIN_UNITS'] and reg >= T['P_MIN_REG'] and sseq >= T['P_MIN_SAME']), strand_major='+', _int_bp=int_bp, _unit_bp=ulen, _sim=sim, _units=good)
    cl, path, mg, nb = AA.classify(m, T); m.update(arch_class=cl, class_name=AA.NAMES[cl], rule_path=path, margin=round(mg, 3), nearest_boundary=nb, borderline=int(mg < T['BORDER']))
    m['P_criteria'] = int(len(ulen) >= T['P_MIN_UNITS'] and ureg >= T['P_MIN_REG'] and sseq >= T['P_MIN_SAME'])
    return m


# ------------------------------------------------------------------------------------------------ proposed tests (new columns only)
def period_given_spacers(blocks, spacers, rng, n=1000):
    """PROPOSED. Are the unit lengths more even than random insertion positions would give, GIVEN the interruption lengths?
    Null: the block bp of the locus cut at n_units - 1 uniform points (broken stick), interruption lengths kept in place. Statistic:
    coefficient of variation of the unit lengths. p = share of null draws with CV <= observed (one-sided). A long constant
    interruption makes the unit lengths even by itself; this null carries that, the +-25 % regularity rule does not."""
    k = len(blocks)
    if k < 4 or sum(blocks) <= 0: return None
    b = np.asarray(blocks, float); s = np.asarray(spacers, float); u = b + s; obs = float(u.std() / u.mean()); B = float(b.sum())
    cuts = np.sort(rng.random((n, k - 1)), axis=1) * B; pieces = np.diff(np.concatenate([np.zeros((n, 1)), cuts, np.full((n, 1), B)], axis=1), axis=1)
    un = pieces + s[None, :]; cv = un.std(axis=1) / un.mean(axis=1)
    return dict(cv=obs, null_cv_median=float(np.median(cv)), p=float((1 + (cv <= obs).sum()) / (n + 1)))


def orientation_p(units, T=AA.TH):
    """PROPOSED. Among the interruptions that hold the reference sequence (containment >= SEQ_MIN_CONT), the reference left out:
    s in the same orientation relative to the satellite, t in the other. p = P(Binomial(s + t, 0.5) >= s). None below ORI_MIN_N."""
    v = [u for u in units if str(u.get('is_reference_interruption', '')) != '1' and u.get('seq_containment') not in ('', None) and float(u['seq_containment']) >= T['SEQ_MIN_CONT'] and u.get('seq_rel') in ('+', '-')]
    s = sum(u['seq_rel'] == '+' for u in v); n = len(v)
    if n < ORI_MIN_N: return None
    return dict(n=n, same=s, p=float(sum(math.comb(n, i) for i in range(s, n + 1)) / 2 ** n))


# ------------------------------------------------------------------------------------------------ feature rows (features.tsv form)
def loci_row(loc, m):
    r = {k: v for k, v in m.items() if not k.startswith('_')}
    r.update(candidate_centromere_array=0, in_candidate_centromere_interval=0, families=m['dominant_family'], sweep_stability='', sweep_classes='')
    return {k: str(v) for k, v in r.items()}


def feature_rows(loc):
    """rows as array_architecture.py writes them: coarse RUN_SAT / INT rows and the fine rows of every interruption (strings)"""
    out = []; n = 0; base = dict(genome=loc['genome'], locus_id=loc['locus_id'], chrom=loc['chrom'])
    for e in loc['order']:
        n += 1
        if e['kind'] == 'run':
            cp = e.get('copies', max(1, e['bp'] // MONO)); ts = e.get('tandem_share', 1.0); nc = e.get('n_classes', 1)
            out.append(dict(base, order=n, level='coarse', kind='RUN_SAT', start0=e['start0'], end=e['end'], bp=e['bp'], label=e.get('label', e['family'] + '.V1'), sublabel=e['family'], strand=e.get('strand', '+'),
                            rel_strand='', minority_strand_share=0.0, detail=f"run_id=SYN_R{n:05d};letter=;unit_bp={MONO};identity=97.0;copies={cp};subfamily_share=1.0;strand_basis=family;element_class=satellite;"
                                                                             f"catalogue_reverse_fraction=0.0;tandem_share={ts};n_classes={nc};top_class_share=1.0"))
        else:
            parts = e.get('parts') or []; top = max(parts, key=lambda p: p[1] - p[0]) if parts else None
            out.append(dict(base, order=n, level='coarse', kind='INT', start0=e['start0'], end=e['end'], bp=e['bp'], label='TE_insertion' if parts else 'unannotated', sublabel=(top[3] + '|' + top[4]) if top else 'none|none',
                            strand=top[5] if top else '.', rel_strand=top[5] if top else '.', minority_strand_share='', detail='TE_frac=1.0;RTE_bp=0;RTE_strand=.;insert_bp=0;class_source=planted;top_TE_label_59e='))
            for ra, rb, kd, lab, sub, s in parts:
                n += 1; out.append(dict(base, order=n, level='fine', kind=kd, start0=e['start0'] + ra, end=e['start0'] + rb, bp=rb - ra, label=lab, sublabel=sub, strand=s, rel_strand=s, minority_strand_share='', detail=''))
    return [{k: str(v) for k, v in r.items()} for r in out]


def levels_measure(loc, m, prng, nperm=50):
    """array_levels.analyse() and subtype() on the planted feature rows (imported, unchanged)"""
    lr = loci_row(loc, m); r = AL.analyse(lr, feature_rows(loc), AL.TH, prng, nperm); st, _ = AL.subtype(lr, r, AL.TH); n = len(r['good'])
    z = r['edit_z']; deg = (z != '' and abs(r['edit'] - r['edit_null']) < 1e-12 and z == 0)
    return dict(n_units=n, grammar_edit=r['edit'], grammar_null=r['edit_null'], grammar_z=z, grammar_degenerate=int(bool(deg)), n_types=len(r['types']), p2=r['p2'], p2_p=r['p2_p'], subtype=st,
                modal_run_sequence=' '.join(r['runseq'][0]))


def period_measure(loc, prng, nperm=40):
    """array_levels.period() on the anchor starts, as array_levels.main() calls it (unit starts + the start of the last anchor)"""
    m = collections.Counter()
    for r in loc['runs']: m[r['family']] += r['bp']
    dom = m.most_common(1)[0][0]; xs = [r['start0'] - loc['lo'] for r in loc['runs'] if r['family'] == dom]
    return AL.period(xs, loc['hi'] - loc['lo'], prng, nperm) if len(xs) >= 2 else None


# ------------------------------------------------------------------------------------------------ the planted cases
def blocks_jitter(rng, k, jit_pct, base=BLOCK_BP):
    """k + 1 block lengths; the UNIT length (block + spacer) is what the jitter is planted on, through the block copy number"""
    j = jit_pct / 100.0; return [max(MONO, int(round(base * (1 + rng.uniform(-j, j)) / MONO)) * MONO) for _ in range(k + 1)]


def locus_blocks_spacers(blocks, spacers, fam='SynSatA', parts=None, **kw):
    el = []
    for i, b in enumerate(blocks):
        el.append(dict(kind='run', family=fam, bp=b, strand='+'))
        if i < len(spacers): el.append(dict(kind='int', bp=len(spacers[i]), seq=spacers[i], parts=(parts[i] if parts else None)))
    return assemble(el, **kw)


def unit_jitter_blocks(rng, k, jit_pct, spacer_bp, base=BLOCK_BP):
    """block lengths such that the unit length varies by +-jit_pct % around base + spacer"""
    j = jit_pct / 100.0; U = base + spacer_bp
    return [max(MONO, int(round((U * (1 + rng.uniform(-j, j)) - spacer_bp) / MONO)) * MONO) for _ in range(k + 1)]


def plant_composite(rng, k, div, jit, spacer_bp):
    master = rseq(rng, spacer_bp); return locus_blocks_spacers(unit_jitter_blocks(rng, k, jit, spacer_bp), [pair_copy(rng, master, div) for _ in range(k)])


def plant_two_spacers(rng, k, div, jit, spacer_bp):
    ms = [rseq(rng, spacer_bp), rseq(rng, spacer_bp)]; return locus_blocks_spacers(unit_jitter_blocks(rng, k, jit, spacer_bp), [pair_copy(rng, ms[i % 2], div) for i in range(k)])


def plant_unrelated(rng, k, jit, spacer_bp, edge=0.0, mono=None):
    sp = []
    for _ in range(k):
        s = rseq(rng, spacer_bp)
        if edge > 0:                                                    # diverged monomers of the block at both ends of the spacer (run ends are fuzzy)
            e = int(spacer_bp * edge / 2); s = tandem(rng, mono, e, 0.15) + s[e:spacer_bp - e] + tandem(rng, mono, e, 0.15)
        sp.append(s[:spacer_bp])
    return locus_blocks_spacers(unit_jitter_blocks(rng, k, jit, spacer_bp), sp)


def plant_same_spacer_irregular(rng, k, div, spacer_bp):
    master = rseq(rng, spacer_bp); return locus_blocks_spacers(broken_stick(rng, (k + 1) * BLOCK_BP, k + 1), [pair_copy(rng, master, div) for _ in range(k)])


def plant_te_insertions(rng, k, spacer_bp, n_fam=1, truncated=False, random_orientation=True, div=2):
    lib = [rseq(rng, spacer_bp) for _ in range(n_fam)]; sp = []
    for _ in range(k):
        s = pair_copy(rng, lib[int(rng.integers(0, n_fam))], div)
        if truncated: s = s[len(s) - max(60, int(len(s) * rng.uniform(0.2, 1.0))):]       # 5' truncated copy
        if random_orientation and rng.random() < 0.5: s = rcb(s)
        sp.append(s)
    return locus_blocks_spacers(broken_stick(rng, (k + 1) * BLOCK_BP, k + 1), sp)


def plant_multi_family(rng, k, fams=('SynSatA', 'SynSatB'), shuffled=False, jit=10):
    """k units of runs A B (C) in a fixed order, runs adjacent (no other sequence); shuffled = the same runs in random order"""
    mono = {f: rseq(rng, MONO) for f in fams}; el = []
    for i in range(k + 1):
        for j, f in enumerate(fams):
            if i == k and j > 0: break
            bp = max(MONO, int(round(BLOCK_BP * (1.0 if j == 0 else 0.5) * (1 + rng.uniform(-jit / 100, jit / 100)) / MONO)) * MONO)
            el.append(dict(kind='run', family=f, bp=bp, strand='+', seq=tandem(rng, mono[f], bp)))
    if shuffled: idx = rng.permutation(len(el)); el = [el[i] for i in idx]
    return assemble(el)


def token_locus(rng, units):
    """units = list of part-name lists; each unit = one block + one interruption made of those parts (TE fine rows, 800 bp each);
    an empty list = an unannotated spacer"""
    el = []
    for ps in units + [None]:
        el.append(dict(kind='run', family='SynSatA', bp=BLOCK_BP, strand='+'))
        if ps is None: break
        if ps: el.append(dict(kind='int', bp=800 * len(ps), parts=[(800 * i, 800 * (i + 1), 'TE', 'LTR/unknown', nm[:-1], nm[-1]) for i, nm in enumerate(ps)]))
        else: el.append(dict(kind='int', bp=1600))
    return assemble(el)


def grammar_units(rng, k, n_parts, dropout):
    base = ['TE_plant%02d%s' % (i + 1, '+-'[i % 2]) for i in range(n_parts)]; U = []
    for _ in range(k):
        u = [p for p in base if rng.random() >= dropout]; U.append(u or [base[0]])
    return U


# ------------------------------------------------------------------------------------------------ multi-family motif of a run (copy level)
def mfu_motif(seq, max_lag=12, min_match=0.6):
    """COPY of the lag loop of multi_family_units.main(): seq = [(family, strand)] of the confident copies of one run, in order.
    Returns (period or '', best lag match)"""
    best = (0.0, 0)
    for k in range(2, min(max_lag, len(seq) // 2) + 1):
        mm = sum(seq[i] == seq[i + k] for i in range(len(seq) - k)) / (len(seq) - k)
        if mm > best[0] + 1e-9: best = (mm, k)
    return (best[1] if best[0] >= min_match else ''), best[0]


def tandem_share(seq): return sum(a == b for a, b in zip(seq, seq[1:])) / max(1, len(seq) - 1)


def higher_order_gate(seq):
    """the level-1 rule of array_levels.build_items() that sends a run to multi_family_units.py"""
    T = AL.TH; n = len(seq); nf = len({f for f, _ in seq}) or 1
    return n >= T['TILED_MIN_COPIES'] and tandem_share(seq) <= T['TILED_MAX'] and n / nf >= T['HOR_MIN_PASSES']


# ------------------------------------------------------------------------------------------------ association graph
def assoc_test(LOC, F, level='fine', perm=300, seed=1, min_count=5, zmin=3.0):
    """COPY of feature_association_graph.main() for the scope 'all' of every genome: observed edges, order null and strand null with
    the same random-number calls in the same order. LOC = {(genome, locus): loci row}, F = {(genome, locus): feature rows}."""
    rng = random.Random(seed); T = {}
    for k, rows in F.items():
        rows.sort(key=lambda r: int(r['order'])); t = FG.orient(FG.tokens(rows, level), LOC[k]['strand_major'])
        if len(t) >= 2: T[k] = t
    scopes = collections.defaultdict(list)
    for k in T: scopes[k[0]].append(k)
    obs = {k: FG.edges(t) for k, t in T.items()}; SO = {}; SN = {}; EID = {}; NO_ = {}; NS_ = {}
    for G, ks in scopes.items():
        O = collections.Counter(); nl = collections.Counter()
        for k in ks:
            O.update(obs[k])
            for e in obs[k]: nl[e] += 1
        SO[G] = O; SN[G] = nl; EID[G] = {e: i for i, e in enumerate(O)}; NO_[G] = np.zeros((len(O), perm), dtype=np.int32); NS_[G] = np.zeros((len(O), perm), dtype=np.int32)
    for k, t in T.items():
        ri = [i for i, x in enumerate(t) if x[3]]; oi = [i for i, x in enumerate(t) if not x[3]]; eid = EID[k[0]]
        for j in range(perm):
            p = list(t); rr = [t[i] for i in ri]; oo = [t[i] for i in oi]; rng.shuffle(rr); rng.shuffle(oo)
            for i, x in zip(ri, rr): p[i] = x
            for i, x in zip(oi, oo): p[i] = x
            q = [x if x[3] or x[2] == '.' or rng.random() < 0.5 else (x[0], x[1], FG.flip(x[2]), x[3]) for x in t]
            for arr, seq in ((NO_, p), (NS_, q)):
                for e, n in FG.edges(seq).items():
                    i = eid.get(e)
                    if i is not None: arr[k[0]][i, j] += n
    rows = []
    for G in sorted(scopes):
        O = SO[G]; eid = EID[G]
        for e, n in O.most_common():
            vo = NO_[G][eid[e]].astype(float); vs = NS_[G][eid[e]].astype(float)
            zo = (n - vo.mean()) / vo.std() if vo.std() > 0 else (0.0 if n == vo.mean() else float('inf'))
            zs = (n - vs.mean()) / vs.std() if vs.std() > 0 else (0.0 if n == vs.mean() else float('inf'))
            po = (1 + (vo >= n).sum()) / (perm + 1); ps = (1 + (vs >= n).sum()) / (perm + 1)
            over = [x for x, z in (('order', zo), ('strand', zs)) if n >= min_count and z >= zmin]
            rows.append(dict(level=level, genome=G, scope='all', edge=f'{e[1]}{e[2]} -> {e[4]}{e[5]}', key=e, observed=n, n_loci=SN[G][e], null_order_sd=float(vo.std()), null_strand_sd=float(vs.std()), z_order=zo, p_order=float(po),
                             z_strand=zs, p_strand=float(ps), over_represented=';'.join(over)))
    return rows, T


def bh(p):
    """Benjamini-Hochberg q values"""
    p = np.asarray(p, float); n = len(p)
    if not n: return p
    o = np.argsort(p); q = p[o] * n / (np.arange(n) + 1); q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty(n); out[o] = np.minimum(q, 1.0); return out


def norm_sf(z): return 0.5 * math.erfc(z / math.sqrt(2)) if math.isfinite(z) else 0.0


def edge_calls(rows, min_count=5, zmin=3.0, q=0.05):
    """adds to each edge row: tested (observed >= min_count), the script call on the order null, BH on the normal p of z_order,
    BH on the permutation p, Bonferroni on the normal p; all within one genome scope (rows of one genome)"""
    t = [r for r in rows if r['observed'] >= min_count]
    for r in rows: r.update(tested=int(r['observed'] >= min_count), call_script_order=int(r['observed'] >= min_count and r['z_order'] >= zmin), call_script_strand=int(r['observed'] >= min_count and r['z_strand'] >= zmin),
                            p_order_normal='', q_order_normal_BH='', q_order_perm_BH='', call_BH_normal=0, call_BH_perm=0, call_bonferroni=0)
    if t:
        pn = [norm_sf(r['z_order']) for r in t]; qn = bh(pn); qp = bh([r['p_order'] for r in t])
        for r, a, b, c in zip(t, pn, qn, qp): r.update(p_order_normal=a, q_order_normal_BH=float(b), q_order_perm_BH=float(c), call_BH_normal=int(b <= q), call_BH_perm=int(c <= q), call_bonferroni=int(a * len(t) <= q))
    return rows


def edge_calls_by_genome(rows, **kw):
    for G in sorted({r['genome'] for r in rows}): edge_calls([r for r in rows if r['genome'] == G], **kw)
    return rows


def assoc_genome(rng, n_loci=40, units=8, n_names=15, planted=None, single_part=False):
    """a synthetic genome for the association graph: every locus = `units` blocks of one of 5 satellite families and interruptions of
    1-3 TE parts drawn from n_names names (Zipf weights), random strands. planted = (n_loci_with_pair, occurrences per locus): the
    ordered pair TE_PLANT_A+ -> TE_PLANT_B- is written into that many interruptions (it replaces their parts, between two background
    parts). single_part: the degenerate design (every interruption of the planted loci is exactly one part TE_PLANT_A+)."""
    names = ['TE_bg%02d' % i for i in range(n_names)]; w = np.array([1.0 / (i + 1) for i in range(n_names)]); w /= w.sum(); LOC = {}; F = {}
    for li in range(n_loci):
        fam = 'SynSat%d' % (li % 5); U = []
        for _ in range(units): U.append([names[int(rng.choice(n_names, p=w))] + '+-'[int(rng.integers(0, 2))] for _ in range(int(rng.integers(1, 4)))])
        if planted and li < planted[0]:
            if single_part: U = [['TE_PLANT_A+'] for _ in range(units)]
            else:
                for ui in rng.choice(units, size=min(units, planted[1]), replace=False): U[int(ui)] = [U[int(ui)][0], 'TE_PLANT_A+', 'TE_PLANT_B-', U[int(ui)][-1]]
        loc = token_locus(rng, U); loc.update(genome='SYN', locus_id='SYN_L%04d' % li)
        for e in loc['runs']: e['family'] = fam
        k = ('SYN', loc['locus_id']); LOC[k] = dict(strand_major='+', arch_class='P'); F[k] = feature_rows(loc)
    return LOC, F


def shuffle_tokens_like_null(T, rng):
    """NEG- for real tables: every locus string shuffled once the way the order null does it (runs among run positions, the other
    tokens among the other positions), strands of non-run tokens flipped with probability 0.5: composition-matched random order"""
    out = {}
    for k, t in T.items():
        ri = [i for i, x in enumerate(t) if x[3]]; oi = [i for i, x in enumerate(t) if not x[3]]; p = list(t); rr = [t[i] for i in ri]; oo = [t[i] for i in oi]; rng.shuffle(rr); rng.shuffle(oo)
        for i, x in zip(ri, rr): p[i] = x
        for i, x in zip(oi, oo): p[i] = x
        out[k] = [x if x[3] or x[2] == '.' or rng.random() < 0.5 else (x[0], x[1], FG.flip(x[2]), x[3]) for x in p]
    return out


def assoc_test_tokens(T, perm=300, seed=1, min_count=5, zmin=3.0):
    """the same test on token strings that are already built (used for the shuffled NEG- of real tables); same statistics"""
    LOC = {k: dict(strand_major='+') for k in T}; F = {}
    for k, t in T.items():
        rows = []; n = 0
        for kd, nm, s, isrun in t:
            n += 1
            if isrun: rows.append(dict(order=str(n), level='coarse', kind='RUN_SAT' if kd == 'sat' else 'RUN_GENE', label=nm, sublabel=nm, strand=s))
            else:
                rows.append(dict(order=str(n), level='coarse', kind='INT', label='x', sublabel='x|x', strand='.')); n += 1
                rows.append(dict(order=str(n), level='fine', kind={'TE': 'TE', 'RTE': 'RTE', 'INS': 'INS', 'gene': 'NCRNA', 'gap': 'GAP', 'sat': 'SATN', 'int': 'TE'}[kd], label=nm, sublabel=nm if kd in ('TE', 'int') else '', strand=s))
        F[k] = rows
    return assoc_test(LOC, F, 'fine', perm, seed, min_count, zmin)[0]


# ------------------------------------------------------------------------------------------------ run pairs (lane signatures S1-S4)
def runpair_planted(rng, prng, d_priv, same_array, run_bp=6000, n_neg=6):
    """one planted pair through runpair_concordance (imported): family = a 200-bp consensus with a book of 6 letters (4 % from it);
    an array = 3 of the letters with its own frequencies and its own private changes (d_priv) on every letter; copies = letter + 1 %.
    POS-one-array-interrupted: both runs drawn from ONE array. NEG-two-arrays-of-one-family: from two arrays. The call rule of the
    lane is applied as written: POS- = halves and thirds of both runs, NEG- = both runs against n_neg runs of other arrays.
    S5 needs the profile windows of a real locus: not computed here (it stays without a value)."""
    import runpair_concordance as RP
    fam = rseq(rng, MONO); book = [mut(rng, fam, 0.04) for _ in range(6)]
    def array():
        pick = rng.choice(6, size=3, replace=False); fr = rng.dirichlet([2.0, 2.0, 2.0]); return [(int(i), mut(rng, book[int(i)], d_priv)) for i in pick], fr
    def run(arr, start):
        letters, fr = arr; n = run_bp // MONO; seq = []; cop = []; pos = start
        for _ in range(n):
            li, s = letters[int(rng.choice(3, p=fr))]; c = mut(rng, s, 0.01); seq.append(c); idn = 100.0 * (1 - sum(a != b for a, b in zip(c, s)) / MONO)
            cop.append((pos, pos + MONO, 'SynSatA', 'L%02d' % li, idn, MONO)); pos += MONO
        return dict(start0=start, end=pos, bp=pos - start, strand_on_chromosome='+'), b''.join(seq), cop
    maxlag = RP.TH['MAXLAG_MULT'] * MONO; s4 = RP.TH['S4_CAP_ALL']; A = array(); B = A if same_array else array()
    def pieces(arr, start):
        r, s, c = run(arr, start); return RP.pieces_of(r, s, c, None, None, s4, maxlag)
    F1, h1, t1 = pieces(A, 0); F2, h2, t2 = pieces(B, 50000)
    P = RP.pos_values(h1, t1) + RP.pos_values(h2, t2); D = RP.distances(F1, F2); N = []
    for i in range(n_neg):
        O = pieces(array(), 100000 * (i + 2))[0]; N.append(RP.distances(F1, O)); N.append(RP.distances(F2, O))
    calls = {s: RP.call(D[s], [p[s] for p in P], [n[s] for n in N])[0] for s in RP.SIGS}; comb = RP.combine(list(calls.values()))[0]
    return dict(calls, combined=comb, **{s + '_d': D[s] for s in RP.SIGS})


# ------------------------------------------------------------------------------------------------ the control run
ARCH_METHODS = ('arch.same_sequence_share', 'arch.unit_regularity', 'arch.P_criteria', 'arch.class_P', 'arch.recurrent_spacer_flag', 'levels.unit_period', 'arch.period_given_spacers', 'arch.orientation_binomial')
STRUCTURE = {'arch.same_sequence_share': 'recurrent_spacer_sequence', 'arch.unit_regularity': 'regular_unit_length', 'arch.P_criteria': 'recurrent_composite_unit', 'arch.class_P': 'class_P_rule',
             'arch.recurrent_spacer_flag': 'recurrent_spacer_flag', 'levels.unit_period': 'unit_period_vs_random_positions', 'arch.period_given_spacers': 'unit_period_given_interruption_lengths',
             'arch.orientation_binomial': 'spacer_orientation_coupled', 'levels.grammar_z': 'unit_composition_similarity', 'levels.second_order_period': 'alternating_unit_types', 'levels.subtype_mb': 'multi_block_unit',
             'mfu.motif_period': 'multi_family_motif', 'assoc.edge_z_script': 'over_represented_adjacency', 'assoc.edge_BH_normal': 'over_represented_adjacency_BH', 'runpair.combined': 'adjacent_runs_one_array'}
CRITERION = {'arch.same_sequence_share': 'n_units >= P_MIN_UNITS (4) and same_sequence_share >= P_MIN_SAME (0.5); containment >= SEQ_MIN_CONT (0.10) of forward 13-mers, same orientation',
             'arch.unit_regularity': 'n_units >= 4 and unit_regularity >= P_MIN_REG (0.7) at P_TOL 0.25', 'arch.P_criteria': 'the three class-P criteria (units, regularity, same sequence), class gates not applied',
             'arch.class_P': 'classify() returns P (G, R and relative span >= 0.80 are tested first)', 'arch.recurrent_spacer_flag': 'n_units >= 4, interruption-length regularity >= 0.7, same_sequence_share >= 0.5',
             'levels.unit_period': 'unit_period_strength_R >= PERIOD_MIN_R (0.5) and z >= 3 against random positions (array_levels.py, column periodic)',
             'arch.period_given_spacers': f'CV of unit lengths below the broken-stick null given the interruption lengths, p <= {PGS_ALPHA}',
             'arch.orientation_binomial': f'same orientation of >= {ORI_MIN_N} sharing interruptions against a 0.5 coin, p <= {ORI_ALPHA}',
             'levels.grammar_z': f'grammar_z <= {GRAMMAR_Z} (NOMINAL: array_levels.py reports z and holds no threshold); degenerate null = uninformative',
             'levels.second_order_period': f'second_order_period_units filled and second_order_p <= {P2_ALPHA}', 'levels.subtype_mb': 'subtype mb (>= 2 tandem families in a fixed order in >= MB_MIN 0.5 of >= 4 units)',
             'mfu.motif_period': 'motif_period_copies filled (best lag match >= MIN_LAG_MATCH 0.6, lags 2..12)', 'assoc.edge_z_script': 'observed >= 5 and z_order >= 3 (the script call, no correction)',
             'assoc.edge_BH_normal': 'observed >= 5 and Benjamini-Hochberg q <= 0.05 on the normal p of z_order (reported, not in the script)',
             'runpair.combined': 'combined call of the lane (>= 3 signatures agree, none opposes); S5 not computable on planted sequence'}
# what a planted case is for a method: POS (must be called), NEG (must not), INFO (reported, not part of the validation)
ROLE = {
    'POS-composite-unit': dict.fromkeys(ARCH_METHODS, 'POS'),
    'POS-two-alternating-spacers': {'arch.same_sequence_share': 'INFO', 'arch.unit_regularity': 'POS', 'arch.P_criteria': 'INFO', 'arch.class_P': 'INFO', 'arch.recurrent_spacer_flag': 'INFO', 'levels.unit_period': 'POS',
                                    'arch.period_given_spacers': 'POS', 'arch.orientation_binomial': 'INFO'},
    'NEG-unrelated-spacers-same-lengths': {'arch.same_sequence_share': 'NEG', 'arch.unit_regularity': 'INFO', 'arch.P_criteria': 'NEG', 'arch.class_P': 'NEG', 'arch.recurrent_spacer_flag': 'NEG', 'levels.unit_period': 'INFO',
                                           'arch.period_given_spacers': 'INFO', 'arch.orientation_binomial': 'NEG'},
    'NEG-same-spacer-irregular-positions': {'arch.same_sequence_share': 'INFO', 'arch.unit_regularity': 'NEG', 'arch.P_criteria': 'NEG', 'arch.class_P': 'NEG', 'arch.recurrent_spacer_flag': 'INFO', 'levels.unit_period': 'NEG',
                                            'arch.period_given_spacers': 'NEG', 'arch.orientation_binomial': 'INFO'},
    'NEG-one-array-TE-insertions': dict.fromkeys(ARCH_METHODS, 'NEG'),
}
ROLE['NEG-unrelated-spacers-satellite-edges'] = ROLE['NEG-unrelated-spacers-same-lengths']
import arch_block_homology as BH   # decisions AR2 / AR3 (2026-11-29): adjacent whole-block homology and junction architecture, same control framework
STRUCTURE.update(BH.ABH_STRUCTURE); CRITERION.update(BH.ABH_CRITERION); ROLE.update(BH.ABH_ROLE)
import module_order as MO          # decisions AR4 / AR5 (2026-11-29): the one ordered-token engine, same control framework
STRUCTURE[MO.METHOD] = MO.STRUCTURE; CRITERION[MO.METHOD] = MO.CRITERION; ROLE.update(MO.ORDER_ROLE)


def arch_record(loc, case, cell, rng, prng, T=AA.TH):
    m = arch_measure(loc, T); u = m['_units']; n = m['n_units']; pr = period_measure(loc, prng); ok4 = n >= T['P_MIN_UNITS']
    pg = period_given_spacers([x['sat_bp'] for x in u], [x['interruption_bp'] for x in u], rng, 400) if u else None; op = orientation_p(u, T)
    val = {'arch.same_sequence_share': m['same_sequence_share'], 'arch.unit_regularity': m['unit_regularity'], 'arch.P_criteria': m['P_criteria'], 'arch.class_P': int(m['arch_class'] == 'P'),
           'arch.recurrent_spacer_flag': m['recurrent_spacer'], 'levels.unit_period': pr['z'] if pr else float('nan'), 'arch.period_given_spacers': pg['p'] if pg else float('nan'),
           'arch.orientation_binomial': op['p'] if op else float('nan')}
    call = {'arch.same_sequence_share': int(ok4 and m['same_sequence_share'] >= T['P_MIN_SAME']), 'arch.unit_regularity': int(ok4 and m['unit_regularity'] >= T['P_MIN_REG']), 'arch.P_criteria': m['P_criteria'],
            'arch.class_P': int(m['arch_class'] == 'P'), 'arch.recurrent_spacer_flag': m['recurrent_spacer'], 'levels.unit_period': int(bool(pr) and pr['R'] >= AL.TH['PERIOD_MIN_R'] and pr['z'] >= PERIOD_Z),
            'arch.period_given_spacers': int(bool(pg) and pg['p'] <= PGS_ALPHA), 'arch.orientation_binomial': int(bool(op) and op['p'] <= ORI_ALPHA)}
    return dict(case=case, cell=cell, val=val, call=call, arch_class=m['arch_class'], containment=m['seq_containment_median'])


def cellkey(units='', divergence_pct='', jitter_pct='', spacer_bp='', variant=''): return (units, divergence_pct, jitter_pct, spacer_bp, variant)
CELL_COLS = ['units', 'divergence_pct', 'jitter_pct', 'spacer_bp', 'variant']


def run_controls(reps=20, seed=1, quick=False, log=None):
    """every planted case through every call. Returns (records, power_rows, controls_rows). quick = a small grid for the unit tests."""
    rng = np.random.default_rng(seed); prng = random.Random(seed); say = log or (lambda *a: None); REC = []; t0 = time.time()
    ks = (4, 10) if quick else UNIT_BINS; divs = (0, 10, 30) if quick else DIVS; jits = (0, 20) if quick else JITS; sps = (1000, 6000) if quick else SPACERS
    # ---- A composite units and their negatives (sequence level)
    for k in ks:
        for sp in sps:
            for dv in divs:
                for jt in jits:
                    for _ in range(reps): REC.append(arch_record(plant_composite(rng, k, dv, jt, sp), 'POS-composite-unit', cellkey(k, dv, jt, sp), rng, prng))
            mono = rseq(rng, MONO)
            for i in range(reps if quick else reps * 5):                # the NEG- cases that can be called get 5 x the cases (300 per case and size): a 5 % limit read on 60 cases is noise
                if i < reps:
                    REC.append(arch_record(plant_two_spacers(rng, k, 5, 10, sp), 'POS-two-alternating-spacers', cellkey(k, 5, 10, sp), rng, prng))
                    REC.append(arch_record(plant_unrelated(rng, k, 10, sp), 'NEG-unrelated-spacers-same-lengths', cellkey(k, '', 10, sp), rng, prng))
                    for ed in (0.2, 0.5): REC.append(arch_record(plant_unrelated(rng, k, 10, sp, ed, mono), 'NEG-unrelated-spacers-satellite-edges', cellkey(k, '', 10, sp, 'satellite-derived share %d %%' % (ed * 100)), rng, prng))
                REC.append(arch_record(plant_same_spacer_irregular(rng, k, 5, sp), 'NEG-same-spacer-irregular-positions', cellkey(k, 5, '', sp), rng, prng))
                for nf, tr in ((1, False), (1, True), (5, True)):
                    REC.append(arch_record(plant_te_insertions(rng, k, sp, nf, tr), 'NEG-one-array-TE-insertions', cellkey(k, 2, '', sp, '%d element famil%s, %s, random orientation' % (nf, 'y' if nf == 1 else 'ies', 'truncated' if tr else 'full length')), rng, prng))
        say(f'arch cases, units {k}: {time.time() - t0:.0f} s')
    # ---- B unit grammar, unit types, multi-block units (token level; array_levels.analyse)
    gk = (4, 10) if quick else (4, 6, 10, 20); nperm = 30 if quick else 60; lreps = reps if quick else reps * 3      # 60 planted loci per case, variant and size at the default: a NEG- limit of 5 % needs that many
    def lev_rec(loc, case, cell, methods, **kw):
        m = arch_measure(loc); L = levels_measure(loc, m, prng, nperm); val = {}; call = {}
        if 'levels.grammar_z' in methods:
            tested = L['n_units'] >= AL.TH['MIN_UNITS'] and L['grammar_z'] != '' and not L['grammar_degenerate']
            val['levels.grammar_z'] = L['grammar_z'] if tested else float('nan'); call['levels.grammar_z'] = int(bool(tested) and L['grammar_z'] <= GRAMMAR_Z)
        if 'levels.second_order_period' in methods: val['levels.second_order_period'] = L['p2_p'] if L['p2'] != '' else float('nan'); call['levels.second_order_period'] = int(L['p2'] != '' and L['p2_p'] <= P2_ALPHA)
        if 'levels.subtype_mb' in methods: val['levels.subtype_mb'] = int(L['subtype'] == 'mb'); call['levels.subtype_mb'] = int(L['subtype'] == 'mb')
        rec = dict(case=case, cell=cell, val=val, call=call, arch_class=m['arch_class'], degenerate=L['grammar_degenerate'], extra=L); rec.update(kw); REC.append(rec); return L
    for k in gk:
        for npart in (1, 2, 4):
            for dr in (0.0, 0.1, 0.3):
                for _ in range(lreps):
                    U = grammar_units(rng, k, npart, dr); v = f'{npart} part(s) per unit, {int(dr * 100)} % of parts absent'
                    lev_rec(token_locus(rng, U), 'POS-composite-unit-grammar', cellkey(k, variant=v), ('levels.grammar_z',), design=(npart >= 2 and dr <= 0.1))
                    pool = [p for u in U for p in u]; idx = rng.permutation(len(pool)); pool = [pool[i] for i in idx]; S = []; i = 0
                    for u in U: S.append(pool[i:i + len(u)]); i += len(u)
                    lev_rec(token_locus(rng, S), 'NEG-shuffled-feature-order', cellkey(k, variant=v), ('levels.grammar_z',))
                    if npart >= 2: lev_rec(token_locus(rng, [[u[i] for i in rng.permutation(len(u))] for u in U]), 'NEG-part-order-shuffled-within-unit', cellkey(k, variant=v), ('levels.grammar_z',))
        X = ['TE_plantX1+', 'TE_plantX2-']; Y = ['TE_plantY1-', 'TE_plantY2+', 'TE_plantY3+']
        for _ in range(lreps):
            alt = [X if i % 2 == 0 else Y for i in range(k)]; lev_rec(token_locus(rng, alt), 'POS-two-alternating-spacers', cellkey(k, variant='two annotated spacers (different TE names)'), ('levels.second_order_period',))
            lev_rec(token_locus(rng, [[] for _ in range(k)]), 'POS-two-alternating-spacers', cellkey(k, variant='two unannotated spacers (same token): outside the input of the method'), ('levels.second_order_period',), role='INFO')
            sh = [alt[i] for i in rng.permutation(k)]; lev_rec(token_locus(rng, sh), 'NEG-two-unit-types-random-order', cellkey(k, variant='two annotated spacers (different TE names)'), ('levels.second_order_period',))
            for fams, nm in ((('SynSatA', 'SynSatB'), 'AB'), (('SynSatA', 'SynSatB', 'SynSatC'), 'ABC')):
                lev_rec(plant_multi_family(rng, k, fams), 'POS-multi-family-unit-' + nm, cellkey(k), ('levels.subtype_mb',)); lev_rec(plant_multi_family(rng, k, fams, shuffled=True), 'NEG-shuffled-run-order', cellkey(k, variant='runs of ' + nm), ('levels.subtype_mb',))
        say(f'level cases, units {k}: {time.time() - t0:.0f} s')
    # ---- C multi-family motif of one run (copy level)
    for n in ((8, 40) if quick else (8, 12, 20, 40, 100)):
        for motif in ('AB', 'ABC', 'ABCD'):
            for drop in (0.0, 0.1, 0.2):
                for _ in range(reps * 3):
                    full = [(motif[i % len(motif)], '+') for i in range(int(n / (1 - drop)) + 1)]; seq = [x for x in full if rng.random() >= drop][:n]
                    per, mm = mfu_motif(seq); REC.append(dict(case='POS-multi-family-motif-' + motif, cell=cellkey(n, variant=f'{int(drop * 100)} % of copies lost'), val={'mfu.motif_period': mm}, call={'mfu.motif_period': int(per != '')}, design=drop <= 0.1))
            for _ in range(reps * 3):
                seq = [(motif[i % len(motif)], '+') for i in range(n)]; sh = [seq[i] for i in rng.permutation(n)]; per, mm = mfu_motif(sh)
                REC.append(dict(case='NEG-shuffled-copy-order', cell=cellkey(n, variant='composition of ' + motif + '; any order (most such runs do not reach the script)'), val={'mfu.motif_period': mm}, call={'mfu.motif_period': int(per != '')}, role='INFO'))
                for _try in range(200):                                # conditional NEG-: random order that still passes the level-1 higher-order gate
                    sh = [seq[i] for i in rng.permutation(n)]
                    if higher_order_gate(sh): break
                else: continue
                per, mm = mfu_motif(sh)                            # two families that rarely sit next to themselves ARE the motif A B: that case is no negative (INFO)
                REC.append(dict(case='NEG-shuffled-copy-order-passing-higher-order-gate', cell=cellkey(n, variant='composition of ' + motif), val={'mfu.motif_period': mm}, call={'mfu.motif_period': int(per != '')},
                                role='INFO' if motif == 'AB' else 'NEG'))
    say(f'motif cases: {time.time() - t0:.0f} s')
    # ---- D association graph
    AS = []; perm = 100 if quick else 300; ng = 2 if quick else max(4, reps // 3)
    for nl in ((5, 20) if quick else (3, 5, 10, 20)):
        for occ in ((2,) if quick else (1, 2, 4)):
            for g in range(ng):
                LOC, F = assoc_genome(rng, planted=(nl, occ)); rows = edge_calls(assoc_test(LOC, F, 'fine', perm, seed + g)[0]); nt = sum(r['tested'] for r in rows if 'PLANT' not in r['edge'])
                pe = [r for r in rows if r['edge'] == 'TE_PLANT_A+ -> TE_PLANT_B-']; r = pe[0] if pe else None
                for meth, col in (('assoc.edge_z_script', 'call_script_order'), ('assoc.edge_BH_normal', 'call_BH_normal'), ('assoc.edge_BH_perm', 'call_BH_perm'), ('assoc.edge_z_script_strand', 'call_script_strand')):
                    REC.append(dict(case='POS-planted-adjacency', cell=cellkey(variant=f'{nl:02d} loci x {occ} occurrence(s) per locus; observed {nl * occ}'), val={meth: (r['z_strand' if 'strand' in meth else 'z_order'] if r else float('nan'))}, call={meth: int(bool(r) and r[col])}, design=nl * occ >= 5))
                    bgc = sum(x[col] for x in rows if 'PLANT' not in x['edge']); AS.append(dict(method=meth, kind='background edges of planted genomes', tested=nt, called=bgc))
    for g in range(ng * 2):
        LOC, F = assoc_genome(rng); rows = edge_calls(assoc_test(LOC, F, 'fine', perm, seed + 100 + g)[0]); nt = sum(r['tested'] for r in rows)
        for meth, col in (('assoc.edge_z_script', 'call_script_order'), ('assoc.edge_BH_normal', 'call_BH_normal'), ('assoc.edge_BH_perm', 'call_BH_perm'), ('assoc.edge_z_script_strand', 'call_script_strand')):
            AS.append(dict(method=meth, kind='NEG-composition-matched-random-order', tested=nt, called=sum(r[col] for r in rows)))
    for g in range(2 if quick else 5):                                 # the degenerate design: one satellite family + one part type per locus
        LOC, F = assoc_genome(rng, planted=(10, 8), single_part=True); rows = edge_calls(assoc_test(LOC, F, 'fine', perm, seed + 200 + g)[0])
        for r in rows:
            if r['edge'].endswith('-> TE_PLANT_A+') and r['edge'].startswith('SynSat'):
                REC.append(dict(case='POS-planted-adjacency-single-part-loci', cell=cellkey(variant=f'satellite -> one part type, every unit, 10 loci; null sd {r["null_order_sd"]:.2f}'), val={'assoc.edge_z_script': r['z_order']}, call={'assoc.edge_z_script': r['call_script_order']},
                                degenerate=int(r['null_order_sd'] == 0)))
    say(f'association cases: {time.time() - t0:.0f} s')
    # ---- E run pairs
    try:
        for dp in ((0.03,) if quick else (0.01, 0.03, 0.08)):
            for same in (True, False):
                for _ in range(4 if quick else reps * 3):
                    r = runpair_planted(rng, prng, dp, same); case = 'POS-one-array-interrupted' if same else 'NEG-two-arrays-of-one-family'; want = 'within-array-like'
                    val = {'runpair.' + s: r[s + '_d'] for s in ('S1', 'S2', 'S3', 'S4')}; call = {'runpair.' + s: int(r[s] == want) for s in ('S1', 'S2', 'S3', 'S4')}; call['runpair.combined'] = int(r['combined'] == want)
                    val['runpair.combined'] = float('nan')
                    REC.append(dict(case=case, cell=cellkey(variant=f'private changes of an array {dp * 100:g} %'), val=val, call=call, raw=r))
        say(f'run-pair cases: {time.time() - t0:.0f} s')
    except Exception as e:                                             # reported, never hidden
        say('run-pair cases NOT RUN:', repr(e)); REC.append(dict(case='RUN-PAIR-NOT-RUN', cell=cellkey(variant=repr(e)[:200]), val={}, call={}))
    # ---- F adjacent whole-block homology and junction architecture (arch_block_homology.py; one continuous array per planted locus)
    REC += BH.control_records(reps, quick, seed); say(f'block-homology cases: {time.time() - t0:.0f} s')
    # ---- G order recurrence of the token string (module_order.py): copied block order against the same composition in random order and one-family insertions
    REC += MO.control_records(reps, quick, seed); say(f'order-recurrence cases: {time.time() - t0:.0f} s')
    return REC, power_table(REC), controls_table(REC, AS), AS


def role_of(case, method, rec=None):
    if rec is not None and 'role' in rec: return rec['role']
    if case in ROLE and method in ROLE[case]: return ROLE[case][method]
    if case == 'POS-planted-adjacency-single-part-loci': return 'INFO'
    return 'POS' if case.startswith('POS-') else ('NEG' if case.startswith('NEG-') else 'INFO')


def power_table(REC):
    agg = collections.defaultdict(list)
    for r in REC:
        for mth, c in r['call'].items(): agg[(mth, r['case'], r['cell'], role_of(r['case'], mth, r))].append((c, r['val'].get(mth, float('nan')), r.get('arch_class', ''), r.get('degenerate', 0)))
    out = []
    for (mth, case, cell, ro), v in sorted(agg.items(), key=lambda z: (z[0][0], z[0][1], tuple(str(x).zfill(6) for x in z[0][2]))):
        vals = np.array([x[1] for x in v if isinstance(x[1], (int, float)) and x[1] == x[1] and math.isfinite(x[1])], float); cls = collections.Counter(x[2] for x in v if x[2])
        out.append(dict(method=mth, structure=STRUCTURE.get(mth, mth), case=case, role=ro, in_design_range=int(in_design(cell)), **dict(zip(CELL_COLS, cell)), n=len(v), called=sum(x[0] for x in v), call_rate=round(sum(x[0] for x in v) / len(v), 4),
                        n_with_value=len(vals), value_p05=round(float(np.percentile(vals, 5)), 4) if len(vals) else '', value_median=round(float(np.median(vals)), 4) if len(vals) else '', value_p95=round(float(np.percentile(vals, 95)), 4) if len(vals) else '',
                        degenerate_null=sum(x[3] for x in v), architecture_class_of_the_planted_loci=';'.join(f'{k}:{n}' for k, n in cls.most_common()), criterion=CRITERION.get(mth, '')))
    return out


def in_design(cell):
    u, dv, jt, sp, var = cell
    return (u == '' or (isinstance(u, int) and u >= DESIGN['units_min'])) and (dv == '' or dv <= DESIGN['div_max']) and (jt == '' or jt <= DESIGN['jit_max'])


NEGCAT_COLS = ['method', 'structure', 'size', 'neg_case', 'variant', 'spacer_bp', 'n', 'called', 'call_rate', 'call_rate_lo95', 'call_rate_hi95', 'max_false', 'within_limit']
_NEGROWS = []


def wilson(k, n, z=1.959964):
    """Wilson 95 % interval of a proportion k / n: (low, high), '' when n = 0"""
    if not n: return '', ''
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return round(max(0.0, c - h), 4), round(min(1.0, c + h), 4)


def neg_category_table(REC, AS=()):
    """decision AR1: one row per method, size and NEG- category (case x variant x spacer length) with its call rate and Wilson 95 %
    interval: the table arch_evidence_neg_categories.tsv (the controls table keeps the worst category and the text list)"""
    controls_table(REC, AS); return [dict(r) for r in _NEGROWS]


def claim_control_inventory():
    """decision AR1: which planted cases stand behind each structure: {structure: {method, POS: [cases], NEG: [cases], INFO: [cases]}} from ROLE"""
    inv = {}
    for case, roles in sorted(ROLE.items()):
        for mth, ro in roles.items():
            d = inv.setdefault(STRUCTURE.get(mth, mth), dict(method=mth, POS=[], NEG=[], INFO=[]))
            if case not in d[ro]: d[ro].append(case)
    return inv


def controls_table(REC, AS=()):
    """per method and per SIZE (planted number of units / copies / loci carrying the pair; 'all' = every size of the design range
    pooled): POS- recovery inside the design range (pooled, and the weakest cell) and the NEG- case with the highest call rate.
    A method is validated at a size only when the pooled POS- recovery is >= MIN_POWER and EVERY NEG- case of that size is
    <= MAX_FALSE.
    CHANGED 2026-11-29 (author: per-cell rule everywhere, decision AR1): EVERY POS- cell of the design range must reach MIN_POWER on
    its own (evidence_status.validate_cells); the pooled recovery is still written, for reading only."""
    pos = collections.defaultdict(lambda: collections.defaultdict(list)); neg = collections.defaultdict(lambda: collections.defaultdict(list)); keys = set()
    for r in REC:
        for mth, c in r['call'].items():
            ro = role_of(r['case'], mth, r); ok = r['design'] if 'design' in r else in_design(r['cell'])
            for size in (r['cell'][0], 'all'):
                if size == '': continue
                keys.add((mth, size))
                if ro == 'POS' and ok: pos[(mth, size)][(r['case'],) + r['cell']].append(c)
                if ro == 'NEG' and (size != 'all' or r['cell'][0] == '' or r['cell'][0] >= DESIGN['units_min']): neg[(mth, size)][(r['case'], r['cell'][4], r['cell'][3])].append(c)   # decision AR1: a NEG- category = case x variant x spacer length
    for a in AS:                                                       # association graph: NEG- unit = a tested edge of a genome without the planted pair
        if a['kind'] == 'NEG-composition-matched-random-order':
            neg[(a['method'], 'all')][(a['kind'], 'per tested edge')].extend([1] * a['called'] + [0] * (a['tested'] - a['called'])); keys.add((a['method'], 'all'))
    out = []; _NEGROWS.clear()
    for mth, size in sorted(keys, key=lambda z: (z[0], -1 if z[1] == 'all' else z[1])):
        P = pos.get((mth, size), {}); N = neg.get((mth, size), {}); pn = sum(len(v) for v in P.values()); pr = sum(sum(v) for v in P.values())
        weak = min(P.items(), key=lambda z: sum(z[1]) / len(z[1])) if P else None; worst = max(N.items(), key=lambda z: sum(z[1]) / len(z[1])) if N else None
        nn = len(worst[1]) if worst else 0; nc = sum(worst[1]) if worst else 0
        V = ES.validate_cells([(' | '.join(str(x) for x in k), sum(v), len(v)) for k, v in P.items()], [(' | '.join(str(x) for x in k), sum(v), len(v)) for k, v in N.items()]); val = V['validation']   # per cell (AR1), never pooled
        note = ''
        if mth.startswith('assoc.'):
            ca = [a for a in AS if a['method'] == mth and a['kind'] == 'NEG-composition-matched-random-order']; tot = sum(a['called'] for a in ca)
            note = (f'size = loci carrying the planted pair; NEG- only in the row all: {tot} edges called in {len(ca)} genomes without any planted adjacency '
                    f'({tot / max(1, len(ca)):.2f} per genome of {sum(a["tested"] for a in ca) / max(1, len(ca)):.0f} tested edges)')
        if mth.startswith('runpair.'): note = 'S5 (profile windows) not computable on planted sequence; the combined call here uses S1-S4'
        if mth == 'levels.grammar_z': note = 'the criterion z <= -3 is NOMINAL (no threshold in array_levels.py); design range = >= 2 parts per unit and <= 10 % of parts absent; a degenerate null is not a test'
        if mth == 'mfu.motif_period': note = 'size = confident copies in the run; design range = <= 10 % of copies lost'
        out.append(dict(method=mth, structure=STRUCTURE.get(mth, mth), size=size, criterion=CRITERION.get(mth, ''), design_range=f"units >= {DESIGN['units_min']}; divergence <= {DESIGN['div_max']} %; unit-length jitter <= {DESIGN['jit_max']} %",
                        pos_n=pn, pos_recovered=pr, sensitivity=round(pr / pn, 4) if pn else '', weakest_pos_cell=(' | '.join(str(x) for x in weak[0] if x != '') if weak else ''),
                        weakest_pos_cell_rate=round(sum(weak[1]) / len(weak[1]), 4) if weak else '', weakest_pos_cell_n=len(weak[1]) if weak else 0, weakest_pos_cell_recovered=sum(weak[1]) if weak else 0, pos_cells=len(P),
                        validation_rule='per cell: every POS- cell >= MIN_POWER and every NEG- case <= MAX_FALSE', failing_cells='; '.join(V['failing']) if val == 'FAILED_VALIDATION' else '', neg_cases=len(N), neg_n_all=sum(len(v) for v in N.values()), neg_called_all=sum(sum(v) for v in N.values()),
                        worst_neg_case=(' | '.join(str(x) for x in worst[0] if x != '') if worst else ''), worst_neg_n=nn, worst_neg_called=nc, worst_neg_call_rate=round(nc / nn, 4) if nn else '',
                        neg_case_rates='; '.join(f"{' | '.join(str(x) for x in k if x != '')}: {sum(v)}/{len(v)}" for k, v in sorted(N.items(), key=lambda z: -sum(z[1]) / len(z[1]))),
                        sensitivity_lo95=wilson(pr, pn)[0], sensitivity_hi95=wilson(pr, pn)[1], weakest_pos_cell_rate_lo95=wilson(sum(weak[1]), len(weak[1]))[0] if weak else '', worst_neg_call_rate_hi95=wilson(nc, nn)[1],
                        min_power=ES.MIN_POWER, max_false=ES.MAX_FALSE, method_validation=val, note=note))
        for k, v in sorted(N.items(), key=lambda z: str(z[0])):
            _NEGROWS.append(dict(method=mth, structure=STRUCTURE.get(mth, mth), size=size, neg_case=k[0], variant=k[1], spacer_bp=k[2] if len(k) > 2 else '', n=len(v), called=sum(v), call_rate=round(sum(v) / len(v), 4),
                                 call_rate_lo95=wilson(sum(v), len(v))[0], call_rate_hi95=wilson(sum(v), len(v))[1], max_false=ES.MAX_FALSE, within_limit='yes' if sum(v) / len(v) <= ES.MAX_FALSE else 'no'))
    return out + missing_control_rows(out)


def missing_control_rows(CT):
    """a part of a method that no planted case covers is a MISSING control set: the method cannot be better than PROVISIONAL"""
    if any(r['method'] == 'runpair.combined' for r in CT) and not any(str(r['size']).startswith('MISSING-CONTROL') and r['method'] == 'runpair.combined' for r in CT):
        return [dict(method='runpair.combined', structure=STRUCTURE['runpair.combined'], size='MISSING-CONTROL:S5-profile-windows', criterion=CRITERION['runpair.combined'], design_range='', pos_n=0, pos_recovered=0, sensitivity='', weakest_pos_cell_n=0, weakest_pos_cell_recovered=0, pos_cells=0,
                     neg_cases=0, worst_neg_n=0, worst_neg_called=0, worst_neg_call_rate='', min_power=ES.MIN_POWER, max_false=ES.MAX_FALSE, method_validation=ES.method_validation(0, 0, 0, 0),
                     note='signature S5 (label-free profile windows of a real locus) has no planted POS- / NEG- case; the combined call of the lane uses S1-S5, so its controls are incomplete')]
    return []


def validation_of(CT, method, n=None):
    """method_validation of a method at the size of an object: the row of the largest planted size <= n; the row 'all' when n is
    None or the method has no size rows; PROVISIONAL below the smallest planted size (no control of that size). Returns
    (validation, size used)"""
    rows = {str(r['size']): r for r in CT if r['method'] == method}
    if not rows: return 'PROVISIONAL', ''
    if n is not None:
        sizes = sorted(int(k) for k in rows if k.isdigit()); b = [x for x in sizes if x <= n]
        if b: return rows[str(b[-1])]['method_validation'], b[-1]
        if sizes: return 'PROVISIONAL', ''
    return (rows['all']['method_validation'], 'all') if 'all' in rows else ('PROVISIONAL', '')


def units_bin(n, bins=UNIT_BINS):
    b = [x for x in bins if x <= n]; return b[-1] if b else ''


def spacer_bin(bp, bins=SPACERS):
    return min(bins, key=lambda x: abs(math.log(max(bp, 1)) - math.log(x)))


def fingerprint():
    """md5 of every threshold a call depends on: controls computed under another fingerprint are not the controls of this run"""
    import hashlib, json
    d = dict(AA={k: AA.TH[k] for k in sorted(AA.TH)}, AL={k: AL.TH[k] for k in sorted(AL.TH)}, DESIGN=DESIGN, const=[PERIOD_Z, GRAMMAR_Z, P2_ALPHA, PGS_ALPHA, ORI_ALPHA, ORI_MIN_N], MIN_POWER=ES.MIN_POWER, MAX_FALSE=ES.MAX_FALSE,
             grid=[UNIT_BINS, DIVS, JITS, SPACERS, BLOCK_BP, MONO], ABH=dict(TH={k: BH.TH[k] for k in sorted(BH.TH)}, grid={k: list(v) for k, v in sorted(BH.GRID.items())}, method=BH.METHOD),
             ORDER=dict(TH={k: MO.TH[k] for k in sorted(MO.TH)}, grid={k: list(v) for k, v in sorted(MO.GRID.items())}, design=MO.DESIGN, method=MO.METHOD))
    return hashlib.md5(json.dumps(d, sort_keys=True).encode()).hexdigest()


def wr(path, rows, cols=None):
    cols = cols or (list(rows[0].keys()) if rows else ['empty'])
    with open(path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(cols)
        for r in rows: w.writerow([r.get(c, '') for c in cols])


def write_arch_dir(loci, D):
    """a small architecture folder (loci.tsv, features.tsv, composite_units.tsv) from planted loci: the input form of
    array_levels.py, feature_association_graph.py and arch_evidence.py. Used by the unit tests."""
    os.makedirs(D, exist_ok=True); L = []; FE = []; CU = []
    for loc in loci:
        m = arch_measure(loc); r = loci_row(loc, m); r.update(v46_call='', class_v46rule=''); L.append(r); FE += feature_rows(loc)
        for u in m['_units']: CU.append(dict(genome=loc['genome'], locus_id=loc['locus_id'], locus_class=m['arch_class'], chrom=loc['chrom'], family=m['dominant_family'], **{k: u.get(k, '') for k in
                                             ('unit_index', 'unit_start0', 'unit_end', 'unit_bp', 'sat_bp', 'interruption_bp', 'has_gap', 'sat_strand', 'seq_containment', 'seq_rel', 'is_reference_interruption')}))
    cols = []
    for r in L:
        for k in r:
            if k not in cols: cols.append(k)
    wr(os.path.join(D, 'loci.tsv'), L, cols); wr(os.path.join(D, 'features.tsv'), FE, AA.FEAT_COLS)
    wr(os.path.join(D, 'composite_units.tsv'), CU, ['genome', 'locus_id', 'locus_class', 'chrom', 'unit_index', 'family', 'unit_start0', 'unit_end', 'unit_bp', 'sat_bp', 'interruption_bp', 'has_gap', 'sat_strand', 'seq_containment', 'seq_rel', 'is_reference_interruption'])


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0]); ap.add_argument('out'); ap.add_argument('--reps', type=int, default=20); ap.add_argument('--seed', type=int, default=1); ap.add_argument('--quick', action='store_true')
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    REC, PW, CT, AS = run_controls(a.reps, a.seed, a.quick, log=lambda *x: print(time.strftime('%H:%M:%S'), *x, flush=True))
    wr(os.path.join(a.out, 'arch_evidence_neg_categories.tsv'), neg_category_table(REC, AS), NEGCAT_COLS)
    wr(os.path.join(a.out, 'arch_evidence_power.tsv'), PW); wr(os.path.join(a.out, 'arch_evidence_controls.tsv'), CT); wr(os.path.join(a.out, 'arch_evidence_assoc_null_genomes.tsv'), AS)
    import json
    json.dump(dict(fingerprint=fingerprint(), reps=a.reps, seed=a.seed, quick=a.quick, planted_loci=len(REC), written=time.strftime('%Y-%m-%d %H:%M:%S')), open(os.path.join(a.out, 'arch_evidence_controls_manifest.json'), 'w'), indent=1)
    for r in CT: print(r['method'], r['size'], r['method_validation'], 'sensitivity', r['sensitivity'], 'worst NEG-', r['worst_neg_call_rate'], r.get('worst_neg_case', ''))


if __name__ == '__main__':
    main()
