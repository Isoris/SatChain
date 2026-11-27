"""c4_guided.py (2026-11-21, compounds_v4 step 3): sequence-guided reconstruction (Method B) of compound modules, compared with the
de novo result of compound_scan_v4.
Loci: the priority loci (GT15, GT72 = tuning loci; Gar AG:258; Mac LG24 AC 11090/11091 region) + HELD-OUT loci (c4_common.held_out:
blocks with >= 3 junction modules or an anchor-cut joint test, outside the tuning span and the priority loci; never used to set a
parameter) + every other block with a test P ('catalogue', used by c4_catalogue.py). Window = locus +- 500 bp.
 1. Queries (from the de novo result of the locus; an element is searched with the locus's own copy sequences = every distinct copy
    sequence with >= 2 copies in the locus, longest first, because the genome-wide reference can differ from the local copies): every v4 element with >= 2 copies in the locus that is DISTINCTIVE (reference >= 9 bp,
    <= 60 % of its positions inside the primitive motif's period) or a joint-test candidate of an anchor-cut block (needed for the
    anchor-token runs; flagged non-distinctive) and one sequence per recurring
    junction group (the most common sequence of the group).
 2. Direct search, both strands, edit budget scaled to length: elements k = floor(L / 12) (e_survey rule), junctions k = floor(0.10 L)
    (= the 90 % junction identity). All hits with <= k edits are taken by repeated edlib HW search with the hit masked (N).
    Overlapping hits of different queries: the one with more matched bases is kept.
 3. Between consecutive kept hits: the primitive-motif tract (bp in (motif)n tracts by the scanner's tract rule, length in motif
    units, other bp).
 4. Candidate module boundaries: junction-query hits (blocks with junction modules) or the first hit of every run of joint-anchor
    hits (anchor-cut blocks); de novo boundaries = recurring-junction starts / first copy of every joint-anchor token.
    Agreement per boundary: a guided boundary within +- 10 bp of the de novo one (recall) and vice versa (precision).
    Element copies: share of de novo copies overlapped by a guided hit of the same query; guided-only hits are listed by place.
 5. NEG- motifs: 3 base-shuffled versions of every query (same composition, same k) searched in the same window; NEG- boundaries =
    shuffled junction / anchor hits inside the locus.
 6. Genome-wide search of the priority loci's distinctive queries >= 12 bp (and one shuffle each): pigeonhole exact seeds (k + 1
    pieces, re.finditer) + edlib verification, both strands; pieces with > 300,000 exact hits are skipped (noted, lower sensitivity).
Outputs extras/compounds_v4/guided/{occurrences,tracts,boundaries,elements,summary,genome}.tsv. usage: c4_guided.py [--fresh]
v5.0 checkpoint (2026-11-27): progressive saving per locus and per genome x chromosome of the genome-wide search (guided/_checkpoint/
guided.jsonl); same draws and same bytes as before (the generator state is saved with every locus; see the comment at the loci loop)."""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import sys, os, re, random, collections, time
import edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import c4_common as C
import checkpoint as CK                     # v5.0 checkpoint (2026-11-27): units = locus, genome x chromosome; --fresh = start again
FRESH = True if '--fresh' in sys.argv else None
S = C.scanner(); rng = random.Random(3); t0 = time.time()
OUT = f'{C.C4}/guided'; os.makedirs(OUT, exist_ok=True); TOL = 10; PAD = 500


def search(q, s, k):
    """all hits of q (both strands) in s with <= k edits: [(start, end, strand, edits)]"""
    hits = []
    for strand, qq in (('+', q), ('-', C.sq.rc(q))):
        w = s
        for _ in range(2000):
            a = edlib.align(qq, w, mode='HW', task='locations', k=k)
            if a['editDistance'] < 0: break
            st, en = a['locations'][0]; hits.append((st, en + 1, strand, a['editDistance']))
            w = w[:st] + 'N' * (en + 1 - st) + w[en + 1:]
    return hits


def shuf(q): return ''.join(rng.sample(q, len(q)))


def motif_share(q, motif):
    """share of positions inside the primitive motif's period (q[i] == q[i+p] and q[i:i+p] a rotation of the motif or its reverse complement)"""
    p, rots, rrots, mt = C.motif_sets(motif)
    return sum(1 for i in range(len(q) - p) if q[i] == q[i + p] and (q[i:i + p] in rots or q[i:i + p] in rrots)) / max(1, len(q) - p)


def per(q): return S['periodicity'](q) if len(q) > 13 else max(sum(q[i] == q[i + p] for i in range(len(q) - p)) / (len(q) - p) for p in range(1, min(12, len(q) - 1)))


def locus_queries(T, L):
    name, G, motif, ch, lo, hi, role = L
    bl = C.blocks_in(T, motif, ch, lo, hi); bids = {r['block'] for r in bl}
    cops = [r for r in T['element_copies'] if r['motif'] == motif and r['block'] in bids]
    cnt = collections.Counter(r['element'] for r in cops)
    tests = [t for t in T['tests'] if t['motif'] == motif and t['block'] in bids]
    anchors = {t['block']: f"{G}_{motif}_{t['joint_anchor']}" for t in tests if t['joint_anchor']}
    jc = {f"{G}_{motif}_{c.split(':')[0]}" for t in tests if t['joint_anchor'] for c in t['joint_candidates_element:copies_in_block:genome_wide_status'].split(';')}
    Q = []
    for e, n in cnt.items():
        if n < 2: continue
        ref = T['el'].get(e, {}).get('reference_sequence', '')
        if not ref: continue
        dist = len(ref) >= 9 and motif_share(ref, motif) <= 0.6
        if not (dist or e in jc): continue
        lv = collections.Counter(r['sequence_motif_reading'] for r in cops if r['element'] == e)          # the locus's own variants of the element
        seqs = sorted([v for v, c in lv.items() if c >= 2 and len(v) >= 5], key=lambda v: (-len(v), v)) or [lv.most_common(1)[0][0]]
        Q.append(dict(q=e, kind='element', seq=seqs[0], seqs=seqs, ref=ref, k=len(seqs[0]) // 12, distinctive=dist, n_denovo=n))
    jun = [r for r in T['module_boundaries'] if r['motif'] == motif and r['block'] in bids]
    byg = collections.defaultdict(list)
    for r in jun: byg[r['junction_group']].append(r['sequence'])
    for g, ss in byg.items():
        rep = collections.Counter(ss).most_common(1)[0][0]; Q.append(dict(q=g, kind='junction', seq=rep, seqs=[rep], ref=rep, k=int(0.10 * len(rep)), distinctive=True, n_denovo=len(ss)))
    return bl, cops, jun, anchors, Q


def tract_desc(g, motif):
    p, rots, rrots, mt = C.motif_sets(motif)
    tr = S['tracts_of'](g, p, rots, rrots, mt) if len(g) > p else []
    tb = sum(e - s for s, e, _ in tr); return tb, round(tb / p, 1), len(g) - tb


OCC, TRC, BND, ELS, SUM = [], [], [], [], []
fa = {}
loci = []
for G in sc5.genomes():
    T = C.load(G)
    fa[G] = C.io.Fasta(C.FASTA.format(G=G))
    ls = [p for p in C.PRIORITY if p[1] == G] + (C.held_out(G, T) if T['dir'] == C.C4 else [])
    seen = {(x[2], x[3], x[4], x[5]) for x in ls}                                   # + every other block with a test row (catalogue input), one locus per block
    bk = {(r['motif'], r['block']): r for r in T['compounds']}
    for t in T['tests']:
        r = bk.get((t['motif'], t['block']))
        if not r or (r['motif'], r['chrom'], int(r['start0']), int(r['end'])) in seen: continue
        if not (t['P_joint_order'] or t['P_joint_variant_order'] or t['P_variant_order'] or t['P_order']): continue
        if any(x[1] == G and x[3] == r['chrom'] and x[2] == r['motif'] and int(r['end']) > x[4] and int(r['start0']) < x[5] for x in ls if not x[6].startswith('held-out')): continue
        ls.append((f"{G}_{r['motif']}_b{r['block']}", G, r['motif'], r['chrom'], int(r['start0']), int(r['end']), 'catalogue')); seen.add((r['motif'], r['chrom'], int(r['start0']), int(r['end'])))
    for L in ls: loci.append((G, T, L))
print(len(loci), 'loci')
# v5.0 checkpoint (2026-11-27): UNIT = locus (part 1) and genome x chromosome (part 6, the genome-wide search: 2 of the 2 hours of the
# genome-wide test run). Saved at once to <OUT>/_checkpoint/guided.jsonl. DRAWS KEPT IDENTICAL to the code before: this script has one
# generator (random.Random(3)) that runs through the loci and then draws the NEG- shuffled genome queries; every locus unit stores the
# generator state after it, and a restart puts back the state of the last finished locus. Units are done strictly in order (one process).
# Params: md5 of this script, c4_common.py, checkpoint.py and the scanner; md5 of the input tables; FASTA size/date; priority loci; C4_NOGENOME.
_HERE = os.path.dirname(os.path.abspath(__file__))
CP = CK.Checkpoint(OUT, 'guided', dict(step='c4_guided', genomes=sc5.genomes(), hashseed=os.environ.get('PYTHONHASHSEED', ''), nogenome=os.environ.get('C4_NOGENOME', ''),
                                       code={f: CK.md5_of(os.path.join(_HERE, f)) for f in ('c4_guided.py', 'c4_common.py', 'checkpoint.py', 'e_compound_scan.py')},
                                       priority=CK.md5_of(os.path.join(os.path.dirname(_HERE), 'config', 'e_priority_loci.tsv')),
                                       inputs={f'{G}_{n}': (CK.md5_of(f'{C.src(G)}/{G}_{n}.tsv') if os.path.exists(f'{C.src(G)}/{G}_{n}.tsv') else 'absent')
                                               for G in sc5.genomes() for n in ('compounds', 'module_boundaries', 'tests', 'elements', 'element_copies', 'interruptions')},
                                       fasta={G: CK.stat_of(C.FASTA.format(G=G)) for G in sc5.genomes()}), fresh=FRESH)
LISTS = dict(occurrences=OCC, tracts=TRC, boundaries=BND, elements=ELS, summary=SUM)
for li, (G, T, L) in enumerate(loci):
    ukey = f'L|{li:05d}|{L[0]}'
    if CP.done(ukey):
        v = CP.get(ukey)
        for nm, rows_ in v['rows'].items(): LISTS[nm].extend(tuple(x) for x in rows_)
        st = v['rng']; rng.setstate((st[0], tuple(st[1]), st[2])); continue
    n0 = {nm: len(x) for nm, x in LISTS.items()}
    def _save():
        CP.save(ukey, dict(rows={nm: x[n0[nm]:] for nm, x in LISTS.items()}, rng=rng.getstate()))
    name, G, motif, ch, lo, hi, role = L
    bl, cops, jun, anchors, Q = locus_queries(T, L)
    if not bl: _save(); continue
    W0 = max(0, lo - PAD); s = fa[G].get(ch, W0, hi + PAD).upper()
    raw = []
    for q in Q:
        for sx in q['seqs']:
            kx = q['k'] if q['kind'] == 'junction' else len(sx) // 12
            for st, en, strand, ed in search(sx, s, kx): raw.append((W0 + st, W0 + en, strand, ed, q))
    raw.sort(key=lambda h: (-(h[1] - h[0] - h[3]), h[0])); kept = []                     # overlap resolution: more matched bases wins
    occ_iv = []
    for h in raw:
        if any(h[0] < b and h[1] > a for a, b in occ_iv): continue
        kept.append(h); occ_iv.append((h[0], h[1]))
    kept.sort(key=lambda h: h[0])
    for h in kept: OCC.append((name, role, G, motif, ch, h[0], h[1], h[2], h[3], h[4]['q'], h[4]['kind'], h[4]['seq']))
    for a, b in zip(kept, kept[1:]):
        g = fa[G].get(ch, a[1], b[0]).upper() if b[0] > a[1] else ''
        tb, units, other = tract_desc(g, motif)
        TRC.append((name, G, motif, ch, a[4]['q'].split('_')[-1], b[4]['q'].split('_')[-1], a[1], b[0], max(0, b[0] - a[1]), tb, units, other))
    # element copy agreement
    for q in Q:
        if q['kind'] != 'element': continue
        dn = [(int(r['start0']), int(r['end'])) for r in cops if r['element'] == q['q']]
        gh = [(h[0], h[1]) for h in kept if h[4] is q]; gall = [(h[0], h[1]) for h in raw if h[4] is q]
        rec = sum(1 for a, b in dn if any(x < b and y > a for x, y in gall)); extra = [(x, y) for x, y in gh if not any(x < b and y > a for a, b in dn)]
        inblk = sum(1 for x, y in extra if any(int(r['start0']) <= x < int(r['end']) for r in bl))
        negs = [len(search(shuf(q['seq']), s, q['k'])) for _ in range(3 if role != 'catalogue' else 1)] * (1 if role != 'catalogue' else 3)
        ELS.append((name, role, G, motif, q['q'], ','.join(q['seqs']) + f" (genome-wide reference {q['ref']})", len(q['seq']), q['k'], q['distinctive'], len(dn), len(gall), rec, round(rec / len(dn), 3) if dn else '', len(extra), inblk, len(extra) - inblk, round(sum(negs) / 3, 2)))
    # boundaries
    def guided_b():
        jq = [q for q in Q if q['kind'] == 'junction']
        if jq: return 'junction', sorted(h[0] for h in kept if h[4]['kind'] == 'junction')
        if not anchors: return 'none', []
        out = []
        for h_prev, h in zip([None] + kept[:-1], kept):
            if h[4]['q'] in anchors.values() and not (h_prev and h_prev[4]['q'] == h[4]['q']): out.append(h[0])
        return 'anchor', out
    def denovo_b(src_):
        if src_ == 'junction': return sorted(int(r['start0']) for r in jun)
        out = []
        for b in bl:
            if b['block'] not in anchors: continue
            t = next(t for t in T['tests'] if t['motif'] == motif and t['block'] == b['block'])
            cand = {f"{G}_{motif}_{c.split(':')[0]}" for c in t['joint_candidates_element:copies_in_block:genome_wide_status'].split(';')}
            cc = sorted((r for r in cops if r['block'] == b['block'] and r['element'] in cand), key=lambda r: int(r['start0'])); prev = None
            for r in cc:
                if r['element'] == anchors[b['block']] and prev != r['element']: out.append(int(r['start0']))
                prev = r['element']
        return sorted(out)
    src_, gb = guided_b(); db = denovo_b(src_)
    gb_in = [x for x in gb if lo - PAD <= x <= hi + PAD]
    for x in db:
        d = min((abs(y - x) for y in gb_in), default=None); BND.append((name, role, G, motif, ch, src_, 'de novo', x, d if d is not None else '', 'agree' if d is not None and d <= TOL else 'no guided boundary within 10 bp'))
    for y in gb_in:
        d = min((abs(y - x) for x in db), default=None)
        if d is None or d > TOL: BND.append((name, role, G, motif, ch, src_, 'guided only', y, d if d is not None else '', 'no de novo boundary within 10 bp'))
    # NEG- boundaries: shuffled junction / anchor queries
    bq = [q for q in Q if (q['kind'] == 'junction' if src_ == 'junction' else q['q'] in anchors.values())]
    negb = sum(len(search(shuf(q['seq']), s, q['k'])) for q in bq for _ in range(3)) / 3 if bq else 0
    rec = sum(1 for x in db if any(abs(y - x) <= TOL for y in gb_in)); prec = sum(1 for y in gb_in if any(abs(y - x) <= TOL for x in db))
    el = [e for e in ELS if e[0] == name]
    SUM.append((name, role, G, motif, ch, lo, hi, len(bl), len(Q), sum(1 for q in Q if q['kind'] == 'junction'), src_, len(db), len(gb_in), rec, round(rec / len(db), 3) if db else '', prec, round(prec / len(gb_in), 3) if gb_in else '',
                round(negb, 2), sum(e[9] for e in el), sum(e[11] for e in el), round(sum(e[11] for e in el) / max(1, sum(e[9] for e in el)), 3), sum(e[13] for e in el), round(sum(e[16] for e in el), 2), len(kept)))
    print(name, role, src_, f'boundaries de novo {len(db)} guided {len(gb_in)} agree {rec}/{prec}; NEG- {negb:.1f}; {time.time() - t0:.0f}s', flush=True)
    _save()
print(f'loci: {sum(1 for k in CP.keys() if k.startswith("L|"))} units, {CP.new} computed in this call', flush=True)

H = dict(occurrences=['locus', 'role', 'genome', 'motif', 'chrom', 'start0', 'end', 'strand', 'edits', 'query', 'query_kind', 'query_sequence'],
         tracts=['locus', 'genome', 'motif', 'chrom', 'hit_before', 'hit_after', 'start0', 'end', 'gap_bp', 'motif_tract_bp', 'motif_units', 'other_bp'],
         boundaries=['locus', 'role', 'genome', 'motif', 'chrom', 'boundary_source', 'side', 'position', 'distance_to_other_method_bp', 'result'],
         elements=['locus', 'role', 'genome', 'motif', 'element_v4', 'reference', 'length', 'edit_budget', 'distinctive', 'de_novo_copies', 'guided_hits_all', 'de_novo_copies_found', 'recall', 'guided_only_hits', 'guided_only_in_blocks', 'guided_only_outside_blocks', 'NEG_shuffled_hits_mean3'],
         summary=['locus', 'role', 'genome', 'motif', 'chrom', 'start0', 'end', 'blocks', 'queries', 'junction_queries', 'boundary_source', 'de_novo_boundaries', 'guided_boundaries', 'de_novo_recovered_10bp', 'boundary_recall', 'guided_matched_10bp', 'boundary_precision',
                  'NEG_shuffled_boundary_hits_mean3', 'de_novo_element_copies', 'found_by_guided', 'element_recall', 'guided_only_element_hits', 'NEG_shuffled_element_hits_mean3', 'guided_hits_kept'])
for n, rows in dict(occurrences=OCC, tracts=TRC, boundaries=BND, elements=ELS, summary=SUM).items(): C.io.write_table(f'{OUT}/{n}.tsv', rows, C.TAB.join(H[n]))

# 6. genome-wide search of the priority loci's distinctive queries >= 12 bp
GEN = []
pri = {p[0]: p for p in C.PRIORITY}; GQ = collections.defaultdict(list)          # genome -> [(locus, query dict, set label, sequence)]
for G, T, L in loci:
    if L[0] not in pri or os.environ.get('C4_NOGENOME'): continue
    bl, cops, jun, anchors, Q = locus_queries(T, L)
    for q in Q:
        if q['distinctive'] and len(q['seq']) >= 12:
            GQ[G] += [(L, q, 'real', q['seq']), (L, q, 'NEG- shuffled', shuf(q['seq']))]
for G, qs in GQ.items():
    hits = [collections.defaultdict(list) for _ in qs]; skipped = [0] * len(qs)
    qsig = '|'.join(f'{q["q"]}:{lab}:{sx}:{q["k"]}' for L, q, lab, sx in qs)          # the queries of this genome (real + NEG- shuffled)
    for c, ln in fa[G].idx.items():
        if ln[0] < 50000: continue
        ukey = f'G|{G}|{c}'
        if CP.done(ukey) and CP.get(ukey)['queries'] == qsig:          # v5.0 checkpoint: this chromosome was searched in an earlier call
            v = CP.get(ukey)
            for qi, xs in v['hits'].items(): hits[int(qi)][c].extend(xs)
            for qi, n_ in v['skipped'].items(): skipped[int(qi)] += n_
            print('genome scan', G, c, 'taken from the checkpoint', flush=True); continue
        h0 = [len(hits[qi].get(c, ())) for qi in range(len(qs))]; k0 = list(skipped)
        s = fa[G].get(c, 0, ln[0]).upper()
        for qi, (L, q, lab, sx) in enumerate(qs):
            k = q['k']; n = k + 1; Lq = len(sx); cuts = [round(i * Lq / n) for i in range(n + 1)]
            for strand, qq in (('+', sx), ('-', C.sq.rc(sx))):
                for i in range(n):
                    pc = qq[cuts[i]:cuts[i + 1]]; pos = [m.start() for m in re.finditer(f'(?={re.escape(pc)})', s)]
                    if len(pos) > 300000: skipped[qi] += 1; continue
                    for x in pos:
                        a = max(0, x - cuts[i] - k); r = edlib.align(qq, s[a:x - cuts[i] + Lq + k], mode='HW', task='locations', k=k)
                        if r['editDistance'] >= 0: hits[qi][c].append(a + r['locations'][0][0])
        del s
        CP.save(ukey, dict(queries=qsig, hits={qi: hits[qi][c][h0[qi]:] for qi in range(len(qs)) if len(hits[qi].get(c, ())) > h0[qi]},
                           skipped={qi: skipped[qi] - k0[qi] for qi in range(len(qs)) if skipped[qi] > k0[qi]}))
        print('genome scan', G, c, f'{time.time() - t0:.0f}s', flush=True)
    for qi, (L, q, lab, sx) in enumerate(qs):
        name, G_, motif, ch, lo, hi, role = L; h = []
        for c, xs in hits[qi].items():
            last = -10 ** 9
            for x in sorted(xs):
                if x - last > len(sx) // 2: h.append((c, x))
                last = x
        inl = sum(1 for c, x in h if c == ch and lo - PAD <= x <= hi + PAD); near = sum(1 for c, x in h if c == ch and abs(x - (lo + hi) / 2) <= 1e6) - inl
        GEN.append((name, G, motif, q['q'], q['kind'], lab, sx, q['k'], len(h), inl, near, len(h) - inl - near, len({c for c, x in h}), skipped[qi]))
C.io.write_table(f'{OUT}/genome.tsv', GEN, C.TAB.join(['locus', 'genome', 'motif', 'query', 'kind', 'set', 'sequence', 'edit_budget', 'genome_hits', 'in_locus', 'same_chrom_within_1Mb', 'elsewhere', 'chromosomes', 'seed_pieces_skipped']))
CP.finish()
print('done', f'{time.time() - t0:.0f}s', f'(checkpoint: {len(CP)} units, {CP.new} computed in this call)')
