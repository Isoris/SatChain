#!/usr/bin/env python3
"""xsp_library.py (SatChain v5.0, 2026-11-25; NEW): the cross-species step. Joint library and family / subfamily / letter crosswalks.

Design (author, 04_STEP2_CROSS_SPECIES_LIBRARIES_SPEC.md): every genome is discovered independently, once, and keeps its local names.
THE JOINT LIBRARY IS WHAT APPEARS, AND GROWS, WHEN A GENOME IS ADDED. Adding a genome never reruns discovery on the others and never
rewrites their names; this step reads the per-genome definitions and writes only to its own folder.

Commands
  export  --genome G --defs <definitions folder of G> --dest <xsp>/genomes/G
          the comparable units of one genome: every family, subfamily and letter with its representative sequence, written in a
          canonical form (strand and rotation fixed), so that later comparisons never depend on where a consensus happens to start.
  update  --lib <xsp>/library --genomes-dir <xsp>/genomes [--add G ...]
          INCREMENTAL. Genomes already in the library are not recomputed. For each new genome:
            fast pass     shared canonical k-mers on the circular sequence (an inverted index of the library); simple motifs by motif
            verification  circular alignment on both strands (edlib): identity, reciprocal coverage, strand, rotation, length multiple
            edges         one row per verified pair, typed by level of evidence (below); ambiguous links are kept as ambiguous
            global ids    a new family joins a global family only when it matches that family's FOUNDER (or at least half of its
                          members) at the family cut: connected components alone never form a family (no chaining A-B, B-C => A-C).
                          A family that links two existing global families is written to bridges.tsv for targeted reconciliation;
                          nothing is merged silently. Existing global ids never change.
                          ORDER MATTERS: the founder of a global family is the first genome that brought it, so adding the genomes in
                          another order can give other global families. The order of record is the order of the release folders.
          then: a release folder, the family x species matrix and a threshold sweep (how the links change with the cut).
  reconcile --lib <lib> --merge SATF... SATF... | --split SATF... --members <file>
          an explicit, recorded decision: successors.tsv keeps old id -> new id; ids are retired, never reused.
  status  --lib <lib>

Edge types (different kinds of evidence, never one threshold; settings.toml [xsp]):
  near_identical     identity >= 95 and reciprocal coverage >= 0.90      equivalent consensus or close variant
  related_variant    identity >= 85 and reciprocal coverage >= 0.80      candidate matching subfamily / variant
  homologous_family  identity >= 75 and reciprocal coverage >= 0.70      shared family (75 = the family cut of the definitions)
  broad_lineage      identity >= 60 and coverage of the shorter >= 0.50  related, not necessarily the same family; candidate only
  same_motif         simple repeats: the same primitive motif (strand and rotation free)
  architectural      added later by xsp_matrices.py from the architecture layer; never used to assign a family
A 'length_multiple' column records n when one unit is about n times the other (2-6: sub-unit and higher-order relations).

ADDED 2026-11-27 (author's decision after the stress test, tests/test_xsp_stress.py): a COLLINEAR reading next to edge_type, in added
columns only; edge_type, every existing column and the global ids of the default reading are unchanged (byte-identical, tested).
  edges.tsv      identity_full_count (cut-free, every base of both units counted), identity_gap_compressed (each indel event once),
                 identity_blocks, gap_events, largest_gap_event_bp, collinear_chain (9-mer anchors, longest chain increasing in both units),
                 collinear_cover_a / _b, kendall_tau, edge_type_collinear (same tiers, from identity_gap_compressed, only for a collinear pair:
                 cover >= 0.2, tau >= 0.9, gap events <= 12 per 225 bp; homologous_family from 72), collinear_rule_pass
  global_ids.tsv global_id_if_collinear, status_if_collinear: the founder rule applied with the collinear reading (ids SATC...), side by side.
                 settings [xsp] id_edge_reading = "standard" | "collinear" chooses the reading that assigns global_id.
  xsp_method_validation.tsv   recall / false joins of both readings on planted POS- / NEG- sets (one set of the tuning design, one fresh
                 seed), method_validation in the evidence_status vocabulary. The collinear thresholds are PROVISIONAL (chosen on 2026-11-27).
  validate --lib <lib>        writes xsp_method_validation.tsv alone.
Transposable elements use the same tables with their own rules (xsp_te_link.py); a satellite family is never absorbed into a TE family.

Outputs <lib>/: units.tsv (all genomes), global_ids.tsv, edges.tsv, bridges.tsv, successors.tsv, sweep.tsv, family_x_species.tsv,
state.json (genomes included, md5 of their units, release counter), releases/rNNN_<genome added>/ (manifest + copies of the tables).
Descriptive only: an edge is sequence similarity between consensuses; it is not a statement about ancestry."""
import argparse, collections, csv, datetime, hashlib, json, os, random, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import edlib
import sizerule

csv.field_size_limit(1 << 30); TAB = '\t'
_RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def rc(s): return s.translate(_RC)[::-1]
DEF = dict(k=8, min_shared=0.15, near=(95, 0.90), variant=(85, 0.80), family=(75, 0.70), lineage=(60, 0.50), motif_max=12, min_link_share=0.5,
           max_candidates=40, copy_support=0, ambig_margin=2.0,
           # collinear reading (ADDED 2026-11-27; provisional thresholds chosen on the planted cases of 2026-11-27, see settings.toml [xsp])
           id_edge_reading='standard', collinear_k=9, collinear_family_identity=72.0, collinear_min_cover=0.2, collinear_min_tau=0.9,
           collinear_max_gap_events_per_225bp=12, collinear_rotation_window=2)
LEVELS = ('family', 'subfamily', 'letter')
UCOLS = ['genome', 'local_id', 'level', 'parent', 'family', 'sequence_type', 'length_bp', 'confident_bp', 'n_arrays', 'representative', 'motif', 'sequence_md5', 'sequence']


def settings():
    d = dict(DEF)
    try:
        import sc5
        for k, v in sc5.settings().get('xsp', {}).items(): d[k] = tuple(v) if isinstance(v, list) else v
    except Exception: pass
    return d


def canon(seq):
    """strand- and rotation-free form: the smallest rotation of the sequence or of its reverse complement (Booth-style, O(n) per strand)"""
    def least_rot(s):   # Booth's algorithm
        n = len(s); s2 = s + s; f = [-1] * (2 * n); k = 0
        for j in range(1, 2 * n):
            sj = s2[j]; i = f[j - k - 1]
            while i != -1 and sj != s2[k + i + 1]:
                if sj < s2[k + i + 1]: k = j - i - 1
                i = f[i]
            if sj != s2[k + i + 1]:
                if sj < s2[k]: k = j
                f[j - k] = -1
            else: f[j - k] = i + 1
        return s2[k:k + n]
    s = seq.upper()
    return min(least_rot(s), least_rot(rc(s)))


def read_fa(p):
    d, name = {}, None
    if not os.path.exists(p): return d
    for line in open(p, encoding='utf-8'):
        line = line.rstrip('\n')
        if line.startswith('>'): name = line[1:].split()[0]; d[name] = []
        elif name: d[name].append(line.strip())
    return {k: ''.join(v).upper() for k, v in d.items()}


def rd(p): return list(csv.DictReader(open(p, encoding='utf-8'), delimiter=TAB)) if os.path.exists(p) else []


def wr(p, cols, rows):
    with open(p + '.tmp', 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(TAB.join(cols) + '\n')
        for r in rows: fh.write(TAB.join(str(r.get(c, '')) if isinstance(r, dict) else str(r[i]) for i, c in enumerate(cols)) + '\n')
    os.replace(p + '.tmp', p)


def cmd_export(a):
    d = a.defs; G = a.genome; os.makedirs(a.dest, exist_ok=True)
    fam = rd(os.path.join(d, 'families.tsv'))
    if not fam: sys.exit(f'!! {d}/families.tsv missing or empty: run the definitions of {G} first')
    sub = rd(os.path.join(d, 'subfamilies.tsv')); let = rd(os.path.join(d, 'letters.tsv'))
    frep = read_fa(os.path.join(d, 'family_representatives.fa')); lrep = read_fa(os.path.join(d, 'letters_book.fa'))
    sup = {(r['array_id'], r['monomer_class']): r['sequence'].upper() for r in rd(os.path.join(d, 'support.tsv'))}
    stype = {r['family']: r.get('sequence_type', '') for r in fam}; narr = lambda r: r.get('n_arrays', '')
    rows, noseq = [], []
    def add(local, level, parent, family, r, seq):
        if not seq: noseq.append((level, local)); return
        c = canon(seq); m = sizerule.canonical(sizerule.primitive(c)) if len(sizerule.primitive(c)) <= settings()['motif_max'] else ''
        rows.append(dict(genome=G, local_id=local, level=level, parent=parent, family=family, sequence_type=stype.get(family, ''), length_bp=len(c),
                         confident_bp=r.get('confident_bp', ''), n_arrays=narr(r), representative=r.get('representative', ''), motif=m,
                         sequence_md5=hashlib.md5(c.encode()).hexdigest(), sequence=c))
    def repseq(r, book, key):
        s = book.get(key)
        if s: return s
        a_, _, k_ = r.get('representative', '').partition('|'); return sup.get((a_, k_), '')
    for r in fam: add(r['family'], 'family', '', r['family'], r, repseq(r, frep, r['family']))
    for r in sub: add(r['subfamily'], 'subfamily', r['family'], r['family'], r, repseq(r, {}, ''))
    for r in let: add(r['letter'], 'letter', r['subfamily'], r['family'], r, repseq(r, lrep, r['letter']))
    wr(os.path.join(a.dest, 'units.tsv'), UCOLS, rows)
    with open(os.path.join(a.dest, 'units.fa'), 'w', encoding='utf-8', newline='\n') as fh:
        for r in rows: fh.write(f'>{r["genome"]}:{r["level"]}:{r["local_id"]}\n{r["sequence"]}\n')
    wr(os.path.join(a.dest, 'units_without_sequence.tsv'), ['level', 'local_id'], noseq)
    n = collections.Counter(r['level'] for r in rows)
    print(f'{G}: exported {n["family"]} families, {n["subfamily"]} subfamilies, {n["letter"]} letters ({len(noseq)} without a sequence, listed) -> {a.dest}')


def kmers(s, k):
    """canonical k-mers of the circular sequence (as integers are not needed at this size: strings)"""
    n = len(s)
    if n < k: s = s * (k // n + 1); n = len(s)
    s2 = s + s[:k - 1]; out = set()
    for i in range(n):
        x = s2[i:i + k]
        if 'N' in x: continue
        y = rc(x); out.add(x if x < y else y)
    return out


def circ_align(q, t):
    """q against circular t, both strands -> (identity %, coverage of q, strand, rotation of t at the start of q, aligned length on t)"""
    best = None
    t2 = t + t if len(t) >= len(q) else t * (2 * (len(q) // len(t) + 1))
    for strand, qq in (('+', q), ('-', rc(q))):
        r = edlib.align(qq, t2, mode='HW', task='locations')
        ed = r['editDistance']; a0, a1 = r['locations'][0]; alen = a1 - a0 + 1
        idt = 100.0 * (1 - ed / max(len(qq), alen))
        if best is None or idt > best[0]: best = (idt, min(1.0, alen / len(qq)), strand, a0 % len(t), alen)
    return best


_AL = None
def _aligner():
    global _AL
    if _AL is None:
        from Bio import Align
        _AL = Align.PairwiseAligner(mode='global', match_score=2, mismatch_score=-3, open_gap_score=-5, extend_gap_score=-2)
    return _AL


def _inversions(b):
    """number of pairs i < j with b[i] > b[j] (Fenwick tree; values distinct)"""
    rank = {v: i + 1 for i, v in enumerate(sorted(b))}; n = len(b); tree = [0] * (n + 1); inv = 0
    for seen, v in enumerate(b):
        r = rank[v]; s = 0; i = r
        while i > 0: s += tree[i]; i -= i & -i
        inv += seen - s; i = r
        while i <= n: tree[i] += 1; i += i & -i
    return inv


def added_measures(q, t, strand, rot, alen, mult, S):
    """ADDED measures (2026-11-27) of a verified pair, next to the step's identity; they never change edge_type.
    q = shorter unit, t = longer, strand / rot / alen from circ_align; mult = length multiple (q is repeated mult times).
      identity_full_count       cut-free identity counting every base of both units: 100 * (1 - global edit distance / longer length), minimum
                                edit distance over the rotations of t within (length difference + collinear_rotation_window) of the start of
                                the circular alignment and within the window of its end (the step's identity forgives an indel that falls at
                                the cut of q: see the stress test, D2)
      identity_gap_compressed   matches / (matches + mismatches + indel EVENTS), affine global alignment (Bio.Align: 2 / -3 / -5 / -2) at that rotation
      identity_blocks           matches / (matches + mismatches): the gap-free aligned blocks only
      gap_events, largest_gap_event_bp
      collinear_chain           shared exact k-mers (collinear_k = 9) on the oriented units; longest chain increasing in both units
      collinear_cover_*         share of each unit covered by that chain
      kendall_tau               rank-order correlation of the positions of k-mers present once in each unit ('' with fewer than 4)"""
    Q = q if strand == '+' else rc(q)
    if mult >= 2: Q = Q * mult
    lt = len(t); w = int(S.get('collinear_rotation_window', 2)); best = None
    D = min(abs(lt - len(Q)), 100) + w       # the optimal start lies within the length difference of the start of the circular alignment
    step = max(1, D // 8); memo = {}
    def nw(r):
        r %= lt
        if r not in memo: memo[r] = edlib.align(Q, t[r:] + t[:r], mode='NW')['editDistance']
        return memo[r]
    # coarse pass over the window (step = 1/8 of it), the window around the end of the circular alignment, then step-1 refinement
    cands = {rot + d for d in range(-D, D + 1, step)} | {rot + D} | ({rot + alen + d for d in range(-w, w + 1)} if mult < 2 else set())
    for r in sorted(cands):
        if best is None or nw(r) < best[0]: best = (nw(r), r % lt)
    if step > 1:
        c0 = best[1]
        for d in range(-step, step + 1):
            if nw(c0 + d) < best[0]: best = (nw(c0 + d), (c0 + d) % lt)
    ed, r = best; T = t[r:] + t[:r]
    out = dict(identity_full_count=round(100.0 * (1 - ed / max(len(Q), lt)), 2))
    aln = _aligner().align(Q, T)[0]; m = mm = 0; ev = []
    ca_, cb_ = aln.coordinates.tolist()       # path: a step where both advance = aligned block, one advances = a gap event
    for i in range(len(ca_) - 1):
        a0, a1, b0, b1 = ca_[i], ca_[i + 1], cb_[i], cb_[i + 1]
        if a1 > a0 and b1 > b0:
            mt = sum(1 for x_, y_ in zip(Q[a0:a1], T[b0:b1]) if x_ == y_); m += mt; mm += (a1 - a0) - mt
        elif a1 > a0: ev.append(a1 - a0)
        elif b1 > b0: ev.append(b1 - b0)
    out.update(identity_gap_compressed=round(100.0 * m / (m + mm + len(ev)), 2) if m + mm else 0.0, identity_blocks=round(100.0 * m / (m + mm), 2) if m + mm else 0.0,
               gap_events=len(ev), largest_gap_event_bp=max(ev, default=0))
    k = int(S.get('collinear_k', 9)); ia = collections.defaultdict(list); ib = collections.defaultdict(list)
    for i in range(len(Q) - k + 1): ia[Q[i:i + k]].append(i)
    for j in range(lt - k + 1): ib[T[j:j + k]].append(j)
    pairs = sorted(((i, j) for s_ in ia if s_ in ib for i in ia[s_] for j in ib[s_]), key=lambda p: (p[0], -p[1]))
    import bisect
    tails, tidx, prev = [], [], [-1] * len(pairs)
    for n_, (i, j) in enumerate(pairs):
        p_ = bisect.bisect_left(tails, j)
        if p_ == len(tails): tails.append(j); tidx.append(n_)
        else: tails[p_] = j; tidx[p_] = n_
        prev[n_] = tidx[p_ - 1] if p_ else -1
    chain = []; n_ = tidx[-1] if tidx else -1
    while n_ != -1: chain.append(pairs[n_]); n_ = prev[n_]
    ca, cb = set(), set()
    for i, j in chain: ca.update(range(i, i + k)); cb.update(range(j, j + k))
    uq = sorted((ia[s_][0], ib[s_][0]) for s_ in ia if s_ in ib and len(ia[s_]) == 1 and len(ib[s_]) == 1)
    if len(uq) >= 4:
        nn = len(uq); tot = nn * (nn - 1) // 2; inv = _inversions([b_ for _, b_ in uq]); tau = round((tot - 2 * inv) / tot, 3)
    else: tau = ''
    out.update(collinear_chain=len(chain), collinear_cover_shorter=round(len(ca) / len(Q), 3), collinear_cover_longer=round(len(cb) / lt, 3), kendall_tau=tau)
    return out


def collinear_reading(m, la, lb, mult, is_mult, cov_short, S):
    """the ADDED edge reading (proposal P4 of the stress test, 2026-11-27; provisional): the tiers of edge_type, decided from the indel-event
    identity, and only when the pair is collinear (cover of both units >= collinear_min_cover, Kendall tau >= collinear_min_tau when defined,
    gap events <= collinear_max_gap_events_per_225bp per 225 bp of the shorter unit). A pair that is not collinear is at most broad_lineage.
    Returns (edge_type_collinear, collinear_rule_pass)."""
    idg = m['identity_gap_compressed']; recip = la / lb; reff = min(1.0, la * mult / lb) if is_mult else recip
    lim = S['collinear_max_gap_events_per_225bp'] * max(1.0, la / 225.0)
    ok = (min(m['collinear_cover_shorter'], m['collinear_cover_longer']) >= S['collinear_min_cover'] and m['gap_events'] <= lim
          and (m['kendall_tau'] == '' or m['kendall_tau'] >= S['collinear_min_tau']))
    et = None
    if ok:
        for name, i, c in (('near_identical', S['near'][0], S['near'][1]), ('related_variant', S['variant'][0], S['variant'][1]),
                           ('homologous_family', S['collinear_family_identity'], S['family'][1])):
            if idg >= i and reff >= c and cov_short >= c: et = name; break
    if et is None: et = 'broad_lineage' if idg >= S['lineage'][0] and cov_short >= S['lineage'][1] else 'none'
    return et, 'yes' if ok else 'no'


def pair(u, v, S, added=True):
    """verified relation of two units (dicts with sequence, length_bp) or None; the shorter is aligned inside the longer (circular).
    added=True (default) also returns the ADDED measures and the collinear reading (keys of added_measures + edge_type_collinear,
    collinear_rule_pass); they never change the keys above."""
    a, b = (u, v) if int(u['length_bp']) <= int(v['length_bp']) else (v, u)
    la, lb = len(a['sequence']), len(b['sequence'])
    idt, covq, strand, rot, alen = circ_align(a['sequence'], b['sequence'])
    mult = round(lb / la) if la else 1
    is_mult = 2 <= mult <= S.get('max_multiple', 8) and abs(lb - mult * la) <= 0.15 * la   # v5.0 fix: n = 2..8 and within 15 % of ONE short unit (was: any n, 10 % of the long unit)
    recip = la / lb                               # reciprocal coverage: the share of the longer unit that the shorter one spans
    cov_short = covq
    if is_mult: recip_eff = min(1.0, la * mult / lb)   # a unit and its n-fold: compare over one period
    else: recip_eff = recip
    et = None
    for name in ('near', 'variant', 'family'):
        i, c = S[name]
        if idt >= i and recip_eff >= c and cov_short >= c: et = {'near': 'near_identical', 'variant': 'related_variant', 'family': 'homologous_family'}[name]; break
    if et is None and idt >= S['lineage'][0] and cov_short >= S['lineage'][1]: et = 'broad_lineage'
    if et is None: return None
    out = dict(edge_type=et, identity=round(idt, 2), reciprocal_coverage=round(recip, 3), coverage_of_shorter=round(cov_short, 3), strand=strand,
               rotation_bp=rot, length_multiple=mult if is_mult else 1, shorter=a['genome'] + ':' + a['local_id'])
    if added:      # ADDED 2026-11-27: measures and the collinear reading; edge_type above is untouched
        key = (a['sequence'], b['sequence'], tuple(str(S.get(k_)) for k_ in _AKEYS))      # the same two sequences recur at family / subfamily / letter level (x7.9 on the real library)
        if key not in _ACACHE:
            m = added_measures(a['sequence'], b['sequence'], strand, rot, alen, mult if is_mult else 1, S)
            _ACACHE[key] = (m, *collinear_reading(m, la, lb, mult if is_mult else 1, is_mult, cov_short, S))
        m, etc_, pass_ = _ACACHE[key]
        out.update(m); out['edge_type_collinear'], out['collinear_rule_pass'] = etc_, pass_
    return out


_ACACHE = {}
_AKEYS = ('near', 'variant', 'family', 'lineage', 'collinear_k', 'collinear_family_identity', 'collinear_min_cover', 'collinear_min_tau',
          'collinear_max_gap_events_per_225bp', 'collinear_rotation_window')


ECOLS = ['genome_a', 'id_a', 'genome_b', 'id_b', 'level_a', 'level_b', 'edge_type', 'identity', 'reciprocal_coverage', 'coverage_of_shorter', 'length_a', 'length_b',
         'length_multiple', 'strand', 'rotation_bp', 'shared_kmer_share', 'copy_support', 'method', 'ambiguous', 'release',
         # ADDED 2026-11-27 (after every existing column; the columns above keep their values)
         'identity_full_count', 'identity_gap_compressed', 'identity_blocks', 'gap_events', 'largest_gap_event_bp', 'collinear_chain',
         'collinear_cover_a', 'collinear_cover_b', 'kendall_tau', 'edge_type_collinear', 'collinear_rule_pass']
ADDED_E = ['identity_full_count', 'identity_gap_compressed', 'identity_blocks', 'gap_events', 'largest_gap_event_bp', 'collinear_chain', 'kendall_tau',
           'edge_type_collinear', 'collinear_rule_pass']
GCOLS = ['global_id', 'genome', 'local_id', 'level', 'local_family', 'status', 'founder', 'evidence', 'also_links', 'release_added', 'successor',
         'global_id_if_collinear', 'status_if_collinear']     # ADDED 2026-11-27: the grouping under the collinear reading, side by side
RANK = {'near_identical': 4, 'same_motif': 4, 'related_variant': 3, 'homologous_family': 2, 'broad_lineage': 1}


def side_grouping(gids, new, new_edges, S, state, G):
    """the founder rule (same rule, same order of families) applied with the collinear reading (edge_type_collinear; partner identity =
    identity_gap_compressed), on its own ids (SATC...) kept in global_id_if_collinear. The founder of a collinear id is the first row that
    carries it. Rows of a library built before 2026-11-27 have no such column: their global_id is taken (stated in the NOTE printed).
    Returns {new local family: (collinear id, status)}."""
    fam_of = {}; members = collections.defaultdict(list); founder = {}; legacy = 0
    for g_ in gids:
        if g_['level'] == 'family' and not g_['successor'] and g_['genome'] != G:
            c = g_.get('global_id_if_collinear', '')
            if not c: c = g_['global_id']; legacy += 1
            fam_of[(g_['genome'], g_['local_id'])] = c; members[c].append((g_['genome'], g_['local_id'])); founder.setdefault(c, (g_['genome'], g_['local_id']))
    if legacy: print(f'NOTE: {legacy} families of an earlier library have no collinear grouping; their global_id is used for it (rebuild the library to get it)')
    state.setdefault('next_family_collinear', 1)
    fam_edges = collections.defaultdict(dict)
    for e in new_edges:
        t_ = e.get('edge_type_collinear', '')
        if e['level_a'] == 'family' and e['level_b'] == 'family' and RANK.get(t_, 0) >= RANK['homologous_family']:
            k_ = (e['genome_a'], e['id_a']); idt = float(e['identity_gap_compressed']) if t_ != 'same_motif' else 100.0
            fam_edges[e['id_b']][k_] = max(fam_edges[e['id_b']].get(k_, (0, 0.0)), (RANK[t_], idt))
    out = {}
    for r in sorted([r for r in new if r['level'] == 'family'], key=lambda r: -int(float(r['confident_bp'] or 0))):
        groups = collections.defaultdict(list)
        for k_, rk in fam_edges.get(r['local_id'], {}).items():
            if k_ in fam_of: groups[fam_of[k_]].append((k_, rk))
        ok = []
        for gid_, lst in groups.items():
            linked = {k_ for k_, _ in lst}
            if founder.get(gid_) in linked or (len(linked) >= 2 and len(linked) > S['min_link_share'] * len(members[gid_])):
                rk, idt = max(v for _, v in lst); ok.append((rk, idt, len(linked), gid_))
        if ok:
            ok.sort(reverse=True); gid_ = ok[0][3]
            st = 'ambiguous' if len(ok) > 1 and ok[1][0] == ok[0][0] and ok[0][1] - ok[1][1] < S['ambig_margin'] else 'assigned'
        else:
            gid_ = f'SATC{state["next_family_collinear"]:06d}'; state['next_family_collinear'] += 1; st = 'new'; founder[gid_] = (G, r['local_id'])
        members[gid_].append((G, r['local_id'])); fam_of[(G, r['local_id'])] = gid_; out[r['local_id']] = (gid_, st)
    return out


# ---------------------------------------------------------------------------- method validation of the collinear reading (2026-11-27)
def _rand(n, gc, rng): return ''.join(rng.choice('GC') if rng.random() < gc else rng.choice('AT') for _ in range(n))


def _mutate(s, sub, rng, model='uniform'):
    n = len(s); L = list(s); ns = round(sub * n)
    if model == 'uniform': pos = rng.sample(range(n), ns)
    else: st = rng.randrange(n); win = [(st + i) % n for i in range(n // 2)]; pos = rng.sample(win, min(ns, len(win)))
    for p in pos: L[p] = rng.choice([b for b in 'ACGT' if b != L[p]])
    return ''.join(L)


def _insert(s, L, rng, dup=False):
    at = rng.randrange(40, len(s) - 40); seg = s[at - L:at] if dup else _rand(L, 0.4, rng)
    return s[:at] + seg + s[at:]


def planted_set(seed, reps=10):
    """POS- one family in two copies: substitutions 5-25 % (uniform and block), and 10 / 20 % substitutions + one insertion or internal
    duplication of 5-25 bp, or two insertions of 10 bp (225 bp). NEG- unrelated pairs of the same length: random GC 30 / 40 / 50, AT-rich
    GC 20 / 10, low-complexity AAT / ATT mosaics, A / T only, shuffled unit. POS cells designed as one family (<= 20 % substitutions) are
    the recall set; POS at 25 % is reported, not counted."""
    rng = random.Random(seed); P, N = [], []
    for rep in range(reps):
        for model in ('uniform', 'block'):
            for d in (5, 10, 15, 20, 25):
                s = _rand(225, 0.4, rng); P.append((f'POS- {model} substitutions {d} %', d <= 20, s, _mutate(s, d / 100, rng, model)))
        for d in (10, 20):
            for L in (5, 10, 15, 25):
                for dup in (False, True):
                    s = _rand(225, 0.4, rng); P.append((f'POS- {d} % subs + one {"duplication" if dup else "insertion"} {L} bp', True, s, _insert(_mutate(s, d / 100, rng), L, rng, dup)))
            s = _rand(225, 0.4, rng); P.append((f'POS- {d} % subs + two insertions 10 bp', True, s, _insert(_insert(_mutate(s, d / 100, rng), 10, rng), 10, rng)))
        for name, gen in (('NEG- random GC30', lambda: _rand(225, 0.305, rng)), ('NEG- random GC40', lambda: _rand(225, 0.4, rng)), ('NEG- random GC50', lambda: _rand(225, 0.5, rng)),
                          ('NEG- AT-rich GC20', lambda: _rand(225, 0.2, rng)), ('NEG- AT-rich GC10', lambda: _rand(225, 0.1, rng)),
                          ('NEG- low-complexity AAT/ATT mosaic', lambda: ''.join(rng.choice(['AAT', 'ATT', 'AAAT', 'TTA']) for _ in range(70))[:225]),
                          ('NEG- A/T only', lambda: ''.join(rng.choice('AT') for _ in range(225)))):
            for _ in range(3): N.append((name, gen(), gen()))
        s = _rand(225, 0.4, rng); l_ = list(s); rng.shuffle(l_); N.append(('NEG- shuffled unit', s, ''.join(l_)))
    return P, N


_VCACHE = {}
def method_validation_rows(S, seeds=None):
    """cached per settings (the planted sets are fixed by their seeds): one computation per process and settings"""
    key = hashlib.md5(json.dumps({k: v for k, v in sorted(S.items())}, sort_keys=True, default=str).encode()).hexdigest()
    if key not in _VCACHE: _VCACHE[key] = _method_validation_rows(S, seeds) if seeds else _method_validation_rows(S)
    return _VCACHE[key]


def _method_validation_rows(S, seeds=((20261127, 'tuning-design set (same generator and grid as the 2026-11-27 tuning; thresholds were chosen on such cases)'),
                                     (918273645, 'fresh set, independent seed (out of sample)'))):
    import evidence_status as ES
    rows = []
    for seed, label in seeds:
        P, N = planted_set(seed)
        cnt = collections.defaultdict(lambda: [0, 0, 0])
        for name, fam_, a, b in P:
            u = dict(genome='A', local_id='a', length_bp=len(a), sequence=canon(a)); v = dict(genome='B', local_id='b', length_bp=len(b), sequence=canon(b)); e = pair(u, v, S)
            c = cnt[(name, 'POS', fam_)]; c[0] += 1
            if e and RANK.get(e['edge_type_collinear'], 0) >= 2: c[1] += 1
            if e and RANK.get(e['edge_type'], 0) >= 2: c[2] += 1
        for name, a, b in N:
            u = dict(genome='A', local_id='a', length_bp=len(a), sequence=canon(a)); v = dict(genome='B', local_id='b', length_bp=len(b), sequence=canon(b)); e = pair(u, v, S)
            c = cnt[(name, 'NEG', False)]; c[0] += 1
            if e and RANK.get(e['edge_type_collinear'], 0) >= 2: c[1] += 1
            if e and RANK.get(e['edge_type'], 0) >= 2: c[2] += 1
        pos_n = sum(v[0] for k, v in cnt.items() if k[1] == 'POS' and k[2]); pos_c = sum(v[1] for k, v in cnt.items() if k[1] == 'POS' and k[2]); pos_s = sum(v[2] for k, v in cnt.items() if k[1] == 'POS' and k[2])
        neg_n = sum(v[0] for k, v in cnt.items() if k[1] == 'NEG'); neg_c = sum(v[1] for k, v in cnt.items() if k[1] == 'NEG'); neg_s = sum(v[2] for k, v in cnt.items() if k[1] == 'NEG')
        val_c = ES.method_validation(pos_c, pos_n, neg_c, neg_n); val_s = ES.method_validation(pos_s, pos_n, neg_s, neg_n)
        for (name, kind, fam_), v in sorted(cnt.items()):
            rows.append(dict(set=label, seed=seed, control=name, kind=kind, counted_in_recall='yes' if fam_ else 'no', pairs=v[0],
                             joined_collinear_reading=v[1], joined_standard_reading=v[2], note='joined = homologous_family or closer'))
        for rd_name, pc, nc, val in (('edge_type_collinear', pos_c, neg_c, val_c), ('edge_type (standard)', pos_s, neg_s, val_s)):
            rows.append(dict(set=label, seed=seed, control=f'SUMMARY {rd_name}', kind='summary', counted_in_recall='', pairs=f'POS {pos_n}; NEG {neg_n}',
                             joined_collinear_reading=f'recall {pc / pos_n:.3f}; false joins {nc} of {neg_n} ({nc / neg_n:.3f})' if rd_name.startswith('edge_type_c') else '',
                             joined_standard_reading=f'recall {pc / pos_n:.3f}; false joins {nc} of {neg_n} ({nc / neg_n:.3f})' if not rd_name.startswith('edge_type_c') else '',
                             note=f'method = xsp {rd_name}; method_validation = {val} (evidence_status.method_validation: recall >= {ES.MIN_POWER}, false-join rate <= {ES.MAX_FALSE}); '
                                  'pair() on the planted pairs (alignment and reading; the k-mer prefilter is not part of this check)'))
    return rows


VCOLS = ['set', 'seed', 'control', 'kind', 'counted_in_recall', 'pairs', 'joined_collinear_reading', 'joined_standard_reading', 'note']


def cmd_validate(a):
    rows = method_validation_rows(settings()); wr(os.path.join(a.lib, 'xsp_method_validation.tsv'), VCOLS, rows)
    for r in rows:
        if r['kind'] == 'summary': print(r['set'][:40], '|', r['control'], '|', r['joined_collinear_reading'] or r['joined_standard_reading'], '|', r['note'].split(';')[1])


def cmd_update(a):
    S = settings(); lib = a.lib; os.makedirs(lib, exist_ok=True)
    sp = os.path.join(lib, 'state.json'); state = json.load(open(sp)) if os.path.exists(sp) else dict(genomes={}, release=0, next_family=1, settings=None)
    if a.rebuild_if_changed and os.path.exists(sp):      # a library that belongs to ONE run: definitions rerun -> start again, keep the old one
        st0 = json.load(open(sp)); ch = [G for G, v in st0['genomes'].items() if os.path.exists(os.path.join(a.genomes_dir, G, 'units.tsv'))
                                          and hashlib.md5(open(os.path.join(a.genomes_dir, G, 'units.tsv'), 'rb').read()).hexdigest() != v['units_md5']]
        if ch:
            old = lib.rstrip('/\\') + f'.replaced_{datetime.datetime.now():%Y%m%d_%H%M%S}'; os.replace(lib, old); os.makedirs(lib)
            print(f'NOTE: the definitions of {", ".join(ch)} changed since they entered the library. The library is REBUILT; the old one is kept in {old}. Global ids are new.')
            state = dict(genomes={}, release=0, next_family=1, settings=None)
    avail = sorted(d for d in os.listdir(a.genomes_dir) if os.path.exists(os.path.join(a.genomes_dir, d, 'units.tsv')))
    want = a.add or avail
    units = rd(os.path.join(lib, 'units.tsv')); gids = rd(os.path.join(lib, 'global_ids.tsv'))     # edges.tsv is streamed (2026-11-27: memory)
    bridges = rd(os.path.join(lib, 'bridges.tsv'))
    for G in want:
        up = os.path.join(a.genomes_dir, G, 'units.tsv')
        if not os.path.exists(up): sys.exit(f'!! {up} missing: run "export" for {G} first')
        md5 = hashlib.md5(open(up, 'rb').read()).hexdigest()
        if G in state['genomes']:
            if state['genomes'][G]['units_md5'] == md5: print(f'{G}: already in the library (release r{state["genomes"][G]["release"]:03d}), unchanged: nothing to do'); continue
            sys.exit(f'!! {G} is in the library but its definitions changed (units.tsv md5 differs). Local names of record must not move silently: '
                     f'start a new library folder for the new definitions, or remove {G} with a recorded decision first.')
        new = rd(up); state['release'] += 1; rel = state['release']
        units = [r for r in units if r['genome'] != G]      # rows left by an update that stopped before state.json was written (edges: filtered while streamed)
        # edges.tsv is STREAMED (2026-11-27, memory: the added columns made the in-memory table too large): the rows of the library are
        # copied to edges.tsv.tmp (rows of G dropped, as before), the new rows are written unit by unit; only family-family edges stay in
        # memory (the global ids and the sweep read only those). Same rows, same order, same values as the in-memory version.
        ep = os.path.join(lib, 'edges.tsv'); eh = open(ep + '.tmp', 'w', encoding='utf-8', newline='\n'); eh.write(TAB.join(ECOLS) + '\n'); fam_fe = []
        def put(e):
            eh.write(TAB.join(str(e.get(c, '')) for c in ECOLS) + '\n')
            if e['level_a'] == 'family' and e['level_b'] == 'family': fam_fe.append(e)
        if os.path.exists(ep):
            with open(ep, encoding='utf-8') as fh_:
                for e in csv.DictReader(fh_, delimiter=TAB):
                    if G not in (e['genome_a'], e['genome_b']): put(e)
        gids = [r for r in gids if r['genome'] != G]; bridges = [r for r in bridges if r['genome'] != G]
        key = lambda r: (r['genome'], r['local_id'], r['level'])
        # ---- fast pass: inverted k-mer index of the library; simple motifs by motif
        index = collections.defaultdict(list); bymotif = collections.defaultdict(list); ksets = {}
        for i, r in enumerate(units):
            if r['motif']: bymotif[r['motif']].append(i)
            else:
                ks = kmers(r['sequence'], S['k']); ksets[i] = ks
                for x in ks: index[x].append(i)
        nedge = collections.Counter(); new_fam = []
        def flush(cur):
            # an edge is ambiguous when its unit has another edge of the same level pair and the same or a better type to a different unit of
            # that genome (all edges of one new unit are made in one pass, so the groups are complete here)
            best = collections.defaultdict(list)
            for e in cur: best[(e['genome_a'], e['level_a'], e['id_b'], e['level_b'])].append(e)
            for lst in best.values():
                top = max(RANK[e['edge_type']] for e in lst); n_top = sum(1 for e in lst if RANK[e['edge_type']] == top)
                for e in lst: e['ambiguous'] = 'yes' if RANK[e['edge_type']] == top and n_top > 1 else 'no'; nedge[e['edge_type']] += 1
            for e in cur:
                put(e)
                if e['level_a'] == 'family' and e['level_b'] == 'family': new_fam.append(e)
        for r in new:
            cands = {}; new_edges = []
            if r['motif']:
                for i in bymotif.get(r['motif'], ()):
                    t = units[i]
                    new_edges.append(dict(genome_a=t['genome'], id_a=t['local_id'], genome_b=G, id_b=r['local_id'], level_a=t['level'], level_b=r['level'], edge_type='same_motif',
                                          identity=100.0, reciprocal_coverage=1.0, coverage_of_shorter=1.0, length_a=t['length_bp'], length_b=r['length_bp'], length_multiple=1,
                                          strand='.', rotation_bp='', shared_kmer_share='', copy_support='', method='canonical primitive motif', ambiguous='', release=rel,
                                          edge_type_collinear='same_motif'))
                flush(new_edges); continue
            ks = kmers(r['sequence'], S['k'])
            if not ks: continue
            hit = collections.Counter()
            for x in ks:
                for i in index.get(x, ()): hit[i] += 1
            for i, n in hit.items():
                share = n / min(len(ks), len(ksets[i]))
                if share >= S['min_shared']: cands[i] = share
            capped = []; seen_lv = collections.Counter()                 # v5.0 fix: the cap is per level, so letters cannot crowd the family unit out
            for i, share in sorted(cands.items(), key=lambda kv: (-kv[1], kv[0])):
                if seen_lv[units[i]['level']] < S['max_candidates']: capped.append((i, share)); seen_lv[units[i]['level']] += 1
            for i, share in capped:
                t = units[i]; v = pair(t, r, S)
                if v is None: continue
                new_edges.append(dict(genome_a=t['genome'], id_a=t['local_id'], genome_b=G, id_b=r['local_id'], level_a=t['level'], level_b=r['level'], edge_type=v['edge_type'],
                                      identity=v['identity'], reciprocal_coverage=v['reciprocal_coverage'], coverage_of_shorter=v['coverage_of_shorter'], length_a=t['length_bp'],
                                      length_b=r['length_bp'], length_multiple=v['length_multiple'], strand=v['strand'], rotation_bp=v['rotation_bp'], shared_kmer_share=round(share, 3),
                                      copy_support='', method=f'k{S["k"]} prefilter + edlib circular', ambiguous='', release=rel,
                                      **{c: v[c] for c in ADDED_E}, **(dict(collinear_cover_a=v['collinear_cover_shorter'], collinear_cover_b=v['collinear_cover_longer'])
                                                                      if v['shorter'] == f"{t['genome']}:{t['local_id']}" else
                                                                      dict(collinear_cover_a=v['collinear_cover_longer'], collinear_cover_b=v['collinear_cover_shorter']))))
            flush(new_edges)
        eh.close(); new_edges = new_fam      # below, only family-family edges are read
        # ---- the grouping under the OTHER reading, side by side (ADDED 2026-11-27): computed on the rows of the genomes already in the
        # library before this genome's rows are appended; written as global_id_if_collinear / status_if_collinear
        EK = 'edge_type_collinear' if S.get('id_edge_reading', 'standard') == 'collinear' else 'edge_type'
        side = side_grouping(gids, new, new_edges, S, state, G) if EK == 'edge_type' else None
        # ---- global family ids: founder rule, no chaining (EK = edge_type by default: unchanged; id_edge_reading = collinear uses the collinear reading)
        fam_of = {}; members = collections.defaultdict(list); founder = {}
        for g_ in gids:
            if g_['level'] == 'family' and not g_['successor']:
                fam_of[(g_['genome'], g_['local_id'])] = g_['global_id']; members[g_['global_id']].append((g_['genome'], g_['local_id']))
                if g_['founder'] == 'yes': founder[g_['global_id']] = (g_['genome'], g_['local_id'])
        fam_edges = collections.defaultdict(dict)   # new family -> {(genome, family): best rank}
        for e in new_edges:
            if e['level_a'] == 'family' and e['level_b'] == 'family' and RANK.get(e[EK], 0) >= RANK['homologous_family']:
                k_ = (e['genome_a'], e['id_a']); fam_edges[e['id_b']][k_] = max(fam_edges[e['id_b']].get(k_, (0, 0.0)), (RANK[e[EK]], float(e['identity'] if EK == 'edge_type' else e['identity_gap_compressed'])))
        newfam = [r for r in new if r['level'] == 'family']; assigned = {}
        for r in sorted(newfam, key=lambda r: -int(float(r['confident_bp'] or 0))):
            links = fam_edges.get(r['local_id'], {}); groups = collections.defaultdict(list)
            for k_, rk in links.items():
                if k_ in fam_of: groups[fam_of[k_]].append((k_, rk))
            ok = []
            for gid_, lst in groups.items():
                linked = {k_ for k_, _ in lst}
                if founder.get(gid_) in linked or (len(linked) >= 2 and len(linked) > S['min_link_share'] * len(members[gid_])):   # founder, or MORE than half of the members and at least two
                    rk, idt = max(v for _, v in lst); ok.append((rk, idt, len(linked), gid_))
            weak = [g for g in groups if g not in {x[3] for x in ok}]
            if ok:
                # the best partner decides (evidence rank, then identity); ambiguous only when a second global family is as good within
                # ambig_margin identity points; a bridge = variant-level or better links to two or more global families (not merged)
                ok.sort(reverse=True); gid_ = ok[0][3]
                tie = len(ok) > 1 and ok[1][0] == ok[0][0] and ok[0][1] - ok[1][1] < S['ambig_margin']
                status = 'ambiguous' if tie else 'assigned'; also = ';'.join(f'{x[3]}:{x[1]:.1f}' for x in ok[1:])
                strong = [x[3] for x in ok if x[0] >= RANK['related_variant']]
                if len(strong) > 1: bridges.append(dict(release=rel, genome=G, local_id=r['local_id'], links=';'.join(strong), note='variant-level or closer links to several global families: not merged; reconcile by decision'))
                gids.append(dict(global_id=gid_, genome=G, local_id=r['local_id'], level='family', local_family=r['local_id'], status=status, founder='no',
                                 evidence=f'best link identity {ok[0][1]:.1f}; {ok[0][2]} of {len(members[gid_])} members linked' + ('; founder linked' if founder.get(gid_) in {k_ for k_, _ in groups[gid_]} else ''),
                                 also_links=also, release_added=rel, successor=''))
                members[gid_].append((G, r['local_id']))
            else:
                gid_ = f'SATF{state["next_family"]:06d}'; state['next_family'] += 1
                gids.append(dict(global_id=gid_, genome=G, local_id=r['local_id'], level='family', local_family=r['local_id'], status='new', founder='yes',
                                 evidence='no family-level link to a founder' + (f'; partial links to {";".join(weak)} (below the founder rule, kept as edges)' if weak else ''),
                                 also_links=';'.join(weak), release_added=rel, successor=''))
                founder[gid_] = (G, r['local_id']); members[gid_].append((G, r['local_id']))
            fam_of[(G, r['local_id'])] = gid_; assigned[r['local_id']] = gid_
        for r in new:   # subfamilies and letters: under the global family of their own family; their correspondences are the edges (many to many)
            if r['level'] != 'family':
                gids.append(dict(global_id=assigned.get(r['family'], ''), genome=G, local_id=r['local_id'], level=r['level'], local_family=r['family'], status='under family',
                                 founder='', evidence='', also_links='', release_added=rel, successor=''))
        for g_ in gids:
            if g_['genome'] != G: continue
            if side is None: g_['global_id_if_collinear'] = g_['global_id']; g_['status_if_collinear'] = g_['status']    # the collinear reading IS the grouping
            elif g_['level'] == 'family': g_['global_id_if_collinear'], g_['status_if_collinear'] = side[g_['local_id']]
            else: g_['global_id_if_collinear'] = side.get(g_['local_family'], ('', ''))[0]; g_['status_if_collinear'] = 'under family'
        units += new
        state['genomes'][G] = dict(units_md5=md5, release=rel, added=f'{datetime.datetime.now():%F %T}', units=len(new)); state['settings'] = {k: v for k, v in S.items()}
        wr(os.path.join(lib, 'units.tsv'), UCOLS, units); os.replace(ep + '.tmp', ep); wr(os.path.join(lib, 'global_ids.tsv'), GCOLS, gids)
        wr(os.path.join(lib, 'bridges.tsv'), ['release', 'genome', 'local_id', 'links', 'note'], bridges)
        if not os.path.exists(os.path.join(lib, 'successors.tsv')): wr(os.path.join(lib, 'successors.tsv'), ['old_global_id', 'new_global_id', 'kind', 'release', 'decided_by', 'note'], [])
        matrices(lib, units, gids, fam_fe, state)        # the sweep reads family-family edges only
        wr(os.path.join(lib, 'xsp_method_validation.tsv'), VCOLS, method_validation_rows(S))     # ADDED 2026-11-27: calibration of the collinear reading
        json.dump(state, open(sp, 'w'), indent=1)
        rd_ = os.path.join(lib, 'releases', f'r{rel:03d}_{G}'); os.makedirs(rd_, exist_ok=True)
        man = []
        for f in ('units.tsv', 'edges.tsv', 'global_ids.tsv', 'bridges.tsv', 'successors.tsv', 'family_x_species.tsv', 'sweep.tsv', 'state.json', 'xsp_method_validation.tsv'):
            shutil.copy2(os.path.join(lib, f), os.path.join(rd_, f)); man.append((f, hashlib.md5(open(os.path.join(lib, f), 'rb').read()).hexdigest()))
        wr(os.path.join(rd_, 'MANIFEST.tsv'), ['file', 'md5'], man)
        nf = collections.Counter(g_['status'] for g_ in gids if g_['genome'] == G and g_['level'] == 'family')
        print(f'{G}: release r{rel:03d}; {len(new)} units; edges {dict(nedge)}; families: {nf["assigned"]} joined a global family, {nf["ambiguous"]} ambiguous, {nf["new"]} new; '
              f'{len(members)} global families in {len(state["genomes"])} genomes')


def matrices(lib, units, gids, edges, state):
    genomes = list(state['genomes']) or sorted({u['genome'] for u in units})
    genomes = list(dict.fromkeys(genomes + [u['genome'] for u in units]))
    info = {(u['genome'], u['local_id']): u for u in units if u['level'] == 'family'}
    fam = collections.defaultdict(lambda: collections.defaultdict(list))
    for g_ in gids:
        if g_['level'] == 'family' and not g_['successor']: fam[g_['global_id']][g_['genome']].append(g_['local_id'])
    rows = []
    for gid_, d in sorted(fam.items()):
        r = dict(global_id=gid_, n_genomes=len(d), distribution=('restricted to ' + next(iter(d))) if len(d) == 1 else 'shared by all' if len(d) == len(genomes) else 'shared by ' + '+'.join(sorted(d)))
        st = {info[(g, x)]['sequence_type'] for g, v in d.items() for x in v if (g, x) in info}; r['sequence_type'] = ';'.join(sorted(st))
        for g in genomes:
            v = d.get(g, []); r[g + '_families'] = ';'.join(v); r[g + '_confident_bp'] = sum(int(float(info[(g, x)]['confident_bp'] or 0)) for x in v if (g, x) in info)
        rows.append(r)
    cols = ['global_id', 'n_genomes', 'distribution', 'sequence_type'] + [g + s for g in genomes for s in ('_families', '_confident_bp')]
    wr(os.path.join(lib, 'family_x_species.tsv'), cols, rows)
    # sweep: family-level pairs kept at each identity cut (reciprocal coverage of the family rule), and how many families of each genome have a partner
    S = settings(); fe = [e for e in edges if e['level_a'] == 'family' and e['level_b'] == 'family' and e['edge_type'] != 'same_motif']
    sw = []
    for cut in (60, 65, 70, 75, 80, 85, 90, 95):
        for strict in ('family coverage rule', 'any coverage'):
            kept = [e for e in fe if float(e['identity']) >= cut and (strict == 'any coverage' or (float(e['coverage_of_shorter']) >= S['family'][1] and
                    (float(e['reciprocal_coverage']) >= S['family'][1] or int(e['length_multiple']) >= 2)))]
            linked = {(e['genome_a'], e['id_a']) for e in kept} | {(e['genome_b'], e['id_b']) for e in kept}
            g = collections.defaultdict(set)
            for e in kept: g[(e['genome_a'], e['id_a'])].add((e['genome_b'], e['id_b'])); g[(e['genome_b'], e['id_b'])].add((e['genome_a'], e['id_a']))
            seen, comps, big = set(), 0, 0
            for n in g:
                if n in seen: continue
                stack, c = [n], 0
                while stack:
                    x = stack.pop()
                    if x in seen: continue
                    seen.add(x); c += 1; stack += [y for y in g[x] if y not in seen]
                comps += 1; big = max(big, c)
            sw.append(dict(identity_cut=cut, coverage=strict, family_pairs=len(kept), families_with_partner=len(linked), connected_components=comps, largest_component=big,
                           note='components are shown to expose chaining; global families use the founder rule, not components'))
    wr(os.path.join(lib, 'sweep.tsv'), ['identity_cut', 'coverage', 'family_pairs', 'families_with_partner', 'connected_components', 'largest_component', 'note'], sw)


def cmd_reconcile(a):
    lib = a.lib; gids = rd(os.path.join(lib, 'global_ids.tsv')); suc = rd(os.path.join(lib, 'successors.tsv')); state = json.load(open(os.path.join(lib, 'state.json')))
    if not a.by: sys.exit('!! --by <who decided> is required: reconciliation is a recorded decision')
    if a.merge:
        keep, *drop = a.merge
        ids = {g['global_id'] for g in gids}
        for x in a.merge:
            if x not in ids: sys.exit(f'!! {x} is not a global id of this library')
        for g in gids:
            if g['global_id'] in drop: suc_note = g['global_id']; g['global_id'] = keep; g['founder'] = 'no' if g['founder'] == 'yes' else g['founder']; g['evidence'] += f'; merged from {suc_note}'
        for x in drop: suc.append(dict(old_global_id=x, new_global_id=keep, kind='merge', release=state['release'], decided_by=a.by, note=a.note or ''))
    elif a.split:
        mem = {l.strip() for l in open(a.members, encoding='utf-8') if l.strip()}   # lines genome<TAB>local_id
        new = f'SATF{state["next_family"]:06d}'; state['next_family'] += 1; first = True
        for g in gids:
            if g['global_id'] == a.split and f'{g["genome"]}\t{g["local_family"]}' in mem:
                g['global_id'] = new; g['evidence'] += f'; split from {a.split}'
                if g['level'] == 'family': g['founder'] = 'yes' if first else 'no'; first = False
        suc.append(dict(old_global_id=a.split, new_global_id=f'{a.split};{new}', kind='split', release=state['release'], decided_by=a.by, note=a.note or ''))
    else: sys.exit('!! give --merge or --split')
    wr(os.path.join(lib, 'global_ids.tsv'), GCOLS, gids); wr(os.path.join(lib, 'successors.tsv'), ['old_global_id', 'new_global_id', 'kind', 'release', 'decided_by', 'note'], suc)
    matrices(lib, rd(os.path.join(lib, 'units.tsv')), gids, rd(os.path.join(lib, 'edges.tsv')), state); json.dump(state, open(os.path.join(lib, 'state.json'), 'w'), indent=1)
    print('reconciled; successors.tsv updated')


def cmd_status(a):
    sp = os.path.join(a.lib, 'state.json')
    if not os.path.exists(sp): print('empty library'); return
    st = json.load(open(sp)); gids = rd(os.path.join(a.lib, 'global_ids.tsv'))
    print(f'library {a.lib}: release r{st["release"]:03d}; genomes: ' + ', '.join(f'{g} (r{v["release"]:03d}, {v["units"]} units)' for g, v in st['genomes'].items()))
    print(f'global families: {len({g["global_id"] for g in gids if g["level"] == "family"})}; bridges waiting: {len(rd(os.path.join(a.lib, "bridges.tsv")))}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('export'); p.add_argument('--genome', required=True); p.add_argument('--defs', required=True); p.add_argument('--dest', required=True)
    p = sub.add_parser('update'); p.add_argument('--lib', required=True); p.add_argument('--genomes-dir', required=True); p.add_argument('--add', nargs='*'); p.add_argument('--rebuild-if-changed', action='store_true')
    p = sub.add_parser('reconcile'); p.add_argument('--lib', required=True); p.add_argument('--merge', nargs='+'); p.add_argument('--split'); p.add_argument('--members')
    p.add_argument('--by'); p.add_argument('--note')
    p = sub.add_parser('status'); p.add_argument('--lib', required=True)
    p = sub.add_parser('validate'); p.add_argument('--lib', required=True)     # ADDED 2026-11-27: xsp_method_validation.tsv alone
    a = ap.parse_args()
    {'export': cmd_export, 'update': cmd_update, 'reconcile': cmd_reconcile, 'status': cmd_status, 'validate': cmd_validate}[a.cmd](a)


if __name__ == '__main__':
    main()
