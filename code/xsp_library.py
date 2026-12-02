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
import argparse, collections, csv, datetime, hashlib, json, math, os, random, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import edlib
import sizerule
import xsp_classify as XC      # decision 13 as a named, provisional reading (update --id-reading); without it nothing below changes

csv.field_size_limit(1 << 30); TAB = '\t'
_RC = str.maketrans('ACGTNacgtn', 'TGCANtgcan')
def rc(s): return s.translate(_RC)[::-1]
DEF = dict(k=8, min_shared=0.15, near=(95, 0.90), variant=(85, 0.80), family=(75, 0.70), lineage=(60, 0.50), motif_max=12, min_link_share=0.5,
           max_candidates=40, copy_support=0, ambig_margin=2.0,
           # collinear reading (ADDED 2026-11-27; provisional thresholds chosen on the planted cases of 2026-11-27, see settings.toml [xsp])
           id_edge_reading='standard', collinear_k=9, collinear_family_identity=72.0, collinear_min_cover=0.2, collinear_min_tau=0.9,
           collinear_max_gap_events_per_225bp=12, collinear_rotation_window=2,
           # ADDED 2026-11-29 (decisions XS3, XS4, XS5; every default leaves the tables of 2026-11-27 unchanged). PROPOSALS, not approved values:
           rescue_k=(), rescue_min_shared=0.30, rescue_max_candidates=20, rescue_below=5,     # XS5: second retrieval pass at smaller k (off when rescue_k is empty)
           profile_k=(4, 6, 8),                                                              # XS5: k values of the per-pair shared k-mer profile (column kmer_shares)
           offset_len_tolerance=0.05, offset_flag_1=0.10, offset_flag_2=0.20,                # XS3: phase offset written when the two lengths differ by <= 5 %; descriptive flags
           subfamily_global_ids=False, short_unit_bp=50)                                    # XS4: optional global subfamily ids (SATS...); XS6: validation stratum of short units
LEVELS = ('family', 'subfamily', 'letter')
UCOLS = ['genome', 'local_id', 'level', 'parent', 'family', 'sequence_type', 'length_bp', 'confident_bp', 'n_arrays', 'representative', 'motif', 'sequence_md5', 'sequence',
         # ADDED 2026-11-29 (after every existing column): species of the genome (config), the observed phase of the unit (XS3: the canonical
         # form = strand canon_strand of the definition's sequence rotated left by canon_rotation_bp; unit_original() gives it back), representation
         'species', 'canon_strand', 'canon_rotation_bp', 'representation']


def settings():
    d = dict(DEF)
    try: import sc5
    except ImportError: return d
    try: X = sc5.settings().get('xsp', {})
    except FileNotFoundError: return d                 # no settings file (a test tree): the defaults, as before
    for k, v in X.items(): d[k] = tuple(v) if isinstance(v, list) else v     # a broken settings file now raises (was: silently the defaults)
    return d


def species_of(G):
    """species of a genome key from the genome config (sc5.species); the key itself when the config has no such genome (test trees)"""
    try:
        import sc5
        return sc5.species(G)
    except (ImportError, KeyError, FileNotFoundError): return G


def comparison_of(ga, sa, gb, sb):
    """within_genome / within_species (two assemblies of one species) / between_species: two conspecific genomes are never two species"""
    return 'within_genome' if ga == gb else 'within_species' if sa == sb else 'between_species'


def canon(seq):
    """strand- and rotation-free form: the smallest rotation of the sequence or of its reverse complement (Booth-style, O(n) per strand)"""
    return canon_info(seq)[0]


def canon_info(seq):
    """(canonical form, strand, k): canonical == (seq if strand == '+' else rc(seq)) rotated left by k. The observed phase of a unit is
    kept with (strand, k) (decision XS3: rotation serves the comparison and never overwrites the observed start)."""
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
        return s2[k:k + n], k % n
    s = seq.upper()
    if not s: return '', '+', 0
    a, ka = least_rot(s); b, kb = least_rot(rc(s))
    return (a, '+', ka) if a <= b else (b, '-', kb)


def unit_original(r):
    """the sequence of a unit as the definitions wrote it (observed start and strand), from its canonical form and (canon_strand, canon_rotation_bp)"""
    c = r['sequence']; k = int(r.get('canon_rotation_bp') or 0); n = len(c)
    if not n: return c
    k %= n; o = c[n - k:] + c[:n - k]
    return o if r.get('canon_strand', '+') != '-' else rc(o)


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
    rows, noseq = [], []; SP = getattr(a, 'species', '') or species_of(G); MM = settings()['motif_max']
    def add(local, level, parent, family, r, seq, dest=None, representation='representative'):
        if not seq: noseq.append((level, local)) if dest is None else None; return
        c, cs, ck = canon_info(seq); m = sizerule.canonical(sizerule.primitive(c)) if len(sizerule.primitive(c)) <= MM else ''
        (rows if dest is None else dest).append(dict(genome=G, local_id=local, level=level, parent=parent, family=family, sequence_type=stype.get(family, ''), length_bp=len(c),
                         confident_bp=r.get('confident_bp', ''), n_arrays=narr(r), representative=r.get('representative', ''), motif=m,
                         sequence_md5=hashlib.md5(c.encode()).hexdigest(), sequence=c, species=SP, canon_strand=cs, canon_rotation_bp=ck, representation=representation))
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
    if getattr(a, 'consensus', ''): export_consensus(G, a.consensus, rows, a.dest)


def export_consensus(G, fasta, rows, dest):
    """decisions PR1 / XS2: the copy-derived consensus of every profiled unit (sat_profiles_consensus_<G>.fa, headers '<unit id> level=...') as a
    SECOND units table, units_consensus.tsv (same columns, representation = copy_consensus). The representative table and the global ids
    are not touched; a unit without a consensus (NOT_TESTED profile) is listed with consensus_status = NOT_TESTED, never dropped."""
    cons = read_fa(fasta) if os.path.exists(fasta) else {}; out = []; st = []; MM = settings()['motif_max']; os.makedirs(dest, exist_ok=True)
    for r in rows:
        s = cons.get(r['local_id'], '')
        if s:
            c, cs, ck = canon_info(s); m = sizerule.canonical(sizerule.primitive(c)) if len(sizerule.primitive(c)) <= MM else ''
            out.append(dict(r, length_bp=len(c), motif=m, sequence_md5=hashlib.md5(c.encode()).hexdigest(), sequence=c, canon_strand=cs, canon_rotation_bp=ck, representation='copy_consensus'))
        st.append(dict(genome=G, level=r['level'], local_id=r['local_id'], consensus_status='available' if s else 'NOT_TESTED',
                       status_reason='' if s else ('no consensus in ' + os.path.basename(fasta) + ' (unit not profiled: see sat_profiles_units)' if cons else f'{fasta} missing or empty')))
    wr(os.path.join(dest, 'units_consensus.tsv'), UCOLS, out); wr(os.path.join(dest, 'units_consensus_status.tsv'), ['genome', 'level', 'local_id', 'consensus_status', 'status_reason'], st)
    print(f'{G}: {len(out)} of {len(rows)} units have a copy-derived consensus -> {dest}/units_consensus.tsv')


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
        out.update(phase_measures(a, b, strand, rot, is_mult, S))      # ADDED 2026-11-29 (XS3): observed phase offset; never changes the keys above
    return out


PHASE_KEYS = ['strand_observed', 'n_equivalent_rotations', 'shift_bp_signed', 'shortest_offset_fraction', 'offset_flag_10', 'offset_flag_20', 'phase_status']


def phase_measures(a, b, strand, rot, is_mult, S):
    """decision XS3 (descriptive; no family is split or merged on it). a = shorter unit, b = longer, both canonical; strand / rot from circ_align.
      strand_observed          relative strand of the two units AS THE DEFINITIONS WROTE THEM (the canonical strands taken back)
      n_equivalent_rotations   distinct starts on b at the best edit distance (both strands); > 1 = the phase is not unique (short period,
                               palindrome, tie): phase_status = ambiguous, the flags stay empty
      shift_bp_signed          where the observed start of a falls on b, in bp from the observed start of b along b's observed strand,
                               in (-L/2, L/2] with L = length of b
      shortest_offset_fraction min(r, L - r) / L, written only when the two lengths differ by <= offset_len_tolerance (else phase_status =
                               different_lengths or length_multiple: one denominator would mislead)
      offset_flag_10 / _20     yes / no at offset_flag_1 / offset_flag_2 (0.10 / 0.20): review tiers only
    phase_status: resolved_sequence_only | ambiguous | different_lengths | length_multiple | not_recorded (unit without canon_rotation_bp)"""
    A, B = a['sequence'], b['sequence']; la, lb = len(A), len(B); out = dict.fromkeys(PHASE_KEYS, '')
    t2 = B + B if lb >= la else B * (2 * (la // lb + 1)); best = None; starts = set()
    for st_, q in (('+', A), ('-', rc(A))):
        r = edlib.align(q, t2, mode='HW', task='locations'); ed = r['editDistance']
        if best is None or ed < best: best = ed; starts = set()
        if ed == best: starts |= {(st_, x0 % lb) for x0, _ in r['locations']}
    out['n_equivalent_rotations'] = len(starts)
    if a.get('canon_rotation_bp') in (None, '') or b.get('canon_rotation_bp') in (None, ''): out['phase_status'] = 'not_recorded'; return out
    out['strand_observed'] = '+' if (strand == '+') == (a.get('canon_strand', '+') == b.get('canon_strand', '+')) else '-'
    if is_mult: out['phase_status'] = 'length_multiple'; return out
    ca = (la - int(a['canon_rotation_bp'])) % la; cb = (lb - int(b['canon_rotation_bp'])) % lb
    pa = (rot + (ca if strand == '+' else (la - ca) % la)) % lb; d = (pa - cb) % lb
    if b.get('canon_strand', '+') == '-': d = (-d) % lb
    out['shift_bp_signed'] = d if d <= lb / 2 else d - lb
    if abs(lb - la) > S.get('offset_len_tolerance', 0.05) * lb: out['phase_status'] = 'different_lengths'; return out
    if len(starts) > 1: out['phase_status'] = 'ambiguous'; return out
    f = min(d, lb - d) / lb; out['shortest_offset_fraction'] = round(f, 4); out['phase_status'] = 'resolved_sequence_only'
    out['offset_flag_10'] = 'yes' if f >= S.get('offset_flag_1', 0.10) else 'no'; out['offset_flag_20'] = 'yes' if f >= S.get('offset_flag_2', 0.20) else 'no'
    return out


def kmer_profile(sa, sb, S, _c={}):
    """decision XS5: shared canonical k-mer share (shared / min of the two unique sets) at every k of profile_k, as 'k4:0.93;k6:0.61;k8:0.33'.
    Retrieval evidence only: a k = 4 share is high between unrelated low-complexity units and is never a family criterion."""
    out = []
    for k in S.get('profile_k', (4, 6, 8)):
        x = _c.get((sa, k)) or _c.setdefault((sa, k), kmers(sa, k)); y = _c.get((sb, k)) or _c.setdefault((sb, k), kmers(sb, k))
        out.append(f'k{k}:{len(x & y) / max(1, min(len(x), len(y))):.3f}')
    if len(_c) > 400000: _c.clear()
    return ';'.join(out)


def relation_of(e, S, valid):
    """decisions XS2 / XS4 / XS7: the crosswalk relation of an edge and its status, next to edge_type (which is unchanged).
      relation         subunit_of (the shorter is a sub-unit: length_multiple >= 2; relation_direction names it), same_as (same level,
                       near_identical in the standard AND the collinear reading, not ambiguous), else candidate_related_to. parent_of is the
                       local hierarchy (units.tsv parent) and is not an edge.
      relation_status  evidence_status vocabulary, for the statement 'the two units belong to one family-level group' under the reading that
                       assigns ids (id_edge_reading): SUPPORTED when that reading gives homologous_family or closer, the edge is not ambiguous
                       and the reading is VALIDATED in the length stratum of the shorter unit (valid = {(reading, stratum): validation});
                       SUPPORTED_PROVISIONAL when the reading is not validated there; UNRESOLVED when ambiguous, or when the readings disagree,
                       or broad_lineage only (a candidate: no absence is stated). same_motif edges are NOT_TESTED (motif identity, no alignment test)."""
    rd_ = 'collinear' if S.get('id_edge_reading', 'standard') == 'collinear' else 'standard'
    t_std = e.get('edge_type', ''); t_col = e.get('edge_type_collinear', '') or 'none'; t_id = t_col if rd_ == 'collinear' else t_std
    mult = int(e.get('length_multiple') or 1); short = min(int(e['length_a']), int(e['length_b'])) < S.get('short_unit_bp', 50)
    if t_std == 'same_motif': return 'candidate_related_to', '', 'NOT_TESTED', 'same primitive motif: no alignment test'
    if mult >= 2: rel = 'subunit_of'; direction = ('a_subunit_of_b' if int(e['length_a']) < int(e['length_b']) else 'b_subunit_of_a')
    elif e['level_a'] == e['level_b'] and t_std == 'near_identical' and t_col == 'near_identical' and e.get('ambiguous') != 'yes': rel = 'same_as'; direction = ''
    else: rel = 'candidate_related_to'; direction = ''
    v = valid.get((rd_, 'short' if short else 'long'), 'PROVISIONAL'); other = t_std if rd_ == 'collinear' else t_col
    if e.get('ambiguous') == 'yes': st, why = 'UNRESOLVED', 'ambiguous: another unit of that genome links as well'
    elif RANK.get(t_id, 0) >= RANK['homologous_family']:
        st = 'SUPPORTED' if v == 'VALIDATED' else 'SUPPORTED_PROVISIONAL'
        why = f'{rd_} reading {t_id}; method_validation {v} for {"short" if short else "long"} units' + ('' if RANK.get(other, 0) >= RANK['homologous_family'] else f'; the other reading gives {other}')
    else: st, why = 'UNRESOLVED', f'{rd_} reading {t_id}; other reading {other}: candidate only'
    return rel, direction, st, why


_ACACHE = {}
_AKEYS = ('near', 'variant', 'family', 'lineage', 'collinear_k', 'collinear_family_identity', 'collinear_min_cover', 'collinear_min_tau',
          'collinear_max_gap_events_per_225bp', 'collinear_rotation_window')


ECOLS = ['genome_a', 'id_a', 'genome_b', 'id_b', 'level_a', 'level_b', 'edge_type', 'identity', 'reciprocal_coverage', 'coverage_of_shorter', 'length_a', 'length_b',
         'length_multiple', 'strand', 'rotation_bp', 'shared_kmer_share', 'copy_support', 'method', 'ambiguous', 'release',
         # ADDED 2026-11-27 (after every existing column; the columns above keep their values)
         'identity_full_count', 'identity_gap_compressed', 'identity_blocks', 'gap_events', 'largest_gap_event_bp', 'collinear_chain',
         'collinear_cover_a', 'collinear_cover_b', 'kendall_tau', 'edge_type_collinear', 'collinear_rule_pass',
         # ADDED 2026-11-29 (after every existing column): species and comparison scope (RUN1), crosswalk relation and its status (XS2, XS4, XS7),
         # retrieval provenance (XS5), observed phase (XS3)
         'species_a', 'species_b', 'comparison', 'relation', 'relation_direction', 'relation_status', 'relation_reason', 'prefilter_pass', 'kmer_shares'] + PHASE_KEYS
ADDED_E =['identity_full_count', 'identity_gap_compressed', 'identity_blocks', 'gap_events', 'largest_gap_event_bp', 'collinear_chain', 'kendall_tau',
           'edge_type_collinear', 'collinear_rule_pass']
GCOLS = ['global_id', 'genome', 'local_id', 'level', 'local_family', 'status', 'founder', 'evidence', 'also_links', 'release_added', 'successor',
         'global_id_if_collinear', 'status_if_collinear',     # ADDED 2026-11-27: the grouping under the collinear reading, side by side
         # ADDED 2026-11-29: the reading that assigned global_id; the grouping under the STANDARD reading side by side (ids SATD..., so both
         # groupings are present whatever id_edge_reading is: XS1); species; optional global subfamily ids (XS4, off by default)
         'id_edge_reading', 'global_id_if_standard', 'status_if_standard', 'species', 'global_subfamily_id', 'global_subfamily_status']
RANK ={'near_identical': 4, 'same_motif': 4, 'related_variant': 3, 'homologous_family': 2, 'broad_lineage': 1}


def side_grouping(gids, new, new_edges, S, state, G, reading='collinear'):
    """the founder rule (same rule, same order of families) applied with the OTHER reading, on its own ids, side by side:
    reading = collinear: edge_type_collinear, partner identity = identity_gap_compressed, ids SATC..., column global_id_if_collinear;
    reading = standard (ADDED 2026-11-29, used when id_edge_reading = collinear): edge_type, identity, ids SATD..., column global_id_if_standard.
    A same_motif edge has no alignment identity: 100.0 is taken (the same primitive motif). The founder of a side id is the first row that
    carries it. Rows of a library built before the column existed take their global_id (stated in the NOTE printed).
    Returns {new local family: (side id, status)}."""
    col, EK, IK, pre, ctr = (('global_id_if_collinear', 'edge_type_collinear', 'identity_gap_compressed', 'SATC', 'next_family_collinear') if reading == 'collinear' else
                             ('global_id_if_standard', 'edge_type', 'identity', 'SATD', 'next_family_standard'))
    fam_of = {}; members = collections.defaultdict(list); founder = {}; legacy = 0
    for g_ in gids:
        if g_['level'] == 'family' and not g_['successor'] and g_['genome'] != G:
            c = g_.get(col, '')
            if not c: c = g_['global_id']; legacy += 1
            fam_of[(g_['genome'], g_['local_id'])] = c; members[c].append((g_['genome'], g_['local_id'])); founder.setdefault(c, (g_['genome'], g_['local_id']))
    if legacy: print(f'NOTE: {legacy} families of an earlier library have no {reading} grouping; their global_id is used for it (rebuild the library to get it)')
    state.setdefault(ctr, 1)
    fam_edges = collections.defaultdict(dict)
    for e in new_edges:
        t_ = e.get(EK, '')
        if e['level_a'] == 'family' and e['level_b'] == 'family' and RANK.get(t_, 0) >= RANK['homologous_family']:
            k_ = (e['genome_a'], e['id_a']); idt = edge_identity(e, IK)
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
            gid_ = f'{pre}{state[ctr]:06d}'; state[ctr] += 1; st = 'new'; founder[gid_] = (G, r['local_id'])
        members[gid_].append((G, r['local_id'])); fam_of[(G, r['local_id'])] = gid_; out[r['local_id']] = (gid_, st)
    return out


def edge_identity(e, key):
    """identity of an edge under a reading; a same_motif edge carries no alignment measure (no identity_gap_compressed): 100.0, the same
    primitive motif (FIX 2026-11-29: cmd_update read e['identity_gap_compressed'] of same_motif edges when id_edge_reading = collinear: KeyError)"""
    if e.get('edge_type') == 'same_motif': return 100.0
    v = e.get(key, '')
    return float(v) if v not in ('', None) else 0.0


# ---------------------------------------------------------------------------- method validation of the collinear reading (2026-11-27)
def _rand(n, gc, rng): return ''.join(rng.choice('GC') if rng.random() < gc else rng.choice('AT') for _ in range(n))


def _mutate(s, sub, rng, model='uniform'):
    n = len(s); L = list(s); ns = round(sub * n)
    if model == 'uniform': pos = rng.sample(range(n), ns)
    else: st = rng.randrange(n); win = [(st + i) % n for i in range(n // 2)]; pos = rng.sample(win, min(ns, len(win)))
    for p in pos: L[p] = rng.choice([b for b in 'ACGT' if b != L[p]])
    return ''.join(L)


def _insert(s, L, rng, dup=False):
    m_ = 40 if len(s) >= 120 else max(L, len(s) // 5)      # 2026-11-29: short units (the 225-bp sets draw exactly as before)
    at = rng.randrange(m_, len(s) - m_); seg = s[at - L:at] if dup else _rand(L, 0.4, rng)
    return s[:at] + seg + s[at:]


def planted_set(seed, reps=10, L=225):
    """POS- one family in two copies: substitutions 5-25 % (uniform and block), and 10 / 20 % substitutions + one insertion or internal
    duplication of 5-25 bp, or two insertions of 10 bp (225 bp). NEG- unrelated pairs of the same length: random GC 30 / 40 / 50, AT-rich
    GC 20 / 10, low-complexity AAT / ATT mosaics, A / T only, shuffled unit. POS cells designed as one family (<= 20 % substitutions) are
    the recall set; POS at 25 % is reported, not counted.
    L (ADDED 2026-11-29, decision XS6: short units are their own stratum): unit length; below 120 bp the events are 2 and 3 bp (one
    insertion or duplication) and two insertions of 2 bp. L = 225 gives the pairs of 2026-11-27 unchanged."""
    rng = random.Random(seed); P, N = [], []; ev = (5, 10, 15, 25) if L >= 120 else (2, 3); two = 10 if L >= 120 else 2; nm = 70 if L == 225 else L // 3 + 2
    for rep in range(reps):
        for model in ('uniform', 'block'):
            for d in (5, 10, 15, 20, 25):
                s = _rand(L, 0.4, rng); P.append((f'POS- {model} substitutions {d} %', d <= 20, s, _mutate(s, d / 100, rng, model)))
        for d in (10, 20):
            for n_ in ev:
                for dup in (False, True):
                    s = _rand(L, 0.4, rng); P.append((f'POS- {d} % subs + one {"duplication" if dup else "insertion"} {n_} bp', True, s, _insert(_mutate(s, d / 100, rng), n_, rng, dup)))
            s = _rand(L, 0.4, rng); P.append((f'POS- {d} % subs + two insertions {two} bp', True, s, _insert(_insert(_mutate(s, d / 100, rng), two, rng), two, rng)))
        for name, gen in (('NEG- random GC30', lambda: _rand(L, 0.305, rng)), ('NEG- random GC40', lambda: _rand(L, 0.4, rng)), ('NEG- random GC50', lambda: _rand(L, 0.5, rng)),
                          ('NEG- AT-rich GC20', lambda: _rand(L, 0.2, rng)), ('NEG- AT-rich GC10', lambda: _rand(L, 0.1, rng)),
                          ('NEG- low-complexity AAT/ATT mosaic', lambda: ''.join(rng.choice(['AAT', 'ATT', 'AAAT', 'TTA']) for _ in range(nm))[:L]),
                          ('NEG- A/T only', lambda: ''.join(rng.choice('AT') for _ in range(L)))):
            for _ in range(3): N.append((name, gen(), gen()))
        s = _rand(L, 0.4, rng); l_ = list(s); rng.shuffle(l_); N.append(('NEG- shuffled unit', s, ''.join(l_)))
    return P, N


_VCACHE = {}
def method_validation_rows(S, seeds=None):
    """cached per settings (the planted sets are fixed by their seeds): one computation per process and settings"""
    key = hashlib.md5(json.dumps({k: v for k, v in sorted(S.items())}, sort_keys=True, default=str).encode()).hexdigest()
    if key not in _VCACHE: _VCACHE[key] = _method_validation_rows(S, seeds) if seeds else _method_validation_rows(S)
    return _VCACHE[key]


def validation_by_stratum(S):
    """{(reading, stratum): VALIDATED / FAILED_VALIDATION / PROVISIONAL} from the FRESH planted sets only (the tuning-design set never
    validates): stratum long = the 225-bp fresh set, short = the 30-bp fresh set (units below short_unit_bp). Per-cell rule."""
    method_validation_rows(S); key = hashlib.md5(json.dumps({k: v for k, v in sorted(S.items())}, sort_keys=True, default=str).encode()).hexdigest()
    return dict(_VSTRAT.get(key, {}))


_VSTRAT = {}
SEEDS = ((20261127, 'tuning-design set (same generator and grid as the 2026-11-27 tuning; thresholds were chosen on such cases)', 225, ''),
         (918273645, 'fresh set, independent seed (out of sample)', 225, 'long'),
         (5550123, 'fresh set, short units 30 bp (stratum short: units below short_unit_bp; ADDED 2026-11-29, decision XS6)', 30, 'short'))


def _method_validation_rows(S, seeds=SEEDS):
    import evidence_status as ES
    rows = []; skey = hashlib.md5(json.dumps({k: v for k, v in sorted(S.items())}, sort_keys=True, default=str).encode()).hexdigest()
    for seed, label, *more in seeds:
        UL = more[0] if more else 225; stratum = more[1] if len(more) > 1 else ''
        P, N = planted_set(seed, L=UL)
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
        PC = [(k[0], v, k) for k, v in cnt.items() if k[1] == 'POS' and k[2]]; NC = [(k[0], v) for k, v in cnt.items() if k[1] == 'NEG']   # per-cell rule (author, 2026-11-29): every planted POS- control and every NEG- control on its own
        VC = ES.validate_cells([(n_, v[1], v[0]) for n_, v, _ in PC], [(n_, v[1], v[0]) for n_, v in NC]); VS = ES.validate_cells([(n_, v[2], v[0]) for n_, v, _ in PC], [(n_, v[2], v[0]) for n_, v in NC])
        val_c = VC['validation']; val_s = VS['validation']
        if stratum: _VSTRAT.setdefault(skey, {}).update({('collinear', stratum): val_c, ('standard', stratum): val_s})
        for (name, kind, fam_), v in sorted(cnt.items()):
            rows.append(dict(set=label, seed=seed, control=name, kind=kind, counted_in_recall='yes' if fam_ else 'no', pairs=v[0],
                             joined_collinear_reading=v[1], joined_standard_reading=v[2], note='joined = homologous_family or closer'))
        for rd_name, pc, nc, val, VV in (('edge_type_collinear', pos_c, neg_c, val_c, VC), ('edge_type (standard)', pos_s, neg_s, val_s, VS)):
            rows.append(dict(set=label, seed=seed, control=f'SUMMARY {rd_name}', kind='summary', counted_in_recall='', pairs=f'POS {pos_n}; NEG {neg_n}',
                             joined_collinear_reading=f'recall {pc / pos_n:.3f}; false joins {nc} of {neg_n} ({nc / neg_n:.3f})' if rd_name.startswith('edge_type_c') else '',
                             joined_standard_reading=f'recall {pc / pos_n:.3f}; false joins {nc} of {neg_n} ({nc / neg_n:.3f})' if not rd_name.startswith('edge_type_c') else '',
                             note=f'method = xsp {rd_name}; method_validation = {val} (evidence_status.validate_cells, per cell: recall >= {ES.MIN_POWER} in every POS- control, false-join rate <= {ES.MAX_FALSE} in every NEG- control; {VV["text"]}); '
                                  'pair() on the planted pairs (alignment and reading; the k-mer prefilter is not part of this check)'))
    return rows


VCOLS = ['set', 'seed', 'control', 'kind', 'counted_in_recall', 'pairs', 'joined_collinear_reading', 'joined_standard_reading', 'note']


def cmd_validate(a):
    os.makedirs(a.lib, exist_ok=True)
    rows = method_validation_rows(settings()); wr(os.path.join(a.lib, 'xsp_method_validation.tsv'), VCOLS, rows)
    wr(os.path.join(a.lib, 'xsp_metric_definitions.tsv'), ['metric', 'definition', 'setting', 'value'], metric_definitions(settings()))
    if getattr(a, 'heldout', None): heldout_validation(a.lib, a.heldout, settings(), per_family=a.per_family)
    for r in rows:
        if r['kind'] == 'summary': print(r['set'][:40], '|', r['control'], '|', r['joined_collinear_reading'] or r['joined_standard_reading'], '|', r['note'].split(';')[1])


def cmd_update(a):
    S = settings()
    if getattr(a, 'id_reading', ''): S = dict(S, id_reading=a.id_reading)      # 2026-12-02 (lane L23): opt-in (update --id-reading, settings [switches] xsp_id_reading); absent = as before
    D13 = XC.check_reading(S); lib = a.lib; os.makedirs(lib, exist_ok=True)
    sp = os.path.join(lib, 'state.json'); state = json.load(open(sp)) if os.path.exists(sp) else dict(genomes={}, release=0, next_family=1, settings=None)
    if a.rebuild_if_changed and os.path.exists(sp):      # a library that belongs to ONE run: definitions rerun -> start again, keep the old one
        st0 = json.load(open(sp)); ch = [G for G, v in st0['genomes'].items() if os.path.exists(os.path.join(a.genomes_dir, G, 'units.tsv'))
                                          and hashlib.md5(open(os.path.join(a.genomes_dir, G, 'units.tsv'), 'rb').read()).hexdigest() != v['units_md5']]
        if ch:
            old = lib.rstrip('/\\') + f'.replaced_{datetime.datetime.now():%Y%m%d_%H%M%S}'; os.replace(lib, old); os.makedirs(lib)
            print(f'NOTE: the definitions of {", ".join(ch)} changed since they entered the library. The library is REBUILT; the old one is kept in {old}. Global ids are new.')
            state = dict(genomes={}, release=0, next_family=1, settings=None, replaced_library=old.replace('\\', '/'))
    avail = sorted(d for d in os.listdir(a.genomes_dir) if os.path.exists(os.path.join(a.genomes_dir, d, 'units.tsv')))
    want = a.add or avail
    units = rd(os.path.join(lib, 'units.tsv')); gids = rd(os.path.join(lib, 'global_ids.tsv'))     # edges.tsv is streamed (2026-11-27: memory)
    bridges = rd(os.path.join(lib, 'bridges.tsv'))
    XC.undo(gids)      # rows of a library written under decision 13: back to the reading of the founder rule below (no effect on any other library)
    for G in want:
        up = os.path.join(a.genomes_dir, G, 'units.tsv')
        if not os.path.exists(up): sys.exit(f'!! {up} missing: run "export" for {G} first')
        md5 = hashlib.md5(open(up, 'rb').read()).hexdigest()
        if G in state['genomes']:
            if state['genomes'][G]['units_md5'] == md5: print(f'{G}: already in the library (release r{state["genomes"][G]["release"]:03d}), unchanged: nothing to do'); continue
            sys.exit(f'!! {G} is in the library but its definitions changed (units.tsv md5 differs). Local names of record must not move silently: '
                     f'start a new library folder for the new definitions, or remove {G} with a recorded decision first.')
        new = rd(up); state['release'] += 1; rel = state['release']
        SPN = next((r.get('species') for r in new if r.get('species')), '') or species_of(G); sp_of = {r['genome']: (r.get('species') or r['genome']) for r in units}; sp_of[G] = SPN
        famof_unit = {(r['genome'], r['level'], r['local_id']): r['family'] for r in units + new}; low = {}; sub_e = []
        VAL = validation_by_stratum(S)
        units = [r for r in units if r['genome'] != G]      # rows left by an update that stopped before state.json was written (edges: filtered while streamed)
        # edges.tsv is STREAMED (2026-11-27, memory: the added columns made the in-memory table too large): the rows of the library are
        # copied to edges.tsv.tmp (rows of G dropped, as before), the new rows are written unit by unit; only family-family edges stay in
        # memory (the global ids and the sweep read only those). Same rows, same order, same values as the in-memory version.
        ep = os.path.join(lib, 'edges.tsv'); eh = open(ep + '.tmp', 'w', encoding='utf-8', newline='\n'); eh.write(TAB.join(ECOLS) + '\n'); fam_fe = []
        def put(e):
            eh.write(TAB.join(str(e.get(c, '')) for c in ECOLS) + '\n')
            if e['level_a'] == 'family' and e['level_b'] == 'family': fam_fe.append(e)
            elif RANK.get(e['edge_type'], 0) >= RANK['related_variant'] or RANK.get(e.get('edge_type_collinear', ''), 0) >= RANK['related_variant']:
                # XS4: a lower-rank link never merges families; it is kept for the review table (family pair -> best lower-rank link)
                fa = famof_unit.get((e['genome_a'], e['level_a'], e['id_a'])); fb = famof_unit.get((e['genome_b'], e['level_b'], e['id_b']))
                if fa and fb:
                    k_ = (e['genome_a'], fa, e['genome_b'], fb); v_ = low.setdefault(k_, [0, 0, '', 0.0])
                    v_[0] += 1; rk_ = max(RANK.get(e['edge_type'], 0), RANK.get(e.get('edge_type_collinear', ''), 0))
                    if (rk_, float(e['identity'] or 0)) > (v_[1], v_[3]): v_[1], v_[2], v_[3] = rk_, f"{e['level_a']}:{e['id_a']}~{e['level_b']}:{e['id_b']}", float(e['identity'] or 0)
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
        RK = tuple(int(k_) for k_ in (S.get('rescue_k') or ()) if int(k_) != int(S['k'])); rindex = {}; rksets = {}     # XS5: rescue pass, off when rescue_k is empty
        for k_ in RK:
            rindex[k_] = collections.defaultdict(list); rksets[k_] = {}
            for i, r in enumerate(units):
                if not r['motif']:
                    ks = kmers(r['sequence'], k_); rksets[k_][i] = ks
                    for x_ in ks: rindex[k_][x_].append(i)
        nedge = collections.Counter(); new_fam = []
        def finish(e):      # ADDED 2026-11-29: the columns after collinear_rule_pass
            e['species_a'] = sp_of.get(e['genome_a'], e['genome_a']); e['species_b'] = SPN; e['comparison'] = comparison_of(e['genome_a'], e['species_a'], G, SPN)
            e['relation'], e['relation_direction'], e['relation_status'], e['relation_reason'] = relation_of(e, S, VAL)
        def flush(cur):
            # an edge is ambiguous when its unit has another edge of the same level pair and the same or a better type to a different unit of
            # that genome (all edges of one new unit are made in one pass, so the groups are complete here)
            best = collections.defaultdict(list)
            for e in cur: best[(e['genome_a'], e['level_a'], e['id_b'], e['level_b'])].append(e)
            for lst in best.values():
                top = max(RANK[e['edge_type']] for e in lst); n_top = sum(1 for e in lst if RANK[e['edge_type']] == top)
                for e in lst: e['ambiguous'] = 'yes' if RANK[e['edge_type']] == top and n_top > 1 else 'no'; nedge[e['edge_type']] += 1
            for e in cur:
                finish(e); put(e)
                if e['level_a'] == 'family' and e['level_b'] == 'family': new_fam.append(e)
                elif e['level_a'] == 'subfamily' and e['level_b'] == 'subfamily': sub_e.append(e)
        for r in new:
            cands = {}; new_edges = []
            if r['motif']:
                for i in bymotif.get(r['motif'], ()):
                    t = units[i]
                    new_edges.append(dict(genome_a=t['genome'], id_a=t['local_id'], genome_b=G, id_b=r['local_id'], level_a=t['level'], level_b=r['level'], edge_type='same_motif',
                                          identity=100.0, reciprocal_coverage=1.0, coverage_of_shorter=1.0, length_a=t['length_bp'], length_b=r['length_bp'], length_multiple=1,
                                          strand='.', rotation_bp='', shared_kmer_share='', copy_support='', method='canonical primitive motif', ambiguous='', release=rel,
                                          edge_type_collinear='same_motif', prefilter_pass='motif', phase_status='not_tested_motif'))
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
                if seen_lv[units[i]['level']] < S['max_candidates']: capped.append((i, share, f'k{S["k"]}')); seen_lv[units[i]['level']] += 1
            for k_ in RK:      # XS5 rescue: a level with fewer than rescue_below candidates gets candidates of a smaller k (own cap, own share cut)
                have = {i for i, _, _ in capped}; hit2 = collections.Counter(); ks2 = kmers(r['sequence'], k_); got = collections.Counter()
                for x_ in ks2:
                    for i in rindex[k_].get(x_, ()): hit2[i] += 1
                for i, n in sorted(hit2.items(), key=lambda kv: (-kv[1] / min(len(ks2), len(rksets[k_][kv[0]])), kv[0])):
                    lv_ = units[i]['level']; sh_ = n / min(len(ks2), len(rksets[k_][i]))
                    if i in have or sh_ < S['rescue_min_shared'] or seen_lv[lv_] >= S['rescue_below'] or got[lv_] >= S['rescue_max_candidates']: continue
                    capped.append((i, sh_, f'rescue_k{k_}')); got[lv_] += 1
            for i, share, how in capped:
                t = units[i]; v = pair(t, r, S)
                if v is None: continue
                new_edges.append(dict(genome_a=t['genome'], id_a=t['local_id'], genome_b=G, id_b=r['local_id'], level_a=t['level'], level_b=r['level'], edge_type=v['edge_type'],
                                      identity=v['identity'], reciprocal_coverage=v['reciprocal_coverage'], coverage_of_shorter=v['coverage_of_shorter'], length_a=t['length_bp'],
                                      length_b=r['length_bp'], length_multiple=v['length_multiple'], strand=v['strand'], rotation_bp=v['rotation_bp'], shared_kmer_share=round(share, 3),
                                      copy_support='', method=f'k{S["k"]} prefilter + edlib circular' if how[0] == 'k' else f'{how} prefilter + edlib circular', ambiguous='', release=rel,
                                      prefilter_pass=how, kmer_shares=kmer_profile(t['sequence'], r['sequence'], S), **{c: v.get(c, '') for c in PHASE_KEYS},
                                      **{c: v[c] for c in ADDED_E}, **(dict(collinear_cover_a=v['collinear_cover_shorter'], collinear_cover_b=v['collinear_cover_longer'])
                                                                      if v['shorter'] == f"{t['genome']}:{t['local_id']}" else
                                                                      dict(collinear_cover_a=v['collinear_cover_longer'], collinear_cover_b=v['collinear_cover_shorter']))))
            flush(new_edges)
        eh.close(); new_edges = new_fam      # below, only family-family edges are read
        # ---- the grouping under the OTHER reading, side by side (ADDED 2026-11-27): computed on the rows of the genomes already in the
        # library before this genome's rows are appended; written as global_id_if_collinear / status_if_collinear
        EK = 'edge_type_collinear' if S.get('id_edge_reading', 'standard') == 'collinear' else 'edge_type'
        side = side_grouping(gids, new, new_edges, S, state, G, 'collinear' if EK == 'edge_type' else 'standard')    # 2026-11-29: the other reading is always grouped (XS1)
        # ---- global family ids: founder rule, no chaining (EK = edge_type by default: unchanged; id_edge_reading = collinear uses the collinear reading)
        fam_of = {}; members = collections.defaultdict(list); founder = {}
        for g_ in gids:
            if g_['level'] == 'family' and not g_['successor']:
                fam_of[(g_['genome'], g_['local_id'])] = g_['global_id']; members[g_['global_id']].append((g_['genome'], g_['local_id']))
                if g_['founder'] == 'yes': founder[g_['global_id']] = (g_['genome'], g_['local_id'])
        fam_edges = collections.defaultdict(dict)   # new family -> {(genome, family): best rank}
        for e in new_edges:
            if e['level_a'] == 'family' and e['level_b'] == 'family' and RANK.get(e[EK], 0) >= RANK['homologous_family']:
                k_ = (e['genome_a'], e['id_a']); fam_edges[e['id_b']][k_] = max(fam_edges[e['id_b']].get(k_, (0, 0.0)), (RANK[e[EK]], edge_identity(e, 'identity' if EK == 'edge_type' else 'identity_gap_compressed')))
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
                gid_ = f'{S.get("id_prefix", "SATF")}{state["next_family"]:06d}'; state['next_family'] += 1      # id_prefix: the namespace of the entity class (joint crosswalk); SATF for satellite families
                gids.append(dict(global_id=gid_, genome=G, local_id=r['local_id'], level='family', local_family=r['local_id'], status='new', founder='yes',
                                 evidence='no family-level link to a founder' + (f'; partial links to {";".join(weak)} (below the founder rule, kept as edges)' if weak else ''),
                                 also_links=';'.join(weak), release_added=rel, successor=''))
                founder[gid_] = (G, r['local_id']); members[gid_].append((G, r['local_id']))
            fam_of[(G, r['local_id'])] = gid_; assigned[r['local_id']] = gid_
        for r in new:   # subfamilies and letters: under the global family of their own family; their correspondences are the edges (many to many)
            if r['level'] != 'family':
                gids.append(dict(global_id=assigned.get(r['family'], ''), genome=G, local_id=r['local_id'], level=r['level'], local_family=r['family'], status='under family',
                                 founder='', evidence='', also_links='', release_added=rel, successor=''))
        own, oth = (('global_id_if_standard', 'status_if_standard'), ('global_id_if_collinear', 'status_if_collinear')) if EK == 'edge_type' else \
                   (('global_id_if_collinear', 'status_if_collinear'), ('global_id_if_standard', 'status_if_standard'))
        for g_ in gids:
            if g_['genome'] != G: continue
            g_[own[0]] = g_['global_id']; g_[own[1]] = g_['status']; g_['id_edge_reading'] = 'collinear' if EK == 'edge_type_collinear' else 'standard'; g_['species'] = SPN
            if g_['level'] == 'family': g_[oth[0]], g_[oth[1]] = side[g_['local_id']]
            else: g_[oth[0]] = side.get(g_['local_family'], ('', ''))[0]; g_[oth[1]] = 'under family'
        if S.get('subfamily_global_ids'): subfamily_ids(gids, new, sub_e, S, state, G, EK)
        review_rows = family_review(gids, low, S)
        units += new
        if D13:      # 2026-12-02: one state per family; provisional ids only; both older groupings stay beside it
            fs_, fr_ = XC.classify([u for u in units if u['level'] == 'family'], fam_fe, list(state['genomes']) + [G], S, RANK, edge_identity, XC.noseq_families(a.genomes_dir, list(state['genomes']) + [G]))
            XC.apply(gids, fs_); wr(os.path.join(lib, 'family_states.tsv'), XC.SCOLS, fs_); wr(os.path.join(lib, 'family_relations.tsv'), XC.RCOLS, fr_)
        state['genomes'][G] = dict(units_md5=md5, release=rel, added=f'{datetime.datetime.now():%F %T}', units=len(new)); state['settings'] = {k: v for k, v in S.items()}
        wr(os.path.join(lib, 'units.tsv'), UCOLS, units); os.replace(ep + '.tmp', ep); wr(os.path.join(lib, 'global_ids.tsv'), GCOLS + (XC.XCOLS + ['id_reading'] if D13 else []), gids)
        wr(os.path.join(lib, 'bridges.tsv'), ['release', 'genome', 'local_id', 'links', 'note'], bridges)
        if not os.path.exists(os.path.join(lib, 'successors.tsv')): wr(os.path.join(lib, 'successors.tsv'), SCOLS, [])
        wr(os.path.join(lib, 'family_review.tsv'), RCOLS, review_rows)
        matrices(lib, units, gids, fam_fe, state)        # the sweep reads family-family edges only
        wr(os.path.join(lib, 'xsp_method_validation.tsv'), VCOLS, method_validation_rows(S))     # ADDED 2026-11-27: calibration of the collinear reading
        wr(os.path.join(lib, 'xsp_metric_definitions.tsv'), ['metric', 'definition', 'setting', 'value'], metric_definitions(S))      # XS6: frozen definitions with the values of this build
        json.dump(state, open(sp, 'w'), indent=1)
        rd_ = os.path.join(lib, 'releases', f'r{rel:03d}_{G}'); os.makedirs(rd_, exist_ok=True)
        man = []
        for f in ('units.tsv', 'edges.tsv', 'global_ids.tsv', 'bridges.tsv', 'successors.tsv', 'family_x_species.tsv', 'sweep.tsv', 'state.json', 'xsp_method_validation.tsv',
                  'family_review.tsv', 'family_x_species_by_species.tsv', 'xsp_metric_definitions.tsv') + (('family_states.tsv', 'family_relations.tsv') if D13 else ()):
            shutil.copy2(os.path.join(lib, f), os.path.join(rd_, f)); man.append((f, hashlib.md5(open(os.path.join(lib, f), 'rb').read()).hexdigest()))
        wr(os.path.join(rd_, 'MANIFEST.tsv'), ['file', 'md5'], man)
        XC.undo(gids)      # the tables are written: the next genome of this call starts from the founder-rule rows
        nf = collections.Counter(g_['status'] for g_ in gids if g_['genome'] == G and g_['level'] == 'family')
        print(f'{G}: release r{rel:03d}; {len(new)} units; edges {dict(nedge)}; families: {nf["assigned"]} joined a global family, {nf["ambiguous"]} ambiguous, {nf["new"]} new; '
              f'{len(members)} global families in {len(state["genomes"])} genomes' + (' [grouping of the founder rule, kept beside decision 13]' if D13 else ''))
        if D13: print(f'{G}: decision 13 (provisional): ' + ', '.join(f'{k} {v}' for k, v in sorted(collections.Counter(r["family_state"] for r in fs_ if r["genome"] == G).items())))
    prev = getattr(a, 'previous', '') or state.get('replaced_library', '')
    if prev and os.path.exists(os.path.join(prev, 'global_ids.tsv')) and os.path.exists(os.path.join(lib, 'global_ids.tsv')):
        n_ = successor_map(prev, lib, S); print(f'successor map (old global id -> new global id, members matched by sequence): {n_} rows -> {lib}/successors_from_previous_library.tsv')


def matrices(lib, units, gids, edges, state):
    genomes = list(state['genomes']) or sorted({u['genome'] for u in units})
    genomes = list(dict.fromkeys(genomes + [u['genome'] for u in units]))
    info = {(u['genome'], u['local_id']): u for u in units if u['level'] == 'family'}
    fam = collections.defaultdict(lambda: collections.defaultdict(list))
    for g_ in gids:
        if g_['level'] == 'family' and not g_['successor'] and (g_['global_id'] or not g_.get('id_reading')): fam[g_['global_id']][g_['genome']].append(g_['local_id'])
    prov = any(g_.get('id_reading') for g_ in gids)      # decision 13: no family counts as shared; the provisional grouping has its own columns (O3-01)
    def provisional(r, n):
        if prov: r.update({'distribution_provisional': r['distribution'], n + '_provisional': r[n], 'distribution': 'NOT_STATED: the id is PROVISIONAL (decision 13)', n: ''})
        return r
    rows = []
    for gid_, d in sorted(fam.items()):
        r = dict(global_id=gid_, n_genomes=len(d), distribution=('restricted to ' + next(iter(d))) if len(d) == 1 else 'shared by all' if len(d) == len(genomes) else 'shared by ' + '+'.join(sorted(d)))
        st = {info[(g, x)]['sequence_type'] for g, v in d.items() for x in v if (g, x) in info}; r['sequence_type'] = ';'.join(sorted(st))
        for g in genomes:
            v = d.get(g, []); r[g + '_families'] = ';'.join(v); r[g + '_confident_bp'] = sum(int(float(info[(g, x)]['confident_bp'] or 0)) for x in v if (g, x) in info)
        rows.append(provisional(r, 'n_genomes'))
    cols = ['global_id', 'n_genomes', 'distribution', 'sequence_type'] + [g + s for g in genomes for s in ('_families', '_confident_bp')] + (['n_genomes_provisional', 'distribution_provisional'] if prov else [])
    wr(os.path.join(lib, 'family_x_species.tsv'), cols, rows)
    # ADDED 2026-11-29 (RUN1): the same matrix per SPECIES (several assemblies of one species are one column: conspecific genomes are
    # never counted as species); family_x_species.tsv above stays per genome key, unchanged
    spg = {}
    for u in units: spg.setdefault(u['genome'], u.get('species') or u['genome'])
    for g_ in gids: spg.setdefault(g_['genome'], g_.get('species') or g_['genome'])
    spl = list(dict.fromkeys(spg.get(g, g) for g in genomes)); rows2 = []
    for gid_, d in sorted(fam.items()):
        bs = collections.defaultdict(list)
        for g, v in d.items(): bs[spg.get(g, g)] += [f'{g}:{x}' for x in v]
        r = dict(global_id=gid_, n_species=len(bs), n_genomes=len(d), distribution=('restricted to ' + next(iter(bs))) if len(bs) == 1 else 'shared by all species' if len(bs) == len(spl) else 'shared by ' + ' + '.join(sorted(bs)))
        for sp_ in spl: r[sp_ + '|families'] = ';'.join(bs.get(sp_, [])); r[sp_ + '|genomes_with_family'] = len({x.split(':')[0] for x in bs.get(sp_, [])})
        rows2.append(provisional(r, 'n_species'))
    wr(os.path.join(lib, 'family_x_species_by_species.tsv'), ['global_id', 'n_species', 'n_genomes', 'distribution'] + [sp_ + s_ for sp_ in spl for s_ in ('|families', '|genomes_with_family')] + (['n_species_provisional', 'distribution_provisional'] if prov else []), rows2)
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
    lib = a.lib; gids = rd(os.path.join(lib, 'global_ids.tsv'))
    if any(g.get('id_reading') for g in gids): sys.exit('!! this library is written under decision 13 (provisional ids recomputed from the edges): reconcile acts on ids of record and is refused here')
    suc = rd(os.path.join(lib, 'successors.tsv')); state = json.load(open(os.path.join(lib, 'state.json')))
    if not a.by: sys.exit('!! --by <who decided> is required: reconciliation is a recorded decision')
    if a.merge:
        keep, *drop = a.merge
        ids = {g['global_id'] for g in gids}
        for x in a.merge:
            if x not in ids: sys.exit(f'!! {x} is not a global id of this library')
        for g in gids:
            if g['global_id'] in drop: suc_note = g['global_id']; g['global_id'] = keep; g['founder'] = 'no' if g['founder'] == 'yes' else g['founder']; g['evidence'] += f'; merged from {suc_note}'
        for x in drop: suc.append(dict(old_global_id=x, new_global_id=keep, kind='merge', release=state['release'], decided_by=a.by, note=a.note or '', level='family'))
    elif a.split:
        mem = {l.strip() for l in open(a.members, encoding='utf-8') if l.strip()}   # lines genome<TAB>local_id
        new = f'SATF{state["next_family"]:06d}'; state['next_family'] += 1; first = True
        for g in gids:
            if g['global_id'] == a.split and f'{g["genome"]}\t{g["local_family"]}' in mem:
                g['global_id'] = new; g['evidence'] += f'; split from {a.split}'
                if g['level'] == 'family': g['founder'] = 'yes' if first else 'no'; first = False
        suc.append(dict(old_global_id=a.split, new_global_id=f'{a.split};{new}', kind='split', release=state['release'], decided_by=a.by, note=a.note or '', level='family'))
    else: sys.exit('!! give --merge or --split')
    wr(os.path.join(lib, 'global_ids.tsv'), GCOLS, gids); wr(os.path.join(lib, 'successors.tsv'), SCOLS, suc)
    matrices(lib, rd(os.path.join(lib, 'units.tsv')), gids, rd(os.path.join(lib, 'edges.tsv')), state); json.dump(state, open(os.path.join(lib, 'state.json'), 'w'), indent=1)
    print('reconciled; successors.tsv updated')


def cmd_status(a):
    sp = os.path.join(a.lib, 'state.json')
    if not os.path.exists(sp): print('empty library'); return
    st = json.load(open(sp)); gids = rd(os.path.join(a.lib, 'global_ids.tsv'))
    print(f'library {a.lib}: release r{st["release"]:03d}; genomes: ' + ', '.join(f'{g} (r{v["release"]:03d}, {v["units"]} units)' for g, v in st['genomes'].items()))
    print(f'global families: {len({g["global_id"] for g in gids if g["level"] == "family"} - {""})}; bridges waiting: {len(rd(os.path.join(a.lib, "bridges.tsv")))}')


# =========================================================================== ADDED 2026-11-29 (decisions XS1-XS7, RUN1, cross-species spec)
SCOLS = ['old_global_id', 'new_global_id', 'kind', 'release', 'decided_by', 'note', 'level']      # level ADDED 2026-11-29 (XS4)
RCOLS = ['genome_a', 'family_a', 'global_id_a', 'genome_b', 'family_b', 'global_id_b', 'lower_rank_links', 'best_link', 'best_link_type', 'best_link_identity', 'review_reason']
_RNAME = {4: 'near_identical', 3: 'related_variant', 2: 'homologous_family', 1: 'broad_lineage', 0: 'none'}


def metric_definitions(S):
    """decision XS6: the exact definition of every measure of the collinear rule, written with the values of this build (provisional thresholds)"""
    D = [('identity', '100 x (1 - edit distance / max(length of the shorter unit, aligned length on the longer)); edlib HW of the shorter unit in the doubled longer, both strands, best strand', 'family', S['family']),
         ('reciprocal_coverage', 'length of the shorter unit / length of the longer (for a length multiple n = 2..max_multiple within 15 % of one short unit: n x shorter / longer)', 'family', S['family']),
         ('coverage_of_shorter', 'aligned length on the longer unit / length of the shorter, capped at 1', 'lineage', S['lineage']),
         ('identity_full_count', '100 x (1 - global edit distance / longer length), minimum over the rotations of the longer unit within (length difference + collinear_rotation_window) of the circular alignment', 'collinear_rotation_window', S['collinear_rotation_window']),
         ('identity_gap_compressed', 'matches / (matches + mismatches + gap EVENTS) of the affine global alignment (Bio.Align match 2, mismatch -3, open -5, extend -2) at that rotation; a run of gap columns is one event', 'collinear_family_identity', S['collinear_family_identity']),
         ('gap_events', 'number of gap runs of that alignment (events, not bases); limit = collinear_max_gap_events_per_225bp x max(1, shorter length / 225)', 'collinear_max_gap_events_per_225bp', S['collinear_max_gap_events_per_225bp']),
         ('collinear_cover', 'share of each unit covered by the longest chain of shared exact k-mers increasing in both units (after strand and rotation); the smaller of the two shares is tested', 'collinear_min_cover', S['collinear_min_cover']),
         ('kendall_tau', 'rank correlation of the positions of the k-mers present exactly once in each unit; NOT TESTED (empty, the rule passes on the other three) with fewer than 4 such k-mers', 'collinear_min_tau', S['collinear_min_tau']),
         ('collinear_k', 'k of the anchors of the chain and of tau', 'collinear_k', S['collinear_k']),
         ('edge_type_collinear', 'tiers of edge_type decided on identity_gap_compressed, only when cover, tau and gap events pass; the family and variant tiers ALSO need reciprocal coverage and coverage of the shorter >= their coverage cut, so collinear_min_cover 0.2 alone never joins two units', 'near / variant / collinear_family_identity', f"{S['near']} / {S['variant']} / {S['collinear_family_identity']}"),
         ('strata', 'method validation is read per length stratum of the shorter unit: short = below short_unit_bp, long = the others (planted fresh sets of 30 bp and 225 bp); a reading validated in one stratum is not validated in the other', 'short_unit_bp', S.get('short_unit_bp', 50)),
         ('status', 'thresholds are PROVISIONAL (chosen on planted cases of 2026-11-27); held-out copy-level controls: xsp_method_validation_heldout.tsv (validate --heldout)', 'id_edge_reading', S.get('id_edge_reading', 'standard'))]
    return [dict(metric=m, definition=d, setting=k, value=v) for m, d, k, v in D]


def family_review(gids, low, S):
    """decision XS4: family pairs joined by a subfamily / letter link of related_variant or closer whose global ids differ. A lower-rank
    link triggers a review; it never merges families."""
    gid = {(g['genome'], g['local_id']): g['global_id'] for g in gids if g['level'] == 'family' and not g['successor']}; rows = []
    for (ga, fa, gb, fb), v in sorted(low.items()):
        A, B = gid.get((ga, fa), ''), gid.get((gb, fb), '')
        if A and B and A != B:
            rows.append(dict(genome_a=ga, family_a=fa, global_id_a=A, genome_b=gb, family_b=fb, global_id_b=B, lower_rank_links=v[0], best_link=v[2], best_link_type=_RNAME.get(v[1], ''),
                             best_link_identity=v[3], review_reason='subfamily / letter link of related_variant or closer between families of different global ids: review by decision (reconcile), never an automatic merge'))
    return rows


def subfamily_ids(gids, new, sub_e, S, state, G, EK):
    """decision XS4, OPTIONAL (settings subfamily_global_ids = true; off by default): global subfamily ids SATS..., the founder rule one
    level down and INSIDE one global family: a new subfamily takes the id of a subfamily of the same global family when it links that
    id's founder at related_variant or closer under the reading that assigns ids and the link is not ambiguous; else a new id. Letters go
    under the id of their subfamily. A subfamily link never changes a family id."""
    state.setdefault('next_subfamily', 1); IK = 'identity' if EK == 'edge_type' else 'identity_gap_compressed'
    row = {(g['genome'], g['local_id']): g for g in gids if g['level'] == 'subfamily' and not g['successor']}; founder = {}
    for g in gids:
        if g['level'] == 'subfamily' and g.get('global_subfamily_id') and g['genome'] != G: founder.setdefault(g['global_subfamily_id'], (g['genome'], g['local_id']))
    best = collections.defaultdict(list)
    for e in sub_e:
        if e.get('ambiguous') != 'yes' and RANK.get(e.get(EK, ''), 0) >= RANK['related_variant']: best[e['id_b']].append((RANK[e[EK]], edge_identity(e, IK), (e['genome_a'], e['id_a'])))
    for r in sorted([r for r in new if r['level'] == 'subfamily'], key=lambda r: -int(float(r['confident_bp'] or 0))):
        me = row[(G, r['local_id'])]; ok = []
        for rk, idt, k_ in best.get(r['local_id'], []):
            p_ = row.get(k_)
            if p_ and p_['global_id'] == me['global_id'] and p_.get('global_subfamily_id') and founder.get(p_['global_subfamily_id']) == k_: ok.append((rk, idt, p_['global_subfamily_id']))
        if ok:
            ok.sort(reverse=True); me['global_subfamily_id'] = ok[0][2]
            me['global_subfamily_status'] = 'ambiguous' if len(ok) > 1 and ok[1][2] != ok[0][2] and ok[1][0] == ok[0][0] and ok[0][1] - ok[1][1] < S['ambig_margin'] else 'assigned'
        else:
            me['global_subfamily_id'] = f'SATS{state["next_subfamily"]:06d}'; state['next_subfamily'] += 1; me['global_subfamily_status'] = 'new'; founder[me['global_subfamily_id']] = (G, r['local_id'])
    sub_of = {r['local_id']: r['parent'] for r in new if r['level'] == 'letter'}
    for g in gids:
        if g['genome'] == G and g['level'] == 'letter':
            p_ = row.get((G, sub_of.get(g['local_id'], '')))
            g['global_subfamily_id'] = p_.get('global_subfamily_id', '') if p_ else ''; g['global_subfamily_status'] = 'under subfamily' if p_ else ''


def gid_key(g):
    """the id of a family, or a key of its own for a family without one: families without an id are never one group"""
    return g['global_id'] or f"LOCAL:{g['genome']}:{g['local_family']}"


def successor_map(old, lib, S, out=None):
    """old library -> this library (RUN1 / author 2026-11-29: a rebuilt library numbers its global ids again, so the ids of two builds are
    linked HERE, by SEQUENCE and never by id or by name): every family unit of the old library is matched to a family unit of the same
    genome in the new one: exact canonical sequence (md5), else the best unit with a near_identical or related_variant pair() among the
    units sharing >= half of its k-mers and of length ratio 0.8-1.25. Written: successors_members.tsv (one row per old family) and
    successors_from_previous_library.tsv (one row per old global id: the new ids its members went to; kind same / split / partly gone /
    gone; and one row per new global id without an old member, kind new). An optional report: skipped when the old library is absent."""
    ou = [r for r in rd(os.path.join(old, 'units.tsv')) if r['level'] == 'family']; nu = [r for r in rd(os.path.join(lib, 'units.tsv')) if r['level'] == 'family']
    og = {(g['genome'], g['local_id']): gid_key(g) for g in rd(os.path.join(old, 'global_ids.tsv')) if g['level'] == 'family' and not g['successor']}
    ng = {(g['genome'], g['local_id']): gid_key(g) for g in rd(os.path.join(lib, 'global_ids.tsv')) if g['level'] == 'family' and not g['successor']}
    bymd5 = collections.defaultdict(list); index = collections.defaultdict(lambda: collections.defaultdict(list)); ks = {}
    for i, r in enumerate(nu):
        bymd5[(r['genome'], r['sequence_md5'])].append(r)
        if not r['motif']:
            ks[i] = kmers(r['sequence'], S['k'])
            for x_ in ks[i]: index[r['genome']][x_].append(i)
    mem = []
    for r in ou:
        gid = og.get((r['genome'], r['local_id']), ''); hit = bymd5.get((r['genome'], r['sequence_md5']))
        if hit: t = hit[0]; how, idt = 'exact_sequence', 100.0
        else:
            t = None; how, idt = 'none', ''
            if not r['motif']:
                q = kmers(r['sequence'], S['k']); c = collections.Counter(i for x_ in q for i in index[r['genome']].get(x_, ())); best = None
                for i, n in c.most_common(20):
                    u = nu[i]
                    if n / max(1, min(len(q), len(ks[i]))) < 0.5 or not 0.8 <= int(u['length_bp']) / max(1, int(r['length_bp'])) <= 1.25: continue
                    v = pair(r, u, S, added=False)
                    if v and RANK[v['edge_type']] >= RANK['related_variant'] and (best is None or v['identity'] > best[0]): best = (v['identity'], v['edge_type'], u)
                if best: idt, how, t = best
        mem.append(dict(genome=r['genome'], old_local_id=r['local_id'], old_global_id=gid, match=how, identity=idt, new_local_id=t['local_id'] if t else '',
                        new_global_id=ng.get((t['genome'], t['local_id']), '') if t else '', name_kept=('yes' if t['local_id'] == r['local_id'] else 'no') if t else ''))
    wr(os.path.join(lib, 'successors_members.tsv'), ['genome', 'old_local_id', 'old_global_id', 'match', 'identity', 'new_local_id', 'new_global_id', 'name_kept'], mem)
    byold = collections.defaultdict(list)
    for m in mem: byold[m['old_global_id']].append(m)
    rows = []; reached = set()
    for gid, ms in sorted(byold.items()):
        c = collections.Counter(m['new_global_id'] for m in ms if m['new_global_id']); gone = sum(1 for m in ms if not m['new_global_id']); reached |= set(c)
        kind = 'gone' if not c else ('same' if len(c) == 1 else 'split') + (' (partly gone)' if gone else '')
        rows.append(dict(old_global_id=gid, new_global_id=';'.join(f'{k}:{v}' for k, v in c.most_common()), kind=kind, old_members=len(ms), members_matched=len(ms) - gone,
                         members_exact_sequence=sum(m['match'] == 'exact_sequence' for m in ms), previous_library=old.replace('\\', '/'), note='members matched by sequence within the genome; ids of the two builds are independent numberings'))
    merged = collections.Counter(k for r in rows for k in [x.split(':')[0] for x in r['new_global_id'].split(';') if x])
    for r in rows:
        if any(merged[x.split(':')[0]] > 1 for x in r['new_global_id'].split(';') if x): r['kind'] += ' (new id also holds members of another old id: merge)'
    for gid in sorted(set(ng.values()) - reached): rows.append(dict(old_global_id='', new_global_id=gid, kind='new', old_members=0, members_matched=0, members_exact_sequence=0, previous_library=old.replace('\\', '/'), note='no family of the old library matches a member of this id'))
    wr(out or os.path.join(lib, 'successors_from_previous_library.tsv'), ['old_global_id', 'new_global_id', 'kind', 'old_members', 'members_matched', 'members_exact_sequence', 'previous_library', 'note'], rows)
    return len(rows)


def cmd_successor_map(a): print(f'{successor_map(a.old, a.lib, settings(), a.out or None)} rows')


CCOLS = ['genome_a', 'id_a', 'genome_b', 'id_b', 'level_a', 'level_b', 'source', 'edge_type', 'identity', 'edge_type_collinear', 'consensus_status', 'edge_type_consensus',
         'identity_consensus', 'edge_type_collinear_consensus', 'identity_gap_compressed_consensus', 'identity_full_count_consensus', 'length_consensus_a', 'length_consensus_b',
         'representation_agreement', 'note']


def cmd_consensus(a):
    """decisions PR1 / XS2: BOTH representations as cross-species evidence, in a table of its own (edges_consensus.tsv); edges.tsv and the
    global ids (assigned on the representatives) are not touched and no representation is made primary here.
      source = representative_edge       every edge of edges.tsv between two units that are not simple motifs: the same pair() on the two
                                         copy-derived consensuses (units_consensus.tsv of each genome), or consensus_status = NOT_TESTED
      source = consensus_only_candidate  pairs found by the k-mer prefilter on the consensuses (same k, share and cap per level) that have
                                         no edge on the representatives: candidates, never a global id
      representation_agreement  same_type | consensus_closer | representative_closer (edge-type rank) | consensus_only | not_tested"""
    S = settings(); lib = a.lib; U = rd(os.path.join(lib, 'units.tsv')); C = {}
    for x_ in getattr(a, 'fasta', None) or []:       # G=<sat_profiles_consensus_G.fa>: the consensus units are made here from the library's units (same ids, levels, parents)
        G, _, fa = x_.partition('='); export_consensus(G, fa, [u for u in U if u['genome'] == G], os.path.join(a.genomes_dir, G))
    for G in dict.fromkeys(u['genome'] for u in U):
        for r in rd(os.path.join(a.genomes_dir, G, 'units_consensus.tsv')): C[(G, r['level'], r['local_id'])] = r
    have = set(); rows = []
    def row(e, ca, cb, source):
        r = dict(genome_a=e['genome_a'], id_a=e['id_a'], genome_b=e['genome_b'], id_b=e['id_b'], level_a=e['level_a'], level_b=e['level_b'], source=source,
                 edge_type=e.get('edge_type', ''), identity=e.get('identity', ''), edge_type_collinear=e.get('edge_type_collinear', ''))
        if ca is None or cb is None:
            r.update(consensus_status='NOT_TESTED', representation_agreement='not_tested', note='no copy-derived consensus for ' + ' and '.join(x for x, y in ((e['id_a'], ca), (e['id_b'], cb)) if y is None)); return r
        v = pair(ca, cb, S); r.update(consensus_status='tested', length_consensus_a=ca['length_bp'], length_consensus_b=cb['length_bp'])
        if v: r.update(edge_type_consensus=v['edge_type'], identity_consensus=v['identity'], edge_type_collinear_consensus=v['edge_type_collinear'],
                       identity_gap_compressed_consensus=v['identity_gap_compressed'], identity_full_count_consensus=v['identity_full_count'])
        else: r.update(edge_type_consensus='none')
        kr, kc = RANK.get(r['edge_type'], 0), RANK.get(r['edge_type_consensus'], 0)
        r['representation_agreement'] = 'consensus_only' if source != 'representative_edge' else 'same_type' if kr == kc else 'consensus_closer' if kc > kr else 'representative_closer'
        r['note'] = 'a consensus is a summary of copies, not an observed sequence; a disagreement is evidence to review, never a merge rule'
        return r
    with open(os.path.join(lib, 'edges.tsv'), encoding='utf-8') as fh:
        for e in csv.DictReader(fh, delimiter=TAB):
            have.add((e['genome_a'], e['level_a'], e['id_a'], e['genome_b'], e['level_b'], e['id_b']))
            if e['edge_type'] != 'same_motif': rows.append(row(e, C.get((e['genome_a'], e['level_a'], e['id_a'])), C.get((e['genome_b'], e['level_b'], e['id_b'])), 'representative_edge'))
    order = list(json.load(open(os.path.join(lib, 'state.json')))['genomes']); index = collections.defaultdict(list); ks = {}
    for G in order:      # same incremental order as the library: a genome is compared with the genomes before it
        mine = [(k, r) for k, r in C.items() if k[0] == G and not r['motif']]
        for k, r in mine:
            q = kmers(r['sequence'], S['k']); hit = collections.Counter(j for x_ in q for j in index.get(x_, ())); seen = collections.Counter()
            for j, n in sorted(hit.items(), key=lambda kv: (-kv[1] / min(len(q), len(ks[kv[0]])), kv[0])):
                if n / min(len(q), len(ks[j])) < S['min_shared'] or seen[j[1]] >= S['max_candidates']: continue
                seen[j[1]] += 1
                if (j[0], j[1], j[2], k[0], k[1], k[2]) in have: continue
                r2 = row(dict(genome_a=j[0], id_a=j[2], genome_b=k[0], id_b=k[2], level_a=j[1], level_b=k[1], edge_type='none'), C[j], r, 'consensus_only_candidate')
                if r2.get('edge_type_consensus', 'none') != 'none': rows.append(r2)
        for k, r in mine:
            ks[k] = kmers(r['sequence'], S['k'])
            for x_ in ks[k]: index[x_].append(k)
    wr(os.path.join(lib, 'edges_consensus.tsv'), CCOLS, rows)
    print('consensus evidence:', dict(collections.Counter(r['representation_agreement'] for r in rows)), '->', os.path.join(lib, 'edges_consensus.tsv'))


def heldout_validation(lib, files, S, per_family=4, seed='xsp_heldout'):
    """decision XS6: the complete collinear rule (and the standard reading beside it) on HELD-OUT COPIES, i.e. copies that were neither
    the representative nor in the profile sample (sat_profiles_heldout_<G>.tsv.gz: genome, unit_id, monomer_id, array_id, sequence; family
    rows are read). POS- two held-out copies of ONE family from two arrays (same array when the family has one: its own cell);
    NEG- two held-out copies of two families of different global ids that have NO edge of any type in the library, same length stratum.
    Cells = length stratum (short < short_unit_bp, mid < 300, long) x control; per-cell rule (evidence_status.validate_cells), never pooled.
    A library that is absent gives NEG- pairs between any two families (stated). Deterministic choice (md5 order)."""
    import gzip, evidence_status as ES
    fam = collections.defaultdict(list)
    for f in files:
        with (gzip.open(f, 'rt', encoding='utf-8', newline='') if f.endswith('.gz') else open(f, encoding='utf-8', newline='')) as fh:
            for r in csv.DictReader(fh, delimiter=TAB):
                if r.get('level', 'family') == 'family' and r['sequence']: fam[(r['genome'], r['unit_id'])].append((r['array_id'], r['monomer_id'], r['sequence'].upper()))
    gid = {(g['genome'], g['local_id']): g['global_id'] for g in rd(os.path.join(lib, 'global_ids.tsv')) if g['level'] == 'family'}; linked = set()
    if os.path.exists(os.path.join(lib, 'edges.tsv')):
        with open(os.path.join(lib, 'edges.tsv'), encoding='utf-8') as fh:
            for e in csv.DictReader(fh, delimiter=TAB):
                if e['level_a'] == 'family' and e['level_b'] == 'family': linked.add(((e['genome_a'], e['id_a']), (e['genome_b'], e['id_b'])))
    h = lambda *x: hashlib.md5('|'.join(map(str, (seed,) + x)).encode()).hexdigest()
    strat = lambda n: 'short' if n < S.get('short_unit_bp', 50) else 'mid' if n < 300 else 'long'
    def joined(a_, b_):
        e = pair(dict(genome='A', local_id='a', length_bp=len(a_), sequence=canon(a_)), dict(genome='B', local_id='b', length_bp=len(b_), sequence=canon(b_)), S)
        return (bool(e and RANK.get(e['edge_type_collinear'], 0) >= 2), bool(e and RANK.get(e['edge_type'], 0) >= 2))
    cnt = collections.defaultdict(lambda: [0, 0, 0])
    for k, cs in sorted(fam.items()):
        cs = sorted(cs, key=lambda c: h(k, c[1])); pairs_ = []
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                if len(pairs_) < per_family and cs[i][0] != cs[j][0]: pairs_.append((cs[i], cs[j], 'two arrays'))
        if not pairs_ and len(cs) >= 2: pairs_ = [(cs[0], cs[1], 'one array')]
        for x_, y_, w in pairs_:
            c = cnt[(strat(min(len(x_[2]), len(y_[2]))), f'POS- held-out copies of one family, {w}', 'POS')]; jc, js = joined(x_[2], y_[2]); c[0] += 1; c[1] += jc; c[2] += js
    keys = sorted(fam, key=lambda k: h('neg', k)); bys = collections.defaultdict(list)
    for k in keys: bys[strat(len(fam[k][0][2]))].append(k)
    for st, ks_ in bys.items():
        for i, k in enumerate(ks_):
            n_ = 0
            for k2 in ks_[i + 1:]:
                if n_ >= per_family: break
                if (gid.get(k) and gid.get(k) == gid.get(k2)) or (k, k2) in linked or (k2, k) in linked: continue
                x_ = min(fam[k], key=lambda c: h(k, c[1])); y_ = min(fam[k2], key=lambda c: h(k2, c[1])); n_ += 1
                c = cnt[(st, 'NEG- held-out copies of two families without any library edge' + (', same genome' if k[0] == k2[0] else ', two genomes'), 'NEG')]
                jc, js = joined(x_[2], y_[2]); c[0] += 1; c[1] += jc; c[2] += js
    rows = []; res = {}
    for st in ('short', 'mid', 'long'):
        P = [(k[1], v) for k, v in cnt.items() if k[0] == st and k[2] == 'POS']; N = [(k[1], v) for k, v in cnt.items() if k[0] == st and k[2] == 'NEG']
        for (st_, name, kind), v in sorted(cnt.items()):
            if st_ == st: rows.append(dict(stratum=st, control=name, kind=kind, pairs=v[0], joined_collinear_reading=v[1], joined_standard_reading=v[2], note='joined = homologous_family or closer'))
        for nm, i in (('edge_type_collinear', 1), ('edge_type (standard)', 2)):
            V = ES.validate_cells([(n, v[i], v[0]) for n, v in P], [(n, v[i], v[0]) for n, v in N]); res[(nm, st)] = V['validation']
            rows.append(dict(stratum=st, control=f'SUMMARY {nm}', kind='summary', pairs=f'POS {sum(v[0] for _, v in P)}; NEG {sum(v[0] for _, v in N)}',
                             note=f'method_validation = {V["validation"]} (per cell: recall >= {ES.MIN_POWER} in every POS- cell, false joins <= {ES.MAX_FALSE} in every NEG- category; {V["text"]}); held-out copies, pair() only; '
                                  'POS- pairs are copies the definitions put in one family (not independent of the definitions); a PROVISIONAL stratum has no pairs'))
    wr(os.path.join(lib, 'xsp_method_validation_heldout.tsv'), ['stratum', 'control', 'kind', 'pairs', 'joined_collinear_reading', 'joined_standard_reading', 'note'], rows)
    for k, v in sorted(res.items()): print('held-out', k[1], '|', k[0], '|', v)
    return res


def retrieval_benchmark(S, reps=20, seed=20261129, lengths=(30, 100, 225), divs=(5, 10, 15, 20, 25, 30), ks=(4, 6, 8), cuts=(0.15, 0.30, 0.50)):
    """decision XS5: candidate RETRIEVAL only (the family rule downstream is unchanged). Planted POS- pairs (one unit and its copy with
    d % uniform substitutions, per length) and composition-matched NEG- pairs (shuffled unit; random unit of the same base composition;
    AAT / ATT mosaic). Per (k, share cut) and cell: pairs retrieved (share >= cut); verified = pair() gives homologous_family or closer
    under the collinear reading; joined_after_retrieval = retrieved AND verified. POS- recall is counted among the VERIFIED pairs (what the
    alignment would accept and the prefilter may lose); NEG- false joins = joined after retrieval; NEG- retrieved = alignment workload.
    Also the two-pass schedule 'k8 then rescue' (k8 at min_shared, else the rescue k at rescue_min_shared). Per-cell validation rows."""
    import evidence_status as ES
    rng = random.Random(seed); cases = []
    for L in lengths:
        for d in divs:
            for _ in range(reps): s_ = _rand(L, 0.4, rng); cases.append((f'POS- {L} bp, {d} % substitutions', 'POS', s_, _mutate(s_, d / 100, rng)))
        for _ in range(reps * 2):
            s_ = _rand(L, 0.4, rng); l_ = list(s_); rng.shuffle(l_); cases.append((f'NEG- {L} bp shuffled unit (same composition)', 'NEG', s_, ''.join(l_)))
            gc = (s_.count('G') + s_.count('C')) / L; cases.append((f'NEG- {L} bp random unit of the same GC', 'NEG', s_, _rand(L, gc, rng)))
            mk = lambda: ''.join(rng.choice(['AAT', 'ATT', 'AAAT', 'TTA']) for _ in range(L // 3 + 2))[:L]; cases.append((f'NEG- {L} bp AAT/ATT mosaic', 'NEG', mk(), mk()))
    T = collections.defaultdict(lambda: [0, 0, 0, 0]); rk = [int(k_) for k_ in (S.get('rescue_k') or (6, 4))]
    sched = [(f'k{k} share >= {c}', lambda sh, k=k, c=c: sh[k] >= c) for k in ks for c in cuts]
    sched += [(f'k{S["k"]} share >= {S["min_shared"]} then rescue k{k2} share >= {S.get("rescue_min_shared", 0.3)}', lambda sh, k2=k2: sh[S['k']] >= S['min_shared'] or sh[k2] >= S.get('rescue_min_shared', 0.3)) for k2 in rk]
    for name, kind, x_, y_ in cases:
        cx, cy = canon(x_), canon(y_); sh = {}
        for k in set(ks) | set(rk) | {S['k']}: a_, b_ = kmers(cx, k), kmers(cy, k); sh[k] = len(a_ & b_) / max(1, min(len(a_), len(b_)))
        e = pair(dict(genome='A', local_id='a', length_bp=len(cx), sequence=cx), dict(genome='B', local_id='b', length_bp=len(cy), sequence=cy), S); ver = bool(e and RANK.get(e['edge_type_collinear'], 0) >= 2)
        for sn, fn in sched:
            t = T[(sn, name, kind)]; got = bool(fn(sh)); t[0] += 1; t[1] += got; t[2] += ver; t[3] += got and ver
    rows = []
    for sn, _ in sched:
        cells = [(k, v) for k, v in T.items() if k[0] == sn]
        V = ES.validate_cells([(k[1], v[3], v[2]) for k, v in cells if k[2] == 'POS' and v[2]], [(k[1], v[3], v[0]) for k, v in cells if k[2] == 'NEG'])
        for k, v in sorted(cells, key=lambda kv: kv[0][1]):
            rows.append(dict(schedule=sn, control=k[1], kind=k[2], pairs=v[0], retrieved=v[1], verified_by_alignment=v[2], retrieved_and_verified=v[3],
                             recall_of_verified=round(v[3] / v[2], 3) if k[2] == 'POS' and v[2] else '', candidate_rate=round(v[1] / v[0], 3)))
        rows.append(dict(schedule=sn, control='SUMMARY', kind='summary', pairs=sum(v[0] for _, v in cells), retrieved=sum(v[1] for _, v in cells),
                         note=f'retrieval validation = {V["validation"]} (per cell: recall of alignment-verified POS- pairs >= {ES.MIN_POWER} in every cell that has verified pairs; NEG- joins after retrieval <= {ES.MAX_FALSE} per category; {V["text"]}); '
                              f'NEG- candidates passed to the alignment: {sum(v[1] for k, v in cells if k[2] == "NEG")} of {sum(v[0] for k, v in cells if k[2] == "NEG")}; planted pairs only'))
    return rows


def cmd_retrieval(a):
    rows = retrieval_benchmark(settings(), reps=a.reps); os.makedirs(a.out, exist_ok=True)
    wr(os.path.join(a.out, 'xsp_retrieval_benchmark.tsv'), ['schedule', 'control', 'kind', 'pairs', 'retrieved', 'verified_by_alignment', 'retrieved_and_verified', 'recall_of_verified', 'candidate_rate', 'note'], rows)
    for r in rows:
        if r['kind'] == 'summary': print(r['schedule'], '|', r['note'].split(';')[0], '|', r['note'].split(';')[-2].strip())


def cmd_order_audit(a):
    """decision XS2: dependence of the founder rule on the order of addition. The library is built in a work folder once per order of the
    genomes (all orders up to --max-orders); written: order_audit.tsv (one row per family whose co-members change with the order) and
    order_audit_summary.tsv. The library of record is not touched."""
    import itertools, contextlib, io
    gs = sorted(d for d in os.listdir(a.genomes_dir) if os.path.exists(os.path.join(a.genomes_dir, d, 'units.tsv'))); gs = [g for g in gs if not a.genomes or g in a.genomes]
    orders = list(itertools.permutations(gs))[:a.max_orders]; part = {}; os.makedirs(a.work, exist_ok=True)
    for od in orders:
        lib = os.path.join(a.work, 'order_' + '_'.join(od)); shutil.rmtree(lib, ignore_errors=True)
        with contextlib.redirect_stdout(io.StringIO()):
            for G in od: cmd_update(argparse.Namespace(lib=lib, genomes_dir=a.genomes_dir, add=[G], rebuild_if_changed=False, previous='', id_reading=getattr(a, 'id_reading', '')))
        grp = collections.defaultdict(set)
        for r in rd(os.path.join(lib, 'global_ids.tsv')):
            if r['level'] == 'family': grp[gid_key(r)].add((r['genome'], r['local_id']))
        part[od] = {m: frozenset(v) for v in grp.values() for m in v}
        if not a.keep: shutil.rmtree(lib, ignore_errors=True)
    fams = sorted(set().union(*[set(p_) for p_ in part.values()])) if part else []; rows = []
    for m in fams:
        g_ = collections.defaultdict(list)
        for od, p_ in part.items(): g_[p_[m]].append('>'.join(od))
        if len(g_) > 1: rows.append(dict(genome=m[0], local_id=m[1], orders=len(orders), distinct_groupings=len(g_),
                                         groupings=' || '.join(f"{'+'.join(sorted(x[0] + ':' + x[1] for x in k))} [{len(v)} orders]" for k, v in sorted(g_.items(), key=lambda kv: -len(kv[1])))))
    os.makedirs(a.out, exist_ok=True)
    wr(os.path.join(a.out, 'order_audit.tsv'), ['genome', 'local_id', 'orders', 'distinct_groupings', 'groupings'], rows)
    wr(os.path.join(a.out, 'order_audit_summary.tsv'), ['genomes', 'orders_tested', 'orders_possible', 'families', 'families_order_dependent', 'note'],
       [dict(genomes=' '.join(gs), orders_tested=len(orders), orders_possible=math.factorial(len(gs)), families=len(fams), families_order_dependent=len(rows),
             note='a family is order dependent when the set of families sharing its global id differs between orders (founder rule: the founder is the first genome that brought the family)')])
    print(f'order audit: {len(rows)} of {len(fams)} families depend on the order of addition ({len(orders)} orders of {" ".join(gs)}) -> {a.out}')


def cmd_copy_links(a):
    """decision XS3 (sparse copy-level links; 'representative + copy mapping', XS3 discussion item 7): for every edge between two profiled
    units, up to --per-unit sampled copies of each unit with their own phase evidence (strand and rotation against the unit's
    representative, number of equivalent rotations, phase source: sat_profiles_copies_<G>.tsv.gz) next to the unit-level relation and
    shift. The copy-to-copy offset is NOT composed here (it needs the copy sequences: a run-time step); source ids are kept as they are."""
    import gzip
    want = collections.defaultdict(set); E = []
    with open(os.path.join(a.lib, 'edges.tsv'), encoding='utf-8') as fh:
        for e in csv.DictReader(fh, delimiter=TAB):
            if e['edge_type'] == 'same_motif' or (a.between_only and e.get('comparison') == 'within_genome'): continue
            E.append(e); want[e['genome_a']].add(e['id_a']); want[e['genome_b']].add(e['id_b'])
    cp = collections.defaultdict(list)
    for G, ids in want.items():
        p = os.path.join(a.profiles, f'sat_profiles_copies_{G}.tsv.gz')
        if not os.path.exists(p): continue
        with gzip.open(p, 'rt', encoding='utf-8', newline='') as fh:
            for r in csv.DictReader(fh, delimiter=TAB):
                k = (G, r['unit_id'])
                if r['unit_id'] in ids and len(cp[k]) < a.per_unit: cp[k].append(r)
    rows = []
    for e in E:
        for side, o in (('a', 'b'), ('b', 'a')):
            for r in cp.get((e['genome_' + side], e['id_' + side]), []):
                rows.append(dict(genome=e['genome_' + side], unit=e['id_' + side], level=e['level_' + side], set=r['set'], monomer_id=r['monomer_id'], array_id=r['array_id'], chrom=r['chrom'],
                                 copy_bp=r['copy_bp'], copy_strand_vs_own_representative=r['strand_vs_rep'], copy_rotation_bp_vs_own_representative=r['rotation_bp'],
                                 copy_equivalent_rotations=r.get('n_equivalent_rotations', ''), copy_phase_source=r.get('phase_source', ''), partner_genome=e['genome_' + o], partner_unit=e['id_' + o],
                                 relation=e.get('relation', ''), relation_status=e.get('relation_status', ''), edge_type=e['edge_type'], edge_type_collinear=e.get('edge_type_collinear', ''),
                                 unit_strand_observed=e.get('strand_observed', ''), unit_shift_bp_signed=e.get('shift_bp_signed', ''), unit_shortest_offset_fraction=e.get('shortest_offset_fraction', ''),
                                 unit_phase_status=e.get('phase_status', '')))
    cols = list(rows[0]) if rows else ['genome', 'unit', 'monomer_id', 'partner_genome', 'partner_unit']
    wr(os.path.join(a.lib, 'copy_links.tsv'), cols, rows); print(f'copy links: {len(rows)} rows for {len(E)} edges -> {a.lib}/copy_links.tsv')


LCOLS = ['genome', 'species', 'level', 'local_id', 'global_id', 'within_species_evidence', 'within_species_reason', 'cross_species_support', 'cross_species_partner', 'cross_species_relation',
         'other_assembly_support', 'other_assembly_partner', 'combined_interpretation', 'status_before', 'status_after', 'change_reason', 'release']
_SRANK = {'SUPPORTED': 4, 'SUPPORTED_PROVISIONAL': 3, 'UNRESOLVED': 2, 'NOT_TESTED': 1, '': 0}


def cmd_ledger(a):
    """CROSS_SPECIES_EVIDENCE_REASSESSMENT_SPEC (2026-11-28), for the units of this step (families, subfamilies, letters): three status
    fields kept APART, evidence_status vocabulary:
      within_species_evidence   the unit's own status in its genome (sat_profiles_units_<G>.tsv evidence_status; NOT_TESTED when no table)
      cross_species_support     the best relation_status of its between_species edges (other_assembly_support: within_species edges, i.e.
                                another assembly of the same species: not an independent species)
      combined_interpretation   a label, never a status upgrade: status_after = status_before always (a homologue in another species does
                                not make a within-species statement supported); no link found is NOT written as absence (the retrieval
                                has no validated power: NOT_TESTED).
    Append-only: evidence_ledger.tsv gains the rows of this release; earlier rows are never rewritten."""
    lib = a.lib; U = rd(os.path.join(lib, 'units.tsv')); st = json.load(open(os.path.join(lib, 'state.json'))); rel = st['release']
    gid = {(g['genome'], g['level'], g['local_id']): g['global_id'] or g.get('family_state', '') for g in rd(os.path.join(lib, 'global_ids.tsv'))}; W = {}      # no id: the state of the family, never a blank
    for G in dict.fromkeys(u['genome'] for u in U):
        p = os.path.join(a.profiles, f'sat_profiles_units_{G}.tsv') if a.profiles else ''
        for r in (rd(p) if p else []): W[(G, r['level'], r['unit_id'])] = (r['evidence_status'], r.get('status_reason', ''))
    best = {}
    with open(os.path.join(lib, 'edges.tsv'), encoding='utf-8') as fh:
        for e in csv.DictReader(fh, delimiter=TAB):
            c = e.get('comparison', '')
            if c not in ('between_species', 'within_species'): continue
            for s_, o in (('a', 'b'), ('b', 'a')):
                k = (e['genome_' + s_], e['level_' + s_], e['id_' + s_], c); v = (_SRANK.get(e.get('relation_status', ''), 0), float(e['identity'] or 0), f"{e['genome_' + o]}:{e['id_' + o]}", e.get('relation', ''), e.get('relation_status', ''))
                if k not in best or v > best[k]: best[k] = v
    p = os.path.join(lib, 'evidence_ledger.tsv'); old = [r for r in rd(p) if str(r.get('release')) != str(rel)]; rows = []
    for u in U:
        k = (u['genome'], u['level'], u['local_id']); w = W.get(k, ('NOT_TESTED', 'no profile table given' if not a.profiles else 'no profile row')); x = best.get(k + ('between_species',)); o = best.get(k + ('within_species',))
        xs = x[4] if x else 'NOT_TESTED'
        lab = ('homologous_unit_in_other_species' if xs.startswith('SUPPORTED') else 'candidate_homologue_in_other_species' if xs == 'UNRESOLVED' else 'no_cross_species_link_found_power_not_validated')
        rows.append(dict(genome=u['genome'], species=u.get('species') or u['genome'], level=u['level'], local_id=u['local_id'], global_id=gid.get(k, ''), within_species_evidence=w[0], within_species_reason=w[1],
                         cross_species_support=xs, cross_species_partner=x[2] if x else '', cross_species_relation=x[3] if x else '', other_assembly_support=o[4] if o else 'NOT_TESTED', other_assembly_partner=o[2] if o else '',
                         combined_interpretation=lab + (' (' + ('profiled' if w[0].startswith('SUPPORTED') else 'not profiled') + ' in its own genome)'), status_before=w[0], status_after=w[0],
                         change_reason='none: cross-species support is recorded beside the within-species status and never changes it', release=rel))
    wr(p, LCOLS, old + rows); print(f'evidence ledger: {len(rows)} rows of release r{rel:03d} ({len(old)} earlier rows kept) -> {p}')


# =========================================================================== ADDED 2026-11-29 (author addendum): JOINT_REPEAT_CROSSWALK_v1
JCLASSES = ('SATDNA', 'E_MODULE', 'TE', 'GENE_ARRAY')
JPREFIX = dict(SATDNA='SATF', E_MODULE='EMJ', TE='TEJ')
# One rule block PER entity class; no threshold is shared across classes by construction. SATDNA = the [xsp] rules of this library (family cut 75
# = the family cut of the definitions). E_MODULE and TE are PROPOSALS (no decision fixes them): they are settings ([xsp] class_rules), written
# in the README of every build, and the E rule must be confirmed against the E library of lane F1 before use.
CLASS_RULES = dict(E_MODULE=dict(near=(95, 0.90), variant=(85, 0.80), family=(80, 0.80), lineage=(60, 0.50), circular='yes: E units are compared as the satellite units are (strand and rotation free)'),
                   TE=dict(near=(95, 0.90), variant=(90, 0.80), family=(80, 0.80), lineage=(70, 0.50), circular='no start is assumed: the shorter consensus is placed in the doubled longer one; identity >= 80 over >= 80 % of both = the usual 80-80 TE family convention'))
ECOLS_IN = ['entity_class', 'genome', 'original_id', 'rank', 'parent', 'sequence']
XCOLS = ['joint_id', 'entity_class', 'rank', 'species', 'genome', 'assembly', 'source_library', 'source_version', 'original_id', 'alias_parent_relation', 'parent_original_id', 'sequence_md5', 'unit_bp',
         'coordinates', 'match_genome', 'match_original_id', 'match_entity_class', 'relation', 'edge_type', 'identity', 'alignment_bp', 'query_coverage', 'target_coverage', 'orientation', 'detection_status',
         'evidence', 'review_status']


def read_entities(paths):
    """entity tables of the classes this step does not define itself (E modules: lane F1; TE families: the pooled TE library). One row per
    unit: entity_class (E_MODULE | TE), genome, original_id, rank (family | subfamily | letter; a flat catalogue = family), parent (original
    id of the parent unit, '' for a family), sequence; optional species, assembly, source_library, source_version, coordinates, confident_bp."""
    out = []
    for p in paths or []:
        rows = rd(p); miss = [c for c in ECOLS_IN if rows and c not in rows[0]]
        if miss: sys.exit(f'!! entity table {p}: columns missing {miss}')
        for r in rows:
            if r['entity_class'] not in ('E_MODULE', 'TE'): sys.exit(f'!! entity table {p}: entity_class {r["entity_class"]} (E_MODULE or TE; satellite families come from the library)')
            out.append(dict(r, _src=p))
    return out


def cmd_joint(a):
    """JOINT_REPEAT_CROSSWALK_v1 (2026-11-25): one TYPED library and crosswalk of satellite families, E modules and TE families.
      separate classes   every class keeps its own id namespace (SATF... / EMJ... / TEJ...), its own source taxonomy and ITS OWN rule
                         (CLASS_RULES; SATDNA = this library). Within a class the same machinery as the satellite library is used (typed
                         edges, founder rule, no chaining), in a sub-library <out>/class_<CLASS>/.
      never absorbed     a link between two classes (a satellite family similar to a TE or to an E module) is a typed relation
                         sequence_similarity_across_classes in the crosswalk (the mapping table of stage xsp_te_link); it changes no id of
                         either class and no class needs another class to exist: the satellite library is built without any TE label.
      gene arrays        satellite families named in --gene-arrays (genome, family) are entity_class GENE_ARRAY: listed, outside the
                         SATDNA matrix.
      detection status   PRESENT (a member in that genome) | CANDIDATE (only an unresolved / broad link) | NOT_DETECTED_WITHIN_SCOPE (only
                         when --sources says that genome x class was screened WITH documented sensitivity) | UNCERTAIN (screened, sensitivity
                         not documented) | NOT_ASSESSED (no source for that genome x class). An empty annotation is never read as a loss.
    --sources <tsv>: entity_class, genome, path, version, screened (yes/no), sensitivity_documented (yes/no): the expected inputs; each is
    reported FOUND / MISSING in SOURCE_MANIFEST.tsv with its md5.
    Outputs (<out>): JOINT_REPEAT_FAMILY_CROSSWALK.tsv, JOINT_REPEAT_FAMILY_MATRIX.tsv (+ one matrix per class), JOINT_REPEAT_LIBRARY.fa,
    JOINT_REPEAT_ALIAS_PARENT.tsv, SOURCE_MANIFEST.tsv, JOINT_REPEAT_LIBRARY_README.md."""
    global settings
    S = settings(); out = a.out; os.makedirs(out, exist_ok=True); rules = dict(CLASS_RULES); rules.update({k: dict(rules.get(k, {}), **v) for k, v in (S.get('class_rules') or {}).items()})
    garr = {(r['genome'], r['family']) for r in rd(a.gene_arrays)} if a.gene_arrays else set()
    U = {'SATDNA': rd(os.path.join(a.lib, 'units.tsv'))}; GID = {'SATDNA': rd(os.path.join(a.lib, 'global_ids.tsv'))}; EDG = {'SATDNA': os.path.join(a.lib, 'edges.tsv')}
    for g_ in GID['SATDNA']: g_['global_id'] = gid_key(g_)      # decision 13: families without an id stay apart (LOCAL:<genome>:<family>), they are not one row of the matrix
    ents = read_entities(a.entities); meta = {}
    for cls in ('E_MODULE', 'TE'):
        mine = [e for e in ents if e['entity_class'] == cls]
        if not mine: continue
        sub = os.path.join(out, 'class_' + cls); gd = os.path.join(sub, 'genomes'); shutil.rmtree(sub, ignore_errors=True); byg = collections.defaultdict(list)
        for e in mine:
            c, cs, ck = canon_info(e['sequence']); fam = e['original_id']; par = {x['original_id']: x for x in mine if x['genome'] == e['genome']}; p_ = e
            while p_.get('parent') and p_['parent'] in par: p_ = par[p_['parent']]; fam = p_['original_id']
            byg[e['genome']].append(dict(genome=e['genome'], local_id=e['original_id'], level=e.get('rank') or 'family', parent=e.get('parent', ''), family=fam, sequence_type=cls, length_bp=len(c),
                                         confident_bp=e.get('confident_bp', '') or len(c), n_arrays='', representative=e['original_id'], motif='', sequence_md5=hashlib.md5(c.encode()).hexdigest(), sequence=c,
                                         species=e.get('species') or species_of(e['genome']), canon_strand=cs, canon_rotation_bp=ck, representation='source_consensus'))
            meta[(cls, e['genome'], e['original_id'])] = e
        for G, rows in byg.items(): os.makedirs(os.path.join(gd, G), exist_ok=True); wr(os.path.join(gd, G, 'units.tsv'), UCOLS, rows)
        old = settings; R = rules[cls]
        settings = lambda: dict(old(), id_prefix=JPREFIX[cls], id_edge_reading='standard', **{k: tuple(R[k]) for k in ('near', 'variant', 'family', 'lineage')})      # THE RULE OF THIS CLASS, never the satellite rule
        try:
            import contextlib, io
            with contextlib.redirect_stdout(io.StringIO()):
                for G in [g for g in (a.order or sorted(byg)) if g in byg]: cmd_update(argparse.Namespace(lib=os.path.join(sub, 'library'), genomes_dir=gd, add=[G], rebuild_if_changed=False, previous=''))
        finally: settings = old
        U[cls] = rd(os.path.join(sub, 'library', 'units.tsv')); GID[cls] = rd(os.path.join(sub, 'library', 'global_ids.tsv')); EDG[cls] = os.path.join(sub, 'library', 'edges.tsv')
    # ---- sources: FOUND / MISSING, and which genome x class was screened
    src = rd(a.sources) if a.sources else []; scr = {}; man = []
    for r in src:
        ok_ = bool(r.get('path')) and os.path.exists(r['path']); scr[(r['entity_class'], r['genome'])] = (r.get('screened', '') == 'yes' and ok_, r.get('sensitivity_documented', '') == 'yes')
        man.append(dict(entity_class=r['entity_class'], genome=r['genome'], path=r.get('path', ''), version=r.get('version', ''), status='FOUND' if ok_ else 'MISSING',
                        md5=hashlib.md5(open(r['path'], 'rb').read()).hexdigest() if ok_ and os.path.isfile(r['path']) else '', screened=r.get('screened', ''), sensitivity_documented=r.get('sensitivity_documented', '')))
    for cls, rows in U.items():
        for G in dict.fromkeys(u['genome'] for u in rows):
            if (cls, G) not in scr: scr[(cls, G)] = (True, False); man.append(dict(entity_class=cls, genome=G, path=a.lib if cls == 'SATDNA' else 'entity table', version='', status='FOUND', md5='', screened='yes', sensitivity_documented='no (not declared in --sources)'))
    wr(os.path.join(out, 'SOURCE_MANIFEST.tsv'), ['entity_class', 'genome', 'path', 'version', 'status', 'md5', 'screened', 'sensitivity_documented'], man)
    genomes = list(dict.fromkeys([m['genome'] for m in man]))
    # ---- crosswalk (long): one row per source entity, plus one row per typed match
    X = []; fa = []; alias = []; mat = {}
    def klass(cls, u): return 'GENE_ARRAY' if cls == 'SATDNA' and (u['genome'], u['family']) in garr else cls
    for cls, rows in U.items():
        gid = {(g['genome'], g['level'], g['local_id']): g for g in GID[cls]}
        for u in rows:
            g_ = gid.get((u['genome'], u['level'], u['local_id']), {}); m = meta.get((cls, u['genome'], u['local_id']), {}); kc = klass(cls, u)
            jid = (g_.get('global_subfamily_id') if u['level'] == 'subfamily' and g_.get('global_subfamily_id') else g_.get('global_id', ''))
            X.append(dict(joint_id=jid, entity_class=kc, rank=u['level'], species=u.get('species') or u['genome'], genome=u['genome'], assembly=m.get('assembly', ''), source_library=m.get('source_library', '') or ('SatChain definitions' if cls == 'SATDNA' else ''),
                          source_version=m.get('source_version', ''), original_id=u['local_id'], alias_parent_relation='parent_of' if u['parent'] else '', parent_original_id=u['parent'], sequence_md5=u['sequence_md5'], unit_bp=u['length_bp'],
                          coordinates=m.get('coordinates', ''), detection_status='PRESENT', evidence=f"member; id status {g_.get('status', '')}", review_status='accepted member' if g_.get('status') in ('assigned', 'new', 'under family') else 'review: ' + g_.get('status', '')))
            fa.append((f"{jid}|{kc}|{u['genome']}|{u['level']}|{u['local_id']} md5={u['sequence_md5']} bp={u['length_bp']} strand={u.get('canon_strand', '')} rotation={u.get('canon_rotation_bp', '')}", u['sequence']))
            if u['parent']: alias.append(dict(entity_class=kc, genome=u['genome'], from_id=u['parent'], relation='parent_of', to_genome=u['genome'], to_id=u['local_id'], joint_id=jid, evidence='local hierarchy of the source catalogue'))
            if u['level'] == 'family': mat.setdefault((kc, jid), {}).setdefault(u['genome'], ['PRESENT', []])[1].append(u['local_id'])
        if os.path.exists(EDG[cls]):
            fam_gid = {(g['genome'], g['local_id']): g['global_id'] for g in GID[cls] if g['level'] == 'family'}; ucl = {(u['genome'], u['level'], u['local_id']): klass(cls, u) for u in rows}
            with open(EDG[cls], encoding='utf-8') as fh:
                for e in csv.DictReader(fh, delimiter=TAB):
                    kc = ucl.get((e['genome_b'], e['level_b'], e['id_b']), cls); rs = e.get('relation_status', '')
                    X.append(dict(joint_id=gid.get((e['genome_b'], e['level_b'], e['id_b']), {}).get('global_id', ''), entity_class=kc, rank=e['level_b'], species=e.get('species_b', ''), genome=e['genome_b'], original_id=e['id_b'],
                                  alias_parent_relation=e.get('relation', ''), match_genome=e['genome_a'], match_original_id=e['id_a'], match_entity_class=ucl.get((e['genome_a'], e['level_a'], e['id_a']), cls), relation=e.get('relation', ''),
                                  edge_type=e['edge_type'], identity=e['identity'], alignment_bp=round(float(e['coverage_of_shorter'] or 0) * min(int(e['length_a']), int(e['length_b']))), query_coverage=e['coverage_of_shorter'],
                                  target_coverage=e['reciprocal_coverage'], orientation=e.get('strand_observed') or e['strand'], detection_status='PRESENT', evidence=f"{e['method']}; collinear reading {e.get('edge_type_collinear', '')}; {e.get('relation_reason', '')}",
                                  review_status='accepted link' if rs == 'SUPPORTED' else 'candidate: ' + (rs or 'no status'), unit_bp=e['length_b']))
                    alias.append(dict(entity_class=kc, genome=e['genome_a'], from_id=e['id_a'], relation=e.get('relation', '') or 'candidate_related_to', to_genome=e['genome_b'], to_id=e['id_b'],
                                      joint_id='', evidence=f"{e['edge_type']} {e['identity']}; {rs}"))
                    if e['level_a'] == 'family' and e['level_b'] == 'family':      # a link that did not give a shared id = CANDIDATE presence of that joint family in the other genome
                        for (g1, i1), g2 in (((e['genome_a'], e['id_a']), e['genome_b']), ((e['genome_b'], e['id_b']), e['genome_a'])):
                            j1 = fam_gid.get((g1, i1)); c1 = ucl.get((g1, 'family', i1), cls)
                            if j1 and g2 not in mat.get((c1, j1), {}): mat.setdefault((c1, j1), {})[g2] = ['CANDIDATE', []]
        for s_ in rd(os.path.join(os.path.dirname(EDG[cls]), 'successors.tsv')): alias.append(dict(entity_class=cls, genome='', from_id=s_['old_global_id'], relation='succeeded_by', to_genome='', to_id=s_['new_global_id'], joint_id=s_['new_global_id'], evidence=f"{s_['kind']} by {s_['decided_by']}"))
    # ---- typed links BETWEEN classes (the xsp_te_link mapping table): sequence similarity only, never an id
    fams = {cls: [u for u in rows if u['level'] == 'family'] for cls, rows in U.items()}; XL = []
    for ca, cb in (('SATDNA', 'TE'), ('SATDNA', 'E_MODULE'), ('E_MODULE', 'TE')):
        if ca not in fams or cb not in fams: continue
        idx = collections.defaultdict(list); ks = {}
        for i, t in enumerate(fams[cb]):
            ks[i] = kmers(t['sequence'], S['k'])
            for x_ in ks[i]: idx[x_].append(i)
        gb = {(g['genome'], g['local_id']): g['global_id'] for g in GID[cb] if g['level'] == 'family'}; ga = {(g['genome'], g['local_id']): g['global_id'] for g in GID[ca] if g['level'] == 'family'}
        for u in fams[ca]:
            if u['motif']: continue
            q = kmers(u['sequence'], S['k']); hit = collections.Counter(i for x_ in q for i in idx.get(x_, ()))
            for i, n in hit.most_common(S['max_candidates']):
                if n / max(1, min(len(q), len(ks[i]))) < S['min_shared']: continue
                t = fams[cb][i]; a_, b_ = (u, t) if int(u['length_bp']) <= int(t['length_bp']) else (t, u); idt, cov, strand, rot, alen = circ_align(a_['sequence'], b_['sequence'])
                if idt < S['lineage'][0] or cov < S['lineage'][1]: continue
                r = dict(joint_id=ga.get((u['genome'], u['local_id']), ''), entity_class=klass(ca, u), rank='family', species=u.get('species', ''), genome=u['genome'], original_id=u['local_id'], match_genome=t['genome'], match_original_id=t['local_id'],
                         match_entity_class=cb, relation='sequence_similarity_across_classes', edge_type='', identity=round(idt, 2), alignment_bp=alen, query_coverage=round(cov, 3), target_coverage=round(alen / int(b_['length_bp']), 3),
                         orientation=strand, detection_status='PRESENT', unit_bp=u['length_bp'], evidence=f"shorter unit placed in the doubled longer one (edlib); match joint id {gb.get((t['genome'], t['local_id']), '')}; the two ids stay in their own classes",
                         review_status='typed link between classes: a mapping, never a family assignment')
                X.append(r); XL.append(r); alias.append(dict(entity_class=f'{klass(ca, u)}>{cb}', genome=u['genome'], from_id=u['local_id'], relation='sequence_similarity_across_classes', to_genome=t['genome'], to_id=t['local_id'], joint_id='', evidence=f'identity {idt:.1f}'))
    wr(os.path.join(out, 'JOINT_REPEAT_FAMILY_CROSSWALK.tsv'), XCOLS, X); wr(os.path.join(out, 'JOINT_CLASS_LINKS.tsv'), XCOLS, XL)
    wr(os.path.join(out, 'JOINT_REPEAT_ALIAS_PARENT.tsv'), ['entity_class', 'genome', 'from_id', 'relation', 'to_genome', 'to_id', 'joint_id', 'evidence'], alias)
    with open(os.path.join(out, 'JOINT_REPEAT_LIBRARY.fa'), 'w', encoding='utf-8', newline='\n') as fh:
        for h, s_ in fa: fh.write(f'>{h}\n{s_}\n')
    # ---- matrix: one row per joint family, a status per genome; subfamily rows nested under their family (rank, parent_joint_id)
    def status(cls, G, cell):
        if cell: return cell[0]
        s_ = scr.get(('SATDNA' if cls == 'GENE_ARRAY' else cls, G))
        return 'NOT_ASSESSED' if not s_ or not s_[0] else 'NOT_DETECTED_WITHIN_SCOPE' if s_[1] else 'UNCERTAIN'
    M = []
    for (cls, jid), d in sorted(mat.items()):
        r = dict(joint_id=jid, entity_class=cls, rank='family', parent_joint_id='', n_genomes_present=sum(1 for v in d.values() if v[0] == 'PRESENT'))
        for G in genomes: r[G] = status(cls, G, d.get(G)); r[G + '_source_ids'] = ';'.join(d[G][1]) if G in d else ''
        M.append(r)
        src_cls = 'SATDNA' if cls == 'GENE_ARRAY' else cls; subs = collections.defaultdict(dict)
        for g_ in GID[src_cls]:
            if g_['level'] == 'subfamily' and g_['global_id'] == jid: subs[g_.get('global_subfamily_id') or f"{g_['genome']}:{g_['local_id']} (local)"].setdefault(g_['genome'], []).append(g_['local_id'])
        for sid, dd in sorted(subs.items()):
            r2 = dict(joint_id=sid, entity_class=cls, rank='subfamily', parent_joint_id=jid, n_genomes_present=len(dd))
            for G in genomes: r2[G] = 'PRESENT' if G in dd else 'NOT_ASSESSED' if status(cls, G, None) == 'NOT_ASSESSED' else 'UNCERTAIN'; r2[G + '_source_ids'] = ';'.join(dd.get(G, []))
            M.append(r2)
    mcols = ['joint_id', 'entity_class', 'rank', 'parent_joint_id', 'n_genomes_present'] + [G + s_ for G in genomes for s_ in ('', '_source_ids')]
    wr(os.path.join(out, 'JOINT_REPEAT_FAMILY_MATRIX.tsv'), mcols, M)
    for cls in JCLASSES: wr(os.path.join(out, f'JOINT_MATRIX_{cls}.tsv'), mcols, [r for r in M if r['entity_class'] == cls])
    with open(os.path.join(out, 'JOINT_REPEAT_LIBRARY_README.md'), 'w', encoding='utf-8', newline='\n') as fh:
        fh.write(f'# Joint repeat library and crosswalk (JOINT_REPEAT_CROSSWALK_v1), built {datetime.date.today()}\n\nTyped and separate: SATDNA, E_MODULE, TE and GENE_ARRAY keep their own id namespaces and their own rules. '
                 'A link between classes is a mapping (JOINT_CLASS_LINKS.tsv), never a family assignment. Descriptive: no ancestry, gain or loss is read from these tables.\n\n## Rule used per class (identity %, coverage)\n\n'
                 '| class | near_identical | related_variant | family | broad_lineage | note |\n|---|---|---|---|---|---|\n'
                 f"| SATDNA | {S['near']} | {S['variant']} | {S['family']} | {S['lineage']} | the [xsp] rules of the satellite library; family cut 75 = the cut of the per-genome definitions; id reading {S.get('id_edge_reading', 'standard')} |\n")
        for cls in ('E_MODULE', 'TE'): fh.write(f"| {cls} | {tuple(rules[cls]['near'])} | {tuple(rules[cls]['variant'])} | {tuple(rules[cls]['family'])} | {tuple(rules[cls]['lineage'])} | PROPOSAL; {rules[cls]['circular']} |\n")
        fh.write('\nMetric (all classes): identity = 100 x (1 - edit distance / max(shorter length, aligned length)), the shorter unit placed in the doubled longer one, both strands (edlib); coverage = shorter / longer '
                 '(reciprocal) and aligned / shorter. See xsp_metric_definitions.tsv of each library. The hierarchy cuts quoted in older notes (> 95 subfamily, > 80 family, > 40 superfamily) are NOT what the satellite code uses: '
                 'its family cut is 75 on this metric, and no superfamily level exists in the code.\n\n## Detection status\n\nPRESENT = a member in that genome; CANDIDATE = only a link that gave no shared id; NOT_DETECTED_WITHIN_SCOPE = screened '
                 'with documented sensitivity (SOURCE_MANIFEST.tsv) and nothing found; UNCERTAIN = screened, sensitivity not documented; NOT_ASSESSED = no source for that genome and class.\n\n## Sources\n\n')
        for m in man: fh.write(f"- {m['entity_class']} {m['genome']}: {m['status']} {m['path']} {m['md5']}\n")
        fh.write(f"\n## Counts\n\n{dict(collections.Counter(r['entity_class'] + ' ' + r['rank'] for r in M))}; links between classes: {len(XL)}; gene-array families kept apart: {len({k for k in mat if k[0] == 'GENE_ARRAY'})}\n")
    print(f'joint crosswalk: {len(X)} rows, {len(M)} matrix rows, {len(XL)} links between classes -> {out}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('export'); p.add_argument('--genome', required=True); p.add_argument('--defs', required=True); p.add_argument('--dest', required=True)
    p.add_argument('--species', default='', help='species label (default: genomes config)'); p.add_argument('--consensus', default='', help='sat_profiles_consensus_<G>.fa: also writes units_consensus.tsv')
    p = sub.add_parser('update'); p.add_argument('--lib', required=True); p.add_argument('--genomes-dir', required=True); p.add_argument('--add', nargs='*'); p.add_argument('--rebuild-if-changed', action='store_true')
    p.add_argument('--id-reading', default='', help='decision13 = provisional states and ids (xsp_classify.py); empty or none = id_edge_reading alone')
    p.add_argument('--previous', default='', help='an older library folder: writes the successor map old global id -> new global id (members matched by sequence)')
    p = sub.add_parser('reconcile'); p.add_argument('--lib', required=True); p.add_argument('--merge', nargs='+'); p.add_argument('--split'); p.add_argument('--members')
    p.add_argument('--by'); p.add_argument('--note')
    p = sub.add_parser('status'); p.add_argument('--lib', required=True)
    p = sub.add_parser('validate'); p.add_argument('--lib', required=True)     # ADDED 2026-11-27: xsp_method_validation.tsv alone
    p.add_argument('--heldout', nargs='*', help='sat_profiles_heldout_<G>.tsv.gz files: held-out copy-level controls (XS6)'); p.add_argument('--per-family', type=int, default=4)
    p = sub.add_parser('successor-map'); p.add_argument('--old', required=True); p.add_argument('--lib', required=True); p.add_argument('--out', default='')
    p = sub.add_parser('consensus'); p.add_argument('--lib', required=True); p.add_argument('--genomes-dir', required=True)
    p.add_argument('--fasta', nargs='*', help='G=<sat_profiles_consensus_G.fa> per genome: writes <genomes-dir>/G/units_consensus.tsv first (else the tables written by export --consensus are read)')
    p = sub.add_parser('retrieval-benchmark'); p.add_argument('--out', required=True); p.add_argument('--reps', type=int, default=20)
    p = sub.add_parser('order-audit'); p.add_argument('--genomes-dir', required=True); p.add_argument('--work', required=True); p.add_argument('--out', required=True)
    p.add_argument('--id-reading', default='', help='the reading whose ids are audited (as in update)')
    p.add_argument('--genomes', nargs='*'); p.add_argument('--max-orders', type=int, default=24); p.add_argument('--keep', action='store_true')
    p = sub.add_parser('copy-links'); p.add_argument('--lib', required=True); p.add_argument('--profiles', required=True); p.add_argument('--per-unit', type=int, default=5); p.add_argument('--between-only', action='store_true')
    p = sub.add_parser('ledger'); p.add_argument('--lib', required=True); p.add_argument('--profiles', default='')
    p = sub.add_parser('joint'); p.add_argument('--lib', required=True); p.add_argument('--out', required=True); p.add_argument('--entities', nargs='*', help='E-module and TE unit tables (see read_entities)')
    p.add_argument('--sources', default='', help='expected inputs per genome and class (FOUND / MISSING; screened; sensitivity documented)'); p.add_argument('--gene-arrays', default='', help='tsv genome, family: satellite families that are gene arrays')
    p.add_argument('--order', nargs='*', help='order of addition of the genomes in the E and TE sub-libraries (default: sorted)')
    a = ap.parse_args()
    {'export': cmd_export, 'update': cmd_update, 'reconcile': cmd_reconcile, 'status': cmd_status, 'validate': cmd_validate, 'successor-map': cmd_successor_map, 'consensus': cmd_consensus,
     'retrieval-benchmark': cmd_retrieval, 'order-audit': cmd_order_audit, 'copy-links': cmd_copy_links, 'ledger': cmd_ledger, 'joint': cmd_joint}[a.cmd](a)


if __name__ == '__main__':
    main()
