# v5.0 (2026-11-25): e_compound_scan.py = compound_scan_v4.py with the regions taken from the fork table (small_repeat_seeds.tsv) instead of catalogue family names;
# v5.0 (2026-11-25): one genome per call; paths from config. The scanner itself (everything before the per-genome loop) is unchanged. usage: e_compound_scan.py <genome>
# v5.0 (2026-11-25): environment: SATCHAIN_E_SEEDS (default <run>/fork/<G>/small_repeat_seeds.tsv), SATCHAIN_E_OUT (default <run>/epath/compounds),
# v5.0 (2026-11-25): SATCHAIN_E_MOTIF_MAX_BP (settings e_motif_max_bp): largest primitive motif scanned; larger motifs are listed in <G>_seeds_not_scanned.tsv, never dropped silently.
# v5.0 layers (2026-11-26, docs/SPEC_fork_evidence_layers_v5.0.md): seeds = <run>/fork/<G>/e_seeds.tsv (e_seed_tracts.py: every short-motif tract, also inside large arrays);
# v5.0 layers: when that file is absent the scan STOPS (author 2026-11-26: the E way reads everything, so no fall-back to small_repeat_seeds.tsv; that file is read only when
# v5.0 layers: SATCHAIN_E_SEEDS names it, with a WARNING). <G>_seeds_not_scanned.tsv now has ONE ROW PER SEED with its reason.
# v5.0 layers: test restriction: e_compound_scan.py <genome> [--chrom C ...] [--region chrom:start-end ...]; seeds outside it are listed as not scanned. Motif limit: setting e_motif_max_bp,
# v5.0 layers: else sizerule.micro_motif_max() of the active size rule (no literal).
# v5.0 layers round 3 (2026-11-26; THIS CHANGES STATISTICS): (1) MODULE GUARD, constant MODULE_GUARD_MIN_TRACT_TO_BREAK (see build_blocks): a recurring long break is a module
# v5.0 layers round 3: boundary only when the module it closes is mostly motif; rejected breaks -> <G>_long_breaks_rejected.tsv; new control NEG- synthetic monomer arrays in
# v5.0 layers round 3: <G>_controls.tsv (six columns appended). (2) the random stream restarts for every motif (seed = genome + motif), so thresholds and P values of one motif
# v5.0 layers round 3: no longer depend on the seeds of another. (3) a region end is clipped to the chromosome length.
# v5.0 checkpoint (2026-11-27): progressive saving per motif (code/checkpoint.py; <OUT>/_checkpoint/scan_<G>.jsonl); a restart skips finished motifs;
# v5.0 checkpoint: same draws and same bytes as before (proof: D:/satchain_v5.0_tests_2026-11-25/e_checkpoint_equiv/EQUIVALENCE_2026-11-27.txt; tests/test_layers.py T10b). --fresh = ignore the checkpoint.
# v5.0 closure (2026-11-29; decisions EW1, EW4, EW5 and the author's rule on permutations):
# v5.0 closure (follow-up 2026-11-29): EW1  the separately controlled 7-9 bp extension: sizerule.e_motif_ext_max() (settings e_motif_ext_max_bp, 0 = off), tables <G>_ext79_<table>.tsv; see the block 'EW1 follow-up' in the genome loop.
# v5.0 closure: EW1  the motif limit is sizerule.e_motif_max() (one knob with the seed stage and gate gseeds; same value as before: SATCHAIN_E_MOTIF_MAX_BP > settings e_motif_max_bp > size rule).
# v5.0 closure: EW4  the module guard is UNCHANGED (left module, cut 1.0). ADDED columns in <G>_module_boundaries.tsv and <G>_long_breaks_rejected.tsv: the tract bp and the ratio of the module on the
# v5.0 closure:      RIGHT of the break, three two-sided rules as comparison flags (never read by build_blocks), bridge_status. Added control columns in <G>_controls.tsv.
# v5.0 closure: EW5  junction_candidate_id = <G>_J_<motif>_<sha1 of the junction sequence, strand-free>[:10]: a stable id beside the ordinal junction_group (kept). Both tables carry it.
# v5.0 closure: PERMUTATIONS (THIS CHANGES STATISTICS): the order and variant tests draw at most N_CAP = 499 shuffles; a P the draws cannot resolve is read from an exponential tail fitted to the largest
# v5.0 closure:      null values (code/mc_tail.py tail_p, the module rec_common.py uses). Before: up to 10,000 (joint order) and 5,000 (per-element order, variant) draws. SATCHAIN_E_DRAWS=exhaustive gives the old
# v5.0 closure:      schedules. New columns P_*_how at the end of <G>_tests.tsv. The calibrated cuts are recomputed by c4_calibrate.py with the same schedule, so they follow.
"""compound_scan_v4.py (2026-11-21 v4; copy of compound_scan_v3.py with one fix, see 'v4 change' at the end of this docstring; v3 text kept).
compound_scan_v3.py (2026-11-20 v3; copy of compound_scan.py with two fixes, see 'v3 changes' below). Genome-wide version of
sequence_interruptions.py + compound_elements.py + element_collinearity.py + element_variants.py, for ANY simple-sequence motif (motif)n.
Prototype for the satDNA definition work (author decisions 2026-11-20):
 COMPOUND = a (motif)n region broken again and again by the same short sequence (ELEMENT). Compounds of one (motif)n are classified by
 their elements; elements are compared by the POSITIONS of their differences (short sequences: positions, not percent).
Steps (per genome, per primitive motif):
 0. Regions: v4.9 runs of record of simple-sequence families (family name contains Micro or LowC; motif from the name, reduced to its
    primitive unit and canonical form: ACAC -> AC; GT = AC on the other strand), merged within 2 kb, padded by 500 bp.
 1. Tracts: base i is in a tract when s[i] == s[i+p] and s[i:i+p] is a rotation of the motif (+) or of its reverse complement (-);
    tracts >= max(12, 4p) bp. Gaps between tracts: <= max(4, p+1) bp = point change; up to 40 bp = short interruption; longer = block end,
    EXCEPT recurring long breaks (v3 fix 1): MODULE BOUNDARIES inside one block.
    Interruptions are stored in the motif's + reading (reverse-complemented when the flanking tracts are on the - strand).
 2. Elements (per motif, whole genome): greedy centroid clustering (>= 80 % global identity over the longer sequence, k-mer prefilter),
    clusters with consensuses >= 80 % alike merged, then NESTED merge (shorter consensus inside a longer one, >= 90 % of the shorter,
    length ratio >= 0.5). Element = >= 3 copies; status 'element' = above chance (genome-wide copies > chance threshold of shuffled
    interruptions, or copies in one block > the block threshold of shuffled interruptions kept in their blocks; per length bin).
 3. Variant fingerprints: reference = 6 bp of motif + longest consensus + 6 bp of motif; each copy +- 15 bp aligned (edlib HW); a variant
    = (reference column, base). Element divergence = variants on the element columns / element length (flank columns reported apart).
 4. Compounds = blocks with >= 2 copies of one element above chance; type = those elements with >= 2 copies.
 5. Tests for compounds with >= MINTOK element tokens (consecutive copies of one element collapsed into a token):
    order: string cut before an anchor element (best of all elements with >= 3 tokens) into module copies; mean pairwise token-alignment
    score per token; NEG- same tokens shuffled; variant order: for the most common element, pairs of copies in different module
    copies at the same slot sharing a variant; NEG- slots shuffled within module copies. Module copies = the junction-defined modules
    (fix 1) when the block has >= 2 of them, otherwise cut before the anchor (v3: blocks with junction modules get the variant test even
    when they have fewer than MINTOK tokens).
 Controls on element calling: NEG- random genome pieces outside the blocks with the lengths of the interruptions (same clustering);
 POS- synthetic 25-bp elements, 60 copies at 2 % and 60 at 15 % substitutions, clustered with the real interruptions of the motif.

v3 changes (2026-11-20, two known problems of compounds_v2):
 FIX 1 module boundaries. A long break (LONG < n <= MAXJ bp of non-motif sequence between two tracts) does NOT end the block when its
    sequence recurs locally: another long break of the same region, within WIN bp, holds the same stretch (the shorter found in the
    longer at >= JID % identity, either orientation, length ratio >= JLR; breaks are >= 41 bp, so >= 40 bp are compared). Breaks that
    are themselves simple sequence (periodicity >= SIMPLE: share of q[i] == q[i+p], best p <= 12) are not candidates. Recurring
    breaks are grouped (single linkage) and recorded as module boundaries (<G>_module_boundaries.tsv); the block runs on across them.
    Non-recurring breaks and breaks > MAXJ bp still end the block, so ordinary genome sequence is not bridged.
    Controls: NEG- the same rule with each candidate break's bases shuffled in place; NEG- random genome windows of the region's length
    with breaks taken at the same offsets (keeps local proximity, so local duplications of ordinary genome would show up);
    POS- synthetic array, 6 (motif)n modules joined by a planted 50-bp junction (2 % substitutions per copy) must become one block with
    5 boundaries; NEG- synthetic, the same with 6 unrelated 50-bp junctions, must stay 6 blocks.
 FIX 2 rare elements tested jointly. Candidate elements of a block = ALL clusters (>= 2 copies genome-wide, nested merge included) with
    >= 2 copies inside that block, whether or not they pass the genome-wide chance threshold. Joint order test = the anchor-cut
    collinearity of the token string of all candidates together, the anchor search repeated on every shuffle (NEG- same tokens in
    shuffled order); sequential Monte-Carlo P (Besag-Clifford: 200 shuffles, then up to NMAXJ, stopping after HSTOP shuffles reach the
    observed score, at most NMAXJ), so BH q-values over all joint tests are possible. Each candidate's genome-wide status is kept in
    its own column. Joint variant-position test: the most common candidate, modules = junction modules or the joint anchor cut, same
    slot-pair statistic and NEG- as step 5.
    Circularity check: the same pipeline (clustering with 2-copy clusters, candidate rule, joint test) on the real interruptions with
    their bases shuffled in place (block positions kept); the share of those blocks passing is reported in <G>_controls.tsv.
    POS- synthetic token string (8-element module copied 4 times, 25 % losses, 30 % copy-number changes).
Outputs extras/compounds_v3/<G>_{regions,interruptions,elements,element_copies,compounds,tests,controls,module_boundaries}.tsv.
v4 change (2026-11-21, v3 caveat 'a merged cluster keeps the FIRST cluster's reference'):
 REFERENCE OF A MERGED CLUSTER. Each cluster keeps its member clusters (the greedy-centroid clusters it was built from). In the
    consensus merge the reference of a merged cluster = the consensus of its LARGEST member cluster (most copies; ties: earlier
    cluster), computed on that member's own copies; the merge test is repeated with the updated references until nothing merges.
    The nested merge (shorter reference inside a longer one, >= 90 % of the shorter, length ratio >= 0.5) is then recalculated on
    these references; a nested family keeps the longer (full-length) reference. v3 built the consensus of all merged copies around
    the first cluster's centroid, so a merged cluster could end with a short or long reference that then blocked the nested merge.
 New tables: <G>_element_members.tsv (per element: member clusters, copies, their own consensus, role = reference / consensus merge /
    nested, offset and identity of a nested member in the reference) and <G>_cluster_members.tsv (every interruption in a cluster of
    >= 2 copies with its v4 element and member cluster; used for the v3 -> v4 ID map, code/c4_idmap.py).
Outputs extras/compounds_v4/<G>_*.tsv (same tables as v3 + the two above).
usage: compound_scan_v4.py [Gar|Mac|both|test]   (no other arguments; paths auto-resolved; test = Mac_SAT01513 span only, written to
extras/compounds_v4/test_Mac_SAT01513; validate with c4_validate.py)"""
import sys, os, csv, re, math, random, collections, time, hashlib
import numpy as np, edlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from satutils import io, seq as sq
import sc5
MODE = sys.argv[1] if len(sys.argv) > 1 else 'both'; TEST = MODE in ('test', 'functions'); TEST_ARRAY = 'functions_only'
OUT = os.environ.get('SATCHAIN_E_OUT') or f'{sc5.run_root()}/epath/compounds'; TAB = chr(9)
if not TEST: os.makedirs(OUT, exist_ok=True)
GEN = [] if TEST else sc5.genomes() if MODE == 'both' else [MODE]
MERGE, PAD, LONG, MATCH, NEST, MINCOPY, MINTOK, NSHUF, FL = 2000, 500, 40, 80.0, 90.0, 3, 12, 200, 15
NPOOL, NREP, LBINS = 4000, 3, (5, 9, 13, 21, 41)   # chance threshold (2026-11-20 c): largest cluster the whole clustering makes on shuffled interruptions (NREP replicates of up to NPOOL, scaled), per reference-length bin
MAXJ, JID, JLR, WIN, SIMPLE = 200, 90.0, 0.8, 5000, 0.70   # v3 fix 1: module boundary = long break <= MAXJ bp, not simple sequence (periodicity < SIMPLE), recurring within WIN bp at >= JID % (length ratio >= JLR)
# PROPOSAL (not approved; round F1c 2026-11-29, review finding SAT.EW1.I011): MAXJ = 200 bp is a cap of the SEARCH for recurring junctions, kept from v3 (the sweep of
# c4_sweep.py varies it); it is not a biological maximum of an interruption (decision EW1 section 3: no maximum inferred from motif / tract / monomer lengths; an
# unsupported long segment keeps its sequence and coordinates and is UNRESOLVED). The block rule is UNCHANGED: a break longer than MAXJ is never tested as a module
# boundary and ends the block. What is new: every such break between two tracts of one scanned region is LISTED in <G>_long_breaks_over_cap.tsv (coordinates,
# length, the two flanking blocks, both tract-to-break ratios, sequence; bridge_status UNRESOLVED), so it is no longer dropped without a row. Not listed there:
# breaks of LONG < n <= MAXJ bp that do not recur or are simple sequence (counted per motif in <G>_controls.tsv, as before).
NMAXJ, HSTOP = 10000, 20                            # v3 fix 2: sequential Monte-Carlo P for the joint order test
rng = random.Random(20261120)   # v5.0: one genome per call, so every genome starts from this seed (v4 mode 'both' shared one generator: review G5 no. 8)


def primitive(m):
    for p in range(1, len(m) + 1):
        if len(m) % p == 0 and m[:p] * (len(m) // p) == m: return m[:p]


def canonical(m):
    r = sq.rc(m); return min([m[i:] + m[:i] for i in range(len(m))] + [r[i:] + r[:i] for i in range(len(r))])


def gid(a, b):
    if not a or not b or min(len(a), len(b)) / max(len(a), len(b)) < MATCH / 100: return 0.0
    return 100 * (1 - edlib.align(a, b, mode='NW')['editDistance'] / max(len(a), len(b)))


def consensus(cent, members):
    votes = [collections.Counter() for _ in cent]
    for q in members:
        cg = edlib.align(q, cent, mode='NW', task='path')['cigar']; i = j = 0
        for n, op in re.findall(r'(\d+)([=XID])', cg):
            n = int(n)
            if op in '=X':
                for _ in range(n): votes[j][q[i]] += 1; i += 1; j += 1
            elif op == 'I': i += n
            else:
                for _ in range(n): votes[j]['-'] += 1; j += 1
    return ''.join(v.most_common(1)[0][0] for v in votes).replace('-', '') or cent


def cluster(seqs, minc=MINCOPY):
    """greedy centroid clustering with a k-mer prefilter, consensus merge, nested merge; returns list of (reference, [indices], {index: called_as}, [member info])
    (v4: reference of a merged cluster = consensus of its largest member cluster)
    with >= minc copies (v3: minc=2 for the main clustering so that rare clusters can be joint-test candidates)"""
    cnt = collections.Counter(seqs); order = sorted(range(len(seqs)), key=lambda i: (-cnt[seqs[i]], -len(seqs[i]), seqs[i]))
    cents = []; kidx = collections.defaultdict(set); K = 5
    for i in order:
        q = seqs[i]; cand = set()
        for a in range(len(q) - K + 1): cand |= kidx.get(q[a:a + K], set())
        for c in sorted(cand):
            if gid(q, cents[c][0]) >= MATCH: cents[c][1].append(i); break
        else:
            cents.append([q, [i]])
            for a in range(len(q) - K + 1): kidx[q[a:a + K]].add(len(cents) - 1)
    cl = [c for c in cents if len(c[1]) >= 2]
    # v4: a merged cluster keeps its member clusters; reference = consensus of the LARGEST member cluster (its own copies)
    subcons = [consensus(c, [seqs[i] for i in idx]) for c, idx in cl]
    subs = [[k] for k in range(len(cl))]
    ref_of = lambda sl: subcons[max(sl, key=lambda k: (len(cl[k][1]), -k))]
    cons = [ref_of(sl) for sl in subs]
    changed = True
    while changed:                                                      # consensus merge
        changed = False
        for i in range(len(subs)):
            for j in range(i + 1, len(subs)):
                if subs[i] and subs[j] and gid(cons[i], cons[j]) >= MATCH:
                    subs[i] += subs[j]; subs[j] = []; cons[i] = ref_of(subs[i]); changed = True
        keep = [k for k in range(len(subs)) if subs[k]]; subs = [subs[k] for k in keep]; cons = [cons[k] for k in keep]
    # family = [reference, members, {index: member cluster}, member info]; member info role: 'reference' / 'consensus merge' / 'nested'
    fams = []
    for sl, ref in zip(subs, cons):
        big = max(sl, key=lambda k: (len(cl[k][1]), -k)); mem = [i for k in sl for i in cl[k][1]]
        info = [dict(sub=k, n=len(cl[k][1]), cons=subcons[k], core=ref, role='consensus merge' if k != big else 'largest', offset='', ident='') for k in sl]
        fams.append([ref, mem, {i: f'c{k}' for k in sl for i in cl[k][1]}, info, ref])     # [4] = core = consensus of the largest member cluster

    def family_ref(f):
        """v4 reference: the consensus of the largest member cluster (core); replaced by the longest nested member consensus that
        contains the core (>= NEST %) and has >= max(MINCOPY, 25 % of the largest member's copies) copies (full-length reference)"""
        top = max(f[3], key=lambda d: (d['n'], -d['sub'])); core = top['cons']; best = core
        for d in f[3]:
            if True:
                c = d['cons']
                if len(c) > len(best) and d['n'] >= max(MINCOPY, 0.25 * top['n']) and 100 * (1 - edlib.align(core, c, mode='HW')['editDistance'] / len(core)) >= NEST: best = c
        return core, best
    changed = set(range(len(fams))); first = True
    while changed:                                                     # nested merge on the references, repeated while references change
        order = sorted(range(len(fams)), key=lambda k: -len(fams[k][0])); new = set()
        for ia, a in enumerate(order):
            for b in order[ia + 1:]:
                if not (first or a in changed or b in changed or a in new): continue
                sh, lo = fams[b][4], fams[a][0]                        # the shorter family's core inside the longer family's reference
                if not fams[b][1] or not fams[a][1] or len(sh) / len(lo) < 0.5 or len(sh) > len(lo) or b == a: continue
                al = edlib.align(sh, lo, mode='HW', task='locations')
                if 100 * (1 - al['editDistance'] / len(sh)) >= NEST:
                    fams[a][1] += fams[b][1]; fams[a][2].update(fams[b][2]); fams[b][1] = []
                    for d in fams[b][3]: fams[a][3].append(dict(d, role='nested', offset=al['locations'][0][0], ident=round(100 * (1 - al['editDistance'] / len(sh)), 1)))
                    fams[a][4], fams[a][0] = family_ref(fams[a]); new.add(a)
        changed = new; first = False
    for f in fams:                                                     # roles relative to the final reference
        top = max(f[3], key=lambda d: (d['n'], -d['sub'])) if f[3] else None; refd = next((d for d in f[3] if d['cons'] == f[0]), None)
        for d in f[3]:
            how = {'largest': 'own', 'consensus merge': 'consensus merge', 'nested': 'nested'}[d['role']]
            tags = (['reference'] if d is refd else []) + (['largest member (core)'] if d is top else []) + ([how] if how != 'own' or not (d is refd or d is top) else [])
            d['role'] = ' + '.join(tags)
    fams = [f[:4] for f in fams if len(f[1]) >= minc]
    return sorted(fams, key=lambda f: -len(f[1]))


def columns(R, win):
    a = edlib.align(R, win, mode='HW', task='path'); j = a['locations'][0][0]; out = []
    for n, op in re.findall(r'(\d+)([=XID])', a['cigar']):
        n = int(n)
        if op in '=X':
            for _ in range(n): out.append(win[j]); j += 1
        elif op == 'I': out.extend('-' * n)
        else: j += n
    return out


def nw(a, b, MA=2, MI=-2, GP=-1):
    """global token alignment score (v3: plain lists, same values as the numpy version, ~5x faster)"""
    m = len(b); prev = [j * GP for j in range(m + 1)]
    for i in range(1, len(a) + 1):
        cur = [i * GP] + [0] * m; ai = a[i - 1]
        for j in range(1, m + 1):
            d = prev[j - 1] + (MA if ai == b[j - 1] else MI); u = prev[j] + GP; l = cur[j - 1] + GP
            cur[j] = d if d >= u and d >= l else (u if u >= l else l)
        prev = cur
    return prev[m]


def collinearity(x):
    best = (-1e9, None, None)
    for anc, k in collections.Counter(x).items():
        if k < 3: continue
        idx = [i for i, e in enumerate(x) if e == anc]; parts = list(zip(idx, idx[1:] + [len(x)]))
        sc = [nw(x[a:b], x[c:d]) / ((b - a + d - c) / 2) for i, (a, b) in enumerate(parts) for (c, d) in parts[i + 1:]]
        if sc and np.mean(sc) > best[0]: best = (float(np.mean(sc)), anc, idx)
    return best


def slot_pairs(mods, slots, vars_):
    car = collections.defaultdict(list)
    for m, s, v in zip(mods, slots, vars_):
        for x in v: car[x].append((m, s))
    return sum(1 for cs in car.values() for i in range(len(cs)) for j in range(i + 1, len(cs)) if cs[i][0] != cs[j][0] and cs[i][1] == cs[j][1])


def shuffle_within(mods, slots):
    by = collections.defaultdict(list)
    for k, m in enumerate(mods): by[m].append(k)
    out = list(slots)
    for ks in by.values():
        s = [slots[k] for k in ks]; rng.shuffle(s)
        for k, v in zip(ks, s): out[k] = v
    return out


def shuffled(seqs): return [''.join(rng.sample(q, len(q))) for q in seqs]


def bh(ps):
    """Benjamini-Hochberg q-values (NaN kept)"""
    idx = [i for i, p in enumerate(ps) if p == p]; q = [float('nan')] * len(ps); m = len(idx); prev = 1.0
    for r, i in enumerate(sorted(idx, key=lambda i: -ps[i])):
        k = m - r; prev = min(prev, ps[i] * m / k); q[i] = prev
    return q


def lbin(n): return max(i for i, e in enumerate(LBINS) if n >= e) if n >= LBINS[0] else 0


def block_thresholds(ints, reps=2):
    """per length bin: the most copies one cluster puts into a single block when every interruption keeps its block but has its bases
    shuffled (full size, no scaling); max over reps. A real element of a compound is concentrated in blocks; chance clusters are not."""
    thr = {b: MINCOPY - 1 for b in range(len(LBINS))}
    for _ in range(reps):
        sh = shuffled([r['seq'] for r in ints])
        for f in cluster(sh):
            m = max(collections.Counter(ints[i]['bid'] for i in f[1]).values()); b = lbin(len(f[0])); thr[b] = max(thr[b], m)
    return thr


# ---- v5.0 closure (2026-11-29, author: the permutations of a run take minutes; no schedule above 499 draws without a stated reason).
# DRAWS_MODE 'capped' (default): at most N_CAP draws per test; a P with fewer than HSTOP null values at or above the observed one is read from
# an exponential tail of the largest null values when a fit is possible (tail_p), else it stays the empirical P (floor 1 / (N_CAP + 1) = 0.002).
# 'exhaustive' (SATCHAIN_E_DRAWS=exhaustive) = the schedules of the code before (NMAXJ = 10,000 sequential draws, 5,000 adaptive draws): the way back.
# The calibrated raw-P cuts of c4_calib_summary.py lie at 0.015-0.03 (v4.9 / v5.0 test tree), far above the floor of 499 draws.
DRAWS_MODE = os.environ.get('SATCHAIN_E_DRAWS', 'capped'); N_CAP = 499
if DRAWS_MODE not in ('capped', 'exhaustive'): sys.exit(f'SATCHAIN_E_DRAWS = {DRAWS_MODE}: capped or exhaustive')
import mc_tail                                   # the ONE copy of the tail approximation (side-effect free; rec_common.py reads the same module). Before 2026-11-29 evening a copy stood here.
TAIL_EXC = mc_tail.TAIL_EXC
P_INFO = {}      # how the last P of adaptive_P / seq_P was read: dict(emp = empirical P, how = empirical | exp_tail(n_exc=50) | empirical_unresolved, draws)


def tail_p(obs, vals):
    """P(null >= obs) from the tail of the null values (mc_tail.tail_p on all draws), or None when no fit is possible (too few draws, a
    discrete or degenerate tail, a tail heavier than an exponential, obs below the tail threshold)"""
    r = mc_tail.tail_p(obs, vals, len(vals))
    return None if r is None else r[0]


def _read_P(stat, vals, ge, h=HSTOP):
    """P of a finished schedule in capped mode: empirical when resolved (>= h null values at or above the observed), else the tail when it fits"""
    pe = (1 + ge) / (len(vals) + 1); P = pe; how = 'empirical'
    if ge < h:
        tp = tail_p(stat, vals)
        if tp is not None: P, how = min(pe, tp), f'exp_tail(n_exc={TAIL_EXC})'
        else: how = 'empirical_unresolved'
    P_INFO.clear(); P_INFO.update(emp=pe, how=how, draws=len(vals))
    return P


def adaptive_P(stat, draw, n0=NSHUF, nmax=5000):
    """empirical P with more draws when it is small (P <= 0.02 after n0 -> up to nmax), so that multiple-testing correction is possible.
    Capped mode (default since 2026-11-29): up to N_CAP draws, then the tail (see DRAWS_MODE)."""
    null = [draw() for _ in range(n0)]
    if DRAWS_MODE == 'capped':
        if (1 + sum(v >= stat for v in null)) / (len(null) + 1) <= 0.02: null += [draw() for _ in range(max(0, N_CAP - n0))]
        return _read_P(stat, null, sum(v >= stat for v in null)), float(np.median(null))
    if (1 + sum(v >= stat for v in null)) / (len(null) + 1) <= 0.02: null += [draw() for _ in range(nmax - n0)]
    P_INFO.clear(); P_INFO.update(emp=(1 + sum(v >= stat for v in null)) / (len(null) + 1), how='empirical', draws=len(null))
    return (1 + sum(v >= stat for v in null)) / (len(null) + 1), float(np.median(null))


def seq_P(stat, draw, n0=NSHUF, nmax=NMAXJ, h=HSTOP):
    """v3: sequential Monte-Carlo P (Besag & Clifford 1991): draw until h null scores >= stat (P = h / draws) or nmax draws
    (P = (1 + hits) / (draws + 1), resolution 1/nmax for BH); at least h draws. Returns P, null median, draws. (n0 kept for the signature.)
    Capped mode (default since 2026-11-29): nmax = N_CAP; a P not resolved at the cap is read from the tail (see DRAWS_MODE)."""
    if DRAWS_MODE == 'capped': nmax = min(nmax, N_CAP)
    vals = []; ge = 0
    while len(vals) < nmax:
        v = draw(); vals.append(v); ge += v >= stat
        if ge >= h:
            P_INFO.clear(); P_INFO.update(emp=ge / len(vals), how='empirical', draws=len(vals)); return ge / len(vals), float(np.median(vals)), len(vals)
    if DRAWS_MODE == 'capped': return _read_P(stat, vals, ge, h), float(np.median(vals)), len(vals)
    P_INFO.clear(); P_INFO.update(emp=(1 + ge) / (len(vals) + 1), how='empirical', draws=len(vals))
    return (1 + ge) / (len(vals) + 1), float(np.median(vals)), len(vals)


def chance_thresholds(seqs, n_real):
    """per length bin: the largest copy count a cluster reaches when the same interruptions have their bases shuffled (composition kept,
    order removed), scaled to the real number of interruptions; max over NREP replicates (empirical null of the whole clustering)"""
    thr = {}
    for _ in range(NREP):
        smp = shuffled(rng.sample(seqs, min(NPOOL, len(seqs)))); sc = n_real / len(smp)
        for b in range(len(LBINS)): thr[b] = max(thr.get(b, 0), (MINCOPY - 1) * sc)
        for f in cluster(smp): thr[lbin(len(f[0]))] = max(thr[lbin(len(f[0]))], len(f[1]) * sc)
    return thr


def mutate(s, r): return ''.join(rng.choice('ACGT'.replace(c, '')) if rng.random() < r else c for c in s)


def rand_seq(n): return ''.join(rng.choice('ACGT') for _ in range(n))


# ---- v3 fix 1: tracts, recurring long breaks, blocks ----
def tracts_of(s, p, rots, rrots, mintract):
    L = len(s); st = np.zeros(L, np.int8)
    for i in range(L - p):
        if s[i] == s[i + p]:
            w = s[i:i + p]
            if w in rots: st[i] = 1
            elif w in rrots: st[i] = -1
    tr = []; i = 0
    while i < L:
        if st[i] == 0: i += 1; continue
        j = i
        while j < L and st[j] == st[i]: j += 1
        e = min(L, j + p)
        if e - i >= mintract:
            if tr and i <= tr[-1][1] and tr[-1][2] == st[i]: tr[-1][1] = max(tr[-1][1], e)
            else: tr.append([i, e, int(st[i])])
        i = j
    return tr


def periodicity(q):
    """highest share of positions with q[i] == q[i+p], p = 1..12 (a simple-sequence stretch is close to 1; the Mac_SAT01513 junction 0.56)"""
    return max(sum(q[i] == q[i + p] for i in range(len(q) - p)) / (len(q) - p) for p in range(1, 13))


def long_breaks(tr, s=None):
    """candidate module boundaries: (gap index k = between tr[k] and tr[k+1], start, end) with LONG < length <= MAXJ; breaks that are
    themselves simple sequence (periodicity >= SIMPLE, e.g. (ACTC)n or (GTGTTT)n stretches inside an (AC)n) are left out: they recur by
    their own period, not by duplication of a junction, and still end the block"""
    out = [(k, tr[k][1], tr[k + 1][0]) for k in range(len(tr) - 1) if LONG < tr[k + 1][0] - tr[k][1] <= MAXJ]
    return [c for c in out if s is None or periodicity(s[c[1]:c[2]]) < SIMPLE]


OVER_CAP_COLS = ['genome', 'motif', 'region', 'chrom', 'start0', 'end', 'break_bp', 'cap_bp', 'block_left', 'block_left_start0', 'block_left_end', 'block_right', 'block_right_start0', 'block_right_end',
                 'tract_bp_left_module', 'tract_to_break_ratio_left', 'tract_bp_right_module', 'tract_to_break_ratio_right', 'left_tract_strand', 'right_tract_strand', 'tested_as_module_boundary', 'bridge_status', 'bridge_reason', 'sequence']


def breaks_over_cap(tr, bl, s, block0=0, offset=0):
    """round F1c (review SAT.EW1.I011): the breaks between two consecutive tracts of one region that are longer than MAXJ. tr = tracts of the region, bl = its
    blocks (build_blocks), s = the region sequence, block0 = number of the region's first block, offset = genome coordinate of s[0].
    -> rows of OVER_CAP_COLS without the first four columns (genome, motif, region, chrom). Reads nothing random and changes nothing: a listing only."""
    tb = [j for j, (blk, _) in enumerate(bl) for _ in blk]; out = []      # block of every tract (a tract is in exactly one block, in order)
    for k in range(len(tr) - 1):
        g0, g1 = tr[k][1], tr[k + 1][0]
        if g1 - g0 <= MAXJ: continue
        jl, jr = tb[k], tb[k + 1]; sd = break_sides(tr, k)
        out.append((offset + g0, offset + g1, g1 - g0, MAXJ, block0 + jl, offset + bl[jl][0][0][0], offset + bl[jl][0][-1][1], block0 + jr, offset + bl[jr][0][0][0], offset + bl[jr][0][-1][1]) + sd[:6]
                   + ('no', 'UNRESOLVED', f'break of {g1 - g0} bp > MAXJ = {MAXJ} bp (PROPOSAL constant): not searched for a recurring junction, so the two blocks are not joined; neither a supported bridge nor evidence '
                                          f'against one. Sequence and coordinates kept (decision EW1 section 3)', s[g0:g1]))
    return out


def recur(items):
    """items = [(key, position, sequence)] sorted by position. Two breaks match when within WIN bp and the shorter is found in the longer
    at >= JID % identity (either orientation, length ratio >= JLR). Returns {key: (group index, copies in group, inverted match seen)}
    for the breaks in groups of >= 2 (single linkage)."""
    n = len(items); par = list(range(n)); inv = set()
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for i in range(n):
        for j in range(i + 1, n):
            if items[j][1] - items[i][1] > WIN: break
            a, b = items[i][2], items[j][2]; sh, lo = (a, b) if len(a) <= len(b) else (b, a)
            if len(sh) < JLR * len(lo) or len(sh) < LONG: continue
            kmax = int(len(sh) * (100 - JID) / 100)            # edit distance allowed by JID (edlib returns -1 above k)
            for o, q in (('+', sh), ('-', sq.rc(sh))):
                if edlib.align(q, lo, mode='HW', k=kmax)['editDistance'] >= 0:
                    par[f(i)] = f(j)
                    if o == '-': inv.update((i, j))
                    break
    grp = collections.defaultdict(list)
    for i in range(n): grp[f(i)].append(i)
    out = {}
    for g, mem in grp.items():
        if len(mem) < 2: continue
        for i in mem: out[items[i][0]] = (g, len(mem), i in inv)
    return out


# ---- v5.0 layers round 3 (2026-11-26, review finding 3): THE MODULE GUARD. In a tandem array of a monomer that holds one short tract
# (GarSat04: one (A)n per 210-bp copy) the long break between two tracts is the rest of the monomer, so it always recurs and every monomer
# was called a module (3,337 of 3,338 breaks). A recurring long break is a module boundary only when the module it CLOSES (the tracts joined
# by gaps <= LONG that end at the break) holds at least MODULE_GUARD_MIN_TRACT_TO_BREAK x the break length in tract bp: the module is mostly
# motif. Otherwise the tract is a part of a longer unit; the break ends the block and is written to <G>_long_breaks_rejected.tsv with the
# reason. A composition test, not a unit-length rule. The cut 1.0 lies between the two controls written with every run (NEG- synthetic
# monomer arrays: ratio <= about 0.4; POS- synthetic junction array: >= about 5; see the columns of <G>_controls.tsv). None = guard off (v4.9).
# EW4 (2026-11-29): the decision file quotes 0.61-0.71 (NEG-) and >= 6.0 (POS-), this comment about 0.4 and 5: neither is a constant. The values of
# record are the ones each run writes per motif in <G>_controls.tsv (left: NEG_synthetic_monomer_tract_to_break_ratio_max, POS_synthetic_junction_
# tract_to_break_ratio_min; right flank: NEG_synthetic_monomer_ratio_right_max, POS_synthetic_junction_ratio_right_min). The cut 1.0 is a provisional
# baseline, not a validated biological rule.
MODULE_GUARD_MIN_TRACT_TO_BREAK = 1.0      # PROPOSAL (not approved; labelled in round F1e): the cut of the left-only module guard, a provisional baseline (decision EW4), not a validated biological rule
if os.environ.get('SATCHAIN_E_MODULE_GUARD'):      # comparison runs only: 'off' = the v4.9 rule, or another cut
    MODULE_GUARD_MIN_TRACT_TO_BREAK = None if os.environ['SATCHAIN_E_MODULE_GUARD'] == 'off' else float(os.environ['SATCHAIN_E_MODULE_GUARD'])


def module_tract_bp(tr, k):
    """tract bp of the module that the gap after tr[k] closes"""
    n = tr[k][1] - tr[k][0]; j = k
    while j > 0 and tr[j][0] - tr[j - 1][1] <= LONG: j -= 1; n += tr[j][1] - tr[j][0]
    return n


def module_tract_bp_right(tr, k):
    """EW4 (2026-11-29): tract bp of the module that OPENS after the gap that follows tr[k] (the right flank). Measured and written; the
    guard below does not read it."""
    j = k + 1; n = tr[j][1] - tr[j][0]
    while j < len(tr) - 1 and tr[j + 1][0] - tr[j][1] <= LONG: j += 1; n += tr[j][1] - tr[j][0]
    return n


TWO_SIDED_CUT = 1.0      # PROPOSAL (not approved; labelled in round F1e). EW4: the cut of the comparison flags = the cut of the left-only baseline; the two-sided threshold itself is NOT decided (decision EW4 section 5)


def break_sides(tr, k):
    """EW4: both flanks of the break after tr[k]: (tract bp left module, ratio left, tract bp right module, ratio right, strand of the left
    tract, strand of the right tract, and three two-sided COMPARISON rules at TWO_SIDED_CUT: both sides, either side, mean of the two)"""
    b = tr[k + 1][0] - tr[k][1]; tl = module_tract_bp(tr, k); trg = module_tract_bp_right(tr, k); rl, rr = tl / b, trg / b; yn = lambda x: 'yes' if x else 'no'
    sd = lambda t: '+' if t[2] > 0 else '-'
    return (tl, round(rl, 3), trg, round(rr, 3), sd(tr[k]), sd(tr[k + 1]), yn(min(rl, rr) >= TWO_SIDED_CUT), yn(max(rl, rr) >= TWO_SIDED_CUT), yn((rl + rr) / 2 >= TWO_SIDED_CUT))


def two_sided(tr, k):
    """EW4 (author follow-up 2026-11-29): the three two-sided tract-to-break statistics of the break after tr[k], as numbers beside the left-only
    baseline: (minimum, maximum, mean) of the left and the right ratio. They do not depend on the reading direction of the locus (the
    reverse-complemented locus swaps left and right); the left-only ratio does. No E-length definition is involved; no rule reads them."""
    b = tr[k + 1][0] - tr[k][1]; rl, rr = module_tract_bp(tr, k) / b, module_tract_bp_right(tr, k) / b
    return round(min(rl, rr), 3), round(max(rl, rr), 3), round((rl + rr) / 2, 3)


def junction_candidate_id(G, motif, seq):
    """EW5 (2026-11-29): a stable id of a recurring junction sequence: the same sequence (either strand) has the same id in any run, whatever
    the seeds and regions (the ordinal junction_group <G>_<motif>_J<region>.<group> changes with them and is kept beside it)"""
    return f'{G}_J_{motif}_{hashlib.sha1(min(seq, sq.rc(seq)).encode()).hexdigest()[:10]}'


def module_guard(tr, jx):
    """jx = recurring long breaks {gap index: ...} -> (accepted, rejected [(gap index, tract bp of the closed module, break bp)])"""
    if MODULE_GUARD_MIN_TRACT_TO_BREAK is None: return jx, []
    ok = {}; rej = []
    for k in sorted(jx):
        t = module_tract_bp(tr, k); b = tr[k + 1][0] - tr[k][1]
        if t >= MODULE_GUARD_MIN_TRACT_TO_BREAK * b: ok[k] = jx[k]
        else: rej.append((k, t, b))
    return ok, rej


def synthetic_monomer_array(motif, body_bp, r, ncopy=40, div=0.03):
    """NEG- synthetic monomer array: a random monomer that holds ONE (motif)n tract (minimum tract length + one period) and body_bp of
    random sequence, ncopy tandem copies, the body with div substitutions per copy (the tract stays exact), 1 kb random flanks.
    r = its own random.Random, so the control does not move the random stream of the scan."""
    p = len(motif); t = (motif * (max(12, 4 * p) // p + 2))[:max(12, 4 * p) + p]; b1 = ''.join(r.choice('ACGT') for _ in range(body_bp // 2)); b2 = ''.join(r.choice('ACGT') for _ in range(body_bp - body_bp // 2))
    mu = lambda q: ''.join(r.choice('ACGT'.replace(c, '')) if r.random() < div else c for c in q)
    fl = lambda: ''.join(r.choice('ACGT') for _ in range(1000))
    return fl() + ''.join(mu(b1) + t + mu(b2) for _ in range(ncopy)) + fl()


def build_blocks(tr, jx):
    """blocks = runs of tracts joined by gaps <= LONG or by recurring long breaks (jx keys = gap indices); returns [(tract list, [gap idx])]
    (v5.0 layers round 3: only breaks that pass module_guard join a block; every caller, also the sweep, gets the same rule)"""
    jx = module_guard(tr, jx)[0]
    bl = []
    for k, t in enumerate(tr):
        if bl and (t[0] - tr[k - 1][1] <= LONG or (k - 1) in jx):
            bl[-1][0].append(t)
            if t[0] - tr[k - 1][1] > LONG: bl[-1][1].append(k - 1)
        else: bl.append(([t], []))
    return bl


def synthetic_array(motif, junctions):
    """POS-/NEG- synthetic: 1 kb random flank + 6 (motif)n modules (300-900 bp, 3 random 10-20 bp interruptions each, >= 40 bp apart) separated by the
    given junction sequences + 1 kb random flank"""
    s = rand_seq(1000)
    for m in range(6):
        L = rng.randint(300, 900); mod = list((motif * (L // len(motif) + 1))[:L])
        for x in sorted(rng.sample(range(30, L - 40, 40), 3), reverse=True):   # >= 40 bp of (motif)n between planted interruptions
            mod[x:x] = list(rand_seq(rng.randint(10, 20)))
        s += ''.join(mod) + (junctions[m] if m < 5 else '')
    return s + rand_seq(1000)


def run_breaks(s, p, rots, rrots, mintract):
    tr = tracts_of(s, p, rots, rrots, mintract); cand = long_breaks(tr, s)
    jx = recur([(k, a, s[a:b]) for k, a, b in cand]); bl = build_blocks(tr, jx)
    return tr, cand, jx, bl


# ---- v3 fix 2: joint test of all candidate clusters of a block ----
def tokens_of(mem, lab):
    tok = []
    for i in mem:
        if tok and tok[-1][0] == lab[i]: tok[-1][1].append(i)
        else: tok.append([lab[i], [i]])
    return tok


def joint_test(mem_all, lab, n0=NSHUF, nmax=NMAXJ):
    """mem_all = interruption indices of one block in genome order; lab = index -> cluster name (all clusters >= 2 copies genome-wide).
    Candidates = clusters with >= 2 copies in the block. Returns None or dict(cands, x, score, anchor, modules, P, null_median, draws)."""
    cnt = collections.Counter(lab[i] for i in mem_all if i in lab); cands = {c for c, v in cnt.items() if v >= 2}
    mem = [i for i in mem_all if lab.get(i) in cands]
    if not mem: return None
    tok = tokens_of(mem, lab); x = [t[0] for t in tok]
    if len(x) < MINTOK: return None
    sc, anc, aidx = collinearity(x)
    if anc is None: return None
    P, med, nd = seq_P(sc, lambda: collinearity(rng.sample(x, len(x)))[0], n0, nmax)
    return dict(cands=cnt, cset=cands, mem=mem, x=x, tok=tok, aidx=aidx, score=sc, anchor=anc, modules=len(aidx), P=P, null_median=med, draws=nd, P_how=P_INFO.get('how', ''), P_emp=P_INFO.get('emp', ''))


def variant_order(mem, lab, top, tok, aidx, jpos, ints, fp, adaptive=True):
    """variant-position test on element 'top': module = junction module when the block has boundaries, else the anchor cut;
    slot = rank inside the module; statistic = carrier pairs in different modules at the same slot sharing a variant."""
    mods, slots, vars_ = [], [], []; slot_ct = collections.Counter(); astarts = [] if jpos else [ints[tok[a][1][0]]['start0'] for a in aidx]
    for i in mem:
        if lab[i] != top: continue
        m = ints[i]['mod'] if jpos else sum(1 for a in astarts if a <= ints[i]['start0'])
        slot_ct[m] += 1; mods.append(m); slots.append(slot_ct[m]); vars_.append(set(fp.get(i, ())))
    obs = slot_pairs(mods, slots, vars_) if len(set(mods)) >= 2 else 0
    P_INFO.clear()
    if not obs: return len(mods), obs, 0, float('nan'), 'junction' if jpos else 'anchor'
    P, med = adaptive_P(obs, lambda: slot_pairs(mods, shuffle_within(mods, slots), vars_))
    return len(mods), obs, med, P, 'junction' if jpos else 'anchor'


def pos_synthetic_tokens():
    mod = [f'P{k}' for k in range(1, 9)]; syn = []
    for _ in range(4):
        for m in mod:
            if rng.random() > 0.25: syn += [m] * (2 if rng.random() < 0.3 else 1)
    return [e for k, e in enumerate(syn) if k == 0 or syn[k - 1] != e]


fa_cache = {}
import argparse, hashlib, sizerule, layers_common as LC          # v5.0 layers: after the split point of c4_common.scanner(), so the function namespace is unchanged
import checkpoint as CK                                           # v5.0 checkpoint (2026-11-27): progressive saving per motif; --fresh = start again
_ap = argparse.ArgumentParser(add_help=False); LC.add_scope_args(_ap); _ap.add_argument('--fresh', action='store_true'); _sc = _ap.parse_known_args(sys.argv[2:])[0]; SCOPE = LC.Scope(_sc.chrom, _sc.region)
CK_FRESH = True if _sc.fresh else None
for G in GEN:
    t0 = time.time()
    fa = io.Fasta(sc5.fasta(G))
    chroms = [(c, v[0]) for c, v in fa.idx.items() if v[0] > 50000]; ctot = sum(l for _, l in chroms)
    def rand_window(n):
        x = rng.randrange(ctot)
        for c, l in chroms:
            if x < l: a = min(max(0, x), max(0, l - n)); return fa.get(c, a, a + n).upper()
            x -= l
    # v5.0 THE FORK: regions = the small-repeat segments of the routing table (fork_route.py), motif measured from the step-03 class
    # consensus. Before: catalogue runs of families NAMED Micro / LowC, motif taken from the name (so AC tracts inside other loci were
    # never scanned and 30-80 bp low-complexity units were collapsed to a dinucleotide; review G5 no. 1).
    # v5.0 layers (2026-11-26): the seeds are e_seeds.tsv = every short-motif tract anywhere (segments labelled motif_tract, 03c blocks, tracts found
    # by a direct scan inside every step-02 interval, compound units); the fork is non-exclusive, so tracts inside large arrays are seeds too.
    seedp = os.environ.get('SATCHAIN_E_SEEDS') or f'{sc5.run_root()}/fork/{G}/e_seeds.tsv'
    # author 2026-11-26: the E way reads EVERYTHING; the small-unit seed file is never taken by default. It is read only when SATCHAIN_E_SEEDS names it (comparison run), with a warning.
    if not os.path.exists(seedp): sys.exit(f'!! {G}: seed file {seedp} missing: run stage e_seeds (e_seed_tracts.py). No fall-back to small_repeat_seeds.tsv (small units only)')
    if os.path.basename(seedp) == 'small_repeat_seeds.tsv': print(f'WARNING {G}: OLD seed file {seedp} named by SATCHAIN_E_SEEDS: small-unit segments only, tracts inside large arrays are NOT seeds (comparison run, not the design)', flush=True)
    MMAX = sizerule.e_motif_max(); MINSEED = int(sc5.switch('e_min_seed_bp', 0) or 0)   # SATCHAIN_E_MOTIF_MAX_BP > settings e_motif_max_bp > size rule
    runs = collections.defaultdict(list); NOTSC = []; nseed = 0
    # EW1 follow-up (2026-11-29): the SEPARATELY controlled 7-9 bp extension. EXT = 0 (default) = off: nothing below differs from the baseline.
    # EXT > MMAX: seeds whose primitive motif has MMAX + 1 .. EXT bp ALSO enter runs_ext. They stay rows of <G>_seeds_not_scanned.tsv with the
    # same reason (not scanned by the BASELINE: that table and the other eleven stay byte-identical whether the extension is on or off); what the
    # extension scanned is in <G>_ext79_regions.tsv. Extension motifs are worked AFTER all baseline motifs, with their own checkpoint, and the
    # random state of the baseline is put back at the end; their rows go to <G>_ext79_<table>.tsv with their own BH.
    EXT = sizerule.e_motif_ext_max(); runs_ext = collections.defaultdict(list)
    with open(seedp, encoding='utf-8') as _fh:
        for r in csv.DictReader((l for l in _fh if not l.startswith('#')), delimiter=TAB):
            nseed += 1; raw = (r.get('motif') or '').upper(); n = int(r['end']) - int(r['start0'])
            m = canonical(primitive(raw)) if raw and not set(raw) - set('ACGT') else raw
            why = ('no primitive motif, or a motif with letters other than A C G T' if not raw or set(raw) - set('ACGT') else
                   f'primitive motif longer than {MMAX} bp (e_motif_max_bp / micro motif max of the size rule)' if len(m) > MMAX else
                   f'seed shorter than {MINSEED} bp (e_min_seed_bp)' if n < MINSEED else
                   f'outside the test restriction of this call ({SCOPE.text()})' if not SCOPE.has(r['chrom'], int(r['start0']), int(r['end'])) else '')
            if EXT and why.startswith('primitive motif longer than') and len(m) <= EXT and n >= MINSEED and SCOPE.has(r['chrom'], int(r['start0']), int(r['end'])):
                runs_ext[m].append((r['chrom'], int(r['start0']), int(r['end'])))
            if why:
                NOTSC.append((G, r.get('set', ''), r.get('array_id', ''), r.get('monomer_class', ''), r['chrom'], r['start0'], r['end'], r.get('seed_id') or r.get('segment_id', ''), m, len(m) if m and not set(m) - set('ACGT') else '', n, r.get('seed_source', 'small_repeat_segment (old seed file)'), why)); continue
            runs[m].append((r['chrom'], int(r['start0']), int(r['end'])))
    io.write_table(f'{OUT}/{G}_seeds_not_scanned.tsv', NOTSC, TAB.join(['genome', 'set', 'array_id', 'monomer_class', 'chrom', 'start0', 'end', 'seed_id', 'motif', 'period_bp', 'bp', 'seed_source', 'reason']))
    print(f'{G}: seeds from {seedp}: {nseed} seeds; {sum(len(v) for v in runs.values())} of {len(runs)} motifs scanned; {len(NOTSC)} not scanned, each listed with its reason in {G}_seeds_not_scanned.tsv ('
          + '; '.join(f'{v} {k.split(" (")[0]}' for k, v in collections.Counter(x[-1] for x in NOTSC).most_common()) + f'); motif limit {MMAX} bp; scope: {SCOPE.text()}', flush=True)
    if EXT: print(f'{G}: EXTENSION ON (e_motif_ext_max_bp = {EXT}): {sum(len(v) for v in runs_ext.values())} seeds of {len(runs_ext)} motifs of {MMAX + 1}-{EXT} bp scanned into {G}_ext79_<table>.tsv (separately controlled; never merged into the baseline tables)', flush=True)
    REG, INT, ELE, COP, CMP, TST, CTL, JUN, MEMB, CMEM = [], [], [], [], [], [], [], [], [], []; REJ = []; OVR = []      # OVR (round F1c): breaks longer than MAXJ, listed (new table; the eleven tables are not touched)
    syn_t = pos_synthetic_tokens(); syn_s = collinearity(syn_t)[0]; syn_P = seq_P(syn_s, lambda: collinearity(rng.sample(syn_t, len(syn_t)))[0])
    # v5.0 checkpoint (2026-11-27): UNIT = motif. The rows a motif adds to the eleven tables are saved as soon as the motif is finished
    # (<OUT>/_checkpoint/scan_<G>.jsonl); a restart takes them back and skips the motif. The draws do not change: the stream is already
    # restarted for every motif (seed = genome + motif, round 3), and syn_P above is drawn before the first motif in every call. BH over the
    # tests runs after all motifs, on the rows in the order of the work, so a resumed run writes the same bytes as an uninterrupted one.
    LISTS = dict(regions=REG, interruptions=INT, elements=ELE, element_copies=COP, compounds=CMP, tests=TST, controls=CTL, module_boundaries=JUN,
                 element_members=MEMB, cluster_members=CMEM, long_breaks_rejected=REJ, long_breaks_over_cap=OVR)
    _HERE = os.path.dirname(os.path.abspath(__file__))
    CPT = CK.Checkpoint(OUT, f'scan_{G}' + (f'_{hashlib.md5(SCOPE.text().encode()).hexdigest()[:8]}' if SCOPE.text() != 'whole genome' else ''),
                        dict(step='e_compound_scan', genome=G, code={f: CK.md5_of(os.path.join(_HERE, f)) for f in ('e_compound_scan.py', 'checkpoint.py', 'sizerule.py', 'layers_common.py', 'mc_tail.py')},
                             seeds=CK.md5_of(seedp), fasta=CK.stat_of(sc5.fasta(G)), motif_max=MMAX, min_seed=MINSEED, scope=SCOPE.text(),
                             guard=MODULE_GUARD_MIN_TRACT_TO_BREAK, hashseed=os.environ.get('PYTHONHASHSEED', ''), draws=DRAWS_MODE), fresh=CK_FRESH)
    _pending = None
    CPT_BASE = CPT
    CPT_EXT = CK.Checkpoint(OUT, f'scan_{G}_ext79' + (f'_{hashlib.md5(SCOPE.text().encode()).hexdigest()[:8]}' if SCOPE.text() != 'whole genome' else ''),
                            dict(step='e_compound_scan ext79', genome=G, code={f: CK.md5_of(os.path.join(_HERE, f)) for f in ('e_compound_scan.py', 'checkpoint.py', 'sizerule.py', 'layers_common.py', 'mc_tail.py')},
                                 seeds=CK.md5_of(seedp), fasta=CK.stat_of(sc5.fasta(G)), motif_max=MMAX, ext_max=EXT, min_seed=MINSEED, scope=SCOPE.text(),
                                 guard=MODULE_GUARD_MIN_TRACT_TO_BREAK, hashseed=os.environ.get('PYTHONHASHSEED', ''), draws=DRAWS_MODE), fresh=CK_FRESH) if EXT else None
    def _save_motif(pm):
        (CPT_EXT if len(pm[0]) > MMAX else CPT_BASE).save(pm[0], {nm: L[pm[1][nm]:] for nm, L in LISTS.items()})
    _work = sorted(runs.items(), key=lambda kv: (-len(kv[1]), kv[0])) + sorted(runs_ext.items(), key=lambda kv: (-len(kv[1]), kv[0])); _state_base = None
    for _wi, (motif, rr) in enumerate(_work):
        if _pending: _save_motif(_pending); _pending = None
        if _wi == len(runs): _state_base = rng.getstate()      # the first extension motif: the random state the baseline left is kept and put back after the loop
        CPT = CPT_EXT if len(motif) > MMAX else CPT_BASE
        if CPT.done(motif):                               # v5.0 checkpoint: this motif finished in an earlier call
            for nm, rows_ in CPT.get(motif).items(): LISTS[nm].extend(tuple(x) for x in rows_)
            print(f'{G} ({motif})n: taken from the checkpoint ({len(CPT.get(motif)["interruptions"])} short interruptions)', flush=True); continue
        _pending = (motif, {nm: len(L) for nm, L in LISTS.items()})
        # layers round 3 (review finding 18): the random stream starts again for every motif, from the genome and the motif, so one more seed of
        # another motif (or a restricted test call) does not move the thresholds and P values of this one
        rng.seed(int(hashlib.sha1(f'{G}|{motif}|20261120'.encode()).hexdigest()[:12], 16))
        p = len(motif); rots = {motif[i:] + motif[:i] for i in range(p)}; rc_ = sq.rc(motif); rrots = {rc_[i:] + rc_[:i] for i in range(p)}
        MINTRACT, POINT = max(12, 4 * p), max(4, p + 1); telo = motif in (canonical('TTAGGG'),)
        # 0. regions
        regs = []
        for ch, a, b in sorted(rr):
            if regs and regs[-1][0] == ch and a - regs[-1][2] <= MERGE: regs[-1][2] = max(regs[-1][2], b)
            else: regs.append([ch, a, b])
        ints, blocks, outside = [], [], []
        jc = collections.Counter()                       # fix 1 controls: candidates / recurring, real and NEG-
        for rid, (ch, a, b) in enumerate(regs):
            X0 = max(0, a - PAD); X1 = min(b + PAD, fa.idx[ch][0]); s = fa.get(ch, X0, X1).upper(); L = len(s); REG.append((G, motif, rid, ch, X0, X1))   # layers round 3: region end clipped to the chromosome
            tr, cand, jx, bl = run_breaks(s, p, rots, rrots, MINTRACT)
            jc['candidates'] += len(cand); jc['recurring'] += len(jx); jc['simple_excluded'] += len(long_breaks(tr)) - len(cand)
            for k_, tb_, bb_ in module_guard(tr, jx)[1]:      # layers round 3: recurring breaks the module guard does not accept: kept with the reason
                jc['guard_rejected'] += 1; sd_ = break_sides(tr, k_); jc['rej_both'] += sd_[6] == 'yes'; jc['rej_either'] += sd_[7] == 'yes'; jc['rej_mean'] += sd_[8] == 'yes'
                REJ.append((G, motif, ch, X0 + tr[k_][1], X0 + tr[k_ + 1][0], bb_, tb_, round(tb_ / bb_, 3), f'{G}_{motif}_J{rid}.{jx[k_][0]}', jx[k_][1],
                            f'recurring long break, NOT a module boundary: the module it closes holds {tb_} bp of ({motif})n, less than {MODULE_GUARD_MIN_TRACT_TO_BREAK} x the break ({bb_} bp); the tract is a part of a longer unit and the break ends the block',
                            s[tr[k_][1]:tr[k_ + 1][0]])
                           + (junction_candidate_id(G, motif, s[tr[k_][1]:tr[k_ + 1][0]]), 'yes' if jx[k_][2] else 'no') + sd_[2:] + ('rejected_by_left_guard', 'UNRESOLVED',
                              'the junction sequence recurs (kept as a junction candidate); the bridge between modules is not supported by the left-only guard; the two-sided flags are a comparison, not a rule') + two_sided(tr, k_))
            if len(cand) >= 2:                             # NEG- for fix 1: bases shuffled in place; random genome window, same offsets
                jc['neg_candidates'] += len(cand)
                jc['neg_shuffled'] += len(recur([(k, a_, ''.join(rng.sample(s[a_:b_], b_ - a_))) for k, a_, b_ in cand]))
                w = rand_window(L)
                if w and len(w) == L: jc['neg_random_candidates'] += len(cand); jc['neg_random'] += len(recur([(k, a_, w[a_:b_]) for k, a_, b_ in cand if 'N' not in w[a_:b_] and periodicity(w[a_:b_]) < SIMPLE]))
            for row_ in breaks_over_cap(tr, bl, s, len(blocks), X0): OVR.append((G, motif, rid, ch) + row_)      # round F1c: listed, nothing else reads them (no draw, no change of a block)
            prev_end = 0
            for blk, bnd in bl:
                bid = len(blocks); jpos = [X0 + tr[k][1] for k in bnd]
                blocks.append(dict(bid=bid, rid=rid, chrom=ch, start0=X0 + blk[0][0], end=X0 + blk[-1][1], tracts=len(blk), subs=0, ints=0, jpos=jpos))
                for k in bnd:
                    g, n, iv = jx[k]; sd_ = break_sides(tr, k); jc['acc_both'] += sd_[6] == 'yes'; jc['acc_either'] += sd_[7] == 'yes'; jc['acc_mean'] += sd_[8] == 'yes'
                    JUN.append((G, motif, bid, ch, X0 + tr[k][1], X0 + tr[k + 1][0], tr[k + 1][0] - tr[k][1], f'{G}_{motif}_J{rid}.{g}', n, 'yes' if iv else 'no', s[tr[k][1]:tr[k + 1][0]])
                               + (junction_candidate_id(G, motif, s[tr[k][1]:tr[k + 1][0]]),) + sd_[:2] + sd_[2:] + ('accepted_by_left_guard' if MODULE_GUARD_MIN_TRACT_TO_BREAK is not None else 'guard_off', 'SUPPORTED_PROVISIONAL',
                                  'recurring junction joined into one block under the provisional left-only guard (cut not validated as a biological rule: decision EW4)') + two_sided(tr, k))
                if blk[0][0] - prev_end > 60: outside.append((ch, X0 + prev_end, X0 + blk[0][0]))
                prev_end = blk[-1][1]
                for x, y in zip(blk, blk[1:]):
                    g0, g1 = x[1], y[0]; n = g1 - g0
                    if n <= 0 or n > LONG: continue
                    if n <= POINT: blocks[bid]['subs'] += 1; continue
                    strand = '+' if x[2] + y[2] > 0 else '-' if x[2] + y[2] < 0 else 'mixed'
                    q = s[g0:g1]; ints.append(dict(bid=bid, chrom=ch, start0=X0 + g0, end=X0 + g1, strand=strand, seq=sq.rc(q) if strand == '-' else q,
                                                    mod=sum(1 for j in jpos if j <= X0 + g0))); blocks[bid]['ints'] += 1
        # POS-/NEG- synthetic arrays for fix 1
        J = rand_seq(50); spos = synthetic_array(motif, [mutate(J, 0.02) for _ in range(5)]); sneg = synthetic_array(motif, [rand_seq(50) for _ in range(5)])
        def syn_call(sx):
            tr_, cand_, jx_, bl_ = run_breaks(sx, p, rots, rrots, MINTRACT); big = [b_ for b_ in bl_ if b_[0][-1][1] - b_[0][0][0] >= 250]
            return len(big), sum(len(b_[1]) for b_ in bl_)
        pos_syn, neg_syn = syn_call(spos), syn_call(sneg)
        # layers round 3: the control the artefact needs. NEG- synthetic monomer arrays (one tract per copy, four body lengths) must give 0 module
        # boundaries; the tract-to-break ratio of every recurring break is kept for both controls, so the cut of the guard can be read off the table
        _r = random.Random(int(hashlib.sha1(f'NEG-monomer|{G}|{motif}'.encode()).hexdigest()[:12], 16)); nm_b = nm_rec = 0; nm_ratio = []; nm_ratio_r = []
        for body in (60, 100, 160, 195):      # bodies well above LONG: at 45 bp a chance extension of the tract by 5 bases makes the body a short interruption (<= LONG), i.e. a (motif)n-E unit by the scan's own definition, not a negative
            sx = synthetic_monomer_array(motif, body, _r); tr_, cand_, jx_, bl_ = run_breaks(sx, p, rots, rrots, MINTRACT)
            nm_b += sum(len(b_[1]) for b_ in bl_); nm_rec += len(jx_); nm_ratio += [module_tract_bp(tr_, k_) / (tr_[k_ + 1][0] - tr_[k_][1]) for k_ in jx_]
            nm_ratio_r += [module_tract_bp_right(tr_, k_) / (tr_[k_ + 1][0] - tr_[k_][1]) for k_ in jx_]
        tr_, cand_, jx_, bl_ = run_breaks(spos, p, rots, rrots, MINTRACT); pos_ratio = [module_tract_bp(tr_, k_) / (tr_[k_ + 1][0] - tr_[k_][1]) for k_ in jx_]
        pos_ratio_r = [module_tract_bp_right(tr_, k_) / (tr_[k_ + 1][0] - tr_[k_][1]) for k_ in jx_]
        mrow = (f'{nm_b} boundaries in 4 arrays (recurring breaks before the guard: {nm_rec})', 'pass' if nm_b == 0 else 'FAIL', round(max(nm_ratio), 3) if nm_ratio else '', round(min(pos_ratio), 3) if pos_ratio else '',
                MODULE_GUARD_MIN_TRACT_TO_BREAK if MODULE_GUARD_MIN_TRACT_TO_BREAK is not None else 'off', jc['guard_rejected'],
                round(max(nm_ratio_r), 3) if nm_ratio_r else '', round(min(pos_ratio_r), 3) if pos_ratio_r else '',      # EW4 (2026-11-29): the right flank in both controls, and the two-sided comparison on the real recurring breaks
                f"both {jc['acc_both']}, either {jc['acc_either']}, mean {jc['acc_mean']} of {jc['recurring'] - jc['guard_rejected']}", f"both {jc['rej_both']}, either {jc['rej_either']}, mean {jc['rej_mean']} of {jc['guard_rejected']}", DRAWS_MODE)
        for r in ints: INT.append((G, motif, r['bid'], r['chrom'], r['start0'], r['end'], r['strand'], r['seq'], r['mod']))
        jrow = (jc['simple_excluded'], jc['candidates'], jc['recurring'], jc['neg_candidates'], jc['neg_shuffled'], jc['neg_random_candidates'], jc['neg_random'],
                f'{pos_syn[0]} block(s), {pos_syn[1]} boundaries', 'pass' if pos_syn == (1, 5) else 'FAIL', f'{neg_syn[0]} block(s), {neg_syn[1]} boundaries', 'pass' if neg_syn == (6, 0) else 'FAIL')
        if len(ints) < MINCOPY:
            for bk in blocks: CMP.append((G, motif, bk['bid'], bk['chrom'], bk['start0'], bk['end'], bk['end'] - bk['start0'], bk['tracts'], bk['subs'], bk['ints'], len(bk['jpos']) + 1, len(bk['jpos']), '', '', 'telomeric' if telo else ''))
            CTL.append((G, motif, len(ints)) + ('',) * 11 + jrow + ('', '', '', '', round(syn_P[0], 4)) + mrow)
            continue
        # 2. elements (v3: clusters of >= 2 kept for the joint test; elements = >= MINCOPY as before)
        seqs = [r['seq'] for r in ints]; fams2 = cluster(seqs, 2); fams = [f for f in fams2 if len(f[1]) >= MINCOPY]
        NREAL = len(seqs); THR = chance_thresholds(seqs, NREAL); THRB = block_thresholds(ints)
        # controls: NEG- random pieces outside blocks, POS- synthetic elements mixed with the real ones
        neg = []
        if outside:
            for q in seqs[:3000]:
                ch, a, b = rng.choice(outside)
                if b - a > len(q): x = rng.randint(a, b - len(q)); neg.append(fa.get(ch, x, x + len(q)).upper())
        negf = cluster(neg) if neg else []
        negf_pass = sum(1 for f in negf if len(f[1]) * NREAL / len(neg) > THR[lbin(len(f[0]))])
        shf = shuffled(rng.sample(seqs, min(NPOOL, len(seqs)))); shff = cluster(shf)          # independent 4th shuffle: NEG- check of the threshold
        shf_pass = sum(1 for f in shff if len(f[1]) * NREAL / len(shf) > THR[lbin(len(f[0]))])
        shb = shuffled(seqs); shbf2 = cluster(shb, 2); shbf = [f for f in shbf2 if len(f[1]) >= MINCOPY]   # full-size shuffle: NEG- of the block rule and of the joint test
        shf_pass += sum(1 for f in shbf if max(collections.Counter(ints[i]['bid'] for i in f[1]).values()) > THRB[lbin(len(f[0]))])
        E1, E2 = ''.join(rng.choice('ACGT') for _ in range(25)), ''.join(rng.choice('ACGT') for _ in range(25))
        posq = [mutate(E1, 0.02) for _ in range(60)] + [mutate(E2, 0.15) for _ in range(60)]
        posf = cluster(seqs[:3000] + posq); nreal = len(seqs[:3000])
        def recov(lo, hi):
            best = max(posf, key=lambda f: sum(1 for i in f[1] if lo <= i - nreal < hi), default=None)
            if not best: return 0, float('nan')
            mem = [i for i in best[1] if lo <= i - nreal < hi]; d = [100 * edlib.align(posq[i - nreal], best[0], mode='NW')['editDistance'] / len(best[0]) for i in mem]
            return len(mem), float(np.median(d)) if d else float('nan')
        ry, ro = recov(0, 60), recov(60, 120)
        fstat = []
        for f in fams:
            b = lbin(len(f[0])); mb = max(collections.Counter(ints[i]['bid'] for i in f[1]).values())
            fstat.append((f'{THR[b]:.0f} genome / {THRB[b]} in one block (has {mb})', len(f[1]) > THR[b] or mb > THRB[b]))
        npass = sum(1 for t, ok in fstat if ok)
        # 3. variant fingerprints
        el_of = {}; fp = {}; lab = {}; status = {}
        def fingerprint(name, ref, idx, called):
            R = (motif * 6)[:6] + ref + (motif * 6)[:6]; ecol = range(6, 6 + len(ref)); dv = []
            for i in idx:
                r = ints[i]; w = fa.get(r['chrom'], r['start0'] - FL, r['end'] + FL).upper(); w = sq.rc(w) if r['strand'] == '-' else w
                cols = columns(R, w); var = tuple((c, cols[c]) for c in range(min(len(R), len(cols))) if cols[c] != R[c])
                fp[i] = var; d = 100 * sum(1 for c, _ in var if c in ecol) / len(ref); dv.append(d)
                COP.append((G, motif, name, r['bid'], r['chrom'], r['start0'], r['end'], r['strand'], called.get(i, ''), round(d, 1), ';'.join(f'{c - 5 if c >= 6 else c - 6}{R[c]}>{b}' for c, b in var), r['seq']))
            return dv
        for k, (ref, idx, called, finfo) in enumerate(fams2, 1):
            name = f'{G}_{motif}_E{k}'
            for i in idx: lab[i] = name; CMEM.append((G, motif, name, called.get(i, ''), ints[i]['bid'], ints[i]['chrom'], ints[i]['start0'], ints[i]['end'], ints[i]['strand']))
            for d in finfo: MEMB.append((G, motif, name, len(idx), len(ref), ref, f"c{d['sub']}", d['n'], d['cons'], d['role'], d['offset'], d['ident']))
            if len(idx) < MINCOPY: status[name] = 'two copies genome-wide'; continue
            lam, ok = fstat[k - 1]; status[name] = 'element' if ok else 'not above chance'
            dv = fingerprint(name, ref, idx, called)
            if ok:
                for i in idx: el_of[i] = name
            bl_ = collections.Counter(ints[i]['bid'] for i in idx)
            ELE.append((G, motif, name, len(idx), len(ref), ref, round(float(np.median(dv)), 1), round(float(np.percentile(dv, 90)), 1), round(float(np.mean([d == 0 for d in dv])), 2),
                        sum(1 for v in bl_.values() if v >= 2), len({ints[i]['chrom'] for i in idx}), len({called.get(i) for i in idx}), lam, 'genome-wide copies > chance threshold OR copies in one block > chance threshold (length bin)', status[name], 'telomeric' if telo else ''))
        # NEG- for fix 2 (circularity): same candidate rule and joint test on the shuffled interruptions (block positions kept)
        slab = {i: f'S{k}' for k, f in enumerate(shbf2) for i in f[1]}; sper = collections.defaultdict(list)
        for i, r in enumerate(ints):
            if i in slab: sper[r['bid']].append(i)
        jneg = [joint_test(sorted(v, key=lambda i: ints[i]['start0']), slab) for v in sper.values()]; jneg = [j for j in jneg if j]
        # 4-5. compounds and tests
        per = collections.defaultdict(list); pall = collections.defaultdict(list)
        for i, r in enumerate(ints):
            if i in el_of: per[r['bid']].append(i)
            if i in lab: pall[r['bid']].append(i)
        njoint = 0; rare_done = set()
        for bk in blocks:
            mem = sorted(per.get(bk['bid'], []), key=lambda i: ints[i]['start0']); cnt = collections.Counter(el_of[i] for i in mem)
            typ = '+'.join(e.split('_')[-1] for e, v in cnt.most_common() if v >= 2)
            jt = joint_test(sorted(pall.get(bk['bid'], []), key=lambda i: ints[i]['start0']), lab) if bk['bid'] in pall else None
            CMP.append((G, motif, bk['bid'], bk['chrom'], bk['start0'], bk['end'], bk['end'] - bk['start0'], bk['tracts'], bk['subs'], bk['ints'], len(bk['jpos']) + 1, len(bk['jpos']),
                        typ, 'compound' if typ else 'interrupted (motif)n' if bk['ints'] else 'plain (motif)n', 'telomeric' if telo else ''))
            if not typ and not jt: continue
            row = [G, motif, bk['bid'], bk['chrom'], bk['start0'], bk['end'], len(bk['jpos']) + 1]; how = ['', '', '', '']; emp = ['', '', '', '']      # how each of the four P values of the row was read, and its EMPIRICAL permutation P (kept beside the tail P; 2026-11-29)
            x = []
            if typ:
                tok = tokens_of(mem, el_of); x = [t[0] for t in tok]
            sc = anc = None
            if len(x) >= MINTOK: sc, anc, aidx = collinearity(x)
            if anc is not None:
                P, nmed = adaptive_P(sc, lambda: collinearity(rng.sample(x, len(x)))[0]); how[0] = P_INFO.get('how', ''); emp[0] = P_INFO.get('emp', '')
                # variant order on the most common element: module = junction module (fix 1) when >= 2, else index of the anchor token before the copy
                top = cnt.most_common(1)[0][0]; nv, obs, vmed, Pv, src = variant_order(mem, el_of, top, tok, aidx, bk['jpos'], ints, fp); how[1] = P_INFO.get('how', ''); emp[1] = P_INFO.get('emp', '')
                row += [len(mem), len(x), anc.split('_')[-1], len(aidx), round(sc, 2), round(nmed, 2), round(P, 4), top.split('_')[-1], nv, src, obs, round(float(vmed), 1), round(Pv, 4) if obs else '']
            elif typ and bk['jpos']:                       # v3: too few tokens for the order test, but junction modules allow the variant test
                top = cnt.most_common(1)[0][0]; nv, obs, vmed, Pv, src = variant_order(mem, el_of, top, None, None, bk['jpos'], ints, fp); how[1] = P_INFO.get('how', ''); emp[1] = P_INFO.get('emp', '')
                row += [len(mem), len(x)] + [''] * 5 + [top.split('_')[-1], nv, src, obs, round(float(vmed), 1), round(Pv, 4) if obs else '']
            else:
                row += [len(mem), len(x)] + [''] * 11
            if jt:
                njoint += 1; rare = sorted(c for c in jt['cset'] if status[c] != 'element')
                for c in rare:
                    if status[c] == 'two copies genome-wide' and c not in rare_done:
                        rare_done.add(c); f = fams2[int(c.split('_E')[-1]) - 1]
                        dv = fingerprint(c, f[0], f[1], f[2])
                        ELE.append((G, motif, c, len(f[1]), len(f[0]), f[0], round(float(np.median(dv)), 1), round(float(np.percentile(dv, 90)), 1), round(float(np.mean([d == 0 for d in dv])), 2),
                                    1, len({ints[i]['chrom'] for i in f[1]}), len(set(f[2].values())), '', 'cluster of 2 copies; listed because it is a joint-test candidate', status[c], 'telomeric' if telo else ''))
                row += [len(jt['mem']), len(jt['x']), len(jt['cset']), len(rare), ';'.join(f"{c.split('_')[-1]}:{jt['cands'][c]}:{status[c]}" for c in sorted(jt['cset'], key=lambda c: -jt['cands'][c])),
                        jt['anchor'].split('_')[-1], status[jt['anchor']], jt['modules'], round(jt['score'], 2), round(jt['null_median'], 2), round(jt['P'], 5), jt['draws']]
                jtop = collections.Counter({c: jt['cands'][c] for c in jt['cset']}).most_common(1)[0][0]
                nv, obs, vmed, Pv, src = variant_order(jt['mem'], lab, jtop, jt['tok'], jt['aidx'], bk['jpos'], ints, fp); how[2] = jt.get('P_how', ''); how[3] = P_INFO.get('how', ''); emp[2] = jt.get('P_emp', ''); emp[3] = P_INFO.get('emp', '')
                row += [jtop.split('_')[-1], status[jtop], nv, src, obs, round(float(vmed), 1), round(Pv, 4) if obs else '']
            else:
                row += [''] * 19
            TST.append(tuple(row + how + [round(v, 6) if v != '' else '' for v in emp]))
        jn_pass = sum(1 for j in jneg if j['P'] < 0.05)
        CTL.append((G, motif, len(seqs), len(fams), npass, len(neg), len(negf), negf_pass, len(shff), shf_pass, ry[0], round(ry[1], 1), ro[0], round(ro[1], 1)) + jrow +
                   (njoint, len(sper), len(jneg), jn_pass, round(syn_P[0], 4)) + mrow)
        print(f'{G} ({motif})n: {len(rr)} runs, {len(regs)} regions, {len(blocks)} blocks, {len(ints)} short interruptions, {len(fams)} elements; {npass} above chance; '
              f'module boundaries: {jc["recurring"]}/{jc["candidates"]} long breaks recur (NEG- shuffled {jc["neg_shuffled"]}/{jc["neg_candidates"]}, random genome {jc["neg_random"]}/{jc["neg_random_candidates"]}; POS- synthetic {pos_syn}, NEG- synthetic {neg_syn}); '
              f'joint tests {njoint} (NEG- shuffled bases: {jn_pass}/{len(jneg)} pass P < 0.05); NEG- random genome {negf_pass}/{len(negf)}, NEG- shuffled {shf_pass}/{len(shff)}; POS- young {ry}, old {ro}; {time.time() - t0:.0f}s', flush=True)
    if _pending: _save_motif(_pending); _pending = None
    CPT = CPT_BASE
    if _state_base is not None: rng.setstate(_state_base)
    H = dict(regions=['genome', 'motif', 'region', 'chrom', 'start0', 'end'],
             interruptions=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'flank_strand', 'sequence_motif_reading', 'module_in_block'],
             elements=['genome', 'motif', 'element', 'copies', 'reference_bp', 'reference_sequence', 'median_divergence_pct_element_columns', 'p90_divergence_pct', 'share_identical', 'blocks_with_2plus_copies', 'chromosomes', 'merged_clusters', 'chance_threshold_copies', 'rule', 'status', 'note'],
             element_copies=['genome', 'motif', 'element', 'block', 'chrom', 'start0', 'end', 'flank_strand', 'cluster', 'divergence_pct', 'variants_position_ref>alt (negative = motif side before the element, >length = after)', 'sequence_motif_reading'],
             compounds=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'length_bp', 'tracts', 'point_changes', 'short_interruptions', 'modules', 'module_boundaries', 'compound_type', 'class', 'note'],
             module_boundaries=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'length_bp', 'junction_group', 'copies_in_group', 'inverted_match', 'sequence',
                                'junction_candidate_id', 'tract_bp_left_module', 'tract_to_break_ratio_left', 'tract_bp_right_module', 'tract_to_break_ratio_right', 'left_tract_strand', 'right_tract_strand',      # EW4 / EW5 (added 2026-11-29)
                                'two_sided_both_ge_cut', 'two_sided_either_ge_cut', 'two_sided_mean_ge_cut', 'guard_result', 'bridge_status', 'bridge_reason',
                                'two_sided_ratio_min', 'two_sided_ratio_max', 'two_sided_ratio_mean'],      # author follow-up 2026-11-29: the three statistics as numbers (reading-direction free)
             tests=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'modules', 'element_copies', 'tokens', 'anchor', 'module_copies', 'collinearity', 'shuffled_median', 'P_order', 'variant_element', 'variant_element_copies', 'variant_module_source', 'same_slot_shared_variant_pairs', 'shuffled_median_pairs', 'P_variant_order',
                    'joint_copies', 'joint_tokens', 'joint_candidates', 'joint_candidates_not_above_chance', 'joint_candidates_element:copies_in_block:genome_wide_status', 'joint_anchor', 'joint_anchor_status', 'joint_module_copies', 'joint_collinearity', 'joint_shuffled_median', 'P_joint_order', 'joint_shuffles',
                    'joint_variant_element', 'joint_variant_element_status', 'joint_variant_copies', 'joint_variant_module_source', 'joint_same_slot_shared_variant_pairs', 'joint_shuffled_median_pairs', 'P_joint_variant_order',
                    'q_order_BH', 'q_variant_order_BH', 'q_joint_order_BH', 'q_joint_variant_order_BH',
                    'P_order_how', 'P_variant_order_how', 'P_joint_order_how', 'P_joint_variant_order_how',
                    'P_order_empirical', 'P_variant_order_empirical', 'P_joint_order_empirical', 'P_joint_variant_order_empirical'],      # the permutation P as counted, (1 + hits) / (1 + draws) or hits / draws when resolved; the P columns hold the tail P where *_how says exp_tail      # added 2026-11-29: empirical | exp_tail(n_exc=50) | empirical_unresolved (see DRAWS_MODE)
             element_members=['genome', 'motif', 'element', 'copies', 'reference_bp', 'reference_sequence', 'member_cluster', 'member_copies', 'member_consensus', 'role', 'nested_offset_in_reference', 'nested_identity_pct'],
             cluster_members=['genome', 'motif', 'element', 'member_cluster', 'block', 'chrom', 'start0', 'end', 'flank_strand'],
             controls=['genome', 'motif', 'interruptions', 'clusters_3plus', 'elements_above_chance', 'NEG_random_genome_pieces', 'NEG_random_genome_clusters', 'NEG_random_genome_above_chance', 'NEG_shuffled_clusters', 'NEG_shuffled_above_chance', 'POS_young_recovered_of_60', 'POS_young_median_div', 'POS_old_recovered_of_60', 'POS_old_median_div',
                       'long_breaks_simple_sequence_excluded', 'long_breaks_candidates', 'long_breaks_recurring', 'NEG_breaks_candidates', 'NEG_breaks_shuffled_recurring', 'NEG_random_window_candidates', 'NEG_random_window_recurring', 'POS_synthetic_junction_array', 'POS_synthetic_result', 'NEG_synthetic_unrelated_junctions', 'NEG_synthetic_result',
                       'joint_tests', 'NEG_shuffled_blocks_with_candidates', 'NEG_shuffled_joint_tests', 'NEG_shuffled_joint_pass_P05', 'POS_synthetic_module_tokens_P',
                       'NEG_synthetic_monomer_arrays', 'NEG_synthetic_monomer_result', 'NEG_synthetic_monomer_tract_to_break_ratio_max', 'POS_synthetic_junction_tract_to_break_ratio_min', 'module_guard_min_tract_to_break', 'long_breaks_recurring_rejected_by_guard',
                       'NEG_synthetic_monomer_ratio_right_max', 'POS_synthetic_junction_ratio_right_min', 'accepted_breaks_passing_two_sided_rules', 'rejected_breaks_passing_two_sided_rules', 'draws_mode'],      # EW4 + permutation schedule (added 2026-11-29)
             long_breaks_rejected=['genome', 'motif', 'chrom', 'start0', 'end', 'break_bp', 'tract_bp_of_closed_module', 'tract_to_break_ratio', 'junction_group', 'copies_in_group', 'reason', 'sequence',
                                   'junction_candidate_id', 'inverted_match', 'tract_bp_right_module', 'tract_to_break_ratio_right', 'left_tract_strand', 'right_tract_strand',      # EW4 / EW5 (added 2026-11-29)
                                   'two_sided_both_ge_cut', 'two_sided_either_ge_cut', 'two_sided_mean_ge_cut', 'guard_result', 'bridge_status', 'bridge_reason',
                                   'two_sided_ratio_min', 'two_sided_ratio_max', 'two_sided_ratio_mean'],
             long_breaks_over_cap=OVER_CAP_COLS)      # round F1c (review SAT.EW1.I011): the breaks longer than MAXJ, one row each
    def _with_q(T_):
        qo = bh([r[13] if r[13] != '' else float('nan') for r in T_]); qv = bh([r[19] if r[19] != '' else float('nan') for r in T_]); qj = bh([r[30] if r[30] != '' else float('nan') for r in T_]); qjv = bh([r[38] if r[38] != '' else float('nan') for r in T_])
        return [tuple(r[:39]) + tuple(round(v, 4) if v == v else '' for v in (a, b, c, d)) + tuple(r[39:]) for r, a, b, c, d in zip(T_, qo, qv, qj, qjv)]      # the four P_*_how values of a row stand after its q values
    # every row of every table carries its motif in column 2: rows of a motif above MMAX belong to the extension and never enter a baseline table or the baseline BH
    _isext = lambda r: len(r[1]) > MMAX
    ALLT = dict(regions=REG, interruptions=INT, elements=ELE, element_copies=COP, compounds=CMP, tests=TST, controls=CTL, module_boundaries=JUN, element_members=MEMB, cluster_members=CMEM, long_breaks_rejected=REJ, long_breaks_over_cap=OVR)
    for nm, rows in ALLT.items():
        base = [r for r in rows if not _isext(r)]
        io.write_table(f'{OUT}/{G}_{nm}.tsv', _with_q(base) if nm == 'tests' else base, TAB.join(H[nm]))
    if EXT:
        for nm, rows in ALLT.items():
            ext = [r for r in rows if _isext(r)]
            io.write_table(f'{OUT}/{G}_ext79_{nm}.tsv', _with_q(ext) if nm == 'tests' else ext, TAB.join(H[nm]))
        CPT_EXT.finish(); print(f'{G}: extension tables {G}_ext79_<table>.tsv written ({len(runs_ext)} motifs of {MMAX + 1}-{EXT} bp; {sum(1 for r in ELE if _isext(r))} elements, {sum(1 for r in CMP if _isext(r))} blocks); status of every row: NOT promoted until ext79_validation.tsv validates its motif length', flush=True)
    CPT.finish()
    print(f'{G} done in {time.time() - t0:.0f}s -> {OUT} (checkpoint: {len(CPT)} motifs, {CPT.new} computed in this call)', flush=True)
