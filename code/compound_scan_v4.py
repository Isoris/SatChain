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
import sys, os, csv, re, math, random, collections, time
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
MODE = sys.argv[1] if len(sys.argv) > 1 else 'both'; TEST = MODE == 'test'; TEST_ARRAY = 'Mac_SAT01513'
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/compounds_v4' + (f'/test_{TEST_ARRAY}' if TEST else ''); os.makedirs(OUT, exist_ok=True); TAB = chr(9)
GEN = ['Mac'] if TEST else ['Gar', 'Mac'] if MODE == 'both' else [MODE]
MERGE, PAD, LONG, MATCH, NEST, MINCOPY, MINTOK, NSHUF, FL = 2000, 500, 40, 80.0, 90.0, 3, 12, 200, 15
NPOOL, NREP, LBINS = 4000, 3, (5, 9, 13, 21, 41)   # chance threshold (2026-11-20 c): largest cluster the whole clustering makes on shuffled interruptions (NREP replicates of up to NPOOL, scaled), per reference-length bin
MAXJ, JID, JLR, WIN, SIMPLE = 200, 90.0, 0.8, 5000, 0.70   # v3 fix 1: module boundary = long break <= MAXJ bp, not simple sequence (periodicity < SIMPLE), recurring within WIN bp at >= JID % (length ratio >= JLR)
NMAXJ, HSTOP = 10000, 20                            # v3 fix 2: sequential Monte-Carlo P for the joint order test
rng = random.Random(20261120)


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


def adaptive_P(stat, draw, n0=NSHUF, nmax=5000):
    """empirical P with more draws when it is small (P <= 0.02 after n0 -> up to nmax), so that multiple-testing correction is possible"""
    null = [draw() for _ in range(n0)]
    if (1 + sum(v >= stat for v in null)) / (len(null) + 1) <= 0.02: null += [draw() for _ in range(nmax - n0)]
    return (1 + sum(v >= stat for v in null)) / (len(null) + 1), float(np.median(null))


def seq_P(stat, draw, n0=NSHUF, nmax=NMAXJ, h=HSTOP):
    """v3: sequential Monte-Carlo P (Besag & Clifford 1991): draw until h null scores >= stat (P = h / draws) or nmax draws
    (P = (1 + hits) / (draws + 1), resolution 1/nmax for BH); at least h draws. Returns P, null median, draws. (n0 kept for the signature.)"""
    vals = []; ge = 0
    while len(vals) < nmax:
        v = draw(); vals.append(v); ge += v >= stat
        if ge >= h: return ge / len(vals), float(np.median(vals)), len(vals)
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


def build_blocks(tr, jx):
    """blocks = runs of tracts joined by gaps <= LONG or by recurring long breaks (jx keys = gap indices); returns [(tract list, [gap idx])]"""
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
    return dict(cands=cnt, cset=cands, mem=mem, x=x, tok=tok, aidx=aidx, score=sc, anchor=anc, modules=len(aidx), P=P, null_median=med, draws=nd)


def variant_order(mem, lab, top, tok, aidx, jpos, ints, fp, adaptive=True):
    """variant-position test on element 'top': module = junction module when the block has boundaries, else the anchor cut;
    slot = rank inside the module; statistic = carrier pairs in different modules at the same slot sharing a variant."""
    mods, slots, vars_ = [], [], []; slot_ct = collections.Counter(); astarts = [] if jpos else [ints[tok[a][1][0]]['start0'] for a in aidx]
    for i in mem:
        if lab[i] != top: continue
        m = ints[i]['mod'] if jpos else sum(1 for a in astarts if a <= ints[i]['start0'])
        slot_ct[m] += 1; mods.append(m); slots.append(slot_ct[m]); vars_.append(set(fp.get(i, ())))
    obs = slot_pairs(mods, slots, vars_) if len(set(mods)) >= 2 else 0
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
for G in GEN:
    t0 = time.time()
    fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
    chroms = [(c, v[0]) for c, v in fa.idx.items() if v[0] > 50000]; ctot = sum(l for _, l in chroms)
    def rand_window(n):
        x = rng.randrange(ctot)
        for c, l in chroms:
            if x < l: a = min(max(0, x), max(0, l - n)); return fa.get(c, a, a + n).upper()
            x -= l
    cat = list(csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB))
    if TEST:
        ta = [r for r in cat if r['array_id'] == TEST_ARRAY]; TCH = ta[0]['chrom']; TLO = min(int(r['start0']) for r in ta); THI = max(int(r['end']) for r in ta)
    runs = collections.defaultdict(list)
    for r in cat:
        f = r['family']
        if 'Micro' not in f and 'LowC' not in f: continue
        if TEST and not (r['chrom'] == TCH and int(r['end']) > TLO - MERGE and int(r['start0']) < THI + MERGE): continue
        m = canonical(primitive(f.split('_')[-1].upper())); runs[m].append((r['chrom'], int(r['start0']), int(r['end'])))
    REG, INT, ELE, COP, CMP, TST, CTL, JUN, MEMB, CMEM = [], [], [], [], [], [], [], [], [], []
    syn_t = pos_synthetic_tokens(); syn_s = collinearity(syn_t)[0]; syn_P = seq_P(syn_s, lambda: collinearity(rng.sample(syn_t, len(syn_t)))[0])
    for motif, rr in sorted(runs.items(), key=lambda kv: -len(kv[1])):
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
            X0 = max(0, a - PAD); X1 = b + PAD; s = fa.get(ch, X0, X1).upper(); L = len(s); REG.append((G, motif, rid, ch, X0, X1))
            tr, cand, jx, bl = run_breaks(s, p, rots, rrots, MINTRACT)
            jc['candidates'] += len(cand); jc['recurring'] += len(jx); jc['simple_excluded'] += len(long_breaks(tr)) - len(cand)
            if len(cand) >= 2:                             # NEG- for fix 1: bases shuffled in place; random genome window, same offsets
                jc['neg_candidates'] += len(cand)
                jc['neg_shuffled'] += len(recur([(k, a_, ''.join(rng.sample(s[a_:b_], b_ - a_))) for k, a_, b_ in cand]))
                w = rand_window(L)
                if w and len(w) == L: jc['neg_random_candidates'] += len(cand); jc['neg_random'] += len(recur([(k, a_, w[a_:b_]) for k, a_, b_ in cand if 'N' not in w[a_:b_] and periodicity(w[a_:b_]) < SIMPLE]))
            prev_end = 0
            for blk, bnd in bl:
                bid = len(blocks); jpos = [X0 + tr[k][1] for k in bnd]
                blocks.append(dict(bid=bid, rid=rid, chrom=ch, start0=X0 + blk[0][0], end=X0 + blk[-1][1], tracts=len(blk), subs=0, ints=0, jpos=jpos))
                for k in bnd:
                    g, n, iv = jx[k]; JUN.append((G, motif, bid, ch, X0 + tr[k][1], X0 + tr[k + 1][0], tr[k + 1][0] - tr[k][1], f'{G}_{motif}_J{rid}.{g}', n, 'yes' if iv else 'no', s[tr[k][1]:tr[k + 1][0]]))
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
        for r in ints: INT.append((G, motif, r['bid'], r['chrom'], r['start0'], r['end'], r['strand'], r['seq'], r['mod']))
        jrow = (jc['simple_excluded'], jc['candidates'], jc['recurring'], jc['neg_candidates'], jc['neg_shuffled'], jc['neg_random_candidates'], jc['neg_random'],
                f'{pos_syn[0]} block(s), {pos_syn[1]} boundaries', 'pass' if pos_syn == (1, 5) else 'FAIL', f'{neg_syn[0]} block(s), {neg_syn[1]} boundaries', 'pass' if neg_syn == (6, 0) else 'FAIL')
        if len(ints) < MINCOPY:
            for bk in blocks: CMP.append((G, motif, bk['bid'], bk['chrom'], bk['start0'], bk['end'], bk['end'] - bk['start0'], bk['tracts'], bk['subs'], bk['ints'], len(bk['jpos']) + 1, len(bk['jpos']), '', '', 'telomeric' if telo else ''))
            CTL.append((G, motif, len(ints)) + ('',) * 11 + jrow + ('', '', '', '', round(syn_P[0], 4)))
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
            row = [G, motif, bk['bid'], bk['chrom'], bk['start0'], bk['end'], len(bk['jpos']) + 1]
            x = []
            if typ:
                tok = tokens_of(mem, el_of); x = [t[0] for t in tok]
            sc = anc = None
            if len(x) >= MINTOK: sc, anc, aidx = collinearity(x)
            if anc is not None:
                P, nmed = adaptive_P(sc, lambda: collinearity(rng.sample(x, len(x)))[0])
                # variant order on the most common element: module = junction module (fix 1) when >= 2, else index of the anchor token before the copy
                top = cnt.most_common(1)[0][0]; nv, obs, vmed, Pv, src = variant_order(mem, el_of, top, tok, aidx, bk['jpos'], ints, fp)
                row += [len(mem), len(x), anc.split('_')[-1], len(aidx), round(sc, 2), round(nmed, 2), round(P, 4), top.split('_')[-1], nv, src, obs, round(float(vmed), 1), round(Pv, 4) if obs else '']
            elif typ and bk['jpos']:                       # v3: too few tokens for the order test, but junction modules allow the variant test
                top = cnt.most_common(1)[0][0]; nv, obs, vmed, Pv, src = variant_order(mem, el_of, top, None, None, bk['jpos'], ints, fp)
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
                nv, obs, vmed, Pv, src = variant_order(jt['mem'], lab, jtop, jt['tok'], jt['aidx'], bk['jpos'], ints, fp)
                row += [jtop.split('_')[-1], status[jtop], nv, src, obs, round(float(vmed), 1), round(Pv, 4) if obs else '']
            else:
                row += [''] * 19
            TST.append(tuple(row))
        jn_pass = sum(1 for j in jneg if j['P'] < 0.05)
        CTL.append((G, motif, len(seqs), len(fams), npass, len(neg), len(negf), negf_pass, len(shff), shf_pass, ry[0], round(ry[1], 1), ro[0], round(ro[1], 1)) + jrow +
                   (njoint, len(sper), len(jneg), jn_pass, round(syn_P[0], 4)))
        print(f'{G} ({motif})n: {len(rr)} runs, {len(regs)} regions, {len(blocks)} blocks, {len(ints)} short interruptions, {len(fams)} elements; {npass} above chance; '
              f'module boundaries: {jc["recurring"]}/{jc["candidates"]} long breaks recur (NEG- shuffled {jc["neg_shuffled"]}/{jc["neg_candidates"]}, random genome {jc["neg_random"]}/{jc["neg_random_candidates"]}; POS- synthetic {pos_syn}, NEG- synthetic {neg_syn}); '
              f'joint tests {njoint} (NEG- shuffled bases: {jn_pass}/{len(jneg)} pass P < 0.05); NEG- random genome {negf_pass}/{len(negf)}, NEG- shuffled {shf_pass}/{len(shff)}; POS- young {ry}, old {ro}; {time.time() - t0:.0f}s', flush=True)
    H = dict(regions=['genome', 'motif', 'region', 'chrom', 'start0', 'end'],
             interruptions=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'flank_strand', 'sequence_motif_reading', 'module_in_block'],
             elements=['genome', 'motif', 'element', 'copies', 'reference_bp', 'reference_sequence', 'median_divergence_pct_element_columns', 'p90_divergence_pct', 'share_identical', 'blocks_with_2plus_copies', 'chromosomes', 'merged_clusters', 'chance_threshold_copies', 'rule', 'status', 'note'],
             element_copies=['genome', 'motif', 'element', 'block', 'chrom', 'start0', 'end', 'flank_strand', 'cluster', 'divergence_pct', 'variants_position_ref>alt (negative = motif side before the element, >length = after)', 'sequence_motif_reading'],
             compounds=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'length_bp', 'tracts', 'point_changes', 'short_interruptions', 'modules', 'module_boundaries', 'compound_type', 'class', 'note'],
             module_boundaries=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'length_bp', 'junction_group', 'copies_in_group', 'inverted_match', 'sequence'],
             tests=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'modules', 'element_copies', 'tokens', 'anchor', 'module_copies', 'collinearity', 'shuffled_median', 'P_order', 'variant_element', 'variant_element_copies', 'variant_module_source', 'same_slot_shared_variant_pairs', 'shuffled_median_pairs', 'P_variant_order',
                    'joint_copies', 'joint_tokens', 'joint_candidates', 'joint_candidates_not_above_chance', 'joint_candidates_element:copies_in_block:genome_wide_status', 'joint_anchor', 'joint_anchor_status', 'joint_module_copies', 'joint_collinearity', 'joint_shuffled_median', 'P_joint_order', 'joint_shuffles',
                    'joint_variant_element', 'joint_variant_element_status', 'joint_variant_copies', 'joint_variant_module_source', 'joint_same_slot_shared_variant_pairs', 'joint_shuffled_median_pairs', 'P_joint_variant_order',
                    'q_order_BH', 'q_variant_order_BH', 'q_joint_order_BH', 'q_joint_variant_order_BH'],
             element_members=['genome', 'motif', 'element', 'copies', 'reference_bp', 'reference_sequence', 'member_cluster', 'member_copies', 'member_consensus', 'role', 'nested_offset_in_reference', 'nested_identity_pct'],
             cluster_members=['genome', 'motif', 'element', 'member_cluster', 'block', 'chrom', 'start0', 'end', 'flank_strand'],
             controls=['genome', 'motif', 'interruptions', 'clusters_3plus', 'elements_above_chance', 'NEG_random_genome_pieces', 'NEG_random_genome_clusters', 'NEG_random_genome_above_chance', 'NEG_shuffled_clusters', 'NEG_shuffled_above_chance', 'POS_young_recovered_of_60', 'POS_young_median_div', 'POS_old_recovered_of_60', 'POS_old_median_div',
                       'long_breaks_simple_sequence_excluded', 'long_breaks_candidates', 'long_breaks_recurring', 'NEG_breaks_candidates', 'NEG_breaks_shuffled_recurring', 'NEG_random_window_candidates', 'NEG_random_window_recurring', 'POS_synthetic_junction_array', 'POS_synthetic_result', 'NEG_synthetic_unrelated_junctions', 'NEG_synthetic_result',
                       'joint_tests', 'NEG_shuffled_blocks_with_candidates', 'NEG_shuffled_joint_tests', 'NEG_shuffled_joint_pass_P05', 'POS_synthetic_module_tokens_P'])
    qo = bh([r[13] if r[13] != '' else float('nan') for r in TST]); qv = bh([r[19] if r[19] != '' else float('nan') for r in TST]); qj = bh([r[30] if r[30] != '' else float('nan') for r in TST]); qjv = bh([r[38] if r[38] != '' else float('nan') for r in TST])
    TST = [r + tuple(round(v, 4) if v == v else '' for v in (a, b, c, d)) for r, a, b, c, d in zip(TST, qo, qv, qj, qjv)]
    for nm, rows in dict(regions=REG, interruptions=INT, elements=ELE, element_copies=COP, compounds=CMP, tests=TST, controls=CTL, module_boundaries=JUN, element_members=MEMB, cluster_members=CMEM).items():
        io.write_table(f'{OUT}/{G}_{nm}.tsv', rows, TAB.join(H[nm]))
    print(f'{G} done in {time.time() - t0:.0f}s -> {OUT}', flush=True)
