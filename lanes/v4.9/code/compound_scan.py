"""compound_scan.py (2026-11-20; genome-wide version of sequence_interruptions.py + compound_elements.py + element_collinearity.py +
element_variants.py, for ANY simple-sequence motif (motif)n). Prototype for the satDNA definition work (author decisions 2026-11-20):
 COMPOUND = a (motif)n region broken again and again by the same short sequence (ELEMENT). Compounds of one (motif)n are classified by
 their elements; elements are compared by the POSITIONS of their differences (short sequences: positions, not percent).
Steps (per genome, per primitive motif):
 0. Regions: v4.9 runs of record of simple-sequence families (family name contains Micro or LowC; motif from the name, reduced to its
    primitive unit and canonical form: ACAC -> AC; GT = AC on the other strand), merged within 2 kb, padded by 500 bp.
 1. Tracts: base i is in a tract when s[i] == s[i+p] and s[i:i+p] is a rotation of the motif (+) or of its reverse complement (-);
    tracts >= max(12, 4p) bp. Gaps between tracts: <= max(4, p+1) bp = point change; up to 40 bp = short interruption; longer = block end.
    Interruptions are stored in the motif's + reading (reverse-complemented when the flanking tracts are on the - strand).
 2. Elements (per motif, whole genome; 2026-11-20 b: an element must be above chance: Poisson P < PMAX of its copy count against the
    copies expected from the real interruptions with their bases shuffled; only those build compounds; BH q-values on the tests): greedy centroid clustering (>= 80 % global identity over the longer sequence, k-mer prefilter),
    clusters with consensuses >= 80 % alike merged, then NESTED merge: an element whose consensus lies inside a longer one (>= 90 % of the
    shorter, length ratio >= 0.5) joins it (Mac LG22 424-427 kb: AAGCTGTGC inside CTGTGTAAGCTGTGC). Element = >= 3 copies.
 3. Variant fingerprints: reference = 6 bp of motif + longest consensus + 6 bp of motif; each copy +- 15 bp aligned (edlib HW); a variant
    = (reference column, base). Element divergence = variants on the element columns / element length (flank columns reported apart).
 4. Compounds = blocks with >= 2 copies of one element; type = elements with >= 2 copies.
 5. Tests for compounds with >= MINTOK element tokens (consecutive copies of one element collapsed into a token):
    order: string cut before an anchor element (best of all elements with >= 3 tokens) into module copies; mean pairwise token-alignment
    score per token; NEG- same tokens shuffled (NSHUF); variant order: for the most common element, pairs of copies in different module
    copies at the same slot sharing a variant; NEG- slots shuffled within module copies (NSHUF).
 Controls on element calling: NEG- random genome pieces outside the blocks with the lengths of the interruptions (same clustering);
 POS- synthetic 25-bp elements, 60 copies at 2 % and 60 at 15 % substitutions, clustered with the real interruptions of the motif.
Outputs F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/compounds_v1/<G>_{regions,interruptions,elements,element_copies,
compounds,tests,controls}.tsv and summary figures. usage: compound_scan.py [Gar|Mac|both]   (no other arguments; paths auto-resolved)"""
import sys, os, csv, re, math, random, collections, time
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'; OUT = f'{V9}/extras/compounds_v2'; os.makedirs(OUT, exist_ok=True); TAB = chr(9)
GEN = ['Gar', 'Mac'] if len(sys.argv) < 2 or sys.argv[1] == 'both' else [sys.argv[1]]
MERGE, PAD, LONG, MATCH, NEST, MINCOPY, MINTOK, NSHUF, FL = 2000, 500, 40, 80.0, 90.0, 3, 12, 200, 15
NPOOL, NREP, LBINS = 4000, 3, (5, 9, 13, 21, 41)   # chance threshold (2026-11-20 c): largest cluster the whole clustering makes on shuffled interruptions (NREP replicates of up to NPOOL, scaled), per reference-length bin; a per-copy Poisson null was too lenient (70/107 shuffled clusters passed)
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


def cluster(seqs):
    """greedy centroid clustering with a k-mer prefilter, consensus merge, nested merge; returns list of (reference, [indices], {index: called_as})"""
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
    singles = [c for c in cents if len(c[1]) < 2]
    cons = [consensus(c, [seqs[i] for i in idx]) for c, idx in cl]
    changed = True
    while changed:                                                      # consensus merge
        changed = False
        for i in range(len(cl)):
            for j in range(i + 1, len(cl)):
                if cl[i][1] and cl[j][1] and gid(cons[i], cons[j]) >= MATCH:
                    cl[i][1] += cl[j][1]; cl[j][1] = []; changed = True
        keep = [k for k in range(len(cl)) if cl[k][1]]; cl = [cl[k] for k in keep]
        cons = [consensus(c, [seqs[i] for i in idx]) for c, idx in cl]
    for c, (cc, idx) in zip(cons, cl): cc_ = c
    fams = [[cons[k], list(cl[k][1]), {i: f'c{k}' for i in cl[k][1]}] for k in range(len(cl))]
    fams.sort(key=lambda f: -len(f[0]))                                # nested merge: shorter into longer
    for a in range(len(fams)):
        for b in range(a + 1, len(fams)):
            sh, lo = fams[b][0], fams[a][0]
            if not fams[b][1] or not fams[a][1] or len(sh) / len(lo) < 0.5: continue
            if 100 * (1 - edlib.align(sh, lo, mode='HW')['editDistance'] / len(sh)) >= NEST:
                fams[a][1] += fams[b][1]; fams[a][2].update(fams[b][2]); fams[b][1] = []
    fams = [f for f in fams if len(f[1]) >= MINCOPY]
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
    n, m = len(a), len(b); H = np.zeros((n + 1, m + 1)); H[:, 0] = np.arange(n + 1) * GP; H[0, :] = np.arange(m + 1) * GP
    for i in range(1, n + 1):
        for j in range(1, m + 1): H[i, j] = max(H[i - 1, j - 1] + (MA if a[i - 1] == b[j - 1] else MI), H[i - 1, j] + GP, H[i, j - 1] + GP)
    return H[n, m]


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


def match_count(ref, pool):
    """copies in pool matching ref under the clustering rule (global identity >= MATCH over the longer)"""
    return sum(1 for q in pool if gid(q, ref) >= MATCH)


def pois_sf(k, lam):
    """P(X >= k), X ~ Poisson(lam)"""
    if k <= 0: return 1.0
    if lam <= 0: return 0.0
    term = math.exp(-lam); c = term
    for i in range(1, k): term *= lam / i; c += term
    return max(0.0, 1 - c)


def element_P(ref, n_obs, pool):
    """significance of an element: observed copies versus copies expected by chance in a composition-matched pool (bases of the real
    interruptions shuffled), scaled to the number of real interruptions"""
    lam = match_count(ref, pool) * (NREAL / len(pool)) if pool else 0.0
    return lam, pois_sf(n_obs, lam)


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


for G in GEN:
    t0 = time.time()
    fa = io.Fasta(f'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa')
    runs = collections.defaultdict(list)
    for r in csv.DictReader(open(f'{V9}/run/cat59/59_catalogue_{G}.tsv'), delimiter=TAB):
        f = r['family']
        if 'Micro' not in f and 'LowC' not in f: continue
        m = canonical(primitive(f.split('_')[-1].upper())); runs[m].append((r['chrom'], int(r['start0']), int(r['end'])))
    REG, INT, ELE, COP, CMP, TST, CTL = [], [], [], [], [], [], []
    for motif, rr in sorted(runs.items(), key=lambda kv: -len(kv[1])):
        p = len(motif); rots = {motif[i:] + motif[:i] for i in range(p)}; rc_ = sq.rc(motif); rrots = {rc_[i:] + rc_[:i] for i in range(p)}
        MINTRACT, POINT = max(12, 4 * p), max(4, p + 1); telo = motif in (canonical('TTAGGG'),)
        # 0. regions
        regs = []
        for ch, a, b in sorted(rr):
            if regs and regs[-1][0] == ch and a - regs[-1][2] <= MERGE: regs[-1][2] = max(regs[-1][2], b)
            else: regs.append([ch, a, b])
        ints, blocks, outside = [], [], []
        for rid, (ch, a, b) in enumerate(regs):
            X0 = max(0, a - PAD); X1 = b + PAD; s = fa.get(ch, X0, X1).upper(); L = len(s); REG.append((G, motif, rid, ch, X0, X1))
            st = np.zeros(L, np.int8)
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
                if e - i >= MINTRACT:
                    if tr and i <= tr[-1][1] and tr[-1][2] == st[i]: tr[-1][1] = max(tr[-1][1], e)
                    else: tr.append([i, e, int(st[i])])
                i = j
            bl = []
            for t in tr:
                if bl and t[0] - bl[-1][-1][1] <= LONG: bl[-1].append(t)
                else: bl.append([t])
            prev_end = 0
            for blk in bl:
                bid = len(blocks); blocks.append(dict(bid=bid, rid=rid, chrom=ch, start0=X0 + blk[0][0], end=X0 + blk[-1][1], tracts=len(blk), subs=0, ints=0))
                if blk[0][0] - prev_end > 60: outside.append((ch, X0 + prev_end, X0 + blk[0][0]))
                prev_end = blk[-1][1]
                for x, y in zip(blk, blk[1:]):
                    g0, g1 = x[1], y[0]; n = g1 - g0
                    if n <= 0: continue
                    if n <= POINT: blocks[bid]['subs'] += 1; continue
                    strand = '+' if x[2] + y[2] > 0 else '-' if x[2] + y[2] < 0 else 'mixed'
                    q = s[g0:g1]; ints.append(dict(bid=bid, chrom=ch, start0=X0 + g0, end=X0 + g1, strand=strand, seq=sq.rc(q) if strand == '-' else q)); blocks[bid]['ints'] += 1
        for r in ints: INT.append((G, motif, r['bid'], r['chrom'], r['start0'], r['end'], r['strand'], r['seq']))
        if len(ints) < MINCOPY:
            for bk in blocks: CMP.append((G, motif, bk['bid'], bk['chrom'], bk['start0'], bk['end'], bk['end'] - bk['start0'], bk['tracts'], bk['subs'], bk['ints'], '', '', 'telomeric' if telo else ''))
            continue
        # 2. elements
        seqs = [r['seq'] for r in ints]; fams = cluster(seqs); NREAL = len(seqs); THR = chance_thresholds(seqs, NREAL); THRB = block_thresholds(ints)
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
        shb = shuffled(seqs); shbf = cluster(shb)                                                  # independent full-size shuffle: NEG- check of the block rule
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
        CTL.append((G, motif, len(seqs), len(fams), npass, len(neg), len(negf), negf_pass, len(shff), shf_pass, ry[0], round(ry[1], 1), ro[0], round(ro[1], 1)))
        # 3. variant fingerprints
        el_of = {}; fp = {}
        for k, (ref, idx, called) in enumerate(fams, 1):
            lam, ok = fstat[k - 1]
            name = f'{G}_{motif}_E{k}'; R = (motif * 6)[:6] + ref + (motif * 6)[:6]; ecol = range(6, 6 + len(ref)); dv = []
            for i in idx:
                r = ints[i]; w = fa.get(r['chrom'], r['start0'] - FL, r['end'] + FL).upper(); w = sq.rc(w) if r['strand'] == '-' else w
                cols = columns(R, w); var = tuple((c, cols[c]) for c in range(min(len(R), len(cols))) if cols[c] != R[c])
                if ok: el_of[i] = name
                fp[i] = var; d = 100 * sum(1 for c, _ in var if c in ecol) / len(ref); dv.append(d)
                COP.append((G, motif, name, r['bid'], r['chrom'], r['start0'], r['end'], r['strand'], called.get(i, ''), round(d, 1), ';'.join(f'{c - 5 if c >= 6 else c - 6}{R[c]}>{b}' for c, b in var), r['seq']))
            bl_ = collections.Counter(ints[i]['bid'] for i in idx)
            ELE.append((G, motif, name, len(idx), len(ref), ref, round(float(np.median(dv)), 1), round(float(np.percentile(dv, 90)), 1), round(float(np.mean([d == 0 for d in dv])), 2),
                        sum(1 for v in bl_.values() if v >= 2), len({ints[i]['chrom'] for i in idx}), len({called.get(i) for i in idx}), lam, 'genome-wide copies > chance threshold OR copies in one block > chance threshold (length bin)', 'element' if ok else 'not above chance', 'telomeric' if telo else ''))
        # 4-5. compounds and tests
        per = collections.defaultdict(list)
        for i, r in enumerate(ints):
            if i in el_of: per[r['bid']].append(i)
        for bk in blocks:
            mem = sorted(per.get(bk['bid'], []), key=lambda i: ints[i]['start0']); cnt = collections.Counter(el_of[i] for i in mem)
            typ = '+'.join(e.split('_')[-1] for e, v in cnt.most_common() if v >= 2)
            CMP.append((G, motif, bk['bid'], bk['chrom'], bk['start0'], bk['end'], bk['end'] - bk['start0'], bk['tracts'], bk['subs'], bk['ints'], typ, 'compound' if typ else 'interrupted (motif)n' if bk['ints'] else 'plain (motif)n', 'telomeric' if telo else ''))
            if not typ: continue
            tok = []
            for i in mem:
                if tok and tok[-1][0] == el_of[i]: tok[-1][1].append(i)
                else: tok.append([el_of[i], [i]])
            x = [t[0] for t in tok]
            if len(x) < MINTOK: continue
            sc, anc, aidx = collinearity(x)
            if anc is None: continue
            P, nmed = adaptive_P(sc, lambda: collinearity(rng.sample(x, len(x)))[0]); null = [nmed]
            # variant order on the most common element: module = index of the anchor token before the copy
            top = cnt.most_common(1)[0][0]; mods, slots, vars_ = [], [], []; slot_ct = collections.Counter()
            astarts = [tok[a][1][0] for a in aidx]
            for i in mem:
                if el_of[i] != top: continue
                m = sum(1 for a in astarts if ints[a]['start0'] <= ints[i]['start0']); slot_ct[m] += 1; mods.append(m); slots.append(slot_ct[m]); vars_.append(set(fp[i]))
            obs = slot_pairs(mods, slots, vars_) if len(set(mods)) >= 2 else 0
            if obs: Pv, vmed = adaptive_P(obs, lambda: slot_pairs(mods, shuffle_within(mods, slots), vars_)); vn = [vmed]
            else: Pv, vn = float('nan'), [0]
            TST.append((G, motif, bk['bid'], bk['chrom'], bk['start0'], bk['end'], len(mem), len(x), anc.split('_')[-1], len(aidx), round(sc, 2), round(float(np.median(null)), 2), round(P, 4),
                        top.split('_')[-1], len(mods), obs, round(float(np.median(vn)), 1), round(Pv, 4) if obs else ''))
        print(f'{G} ({motif})n: {len(rr)} runs, {len(regs)} regions, {len(blocks)} blocks, {len(ints)} short interruptions, {len(fams)} elements; {npass} above chance; NEG- random genome {negf_pass}/{len(negf)} clusters above chance, NEG- shuffled {shf_pass}/{len(shff)}; POS- young {ry}, old {ro}; {time.time() - t0:.0f}s', flush=True)
    H = dict(regions=['genome', 'motif', 'region', 'chrom', 'start0', 'end'],
             interruptions=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'flank_strand', 'sequence_motif_reading'],
             elements=['genome', 'motif', 'element', 'copies', 'reference_bp', 'reference_sequence', 'median_divergence_pct_element_columns', 'p90_divergence_pct', 'share_identical', 'blocks_with_2plus_copies', 'chromosomes', 'merged_clusters', 'chance_threshold_copies', 'rule', 'status', 'note'],
             element_copies=['genome', 'motif', 'element', 'block', 'chrom', 'start0', 'end', 'flank_strand', 'cluster', 'divergence_pct', 'variants_position_ref>alt (negative = motif side before the element, >length = after)', 'sequence_motif_reading'],
             compounds=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'length_bp', 'tracts', 'point_changes', 'short_interruptions', 'compound_type', 'class', 'note'],
             tests=['genome', 'motif', 'block', 'chrom', 'start0', 'end', 'element_copies', 'tokens', 'anchor', 'module_copies', 'collinearity', 'shuffled_median', 'P_order', 'variant_element', 'variant_element_copies', 'same_slot_shared_variant_pairs', 'shuffled_median_pairs', 'P_variant_order', 'q_order_BH', 'q_variant_order_BH'],
             controls=['genome', 'motif', 'interruptions', 'clusters_3plus', 'elements_above_chance', 'NEG_random_genome_pieces', 'NEG_random_genome_clusters', 'NEG_random_genome_above_chance', 'NEG_shuffled_clusters', 'NEG_shuffled_above_chance', 'POS_young_recovered_of_60', 'POS_young_median_div', 'POS_old_recovered_of_60', 'POS_old_median_div'])
    qo = bh([r[12] for r in TST]); qv = bh([r[17] if r[17] != '' else float('nan') for r in TST])
    TST = [r + (round(a, 4), round(b, 4) if b == b else '') for r, a, b in zip(TST, qo, qv)]
    for nm, rows in dict(regions=REG, interruptions=INT, elements=ELE, element_copies=COP, compounds=CMP, tests=TST, controls=CTL).items():
        io.write_table(f'{OUT}/{G}_{nm}.tsv', rows, TAB.join(H[nm]))
    print(f'{G} done in {time.time() - t0:.0f}s -> {OUT}', flush=True)
