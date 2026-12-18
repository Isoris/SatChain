"""n11_module_sharing.py (stages n11 and n12; 2026-12-18, lane WL143): is a MODULE shared, not only one element? Unrelated loci often share one
element, so the comparison is made at growing scales:
  A one element   B two different elements   C three   D the most frequent element of the largest compound
  E two different elements next to each other in the same order and relative strand   F an unbroken common series of >= 3 steps
Repeats of one element in a row are one step; a series holds >= 2 different elements; either direction of a locus is read.
  chromosomes (n11)  loci of ONE genome that share a series of 2-5 steps with a locus on another chromosome, with >= 2 and with >= 3 different elements. Expected,
                     two shuffles inside each block: STEPS, main (keeps the content of every block AND its number of steps: no step may land beside
                     an equal one); COPIES, secondary (breaks up runs of one element and so makes more steps than the block has). A shuffle of the
                     steps WITHOUT that rule shortens the series and calls too much: not used (found on 18 Dec 2026).
                     COMBINATIONS (order ignored): loci with a block that holds >= 3 or 4 entries which one block on another chromosome holds too;
                     null: entries exchanged between blocks of one host motif, every block keeps its number of entries and every entry its number
                     of blocks. Also with alike entries merged (20 %, or one inside the other). Segmental duplication is not excluded.
  species (n12)      corresponding loci of TWO genomes (found from both flanks, never from the elements) against loci on other chromosomes with the
                     same host motif and class of element number (reference 1), and also the same class of chromosome-end distance (reference 2).
                     95 % interval: bootstrap over the chromosomes of the first genome. Order beyond content: copies of the partner shuffled.
                     Positive control: a locus against itself with 30 % of its copies lost. Descriptive: one haplotype per species; no age, gain or loss.
                     Score D takes the last block and token by name on a tie; random ties moved it between 9 and 16 pairs (mean 12; 4.0 expected).
usage: python -B -P -X utf8 code/n_series/n11_module_sharing.py chromosomes --inventory <n00> --out-dir <dir> --genomes Gar Mac [--copy-groups <tsv> --annotation-label <text>]
       ... species --inventory <n00> --out-dir <dir> --genomes Gar Mac --paf <PAF, first genome = query, second = target> --fasta Gar=<fasta with .fai> Mac=<fasta with .fai>"""
import argparse, collections, os, random, sys, time
from bisect import bisect_left
import edlib
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from n_series import copy_groups as CG
from n_series.common import CHECK_COLUMNS, check_row, log_to, read_tsv, write_tsv
FLANK, MAPQ, MIN_ALN, MAX_EXTRA, MIN_REF, SHARE = 20_000, 20, 1_000, 100_000, 10, .2
KINDS = [(2, 2), (3, 2), (4, 2), (5, 2), (3, 3), (4, 3), (5, 3)]      # (steps, different elements): two elements in turn (A B A B) can arise on each chromosome alone, three or more hardly
SCORES = ['A one element', 'B two different elements', 'C three different elements', 'D main element of the compound', 'E two in order', 'F three in order']


def similar(a, b, share=SHARE):
    """same element: length difference and edits within 20 % of the longer (at least 1 edit)"""
    lim = max(1, int(share * max(len(a), len(b)))); return abs(len(a) - len(b)) <= lim and edlib.align(a, b, task='distance', k=lim)['editDistance'] >= 0


def steps(items):
    o = []
    for x in items:
        if not o or o[-1] != x: o.append(x)
    return o


def flip(v): return [(t, '-' if s == '+' else '+') for t, s in reversed(v)]


def matching(a, b, sm):
    """size of the largest one-to-one set of shared elements; sm[u] = the elements of the other locus that count as u"""
    b = set(b); own = {}
    def go(u, seen):
        for w in sorted(sm.get(u, set()) & b):
            if w not in seen:
                seen.add(w)
                if w not in own or go(own[w], seen): own[w] = u; return True
        return False
    return sum(go(u, set()) for u in a)


def series(a, b, sm):
    """longest common unbroken series of steps with >= 2 different elements on both sides, either direction (0 = none)"""
    top = 0
    for c in (b, flip(b)):
        prev = {}
        for i, (t, s) in enumerate(a):
            cur = {}; ok = sm.get(t, ())
            for j, (u, q) in enumerate(c):
                if s == q and u in ok:
                    n = cur[j] = prev.get(j - 1, 0) + 1
                    if n > top and len({x for x, _ in a[i - n + 1:i + 1]}) > 1 and len({x for x, _ in c[j - n + 1:j + 1]}) > 1: top = n
            prev = cur
    return top


class Loci:
    """the annotated copies of one or more genomes, per locus"""
    def __init__(s, inv, groups, genomes):
        s.items, s.motif, s.ref, s.genome, s.info, s.main, s.entry = collections.defaultdict(list), {}, {}, {}, {}, {}, {}; comp = collections.defaultdict(lambda: collections.defaultdict(collections.Counter))
        blk = {r['copy_id']: (r['block'], r['block_class']) for r in read_tsv(f'{inv}/E_copies.tsv.gz')}
        for r in read_tsv(f'{inv}/E_loci.tsv'):
            if r['haplotype'] in genomes: s.info[r['locus_id']] = (r['haplotype'], r['chrom'], int(r['start0']), int(r['end']))
        for c in CG.load_copies(inv, groups):
            t = c['token']
            if not t or c['haplotype'] not in genomes: continue
            b, k = blk[c['copy_id']]; s.items[c['locus_id']].append((c['start0'], c['end'], b, (t, c['strand']))); s.motif[t] = c['host_motif']; s.ref[t] = c['ref']; s.genome[t] = c['haplotype']; s.entry[t] = c['entry_id']
            if k == 'compound': comp[c['locus_id']][(c['host_motif'], b)][t] += 1
        for v in s.items.values(): v.sort()
        s.elements = {x: collections.Counter(i[3][0] for i in v) for x, v in s.items.items()}; s.steps = {x: steps([i[3] for i in v]) for x, v in s.items.items()}
        for x, c in comp.items(): k = max(c, key=lambda k: (sum(c[k].values()), k)); s.main[x] = max(c[k], key=lambda t: (c[k][t], t))
    def motifs(s, x): return frozenset(s.motif[t] for t in s.elements[x])


def order_shuffle(v, rng, moves):
    """`moves` random changes of the order of steps, in place: two steps swapped or a stretch turned round, only when no step comes to lie beside an
    equal one. Content and number of steps are kept; the moves are symmetric, so every order that can be reached is equally likely"""
    n = len(v)
    if n < 2: return v
    for _ in range(moves):
        i, j = sorted((rng.randrange(n), rng.randrange(n)))
        if i == j: continue
        if rng.random() < .5:
            x, y = v[i], v[j]
            if x == y: continue
            v[i], v[j] = y, x
            if any(0 <= k < n - 1 and v[k] == v[k + 1] for k in (i - 1, i, j - 1, j)): v[i], v[j] = x, y
        elif not (i and v[i - 1] == v[j]) and not (j < n - 1 and v[j + 1] == v[i]): v[i:j + 1] = v[i:j + 1][::-1]
    return v


def shared_series(seq, chrom, entry):
    """per (steps, different elements) of KINDS: the series that loci of two chromosomes hold -> {series: loci}. From three different elements on,
    two forms of one library entry (entry: token -> entry) count once"""
    W = {k: collections.defaultdict(set) for k in KINDS}
    for l, v in seq.items():
        for L in {L for L, _ in KINDS}:
            for i in range(len(v) - L + 1):
                w = tuple(v[i:i + L]); n = len({t for t, _ in w})
                if n < 2: continue
                w = min(w, tuple(flip(w))); W[(L, 2)][w].add(l)
                if n > 2 and (L, 3) in W and len({entry[t] for t, _ in w}) > 2: W[(L, 3)][w].add(l)
    return {k: {w: ls for w, ls in d.items() if len(ls) > 1 and len({chrom[l] for l in ls}) > 1} for k, d in W.items()}


def combinations(B, chrom, ks=(3, 4)):
    """B: (locus, block, host motif) -> set of entries. Loci with a block that shares >= k entries with ONE block on another chromosome, per k"""
    by = collections.defaultdict(list); hit = {k: set() for k in ks}
    for b, s in B.items():
        for e in s: by[e].append(b)
    for b, s in B.items():
        if len(s) < min(ks): continue
        m = max(collections.Counter(o for e in s for o in by[e] if chrom[o[0]] != chrom[b[0]]).values(), default=0)
        for k in ks:
            if m >= k: hit[k].add(b[0])
    return [len(hit[k]) for k in ks]


def trade(B, pools, rng, n):
    """curveball trades, in place: two blocks of one pool exchange entries that only one of them holds; sizes of blocks and of entries are kept"""
    for p in pools:
        if len(p) < 2: continue
        for _ in range(n * len(p)):
            a, b = rng.sample(p, 2); x, y = B[a], B[b]; u, v = sorted(x - y), sorted(y - x)
            if u and v: w = u + v; rng.shuffle(w); c = x & y; B[a] = c | set(w[:len(u)]); B[b] = c | set(w[len(u):])


def alike(D):
    """entry -> representative of the entries that are alike (similar(), or one inside the other; chained), per host motif"""
    ref, mot = {}, {}
    for t, e in D.entry.items():
        mot[e] = D.motif[t]
        if e not in ref or t == e: ref[e] = D.ref[t]
    par = {e: e for e in ref}; E = sorted(ref)
    def top(x):
        while par[x] != x: x = par[x]
        return x
    for i, a in enumerate(E):
        for b in E[i + 1:]:
            if mot[a] == mot[b] and (similar(ref[a], ref[b]) or ref[a] in ref[b] or ref[b] in ref[a]): par[top(a)] = top(b)
    return {e: top(e) for e in E}


def shared_combinations(D, g, chrom, draws, seed, lab):
    rows = []; same = alike(D)
    for name, f in (('every entry', {e: e for e in same}), ('alike entries merged', same)):
        B = collections.defaultdict(set)
        for x, v in D.items.items():
            for _, _, b, (t, _s) in v: B[(x, b, D.motif[t])].add(f[D.entry[t]])
        pools = collections.defaultdict(list); rng = random.Random(seed); Z = []; o = combinations(B, chrom)
        for b in B: pools[b[2]].append(b)
        for k in range(draws): trade(B, pools.values(), rng, 10 if k == 0 else 2); Z.append(combinations(B, chrom))
        for i, k in enumerate((3, 4)): z = [r[i] for r in Z]; rows.append(dict(haplotype=g, entries=name, shared_at_least=k, loci=len(D.items), observed=o[i], expected=round(sum(z) / len(z), 2), highest=max(z), P=round((1 + sum(v >= o[i] for v in z)) / (len(z) + 1), 5), annotation=lab))
    return rows


def n_loci(found): return len(set().union(*found.values())) if found else 0


def chromosomes(a, log):
    rows, found, comb, rng = [], [], [], random.Random(a.seed); lab = CG.label_of(a); bad = 0
    for g in a.genomes:
        D = Loci(a.inventory, a.copy_groups, {g}); chrom = {x: D.info[x][1] for x in D.items}; blocks = {}
        for x, v in D.items.items():
            b = []
            for i in v:
                if not b or b[-1][0] != i[2]: b.append((i[2], []))
                b[-1][1].append(i[3])
            blocks[x] = [q for _, q in b]
        obs = shared_series(D.steps, chrom, D.entry); null = collections.defaultdict(list); chain = {x: [steps(q) for q in v] for x, v in blocks.items()}; size = {x: [len(q) for q in v] for x, v in chain.items()}
        for k in range(a.draws):
            for v in chain.values():
                for q in v: order_shuffle(q, rng, (20 if k == 0 else 3) * len(q))      # one chain of orders per block: 20 moves per step to leave the observed order, then 3 between draws
            for m, q in (('steps inside each block', {x: steps([i for b in v for i in b]) for x, v in chain.items()}), ('copies inside each block', {x: steps([i for b in v for i in rng.sample(b, len(b))]) for x, v in blocks.items()})):
                for kind, f in shared_series(q, chrom, D.entry).items(): null[(m, *kind)].append(n_loci(f))
        bad += sum([len(steps(q)) for q in v] != size[x] for x, v in chain.items())
        for (m, L, d), z in null.items():
            n = n_loci(obs[(L, d)]); rows.append(dict(haplotype=g, steps=L, different_at_least=d, shuffled=m, loci=len(D.items), observed=n, expected=round(sum(z) / len(z), 2), lowest=min(z), highest=max(z), P=round((1 + sum(x >= n for x in z)) / (len(z) + 1), 5), annotation=lab))
            log(*list(rows[-1].values())[:-1])
        for (L, d), f in obs.items():
            for w, ls in f.items():
                if d == 2: found.append(dict(haplotype=g, steps=L, different_entries=len({D.entry[t] for t, _ in w}), chromosomes=len({chrom[x] for x in ls}), series=' '.join(t + s for t, s in w), loci=';'.join(sorted(ls)), annotation=lab))
        comb += shared_combinations(D, g, chrom, a.draws, a.seed, lab)
        for r in comb[-4:]: log(*list(r.values())[:-1])
    write_tsv(f'{a.out_dir}/N11_combinations.tsv', comb, 'haplotype entries shared_at_least loci observed expected highest P annotation'.split())
    found.sort(key=lambda r: (r['haplotype'], -r['steps'], -r['chromosomes'], r['series']))
    write_tsv(f'{a.out_dir}/N11_summary.tsv', rows, 'haplotype steps different_at_least shuffled loci observed expected lowest highest P annotation'.split()); write_tsv(f'{a.out_dir}/N11_series.tsv', found, 'haplotype steps different_entries chromosomes series loci annotation'.split())
    return [check_row('series_on_two_chromosomes', 'all', len(found), sum(r['chromosomes'] < 2 for r in found), f'{a.draws} shuffles, seed {a.seed}'), check_row('shuffle_keeps_number_of_steps', 'all', len(a.genomes), bad, 'every block, after the last draw')]


class Corresponding:
    """position in the second genome of a locus of the first, from the alignments on both of its sides"""
    def __init__(s, paf):
        s.aln = collections.defaultdict(list)
        with open(paf, encoding='utf-8') as fh:
            for line in fh:
                f = line[:400].split('\t', 17)
                if int(f[11]) >= MAPQ and int(f[3]) - int(f[2]) >= MIN_ALN and 'tp:A:P' in line[:400]: s.aln[f[0]].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8])))
        for v in s.aln.values(): v.sort()
        s.longest = max((b - a for v in s.aln.values() for a, b, *_ in v), default=0)

    def near(s, ch, lo, hi):
        v = s.aln.get(ch, []); i = bisect_left(v, (lo - s.longest,)); out = []
        while i < len(v) and v[i][0] < hi:
            if v[i][1] > lo: out.append(v[i])
            i += 1
        return out

    def find(s, ch, b, e):
        A, B = s.near(ch, b - FLANK, b), s.near(ch, e, e + FLANK); top = None
        if not A or not B: return ('ONE_FLANK' if A or B else 'NO_FLANK'), None
        def proj(a, x): q0, q1, st, _, t0, t1 = a; f = (min(max(x, q0), q1) - q0) / (q1 - q0); return t0 + f * (t1 - t0) if st == '+' else t1 - f * (t1 - t0)
        for l in A:
            for r in B:
                if l[2:4] != r[2:4]: continue
                x, y = proj(l, b), proj(r, e); gap = y - x if l[2] == '+' else x - y
                if -5000 <= gap <= e - b + MAX_EXTRA:
                    k = (max(0, b - l[1]) + max(0, r[0] - e), abs(gap - (e - b)))
                    if top is None or k < top[0]: top = (k, (l[3], int(min(x, y)), int(max(x, y))))
        return ('BOTH_FLANKS', top[1]) if top else ('FLANKS_DISAGREE', None)


def species(a, log):
    if len(a.genomes) != 2 or not a.paf: sys.exit('!! n12 needs exactly two genomes and an alignment (--paf; first genome = query, second = target; settings n_species_paf)')
    g1, g2 = a.genomes; D = Loci(a.inventory, a.copy_groups, {g1, g2}); cor = Corresponding(a.paf); E, M = D.elements, D.main; fa = dict(x.split('=', 1) for x in a.fasta); size = {}
    with open(fa[g2] + '.fai', encoding='utf-8') as fh:
        for l in fh: size[l.split('\t')[0]] = int(l.split('\t')[1])
    by = collections.defaultdict(list)
    for t in D.motif: by[(D.genome[t], D.motif[t])].append(t)
    sm = {t: {u for u in by[(g2, D.motif[t])] if similar(D.ref[t], D.ref[u])} for t in D.motif if D.genome[t] == g1}; log('elements of', g1, 'with a similar element in', g2, sum(map(bool, sm.values())), 'of', len(sm))
    cls = lambda k: 1 if k == 1 else 2 if k <= 3 else 3; fine = lambda k: k if k <= 3 else 4 if k <= 5 else 5
    def end(x): _, c, b, e = D.info[x]; d = min(b, size[c] - e); return 0 if d < 1e6 else 1 if d < 5e6 else 2
    def score(x, y, m=sm):
        n = matching(E[x], E[y], m)
        if not n: return (0,) * 6
        r = series(D.steps[x], D.steps[y], m) if n > 1 else 0; return 1, int(n > 1), int(n > 2), int(x in M and y in M and M[y] in m.get(M[x], ())), int(r > 1), int(r > 2)
    nd = lambda x, y: min(len(E[x]), len(E[y])); can = [lambda x, y: True, lambda x, y: nd(x, y) > 1, lambda x, y: nd(x, y) > 2, lambda x, y: x in M and y in M, lambda x, y: nd(x, y) > 1, lambda x, y: nd(x, y) > 1 and min(len(D.steps[x]), len(D.steps[y])) > 2]
    ref1, ref2, on = collections.defaultdict(list), collections.defaultdict(list), collections.defaultdict(list)
    for x, v in D.info.items():
        if v[0] == g2: on[v[1]].append((v[2], v[3], x))
    for x in E:
        if D.info[x][0] == g2:
            for q in D.motifs(x): ref1[(q, cls(len(E[x])))].append(x); ref2[(q, fine(len(E[x])), end(x))].append(x)
    rows, state, nloci = [], collections.Counter(), 0
    for x in D.info:
        if D.info[x][0] != g1 or x not in E: continue
        nloci += 1; st, t = cor.find(*D.info[x][1:])
        ok = [y for b, e, y in on[t[0]] if b < t[2] + 1 and e > t[1] - 1 and y in E and D.motifs(x) & D.motifs(y)] if t else []
        state[st if not t else 'PAIR' if ok else 'BOTH_FLANKS_NO_PARTNER_WITH_THE_SAME_HOST'] += 1
        if not ok: continue
        y = max(ok, key=lambda y: (len(D.motifs(x) & D.motifs(y)), sum(E[y].values())))      # chosen by host motif and number of copies, never by shared elements
        r = dict(locus_1=x, locus_2=y, chrom_1=D.info[x][1], chrom_2=t[0], longest_series=series(D.steps[x], D.steps[y], sm), different_1=len(E[x]), different_2=len(E[y]), steps_1=len(D.steps[x]), steps_2=len(D.steps[y]), o=score(x, y), e=[])
        for c, key in ((ref1, lambda q: (q, cls(len(E[y])))), (ref2, lambda q: (q, fine(len(E[y])), end(y)))):
            z = {k for q in D.motifs(x) & D.motifs(y) for k in c[key(q)] if D.info[k][1] != t[0]}; v = [score(x, k) for k in z] if len(z) >= MIN_REF else []; r['e'].append([sum(q) / len(v) for q in zip(*v)] if v else None)
        rows.append(r)
    log('loci', nloci, dict(state)); out = []
    for n, ref in enumerate(('same host motif and element number', 'also distance to the chromosome end')):
        for pool in ('all pairs', 'pairs that could score'):
            for k, nm in enumerate(SCORES):
                P = [(r['chrom_1'], r['o'][k], r['e'][n][k]) for r in rows if r['e'][n] and (pool == 'all pairs' or can[k](r['locus_1'], r['locus_2']))]
                if not P: continue
                C = collections.defaultdict(list); ks = []
                for p in P: C[p[0]].append(p[1] - p[2])
                ks = list(C); R = random.Random(1); B = []
                for _ in range(2000): q = [d for c in R.choices(ks, k=len(ks)) for d in C[c]]; B.append(100 * sum(q) / len(q))
                B.sort(); m = len(P); o, e = sum(p[1] for p in P), sum(p[2] for p in P)
                out.append(dict(score=nm, reference=ref, pool=pool, pairs=m, observed=o, expected=round(e, 2), observed_pct=round(100 * o / m, 2), expected_pct=round(100 * e / m, 2), difference_points=round(100 * (o - e) / m, 2), lo95=round(B[50], 2), hi95=round(B[1949], 2)))
    R = random.Random(a.seed); two = [r for r in rows if r['o'][1]]; ex = [0, 0]; pos = [0, 0, 0]; same = {t: {t} for t in D.motif}
    for r in two:
        v = [i[3] for i in D.items[r['locus_2']]]
        for _ in range(500): R.shuffle(v); n = series(D.steps[r['locus_1']], steps(v), sm); ex[0] += n > 1; ex[1] += n > 2
    for r in rows:
        x = r['locus_1']
        if len(E[x]) < 2 or len(D.steps[x]) < 3: continue
        v = [i[3] for i in D.items[x] if R.random() > .3]; v = flip(v) if R.random() < .5 else v; n = series(D.steps[x], steps(v), same); pos[0] += 1; pos[1] += n > 1; pos[2] += n > 2
    for k in (0, 1):
        out.append(dict(score=SCORES[4 + k], reference='order beyond content: partner copies shuffled', pool='pairs with two shared elements', pairs=len(two), observed=sum(r['o'][4 + k] for r in two), expected=round(ex[k] / 500, 2)))
        out.append(dict(score=SCORES[4 + k], reference='POS- control: 30 % of the copies lost', pool='loci against themselves', pairs=pos[0], observed=pos[1 + k], expected=pos[0]))
    lab = CG.label_of(a)
    for r in rows:
        r['annotation'] = lab
        for k, c in enumerate('ABCDEF'): r[c] = r['o'][k]; r['expected_' + c] = round(r['e'][0][k], 4) if r['e'][0] else ''
    for r in out: r['annotation'] = lab; log(*list(r.values())[:6])
    write_tsv(f'{a.out_dir}/N12_locus_pairs.tsv', rows, ['locus_1', 'locus_2', 'chrom_1', 'chrom_2', *'ABCDEF', 'longest_series', 'different_1', 'different_2', 'steps_1', 'steps_2', *('expected_' + c for c in 'ABCDEF'), 'annotation'])
    write_tsv(f'{a.out_dir}/N12_summary.tsv', out, 'score reference pool pairs observed expected observed_pct expected_pct difference_points lo95 hi95 annotation'.split())
    write_tsv(f'{a.out_dir}/N12_correspondence.tsv', [dict(state=k, loci=v) for k, v in state.most_common()], ['state', 'loci'])
    return [check_row('scales_nested', f'{g1}_{g2}', len(rows), sum(not (r['A'] >= r['B'] >= r['C'] and r['B'] >= r['E'] >= r['F']) for r in rows), 'A >= B >= C and B >= E >= F for every pair'),
            check_row('every_locus_has_one_state', g1, nloci, abs(sum(state.values()) - nloci), 'pair, or the reason why there is none')]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); ap.add_argument('mode', choices=('chromosomes', 'species')); ap.add_argument('--inventory', required=True); ap.add_argument('--out-dir', required=True)
    ap.add_argument('--genomes', nargs='+', required=True); ap.add_argument('--paf', default=''); ap.add_argument('--fasta', nargs='*', default=[]); ap.add_argument('--draws', type=int, default=200); ap.add_argument('--seed', type=int, default=11); CG.add_args(ap)
    a = ap.parse_args(argv); C = (chromosomes if a.mode == 'chromosomes' else species)(a, log_to(time.time())); write_tsv(f'{a.out_dir}/CHECKS_{a.mode}.tsv', C, CHECK_COLUMNS)
    for c in C: print(c['check'], c['genome'], c['n_tested'], c['n_fail'], c['result'])
    return int(any(c['result'] == 'FAIL' for c in C))


if __name__ == '__main__': sys.exit(main())
