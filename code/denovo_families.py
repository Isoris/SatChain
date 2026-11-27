"""denovo_families.py (2026-11-15): de novo monomer letters and families of one genome, from the step-03 class consensuses of the
fresh run (out/ + new03_<G>/). No library, no BLAST. Method chosen on famtest.py (identity beat composition at every divergence and
unit length; composition is kept as a description of each letter only).
Identity of a pair = 100 * (1 - edit / len(longer)), the longer consensus aligned as an infix of the doubled shorter one, both strands
(circular, as v4.5 step 04); length ratio < 0.7 = not compared = 0.
1. Founders = C and K classes (N <= 10 %). Pairs >= 75 % (pairs75.npy of famtest.py) give connected components; inside each component
   the full identity matrix is computed and clustered by average linkage (as v4.5 step 04). Cut at 90 % = LETTER (genome-wide monomer
   type), cut at 75 % = FAMILY. Letters are nested in families (one tree).
2. P classes (pooled low-identity copies of step 03) cannot found or bridge the families of the founders: a P class takes the letter
   of its best founder at >= 90 %, the family (letter '<family>.Lx' = divergent, no letter) at 75-90 %; the rest are clustered among
   themselves the same way (origin 'pooled').
3. Names: a de novo family inherits a v4.5 name (GarSatNN) when the two are reciprocal best by bp, >= 50 % of the de novo family's bp
   have a v4.5 match at all, and the shared bp are >= 50 % of the v4.5 family's votes (a de novo family that merges two v4.5
   families takes the larger one; crosswalk_v45.tsv lists the others) (votes = bp of member classes whose best v4.5 family consensus of the
   same genome is >= 75 % circular identity, famcirc.tsv); all others are numbered from 10001 by bp.
   Letters: <family>.L01, .L02 ... by bp. bp of a class = copies x consensus length.
Outputs in <out>/: classes_families.tsv, families.tsv, letters.tsv, letters_book.fa, family_representatives.fa, crosswalk_v45.tsv, summary.txt
usage: denovo_families.py <G> <famtest dir of G> <out dir> [workers=4]"""
import sys, os, csv, collections, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SQ = []
def init(s):
    global SQ
    SQ = s
def full_row(args):
    i, idx = args; a = SQ[idx[i]]; out = np.zeros(len(idx) - i - 1, np.float32)
    for x, j in enumerate(idx[i + 1:]):
        v = ft.pair_id(a, SQ[j], 0); out[x] = v if v > 0 else 0
    return i, out
def components(nodes, pi, pj):
    par = {x: x for x in nodes}
    def f(x):
        while par[x] != x: par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in zip(pi, pj):
        if a in par and b in par: par[f(a)] = f(b)
    c = collections.defaultdict(list)
    for x in nodes: c[f(x)].append(x)
    return list(c.values())
def cluster_set(nodes, pi, pj, pool, say, tag):
    """average linkage inside each >= 75 component; returns {node: (family_no, letter_no)} with arbitrary numbers"""
    from scipy.cluster.hierarchy import linkage, fcluster
    out = {}; nf = 0; nl = 0
    for comp in sorted(components(nodes, pi, pj), key=len, reverse=True):
        m = len(comp)
        if m == 1: out[comp[0]] = (nf, nl); nf += 1; nl += 1; continue
        comp = sorted(comp); D = np.zeros((m, m), np.float32)
        it = pool.imap_unordered(full_row, [(i, comp) for i in range(m - 1)], chunksize=8) if m > 300 else map(full_row, [(i, comp) for i in range(m - 1)])
        for i, row in it: D[i, i + 1:] = row; D[i + 1:, i] = row
        Z = linkage((100 - D)[np.triu_indices(m, 1)].astype(np.float64), method='average')
        fam = fcluster(Z, 25, 'distance'); let = fcluster(Z, 10, 'distance')
        if m > 300: say(f'  {tag}: component of {m} classes -> {len(set(fam))} families, {len(set(let))} letters')
        fo = {}; lo = {}
        for x, a, b in zip(comp, fam, let):
            if a not in fo: fo[a] = nf; nf += 1
            if b not in lo: lo[b] = nl; nl += 1
            out[x] = (fo[a], lo[b])
    return out
if __name__ == '__main__':
    G, FT, OUT = sys.argv[1:4]; W = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    os.makedirs(OUT, exist_ok=True); t0 = time.time(); log = open(os.path.join(OUT, 'summary.txt'), 'w')
    def say(*a):
        m = ' '.join(str(x) for x in a); print(m, flush=True); log.write(m + '\n'); log.flush()
    names = [l.rstrip('\n').split('\t')[1] for l in open(f'{FT}/classes.tsv')][1:]; n = len(names); ix = {x: i for i, x in enumerate(names)}
    info = {}; allrows = []
    for st, d in (('existing', f'{R}/out/fClaHyb_{G}_satellites'), ('new', f'{R}/new03_{G}')):
        for r in csv.DictReader(open(d + '/03_array_consensus.tsv'), delimiter='\t'):
            k = r['array_id'] + '|' + r['monomer_class']; allrows.append((st, k))
            if k in ix: info[ix[k]] = dict(set=st, seq=r['consensus_sequence'].upper(), copies=int(r['n_copies_in_class']))
    assert len(info) == n, (len(info), n)
    seqs = [info[i]['seq'] for i in range(n)]; lens = np.array([len(s) for s in seqs]); bp = np.array([info[i]['copies'] * len(seqs[i]) for i in range(n)], np.int64)
    kind = [names[i].split('|')[1][0] for i in range(n)]; P = np.load(f'{FT}/pairs75.npy'); pi = P[:, 0].astype(int); pj = P[:, 1].astype(int); pv = P[:, 2]
    founders = [i for i in range(n) if kind[i] != 'P']; pool_cls = [i for i in range(n) if kind[i] == 'P']; fset = set(founders)
    say(f'{G}: {n} classes ({len(founders)} founders C+K, {len(pool_cls)} pooled P); bp {bp.sum():,} (founders {bp[founders].sum():,})')
    with Pool(W, initializer=init, initargs=(seqs,)) as pool:
        init(seqs)
        cf = cluster_set(founders, pi, pj, pool, say, 'founders')
        # P classes: best founder
        best = {}
        for a, b, v in zip(pi, pj, pv):
            for p, f in ((a, b), (b, a)):
                if kind[p] == 'P' and f in fset and v > best.get(p, (0, -1))[0]: best[p] = (float(v), f)
        left = [p for p in pool_cls if p not in best]
        cp = cluster_set(left, pi, pj, pool, say, 'pooled')
    # ---------- assemble: family key, letter key per class
    fam = {}; let = {}; origin = {}; bid = {}
    for i in founders: fam[i] = ('F', cf[i][0]); let[i] = ('F', cf[i][1]); origin[i] = 'founder'
    for p, (v, f) in best.items():
        fam[p] = fam[f]; bid[p] = v
        if v >= 90: let[p] = let[f]; origin[p] = 'attached_letter'
        else: let[p] = ('X', fam[f]); origin[p] = 'attached_family'
    for p in left: fam[p] = ('P', cp[p][0]); let[p] = ('P', cp[p][1]); origin[p] = 'pooled'
    fbp = collections.Counter(); lbp = collections.Counter(); fmem = collections.defaultdict(list); lmem = collections.defaultdict(list)
    for i in range(n): fbp[fam[i]] += int(bp[i]); lbp[let[i]] += int(bp[i]); fmem[fam[i]].append(i); lmem[let[i]].append(i)
    # ---------- names: reciprocal best with v4.5 by bp
    v45 = {}
    for d in (f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'):
        for r in csv.DictReader(open(d + '/famcirc.tsv'), delimiter='\t'):
            k = r['array_id'] + '|' + r['monomer_class']
            if k in ix and r['hit_subgenome'] == G and r['circ_identity'] != 'NA' and float(r['circ_identity']) >= 75: v45[ix[k]] = r['best_family']
    vote = collections.defaultdict(collections.Counter); back = collections.defaultdict(collections.Counter)
    for i, o in v45.items(): vote[fam[i]][o] += int(bp[i]); back[o][fam[i]] += int(bp[i])
    fname = {}; used = set()
    for f in sorted(fbp, key=lambda x: -fbp[x]):
        if vote[f]:
            o = vote[f].most_common(1)[0][0]
            b = vote[f][o]
            if back[o].most_common(1)[0][0] == f and o not in used and sum(vote[f].values()) >= 0.5 * fbp[f] and b >= 0.5 * sum(back[o].values()): fname[f] = o; used.add(o)
    k = 10000
    for f in sorted(fbp, key=lambda x: (-fbp[x], x)):
        if f not in fname: k += 1; fname[f] = f'{G}Sat{k}'
    lname = {}
    for f in fmem:
        ls = sorted({let[i] for i in fmem[f] if let[i][0] != 'X'}, key=lambda x: (-lbp[x], x))
        for r, l in enumerate(ls, 1): lname[l] = f'{fname[f]}.L{r:02d}'
        lname[('X', f)] = f'{fname[f]}.Lx'
    def comp_desc(s):
        t = s + s[:1]; a = len(s); gc = (s.count('G') + s.count('C')) / a; c = s.count('C') / a; g = s.count('G') / a
        cg = sum(1 for x in range(a) if t[x:x + 2] == 'CG') / a
        return round(100 * gc, 1), round(cg / (c * g), 2) if c * g else 'NA'
    rep = lambda mem: max(mem, key=lambda i: (bp[i], -i))
    with open(f'{OUT}/classes_families.tsv', 'w', newline='\n') as fh:
        fh.write('array_id\tmonomer_class\tset\tkind\tlength_bp\tcopies\tbp\tfamily\tletter\torigin\tbest_founder_identity\tv45_best_family_same_genome\n')
        for st, kk in allrows:
            if kk not in ix:
                a, c = kk.split('|'); fh.write(f'{a}\t{c}\t{st}\t{c[0]}\tNA\tNA\tNA\tN_MASKED\tN_MASKED\texcluded\tNA\tNA\n'); continue
            i = ix[kk]; a, c = kk.split('|')
            fh.write(f'{a}\t{c}\t{st}\t{kind[i]}\t{lens[i]}\t{info[i]["copies"]}\t{bp[i]}\t{fname[fam[i]]}\t{lname[let[i]]}\t{origin[i]}\t{round(bid[i], 1) if i in bid else "NA"}\t{v45.get(i, "NA")}\n')
    with open(f'{OUT}/families.tsv', 'w', newline='\n') as fh, open(f'{OUT}/family_representatives.fa', 'w', newline='\n') as fa:
        fh.write('family\tname_source\tbp\tn_classes\tn_arrays\tn_letters\tfounder_classes\tpooled_classes\trepresentative\trep_length_bp\trep_GC_percent\trep_CpG_obs_exp\tmin_length_bp\tmax_length_bp\n')
        for f in sorted(fbp, key=lambda x: (-fbp[x], x)):
            m = fmem[f]; r = rep(m); gc, cpg = comp_desc(seqs[r]); nl = len({let[i] for i in m if let[i][0] != 'X'})
            fh.write(f'{fname[f]}\t{"v4.5 reciprocal best" if fname[f] in used else "new"}\t{fbp[f]}\t{len(m)}\t{len({names[i].split("|")[0] for i in m})}\t{nl}\t{sum(1 for i in m if kind[i] != "P")}\t'
                     f'{sum(1 for i in m if kind[i] == "P")}\t{names[r]}\t{lens[r]}\t{gc}\t{cpg}\t{lens[m].min()}\t{lens[m].max()}\n')
            fa.write(f'>{fname[f]} representative={names[r]} bp={fbp[f]} n_classes={len(m)}\n{seqs[r]}\n')
    with open(f'{OUT}/letters.tsv', 'w', newline='\n') as fh, open(f'{OUT}/letters_book.fa', 'w', newline='\n') as fa:
        fh.write('letter\tfamily\tbp\tn_classes\tn_arrays\trepresentative\trep_length_bp\trep_GC_percent\trep_CpG_obs_exp\n')
        for l in sorted(lmem, key=lambda x: (-lbp[x], str(x))):
            if l[0] == 'X': continue
            m = lmem[l]; r = rep(m); gc, cpg = comp_desc(seqs[r])
            fh.write(f'{lname[l]}\t{fname[fam[r]]}\t{lbp[l]}\t{len(m)}\t{len({names[i].split("|")[0] for i in m})}\t{names[r]}\t{lens[r]}\t{gc}\t{cpg}\n')
            fa.write(f'>{lname[l]} representative={names[r]} bp={lbp[l]}\n{seqs[r]}\n')
    with open(f'{OUT}/crosswalk_v45.tsv', 'w', newline='\n') as fh:
        fh.write('denovo_family\tv45_family\tbp_shared\tshare_of_denovo_family_bp\tshare_of_v45_votes_bp\tname_inherited\n')
        for f in sorted(vote, key=lambda x: -fbp[x]):
            for o, b in vote[f].most_common():
                fh.write(f'{fname[f]}\t{o}\t{b}\t{b / fbp[f]:.3f}\t{b / sum(back[o].values()):.3f}\t{int(fname[f] == o)}\n')
    tot = int(bp.sum()); nf = len(fbp); nl = sum(1 for l in lmem if l[0] != 'X')
    multi = sum(b for f, b in fbp.items() if len({names[i].split('|')[0] for i in fmem[f]}) > 1)
    say(f'families {nf} (single-array {sum(1 for f in fmem if len({names[i].split("|")[0] for i in fmem[f]}) == 1)}); letters {nl}')
    say(f'bp in families found on > 1 array: {multi:,} ({100 * multi / tot:.1f} %)')
    say(f'names inherited from v4.5: {len(used)} families, {sum(fbp[f] for f in fbp if fname[f] in used):,} bp ({100 * sum(fbp[f] for f in fbp if fname[f] in used) / tot:.1f} %)')
    oc = collections.Counter(); ob = collections.Counter()
    for i in range(n): oc[origin[i]] += 1; ob[origin[i]] += int(bp[i])
    for o in oc: say(f'  {o}: {oc[o]} classes, {ob[o]:,} bp ({100 * ob[o] / tot:.1f} %)')
    say('top families: ' + '; '.join(f'{fname[f]} {fbp[f] / 1e6:.2f} Mb ({len(fmem[f])} classes)' for f in sorted(fbp, key=lambda x: -fbp[x])[:12]))
    say(f'done, {(time.time() - t0) / 60:.1f} min')
