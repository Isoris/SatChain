"""denovo_graph.py (2026-11-15): de novo monomer families and letters of one genome as communities of a weighted identity graph.
Replaces the fixed 75 % tree cut of denovo_families.py after the tests of the same day (famtest, cutoff_test, synteny_test,
combo_test): identity is the only signal that separates related units; a fixed cut-off links short units by chance; most
short-unit classes of step 03 are not satellite monomers (few copies resemble their own consensus).
1. SUPPORT. A class is supported when >= MINC of its copies are >= GOOD % identical to it (best_alignment_identity of step 03).
   Only supported classes are clustered; the others get family 'unsupported' (no family is the result, not a failure).
   bp of a class = bp of its copies >= GOOD % (confident bp).
2. LINKS. Identity of every pair of supported classes (circular, both strands, length ratio >= 0.7, as denovo_families.py),
   kept from FLOOR %. Link weight = 1 - chance(identity, unit length): chance = share of decoys (first-order Markov copies of
   supported consensuses of that length stratum; NDEC per stratum) whose BEST hit in the whole supported set reaches that identity.
   So 78 % between 35-bp units is a weak link and 78 % between 300-bp units a strong one. Links with weight < WMIN are dropped.
3. FAMILIES. Louvain communities (networkx, weighted, resolution RES) of the full graph, best of 10 seeds by modularity.
   Confidence: the grouping is repeated RUNS times, each on a resample of the links (every link kept with probability 0.8) with
   another seed; confidence of a class = mean share of its family's other members found in its community, over the runs
   (1 = always together). WMIN = 0.5: a link is kept when it is more likely real than chance at that unit length.
   flexible = 1 when the summed link weight to another family is >= half of the weight to its own; that family is listed.
4. LETTERS. Inside a family, average linkage on identity cut at 90 % (95 % for units < 30 bp).
5. NAMES as denovo_families.py (reciprocal best v4.5 family by bp, else numbered from 10001 by confident bp).
Outputs in <out>/: support.tsv, links.tsv, chance_decoys.tsv, classes_families.tsv, families.tsv, letters.tsv, letters_book.fa,
family_representatives.fa, crosswalk_v45.tsv, summary.txt
usage: denovo_graph.py <G> <out dir> [workers=4] [MINC=8]"""
import sys, os, csv, bisect, random, collections, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
GOOD = 80.0; FLOOR = 60.0; WMIN = 0.5; RUNS = 30; RES = 1.0; NDEC = 300
def row_links(i):
    out = []; hi = bisect.bisect_right(ft.L, ft.L[i] / ft.BAND)
    for j in range(i + 1, hi):
        v = ft.pair_id(ft.S[i], ft.S[j], FLOOR)
        if v >= FLOOR: out.append((i, j, v))
    return out
def best_hit(item):
    qi, q = item; n = len(q); best = 50.0
    lo = bisect.bisect_left(ft.L, ft.BAND * n); hi = bisect.bisect_right(ft.L, n / ft.BAND)
    for j in range(lo, hi):
        v = ft.pair_id(q, ft.S[j], best)
        if v > best: best = v
    return qi, best
def markov(s, rng):
    t = s + s[0]; nx = collections.defaultdict(list)
    for a, b in zip(t, t[1:]): nx[a].append(b)
    out = [rng.choice(s)]
    while len(out) < len(s): out.append(rng.choice(nx[out[-1]]))
    return ''.join(out)
def sdirs(G, R):
    """the step-03 folders (existing set, new set) of a genome, from the genome config (sc5: the prefix of the genome) and no longer a
    fixed 'fClaHyb_<G>' (2026-11-29, RUN1: any configured genome); a genome that is not in the config keeps the old pattern"""
    import os, sys
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path: sys.path.insert(0, here)      # the driver runs python -P: the script folder is not on the path
    import sc5
    try: return sc5.out_dir(G, R), sc5.new_dir(G, R)
    except (KeyError, FileNotFoundError): return f'{R}/out/fClaHyb_{G}_satellites', f'{R}/new03_{G}'
def support_table(G, out):
    p = f'{out}/support.tsv'
    if os.path.exists(p): return list(csv.DictReader(open(p), delimiter='\t'))
    rows = []
    acc = []       # 2026-11-29 (RUN1): every copy row of step 03 is accounted for, with the reason when it is not counted
    for st, d in zip(('existing', 'new'), sdirs(G, R)):
        cnt = collections.defaultdict(lambda: [0, 0, 0, 0]); nrow = nbad = 0
        with open(d + '/03_monomer_copies.tsv', newline='') as fh:
            rd = csv.reader(fh, delimiter='\t'); h = next(rd); ia, ic, il, ii = [h.index(x) for x in ('array_id', 'monomer_class', 'observed_length_bp', 'best_alignment_identity')]
            for r in rd:
                nrow += 1
                try: L = int(r[il]); v = float(r[ii])
                except ValueError: nbad += 1; continue
                c = cnt[(r[ia], r[ic])]; c[0] += 1; c[1] += L
                if v >= GOOD: c[2] += 1; c[3] += L
        for r in csv.DictReader(open(d + '/03_array_consensus.tsv'), delimiter='\t'):
            c = cnt.get((r['array_id'], r['monomer_class']), [0, 0, 0, 0]); s = r['consensus_sequence'].upper()
            rows.append(dict(array_id=r['array_id'], monomer_class=r['monomer_class'], set=st, kind=r['monomer_class'][0], length_bp=len(s), copies=c[0], bp=c[1],
                             good_copies=c[2], good_bp=c[3], N_share=round(s.count('N') / max(1, len(s)), 3), sequence=s))
        # 2026-11-20 (v4.9, --split-multiples): the sub-unit classes (C01s1, C01s2 ...) that step 03 tiled the copies with are not in
        # 03_array_consensus.tsv; their consensus = the slice of the parent consensus between the slot boundaries of 03_unit_reduction.tsv.
        # Absent table (v4.8) -> nothing added, identical support.tsv.
        have = {(r['array_id'], r['monomer_class']) for r in rows}; red = d + '/03_unit_reduction.tsv'
        if os.path.exists(red):
            for r in csv.DictReader(open(red), delimiter='	'):
                if r.get('decision') != 'applied' or r.get('subunit_classes', 'NA') in ('', 'NA'): continue
                b = [int(x) for x in r['boundaries'].split(',')]; pc = r['parent_consensus'].upper(); spec = r['subunit_classes'].split(',')
                slots = [tuple(x.split('>', 1)) if '>' in x else (str(k), x) for k, x in enumerate(spec)]
                for k, cl in slots:
                    k = int(k)
                    if (r['array_id'], cl) in have or k + 1 >= len(b): continue
                    sq = pc[b[k]:b[k + 1]]; c = cnt.get((r['array_id'], cl), [0, 0, 0, 0]); have.add((r['array_id'], cl))
                    rows.append(dict(array_id=r['array_id'], monomer_class=cl, set=st, kind=cl[0], length_bp=len(sq), copies=c[0], bp=c[1],
                                     good_copies=c[2], good_bp=c[3], N_share=round(sq.count('N') / max(1, len(sq)), 3), sequence=sq))
        missing = [k for k, v in cnt.items() if k not in have and v[2] > 0]
        tot = sum(v[0] for v in cnt.values()); good = sum(v[2] for v in cnt.values()); nocons = sum(v[0] for k, v in cnt.items() if k not in have)
        acc += [dict(genome=G, set=st, item='copy rows in 03_monomer_copies.tsv', copies=nrow, reason=''),
                dict(genome=G, set=st, item='counted in support.tsv (copies)', copies=tot - nocons, reason='every copy with a numeric length and identity, any unit length, any class kind'),
                dict(genome=G, set=st, item='of these: confident copies (good_copies)', copies=good - sum(v[2] for k, v in cnt.items() if k not in have), reason=f'best_alignment_identity >= {GOOD}'),
                dict(genome=G, set=st, item='not counted: no numeric length or identity', copies=nbad, reason='observed_length_bp or best_alignment_identity is not a number'),
                dict(genome=G, set=st, item='not counted: class without a consensus', copies=nocons, reason='the (array, class) of the copy has no row in 03_array_consensus.tsv and no sub-unit slot')]
        if missing: print(f'    {G} {st}: {len(missing)} classes with confident copies but no consensus (e.g. {missing[:3]})', flush=True)
    with open(p, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(rows)
    with open(f'{out}/copy_accounting.tsv', 'w', newline='') as fh:      # the class-level exclusions (support filter of defs 1) are in classes_families.tsv: family = unsupported
        w = csv.DictWriter(fh, fieldnames=['genome', 'set', 'item', 'copies', 'reason'], delimiter='\t', lineterminator='\n'); w.writeheader(); w.writerows(acc)
    return list(csv.DictReader(open(p), delimiter='\t'))
if __name__ == '__main__':
    G, OUT = sys.argv[1:3]; W = int(sys.argv[3]) if len(sys.argv) > 3 else 4; MINC = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    os.makedirs(OUT, exist_ok=True); t0 = time.time(); log = open(f'{OUT}/summary.txt', 'w'); rng = random.Random(13)
    def say(*a):
        m = ' '.join(str(x) for x in a); print(m, flush=True); log.write(m + '\n'); log.flush()
    allc = support_table(G, OUT)
    for r in allc:
        for k in ('length_bp', 'copies', 'bp', 'good_copies', 'good_bp'): r[k] = int(r[k])
    sup = [r for r in allc if r['good_copies'] >= MINC and r['length_bp'] >= 8 and float(r['N_share']) <= 0.10]
    sup.sort(key=lambda r: r['length_bp']); n = len(sup); seqs = [r['sequence'] for r in sup]; lens = np.array([len(s) for s in seqs]); gbp = np.array([r['good_bp'] for r in sup], np.int64)
    names = [r['array_id'] + '|' + r['monomer_class'] for r in sup]
    say(f'{G}: {len(allc)} classes, {sum(r["bp"] for r in allc):,} bp in tiles, {sum(r["good_bp"] for r in allc):,} bp in tiles >= {GOOD:.0f} %')
    say(f'supported (>= {MINC} copies >= {GOOD:.0f} %): {n} classes, {gbp.sum():,} confident bp ({100 * gbp.sum() / max(1, sum(r["good_bp"] for r in allc)):.1f} % of all confident bp)')
    for mc in (3, 5, 8, 15, 30):
        x = [r for r in allc if r['good_copies'] >= mc]; say(f'  if MINC = {mc}: {len(x)} classes, {sum(r["good_bp"] for r in x):,} confident bp')
    strata = [f'{a}-{b - 1}' for a, b in ft.STRATA]
    with Pool(W, initializer=ft.init, initargs=(seqs,)) as pool:
        links = [x for r in pool.imap_unordered(row_links, range(n), chunksize=20) for x in r]
        say(f'links >= {FLOOR:.0f} %: {len(links)}, {(time.time() - t0) / 60:.1f} min')
        by = collections.defaultdict(list)
        for i in range(n):
            if 'N' not in seqs[i]: by[ft.stratum(lens[i])].append(i)
        Q = [(st, markov(seqs[i], rng)) for st in strata for i in [rng.choice(by[st]) for _ in range(NDEC)] if by[st]] if True else []
        Q = []
        for st in strata:
            if by[st]: Q += [(st, markov(seqs[rng.choice(by[st])], rng)) for _ in range(NDEC)]
        res = dict(pool.imap_unordered(best_hit, [(qi, q[1]) for qi, q in enumerate(Q)], chunksize=10))
    dec = {st: np.sort(np.array([res[qi] for qi, q in enumerate(Q) if q[0] == st])) for st in strata if by[st]}
    def chance(v, L):
        d = dec.get(ft.stratum(L))
        if d is None: return 0.0
        return float(len(d) - np.searchsorted(d, v, 'left')) / len(d)
    with open(f'{OUT}/chance_decoys.tsv', 'w', newline='\n') as fh:
        fh.write('length_stratum\tn_decoys\t' + '\t'.join(f'chance>={c}' for c in range(60, 100, 5)) + '\n')
        for st in dec: fh.write(f'{st}\t{len(dec[st])}\t' + '\t'.join(f'{(dec[st] >= c).mean():.3f}' for c in range(60, 100, 5)) + '\n')
    E = []
    for i, j, v in links:
        w = 1 - chance(v, max(lens[i], lens[j]))
        if w >= WMIN: E.append((i, j, float(v), w))
    say(f'links kept (weight >= {WMIN}): {len(E)}; decoys {len(Q)}, {(time.time() - t0) / 60:.1f} min')
    with open(f'{OUT}/links.tsv', 'w', newline='\n') as fh:
        fh.write('class_a\tclass_b\tlength_a\tlength_b\tidentity\tweight\n')
        for i, j, v, w in E: fh.write(f'{names[i]}\t{names[j]}\t{lens[i]}\t{lens[j]}\t{v:.1f}\t{w:.3f}\n')
    # ---------- communities, consensus over resampled runs
    import networkx as nx
    # 2026-11-15 (2nd pass): families = the best of 10 Louvain partitions of the FULL graph (highest modularity). The first pass joined
    # every pair that was co-assigned in >= 50 % of the runs and took connected components: that chains communities together
    # (one family of 4,458 Gar classes with confidence 0.13). The resampled runs now only measure confidence.
    g0 = nx.Graph(); g0.add_nodes_from(range(n)); g0.add_weighted_edges_from((i, j, w) for i, j, v, w in E); bestq = -1; fam = [0] * n
    for sd in range(10):
        coms = nx.community.louvain_communities(g0, weight='weight', resolution=RES, seed=sd); q = nx.community.modularity(g0, coms, weight='weight', resolution=RES)
        if q > bestq:
            bestq = q
            for c, com in enumerate(coms):
                for x in com: fam[x] = c
    say(f'modularity of the family partition {bestq:.3f}')
    lab = np.zeros((RUNS, n), np.int32)
    for r in range(RUNS):
        rr = random.Random(1000 + r); g = nx.Graph(); g.add_nodes_from(range(n)); kept = [e for e in E if rr.random() < 0.8]
        g.add_weighted_edges_from((i, j, w) for i, j, v, w in kept)
        for c, com in enumerate(nx.community.louvain_communities(g, weight='weight', resolution=RES, seed=1000 + r)):
            for x in com: lab[r, x] = c
    fmem = collections.defaultdict(list)
    for i in range(n): fmem[fam[i]].append(i)
    conf = np.ones(n)
    for m in fmem.values():
        if len(m) < 2: continue
        a = lab[:, m]
        for x, i in enumerate(m): conf[i] = float(((a == a[:, [x]]).sum(axis=1) - 1).mean() / (len(m) - 1))
    wsum = [collections.Counter() for _ in range(n)]; idn = [dict() for _ in range(n)]
    for i, j, v, w in E: wsum[i][fam[j]] += w; wsum[j][fam[i]] += w; idn[i][j] = v; idn[j][i] = v
    say(f'families {len(fmem)}; {(time.time() - t0) / 60:.1f} min')
    # ---------- letters
    from scipy.cluster.hierarchy import linkage, fcluster
    let = {}; nl = 0
    for k, m in fmem.items():
        if len(m) == 1: let[m[0]] = nl; nl += 1; continue
        D = np.zeros((len(m), len(m)))
        for x, i in enumerate(m):
            for y, j in enumerate(m):
                if x < y: D[x, y] = D[y, x] = 100 - idn[i].get(j, 0.0)
        Z = linkage(D[np.triu_indices(len(m), 1)], method='average'); cut = 5 if np.median(lens[m]) < 30 else 10
        for i, a in zip(m, fcluster(Z, cut, 'distance')): let[i] = nl + int(a)
        nl += len(m) + 1
    lmem = collections.defaultdict(list)
    for i in range(n): lmem[let[i]].append(i)
    fbp = {k: int(gbp[m].sum()) for k, m in fmem.items()}; lbp = {k: int(gbp[m].sum()) for k, m in lmem.items()}
    # ---------- names
    ixn = {x: i for i, x in enumerate(names)}; v45 = {}
    for d in sdirs(G, R):
        for r in csv.DictReader(open(d + '/famcirc.tsv'), delimiter='\t'):
            k = r['array_id'] + '|' + r['monomer_class']
            if k in ixn and r['hit_subgenome'] == G and r['circ_identity'] != 'NA' and float(r['circ_identity']) >= 75: v45[ixn[k]] = r['best_family']
    vote = collections.defaultdict(collections.Counter); back = collections.defaultdict(collections.Counter)
    for i, o in v45.items(): vote[fam[i]][o] += int(gbp[i]); back[o][fam[i]] += int(gbp[i])
    fname = {}; used = set()
    for k in sorted(fbp, key=lambda x: -fbp[x]):
        if vote[k]:
            o = vote[k].most_common(1)[0][0]; b = vote[k][o]
            if back[o].most_common(1)[0][0] == k and o not in used and sum(vote[k].values()) >= 0.5 * fbp[k] and b >= 0.5 * sum(back[o].values()): fname[k] = o; used.add(o)
    c = 10000
    for k in sorted(fbp, key=lambda x: (-fbp[x], x)):
        if k not in fname: c += 1; fname[k] = f'{G}Sat{c}'
    lname = {}
    for k, m in fmem.items():
        for r, l in enumerate(sorted({let[i] for i in m}, key=lambda x: (-lbp[x], x)), 1): lname[l] = f'{fname[k]}.L{r:02d}'
    rep = lambda m: max(m, key=lambda i: (gbp[i], -i))
    def gc(s): return round(100 * (s.count('G') + s.count('C')) / len(s), 1)
    other = {}
    for i in range(n):
        own = wsum[i].get(fam[i], 0.0); o = [(w, k) for k, w in wsum[i].items() if k != fam[i]]
        other[i] = max(o) + (own,) if o else (0.0, None, own)
    with open(f'{OUT}/classes_families.tsv', 'w', newline='\n') as fh:
        fh.write('array_id\tmonomer_class\tset\tkind\tlength_bp\tcopies\tgood_copies\tgood_bp\tfamily\tletter\tconfidence\tflexible\tsecond_family\tweight_own\tweight_second\tv45_best_family_same_genome\n')
        for r in allc:
            k = r['array_id'] + '|' + r['monomer_class']; b = f"{r['array_id']}\t{r['monomer_class']}\t{r['set']}\t{r['kind']}\t{r['length_bp']}\t{r['copies']}\t{r['good_copies']}\t{r['good_bp']}\t"
            if k not in ixn: fh.write(b + 'unsupported\tunsupported\tNA\tNA\tNA\tNA\tNA\tNA\n'); continue
            i = ixn[k]; w2, k2, own = other[i]; flex = int(k2 is not None and w2 >= 0.5 * own and len(fmem[fam[i]]) > 1) if own > 0 else int(k2 is not None)
            fh.write(b + f'{fname[fam[i]]}\t{lname[let[i]]}\t{conf[i]:.2f}\t{flex}\t{fname[k2] if k2 is not None else "none"}\t{own:.2f}\t{w2:.2f}\t{v45.get(i, "NA")}\n')
    with open(f'{OUT}/families.tsv', 'w', newline='\n') as fh, open(f'{OUT}/family_representatives.fa', 'w', newline='\n') as fa:
        fh.write('family\tname_source\tconfident_bp\tn_classes\tn_arrays\tn_letters\tmean_confidence\tstatus\trepresentative\trep_length_bp\trep_GC_percent\tmin_length_bp\tmax_length_bp\n')
        for k in sorted(fbp, key=lambda x: (-fbp[x], x)):
            m = fmem[k]; r = rep(m); mc = float(conf[m].mean()); st = 'single class' if len(m) == 1 else 'stable' if mc >= 0.9 else 'provisional'
            fh.write(f'{fname[k]}\t{"v4.5 reciprocal best" if fname[k] in used else "new"}\t{fbp[k]}\t{len(m)}\t{len({names[i].split("|")[0] for i in m})}\t{len({let[i] for i in m})}\t{mc:.2f}\t{st}\t{names[r]}\t{lens[r]}\t{gc(seqs[r])}\t{lens[m].min()}\t{lens[m].max()}\n')
            fa.write(f'>{fname[k]} representative={names[r]} confident_bp={fbp[k]} n_classes={len(m)} status={st.replace(" ", "_")}\n{seqs[r]}\n')
    with open(f'{OUT}/letters.tsv', 'w', newline='\n') as fh, open(f'{OUT}/letters_book.fa', 'w', newline='\n') as fa:
        fh.write('letter\tfamily\tconfident_bp\tn_classes\tn_arrays\trepresentative\trep_length_bp\trep_GC_percent\n')
        for l in sorted(lmem, key=lambda x: (-lbp[x], x)):
            m = lmem[l]; r = rep(m)
            fh.write(f'{lname[l]}\t{fname[fam[r]]}\t{lbp[l]}\t{len(m)}\t{len({names[i].split("|")[0] for i in m})}\t{names[r]}\t{lens[r]}\t{gc(seqs[r])}\n')
            fa.write(f'>{lname[l]} representative={names[r]} confident_bp={lbp[l]}\n{seqs[r]}\n')
    with open(f'{OUT}/crosswalk_v45.tsv', 'w', newline='\n') as fh:
        fh.write('denovo_family\tv45_family\tbp_shared\tshare_of_denovo_family_bp\tshare_of_v45_votes_bp\tname_inherited\n')
        for k in sorted(vote, key=lambda x: -fbp[x]):
            for o, b in vote[k].most_common(): fh.write(f'{fname[k]}\t{o}\t{b}\t{b / fbp[k]:.3f}\t{b / sum(back[o].values()):.3f}\t{int(fname[k] == o)}\n')
    tot = int(gbp.sum()); multi = [k for k, m in fmem.items() if len(m) > 1]
    stab = [k for k in multi if conf[fmem[k]].mean() >= 0.9]
    say(f'families {len(fmem)}: {len(multi)} with > 1 class ({100 * sum(fbp[k] for k in multi) / tot:.1f} % of confident bp), of which stable (mean confidence >= 0.9) {len(stab)} ({100 * sum(fbp[k] for k in stab) / tot:.1f} % of bp); letters {len(lmem)}')
    say(f'largest family: {max(len(m) for m in fmem.values())} classes; classes flagged flexible: {sum(1 for i in range(n) if other[i][1] is not None and other[i][0] >= 0.5 * other[i][2] and len(fmem[fam[i]]) > 1)}')
    for a, b in ft.STRATA:
        ids = [i for i in range(n) if a <= lens[i] < b]
        if ids:
            inm = [i for i in ids if len(fmem[fam[i]]) > 1]
            say(f'  units {a}-{b - 1} bp: {len(ids)} classes, {gbp[ids].sum() / 1e6:.2f} Mb; in families of > 1 class {len(inm)}; mean confidence there {conf[inm].mean() if inm else float("nan"):.2f}')
    say(f'names inherited from v4.5: {len(used)} families, {100 * sum(fbp[k] for k in fbp if fname[k] in used) / tot:.1f} % of confident bp')
    say('top families: ' + '; '.join(f'{fname[k]} {fbp[k] / 1e6:.2f} Mb ({len(fmem[k])} classes, conf {conf[fmem[k]].mean():.2f})' for k in sorted(fbp, key=lambda x: -fbp[x])[:12]))
    say(f'done, {(time.time() - t0) / 60:.1f} min')
