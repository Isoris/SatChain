"""denovo_v3.py (2026-11-16): de novo monomer families and letters, third design. Lessons of 2026-11-15: (a) most short-unit classes
of step 03 are not monomers (support filter); (b) a fixed 75 % cut links short units by chance; (c) Louvain communities on the
weighted graph lump hundreds of short classes that are only 50-65 % identical (MSA of GarSat45 / GarSat01 / GarSat02), and the
resampling confidence does not see it; (d) decoys made from simple repeats are not decoys ((AC)n scrambled is (AC)n), which inflated
the chance level of every short unit.
1. SUPPORT (as denovo_graph.py; support.tsv is reused): class kept when >= MINC copies are >= 80 % identical to it.
2. SIMPLE REPEATS, taken out first: 'micro' = the consensus is a tandem of a motif <= 6 bp (rotating it by the motif length keeps
   >= 85 % of its bases); family = <G>SatMicro_<canonical motif>. 'lowcomplexity' = unit < 80 bp with >= 85 % of its bases in two letters;
   family = <G>SatLowC_<the two bases, strand-canonical>. They are named by content; identity between them says nothing.
3. CHANCE on the remaining ('complex') classes: NDEC first-order Markov decoys per unit-length stratum, best identity of each to the
   whole complex set. Threshold T(stratum) = the identity that only 5 % of the decoys reach, not below 75 %.
4. FAMILIES: average linkage (as v4.5 step 04) on the adjusted identity = identity - (T - 75), T of the longer unit of the pair, cut
   at 75. So the cut is 75 % where chance is negligible (long units) and T where it is not. Computed per connected component of the
   pairs that pass. LETTERS: inside a family, average linkage on identity, cut at max(90, T).
5. CHECKS per family: cohesion = mean / min identity of the members to the representative; status 'coherent' when the mean is >= the
   family threshold, else 'loose'. Per class: flexible = 1 when another family's representative is within 3 points of its own.
6. NAMES as before (reciprocal best v4.5 family by bp; else numbered from 10001 by confident bp).
Outputs in <out>/: support.tsv (copied), thresholds.tsv, classes_families.tsv, families.tsv, letters.tsv, letters_book.fa,
family_representatives.fa, crosswalk_v45.tsv, summary.txt
usage: denovo_v3.py <G> <support.tsv> <out dir> [workers=4] [MINC=8]"""
import sys, os, csv, bisect, random, collections, time, shutil
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import famtest as ft, sizerule as SZ
csv.field_size_limit(1 << 30)
R = (os.environ.get('SATCHAIN_ROOT') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); NDEC = 400; FLOOR = 60.0
BASE = float(os.environ.get('SATCHAIN_FAMCUT', '75'))   # 2026-11-17: family cut (default 75; 80 = usual satDNA family convention)
def simple(s):
    n = len(s)
    for p in range(1, SZ.micro_motif_max() + 1):   # v5.0: sizerule.py (legacy_v49: motifs of 1-6 bp)
        if p * 2 <= n and sum(a == b for a, b in zip(s, s[p:] + s[:p])) >= 0.85 * n:
            m = ''.join(collections.Counter(s[i::p]).most_common(1)[0][0] for i in range(p))
            return 'micro', min(min(x[k:] + x[:k] for k in range(p)) for x in (m, ft.rc(m)))
    if n <= SZ.lowc_unit_max():   # v5.0: sizerule.py (legacy_v49: units under 80 bp)
        c = collections.Counter(s).most_common(2)
        if sum(v for _, v in c) >= 0.85 * n and len(c) == 2:
            a = ''.join(sorted(b for b, _ in c)); return 'lowcomplexity', min(a, ''.join(sorted(ft.rc(a))))
        if len(c) == 1: return 'micro', min(c[0][0], ft.rc(c[0][0]))
    return 'complex', ''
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
def full_row(args):
    i, idx = args; a = ft.S[idx[i]]; out = np.zeros(len(idx) - i - 1, np.float32)
    for x, j in enumerate(idx[i + 1:]):
        v = ft.pair_id(a, ft.S[j], 0); out[x] = v if v > 0 else 0
    return i, out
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
if __name__ == '__main__':
    G, SUP, OUT = sys.argv[1:4]; W = int(sys.argv[4]) if len(sys.argv) > 4 else 4; MINC = int(sys.argv[5]) if len(sys.argv) > 5 else 8
    os.makedirs(OUT, exist_ok=True); t0 = time.time(); log = open(f'{OUT}/summary.txt', 'w'); rng = random.Random(17)
    if os.path.abspath(SUP) != os.path.abspath(f'{OUT}/support.tsv'): shutil.copy2(SUP, f'{OUT}/support.tsv')
    def say(*a):
        m = ' '.join(str(x) for x in a); print(m, flush=True); log.write(m + '\n'); log.flush()
    from scipy.cluster.hierarchy import linkage, fcluster
    allc = list(csv.DictReader(open(SUP), delimiter='\t'))
    for r in allc:
        for k in ('length_bp', 'copies', 'bp', 'good_copies', 'good_bp'): r[k] = int(r[k])
    sup = [r for r in allc if r['good_copies'] >= MINC and r['length_bp'] >= 8 and float(r['N_share']) <= 0.10]
    for r in sup: r['skind'], r['motif'] = simple(r['sequence'])
    tot = sum(r['good_bp'] for r in sup)
    say(f'{G}: {len(allc)} classes; supported {len(sup)} ({tot:,} confident bp)')
    for k in ('micro', 'lowcomplexity', 'complex'):
        x = [r for r in sup if r['skind'] == k]; say(f'  {k}: {len(x)} classes, {sum(r["good_bp"] for r in x):,} bp ({100 * sum(r["good_bp"] for r in x) / tot:.1f} %)')
    cx = sorted([r for r in sup if r['skind'] == 'complex'], key=lambda r: r['length_bp']); n = len(cx); seqs = [r['sequence'] for r in cx]
    lens = np.array([len(s) for s in seqs]); gbp = np.array([r['good_bp'] for r in cx], np.int64); names = [r['array_id'] + '|' + r['monomer_class'] for r in cx]
    strata = [f'{a}-{b - 1}' for a, b in ft.STRATA]
    with Pool(W, initializer=ft.init, initargs=(seqs,)) as pool:
        ft.init(seqs)
        links = [x for r in pool.imap_unordered(row_links, range(n), chunksize=20) for x in r]
        by = collections.defaultdict(list)
        for i in range(n):
            if 'N' not in seqs[i]: by[ft.stratum(lens[i])].append(i)
        Q = []
        for st in strata:
            if by[st]: Q += [(st, markov(seqs[rng.choice(by[st])], rng)) for _ in range(NDEC)]
        res = dict(pool.imap_unordered(best_hit, [(qi, q[1]) for qi, q in enumerate(Q)], chunksize=10))
        T = {}
        with open(f'{OUT}/thresholds.tsv', 'w', newline='\n') as fh:
            fh.write('length_stratum\tcomplex_classes\tn_decoys\tdecoy_median_best_identity\tdecoy_95th_percentile\tfamily_threshold\tletter_threshold\t' + '\t'.join(f'chance>={c}' for c in range(60, 100, 5)) + '\n')
            for st in strata:
                d = np.array([res[qi] for qi, q in enumerate(Q) if q[0] == st])
                if not len(d): T[st] = BASE; continue
                T[st] = max(BASE, float(np.ceil(np.quantile(d, 0.95))))
                fh.write(f'{st}\t{len(by[st])}\t{len(d)}\t{np.median(d):.1f}\t{np.quantile(d, 0.95):.1f}\t{T[st]:.0f}\t{max(90.0, T[st]):.0f}\t' + '\t'.join(f'{(d >= c).mean():.3f}' for c in range(60, 100, 5)) + '\n')
        say('thresholds (family): ' + ', '.join(f'{st} bp: {T[st]:.0f} %' for st in strata) + f'; links >= {FLOOR:.0f} %: {len(links)}; {(time.time() - t0) / 60:.1f} min')
        Tof = lambda L: T[ft.stratum(L)]
        par = list(range(n))
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for i, j, v in links:
            if v >= Tof(max(lens[i], lens[j])): par[f(i)] = f(j)
        comp = collections.defaultdict(list)
        for i in range(n): comp[f(i)].append(i)
        fam = {}; let = {}; nf = 0; nl = 0; idrep = {}; second = {}
        for m in sorted(comp.values(), key=len, reverse=True):
            k = len(m)
            if k == 1: fam[m[0]] = nf; let[m[0]] = nl; nf += 1; nl += 1; continue
            D = np.zeros((k, k), np.float32)
            it = pool.imap_unordered(full_row, [(i, m) for i in range(k - 1)], chunksize=8) if k > 300 else map(full_row, [(i, m) for i in range(k - 1)])
            for i, row in it: D[i, i + 1:] = row; D[i + 1:, i] = row
            np.fill_diagonal(D, 100)
            tm = np.array([[Tof(max(lens[a], lens[b])) for b in m] for a in m], np.float32); A = D - (tm - BASE)
            Z = linkage((100 - A)[np.triu_indices(k, 1)].astype(np.float64), method='average'); fl = fcluster(Z, 100 - BASE, 'distance')
            if k > 300: say(f'  component of {k} classes -> {len(set(fl))} families')
            groups = collections.defaultdict(list)
            for x, a in enumerate(fl): groups[a].append(x)
            reps = {a: max(g, key=lambda x: (gbp[m[x]], -m[x])) for a, g in groups.items()}
            for a, g in groups.items():
                for x in g:
                    fam[m[x]] = nf; idrep[m[x]] = float(D[x, reps[a]])
                    o = [(float(A[x, reps[b]]), b) for b in reps if b != a]
                    if o: second[m[x]] = max(o) + (float(A[x, reps[a]]),)
                if len(g) == 1: let[m[g[0]]] = nl; nl += 1
                else:
                    sub = D[np.ix_(g, g)]; cut = 100 - max(90.0, float(np.median([Tof(lens[m[x]]) for x in g])))
                    ll = fcluster(linkage((100 - sub)[np.triu_indices(len(g), 1)].astype(np.float64), method='average'), cut, 'distance')
                    for x, b in zip(g, ll): let[m[x]] = nl + int(b)
                    nl += len(g) + 1
                nf += 1
            for a, b in second.items():
                if a in [m[x] for x in range(k)] and isinstance(b[1], (int, np.integer)) and b[1] in reps: second[a] = (b[0], fam[m[reps[b[1]]]], b[2])
    # ---------- assemble all supported classes: complex families + simple-repeat families
    key = {}                      # class name -> (family key, letter key)
    for i in range(n): key[names[i]] = (('F', fam[i]), ('L', let[i]))
    for r in sup:
        if r['skind'] != 'complex': k = (r['skind'], r['motif']); key[r['array_id'] + '|' + r['monomer_class']] = (k, k)
    rec = {r['array_id'] + '|' + r['monomer_class']: r for r in sup}; ixn = {x: i for i, x in enumerate(names)}
    fmem = collections.defaultdict(list); lmem = collections.defaultdict(list)
    for k, (a, b) in key.items(): fmem[a].append(k); lmem[b].append(k)
    fbp = {a: sum(rec[k]['good_bp'] for k in m) for a, m in fmem.items()}; lbp = {a: sum(rec[k]['good_bp'] for k in m) for a, m in lmem.items()}
    v45 = {}
    for d in sdirs(G, R):
        for r in csv.DictReader(open(d + '/famcirc.tsv'), delimiter='\t'):
            k = r['array_id'] + '|' + r['monomer_class']
            if k in key and r['hit_subgenome'] == G and r['circ_identity'] != 'NA' and float(r['circ_identity']) >= 75: v45[k] = r['best_family']
    vote = collections.defaultdict(collections.Counter); back = collections.defaultdict(collections.Counter)
    for k, o in v45.items():
        if key[k][0][0] == 'F': vote[key[k][0]][o] += rec[k]['good_bp']; back[o][key[k][0]] += rec[k]['good_bp']
    fname = {}; used = set()
    for a in fmem:
        if a[0] != 'F': fname[a] = f'{G}Sat{"Micro" if a[0] == "micro" else "LowC"}_{a[1]}'   # 2026-11-16: 'GarSat' / 'MacSat' prefix kept (chain scripts tell the genome from it)
    for a in sorted([x for x in fbp if x[0] == 'F'], key=lambda x: -fbp[x]):
        if vote[a]:
            o = vote[a].most_common(1)[0][0]; b = vote[a][o]
            if back[o].most_common(1)[0][0] == a and o not in used and sum(vote[a].values()) >= 0.5 * fbp[a] and b >= 0.5 * sum(back[o].values()): fname[a] = o; used.add(o)
    c = 10000
    for a in sorted([x for x in fbp if x[0] == 'F'], key=lambda x: (-fbp[x], x)):
        if a not in fname: c += 1; fname[a] = f'{G}Sat{c}'
    lname = {}
    for a, m in fmem.items():
        if a[0] != 'F': lname[a] = fname[a] + '.L01'; continue
        for r_, l in enumerate(sorted({key[k][1] for k in m}, key=lambda x: (-lbp[x], x)), 1): lname[l] = f'{fname[a]}.L{r_:02d}'
    rep = lambda m: max(m, key=lambda k: (rec[k]['good_bp'], k))
    gc = lambda s: round(100 * (s.count('G') + s.count('C')) / len(s), 1)
    stat = {}
    for a, m in fmem.items():
        if a[0] != 'F': stat[a] = ('NA', 'NA', 'NA', 'simple repeat'); continue
        if len(m) == 1: stat[a] = ('NA', 'NA', f'{Tof(rec[m[0]]["length_bp"]):.0f}', 'single class'); continue
        r_ = rep(m); v = [idrep[ixn[k]] for k in m if k != r_]; th = float(np.median([Tof(rec[k]['length_bp']) for k in m]))
        stat[a] = (f'{np.mean(v):.1f}', f'{np.min(v):.1f}', f'{th:.0f}', 'coherent' if np.mean(v) >= th else 'loose')
    with open(f'{OUT}/classes_families.tsv', 'w', newline='\n') as fh:
        fh.write('array_id\tmonomer_class\tset\tkind\tlength_bp\tcopies\tgood_copies\tgood_bp\tsequence_type\tfamily\tletter\tidentity_to_representative\tconfidence\tflexible\tsecond_family\tv45_best_family_same_genome\n')
        for r in allc:
            k = r['array_id'] + '|' + r['monomer_class']; b = f"{r['array_id']}\t{r['monomer_class']}\t{r['set']}\t{r['kind']}\t{r['length_bp']}\t{r['copies']}\t{r['good_copies']}\t{r['good_bp']}\t"
            if k not in key: fh.write(b + 'unsupported\tunsupported\tunsupported\tNA\tNA\tNA\tNA\tNA\n'); continue
            a, l = key[k]
            if a[0] != 'F': fh.write(b + f'{a[0]}\t{fname[a]}\t{lname[a]}\tNA\tNA\t0\tnone\t{v45.get(k, "NA")}\n'); continue
            i = ixn[k]; s2 = second.get(i); flex = int(bool(s2) and s2[0] >= s2[2] - 3 and len(fmem[a]) > 1)
            fh.write(b + f'complex\t{fname[a]}\t{lname[l]}\t{idrep.get(i, 100.0):.1f}\t{stat[a][3]}\t{flex}\t{fname[("F", s2[1])] if s2 and ("F", s2[1]) in fname else "none"}\t{v45.get(k, "NA")}\n')
    with open(f'{OUT}/families.tsv', 'w', newline='\n') as fh, open(f'{OUT}/family_representatives.fa', 'w', newline='\n') as fa:
        fh.write('family\tsequence_type\tname_source\tconfident_bp\tn_classes\tn_arrays\tn_letters\tmean_confidence\tstatus\trepresentative\trep_length_bp\trep_GC_percent\tmin_length_bp\tmax_length_bp\tcohesion_mean_identity\tcohesion_min_identity\tfamily_threshold\n')
        for a in sorted(fbp, key=lambda x: (-fbp[x], str(x))):
            m = fmem[a]; r_ = rep(m); L = [rec[k]['length_bp'] for k in m]; s = stat[a]
            fh.write(f'{fname[a]}\t{"complex" if a[0] == "F" else a[0]}\t{"v4.5 reciprocal best" if fname[a] in used else "motif" if a[0] != "F" else "new"}\t{fbp[a]}\t{len(m)}\t{len({k.split("|")[0] for k in m})}\t{len({key[k][1] for k in m})}\t'
                     f'{s[0]}\t{s[3]}\t{r_}\t{rec[r_]["length_bp"]}\t{gc(rec[r_]["sequence"])}\t{min(L)}\t{max(L)}\t{s[0]}\t{s[1]}\t{s[2]}\n')
            fa.write(f'>{fname[a]} representative={r_} confident_bp={fbp[a]} n_classes={len(m)} status={s[3].replace(" ", "_")}\n{rec[r_]["sequence"]}\n')
    with open(f'{OUT}/letters.tsv', 'w', newline='\n') as fh, open(f'{OUT}/letters_book.fa', 'w', newline='\n') as fa:
        fh.write('letter\tfamily\tconfident_bp\tn_classes\tn_arrays\trepresentative\trep_length_bp\trep_GC_percent\n')
        for l in sorted(lmem, key=lambda x: (-lbp[x], str(x))):
            m = lmem[l]; r_ = rep(m)
            fh.write(f'{lname[l]}\t{fname[key[r_][0]]}\t{lbp[l]}\t{len(m)}\t{len({k.split("|")[0] for k in m})}\t{r_}\t{rec[r_]["length_bp"]}\t{gc(rec[r_]["sequence"])}\n')
            fa.write(f'>{lname[l]} representative={r_} confident_bp={lbp[l]}\n{rec[r_]["sequence"]}\n')
    with open(f'{OUT}/crosswalk_v45.tsv', 'w', newline='\n') as fh:
        fh.write('denovo_family\tv45_family\tbp_shared\tshare_of_denovo_family_bp\tshare_of_v45_votes_bp\tname_inherited\n')
        for a in sorted(vote, key=lambda x: -fbp[x]):
            for o, b in vote[a].most_common(): fh.write(f'{fname[a]}\t{o}\t{b}\t{b / fbp[a]:.3f}\t{b / sum(back[o].values()):.3f}\t{int(fname[a] == o)}\n')
    F = [a for a in fmem if a[0] == 'F']; multi = [a for a in F if len(fmem[a]) > 1]; coh = [a for a in multi if stat[a][3] == 'coherent']
    say(f'complex families {len(F)}: {len(multi)} with > 1 class ({100 * sum(fbp[a] for a in multi) / tot:.1f} % of confident bp); coherent {len(coh)} ({100 * sum(fbp[a] for a in coh) / tot:.1f} %), loose {len(multi) - len(coh)} ({100 * sum(fbp[a] for a in multi if a not in coh) / tot:.1f} %)')
    say(f'simple-repeat families {len(fmem) - len(F)} ({100 * sum(fbp[a] for a in fmem if a[0] != "F") / tot:.1f} % of confident bp); letters {len(lmem)}; largest complex family {max(len(fmem[a]) for a in F)} classes')
    say(f'names inherited from v4.5: {len(used)} families, {100 * sum(fbp[a] for a in F if fname[a] in used) / tot:.1f} % of confident bp')
    say('top families: ' + '; '.join(f'{fname[a]} {fbp[a] / 1e6:.2f} Mb ({len(fmem[a])} classes, {stat[a][3]}, mean id {stat[a][0]})' for a in sorted(fbp, key=lambda x: -fbp[x])[:14]))
    say(f'done, {(time.time() - t0) / 60:.1f} min')
