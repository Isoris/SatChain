"""h3_step2_shared.py (2026-11-21, lane H3_grape_modules, step 2). Shared ordered element architectures across loci and chromosomes.
Per genome, all compound blocks of the compound scan (elements above chance; consecutive copies of one element collapsed into a token;
token order read in the motif's + reading: reversed when most element copies of the block sit on the - flank strand).
Locus = compound blocks merged within 1 Mb on one chromosome (one satellite/(motif)n array cluster counts once).
WORD = 3 (or 4) consecutive tokens with distinct elements (ordered architecture of >= 3 elements).
Statistics: words found at >= 2 loci; words found on >= 2 chromosomes; and the same for words of 4.
NEG- = token order shuffled within each block (composition per block kept; re-collapsed), NREP replicates; P = (1 + #NEG >= obs)/(1 + NREP).
Slot-specific variants: for each observed word shared by >= 2 loci, occurrence pairs at different loci (up to 30 pairs per word); the first
copy of each slot token compared between the two occurrences: (a) same E-survey flank group (occurrences.tsv.gz, element + flank group,
'singleton' excluded), (b) same variant fingerprint (compound-scan variants incl. flank columns, identical non-empty sets), (c) Jaccard of
fingerprints, (d)-(e) the same on element columns only (flank columns can carry the neighbouring element). NEG- = the second copy replaced by a random copy of the same element from another locus (200 draws); P one-sided.
Outputs RESULTS/step2_words.tsv, step2_tests.tsv, step2_slot_pairs_summary.tsv."""
import sys, os, collections, random, statistics as st, bisect
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h3_common as C
rng = random.Random(20261121); NREP = 200; LOCUS = 1_000_000


def collapse(x):
    out = []
    for e in x:
        if not out or out[-1] != e: out.append(e)
    return out


def words(x, k):
    return {tuple(x[i:i + k]) for i in range(len(x) - k + 1) if len(set(x[i:i + k])) == k}


def stats(blocks, k):
    loc = collections.defaultdict(set); chs = collections.defaultdict(set)
    for b in blocks:
        for w in words(b['x'], k): loc[w].add(b['locus']); chs[w].add(b['chrom'])
    return sum(1 for v in loc.values() if len(v) >= 2), sum(1 for v in chs.values() if len(v) >= 2), loc, chs


def main():
    occ = C.read_occ_flank()
    W, T, S = [], [], []
    for G in ['Gar', 'Mac']:
        D = C.load_genome(G)
        blocks = []
        for bid, cp in D['copies'].items():
            if len(cp) < 2: continue
            x = collapse([c['name'] for c in cp]); toks = []
            for c in cp:
                if toks and toks[-1][0] == c['name']: toks[-1][1].append(c)
                else: toks.append([c['name'], [c]])
            rev = sum(1 for c in cp if c['strand'] == '-') > len(cp) / 2
            if rev: x = x[::-1]; toks = toks[::-1]
            if len(x) < 3: continue
            blocks.append(dict(bid=bid, chrom=cp[0]['chrom'], s=cp[0]['start0'], x=x, toks=toks, motif=cp[0]['motif']))
        # loci: merge within LOCUS per chromosome
        byc = collections.defaultdict(list)
        for b in blocks: byc[b['chrom']].append(b)
        nl = 0
        for ch, bs in byc.items():
            bs.sort(key=lambda b: b['s']); last = None
            for b in bs:
                if last is None or b['s'] - last > LOCUS: nl += 1
                b['locus'] = nl; last = b['s']
        for k in [3, 4]:
            o_l, o_c, loc, chs = stats(blocks, k)
            nl_, nc_ = [], []
            for _ in range(NREP):
                sh = []
                for b in blocks:
                    y = list(b['x']); rng.shuffle(y); sh.append(dict(x=collapse(y), locus=b['locus'], chrom=b['chrom']))
                a, c_, _, _ = stats(sh, k); nl_.append(a); nc_.append(c_)
            nw_total = len(loc)
            T.append((G, k, len(blocks), nl, nw_total, o_l, round(st.mean(nl_), 1), round(st.pstdev(nl_), 1), round(o_l / max(1e-9, st.mean(nl_)), 2), (1 + sum(1 for v in nl_ if v >= o_l)) / (1 + NREP),
                      o_c, round(st.mean(nc_), 1), round(st.pstdev(nc_), 1), round(o_c / max(1e-9, st.mean(nc_)), 2), (1 + sum(1 for v in nc_ if v >= o_c)) / (1 + NREP)))
            print(T[-1])
            if k == 3:
                for w, v in sorted(loc.items(), key=lambda kv: -len(kv[1])):
                    if len(v) >= 2: W.append((G, w[0].split('_')[1], '-'.join(w), len(v), len(chs[w]), ','.join(sorted(chs[w]))[:300]))
        # slot-specific variants / flank groups on k=3 shared words
        o_l, o_c, loc, chs = stats(blocks, 3)
        occs = collections.defaultdict(list)
        for b in blocks:
            for i in range(len(b['x']) - 2):
                w = tuple(b['x'][i:i + 3])
                if len(set(w)) == 3 and len(loc[w]) >= 2: occs[w].append((b, i))
        el_pool = collections.defaultdict(list)
        for b in blocks:
            for t in b['toks']: el_pool[t[0]].append((b['locus'], t[1][0]))
        fgc = {}
        def fg(c):
            key = (c['chrom'], c['start0'])
            if key not in fgc:
                f = C.flank_of(occ, G, c['chrom'], c['start0'], c['end']); fgc[key] = None if (f is None or f[1] == 'singleton') else f
            return fgc[key]
        import re
        rlen = {k: int(r['reference_bp']) for k, r in D['elements'].items()}
        def fpr(c): return frozenset(v for v in c['var'].split(';') if v)
        def fpe(c):
            L = rlen[c['name']]; out = set()
            for v in c['var'].split(';'):
                m = re.match(r'(-?\d+)', v)
                if m and 1 <= int(m.group(1)) <= L: out.add(v)
            return frozenset(out)
        def comp(c1, c2):
            f1, f2 = fg(c1), fg(c2); a, b = fpr(c1), fpr(c2); ae, be = fpe(c1), fpe(c2)
            return (None if (f1 is None or f2 is None) else int(f1 == f2), int(bool(a) and a == b), (len(a & b) / len(a | b)) if (a or b) else None,
                    int(bool(ae) and ae == be), (len(ae & be) / len(ae | be)) if (ae or be) else None)
        pairs = []
        for w, L in occs.items():
            pp = [(x, y) for i, x in enumerate(L) for y in L[i + 1:] if x[0]['locus'] != y[0]['locus']]
            rng.shuffle(pp)
            for (b1, i1), (b2, i2) in pp[:30]:
                for s in range(3): pairs.append((b1['toks'][i1 + s][1][0], b2['toks'][i2 + s][1][0], b1['locus'], w[s]))
        real = [comp(a, b) for a, b, _, _ in pairs]
        def agg(rr):
            f = [r[0] for r in rr if r[0] is not None]; v = [r[1] for r in rr]; j = [r[2] for r in rr if r[2] is not None]
            ve = [r[3] for r in rr]; je = [r[4] for r in rr if r[4] is not None]
            return (len(f), (sum(f) / len(f)) if f else float('nan'), sum(v) / max(1, len(v)), st.mean(j) if j else float('nan'), sum(ve) / max(1, len(ve)), st.mean(je) if je else float('nan'))
        ra = agg(real); negs = []
        for _ in range(200):
            rr = []
            for a, b, l1, e in pairs:
                pool = el_pool[e]; c2 = None
                for _t in range(20):
                    l2, cand = pool[rng.randrange(len(pool))]
                    if l2 != l1: c2 = cand; break
                if c2 is not None: rr.append(comp(a, c2))
            negs.append(agg(rr))
        for nm, ix in [('same_flank_group', 1), ('identical_variant_fingerprint', 2), ('fingerprint_jaccard', 3), ('identical_fingerprint_element_columns_only', 4), ('jaccard_element_columns_only', 5)]:
            nv = [n[ix] for n in negs if n[ix] == n[ix]]
            S.append((G, nm, len(pairs), ra[0] if ix == 1 else len(pairs), round(ra[ix], 4), round(st.mean(nv), 4) if nv else '', round(st.pstdev(nv), 4) if nv else '',
                      round(ra[ix] / st.mean(nv), 2) if nv and st.mean(nv) > 0 else '', (1 + sum(1 for v in nv if v >= ra[ix])) / (1 + len(nv)) if nv else ''))
            print(S[-1])
    C.io.write_table(f'{C.RES}/step2_tests.tsv', T, C.TAB.join(['genome', 'word_elements', 'compound_blocks_3plus_tokens', 'loci_1Mb', 'distinct_words', 'words_at_2plus_loci', 'NEG_shuffled_mean',
                                                               'NEG_sd', 'obs_over_NEG', 'P', 'words_on_2plus_chromosomes', 'NEG_shuffled_mean_chrom', 'NEG_sd_chrom', 'obs_over_NEG_chrom', 'P_chrom']))
    C.io.write_table(f'{C.RES}/step2_words.tsv', W, C.TAB.join(['genome', 'motif', 'word_3_elements_motif_reading', 'loci', 'chromosomes', 'chromosome_list']))
    C.io.write_table(f'{C.RES}/step2_slot_pairs_summary.tsv', S, C.TAB.join(['genome', 'measure', 'slot_pairs', 'pairs_with_measure', 'real', 'NEG_random_same_element_other_locus_mean', 'NEG_sd',
                                                                             'real_over_NEG', 'P_one_sided']))


if __name__ == '__main__':
    main()
