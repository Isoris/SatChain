"""cmc_terminal.py (SatChain v5.0; NEW 2026-11-29; decisions addendum v1.1, "Terminal enrichment"): are COMPOUND repeats
found toward chromosome ends more than (i) the callable genome and (ii) simple-repeat arrays of the same kind?
Background (ii) is the one that matters: simple repeats themselves are end-biased, so only a comparison with matched
(motif)n arrays shows an enrichment that is specific to compounds.

Units. block = one (motif)n block of the compound scan (<G>_compounds.tsv; class compound / interrupted (motif)n / plain (motif)n).
       locus = blocks of one chromosome merged within LOCUS_GAP (100 kb): a locus is compound when it holds >= 1 compound block.
       Loci are the sensitivity unit, because neighbouring blocks are not independent.
Terminal zone = the first and the last FRAC of each chromosome (FRAC 0.10; sensitivity 0.05, 0.15); a unit is terminal when its
midpoint lies in a zone. Callable = not in an assembly gap.
Tests per genome and FRAC:
  (i)  callable genome: expected share = callable bp in the zones / callable bp; observed share of compound units; ratio.
       Descriptive (no P): units are not uniform draws from the genome.
  (ii) matched arrays: compound labels are permuted among ALL blocks inside strata = chromosome x motif x length bin (log2 of
       block length), N_PERM draws, fixed seed. Statistic = number of compound units in the zones. Reported: observed, null mean,
       ratio, two-sided empirical P = (1 + #|null - mean| >= |obs - mean|) / (B + 1), and the Mantel-Haenszel odds ratio over the
       strata with its informative strata (strata holding both labels and both positions). Loci: strata = chromosome x bin of
       summed array bp.
  sensitivity: units within GAP_NEAR of an assembly gap left out (detection opportunity next to gaps differs).
Profile: share of units per decile of relative distance to the nearest chromosome end (0 = end, 1 = middle), compound against
all blocks.
Writes <out>/cmc_terminal_summary.tsv, cmc_terminal_profile.tsv, cmc_terminal_units.tsv.gz.
usage: cmc_terminal.py [--genomes Gar Mac] [--compounds DIR] [--out DIR] [--exclude-bed BED]"""
import argparse, collections, csv, gzip, math, os, random, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sc5, layers_common as LC, checkpoint as CK

FRACS = (0.10, 0.05, 0.15); LOCUS_GAP = 100_000; GAP_NEAR = 10_000; N_PERM = 499; SEED = 1     # 499 draws (author rule 2026-11-29: permutations in minutes; P floor 0.002); 2000 = the earlier schedule, --n-perm 2000 reproduces it


def f(x, n=4): return '' if x is None else (f'{x:.{n}f}' if isinstance(x, float) else str(x))


def mh_or(strata):
    """Mantel-Haenszel odds ratio; strata = list of (a, b, c, d) = compound terminal, compound not, other terminal, other not."""
    num = den = 0.0; inf = 0
    for a, b, c, d in strata:
        n = a + b + c + d
        if n == 0 or (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0: continue
        inf += 1; num += a * d / n; den += b * c / n
    return (num / den if den > 0 else None), inf


def test(units, zone_of, rng):
    """units = list of dicts (compound 0/1, stratum, mid, chrom). -> observed count, null mean, ratio, P, MH odds ratio."""
    term = [zone_of(u) for u in units]; lab = [u['compound'] for u in units]; obs = sum(t and l for t, l in zip(term, lab))
    by = collections.defaultdict(list)
    for i, u in enumerate(units): by[u['stratum']].append(i)
    tabs = []
    for idx in by.values():
        a = sum(1 for i in idx if lab[i] and term[i]); b = sum(1 for i in idx if lab[i] and not term[i]); c = sum(1 for i in idx if not lab[i] and term[i]); d = sum(1 for i in idx if not lab[i] and not term[i]); tabs.append((a, b, c, d))
    orr, inf = mh_or(tabs); null = []
    groups = [(idx, sum(lab[i] for i in idx), [term[i] for i in idx]) for idx in by.values()]
    for _ in range(N_PERM):
        s = 0
        for idx, k, tm in groups:
            if k and any(tm): s += sum(rng.sample(tm, k))
        null.append(s)
    mean = sum(null) / len(null); dev = abs(obs - mean)
    p = (1 + sum(1 for v in null if abs(v - mean) >= dev - 1e-9)) / (len(null) + 1)
    return obs, mean, (obs / mean if mean else None), p, orr, inf, len(by)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--genomes', nargs='*'); ap.add_argument('--compounds', default=''); ap.add_argument('--out', default=''); ap.add_argument('--exclude-bed', default=''); ap.add_argument('--n-perm', type=int, default=0)
    global N_PERM
    a = ap.parse_args(); N_PERM = a.n_perm or N_PERM; R = sc5.run_root(); CD = a.compounds or f'{R}/epath/compounds'; OUT = a.out or f'{R}/epath/module_conservation'; os.makedirs(OUT, exist_ok=True)
    GEN = a.genomes or sc5.genomes(); excl = LC.Index()
    if a.exclude_bed:
        for ln in open(a.exclude_bed, encoding='utf-8'):
            if ln.strip() and not ln.startswith('#'): c, s, e = ln.split('\t')[:3]; excl.add(c, int(s), int(e))
    excl.finish(); srow, prow, urow = [], [], []
    for G in GEN:
        fa = LC.Fai(sc5.fasta(G)); gaps = LC.Index(); gl = collections.defaultdict(list)
        for ln in open(sc5.gaps(G), encoding='utf-8'):
            p = ln.split('\t')
            if len(p) >= 3 and int(p[2]) > int(p[1]): gaps.add(p[0], int(p[1]), int(p[2])); gl[p[0]].append((int(p[1]), int(p[2])))
        gaps.finish()
        blocks = []
        for r in LC.rd(os.path.join(CD, f'{G}_compounds.tsv')):
            if not r['class']: continue
            c, s, e = r['chrom'], int(r['start0']), int(r['end'])
            if excl.q(c, s, e): continue
            L = fa.length(c); mid = (s + e) / 2; rel = min(mid, L - mid) / (L / 2)
            blocks.append(dict(genome=G, chrom=c, start0=s, end=e, mid=mid, L=L, rel=rel, motif=r['motif'], cls=r['class'], compound=int(r['class'] == 'compound'), bp=e - s,
                               near_gap=int(bool(gaps.q(c, max(0, s - GAP_NEAR), e + GAP_NEAR))), stratum=(c, r['motif'], int(math.log2(max(1, e - s))))))
        # loci: blocks merged within LOCUS_GAP on one chromosome
        loci = []; bych = collections.defaultdict(list)
        for b in blocks: bych[b['chrom']].append(b)
        for c, bl in bych.items():
            bl.sort(key=lambda b: b['start0']); cur = [bl[0]]
            for b in bl[1:] + [None]:
                if b is not None and b['start0'] - max(x['end'] for x in cur) <= LOCUS_GAP: cur.append(b); continue
                s = cur[0]['start0']; e = max(x['end'] for x in cur); L = cur[0]['L']; mid = (s + e) / 2; bp = sum(x['bp'] for x in cur)
                loci.append(dict(genome=G, chrom=c, start0=s, end=e, mid=mid, L=L, rel=min(mid, L - mid) / (L / 2), compound=int(any(x['compound'] for x in cur)), bp=bp, blocks=len(cur),
                                 near_gap=int(any(x['near_gap'] for x in cur)), stratum=(c, int(math.log2(max(1, bp))))))
                if b is not None: cur = [b]
        for b in blocks: urow.append([G, 'block', b['chrom'], b['start0'], b['end'], b['motif'], b['cls'], b['compound'], f(b['rel']), b['near_gap']])
        for b in loci: urow.append([G, 'locus_100kb', b['chrom'], b['start0'], b['end'], '', '', b['compound'], f(b['rel']), b['near_gap']])
        chroms = sorted({b['chrom'] for b in blocks})
        for frac in FRACS:
            zone = lambda u, fr=frac: u['mid'] < fr * u['L'] or u['mid'] >= (1 - fr) * u['L']
            tot = zt = 0
            for c in chroms:
                L = fa.length(c); tot += L - sum(e - s for s, e in gl[c])
                for lo, hi in ((0, int(frac * L)), (int((1 - frac) * L), L)): zt += (hi - lo) - sum(max(0, min(e, hi) - max(s, lo)) for s, e in gl[c])
            exp_share = zt / tot
            for unit, U in (('block', blocks), ('locus_100kb', loci)):
                for sens, V in (('all units', U), (f'units within {GAP_NEAR} bp of an assembly gap left out', [u for u in U if not u['near_gap']])):
                    comp = [u for u in V if u['compound']]; nt = sum(1 for u in comp if zone(u)); share = nt / len(comp) if comp else None
                    allt = sum(1 for u in V if zone(u)) / len(V) if V else None
                    obs, mean, ratio, p, orr, inf, nstr = test(V, zone, random.Random(CK.seed_of(f'{G}|{frac}|{unit}|{sens}', SEED)))
                    srow.append(dict(genome=G, terminal_fraction_each_end=frac, unit=unit, sensitivity=sens, units=len(V), compound_units=len(comp), compound_terminal=nt, compound_terminal_share=f(share),
                                     all_units_terminal_share=f(allt), callable_genome_terminal_share=f(exp_share), ratio_vs_callable_genome=f(share / exp_share if share is not None else None, 2),
                                     matched_null_mean_terminal=f(mean, 1), ratio_vs_matched_arrays=f(ratio, 3), P_two_sided_matched=f(p), MH_odds_ratio=f(orr, 3), strata=nstr, informative_strata=inf, permutations=N_PERM))
        for unit, U in (('block', blocks), ('locus_100kb', loci)):
            for name, V in (('compound', [u for u in U if u['compound']]), ('all units', U)):
                cnt = collections.Counter(min(9, int(u['rel'] * 10)) for u in V)
                for d in range(10): prow.append(dict(genome=G, unit=unit, set=name, decile_of_relative_distance_to_nearest_end=f'{d / 10:.1f}-{(d + 1) / 10:.1f}', units=cnt[d], share=f(cnt[d] / len(V) if V else None)))
    LC.wr(os.path.join(OUT, 'cmc_terminal_summary.tsv'), list(srow[0]), srow, comments=['# terminal = midpoint in the first or last fraction of the chromosome; callable = outside assembly gaps',
                                                                                       '# matched arrays: compound labels permuted among all (motif)n blocks inside chromosome x motif x log2 length bin (loci: chromosome x log2 summed array bp)',
                                                                                       '# ratio_vs_callable_genome is descriptive; the test of a compound-specific end bias is the matched one'])
    LC.wr(os.path.join(OUT, 'cmc_terminal_profile.tsv'), list(prow[0]), prow, comments=['# 0 = chromosome end, 1 = middle of the chromosome'])
    with gzip.open(os.path.join(OUT, 'cmc_terminal_units.tsv.gz'), 'wt', encoding='utf-8', newline='') as h:
        w = csv.writer(h, delimiter='\t', lineterminator='\n'); w.writerow(['genome', 'unit', 'chrom', 'start0', 'end', 'motif', 'class', 'compound', 'relative_distance_to_nearest_end', 'near_assembly_gap']); w.writerows(urow)
    for r in srow:
        if r['sensitivity'] == 'all units': print(r['genome'], r['terminal_fraction_each_end'], r['unit'], 'compound', r['compound_units'], 'terminal share', r['compound_terminal_share'], 'all arrays', r['all_units_terminal_share'], 'genome', r['callable_genome_terminal_share'],
                                                  '| vs genome x', r['ratio_vs_callable_genome'], '| vs matched x', r['ratio_vs_matched_arrays'], 'P', r['P_two_sided_matched'], 'MH OR', r['MH_odds_ratio'], 'inf strata', r['informative_strata'])


if __name__ == '__main__': main()
