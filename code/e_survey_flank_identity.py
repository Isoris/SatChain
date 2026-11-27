"""e_survey_flank_identity.py  (2026-11-20, E-element survey)
Second flank-homology test that does NOT mask simple sequence (the k-mer test in e_survey_context.py masks it, which
leaves almost nothing around copies inside compounds). Metric: global alignment identity (edlib NW) of the 200-bp left
flanks and of the 200-bp right flanks, element orientation; pair score = mean of the two sides (both sides must agree
for a duplicated segment).
Comparisons, per element: (1) own-compound copies against each other (POS- for E1 in Mac_SAT01513: copies in duplicated
modules should find a near-identical partner); (2) every occurrence outside its own compound (both genomes) against all
own-compound copies (best score kept).
NEG- thresholds: random genome positions matched for masked (simple-sequence) flank fraction (tmp/neg_random_positions.tsv,
up to 60 per masked-fraction bin) are scored against the SAME own copies (best of N, like the real occurrences); an
outside occurrence counts as homologous to the own copies when its best score exceeds the 99th percentile of these NEG
best-of-own scores in its masked bin. Own-vs-own pairs use the random-pair p99 per bin (controls_flank_identity_NEG.tsv).
Outputs: flank_identity_pairs_summary.tsv (per element x genome), controls_flank_identity_NEG.tsv, tmp/flank_identity_best.tsv"""
import sys, gzip, csv, random
from collections import defaultdict, Counter
import numpy as np, edlib
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io, seq as sq
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/e_survey_2026-11-20/'
FA = 'F:/data/fClaHyb_func_annotation_v1.0/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.fa'
FL = 200; MAXOUT = 1500
fas = {G: io.Fasta(FA.format(G=G)) for G in ('Gar', 'Mac')}
def fl(G, ch, s, e, st):
    a, b = fas[G].get(ch, max(0, s - FL), s), fas[G].get(ch, e, e + FL)
    return (a, b) if st == '+' else (sq.rc(b), sq.rc(a))
def ident(x, y):
    if not x or not y: return 0.0
    d = edlib.align(x, y, mode='NW')['editDistance']; return 1 - d / max(len(x), len(y))
def score(f1, f2): return (ident(f1[0], f2[0]) + ident(f1[1], f2[1])) / 2
def mbin(m): return min(4, int(float(m) / 0.2))
def main():
    rnd = random.Random(3)
    neg = io.rows(OUT + 'tmp/neg_random_positions.tsv')
    nf = [(mbin(r['masked_frac']), fl(r['genome'], r['chrom'], int(r['pos']), int(r['pos']) + 1, rnd.choice('+-'))) for r in neg]
    byb = defaultdict(list)
    for b, f in nf: byb[b].append(f)
    thr = {}; rows = []
    for b in range(5):
        L = byb[b]; sc = []
        for _ in range(min(3000, len(L) * (len(L) - 1) // 2)):
            i, j = rnd.sample(range(len(L)), 2); sc.append(score(L[i], L[j]))
        thr[b] = float(np.percentile(sc, 99)) if sc else 1.0
        rows.append(('NEG-random_matched_pairs', f'masked {b*0.2:.1f}-{b*0.2+0.2:.1f}', len(L), len(sc), round(float(np.median(sc)), 3) if sc else '', round(thr[b], 3)))
    io.write_table(OUT + 'controls_flank_identity_NEG.tsv', rows, 'control\tstratum\tn_positions\tn_pairs\tmedian_score\tp99_score_threshold')
    occ = defaultdict(list)
    with gzip.open(OUT + 'occurrences.tsv.gz', 'rt') as fh:
        for o in csv.DictReader(fh, delimiter='\t'):
            if o['flank_analysed'] != 'True': continue
            occ[o['element']].append((o['genome'], o['chrom'], int(o['start0']), int(o['end']), o['strand'], o['own_compound'] == 'True', o['in_tandem_region'] == 'True', mbin(o['flank_masked_frac'] or 1)))
    summ = []; best_rows = []; negrows = []
    for e, os_ in occ.items():
        own = [o for o in os_ if o[5]]
        if not own: continue
        own = own[:300]; F = {o: fl(*o[:5]) for o in own}
        # (1) own vs own
        hom_own = 0; bo = []
        for o in own:
            b = max((score(F[o], F[p]) for p in own if p != o and abs(p[2] - o[2]) > 2 * FL), default=0.0); bo.append(b)
            hom_own += b > thr[o[7]]
        # NEG- best-of-own: random matched positions (per masked bin) scored against the same own copies
        te = {}
        for bb in range(5):
            L = byb[bb][:60]
            te[bb] = float(np.percentile([max(score(f, F[p]) for p in own) for f in L], 99)) if L else 1.0
        negrows.append([e] + [round(te[bb], 3) for bb in range(5)])
        # (2) outside own compound vs own copies
        outs = [o for o in os_ if not o[5]]; rnd.shuffle(outs); outs = outs[:MAXOUT]
        res = Counter()
        for o in outs:
            f = fl(*o[:5]); b = max(score(f, F[p]) for p in own)
            hit = b > te[o[7]]; res[(o[0], o[6], hit)] += 1
            if hit: best_rows.append((e, o[0], o[1], o[2], o[4], 'in_tandem' if o[6] else 'outside_tandem', round(b, 3)))
        for G in ('Gar', 'Mac'):
            summ.append(dict(element=e, genome=G, own_copies_compared=len(own) if own[0][0] == G else 0,
                             own_with_homologous_own_partner=hom_own if own[0][0] == G else 0,
                             median_best_own_partner_score=round(float(np.median(bo)), 3) if own[0][0] == G else '',
                             outside_own_compared=sum(v for k, v in res.items() if k[0] == G),
                             outside_own_homologous_to_own=sum(v for k, v in res.items() if k[0] == G and k[2]),
                             outside_tandem_compared=sum(v for k, v in res.items() if k[0] == G and not k[1]),
                             outside_tandem_homologous_to_own=sum(v for k, v in res.items() if k[0] == G and not k[1] and k[2])))
        print(e, len(own), hom_own, len(outs), flush=True)
    io.write_table(OUT + 'flank_identity_summary.tsv', summ)
    io.write_table(OUT + 'controls_flank_identity_NEG_best_of_own.tsv', negrows, 'element	p99_masked_0.0-0.2	p99_masked_0.2-0.4	p99_masked_0.4-0.6	p99_masked_0.6-0.8	p99_masked_0.8-1.0')
    io.write_table(OUT + 'tmp/flank_identity_best.tsv', best_rows, 'element\tgenome\tchrom\tstart0\tstrand\tregion\tbest_score_vs_own_copies')
if __name__ == '__main__':
    main()
