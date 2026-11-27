"""e_survey_own_control.py  (2026-11-20, E-element survey)
POS-/NEG- control for flank homology INSIDE a compound, where masking simple sequence leaves no usable flank.
Score = mean of left/right 200-bp flank identities (edlib NW, unmasked, element orientation).
For each element with own-compound copies in Mac (SAT01513 E1, the 15-bp element, ...): every copy's best score
against the other copies of the same element (copies > 400 bp apart).
NEG-: the same number of random positions inside other (AC)n compound blocks of the same genome
(compounds_v2 class == compound, motif AC, blocks outside Mac_SAT01513), best score among themselves; 5 replicates.
Output: controls_flank_identity_own_copies.tsv"""
import sys, gzip, csv, random
import numpy as np
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/code')
from e_survey_flank_identity import fl, score, OUT
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io
B = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/'
def best_scores(F, pos):
    out = []
    for i in range(len(F)):
        out.append(max((score(F[i], F[j]) for j in range(len(F)) if j != i and (pos[i][0] != pos[j][0] or abs(pos[i][1] - pos[j][1]) > 400)), default=0.0))
    return np.array(out)
def main():
    rnd = random.Random(9)
    own = {}
    with gzip.open(OUT + 'occurrences.tsv.gz', 'rt') as fh:
        for o in csv.DictReader(fh, delimiter='\t'):
            if o['own_compound'] == 'True' and o['genome'] == 'Mac' and o['element'].startswith('SAT01513'):
                own.setdefault(o['element'], []).append((o['chrom'], int(o['start0']), int(o['end']), o['strand']))
    comp = [r for r in io.rows(B + 'extras/compounds_v2/Mac_compounds.tsv') if r['class'] == 'compound' and r['motif'] == 'AC'
            and not (r['chrom'] == 'C_mac_LG22' and 360000 < int(r['start0']) < 530000)]
    rows = []
    for e, cp in sorted(own.items(), key=lambda x: -len(x[1])):
        if len(cp) < 5: continue
        cp = cp[:150]
        F = [fl('Mac', c, s, t, st) for c, s, t, st in cp]; b = best_scores(F, [(c, s) for c, s, t, st in cp])
        negs = []
        for rep in range(5):
            pos = []
            for _ in range(len(cp)):
                r = rnd.choice(comp); p = rnd.randrange(int(r['start0']), int(r['end'])); pos.append((r['chrom'], p, rnd.choice('+-')))
            Fn = [fl('Mac', c, p, p + 1, st) for c, p, st in pos]; negs.append(best_scores(Fn, [(c, p) for c, p, st in pos]))
        nb = np.concatenate(negs); thr = float(np.percentile(nb, 95))
        rows.append(('POS-own_copies', e, len(cp), round(float(np.median(b)), 3), round(float(np.mean(b >= 0.9)), 3), round(float(np.mean(b > thr)), 3)))
        rows.append(('NEG-random_AC_compound_positions', e, len(cp), round(float(np.median(nb)), 3), round(float(np.mean(nb >= 0.9)), 3), round(thr, 3)))
        print(e, rows[-2], rows[-1], flush=True)
    io.write_table(OUT + 'controls_flank_identity_own_copies.tsv', rows, 'control\telement\tn_positions\tmedian_best_partner_score\tshare_best_score_ge_0.90\tshare_above_NEG_p95 (NEG rows: the NEG p95 itself)')
if __name__ == '__main__':
    main()
