"""e_survey_questions.py  (2026-11-21, E-element survey)
Explicit answers per element x genome, from occurrences.tsv.gz, flank_groups.tsv, element_summary.tsv:
 (1) chromosomes with occurrences; several chromosomes (>= 2)? observed vs NEG- shuffled expectation (Poisson upper tail,
     expectation = mean of 3 shuffles floored at 1/3; above_NEG = P < 0.001)
 (2) independent loci vs repeated copies in one locus: loci = clusters of occurrences whose neighbours are <= 10 kb apart
 (3) cross-chromosome flank sharing: occurrences in a flank group that spans >= 2 chromosomes (or both genomes),
     with the NEG- expectation of occurrences having any flank partner (random matched positions, pooled pair rate)
 (4) primitive motif at each occurrence (v4.9 Micro/LowC runs, detector calls with period <= 9, compound blocks):
     (AC)n, (AG)n, other motif, none
 (5) TE context (EDTA class at the occurrence midpoint)
Low-information flag: element <= 16 bp, or >= 85% of the element made of two bases (AT-, GT-, AG-rich ...).
Output: element_answers.tsv"""
import sys, gzip, csv
from collections import Counter, defaultdict
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/e_survey_2026-11-20/'
LOCUS_GAP = 10_000
import math
def pois_sf(n, lam):
    """P(X >= n) for Poisson(lam); lam floored at 1/3 (one hit in 3 shuffles)"""
    lam = max(lam, 1 / 3)
    if n <= 0: return 1.0
    if lam > 30:                                   # normal approximation (exp(-lam) underflows for large lam)
        return 0.5 * math.erfc((n - 0.5 - lam) / math.sqrt(2 * lam))
    term = math.exp(-lam); cdf = term
    for i in range(1, n):
        term *= lam / i; cdf += term
        if cdf >= 1: return 0.0
    return max(0.0, 1 - cdf)
def lowinfo(s):
    c = Counter(s); two = max(c[a] + c[b] for a in 'ACGT' for b in 'ACGT' if a < b) / len(s)
    return len(s) <= 16 or two >= 0.85, round(two, 2)
def motif_class(o):
    m = set(x for x in (o['simple_motifs'] + ',' + o['compound_motifs']).split(',') if x)
    if not m: return 'none'
    if 'AC' in m: return '(AC)n'
    if 'AG' in m: return '(AG)n'
    return 'other:' + '/'.join(sorted(m))
def main():
    els = {r['element']: r for r in io.rows(OUT + 'elements_scanned.tsv') if r['kind'] == 'real'}
    S = {(r['element'], r['genome']): r for r in io.rows(OUT + 'element_summary.tsv')}
    fgch = {r['flank_group']: (int(r['chromosomes']), int(r['Gar']) > 0 and int(r['Mac']) > 0) for r in io.rows(OUT + 'flank_groups.tsv')}
    pos = defaultdict(list); mot = defaultdict(Counter); te = defaultdict(Counter); cross = Counter(); crossG = Counter(); fa = Counter()
    with gzip.open(OUT + 'occurrences.tsv.gz', 'rt') as fh:
        for o in csv.DictReader(fh, delimiter='\t'):
            k = (o['element'], o['genome']); pos[k].append((o['chrom'], int(o['start0'])))
            mot[k][motif_class(o)] += 1
            if o['TE_class']: te[k][o['TE_class']] += 1
            if o['flank_analysed'] == 'True':
                fa[k] += 1
                g = fgch.get(o['flank_group'])
                if g and g[0] >= 2: cross[k] += 1
                if g and g[1]: crossG[k] += 1
    rows = []
    for e, el in els.items():
        li, two = lowinfo(el['sequence'])
        for G in ('Gar', 'Mac'):
            k = (e, G); p = sorted(pos[k]); s = S.get(k, {})
            loci = [];
            for ch, x in p:
                if loci and loci[-1][0] == ch and x - loci[-1][2] <= LOCUS_GAP: loci[-1][2] = x; loci[-1][3] += 1
                else: loci.append([ch, x, x, 1])
            chs = Counter(ch for ch, x in p)
            big = max(loci, key=lambda l: l[3]) if loci else None
            n = len(p); m = mot[k]
            rows.append(dict(element=e, genome=G, sequence=el['sequence'], length=el['length'], low_information=li, two_base_share=two,
                             occurrences=n, NEG_shuffle_expected=s.get('NEG_shuffle_expected_total', ''), obs_over_NEG=s.get('obs_over_NEG', ''),
                             chromosomes=len(chs), several_chromosomes=len(chs) >= 2,
                             P_vs_NEG_poisson=f"{pois_sf(n, float(s['NEG_shuffle_expected_total'])):.1e}" if s else '', above_NEG=(pois_sf(n, float(s['NEG_shuffle_expected_total'])) < 1e-3) if s else '',
                             loci_10kb=len(loci), loci_with_2plus=sum(1 for l in loci if l[3] >= 2), single_copy_loci=sum(1 for l in loci if l[3] == 1),
                             largest_locus=f"{big[0]}:{big[1]}-{big[2]} ({big[3]} copies)" if big else '',
                             flank_analysed=fa[k], in_multichromosome_flank_group=cross[k], in_flank_group_spanning_both_genomes=crossG[k],
                             with_flank_partner=s.get('with_flank_partner', ''), NEG_expected_with_flank_partner=s.get('NEG_expected_with_flank_partner', ''),
                             motif_ACn=m['(AC)n'], motif_AGn=m['(AG)n'], motif_other=sum(v for x, v in m.items() if x.startswith('other')), motif_none=m['none'],
                             other_motifs=';'.join(f'{x[6:]}:{v}' for x, v in m.most_common() if x.startswith('other'))[:200],
                             TE_occurrences=sum(te[k].values()), TE_top=';'.join(f'{x}:{v}' for x, v in te[k].most_common(4))))
    io.write_table(OUT + 'element_answers.tsv', rows)
    print('rows', len(rows))
if __name__ == '__main__':
    main()
