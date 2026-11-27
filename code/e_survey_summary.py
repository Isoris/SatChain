"""e_survey_summary.py  (2026-11-20, E-element survey)
Per-element x genome summary of the genome-wide element scan: occurrences by primary context, observed vs NEG- shuffled
expectation (mean of 3 composition-kept shuffles, same scan rule), occurrences outside tandem regions that share flank
homology with tandem copies, flank groups, POS- recall of called copies.
Inputs: occurrences.tsv.gz, tmp/neg_hits_context.tsv, tmp/recall_{G}.tsv, elements_scanned.tsv.
Output: element_summary.tsv, controls_scan_NEG_shuffle.tsv, controls_scan_POS_recall.tsv, flank_groups.tsv"""
import sys, gzip, csv
from collections import Counter, defaultdict
sys.path.insert(0, 'F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15/code')
from satutils import io
OUT = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18/extras/e_survey_2026-11-20/'
CTX = ['own_compound', 'other_compound_same_motif', 'compound_other_motif', 'simple_seq_same_motif', 'simple_seq_other_motif', 'satellite_or_other_tandem', 'TE', 'gene_exon', 'gene_intron', 'none']
def cx(c): return 'TE' if c.startswith('TE:') else c
def main():
    els = [r for r in io.rows(OUT + 'elements_scanned.tsv') if r['kind'] == 'real']
    neg = io.rows(OUT + 'tmp/neg_hits_context.tsv')
    rec = {(r['genome'], r['element']): r for G in ('Gar', 'Mac') for r in io.rows(OUT + f'tmp/recall_{G}.tsv')}
    C = defaultdict(Counter); GRP = defaultdict(list)
    with gzip.open(OUT + 'occurrences.tsv.gz', 'rt') as fh:
        for o in csv.DictReader(fh, delimiter='	'):
            k = (o['genome'], o['element']); c = C[k]
            c['occ'] += 1; c['ctx_' + cx(o['primary_context'])] += 1; c['exact'] += o['class'] == 'exact'; c['plus'] += o['strand'] == '+'; c['minus'] += o['strand'] == '-'
            if o['in_tandem_region'] == 'False':
                c['outside'] += 1; c['out_pt'] += o['partner_in_tandem'] == 'True'; c['out_po'] += o['partner_in_own_compound'] == 'True'
            if o['flank_analysed'] == 'True':
                c['fa'] += 1; c['wp'] += o['flank_partners'] not in ('0', ''); c['og'] += o['partner_other_genome'] == 'True'
                if o['flank_group'] != 'singleton':
                    GRP[o['flank_group']].append((o['genome'], o['chrom'], o['start0'], o['in_tandem_region'] == 'True', o['own_compound'] == 'True', cx(o['primary_context']), o['TE_class'], o['element']))
    N = defaultdict(Counter); NT = Counter(); NO = Counter()
    for r in neg:
        n = int(r['count']); N[(r['genome'], r['parent'])][cx(r['primary_context'])] += n; NT[(r['genome'], r['parent'])] += n
        if r['in_tandem_region'] == 'False': NO[(r['genome'], r['parent'])] += n
    grp_by_el = defaultdict(Counter)
    for g, os_ in GRP.items(): grp_by_el[(os_[0][7])][g] = len(os_)
    fc = [r for r in io.rows(OUT + 'controls_flank_homology.tsv') if r['control'] == 'NEG-random_matched_positions' and r['stratum'] == 'all']
    rate = float(fc[0]['pair_edge_rate']) if fc else 0.0
    rows = []; negrows = []; recrows = []
    for e in els:
        for G in ('Gar', 'Mac'):
            c = C[(G, e['element'])]; exp = NT[(G, e['element'])] / 3; n = c['occ']
            gs = Counter()
            for g, os_ in GRP.items():
                if os_[0][7] == e['element']: gs[g] = sum(1 for x in os_ if x[0] == G)
            gs = Counter({g: v for g, v in gs.items() if v})
            r = dict(element=e['element'], source=e['source'], library_genome=e['genome_of_library'], motif=e['motif'], sequence=e['sequence'], length=e['length'], max_edits=e['k'], genome=G,
                     occurrences=n, exact=c['exact'], plus_strand=c['plus'], minus_strand=c['minus'])
            for k in CTX: r['n_' + k] = c['ctx_' + k]
            r['NEG_shuffle_expected_total'] = round(exp, 1); r['obs_over_NEG'] = round(n / exp, 1) if exp else ('inf' if n else '')
            r['outside_tandem'] = c['outside']; r['NEG_shuffle_expected_outside_tandem'] = round(NO[(G, e['element'])] / 3, 1)
            r['outside_tandem_flank_partner_in_tandem'] = c['out_pt']; r['outside_tandem_flank_partner_in_own_compound'] = c['out_po']
            r['flank_analysed'] = c['fa']; r['flank_groups_with_this_genome'] = len(gs); r['largest_flank_group_this_genome'] = max(gs.values()) if gs else 1
            r['with_flank_partner'] = c['wp']; r['NEG_expected_with_flank_partner'] = round(c['fa'] * (1 - (1 - rate) ** max(0, C[('Gar', e['element'])]['fa'] + C[('Mac', e['element'])]['fa'] - 1)), 1) if c['fa'] else 0
            r['with_partner_in_other_genome'] = c['og']
            rr = rec.get((G, e['element'])); r['called_copies'] = rr['called_copies'] if rr else ''; r['called_recovered'] = rr['recovered_by_scan'] if rr else ''
            rows.append(r)
            nr = dict(element=e['element'], genome=G, observed_total=n, NEG_expected_total=round(exp, 2))
            for k in CTX: nr['obs_' + k] = c['ctx_' + k]; nr['NEG_exp_' + k] = round(N[(G, e['element'])][k] / 3, 2)
            negrows.append(nr)
            if rr: recrows.append(dict(control='POS-recall_of_called_copies', element=e['element'], genome=G, called_copies=rr['called_copies'], recovered=rr['recovered_by_scan'],
                                       share=round(int(rr['recovered_by_scan']) / int(rr['called_copies']), 3) if int(rr['called_copies']) else ''))
    io.write_table(OUT + 'element_summary.tsv', rows); io.write_table(OUT + 'controls_scan_NEG_shuffle.tsv', negrows); io.write_table(OUT + 'controls_scan_POS_recall.tsv', recrows)
    fg = []
    for g, os_ in sorted(GRP.items(), key=lambda x: -len(x[1])):
        fg.append(dict(flank_group=g, element=os_[0][7], size=len(os_), Gar=sum(o[0] == 'Gar' for o in os_), Mac=sum(o[0] == 'Mac' for o in os_),
                       in_tandem=sum(o[3] for o in os_), own_compound=sum(o[4] for o in os_), chromosomes=len({(o[0], o[1]) for o in os_}),
                       contexts=';'.join(f'{k}:{v}' for k, v in Counter(o[5] for o in os_).most_common()),
                       TE_classes=';'.join(f'{k}:{v}' for k, v in Counter(o[6] for o in os_ if o[6]).most_common(3)), example=f"{os_[0][0]}:{os_[0][1]}:{os_[0][2]}"))
    io.write_table(OUT + 'flank_groups.tsv', fg)
    print('summary rows', len(rows), 'flank groups', len(fg))
if __name__ == '__main__':
    main()
