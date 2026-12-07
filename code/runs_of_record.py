#!/usr/bin/env python3
"""runs_of_record.py (v4.7, 2026-11-01; was satellite_FISH/runs_of_record_v4.6_2026-10-27/code/runs_of_record_v46.py, now in the repo
because the manuscript figures and tables read this format). From the 59 catalogue of each haplotype (after 59d: family_v46, name_v46,
tier; after 59f: seq_cluster) write the runs-of-record tables the downstream scripts expect:
  <dest>/<G>/runs_of_record.tsv  (haplotype, run_id, chrom, start0, end, run_bp, family, unit_bp, unit_class, copies, tier, verdict, fish_site_ok,
                                  source, array_id, name_v46, seq_cluster, element_class, gene_flag, centromeric_L1, cen_candidate_ror, carried_from)
  <dest>/<G>/runs_of_record.bed, family_totals.tsv, chrom_totals.tsv, centromere_check.tsv; <dest>/satellite_family_nomenclature.tsv
unit_class = catalogue unit_class (100-bp rule) with gene arrays as 'gene_array' (element_class); the optional array-levels table of
benchmarks/array_definition_2026-10-27 (v4.6 rlvl1 / rlvl2: HISTORY) is joined BY COORDINATES when given (--levels DIR) and kept as the
columns hist_v46_array_id, hist_v46_crosswalk (exact / partial / split / merged / ambiguous / unmatched; code/coord_crosswalk.py),
hist_v46_rlvl1, hist_v46_rlvl2 only (2026-12-04, WL45.PENDING.COORD_JOIN; until then joined by array id into rlvl1 / rlvl2).
Satellite bp of record = sum of satellite-class runs (overlaps were resolved in 59, so sum = union).
CANDIDATE CENTROMERE ARRAY, gene-array rule (2026-11-17, switch SATCHAIN_GENEARRAY_ELIGIBLE; author rule: tandem arrays of RNA genes, 5S rRNA /
tRNA / snRNA, are not eligible as the candidate centromere array of a chromosome). centromere_check.tsv is where the chain names the
candidate per chromosome (dominant_family of the candidate interval).
  '1' (default) = the table as it was (8 columns, byte-identical). Gene arrays and unresolved runs were already left out of
        satellite_bp_inside / dominant_family, but silently: an interval that holds only a gene array reads 'unsupported / none'.
  '0' = the rule made explicit, in NEW columns (the 8 old columns are kept and unchanged). An array = the runs of one locus
        (array_id_v46) of one state. States: satellite (unit >= 100 bp, element_class satellite: ELIGIBLE), minisatellite (unit < 100 bp:
        not eligible, as before), gene array (NOT eligible), unresolved (unit carries an intact gene but the annotation disagrees, or the
        reverse: a THIRD state; not eligible, as decided 2026-11-09 choice C, but reported in its own columns and never hidden).
        candidate_centromere_array = the eligible array with the most bp inside the interval (>= 1,000 bp inside), with family and bp;
        largest_tandem_array_in_interval = the largest array of ANY state inside; candidate_centromere_note = the wording, e.g.
        'no satellite candidate in the interval; largest tandem array there is a tRNA gene array';
        largest_eligible_array_on_chromosome with its distance to the interval, and largest_eligible_array_outside_interval = yes when
        that array lies outside the interval; unresolved_array_in_interval / unresolved_bp_inside / unresolved_treatment, and
        largest_array_on_chromosome_if_unresolved_counted (what the largest array would be if unresolved arrays were eligible);
        candidate_array_locus_gene_array_share / largest_eligible_array_locus_gene_array_share = share of the bp of that locus that is
        gene array (above 0: the satellite array sits in a locus that also holds a gene array; read it with care).
All of these are candidate centromere location calls (L1, sequence location), never confirmed centromeres.
usage: runs_of_record.py <cat59 dir> <func root (fClaHyb_func_annotation_v1.0)> <dest> [--tags Gar,Mac] [--levels DIR] [--version v4.7]"""
import os as _os5, sys as _sys5; _sys5.path.insert(0, _os5.path.dirname(_os5.path.abspath(__file__))); import sc5   # v5.0: genomes and paths from config
import os, csv, collections, argparse, pandas as pd
ap = argparse.ArgumentParser(); ap.add_argument('CAT'); ap.add_argument('R0'); ap.add_argument('OUT'); ap.add_argument('--tags', default=','.join(sc5.genomes())); ap.add_argument('--levels', default=''); ap.add_argument('--version', default='v4.7')
a = ap.parse_args(); nom = []
GENE_ELIG = os.environ.get('SATCHAIN_GENEARRAY_ELIGIBLE', '1')
if GENE_ELIG not in ('0', '1'): raise SystemExit(f"SATCHAIN_GENEARRAY_ELIGIBLE must be '1' (default, table as before) or '0' (gene-array rule in new columns), not {GENE_ELIG!r}")
CEN_MIN_INSIDE = 1000                                                  # bp of an array inside the candidate interval to count there
NEWCOLS = ['candidate_centromere_array', 'candidate_array_family', 'candidate_array_bp_inside', 'candidate_array_run_bp', 'largest_tandem_array_in_interval', 'largest_tandem_array_class',
           'largest_tandem_array_family', 'largest_tandem_array_bp_inside', 'candidate_centromere_note', 'largest_eligible_array_on_chromosome', 'largest_eligible_array_family', 'largest_eligible_array_run_bp',
           'largest_eligible_array_distance_to_interval_bp', 'largest_eligible_array_outside_interval', 'unresolved_array_in_interval', 'unresolved_bp_inside', 'unresolved_treatment', 'largest_array_on_chromosome_if_unresolved_counted',
           'candidate_array_locus_gene_array_share', 'largest_eligible_array_locus_gene_array_share']


def cen_rule(R, locus, c, s, e):
    """SATCHAIN_GENEARRAY_ELIGIBLE=0: the new columns of one candidate centromere interval (see the docstring)."""
    arr = {}
    for r, loc in zip(R[R.chrom == c].itertuples(), locus[R.chrom == c]):
        st = r.unit_class if r.unit_class in ('satellite', 'gene_array', 'unresolved') else 'minisatellite'
        d = arr.setdefault((loc, st), dict(locus=loc, state=st, bp=0, inside=0, lo=r.start0, hi=r.end, fam=collections.Counter(), fam_in=collections.Counter(), cls=collections.Counter()))
        ov = max(0, min(e, r.end) - max(s, r.start0)); d['bp'] += r.run_bp; d['inside'] += ov; d['lo'] = min(d['lo'], r.start0); d['hi'] = max(d['hi'], r.end)
        d['fam'][r.family] += r.run_bp; d['fam_in'][r.family] += ov; d['cls'][r.element_class.split(':', 1)[1] if ':' in r.element_class else ''] += r.run_bp
    for d in arr.values():
        d['dist'] = 0 if (d['lo'] < e and d['hi'] > s) else (s - d['hi'] if d['hi'] <= s else d['lo'] - e)
        d['family'] = max(sorted(d['fam_in']), key=lambda k: d['fam_in'][k]) if d['inside'] else max(sorted(d['fam']), key=lambda k: d['fam'][k])
        gc = max(sorted(d['cls']), key=lambda k: d['cls'][k]).replace('_', ' ')
        d['label'] = {'satellite': 'satellite array', 'minisatellite': 'minisatellite array (unit < 100 bp)', 'gene_array': f'{gc} gene array',
                      'unresolved': 'unresolved array (gene in the unit, annotation disagrees: third state, not eligible)'}[d['state']]
    lbp = collections.Counter(); gbp = collections.Counter()           # per locus: all run bp, gene-array run bp (an eligible array may sit in a gene-array locus)
    for d in arr.values(): lbp[d['locus']] += d['bp']; gbp[d['locus']] += d['bp'] if d['state'] == 'gene_array' else 0
    gsh = lambda d: f"{gbp[d['locus']] / max(1, lbp[d['locus']]):.3f}" if d else 'NA'
    key = lambda d: (d['inside'], d['bp'], d['locus'])
    ins = [d for d in arr.values() if d['inside'] >= CEN_MIN_INSIDE]; elig = [d for d in arr.values() if d['state'] == 'satellite']
    cand = max((d for d in ins if d['state'] == 'satellite'), key=key, default=None); top = max(ins, key=key, default=None)
    big = max(elig, key=lambda d: (d['bp'], d['locus']), default=None); unr = max((d for d in ins if d['state'] == 'unresolved'), key=key, default=None)
    bigu = max((d for d in arr.values() if d['state'] in ('satellite', 'unresolved')), key=lambda d: (d['bp'], d['locus']), default=None)
    art = lambda t: ('an ' if t[0] in 'aeiou' else 'a ') + t
    if top is None: note = 'no tandem array in the interval'
    elif cand is None: note = 'no satellite candidate in the interval; largest tandem array there is ' + art(top['label'])
    elif top is cand: note = 'satellite candidate in the interval'
    else: note = 'satellite candidate in the interval; a larger ' + top['label'] + ' lies in the interval (not eligible)'
    out = [cand['locus'] if cand else 'none', cand['family'] if cand else 'none', cand['inside'] if cand else 0, cand['bp'] if cand else 0,
           top['locus'] if top else 'none', top['label'] if top else 'none', top['family'] if top else 'none', top['inside'] if top else 0, note,
           big['locus'] if big else 'none', big['family'] if big else 'none', big['bp'] if big else 0, big['dist'] if big else 'NA',
           ('yes' if big['dist'] > 0 else 'no') if big else 'NA',
           f"{unr['locus']}:{unr['family']}" if unr else 'none', sum(d['inside'] for d in arr.values() if d['state'] == 'unresolved'),
           'not eligible (third state, choice C of 2026-11-09); reported here, not counted' if unr else 'none in the interval',
           'same' if (bigu is None or bigu['state'] == 'satellite') else f"{bigu['locus']}:{bigu['family']}:{bigu['bp']} bp:distance {bigu['dist']} bp", gsh(cand), gsh(big)]
    return [str(x) for x in out]


for h in a.tags.split(','):
    D = os.path.join(a.OUT, h); os.makedirs(D, exist_ok=True)
    C = pd.read_csv(f'{a.CAT}/59_catalogue_{h}.tsv', sep='\t', dtype={'consensus_GC': str})
    fam = C['family_v46'] if 'family_v46' in C else C['family']; name = C['name_v46'] if 'name_v46' in C else fam
    ucls = C.unit_class.where(~C.element_class.str.startswith('gene_array'), 'gene_array')
    # 2026-11-10 (v4.8 rerun; R5 verify open item 2): unresolved runs (choice C) are neither satellite, mini nor gene array
    ucls = ucls.where(C.element_class != 'unresolved', 'unresolved')
    R = pd.DataFrame(dict(haplotype=h, run_id=C.run_id, chrom=C.chrom, start0=C.start0, end=C.end, run_bp=C.bp, family=fam, unit_bp=C.unit_bp, unit_class=ucls, copies=C.n_conf,
                          tier='S1', verdict=f'{a.version}_run_of_record', fish_site_ok=(C.bp >= 3000).astype(int), source=f'SatChain_{a.version}', array_id=C.array_id,
                          name_v46=name, seq_cluster=C.get('seq_cluster', 'none'), element_class=C.element_class, gene_flag=C.get('gene_flag', 'none'),
                          centromeric_L1=C.putative_centromeric_array_L1, cen_candidate_ror=C.get('cen_candidate_ror', 'na'), family_tier=C.tier, gates_passed=C.gates_passed,
                          carried_from=C.get('carried_from', 'none')))
    if a.levels and os.path.exists(f'{a.levels}/array_levels_{h}.tsv'):
        # 2026-12-04 (lane WL45 L13; author decision WL45.PENDING.COORD_JOIN). The v4.6 level table is HISTORY, keyed by v4.6 array ids. Before, its
        # rlvl1 / rlvl2 were attached by array id (columns rlvl1, rlvl2): ids are numbered again in every run, so 101 of 448 Gar and 286 of 543 Mac
        # ids named an array elsewhere (lane WL45 L11, F05). Now: joined by COORDINATES (an array = chrom, first start, last end of its runs, as in
        # the v4.6 table), with the crosswalk status, in columns named hist_v46_*. Purpose: reading the run beside the v4.6 levels. Effect on the
        # run: none (no result column is filled from it, nothing is classified with it).
        import coord_crosswalk as XW
        L = pd.read_csv(f'{a.levels}/array_levels_{h}.tsv', sep='\t', dtype=str).fillna('')
        base = C.array_id.astype(str).str.split('~g').str[0]
        sp = pd.DataFrame(dict(a=base, c=C.chrom, s=C.start0, e=C.end)).groupby('a').agg(c=('c', 'first'), s=('s', 'min'), e=('e', 'max'))
        xw = XW.crosswalk([(k, r.c, int(r.s), int(r.e)) for k, r in sp.iterrows()], [(r.array_id, r.chrom, int(float(r.lo)), int(float(r.hi))) for r in L.itertuples()])
        lv = {r.array_id: r for r in L.itertuples()}; one = {k: XW.single(v) for k, v in xw.items()}
        R['hist_v46_array_id'] = base.map(lambda k: ';'.join(xw[k]['old_ids'])); R['hist_v46_crosswalk'] = base.map(lambda k: xw[k]['status'])
        R['hist_v46_rlvl1'] = base.map(lambda k: lv[one[k]].rlvl1 if one[k] else ''); R['hist_v46_rlvl2'] = base.map(lambda k: lv[one[k]].rlvl2 if one[k] else '')
        print(h, f'v4.6 array levels joined by coordinates (history columns hist_v46_*): {len(xw)} arrays of the run: {XW.counts(xw)}; the value is given for exact / partial / split only')
    R.to_csv(os.path.join(D, 'runs_of_record.tsv'), sep='\t', index=False)
    R[['chrom', 'start0', 'end', 'family', 'run_bp']].to_csv(os.path.join(D, 'runs_of_record.bed'), sep='\t', index=False, header=False)
    ft = R.groupby(['family', 'unit_class']).agg(S1_bp=('run_bp', 'sum'), n_S1=('run_bp', 'size')).reset_index(); ft['S2_bp'] = 0; ft['excluded_bp'] = 0; ft['n_S2'] = 0; ft['n_excluded'] = 0
    ft[['family', 'unit_class', 'S1_bp', 'S2_bp', 'excluded_bp', 'n_S1', 'n_S2', 'n_excluded']].sort_values('S1_bp', ascending=False).to_csv(os.path.join(D, 'family_totals.tsv'), sep='\t', index=False)
    Lc = {l.split()[0]: int(l.split()[1]) for l in open(__import__('satpaths').genome_fai(a.R0, h))}
    sat = R[R.unit_class == 'satellite']
    with open(os.path.join(D, 'chrom_totals.tsv'), 'w', newline='\n') as o:
        o.write('chrom\tchrom_bp\tsatellite_bp\tsatellite_frac\tn_runs\tmini_bp\tgene_array_bp\tunresolved_bp\n')
        for c, L_ in Lc.items():
            s = sat[sat.chrom == c]; m = R[(R.chrom == c) & (R.unit_class == 'mini')]; g = R[(R.chrom == c) & (R.unit_class == 'gene_array')]
            u_ = R[(R.chrom == c) & (R.unit_class == 'unresolved')]
            o.write(f'{c}\t{L_}\t{int(s.run_bp.sum())}\t{s.run_bp.sum() / L_:.5f}\t{len(s)}\t{int(m.run_bp.sum())}\t{int(g.run_bp.sum())}\t{int(u_.run_bp.sum())}\n')
    with open(os.path.join(D, 'centromere_check.tsv'), 'w', newline='\n') as o:
        o.write('chrom\tcen_start0\tcen_end\tcen_bp\tsatellite_bp_inside\tsupport\tverdict\tdominant_family' + ('' if GENE_ELIG == '1' else '\t' + '\t'.join(NEWCOLS)) + '\n')
        locus = C['array_id_v46'].where(~C['array_id_v46'].isin(['', 'na', 'none']) & C['array_id_v46'].notna(), C.array_id.str.split('~g').str[0]) if 'array_id_v46' in C else C.array_id.str.split('~g').str[0]
        p = sc5.g(h, 'centromeres_confidence', None) or f'{a.R0}/fClaHyb_{h}/fClaHyb_{h}_centromeres_satellites/fClaHyb_{h}.centromeres.confidence.bed'
        for l in (open(p) if os.path.exists(p) else []):
            if l.startswith(('track', '#')): continue
            f = l.split('\t'); c, s, e = f[0], int(f[1]), int(f[2]); ins = sat[(sat.chrom == c) & (sat.end > s) & (sat.start0 < e)]
            bp = int(sum(min(e, r.end) - max(s, r.start0) for r in ins.itertuples())); sup = bp / max(1, e - s)
            # 2026-11-10 (R2): dominant family = most bp INSIDE the candidate interval (was whole-run bp, so a long run that only touches
            # the interval could win; no change on the v4.7 catalogue: 0 / 25 intervals per haplotype differ); ties -> first family name
            inb = collections.Counter()
            for r in ins.itertuples(): inb[r.family] += min(e, r.end) - max(s, r.start0)
            dom = max(sorted(inb), key=lambda k: inb[k]) if inb else 'none'
            o.write(f'{c}\t{s}\t{e}\t{e - s}\t{bp}\t{sup:.3f}\t{"satellite_supported" if sup >= 0.3 else "weak" if sup >= 0.05 else "unsupported"}\t{dom}' + ('' if GENE_ELIG == '1' else '\t' + '\t'.join(cen_rule(R, locus, c, s, e))) + '\n')
    for f_, g in R.groupby('family'):
        nom.append(dict(haplotype=h, family=f_, name=g.name_v46.iloc[0], element_class=g.element_class.iloc[0], unit_bp_median=int(g.unit_bp.median()), bp=int(g.run_bp.sum()), n_runs=len(g), seq_cluster=g.seq_cluster.iloc[0]))
    print(h, 'runs', len(R), '| satellite (>= 100 bp)', round(sat.run_bp.sum() / 1e6, 3), 'Mb | mini', round(R[R.unit_class == 'mini'].run_bp.sum() / 1e6, 3), '| gene arrays', round(R[R.unit_class == 'gene_array'].run_bp.sum() / 1e6, 3), '| unresolved', round(R[R.unit_class == 'unresolved'].run_bp.sum() / 1e6, 3),
          '| centromere check:', pd.read_csv(os.path.join(D, 'centromere_check.tsv'), sep='\t').verdict.value_counts().to_dict())
pd.DataFrame(nom).to_csv(os.path.join(a.OUT, 'satellite_family_nomenclature.tsv'), sep='\t', index=False)
