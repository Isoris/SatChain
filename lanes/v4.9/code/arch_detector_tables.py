#!/usr/bin/env python3
"""arch_detector_tables.py (2026-11-17): the tables of the array-architecture layer rewritten as DETECTOR tables, one file per detector
(`detector_<name>.tsv` in <dir>), with the shared leading columns: detector, genome, locus, chrom, start0, end, item, count, frequency,
confidence, evidence (key=value;key=value), then the detector's own columns. Reads only the tables already in <dir>; computes nothing
new except the genome coordinates of the geometry stretches (functions of code/satutils_contrib/arch_utils.py).
usage: python -E -P arch_detector_tables.py <dir>
"""
import sys, os, csv, collections, random
csv.field_size_limit(1 << 30)
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'satutils_contrib'))
import array_levels as AL, arch_utils as AU
LEAD = AU.DETECTOR_COLUMNS
def rd(p): return list(csv.DictReader(open(p, newline=''), delimiter='\t')) if os.path.exists(p) else []
def ev(**k): return ';'.join(f'{a}={b}' for a, b in k.items() if b not in ('', None))


def main():
    D = sys.argv[1]; LOC = {(m['genome'], m['locus_id']): m for m in rd(os.path.join(D, 'loci.tsv'))}; n = {}
    def out(name, rows, extra):
        p = os.path.join(D, f'detector_{name}.tsv')
        with open(p, 'w', newline='') as fh:
            w = csv.writer(fh, delimiter='\t', lineterminator='\n'); w.writerow(LEAD + extra)
            for r in rows: w.writerow([r.get(c, '') for c in LEAD + extra])
        n[name] = len(rows)
    def lead(name, g, lid, item, count, freq, conf, evidence, start0=None, end=None, chrom=None):
        m = LOC.get((g, lid), {}); return dict(detector=name, genome=g, locus=lid, chrom=chrom or m.get('chrom', ''), start0=m.get('start0', '') if start0 is None else start0, end=m.get('end', '') if end is None else end, item=item, count=count,
                                               frequency=freq, confidence=conf, evidence=evidence)
    T = lambda f: rd(os.path.join(D, f))
    out('core_parts', [dict(lead('core_parts', r['genome'], r['locus_id'], r['part'], r['occurrences_in_locus'], r['occurrences_per_unit'], r['share_of_units_carrying'],
                                 ev(n_units=r['n_units'], share_of_locus_bp=r['share_of_locus_bp'], offset_from_unit_start_bp=r['offset_from_unit_start_median_bp'], offset_IQR_bp=r['offset_IQR_bp'], same_unit=r['same_unit'])),
                            core_or_accessory=r['core_or_accessory'], kind=r['kind'], feature_class=r['feature_class'], strand_relative_to_satellite=r['strand_relative_to_satellite'], share_of_unit_bp_median=r['share_of_unit_bp_median'])
                       for r in T('composition_frequency.tsv')], ['core_or_accessory', 'kind', 'feature_class', 'strand_relative_to_satellite', 'share_of_unit_bp_median'])
    out('part_period', [dict(lead('part_period', r['genome'], r['locus_id'], r['part'], r['occurrences_in_locus'], round(1000.0 / float(r['own_period_bp']), 4), r['own_period_strength_R'],
                                  ev(period_bp=r['own_period_bp'], R_null=r['own_period_null_R'], z=r['own_period_z'], median_step_bp=r['median_step_bp'], R_at_unit_period=r['strength_R_at_unit_period'])), kind=r['kind'])
                        for r in T('composition_frequency.tsv') if r['own_period_bp']], ['kind'])
    out('unit_types', [dict(lead('unit_types', r['genome'], r['locus_id'], r['unit_type'], r['n_units'], r['share_of_units'], r['modal_string_share'],
                                 ev(unit_bp_median=r['unit_bp_median'], unit_bp_IQR=r['unit_bp_IQR'], distinct_strings=r['n_distinct_strings'], units_with_RTE=r['units_with_RTE'], units_with_insert=r['units_with_insert'], core_conservation=r['core_conservation'])),
                            modal_string=r['modal_string'], core_string=r['core_string'], tandem_run_families=r['tandem_run_families']) for r in T('level4_unit_types.tsv')], ['modal_string', 'core_string', 'tandem_run_families'])
    out('tiled_runs', [dict(lead('tiled_runs', r['genome'], r['locus_id'], r['family'], r['copies'], r['tandem_share'], r['level1_call'], ev(n_monomer_families=r['n_monomer_classes'], minority_strand_share=r['minority_strand_share'], unit_index=r['unit_index']),
                                 start0=r['start0'], end=r['end']), subfamily=r['subfamily'], strand_relative_to_satellite=r['strand_relative_to_satellite']) for r in T('level1_runs.tsv') if r['level1_call'] != 'tandem satellite run' and r['level1_call'] != 'gene-array run'],
        ['subfamily', 'strand_relative_to_satellite'])
    out('deviation_features', [dict(lead('deviation_features', r['genome'], r['locus_id'], r['feature'], r['units_with_same_feature_at_same_phase'], round(int(r['units_with_same_feature_at_same_phase']) / max(1, int(r['n_units'] or 0)), 3) if r['n_units'] not in ('', '0') else '',
                                         abs(float(r['strength_z'])), ev(rows=r['supporting_rows'].replace(';', ','), background=r['background'], phase_in_unit_bp=r['phase_in_unit_bp'], n_units=r['n_units'], predicted_kind=r.get('predicted_kind', ''),
                                                                             predicted_probability=r.get('predicted_probability', '')), start0=r['start0'], end=r['end']),
                                    where=r['where'], recurrent_in_units=r['recurrent_in_units'], overlapping_item=r['overlapping_item'], kind_called=r.get('kind_called', ''), status='measured (kind = prediction)') for r in T('deviation_features.tsv')],
        ['where', 'recurrent_in_units', 'overlapping_item', 'kind_called', 'status'])
    tb = collections.Counter((r['genome'], r['denovo_type']) for r in T('denovo_pieces.tsv'))
    out('denovo_types', [dict(lead('denovo_types', r['genome'], r['locus_id'], r['denovo_type'], tb[(r['genome'], r['denovo_type'])], '', r.get('predicted_probability', ''),
                                   ev(bp=r['bp'], GC=r.get('GC', ''), CpG_oe=r.get('CpG_oe', ''), entropy3=r.get('entropy3', ''), period_strength=r.get('period_strength', ''), predicted_kind=r.get('predicted_kind', '')), start0=r['start0'], end=r['end']),
                              kind_called=r.get('kind_called', ''), status='measured type; kind = prediction') for r in T('denovo_pieces.tsv')], ['kind_called', 'status'])
    out('insertive_insertions', [dict(lead('insertive_insertions', r['genome'], r['locus_id'], r['top_TE'], 1, '', 'clear' if r['flanks_are_one_array'] == '1' else 'weak',
                                           ev(insertion_bp=r['insertion_bp'], annotated_bp=r['annotated_bp'], left_run_bp=r['left_run_bp'], right_run_bp=r['right_run_bp'], same_subfamily=r['same_subfamily'], same_strand=r['same_strand'], same_main_letter=r['same_main_letter']),
                                           start0=r['insertion_start0'], end=r['insertion_end']), parts=r['parts'], interruption_class=r['interruption_class']) for r in T('insertive_insertions.tsv')], ['parts', 'interruption_class'])
    out('architecture_class', [dict(lead('architecture_class', r['genome'], r['locus_id'], r['new_class'], 1, '', min(float(r['A_gap']), float(r['B_gap']), float(r['C_gap'])),
                                         ev(A=r['axis_A_organisation'], A_score=r['A_score'], B=r['axis_B_interruptions'], B_score=r['B_score'], C=r['axis_C_content'], C_score=r['C_score'], D=r['axis_D_orientation'], rel_span=r['rel_span'], n_units=r['n_units'],
                                            unit_regularity=r['unit_regularity'], same_sequence_share=r['same_sequence_share'])),
                                    legacy_letter=r['legacy_letter_from_axes'], ambiguous_axes=r['ambiguous_axes'], unclassified_axes=r['unclassified_axes'], candidate_centromere_array=r['candidate_centromere_array'],
                                    distance_to_chromosome_end_bp=r.get('distance_to_chromosome_end_bp', '')) for r in T('axes_loci.tsv')], ['legacy_letter', 'ambiguous_axes', 'unclassified_axes', 'candidate_centromere_array', 'distance_to_chromosome_end_bp'])
    out('candidate_centromere_array', [dict(lead('candidate_centromere_array', r['genome'], r['after_locus'] or 'none', r['after_family'] or 'no eligible satellite locus in the interval', 1, '',
                                                 'weak' if (r['flag_no_eligible_satellite_locus_in_interval'] == '1' or r['flag_larger_eligible_locus_outside'] == '1') else 'clear',
                                                 ev(run_bp_inside_interval=r['after_run_bp_inside_interval'], run_bp=r['after_run_bp'], before_locus=r['before_locus'], changed=r['changed'], larger_outside=r['outside_locus'], outside_distance_bp=r['outside_distance_bp'],
                                                    outside_run_bp=r['outside_run_bp']), chrom=r['chrom'], start0=r['candidate_centromere_interval'].split('-')[0], end=r['candidate_centromere_interval'].split('-')[1]),
                                            new_class=r['after_new_class'], legacy_letter=r['after_letter'], status='candidate (not confirmed)') for r in T('candidate_centromere_eligibility.tsv')], ['new_class', 'legacy_letter', 'status'])
    out('local_blocks', [dict(lead('local_blocks', r['genome'], r['locus_id'], f"block {r['block']} of {r['n_blocks']}", r['n_units'], '', r['spacer_similarity_between_neighbours_median'],
                                   ev(first_unit=r['first_unit'], last_unit=r['last_unit'], unit_bp_median=r['unit_bp_median'], unit_bp_robust_CV=r['unit_bp_robust_CV'], strand=r['strand']), start0=r['start0'], end=r['end']),
                              unit_types=r['unit_types'], satellite_subfamily=r['satellite_subfamily'], main_letters=r['main_letters']) for r in T('unit_blocks.tsv')], ['unit_types', 'satellite_subfamily', 'main_letters'])
    out('part_variability', [dict(lead('part_variability', r['genome'], r['locus_id'], r['part'], r['units_of_type'], r['presence_share'], r.get('kmer_shared_with_reference_median', ''),
                                       ev(unit_type=r['unit_type'], occurrence_in_unit=r['occurrence_in_unit'], bp_median=r['bp_median'], bp_IQR=r['bp_IQR'], bp_robust_CV=r['bp_robust_CV'], orientation_consistency=r['orientation_consistency'],
                                          kmer_shared_min=r.get('kmer_shared_with_reference_min', ''), most_variable_tenth=r.get('most_variable_tenth', ''))),
                                  position_profile_start_to_end=r.get('position_profile_start_to_end', ''), kind=r['kind']) for r in T('part_variability.tsv')], ['position_profile_start_to_end', 'kind'])
    # geometry stretches with genome coordinates (arch_utils.detect_geometry_stretches on the units of array_levels)
    FE = collections.defaultdict(list)
    for f in rd(os.path.join(D, 'features.tsv')): FE[(f['genome'], f['locus_id'])].append(f)
    EX = AL.load_parts(D); G = []; rng = random.Random(1)
    for k, m in LOC.items():
        fe = sorted(FE[k], key=lambda f: int(f['order'])); r = AL.analyse(m, fe, AL.TH, rng, 0, full=False, extra=EX.get(k, ()))
        if not r['units']: continue
        lo, hi = int(m['start0']), int(m['end']); tg = (lambda x: hi - x) if m['strand_major'] == '-' else (lambda x: lo + x)
        for row in AU.detect_geometry_stretches(r['units'], k[0], k[1], m['chrom'], tg, AL.GEOM_TOL): row['arch_class'] = m['arch_class']; G.append(row)
    out('geometry_stretches', G, ['geometry', 'arch_class'])
    for k, v in n.items(): print(f'detector_{k}.tsv\t{v} rows')


if __name__ == '__main__':
    main()
