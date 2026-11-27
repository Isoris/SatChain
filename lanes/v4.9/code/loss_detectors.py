"""loss_detectors.py (2026-11-17, M095): every check of the loss audit as a DETECTOR TABLE (both genomes in one file per detector):
detector, genome, locus, chrom, start0, end, item, count, frequency, confidence, evidence (key=value;...), then the detector's own columns.
Built from the audit's test tables (no recomputation); the functions behind them are in code/satutils_contrib/loss_utils.py.
  detector_gene_clusters_outside_catalogue   count = annotated genes; frequency = genes per kb
  detector_residual_tandem                   count = units (bp / lag); frequency = share of the 57 region that is locally periodic
  detector_periodic_unsupported_classes      count = units in the stretch; frequency = good copies / all copies of the class
  detector_orphan_stretches                  count = tiles >= 80 %; frequency = share of complete tiles
  detector_long_period_repeats               count = copies of the element; frequency = copies per 100 kb of the array span
  detector_minority_family_blocks            count = consecutive confident copies; frequency = minority share of the run (bp)
  detector_hidden_higher_order_units         count = n sub-units; frequency = self identity at L / n (share)
  detector_run_unit_mismatch                 count = confident copies of the run; frequency = class length / catalogue unit
  detector_class_consensus_length            count = good copies; frequency = median copy length / consensus length
  detector_dropped_runs                      count = confident copies; frequency = share of the run still in the catalogue
usage: loss_detectors.py"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'satutils_contrib'))
from loss_common import *
from loss_utils import detector_row as DR, write_detector
D = collections.defaultdict(list); f3 = lambda x: round(float(x), 3)
for G in ('Gar', 'Mac'):
    PS = {(r['item'], r['chrom'], r['start0'], r['end']): r for r in rd(f'{AUD}/period_scores_{G}.tsv')}
    cat = {r['run_id']: r for r in catalogue(G)}; A = a02(G)
    for r in rd(f'{AUD}/gene_clusters_{G}.tsv'):
        if float(r['cat_share']) >= 0.5: continue
        p = PS.get(('gene_cluster', r['chrom'], r['start0'], r['end']), {}); arr = p.get('periodic') == 'yes' or float(r['spacing_cv']) < 0.2
        D['gene_clusters_outside_catalogue'].append(DR('gene_clusters_outside_catalogue', G, f"{r['chrom']}:{r['start0']}-{r['end']}", r['chrom'], r['start0'], r['end'], ('gene_array_candidate:' if arr else 'gene_cluster:') + r['gene_class'],
            r['n_genes'], f3(1000 * int(r['n_genes']) / int(r['bp'])), 'clear' if arr else 'weak', dict(spacing_median=r['spacing_median'], spacing_cv=r['spacing_cv'], periodicity_score=p.get('score', 'NA'), catalogue_share=r['cat_share'], in_02_share=r['in02_share'], tandem_p999_share=r['tand_share']),
            gene_class=r['gene_class'], bp=r['bp'], genes_outside_catalogue=r['genes_outside_catalogue'], drop_out_levels=r['levels']))
    reg = {(r['chrom'], int(r['start0']), int(r['end'])): r for r in rd(f'{AUD}/residual_tandem_scored_{G}.tsv')}; rk = collections.defaultdict(list)
    for k in reg: rk[k[0]].append(k)
    for r in rd(f'{AUD}/residual_tandem_local_{G}.tsv'):
        s, e = int(r['start0']), int(r['end']); par = next((reg[k] for k in rk[r['chrom']] if k[1] <= s and e <= k[2]), {})
        D['residual_tandem'].append(DR('residual_tandem', G, f"{r['chrom']}:{s}-{e}", r['chrom'], s, e, f"tandem_unit_{r['lag_bp']}bp", round((e - s) / int(r['lag_bp'])), f3(int(par.get('local_periodic_bp', e - s)) / max(1, int(par.get('bp', e - s)))),
            f3(r['lag_identity_score']), dict(max_excess_57=r['max_excess_57'], lag_identity_score=r['lag_identity_score'], in_02_share=r['in_02_share'], C_tile_share=r['C_tile_share']),
            unit_bp=r['lag_bp'], bp=e - s, lost_at='never a candidate (58b / 58c)' if float(r['in_02_share']) < 0.5 else 'step 03 (another period than the interval seed)'))
    uc = {r['array_id'] + '|' + r['monomer_class']: r for r in rd(f'{AUD}/unsupported_classes_{G}.tsv')}
    for r in rd(f'{AUD}/unsupported_periodic_stretches_{G}.tsv'):
        u = uc[r['class']]
        D['periodic_unsupported_classes'].append(DR('periodic_unsupported_classes', G, r['class'], r['chrom'], r['start0'], r['end'], r['proposed_label'], round(int(r['bp']) / int(r['unit_bp'])), f3(int(u['good_copies']) / max(1, int(u['copies']))),
            f3(r['periodicity_score']), dict(periodicity_score=r['periodicity_score'], good_copies=u['good_copies'], copies=u['copies'], identity_to_best_letter=u['identity_to_best_letter'], best_family=u['best_family']),
            unit_bp=r['unit_bp'], bp=r['bp'], class_kind=u['kind'], verdict=u['verdict']))
    for r in rd(f'{AUD}/orphan_stretches_{G}.tsv'):
        if int(r['n_tiles']) < 3: continue
        p = PS.get(('orphan_stretch', r['chrom'], r['start0'], r['end']), {})
        D['orphan_stretches'].append(DR('orphan_stretches', G, r['array_id'], r['chrom'], r['start0'], r['end'], r['family'], r['n_tiles'], f3(int(r['n_confident']) / int(r['n_tiles'])), 'clear' if p.get('periodic') == 'yes' else 'weak',
            dict(mean_identity=r['mean_identity'], periodicity_score=p.get('score', 'NA'), periodic=p.get('periodic', 'NA'), n_families=r['n_families'], tandem_p999_share=r['tand999_share']),
            sequence_type=r['sequence_type'], unit_bp=r['unit_bp'], bp=r['bp'], loss_reason=r['loss_reason'], in_candidate_centromere_interval=r['in_cen31']))
    for r in rd(f'{AUD}/long_period_repeats_{G}.tsv'):
        D['long_period_repeats'].append(DR('long_period_repeats', G, r['array_id'], r['chrom'], r['start0'], r['end'], f"element~{r['stretch_bp_median']}bp,period~{r['spacing_median']}bp", r['n_stretches'], f3(1e5 * int(r['n_stretches']) / max(1, int(r['span_bp']))),
            'clear' if r['call'] == 'long_period_repeat' and float(r['spacing_cv']) < 0.3 else 'weak' if r['call'] == 'long_period_repeat' else 'no',
            dict(neighbour_identity_median=r['neighbour_identity_median'], null_identity_median=r['null_identity_median'], spacing_cv=r['spacing_cv'], classes_per_copy=r['families_per_stretch_median']),
            element_bp=r['stretch_bp_median'], period_bp=r['spacing_median'], element_bp_total=r['stretch_bp_total'], loss_reasons=r['loss_reasons'], top_families=r['top_families']))
    mrun = {r['run_id']: r for r in rd(f'{AUD}/minority_family_runs_{G}.tsv')}
    for r in rd(f'{AUD}/minority_blocks_{G}.tsv'):
        m = mrun[r['run_id']]
        D['minority_family_blocks'].append(DR('minority_family_blocks', G, r['run_id'], r['chrom'], r['start0'], r['end'], r['family_75'], r['n_confident_copies'], m['minority_share'], 'clear',
            dict(mean_identity=r['mean_identity'], run_family=r['run_family'], run_n_families=m['n_families'], run_n_letters=m['n_letters']), run_family=r['run_family'], bp=int(r['end']) - int(r['start0']), run_families=m['families']))
    rep_run = {}
    for r in catalogue(G): rep_run.setdefault(r['array_id_v46'], r)
    for r in rd(f'{AUD}/hidden_hor_{G}.tsv'):
        if r['call'] == 'no': continue
        aid = r['representative'].split('|')[0]; a = A[aid]
        D['hidden_higher_order_units'].append(DR('hidden_higher_order_units', G, r['letter'], a[0], a[1], a[2], f"{r['family']}:{r['unit_bp']}bp={r['n']}x{r['subunit_bp']}bp", r['n'], f3(float(r['self_identity']) / 100),
            'clear' if r['call'] == 'hidden_higher_order_unit' else 'weak', dict(self_identity=r['self_identity'], decoy_max=r['null_max'], genome_score_at_subunit=r['genome_score_at_subunit']),
            family=r['family'], unit_bp=r['unit_bp'], subunit_bp=r['subunit_bp'], kind='period multiple (sub-units >= 95 % identical)' if float(r['self_identity']) >= 95 else 'higher-order unit (diverged sub-units)',
            confident_bp=r['confident_bp'], is_family_representative=r['is_family_representative'], coordinates_are='candidate interval of the representative class'))
    for r in rd(f'{AUD}/run_unit_mismatch_{G}.tsv'):
        c = cat[r['run_id']]
        D['run_unit_mismatch'].append(DR('run_unit_mismatch', G, r['run_id'], r['chrom'], r['start0'], r['end'], f"{r['family']}:unit_{r['unit_bp_catalogue_(02_period)']}->{r['dominant_class_consensus_bp']}bp", c['n_conf'], r['ratio'],
            'clear' if r['unit_class_catalogue'] != r['unit_class_by_class_length'] else 'weak', dict(unit_bp_catalogue=r['unit_bp_catalogue_(02_period)'], dominant_class=r['dominant_class'], class_bp=r['dominant_class_consensus_bp']),
            family=r['family'], element_class=r['element_class'], unit_class_catalogue=r['unit_class_catalogue'], unit_class_by_class_length=r['unit_class_by_class_length'], bp=r['bp'], cen_candidate_ror=r['cen_candidate_ror']))
    for r in rd(f'{AUD}/class_length_{G}.tsv'):
        if abs(float(r['diff_percent'])) < 2: continue
        aid = r['class'].split('|')[0]; a = A[aid]
        D['class_consensus_length'].append(DR('class_consensus_length', G, r['class'], a[0], a[1], a[2], 'copies_shorter_than_consensus' if float(r['diff_percent']) < 0 else 'copies_longer_than_consensus', r['good_copies'],
            f3(float(r['median_copy_length']) / int(r['consensus_length_bp'])), 'clear' if abs(float(r['diff_percent'])) >= 5 else 'weak', dict(diff_bp=r['diff_bp'], diff_percent=r['diff_percent'], median_insertions=r['median_insertions'], median_deletions=r['median_deletions']),
            consensus_length_bp=r['consensus_length_bp'], median_copy_length=r['median_copy_length'], coordinates_are='candidate interval of the class'))
    for r in rd(f'{AUD}/dropped_runs_{G}.tsv'):
        p = PS.get(('dropped_run', r['chrom'], r['start0'], r['end']), {})
        D['dropped_runs'].append(DR('dropped_runs', G, r['array_id'], r['chrom'], r['start0'], r['end'], r['dominant_family'], r['n_confident'], r['still_in_catalogue_share'], 'clear' if p.get('periodic') == 'yes' else 'weak',
            dict(source=r['source'], note=r['note'].replace(' ', '_'), periodicity_score=p.get('score', 'NA'), mean_identity=r['mean_identity']), dropped_by=r['source'], class_type=r['supported'], unit_bp=r['unit_bp'], bp=r['bp']))
for k, v in D.items():
    write_detector(f'{AUD}/detector_{k}.tsv', v); c = collections.Counter((r['genome'], r['confidence'] if not isinstance(r['confidence'], float) else 'scored') for r in v)
    print(f'detector_{k}.tsv', len(v), dict(c))
