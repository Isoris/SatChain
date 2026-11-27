"""sm03_build.py (2026-11-23): SatChain multiscale architecture supermatrix, ALL loci of architecture_v49 (both genomes).
Read-only on every source; writes only RESULTS/ of this lane. v4.9 coordinates (v4.9b stopped at gdefs): every row carries coord_version.
Builds: loci.tsv, feature_dictionary.tsv, evidence.tsv.gz (authoritative long-form ledger), coverage_locus_x_feature.tsv (projection),
coverage_by_species_class_scale.tsv, unresolved_cells.tsv, research_gaps_ranked.tsv, entities.tsv.gz, relations.tsv.gz,
import_row_counts.tsv (source rows vs imported rows), RESULTS/_work/state_matrix.pkl (for sm04).
States (PROMPT): VALIDATED, OBSERVED_NOT_VALIDATED, TESTED_NOT_DETECTED, UNRESOLVED, NOT_ANALYZED, NOT_APPLICABLE
(spec codes VAL / OBS / ABS / UNR / TODO / NA). VALIDATED only with an independent stated check; TESTED_NOT_DETECTED only with an explicit
negative test whose scope covers the locus; a missing file or missing row never gives TESTED_NOT_DETECTED. No mechanism is inferred.
usage: python sm03_build.py   (no arguments)"""
import os, gzip, json, collections, pickle, bisect, re, datetime
import pandas as pd, numpy as np

V9 = 'F:/data/satellite_FISH/satchain_v4.9_2026-11-18'
A = V9 + '/architecture_v49'
X = V9 + '/extras'
ANN = 'F:/data/fClaHyb_func_annotation_v1.0'
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(LANE, 'RESULTS'); WORK = os.path.join(RES, '_work')
RUNPAIR = X + '/runpair_concordance_2026-11-23/RESULTS'
CV = 'v4.9'
TODAY = '2026-11-23'
ST = ['VALIDATED', 'OBSERVED_NOT_VALIDATED', 'TESTED_NOT_DETECTED', 'UNRESOLVED', 'NOT_ANALYZED', 'NOT_APPLICABLE']
CODE = dict(zip(ST, ['VAL', 'OBS', 'ABS', 'UNR', 'TODO', 'NA']))
IMPORTS = []  # (table, source, source_rows, imported_rows, note)


def rd(p, **kw):
    return pd.read_csv(p, sep='\t', comment='#', dtype=str, keep_default_na=False, **kw) if not p.endswith('.gz') else \
        pd.read_csv(p, sep='\t', comment='#', dtype=str, keep_default_na=False, compression='gzip', **kw)


def imp(table, src, df_src_rows, imported, note=''):
    IMPORTS.append((table, src, df_src_rows, imported, note))


def f(x, d=0.0):
    try: return float(x)
    except (TypeError, ValueError): return d


def short(v, n=160):
    s = str(v); return s if len(s) <= n else s[:n - 3] + '...'


# ------------------------------------------------------------------ feature dictionary
# code, group(1-12), group_name, scale, name, entity, question, method, source, required(yes = part of the v4.9 architecture chain applied
# to every applicable locus; completion % only for these), applicability, negative_test, unlocks
FD = [
 ('ID01', 1, 'identity + coordinates', 'locus', 'locus coordinates and span', 'locus', 'where is the locus and how long is it', 'catalogue runs of one candidate interval (array_architecture.py)', 'architecture_v49/loci.tsv', 'yes', 'all loci', '-', ''),
 ('ID02', 1, 'identity + coordinates', 'locus', 'gene-array flag (5S / tRNA / snRNA / rDNA)', 'locus', 'do tandem RNA-gene runs make up the locus', 'gene_share of run bp (59b gene-array scan, all families)', 'architecture_v49/loci.tsv gene_share, any_gene_run; run/cat59/59b_gene_arrays_<G>.tsv', 'yes', 'all loci', '59b gene-array scan of every family (gene_share = 0)', ''),
 ('ID03', 1, 'identity + coordinates', 'locus', 'assembly gaps inside the span', 'locus', 'does an assembly gap lie in the locus', 'gaps.fromFASTA.bed intervals overlapping the span (FASTA N check: Gar 65/65, Mac 320/320 >= 90 % N)', 'fClaHyb_<G>_LG.gaps.fromFASTA.bed; thursday COORDINATE_CHECKS', 'yes', 'all loci', 'FASTA-derived gap bed checked against the FASTA (0 gaps = assessed absent)', 'L501;L303'),
 ('ID04', 1, 'identity + coordinates', 'chromosome', 'candidate centromere array', 'locus', 'is the locus the candidate centromere array of its chromosome', 'largest run bp inside the candidate centromere interval', 'architecture_v49/loci.tsv candidate_centromere_array', 'yes', 'all loci', '-', 'Q03'),
 ('SQ01', 2, 'primitive motifs / micro / mini / E', 'tract', 'micro- / minisatellite runs (unit < 60 bp)', 'run', 'does the locus contain short-unit tandem runs', 'catalogue runs (unit_class micro / mini) of the locus runs', 'architecture_v49/features.tsv run_id -> run/cat59/59_catalogue_<G>.tsv unit_class', 'yes', 'all loci', 'catalogue run detection (gates G1-G3) over the whole genome: 0 short-unit runs = assessed absent at catalogue sensitivity', 'SQ03;MD01'),
 ('SQ02', 2, 'primitive motifs / micro / mini / E', 'tract', 'dinucleotide (motif)n tracts >= 20 bp (sequence scan)', 'motif_occurrence', 'are there (AC)n / (AG)n tracts in the locus sequence', 'genome sequence scan, analysis windows only (Sat03 loci + Mac_SAT01513, +-20 kb)', 'thursday MULTISCALE_FEATURES layer ACSEQ', 'no', 'loci inside the thursday analysis windows', 'scan run in the window: 0 tracts = assessed absent; outside windows = not analysed', 'MD05'),
 ('SQ03', 2, 'primitive motifs / micro / mini / E', 'E', 'E interruption copies (provisional v4 calls)', 'motif_occurrence', 'are sequence-distinct E elements inside the tracts of the locus', 'compounds_v4 E calls placed on v4.9 coordinates (E_PERIOD_TABLE)', 'E_period_modules RESULTS/E_PERIOD_TABLE_2026-11-23.tsv.gz', 'no', 'loci with short-unit runs (compounds_v4 scans short-motif-dominated arrays only)', 'compounds_v4 scan of short-motif arrays: locus with short-unit runs and 0 E copies = assessed absent (provisional calls)', 'SQ04;SQ05;MD01;MD02;MD04'),
 ('SQ04', 2, 'primitive motifs / micro / mini / E', 'motif', 'primitive motif + minimal period of E hosts', 'motif_occurrence', 'which primitive motif hosts the E copies', 'minimal primitive period per E copy', 'E_period_modules RESULTS/E_MINIMAL_PERIOD_v2_2026-11-23.tsv.gz', 'no', 'loci with E copies', '-', ''),
 ('SQ05', 2, 'primitive motifs / micro / mini / E', 'motif', 'nested periodicity / periodic minisatellite-like E units', 'motif_occurrence', 'are some E copies periodic variants of the host (minisatellite-like units)', 'nested_periodicity_verdict per E copy; PERIODIC_UNIT_ARRAYS copy support', 'E_PERIOD_TABLE nested_periodicity_verdict; E_hierarchy PERIODIC_UNIT_ARRAYS', 'no', 'loci with E copies', 'verdict computed for every E family: 0 periodic-variant copies = assessed absent', ''),
 ('MO01', 3, 'monomers + variants + alignment', 'monomer', 'step-03 monomer copies in the span', 'monomer_copy', 'how many monomer copies were decomposed and how well do they align', 'stringdecomposer copies (out/ + new03_), midpoint inside span', 'out/fClaHyb_<G>_satellites/03_monomer_copies.tsv; new03_<G>/03_monomer_copies.tsv (streamed)', 'yes', 'all loci', '-', 'MO03;MO04;MO05;HO01'),
 ('MO02', 3, 'monomers + variants + alignment', 'monomer', 'monomer unit length + scale', 'monomer_variant', 'what is the modal unit length of the locus', 'unit_bp_mode of the runs', 'architecture_v49/loci.tsv unit_bp_mode, unit_scale', 'yes', 'all loci', '-', ''),
 ('MO03', 3, 'monomers + variants + alignment', 'monomer', 'monomer class >= 100 bp present', 'monomer_variant', 'does the locus hold a satellite monomer of >= 100 bp', 'length of the step-03 monomer classes with copies in the span (classes_families length_bp)', 'denovo_final_v49/<G>/classes_families.tsv + copies', 'yes', 'loci with step-03 copies', 'step-03 decomposition of the arrays (no class >= 100 bp among classes with copies = assessed absent)', ''),
 ('MO04', 3, 'monomers + variants + alignment', 'monomer', 'monomer variants (letters) + distinct copy sequences', 'monomer_variant', 'how many letter variants / distinct copy sequences', 'letters of the copy classes; distinct sequence_sha1 per locus', 'classes_families letter; 03_monomer_copies sequence_sha1', 'yes', 'loci with step-03 copies', '-', ''),
 ('MO05', 3, 'monomers + variants + alignment', 'monomer', 'alignment support of copies', 'monomer_copy', 'are the copies supported (identity, unsupported share)', 'unsupported_copy_share (loci.tsv); WARN_low_identity share of copies', 'architecture_v49/loci.tsv; copies', 'yes', 'loci with step-03 copies', '-', ''),
 ('HO01', 4, 'subfamily / family / superfamily', 'subfamily', 'subfamily composition', 'subfamily', 'how many subfamilies, share of the second', 'run bp per subfamily (loci.tsv subfamilies, variant2_share); family silhouette', 'architecture_v49/loci.tsv; denovo_final_v49/<G>/families.tsv silhouette', 'yes', 'all loci', '-', ''),
 ('HO02', 4, 'subfamily / family / superfamily', 'family', 'family composition + dominant family', 'family', 'which families and in which proportion', 'run bp per family', 'architecture_v49/loci.tsv families, dominant_family_share; families.tsv status', 'yes', 'all loci', '-', 'X03;X05'),
 ('HO03', 4, 'subfamily / family / superfamily', 'superfamily', 'superfamily tier (catalogue seq_cluster)', 'superfamily', 'does the dominant family belong to a k-mer sequence cluster', 'catalogue seq_cluster (k-mer clustering of sampled runs; candidate-centromere tool)', 'run/runs_of_record/satellite_family_nomenclature.tsv seq_cluster', 'no', 'all loci', 'none: families not sampled for clustering by design (not a negative test)', 'X03'),
 ('HO04', 4, 'subfamily / family / superfamily', 'family', 'cross-family ambiguity of monomer classes', 'monomer_variant', 'are copy classes flexible / assigned with a second family', 'classes_families flexible, confidence, second_family for classes with copies in the span', 'denovo_final_v49/<G>/classes_families.tsv', 'yes', 'loci with step-03 copies', 'classes with a flexibility call (0 flexible among them = assessed absent; NA classes = not analysed)', ''),
 ('HO05', 4, 'subfamily / family / superfamily', 'family', 'v4.8 -> v4.9 name crosswalk (dominant family)', 'family', 'is the dominant family name stable from v4.8', 'stable_names.py decision', 'denovo_final_v49/<G>/name_crosswalk.tsv', 'yes', 'all loci', '-', ''),
 ('HO06', 4, 'subfamily / family / superfamily', 'family', 'v4.9b status of the dominant family (gdefs pilot crosswalk)', 'family', 'does the dominant family keep its identity in v4.9b', 'NAME_CROSSWALK_v49b (pilot; chain stopped at gdefs) + LOST_NAMES audit', 'run/gdefs_decisions_pilot_2026-11-23/RESULTS/NAME_CROSSWALK_v49b_2026-11-23.tsv; run/gdefs_audit_2026-11-22/LOST_NAMES_<G>', 'no', 'loci whose dominant family is a v4.8 name', '-', ''),
 ('MD01', 5, 'compound motifs + modules', 'module', 'E module test (within-run regularity of E spacing)', 'module_instance', 'do E copies recur at a regular module period in a run', 'MODULE_TEST_RUNS (q <= 0.05 vs NEG-uniform + NEG-phase, shift-stable >= 0.95); POS-planted recall 0.39-0.47', 'E_period_modules RESULTS/MODULE_TEST_RUNS_2026-11-23.tsv', 'no', 'loci with E copies', 'tested runs with no module support = assessed absent at low power (POS recall 0.13-0.47)', 'MD02;X02'),
 ('MD02', 5, 'compound motifs + modules', 'module', 'module period vs monomer period + tract n', 'module_instance', 'how does the module period relate to the satellite monomer', 'SAT_E_SCALES_v2 level SAT_run (module_vs_monomer, tract_n_median)', 'E_period_modules RESULTS/SAT_E_SCALES_v2_2026-11-23.tsv', 'no', 'loci with E copies', '-', ''),
 ('MD03', 5, 'compound motifs + modules', 'module', 'recurring core string of the composite unit', 'unit_type', 'is there a conserved ordered core of parts across units', 'core_string, core_conservation vs core_conservation_null (level5_loci)', 'architecture_v49/level5_loci.tsv', 'yes', 'loci with >= 2 composite units', 'core computed for every locus with >= 2 units', 'X02'),
 ('MD04', 5, 'compound motifs + modules', 'module', 'E71 array-architecture test', 'module_instance', 'is there a larger recurring E71 unit order within the array', 'predeclared array_architecture_test + post-hoc 2/3 (E_hierarchy_E71)', 'E_hierarchy_E71 RESULTS/E71_ARRAY_TEST / POSTHOC3', 'no', 'loci with E71 copies', '-', ''),
 ('MD05', 5, 'compound motifs + modules', 'module', 'Sat03 vs (AC)n domain organisation', 'locus', 'are Sat03 runs and (AC)n tracts adjacent / alternating / intermixed', 'domain_test.py with NEG- relocation + POS- synthetic controls', 'thursday DOMAINS_<G>_2026-11-23.tsv', 'no', 'Sat03-dominated loci (defined test); other loci with AC runs + another family = not analysed', '-', ''),
 ('L101', 6, 'L1 runs', 'L1', 'tandem runs (L1)', 'run', 'how many runs, how much run sequence, what share of the span', 'level1_runs (RUN / GENE), rel_span', 'architecture_v49/level1_runs.tsv; loci.tsv', 'yes', 'all loci', '-', 'L301;X04'),
 ('L102', 6, 'L1 runs', 'L1', 'higher-order runs + tiled segments', 'run', 'are runs tandem copies of a higher-order unit, or tiled non-tandem segments', 'level1_call (higher-order / tiled moved to L2)', 'architecture_v49/level1_runs.tsv; level5_loci.tsv', 'yes', 'all loci', 'level1 call applied to every run (0 = assessed absent)', ''),
 ('L103', 6, 'L1 runs', 'L1', 'strand organisation (axis D)', 'run', 'are all runs on one strand', 'axis D (strand switches; sequence at each switch)', 'architecture_v49/axes_loci.tsv', 'yes', 'all loci', '-', ''),
 ('L201', 7, 'L2 parts + interruptions', 'L2', 'annotated parts (L2)', 'part', 'which annotated parts lie in the locus', 'level2_parts (TE, RTE, INS, NCRNA, GAP, UTYPE, DEV, SEG, UNANN)', 'architecture_v49/level2_parts.tsv', 'yes', 'all loci', 'annotation overlays run on every locus (0 parts = assessed absent)', 'L301'),
 ('L202', 7, 'L2 parts + interruptions', 'L2', 'interruptions between runs', 'part', 'how many interruptions and of which classes', 'loci.tsv n_interruptions, int_classes (59e classes)', 'architecture_v49/loci.tsv', 'yes', 'loci with >= 2 runs', '59e interruption classing (0 = assessed absent)', ''),
 ('L203', 7, 'L2 parts + interruptions', 'L2', 'TE / RTE / ~6-kb insert content', 'part', 'which TE, RTE LINE or insert parts lie in the locus', 'level2_parts kinds TE / RTE / INS', 'architecture_v49/level2_parts.tsv', 'yes', 'all loci', 'EDTA + RTE / insert BLAST overlays (0 = assessed absent)', 'L206'),
 ('L204', 7, 'L2 parts + interruptions', 'L2', 'unannotated / untyped sequence', 'part', 'how much of the locus has no annotation after de novo typing', 'level5 unannotated_bp_before, untyped_bp_after, denovo_typed_bp', 'architecture_v49/level5_loci.tsv', 'yes', 'all loci', '-', ''),
 ('L205', 7, 'L2 parts + interruptions', 'L2', 'run-part overlap (satellite backbone inside parts)', 'part', 'do annotated parts overlap tandem runs (not only lie between them)', 'coordinate overlap of level2 parts with level1 runs (this lane)', 'architecture_v49/level1_runs.tsv + level2_parts.tsv', 'yes', 'loci with runs and parts', '-', ''),
 ('L206', 7, 'L2 parts + interruptions', 'L2', 'TE label check (TE identity check)', 'part', 'are the TE labels of the locus checked independently', 'TE identity check P1 (Mac TE_00002102_LTR body vs (AC)n tract-only) and P4/P5 (composite (ACAG)n/(AG)n units)', 'thursday MULTISCALE_FEATURES TE layer status; TE_IDENTITY_APPLIED', 'no', 'loci with TE parts', '-', ''),
 ('L301', 8, 'L3 composite units', 'L3', 'composite units (L3)', 'unit_instance', 'how many composite units, how long, how regular', 'level3_units; period_unit_regularity', 'architecture_v49/level3_units.tsv; level5_loci.tsv', 'yes', 'loci with >= 2 runs of the dominant family (unit = run start to next run start)', '-', 'L302;L401'),
 ('L302', 8, 'L3 composite units', 'L3', 'unit grammar recurrence', 'unit_instance', 'do units share the same ordered parts more than a null', 'grammar_modal_string_share, grammar_z (edit distance vs null)', 'architecture_v49/level5_loci.tsv', 'yes', 'loci with >= 2 composite units', 'grammar z vs null computed (z > -2 = no recurrence beyond null)', 'L401'),
 ('L303', 8, 'L3 composite units', 'L3', 'units containing an assembly gap', 'unit_instance', 'which units are interrupted by an assembly gap', 'level3_units has_gap (gap bed of array_architecture.py)', 'architecture_v49/level3_units.tsv', 'yes', 'loci with composite units', '-', ''),
 ('L401', 9, 'L4 unit types + geometry', 'L4', 'unit types (L4)', 'unit_type', 'how many unit types and how dominant is the modal type', 'level4_unit_types', 'architecture_v49/level4_unit_types.tsv', 'yes', 'loci with composite units', '-', 'L402'),
 ('L402', 9, 'L4 unit types + geometry', 'L4', 'geometry groups (g1, g2, ...) and units outside the figured groups', 'geometry_group', 'are all units assigned to a geometry group; how many groups beyond g3', 'geometry_types n_units summed vs L3 units', 'architecture_v49/geometry_types.tsv', 'yes', 'loci with composite units', '-', ''),
 ('L403', 9, 'L4 unit types + geometry', 'L4', 'per-locus tolerance sensitivity of unit types', 'unit_type', 'does the unit-type count of THIS locus change with TYPE_CUT / CORE_MIN / TILED_MAX', 'levels_sweep.tsv is aggregate only (159 loci); no per-locus table', 'architecture_v49/levels_sweep.tsv', 'yes', 'loci with >= 2 composite units', '-', ''),
 ('L501', 10, 'L5 class + axes', 'L5', 'architecture class + subtype + margin', 'architecture_class', 'which class, with what margin', 'array_axes.py rules (P/C/V/I/S/R/G), margin to nearest boundary', 'architecture_v49/loci.tsv; level5_loci.tsv', 'yes', 'all loci', '-', 'X01'),
 ('L502', 10, 'L5 class + axes', 'L5', 'axes A/B/C/D + ambiguity', 'architecture_class', 'which class on each axis; ambiguous (gap < 0.05) or unclassified axes', 'axes_loci.tsv scores', 'architecture_v49/axes_loci.tsv', 'yes', 'all loci', '-', ''),
 ('L503', 10, 'L5 class + axes', 'L5', 'class stability under the threshold sweep', 'architecture_class', 'does the class change when one threshold is varied', 'loci.tsv sweep_stability over 45 threshold settings', 'architecture_v49/loci.tsv sweep_stability, sweep_classes', 'yes', 'all loci', '-', ''),
 ('L504', 10, 'L5 class + axes', 'L5', 'class with FASTA-matching gaps (Gar gap correction)', 'architecture_class', 'does the class change when gaps are read from gaps.fromFASTA.bed', 'scratch rerun of array_architecture.py with fromFASTA gaps (thursday lane; not applied)', 'thursday GAR_GAP_CORRECTION_CLASS_DELTA_2026-11-23.tsv; COORDINATE_CHECKS', 'yes', 'all loci', '-', ''),
 ('X01', 11, 'cross-locus relationships', 'association', 'adjacency / transition profile', 'locus', 'which ordered element pairs occur in the locus', 'assoc_edges_per_locus_fine (observed counts per directed edge)', 'architecture_v49/assoc_edges_per_locus_fine.tsv', 'yes', 'loci with >= 2 elements', '-', ''),
 ('X02', 11, 'cross-locus relationships', 'association', 'core string / geometry shared with other loci', 'unit_type', 'does the unit core or geometry recur in other loci', 'core_units_across_loci + geometry_shared_across_loci', 'architecture_v49/core_units_across_loci.tsv; geometry_shared_across_loci.tsv', 'yes', 'loci with composite units', 'every locus core / geometry string compared (not shared = assessed absent)', ''),
 ('X03', 11, 'cross-locus relationships', 'genome', 'dominant family in other loci', 'family', 'in how many other loci (and chromosomes) does the dominant family make runs', 'level1 run families across loci (same genome); seq_cluster for cross-species', 'architecture_v49/level1_runs.tsv', 'yes', 'all loci', 'all 425 loci compared', 'X05'),
 ('X04', 11, 'cross-locus relationships', 'association', 'run-pair relationship (same-family runs: one interrupted array vs separate arrays)', 'run', 'are same-family runs in the locus one interrupted array or separate arrays', 'runpair_concordance lane signatures + POS/NEG controls', '../runpair_concordance_2026-11-23/RESULTS/RUN_PAIR_CONCORDANCE_ALL_2026-11-23.tsv', 'no', 'loci with >= 2 tandem runs of one family', '-', ''),
 ('X05', 11, 'cross-locus relationships', 'genome', 'copy-level sequence relation to the same family elsewhere', 'monomer_variant', 'are the copies of this locus closer to each other than to the same family in other loci', 'not computed by any lane (family membership only)', '-', 'no', 'loci whose dominant family occurs in another locus', '-', ''),
 ('X06', 11, 'cross-locus relationships', 'chromosome', 'chromosome position', 'locus', 'where on the chromosome (distance to the end; candidate centromere interval)', 'axes_loci distance_to_chromosome_end_bp; loci in_candidate_centromere_interval', 'architecture_v49/axes_loci.tsv; loci.tsv', 'yes', 'all loci', '-', ''),
 ('Q01', 12, 'validation / completion', 'QC', 'independent read / assembly support of the locus structure', 'locus', 'do long reads span the runs and junctions as assembled', 'none run (junction read BAMs exist for other lanes; not applied here)', '-', 'no', 'all loci', '-', 'X04;L301'),
 ('Q02', 12, 'validation / completion', 'QC', 'class vs rule-free grouping (Ward) and held-out predictor', 'architecture_class', 'is the class supported by a grouping made without the rules', 'mismatch_check.tsv (ARI 0.50 vs shuffled -0.00); listed = rule class differs or axis unmet', 'architecture_v49/mismatch_check.tsv', 'yes', 'all loci', '-', ''),
 ('Q03', 12, 'validation / completion', 'QC', 'experimental confirmation of a candidate centromere', 'locus', 'is the candidate centromere confirmed experimentally', 'none (candidates only; CENP-A ChIP / FISH not done)', '-', 'no', 'candidate centromere arrays', '-', ''),
]
FDCOLS = ['feature_code', 'group', 'group_name', 'scale', 'feature', 'entity', 'question', 'method', 'source', 'required', 'applicability',
          'negative_test', 'unlocks']


def main():
    os.makedirs(WORK, exist_ok=True)
    # ------------------------------------------------------------------ load architecture tables
    loci = rd(A + '/loci.tsv'); imp('loci', 'architecture_v49/loci.tsv', None, len(loci))
    l5 = rd(A + '/level5_loci.tsv').set_index('locus_id'); imp('level5_loci', 'architecture_v49/level5_loci.tsv', None, len(l5))
    ax = rd(A + '/axes_loci.tsv').set_index('locus_id'); imp('axes_loci', 'architecture_v49/axes_loci.tsv', None, len(ax))
    l1 = rd(A + '/level1_runs.tsv'); imp('level1_runs', 'architecture_v49/level1_runs.tsv', None, len(l1))
    l2 = rd(A + '/level2_parts.tsv'); imp('level2_parts', 'architecture_v49/level2_parts.tsv', None, len(l2))
    l3 = rd(A + '/level3_units.tsv'); imp('level3_units', 'architecture_v49/level3_units.tsv', None, len(l3))
    l4 = rd(A + '/level4_unit_types.tsv'); imp('level4_unit_types', 'architecture_v49/level4_unit_types.tsv', None, len(l4))
    geo = rd(A + '/geometry_types.tsv'); imp('geometry_types', 'architecture_v49/geometry_types.tsv', None, len(geo))
    feat = rd(A + '/features.tsv'); imp('features', 'architecture_v49/features.tsv', None, len(feat))
    fstr = rd(A + '/feature_strings.tsv').set_index('locus_id'); imp('feature_strings', 'architecture_v49/feature_strings.tsv', None, len(fstr))
    ae = rd(A + '/assoc_edges_per_locus_fine.tsv'); imp('assoc_edges_per_locus_fine', 'architecture_v49/assoc_edges_per_locus_fine.tsv', None, len(ae))
    cu = rd(A + '/core_units_across_loci.tsv'); imp('core_units_across_loci', 'architecture_v49/core_units_across_loci.tsv', None, len(cu))
    gs = rd(A + '/geometry_shared_across_loci.tsv'); imp('geometry_shared_across_loci', 'architecture_v49/geometry_shared_across_loci.tsv', None, len(gs))
    mm = rd(A + '/mismatch_check.tsv').set_index('locus_id'); imp('mismatch_check', 'architecture_v49/mismatch_check.tsv', None, len(mm))
    lsw = rd(A + '/levels_sweep.tsv'); imp('levels_sweep', 'architecture_v49/levels_sweep.tsv', None, len(lsw), 'aggregate only (no locus column)')
    L = loci.set_index('locus_id')
    lid = list(loci['locus_id'])
    G_of = dict(zip(loci.locus_id, loci.genome))

    # catalogue runs (for unit_class of the locus runs)
    cat = {}
    for G in ('Gar', 'Mac'):
        c = rd(f'{V9}/run/cat59/59_catalogue_{G}.tsv', usecols=['run_id', 'array_id', 'unit_bp', 'unit_class', 'family', 'chrom', 'start0', 'end', 'bp'])
        imp(f'59_catalogue_{G}', f'run/cat59/59_catalogue_{G}.tsv', None, len(c)); cat[G] = c.set_index('run_id')
    nom = rd(V9 + '/run/runs_of_record/satellite_family_nomenclature.tsv'); imp('satellite_family_nomenclature', 'run/runs_of_record/satellite_family_nomenclature.tsv', None, len(nom))
    seqcl = {(r.haplotype, r.family): r.seq_cluster for r in nom.itertuples()}
    # features RUN rows -> run_id
    fr = feat[feat.kind.isin(['RUN_SAT', 'RUN_GENE'])].copy()
    fr['run_id'] = fr.detail.str.extract(r'run_id=([^;]+)')[0]
    runs_by_locus = fr.groupby('locus_id')['run_id'].apply(list).to_dict()

    # de novo definitions
    fam, sub, cls, xw = {}, {}, {}, {}
    for G in ('Gar', 'Mac'):
        d = f'{V9}/denovo_final_v49/{G}'
        t = rd(d + '/families.tsv'); imp(f'families_{G}', f'denovo_final_v49/{G}/families.tsv', None, len(t)); fam[G] = t.set_index('family')
        t = rd(d + '/subfamilies.tsv'); imp(f'subfamilies_{G}', f'denovo_final_v49/{G}/subfamilies.tsv', None, len(t)); sub[G] = t
        t = rd(d + '/classes_families.tsv'); imp(f'classes_families_{G}', f'denovo_final_v49/{G}/classes_families.tsv', None, len(t)); cls[G] = t.set_index(['array_id', 'monomer_class'])
        t = rd(d + '/name_crosswalk.tsv'); imp(f'name_crosswalk_{G}', f'denovo_final_v49/{G}/name_crosswalk.tsv', None, len(t)); xw[G] = t.set_index('name_final')
    letters = {G: rd(f'{V9}/denovo_final_v49/{G}/letters.tsv') for G in ('Gar', 'Mac')}
    for G in letters: imp(f'letters_{G}', f'denovo_final_v49/{G}/letters.tsv', None, len(letters[G]))
    x49b = rd(V9 + '/run/gdefs_decisions_pilot_2026-11-23/RESULTS/NAME_CROSSWALK_v49b_2026-11-23.tsv'); imp('NAME_CROSSWALK_v49b', 'run/gdefs_decisions_pilot_2026-11-23/RESULTS/NAME_CROSSWALK_v49b_2026-11-23.tsv', None, len(x49b))
    x49b = {(r.genome, r.old_id): r for r in x49b.sort_values('scope', ascending=False).itertuples()}  # 'v4.9 id' rows win over 'v4.8 name' rows
    lost = {}
    for G in ('Gar', 'Mac'):
        t = rd(f'{V9}/run/gdefs_audit_2026-11-22/LOST_NAMES_{G}_2026-11-22.tsv'); imp(f'LOST_NAMES_{G}', f'run/gdefs_audit_2026-11-22/LOST_NAMES_{G}_2026-11-22.tsv', None, len(t))
        for r in t.itertuples(): lost[(G, r.family_v49)] = r.status_v49b

    # copies aggregate (sm02)
    cp = pd.read_csv(WORK + '/copies_by_locus_class.tsv', sep='\t', dtype={'monomer_class': str, 'array_id': str})
    cpd = pd.read_csv(WORK + '/copies_distinct_by_locus.tsv', sep='\t').set_index('locus_id')['distinct_sha1'].to_dict()
    cps = pd.read_csv(WORK + '/copies_stream_counts.tsv', sep='\t')
    for r in cps.itertuples(): imp('03_monomer_copies (streamed)', r.source, None, int(r.rows_read), f'{r.rows_inside_loci} inside architecture loci, {r.rows_outside_loci} outside (not imported as entities)')
    # join classes
    def cjoin(r):
        try: c = cls[r.genome].loc[(r.array_id, r.monomer_class)]
        except KeyError: return pd.Series({'family': '', 'subfamily': '', 'letter': '', 'class_len': np.nan, 'flexible': '', 'confidence': '', 'second_family': ''})
        if isinstance(c, pd.DataFrame): c = c.iloc[0]
        return pd.Series({'family': c['family'], 'subfamily': c['subfamily'], 'letter': c['letter'], 'class_len': f(c['length_bp'], np.nan),
                          'flexible': c['flexible'], 'confidence': c['confidence'], 'second_family': c['second_family']})
    cp = pd.concat([cp, cp.apply(cjoin, axis=1)], axis=1)
    cp_join_rate = (cp.family != '').mean()
    imp('copies_by_locus_class (lane aggregate)', 'RESULTS/_work/copies_by_locus_class.tsv', None, len(cp), f'class -> family join {cp_join_rate:.4f} of (array, class) rows; {cp.loc[cp.family != "", "copies"].sum()} of {cp.copies.sum()} copies')

    # gaps
    gaps = {}
    for G in ('Gar', 'Mac'):
        p = f'{ANN}/fClaHyb_{G}/fClaHyb_{G}_genome/fClaHyb_{G}_LG.gaps.fromFASTA.bed'
        g = collections.defaultdict(list); n = 0
        for l in open(p):
            x = l.split('\t')
            if len(x) < 3 or not x[1].isdigit(): continue
            g[x[0]].append((int(x[1]), int(x[2]))); n += 1
        for k in g: g[k].sort()
        gaps[G] = g; imp(f'gaps.fromFASTA_{G}', p, None, n)
    gdelta = rd(X + '/thursday_multiscale_2026-11-23/RESULTS/GAR_GAP_CORRECTION_CLASS_DELTA_2026-11-23.tsv').set_index('locus_id')
    imp('GAR_GAP_CORRECTION_CLASS_DELTA', 'thursday RESULTS/GAR_GAP_CORRECTION_CLASS_DELTA_2026-11-23.tsv', None, len(gdelta))

    # E tables
    E = rd(X + '/E_period_modules_2026-11-23/RESULTS/E_PERIOD_TABLE_2026-11-23.tsv.gz', usecols=['species', 'LG', 'SAT_array', 'SAT_run', 'E_family', 'E_start', 'E_end', 'strand', 'supported', 'model_confidence', 'host_repeat_class', 'host_primitive_motif', 'module_call', 'direct_run_overlap', 'nested_periodicity_verdict', 'E_identity'])
    imp('E_PERIOD_TABLE', 'E_period_modules RESULTS/E_PERIOD_TABLE_2026-11-23.tsv.gz', None, len(E))
    EM = rd(X + '/E_period_modules_2026-11-23/RESULTS/E_MINIMAL_PERIOD_v2_2026-11-23.tsv.gz'); imp('E_MINIMAL_PERIOD_v2', 'E_period_modules RESULTS/E_MINIMAL_PERIOD_v2_2026-11-23.tsv.gz', None, len(EM))
    MT = rd(X + '/E_period_modules_2026-11-23/RESULTS/MODULE_TEST_RUNS_2026-11-23.tsv'); imp('MODULE_TEST_RUNS', 'E_period_modules RESULTS/MODULE_TEST_RUNS_2026-11-23.tsv', None, len(MT))
    SC = rd(X + '/E_period_modules_2026-11-23/RESULTS/SAT_E_SCALES_v2_2026-11-23.tsv'); imp('SAT_E_SCALES_v2', 'E_period_modules RESULTS/SAT_E_SCALES_v2_2026-11-23.tsv', None, len(SC))
    SC = SC[SC.level == 'SAT_run']
    PU = rd(X + '/E_hierarchy_E71_2026-11-23/RESULTS/PERIODIC_UNIT_ARRAYS_2026-11-23.tsv'); imp('PERIODIC_UNIT_ARRAYS', 'E_hierarchy_E71 RESULTS/PERIODIC_UNIT_ARRAYS_2026-11-23.tsv', None, len(PU))
    PL = rd(X + '/E_hierarchy_E71_2026-11-23/RESULTS/PERIODIC_UNIT_LAYER_2026-11-23.tsv'); imp('PERIODIC_UNIT_LAYER', 'E_hierarchy_E71 RESULTS/PERIODIC_UNIT_LAYER_2026-11-23.tsv', None, len(PL))
    E71T = rd(X + '/E_hierarchy_E71_2026-11-23/RESULTS/E71_ARRAY_TEST_2026-11-23.tsv'); imp('E71_ARRAY_TEST', 'E_hierarchy_E71 RESULTS/E71_ARRAY_TEST_2026-11-23.tsv', None, len(E71T))
    E71P3 = rd(X + '/E_hierarchy_E71_2026-11-23/RESULTS/E71_ARRAY_POSTHOC3_2026-11-23.tsv'); imp('E71_ARRAY_POSTHOC3', 'E_hierarchy_E71 RESULTS/E71_ARRAY_POSTHOC3_2026-11-23.tsv', None, len(E71P3))
    DOM = pd.concat([rd(X + f'/thursday_multiscale_2026-11-23/RESULTS/DOMAINS_{G}_2026-11-23.tsv') for G in ('Gar', 'Mac')])
    imp('DOMAINS_Gar+Mac', 'thursday RESULTS/DOMAINS_<G>_2026-11-23.tsv', None, len(DOM)); DOM = DOM.set_index('locus_id')
    MS = rd(X + '/thursday_multiscale_2026-11-23/RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz', usecols=['species', 'chrom', 'start0', 'end', 'layer', 'label', 'locus_id', 'status', 'detail'])
    imp('MULTISCALE_FEATURES_v49', 'thursday RESULTS/MULTISCALE_FEATURES_v49_2026-11-23.tsv.gz', None, len(MS))
    win = MS[MS.layer.isin(['ACSEQ', 'MONO'])]

    # place E / EM / MT on loci by coordinates (copy midpoint inside the locus span)
    LI = collections.defaultdict(list)
    for r in loci.itertuples(): LI[(r.genome, r.chrom)].append((int(r.start0), int(r.end), r.locus_id))
    for k in LI: LI[k].sort()
    LS = {k: [a for a, b, c in v] for k, v in LI.items()}

    def place(G, c, a, b):
        v = LI.get((G, c));
        if not v: return ''
        m = (int(a) + int(b)) // 2; j = bisect.bisect_right(LS[(G, c)], m) - 1
        return v[j][2] if j >= 0 and m < v[j][1] else ''
    E['locus_id'] = [place(g, c, a, b) for g, c, a, b in zip(E.species, E.LG, E.E_start, E.E_end)]
    EM['locus_id'] = [place(g, c, a, b) for g, c, a, b in zip(EM.species, EM.LG, EM.E_start, EM.E_end)]
    MT['locus_id'] = [place(g, c, a, b) for g, c, a, b in zip(MT.species, MT.LG, MT.span_start0, MT.span_end)]
    # SAT_E_SCALES runs -> locus through the module-test rows / E rows run ids
    run2loc = {}
    for G in ('Gar', 'Mac'):
        for l_, rs in runs_by_locus.items():
            for r_ in rs: run2loc[(G_of[l_], r_)] = l_
    SC['locus_id'] = [run2loc.get((g, r_), '') for g, r_ in zip(SC.species, SC.SAT_run)]
    # PERIODIC_UNIT_ARRAYS: SAT_array (catalogue array, maybe ~g) -> locus via catalogue runs of the array
    arr2loc = collections.defaultdict(set)
    for (G, r_), l_ in run2loc.items():
        if r_ in cat[G].index: arr2loc[(G, cat[G].at[r_, 'array_id'])].add(l_)
    PU['locus_id'] = [';'.join(sorted(arr2loc.get((g, a), set()))) for g, a in zip(PU.species, PU.SAT_array)]
    imp('E_PERIOD_TABLE placed on loci', '(coordinate placement)', len(E), int((E.locus_id != '').sum()), 'E copies whose midpoint lies inside an architecture locus span')
    imp('MODULE_TEST_RUNS placed on loci', '(coordinate placement)', len(MT), int((MT.locus_id != '').sum()), 'module-test rows whose E span midpoint lies in a locus')
    imp('PERIODIC_UNIT_ARRAYS placed on loci', '(array -> runs -> locus)', len(PU), int((PU.locus_id != '').sum()), '')

    E_by = {k: v for k, v in E[E.locus_id != ''].groupby('locus_id')}
    EM_by = {k: v for k, v in EM[EM.locus_id != ''].groupby('locus_id')}
    MT_by = {k: v for k, v in MT[MT.locus_id != ''].groupby('locus_id')}
    SC_by = {k: v for k, v in SC[SC.locus_id != ''].groupby('locus_id')}
    PU_by = collections.defaultdict(list)
    for r in PU.itertuples():
        for l_ in r.locus_id.split(';'):
            if l_: PU_by[l_].append(r)
    cp_by = {k: v for k, v in cp.groupby('locus_id')}
    l1_by = {k: v for k, v in l1.groupby('locus_id')}
    l2_by = {k: v for k, v in l2.groupby('locus_id')}
    l3_by = {k: v for k, v in l3.groupby('locus_id')}
    l4_by = {k: v for k, v in l4.groupby('locus_id')}
    geo_by = {k: v for k, v in geo.groupby('locus_id')}
    ae_by = {k: v for k, v in ae.groupby('locus_id')}
    te_ms = MS[(MS.layer == 'TE') & (MS.locus_id != '')]
    te_by = {k: v for k, v in te_ms.groupby('locus_id')}
    acs_by = {k: v for k, v in win[win.layer == 'ACSEQ'].groupby('locus_id')}
    # thursday analysis windows (loci +- 20 kb): Sat03-dominated loci + Mac_SAT01513
    win_loci = set(loci.loc[loci.dominant_family.isin(['MacSat03', 'GarSat03']), 'locus_id']) | {'Mac_SAT01513'}
    core_shared = collections.defaultdict(list)
    for r in cu.itertuples():
        for l_ in r.loci.split(';'): core_shared[l_].append((r.core_string, int(r.n_loci)))
    geo_shared = collections.defaultdict(list)
    for r in gs.itertuples():
        for t in r.loci.split(';'):
            l_ = t.split('(')[0]; geo_shared[l_].append((r.geometry_string, int(r.n_loci)))
    # family -> loci (same genome) from level1 runs
    l1r = l1[l1.kind.isin(['RUN', 'GENE'])]
    fam_loci = l1r.groupby(['genome', 'family'])['locus_id'].apply(lambda s: set(s)).to_dict()
    fam_chroms = l1r.groupby(['genome', 'family'])['chrom'].apply(lambda s: set(s)).to_dict()

    # runpair lane (read only if present)
    rp_file = RUNPAIR + '/RUN_PAIR_CONCORDANCE_ALL_2026-11-23.tsv'
    RP = None
    if os.path.exists(rp_file):
        try:
            RP = rd(rp_file); imp('RUN_PAIR_CONCORDANCE_ALL (other lane)', rp_file, None, len(RP))
        except Exception as e:
            RP = None; imp('RUN_PAIR_CONCORDANCE_ALL (other lane)', rp_file, None, 0, f'unreadable: {e}')
    else:
        imp('RUN_PAIR_CONCORDANCE_ALL (other lane)', rp_file, None, 0, 'not present at build time -> X04 = NOT_ANALYZED')
    if RP is None:  # per-locus files written while the run-pair lane is still running
        import glob as _g
        pl = [x for x in _g.glob(RUNPAIR + '/RUN_PAIR_CONCORDANCE_*_2026-11-23.tsv') if 'ALL' not in os.path.basename(x)]
        if pl:
            RP = pd.concat([rd(x) for x in pl]); rp_file = ';'.join(x.replace(chr(92), '/') for x in pl)
            imp('RUN_PAIR_CONCORDANCE per-locus (other lane, partial)', rp_file, None, len(RP), 'ALL table absent; per-locus files only')
    RP_by = {}
    if RP is not None and 'locus_id' in RP.columns:
        RP_by = {k: v for k, v in RP.groupby('locus_id')}

    # ------------------------------------------------------------------ evidence
    EV = []

    def ev(locus, code, state, value, measures='', source='', method='', params='', n_tested='', n_validated='', outcome='', failure='', nxt='', version=CV, figure=''):
        G = G_of[locus]
        EV.append([locus, G, code, state, CODE[state], short(value, 220), short(measures, 300), source, method, params, n_tested, n_validated, outcome, failure, nxt, version, CV, figure])

    figs = lambda G: {'class': f'architecture_v49/architecture_gallery_{G}.pdf', 'levels': f'architecture_v49/levels_gallery_{G}.pdf',
                      'assoc': f'architecture_v49/assoc_graph_fine_{G}.png', 'E': 'E_period_modules/FIGURES_E_period_modules_v2_2026-11-23.pdf'}
    LOCROWS = []
    for l_ in lid:
        r = L.loc[l_]; G = r.genome; c = r.chrom; s0, e0 = int(r.start0), int(r.end); span = e0 - s0
        r5 = l5.loc[l_]; ra = ax.loc[l_]; FG = figs(G)
        runs = l1_by.get(l_, l1.iloc[0:0]); parts = l2_by.get(l_, l2.iloc[0:0]); units = l3_by.get(l_, l3.iloc[0:0])
        n_runs = int(r.n_runs); n_units = int(f(r5.L3_units)); cpl = cp_by.get(l_)
        # ID01
        ev(l_, 'ID01', 'OBSERVED_NOT_VALIDATED', f'{c}:{s0:,}-{e0:,} ({span/1000:.1f} kb), {n_runs} runs, run bp {int(r.run_bp):,}',
           f'span_bp={span};run_bp={r.run_bp};rel_span={r.rel_span}', 'architecture_v49/loci.tsv', 'array_architecture.py', '', outcome='run coordinates identical to cat59 (thursday COORDINATE_CHECKS, consistency not validation)')
        # ID02
        gsh = f(r.gene_share)
        if r.arch_class == 'G' or gsh > 0:
            ev(l_, 'ID02', 'OBSERVED_NOT_VALIDATED', f'gene-array runs {gsh:.2f} of run bp' + (' (class G)' if r.arch_class == 'G' else ' (flagged, not class G)'), f'gene_share={gsh};any_gene_run={r.any_gene_run}', 'architecture_v49/loci.tsv', '59b gene-array scan', 'G_MIN_SHARE=0.5')
        else:
            ev(l_, 'ID02', 'TESTED_NOT_DETECTED', 'no gene-array run (gene_share 0)', 'gene_share=0', 'architecture_v49/loci.tsv; run/cat59/59b_gene_arrays', '59b gene-array scan', 'call_at_0.5_u0.5', failure='sensitivity: 59b calls per family at share >= 0.5 of unit hits')
        # ID03 gaps (fromFASTA)
        gl = gaps[G].get(c, []); ng = 0; gbp = 0
        for a, b in gl:
            if b > s0 and a < e0: ng += 1; gbp += min(b, e0) - max(a, s0)
        nv49 = int(f(r.n_assembly_gaps))
        if ng:
            ev(l_, 'ID03', 'VALIDATED', f'{ng} FASTA gap(s), {gbp:,} bp; architecture_v49 counted {nv49}', f'fasta_gaps={ng};gap_bp={gbp};n_assembly_gaps_v49={nv49}',
               f'fClaHyb_{G}_LG.gaps.fromFASTA.bed', 'interval overlap', '', n_tested=ng, n_validated=ng, outcome='gap intervals >= 90 % N in the FASTA (thursday COORDINATE_CHECKS)')
        else:
            ev(l_, 'ID03', 'TESTED_NOT_DETECTED', f'no FASTA gap in the span; architecture_v49 counted {nv49}', f'fasta_gaps=0;n_assembly_gaps_v49={nv49}',
               f'fClaHyb_{G}_LG.gaps.fromFASTA.bed', 'interval overlap', '', outcome='gap bed checked against FASTA')
        if G == 'Gar' and nv49 != ng:
            ev(l_, 'ID03', 'UNRESOLVED', f'architecture_v49 gap count {nv49} (detgaps.bed, does not match the Gar FASTA) vs FASTA gaps {ng}', '', 'architecture_v49/loci.tsv n_assembly_gaps; thursday COORDINATE_CHECKS',
               failure='Gar detgaps.bed does not match the FASTA (3/325 intervals >= 90 % N)', nxt='rerun array_architecture.py with gaps.fromFASTA.bed (scratch rerun exists: thursday GAR_GAP_CORRECTION_CLASS_DELTA)')
        # ID04
        ev(l_, 'ID04', 'OBSERVED_NOT_VALIDATED', ('candidate centromere array' if r.candidate_centromere_array == '1' else 'not the candidate centromere array') + ('; inside the candidate interval' if r.in_candidate_centromere_interval == '1' else ''),
           f'candidate_centromere_array={r.candidate_centromere_array};in_interval={r.in_candidate_centromere_interval}', 'architecture_v49/loci.tsv', 'largest run bp in the candidate interval', '', outcome='candidate only; not confirmed experimentally')
        # SQ01 short-unit runs
        rids = runs_by_locus.get(l_, [])
        cr = cat[G].reindex([x for x in rids if x in cat[G].index])
        short_runs = cr[cr.unit_class.isin(['micro', 'mini'])]
        n_short = len(short_runs); bp_short = int(short_runs.bp.astype(int).sum()) if n_short else 0
        if n_short:
            motifs = collections.Counter(short_runs.family)
            ev(l_, 'SQ01', 'OBSERVED_NOT_VALIDATED', f'{n_short} short-unit runs ({bp_short:,} bp): ' + ', '.join(f'{k} x{v}' for k, v in motifs.most_common(4)),
               f'n_micro={int((short_runs.unit_class=="micro").sum())};n_mini={int((short_runs.unit_class=="mini").sum())};bp={bp_short};runs_with_catalogue_row={len(cr)}/{len(rids)}', 'run/cat59/59_catalogue_<G>.tsv unit_class', 'catalogue run detection')
        else:
            ev(l_, 'SQ01', 'TESTED_NOT_DETECTED', f'no micro / mini runs among {len(cr)} catalogue runs', f'runs_with_catalogue_row={len(cr)}/{len(rids)}', 'run/cat59/59_catalogue_<G>.tsv', 'catalogue run detection',
               failure='catalogue gates (G1-G3); tracts below the run detection floor are not catalogued', nxt='sequence scan for (motif)n tracts (as thursday ACSEQ) over the locus')
        # SQ02 ACSEQ
        if l_ in win_loci:
            a_ = acs_by.get(l_)
            if a_ is not None and len(a_):
                abp = int((a_.end.astype(int) - a_.start0.astype(int)).sum())
                ev(l_, 'SQ02', 'OBSERVED_NOT_VALIDATED', f'{len(a_)} dinucleotide tracts, {abp:,} bp', f'n={len(a_)};bp={abp}', 'thursday MULTISCALE_FEATURES ACSEQ', 'mst_common.dinuc_tracts (>= 20 bp)', 'window +-20 kb')
            else:
                ev(l_, 'SQ02', 'TESTED_NOT_DETECTED', 'no dinucleotide tract >= 20 bp in the scanned window', '', 'thursday MULTISCALE_FEATURES ACSEQ', 'mst_common.dinuc_tracts (>= 20 bp)')
        else:
            ev(l_, 'SQ02', 'NOT_ANALYZED', 'outside the thursday analysis windows (Sat03 loci + Mac_SAT01513)', '', 'thursday mst_build_table.py docstring', nxt='run the dinucleotide / (motif)n tract scan (mst_common.dinuc_tracts) on every locus span')
        # SQ03 E copies
        El = E_by.get(l_)
        if El is not None and len(El):
            fams = collections.Counter(El.E_family); sup = (El.supported == 'yes').mean()
            ev(l_, 'SQ03', 'OBSERVED_NOT_VALIDATED', f'{len(El)} E copies, {len(fams)} E families (top {", ".join(f"{k} x{v}" for k, v in fams.most_common(3))}); supported {sup:.2f}',
               f'n={len(El)};families={len(fams)};supported_share={sup:.3f};direct={int((El.direct_run_overlap=="yes").sum())}', 'E_PERIOD_TABLE_2026-11-23 (midpoint in span)', 'compounds_v4 E calls', 'supported = E_identity >= 80',
               outcome='provisional v4 calls (not HMM-validated)', version='v4 E catalogue on v4.9 coordinates', figure=FG['E'])
            e_state = 'OBS'
        elif n_short:
            ev(l_, 'SQ03', 'TESTED_NOT_DETECTED', 'no E copy although the locus has short-unit runs', '', 'E_PERIOD_TABLE_2026-11-23', 'compounds_v4 E calls', version='v4 E catalogue on v4.9 coordinates',
               failure='compounds_v4 covers short-motif-dominated arrays with recurring interruptions; provisional calls', nxt='HMM E library scan (E_family_HMM_library lane) on v4.9b')
            e_state = 'ABS'
        else:
            ev(l_, 'SQ03', 'NOT_ANALYZED', 'no short-unit run: outside the compounds_v4 scan scope', '', 'compounds_v4 REPORT (scope)', nxt='HMM E scan of satellite-only loci (E inside monomer-scale arrays)', version='v4 E catalogue on v4.9 coordinates')
            e_state = 'TODO'
        # SQ04 / SQ05
        if e_state == 'OBS':
            EMl = EM_by.get(l_)
            if EMl is not None and len(EMl):
                mot = collections.Counter(EMl.minimal_motif)
                ev(l_, 'SQ04', 'OBSERVED_NOT_VALIDATED', 'host motifs ' + ', '.join(f'{k} x{v}' for k, v in mot.most_common(4)), f'n={len(EMl)};distinct_motifs={len(mot)}', 'E_MINIMAL_PERIOD_v2_2026-11-23', 'minimal primitive period', version='v4 E catalogue on v4.9 coordinates')
            else:
                ev(l_, 'SQ04', 'NOT_ANALYZED', 'E copies present but no minimal-period row', '', 'E_MINIMAL_PERIOD_v2_2026-11-23', nxt='compute minimal period for these copies')
            per = El.nested_periodicity_verdict.str.startswith('periodic').sum()
            pu = PU_by.get(l_, [])
            if per:
                pus = '; '.join(f'{p.old_E_id_alias} {p.copies_supporting}/{p.copies_tested}' for p in pu[:4])
                ev(l_, 'SQ05', 'OBSERVED_NOT_VALIDATED', f'{per} E copies of periodic-variant families' + (f'; period support {pus}' if pus else ''), f'periodic_copies={per};arrays_rows={len(pu)}', 'E_PERIOD_TABLE nested verdict; PERIODIC_UNIT_ARRAYS', 'lag identity >= 0.8', version='v4 E catalogue on v4.9 coordinates', outcome='layer PROVISIONAL / NOT SUPPORTED per family (PERIODIC_UNIT_LAYER)')
            else:
                ev(l_, 'SQ05', 'TESTED_NOT_DETECTED', 'no E copy of a periodic-variant family', f'E_copies={len(El)}', 'E_PERIOD_TABLE nested_periodicity_verdict', 'lag identity >= 0.8', version='v4 E catalogue on v4.9 coordinates')
        elif e_state == 'ABS':
            for k in ('SQ04', 'SQ05'): ev(l_, k, 'NOT_APPLICABLE', 'no E copy (SQ03 assessed absent)', '', 'E_PERIOD_TABLE_2026-11-23')
        else:
            for k in ('SQ04', 'SQ05'): ev(l_, k, 'NOT_ANALYZED', 'E scan not run for this locus (SQ03)', '', 'compounds_v4 scope', nxt='E scan of the locus first')
        # MO01-05
        if cpl is not None and len(cpl):
            ncp = int(cpl.copies.sum()); idm = cpl.identity_sum.sum() / ncp; c80 = cpl.conf80.sum() / ncp; comp = cpl.complete.sum() / ncp
            wl = cpl.warn_low_identity.sum() / ncp; pl = cpl.plus.sum() / ncp
            ev(l_, 'MO01', 'OBSERVED_NOT_VALIDATED', f'{ncp:,} copies, identity mean {idm:.1f}, >= 80 % identity {c80:.2f}, complete {comp:.2f}', f'copies={ncp};identity_mean={idm:.2f};conf80_share={c80:.3f};complete_share={comp:.3f};plus_share={pl:.3f};classes={len(cpl)}',
               'out/ + new03_ 03_monomer_copies.tsv (streamed)', 'stringdecomposer 1.1.2 (step 03)', 'midpoint in span')
            big = cpl[cpl.class_len >= 100]; bigc = int(big.copies.sum())
            if bigc:
                ev(l_, 'MO03', 'OBSERVED_NOT_VALIDATED', f'{bigc:,} copies in {len(big)} classes >= 100 bp (max class {int(big.class_len.max())} bp)', f'copies_ge100={bigc};share={bigc/ncp:.3f}', 'classes_families length_bp + copies', 'step-03 class length')
            else:
                known = cpl.class_len.notna().any()
                if known:
                    ev(l_, 'MO03', 'TESTED_NOT_DETECTED', f'no class >= 100 bp (max class {int(cpl.class_len.max())} bp)', f'max_class_bp={cpl.class_len.max()}', 'classes_families length_bp + copies', 'step-03 class length', failure='decomposition sensitivity for long units in low-copy arrays')
                else:
                    ev(l_, 'MO03', 'UNRESOLVED', 'copy classes do not join classes_families', '', 'classes_families', nxt='check (array, class) keys of the copies')
            lets = cpl[cpl.letter != ''].groupby('letter').copies.sum().sort_values(ascending=False)
            dsh = cpd.get(l_, 0)
            ev(l_, 'MO04', 'OBSERVED_NOT_VALIDATED', f'{len(lets)} letters (top {", ".join(f"{k} {v}" for k, v in lets.head(3).items())}); {dsh:,} distinct copy sequences of {ncp:,}', f'letters={len(lets)};distinct_seq={dsh};distinct_share={dsh/ncp:.3f}', 'classes_families letter; copies sequence_sha1', 'de novo letters (denovo_final_v49)')
            uns = f(r.unsupported_copy_share)
            st_ = 'UNRESOLVED' if uns > 0.5 else 'OBSERVED_NOT_VALIDATED'
            ev(l_, 'MO05', st_, f'unsupported copy share {uns:.2f}; WARN_low_identity {wl:.2f}', f'unsupported_copy_share={uns};warn_low_identity_share={wl:.3f}', 'architecture_v49/loci.tsv; copies qc_flag', 'step-03 QC flags',
               failure='most copies unsupported' if uns > 0.5 else '', nxt='re-decompose with a family-level consensus / check run boundaries' if uns > 0.5 else '')
            flex = cpl[cpl.flexible == '1']; asd = cpl[cpl.flexible.isin(['0', '1'])]
            fc = int(flex.copies.sum()); ac_ = int(asd.copies.sum())
            if fc:
                ev(l_, 'HO04', 'OBSERVED_NOT_VALIDATED', f'{fc:,} copies ({fc/ncp:.2f}) in flexible classes; {ac_/ncp:.2f} of copies in classes with a flexibility call', f'flexible_copies={fc};assessed_copies={ac_};second_families={";".join(sorted(set(flex.second_family) - {"", "NA"}))[:80]}', 'classes_families flexible / confidence', 'denovo_final_v49 class assignment')
            elif ac_:
                ev(l_, 'HO04', 'TESTED_NOT_DETECTED', f'no flexible class; {ac_/ncp:.2f} of copies in classes with a flexibility call', f'assessed_copies={ac_};copies={ncp}', 'classes_families flexible / confidence', 'denovo_final_v49 class assignment',
                   failure='classes without a flexibility call (NA) not assessed' if ac_ < ncp else '')
            else:
                ev(l_, 'HO04', 'NOT_ANALYZED', 'no copy class carries a flexibility call (flexible = NA)', f'copies={ncp}', 'classes_families flexible / confidence', nxt='second-family scoring for all classes with copies (circular identity to the second-best family representative)')
        else:
            ev(l_, 'MO01', 'UNRESOLVED', 'no step-03 copy with midpoint in the span', '', '03_monomer_copies (streamed)', failure='copies missing for catalogue runs', nxt='check array ids / gap segments of this locus in step 03')
            for k in ('MO03', 'MO04', 'MO05', 'HO04'): ev(l_, k, 'NOT_ANALYZED', 'no step-03 copies joined (MO01)', '', '03_monomer_copies', nxt='resolve MO01 first')
        ev(l_, 'MO02', 'OBSERVED_NOT_VALIDATED', f'unit {r.unit_bp_mode} bp ({r.unit_scale}); mean identity {r.mean_identity}', f'unit_bp_mode={r.unit_bp_mode};top_unit_cov={r.top_unit_cov}', 'architecture_v49/loci.tsv', 'run unit_bp')
        # HO01-03, HO05-06
        df = r.dominant_family
        sil = fam[G].at[df, 'silhouette'] if df in fam[G].index else ''
        ev(l_, 'HO01', 'OBSERVED_NOT_VALIDATED', f'{r.n_subfamilies} subfamilies; V1 {r.variant1} {f(r.variant1_share):.2f}; second {r.variant2 or "-"} {f(r.variant2_share):.2f}', f'n_subfamilies={r.n_subfamilies};variant2_share={r.variant2_share};family_silhouette={sil}', 'architecture_v49/loci.tsv; families.tsv', 'de novo subfamilies', 'second subfamily >= 10 % = several subfamilies')
        fst = fam[G].at[df, 'status'] if df in fam[G].index else 'not in families.tsv'
        hom = ''
        ev(l_, 'HO02', 'OBSERVED_NOT_VALIDATED', f'{df} {f(r.dominant_family_share):.2f} of run bp; {r.n_families} families; status {fst}', f'n_families={r.n_families};families={short(r.families, 120)}', 'architecture_v49/loci.tsv; denovo_final_v49 families.tsv', 'run bp per family')
        sc_ = seqcl.get((G, df), 'none')
        if sc_ not in ('none', 'unassigned', 'na', ''):
            ev(l_, 'HO03', 'OBSERVED_NOT_VALIDATED', f'{df} in seq_cluster {sc_}', f'seq_cluster={sc_}', 'satellite_family_nomenclature.tsv', 'k-mer sequence clustering (lin55)', outcome='coarse k-mer cluster used as superfamily tier (e.g. C2.1 holds MacSat03 and MacSatMicro_AC); not a validated superfamily, not a physical object')
        else:
            ev(l_, 'HO03', 'NOT_ANALYZED', f'{df}: no seq_cluster (not sampled for clustering)', f'seq_cluster={sc_}', 'satellite_family_nomenclature.tsv; code/loss_ledger.py (by design)', nxt='superfamily clustering of all family representatives (all-vs-all, both genomes)')
        if df in xw[G].index:
            x = xw[G].loc[df]; x = x.iloc[0] if isinstance(x, pd.DataFrame) else x
            ev(l_, 'HO05', 'OBSERVED_NOT_VALIDATED', f'{x["decision"]} (before: {x["name_before"]})', f'v48_partners={short(x["v48_partners"], 100)}', f'denovo_final_v49/{G}/name_crosswalk.tsv', 'stable_names.py')
        else:
            ev(l_, 'HO05', 'UNRESOLVED', f'{df} not in name_crosswalk', '', 'name_crosswalk.tsv', nxt='add to crosswalk')
        xb = x49b.get((G, df))
        if xb is not None:
            stb = xb.status_v49b or xb.scope; cl_ = xb.crosswalk_class
            ok = cl_ in ('KEPT', 'KEPT_FALLTHROUGH', 'RECIPROCAL', 'ALIAS')
            ev(l_, 'HO06', 'OBSERVED_NOT_VALIDATED' if ok else 'UNRESOLVED', f'v4.9b pilot: {cl_} -> {xb.new_id or "none"} ({xb.relation or stb})', f'relation={xb.relation};identity={xb.identity};lost_names={lost.get((G, df), "")}', 'NAME_CROSSWALK_v49b_2026-11-23 (pilot)', 'gdefs pilot crosswalk',
               version='v4.9b pilot (not of record)', failure='' if ok else 'family identity changes in the v4.9b pilot', nxt='' if ok else 'author decision at gdefs (v4.9b), then rerun architecture')
        else:
            ev(l_, 'HO06', 'NOT_ANALYZED', f'{df} is not a v4.8 name in the v4.9b crosswalk', f'lost_names={lost.get((G, df), "")}', 'NAME_CROSSWALK_v49b_2026-11-23 (pilot)', version='v4.9b pilot (not of record)', nxt='v4.9b crosswalk for v4.9-new family names (after gdefs)')
        # MD01 / MD02
        if e_state == 'OBS':
            mt = MT_by.get(l_)
            if mt is not None and len(mt):
                sup = (mt.module_call == 'module support').sum(); nss = (mt.module_call == 'module call, not shift-stable').sum()
                fams_s = sorted(set(mt.loc[mt.module_call == 'module support', 'E_family']))
                if sup:
                    ev(l_, 'MD01', 'OBSERVED_NOT_VALIDATED', f'module support in {sup}/{len(mt)} run x E-family units ({", ".join(fams_s[:4])})', f'tested={len(mt)};supported={sup};not_shift_stable={nss}', 'MODULE_TEST_RUNS_2026-11-23', 'module test vs NEG-uniform / NEG-phase', 'q <= 0.05; shift-stable >= 0.95',
                       n_tested=len(mt), outcome='NEG- call rate <= 0.004; POS-planted recall 0.39-0.47', version='v4 E catalogue on v4.9 coordinates', figure=FG['E'])
                else:
                    ev(l_, 'MD01', 'TESTED_NOT_DETECTED', f'no module support in {len(mt)} tested units' + (f' ({nss} not shift-stable)' if nss else ''), f'tested={len(mt)};not_shift_stable={nss}', 'MODULE_TEST_RUNS_2026-11-23', 'module test', 'q <= 0.05; shift-stable >= 0.95', n_tested=len(mt),
                       failure='low power: POS-planted recall 0.15 at 3-4 copies, 0.84 at >= 8', nxt='array-level (pooled) module test', version='v4 E catalogue on v4.9 coordinates')
            else:
                ev(l_, 'MD01', 'NOT_ANALYZED', 'E copies present but no run x E family with >= 3 copies (not tested)', f'E_copies={len(El)}', 'MODULE_TEST_RUNS_2026-11-23', nxt='pooled / array-level module test for small E sets', version='v4 E catalogue on v4.9 coordinates')
            sc = SC_by.get(l_)
            if sc is not None and len(sc):
                mv = collections.Counter(sc.module_vs_monomer); tn = pd.to_numeric(sc.tract_n_median, errors='coerce').median()
                ev(l_, 'MD02', 'OBSERVED_NOT_VALIDATED', 'module vs monomer: ' + ', '.join(f'{k or "-"} x{v}' for k, v in mv.most_common(3)) + (f'; tract n median {tn:.1f}' if tn == tn else ''), f'rows={len(sc)}', 'SAT_E_SCALES_v2_2026-11-23 (level SAT_run)', 'nested scales', version='v4 E catalogue on v4.9 coordinates')
            else:
                ev(l_, 'MD02', 'NOT_ANALYZED', 'no SAT_run x E row joined to this locus', '', 'SAT_E_SCALES_v2_2026-11-23', nxt='join runs of record of this locus', version='v4 E catalogue on v4.9 coordinates')
        elif e_state == 'ABS':
            for k in ('MD01', 'MD02'): ev(l_, k, 'NOT_APPLICABLE', 'no E copy (SQ03 assessed absent)', '', 'E_PERIOD_TABLE_2026-11-23')
        else:
            for k in ('MD01', 'MD02'): ev(l_, k, 'NOT_ANALYZED', 'E scan not run for this locus (SQ03)', '', 'compounds_v4 scope', nxt='E scan of the locus first')
        # MD03 core string
        if n_units >= 2:
            cc = f(r5.core_conservation, np.nan); cn = f(r5.core_conservation_null, np.nan)
            ev(l_, 'MD03', 'OBSERVED_NOT_VALIDATED', f'core "{short(r5.core_string, 70)}" conservation {cc:.2f} vs null {cn:.2f}', f'core_tokens={r5.core_tokens};core_conservation={r5.core_conservation};null={r5.core_conservation_null}', 'architecture_v49/level5_loci.tsv', 'core of the composite units', 'CORE_MIN=0.8', figure=FG['levels'])
        else:
            ev(l_, 'MD03', 'NOT_APPLICABLE', f'{n_units} composite unit(s): no recurrence to test', '', 'architecture_v49/level5_loci.tsv')
        # MD04 E71
        has71 = El is not None and El.E_family.str.contains('E71').any()
        if l_ == 'Mac_SAT01513':
            ev(l_, 'MD04', 'UNRESOLVED', 'predeclared array test unsupported (design failed POS-); post-hoc 3 supported (Z 4.18, P 0.005); short-spacing unsupported', 'T=89.59;Z_obs=4.18;P_NEG_phase=0.005',
               'E71_ARRAY_TEST / E71_ARRAY_POSTHOC3_2026-11-23', 'array_architecture_test (predeclared) + post-hoc 2/3', n_tested='1', failure='predeclared and post-hoc specifications disagree; POS-planted recall 0 for the predeclared design',
               nxt='new predeclared test with the post-hoc-3 statistic on an independent locus / E71 HMM validation', version='v4 E catalogue on v4.9 coordinates')
        elif has71:
            ev(l_, 'MD04', 'NOT_ANALYZED', 'E71 copies present; array test run on Mac_SAT01513 only', f'E71_copies={int(El.E_family.str.contains("E71").sum())}', 'E_PERIOD_TABLE', nxt='apply the post-hoc-3 statistic (predeclared) to this locus')
        else:
            ev(l_, 'MD04', 'NOT_APPLICABLE', 'no E71 copy', '', 'E_PERIOD_TABLE')
        # MD05 domains
        if l_ in DOM.index:
            d = DOM.loc[l_]; d = d.iloc[0] if isinstance(d, pd.DataFrame) else d
            ev(l_, 'MD05', 'OBSERVED_NOT_VALIDATED', f'{d.domain_class}; S domains {d.n_S_domains}, A domains {d.n_A_domains}, inside share {d.inside_share}', f'n_S={d.n_S};n_A={d.n_A};transitions_per_kb={d.transitions_per_kb};NEG_inside_mean={d.NEG_inside_share_mean}', f'thursday DOMAINS_{G}_2026-11-23.tsv', 'domain_test.py', 'NEG- relocation x200; POS- synthetic', outcome='controls: POS- recall per class in DOMAIN_CONTROLS')
        else:
            fams_l = set(runs.family)
            has_ac = any(('Micro_A' in x or 'LowC_A' in x) for x in fams_l)
            if has_ac and len(fams_l - {x for x in fams_l if 'Micro_' in x or 'LowC_' in x}) >= 1:
                ev(l_, 'MD05', 'NOT_ANALYZED', 'AC-rich runs + another satellite family; domain test run on Sat03 loci only', f'families={short(";".join(sorted(fams_l)), 100)}', 'thursday domain_test.py scope', nxt='run domain_test.py with the dominant family as S')
            else:
                ev(l_, 'MD05', 'NOT_APPLICABLE', 'no AC-rich run next to another satellite family', '', 'architecture_v49/level1_runs.tsv')
        # L1
        rr = runs[runs.kind.isin(['RUN', 'GENE'])]
        ev(l_, 'L101', 'OBSERVED_NOT_VALIDATED', f'{len(rr)} runs ({int(rr.bp.astype(int).sum()):,} bp), runs cover {f(r.rel_span):.2f} of span, {r.n_runs_eff} effective', f'n_runs={len(rr)};run_bp={int(rr.bp.astype(int).sum())};rel_span={r.rel_span};families={r5.L1_run_families}', 'architecture_v49/level1_runs.tsv', 'catalogue runs', figure=FG['levels'])
        nho = int(f(r5.L1_higher_order_runs)); nti = int(f(r5.L1_tiled_segments))
        ev(l_, 'L102', 'OBSERVED_NOT_VALIDATED' if (nho or nti) else 'TESTED_NOT_DETECTED', f'{nho} higher-order runs, {nti} tiled segments, {r5.L1_mixed_strand_runs} mixed-strand runs', f'higher_order={nho};tiled={nti}', 'architecture_v49/level5_loci.tsv', 'level1_call', 'TILED_MAX=0.34')
        ev(l_, 'L103', 'OBSERVED_NOT_VALIDATED', f'{ra.axis_D_orientation}; {ra.D_strand_switches} switches' + (f' ({short(ra.D_at_switch, 60)})' if ra.D_at_switch else ''), f'switches={ra.D_strand_switches};minor_run_share={r.strand_minor_run_share}', 'architecture_v49/axes_loci.tsv', 'axis D')
        # L2
        pk = collections.Counter(parts.kind)
        if len(parts):
            ev(l_, 'L201', 'OBSERVED_NOT_VALIDATED', f'{len(parts)} parts: ' + ', '.join(f'{k} {v}' for k, v in pk.most_common(6)), f'parts={len(parts)};types={r5.L2_part_types}', 'architecture_v49/level2_parts.tsv', 'annotation overlays', figure=FG['levels'])
        else:
            ev(l_, 'L201', 'TESTED_NOT_DETECTED', 'no annotated part', '', 'architecture_v49/level2_parts.tsv', 'annotation overlays')
        if n_runs >= 2:
            ni = int(f(r.n_interruptions))
            ev(l_, 'L202', 'OBSERVED_NOT_VALIDATED' if ni else 'TESTED_NOT_DETECTED', f'{ni} interruptions ({r.int_per_100kb} per 100 kb): {short(r.int_classes, 90)}', f'n_interruptions={ni};gaps={r.n_assembly_gaps}', 'architecture_v49/loci.tsv', '59e interruption classes')
        else:
            ev(l_, 'L202', 'NOT_APPLICABLE', 'single run: no between-run interruption', '', 'architecture_v49/loci.tsv')
        nte, nrte, nins = pk.get('TE', 0), pk.get('RTE', 0), pk.get('INS', 0)
        if nte or nrte or nins:
            tbp = int(parts[parts.kind == 'TE'].bp.astype(int).sum())
            ev(l_, 'L203', 'OBSERVED_NOT_VALIDATED', f'TE {nte} ({tbp:,} bp), RTE {nrte}, insert {nins}; top TE {r.top_TE or "-"}', f'TE={nte};TE_bp={tbp};RTE={nrte};INS={nins};RTE_share={r.RTE_share}', 'architecture_v49/level2_parts.tsv', 'EDTA + RTE / insert BLAST', outcome='EDTA labels provisional')
        else:
            ev(l_, 'L203', 'TESTED_NOT_DETECTED', 'no TE / RTE / insert part', '', 'architecture_v49/level2_parts.tsv', 'EDTA + RTE / insert BLAST', failure='EDTA sensitivity; not masked')
        ub = int(f(r5.untyped_bp_after)); ua = int(f(r5.unannotated_bp_before))
        st_ = 'UNRESOLVED' if span and ub / span >= 0.10 else 'OBSERVED_NOT_VALIDATED'
        ev(l_, 'L204', st_, f'unannotated {ua:,} bp before typing, {ub:,} bp untyped after ({ub/span:.2f} of span)', f'unannotated_before={ua};untyped_after={ub};denovo_typed={r5.denovo_typed_bp}', 'architecture_v49/level5_loci.tsv', 'de novo part typing (U types)', 'unresolved if untyped >= 10 % of span',
           failure='untyped sequence >= 10 % of the span' if st_ == 'UNRESOLVED' else '', nxt='annotate untyped sequence (repeat library / de novo typing at lower k)' if st_ == 'UNRESOLVED' else '')
        # L205 run-part overlap
        if len(rr) and len(parts):
            R0 = rr.start0.astype(int).values; R1 = rr.end.astype(int).values
            P0 = parts.start0.astype(int).values; P1 = parts.end.astype(int).values
            ov = np.clip(np.minimum(P1[:, None], R1[None, :]) - np.maximum(P0[:, None], R0[None, :]), 0, None)
            hits = ov.sum(axis=1); nov = int((hits > 0).sum()); obp = int(hits.sum())
            ev(l_, 'L205', 'OBSERVED_NOT_VALIDATED', f'{nov} of {len(parts)} parts overlap runs ({obp:,} bp)', f'parts_overlapping_runs={nov};overlap_bp={obp}', 'level1_runs + level2_parts (coordinate overlap, this lane)', 'interval overlap')
        else:
            ev(l_, 'L205', 'NOT_APPLICABLE', 'no runs or no parts', '', 'level1_runs + level2_parts')
        # L206 TE label check
        tl = te_by.get(l_)
        if nte == 0:
            ev(l_, 'L206', 'NOT_APPLICABLE', 'no TE part', '', 'level2_parts')
        elif tl is None or not len(tl):
            ev(l_, 'L206', 'NOT_ANALYZED', f'{nte} TE parts not joined in the thursday TE layer', '', 'thursday MULTISCALE_FEATURES TE', nxt='TE identity check of the TE families of this locus')
        else:
            stc = collections.Counter(tl.status)
            body = sum(v for k, v in stc.items() if k.startswith('TE body')); rel = sum(v for k, v in stc.items() if k.startswith('relabelled')); unr = sum(v for k, v in stc.items() if 'unresolved' in k)
            prov = sum(v for k, v in stc.items() if k.startswith('EDTA provisional'))
            meas = f'TE_rows={len(tl)};EDTA_provisional={prov};TE_body={body};relabelled_AC={rel};composite_unresolved={unr}'
            if rel or unr:
                ev(l_, 'L206', 'UNRESOLVED', f'{rel} TE rows are (AC)n tract-only hits, {unr} composite (ACAG)n/(AG)n units; architecture_v49 still carries the EDTA label', meas, 'thursday TE_IDENTITY_APPLIED; TE_identity_check PROPOSED_TE_CORRECTIONS', 'TE identity check P1 / P4-P5',
                   failure='TE label conflicts with the identity check (not applied to architecture_v49)', nxt='apply the TE identity corrections in array_architecture.py (v4.9b) and reclass')
            if body:
                ev(l_, 'L206', 'VALIDATED', f'{body} TE rows confirmed as TE body (TE_00002102_LTR)', meas, 'TE_identity_check_2026-11-22 P1', 'consensus structure + tract share < 80 %', n_tested=body, n_validated=body, outcome='independent TE identity check')
            if prov and not (rel or unr or body):
                ev(l_, 'L206', 'NOT_ANALYZED', f'{prov} TE rows with provisional EDTA labels (families not in the identity check)', meas, 'thursday MULTISCALE_FEATURES TE', nxt='extend the TE identity check to the TE families of this locus')
        # L3
        if n_units >= 1:
            ev(l_, 'L301', 'OBSERVED_NOT_VALIDATED', f'{n_units} units, median {r5.L3_unit_bp_median} bp (IQR {r5.L3_unit_bp_IQR}), regularity {r5.period_unit_regularity}', f'units={n_units};without_gap={r5.L3_units_without_gap};regularity={r5.period_unit_regularity};interruption_regularity={r5.period_interruption_regularity}', 'architecture_v49/level3_units.tsv; level5_loci.tsv', 'unit = dominant run start to next', figure=FG['levels'])
        else:
            dom_runs = int((rr.family == df).sum())
            if dom_runs <= 1:
                ev(l_, 'L301', 'NOT_APPLICABLE', f'{dom_runs} run of the dominant family: no composite unit by definition', '', 'architecture_v49/level5_loci.tsv')
            else:
                ev(l_, 'L301', 'UNRESOLVED', f'{dom_runs} dominant-family runs but no composite unit', '', 'architecture_v49/level5_loci.tsv', failure='unit not built (anchor / strand / gap rule)', nxt='inspect unit anchoring for this locus')
        if n_units >= 2:
            gz = f(r5.grammar_z, np.nan)
            stg = 'OBSERVED_NOT_VALIDATED' if gz == gz and gz <= -2 else 'TESTED_NOT_DETECTED'
            ev(l_, 'L302', stg, f'modal string share {r5.grammar_modal_string_share}, edit distance {r5.grammar_mean_edit_distance} vs null {r5.grammar_null_edit_distance} (z {r5.grammar_z})', f'distinct_strings={r5.L3_distinct_strings};z={r5.grammar_z}', 'architecture_v49/level5_loci.tsv', 'grammar edit distance vs shuffled null', 'recurrence if z <= -2')
        else:
            ev(l_, 'L302', 'NOT_APPLICABLE', f'{n_units} unit(s)', '', 'level5_loci.tsv')
        if n_units >= 1:
            ug = int(units.has_gap.astype(int).sum()) if len(units) else 0
            if G == 'Gar' and nv49:
                ev(l_, 'L303', 'UNRESOLVED', f'{ug} units with a gap from detgaps.bed (does not match the Gar FASTA)', f'units_with_gap={ug};fasta_gaps={ng}', 'level3_units has_gap; COORDINATE_CHECKS', failure='Gar gap bed mismatch', nxt='rerun with gaps.fromFASTA.bed')
            else:
                ev(l_, 'L303', 'OBSERVED_NOT_VALIDATED' if ug else 'TESTED_NOT_DETECTED', f'{ug} of {n_units} units hold an assembly gap', f'units_with_gap={ug}', 'architecture_v49/level3_units.tsv', 'gap bed overlap')
        else:
            ev(l_, 'L303', 'NOT_APPLICABLE', 'no composite unit', '', 'level3_units.tsv')
        # L4
        t4 = l4_by.get(l_); gg = geo_by.get(l_)
        if n_units >= 1 and t4 is not None and len(t4):
            ev(l_, 'L401', 'OBSERVED_NOT_VALIDATED', f'{len(t4)} unit types; modal {t4.iloc[0].unit_type} share {r5.L4_modal_type_share}', f'types={len(t4)};sequence={short(r5.L4_type_sequence, 80)}', 'architecture_v49/level4_unit_types.tsv', 'TYPE_CUT=0.34', figure=FG['levels'])
        elif n_units >= 1 and int(f(r5.L3_units_without_gap)) == 0:
            if G == 'Gar':
                ev(l_, 'L401', 'UNRESOLVED', f'all {n_units} units hold a detgaps.bed gap: no unit typed', f'units={n_units};units_without_gap=0;fasta_gaps={ng}', 'level5_loci.tsv; COORDINATE_CHECKS', failure='Gar gap bed does not match the FASTA; gap units are not typed', nxt='rerun with gaps.fromFASTA.bed')
            else:
                ev(l_, 'L401', 'NOT_APPLICABLE', f'all {n_units} units hold an assembly gap (gap units are not typed)', f'units={n_units};units_without_gap=0', 'level5_loci.tsv')
        elif n_units >= 1:
            ev(l_, 'L401', 'UNRESOLVED', 'units present but no L4 row', '', 'level4_unit_types.tsv', nxt='check level4 for this locus')
        else:
            ev(l_, 'L401', 'NOT_APPLICABLE', 'no composite unit', '', 'level4_unit_types.tsv')
        if n_units >= 1:
            if gg is not None and len(gg):
                gsum = int(gg.n_units.astype(int).sum()); grp = sorted(gg.geometry, key=lambda s: int(s[1:]) if s[1:].isdigit() else 999)
                beyond = [x for x in grp if x[1:].isdigit() and int(x[1:]) > 3]
                gtxt = ', '.join(f'{a}={b}' for a, b in zip(gg.geometry, gg.n_units))
                nwg = int(f(r5.L3_units_without_gap))
                if gsum != n_units and gsum == nwg:
                    gap_note = f'{n_units - gsum} gap-containing unit(s) not grouped (geometry uses units without a gap)'
                    if G == 'Gar' and nv49:
                        ev(l_, 'L402', 'UNRESOLVED', f'{len(gg)} geometry groups ({short(gtxt, 60)}); {gap_note}; Gar gaps from detgaps.bed', f'groups={len(gg)};units_in_groups={gsum};units={n_units};units_without_gap={nwg}', 'architecture_v49/geometry_types.tsv; level5_loci.tsv',
                           failure='excluded units depend on the Gar gap bed that does not match the FASTA', nxt='rerun with gaps.fromFASTA.bed; then geometry of the released units')
                    else:
                        ev(l_, 'L402', 'OBSERVED_NOT_VALIDATED', f'{len(gg)} geometry groups ({short(gtxt, 60)}); {gap_note}', f'groups={len(gg)};units_in_groups={gsum};units={n_units};units_without_gap={nwg};groups_beyond_g3={len(beyond)}', 'architecture_v49/geometry_types.tsv; level5_loci.tsv', 'geometry grouping', figure=FG['levels'])
                elif gsum == n_units:
                    ev(l_, 'L402', 'OBSERVED_NOT_VALIDATED', f'{len(gg)} geometry groups ({short(gtxt, 80)}); all {n_units} units grouped' + (f'; {len(beyond)} groups beyond g3 hold {int(gg[gg.geometry.isin(beyond)].n_units.astype(int).sum())} units' if beyond else ''), f'groups={len(gg)};units_in_groups={gsum};groups_beyond_g3={len(beyond)}', 'architecture_v49/geometry_types.tsv', 'geometry grouping', figure=FG['levels'])
                else:
                    ev(l_, 'L402', 'UNRESOLVED', f'geometry groups hold {gsum} of {n_units} units', f'units_in_groups={gsum};units={n_units}', 'architecture_v49/geometry_types.tsv', failure='units not assigned to any geometry group', nxt='geometry assignment of the missing units (boundary / tolerance check)')
            elif int(f(r5.L3_units_without_gap)) == 0:
                ev(l_, 'L402', 'UNRESOLVED' if G == 'Gar' else 'NOT_APPLICABLE', f'all {n_units} units hold an assembly gap (not grouped)', f'units={n_units}', 'level5_loci.tsv', failure='Gar gap bed mismatch' if G == 'Gar' else '', nxt='rerun with gaps.fromFASTA.bed' if G == 'Gar' else '')
            else:
                ev(l_, 'L402', 'UNRESOLVED', 'units present but no geometry row', '', 'geometry_types.tsv', nxt='check geometry for this locus')
        else:
            ev(l_, 'L402', 'NOT_APPLICABLE', 'no composite unit', '', 'geometry_types.tsv')
        if n_units >= 2:
            ev(l_, 'L403', 'NOT_ANALYZED', 'levels_sweep is aggregate (159 loci: unit-type count stability 0.39 at TYPE_CUT 0.2, 0.33 at 0.5); no per-locus result', '', 'architecture_v49/levels_sweep.tsv', nxt='write per-locus unit types at TYPE_CUT 0.2 / 0.34 / 0.5 and CORE_MIN 0.6-0.95')
        else:
            ev(l_, 'L403', 'NOT_APPLICABLE', f'{n_units} unit(s)', '', 'levels_sweep.tsv')
        # L5
        bl = r.borderline == '1' or r.arch_class in ('-', '')
        ev(l_, 'L501', 'UNRESOLVED' if bl else 'OBSERVED_NOT_VALIDATED', f'{r.arch_class} ({r.class_name}); subtype {r5.class_subtype}; margin {r.margin} to {r.nearest_boundary}', f'margin={r.margin};borderline={r.borderline};rule_path={short(r.rule_path, 80)}', 'architecture_v49/loci.tsv; level5_loci.tsv', 'array_axes.py', 'axes_thresholds.tsv',
           failure='borderline / unclassified' if bl else '', nxt='discriminating measurement for the nearest boundary' if bl else '', figure=FG['class'])
        amb = ra.ambiguous_axes; uncl = ra.unclassified_axes
        st_ = 'UNRESOLVED' if (amb or uncl) else 'OBSERVED_NOT_VALIDATED'
        ev(l_, 'L502', st_, f'A {ra.axis_A_organisation}; B {ra.axis_B_interruptions}; C {ra.axis_C_content}; D {ra.axis_D_orientation}' + (f'; ambiguous {amb}' if amb else '') + (f'; unclassified {uncl}' if uncl else ''),
           f'A_gap={ra.A_gap};B_gap={ra.B_gap};C_gap={ra.C_gap};new_class={ra.new_class}', 'architecture_v49/axes_loci.tsv', 'axis scores', 'ambiguous if best - second < 0.05',
           failure=('ambiguous axes ' + amb if amb else '') + (' unclassified axes ' + uncl if uncl else ''), nxt='measure the quantity that separates the two axis classes' if st_ == 'UNRESOLVED' else '')
        sst = f(r.sweep_stability)
        ev(l_, 'L503', 'UNRESOLVED' if sst < 0.9 else 'OBSERVED_NOT_VALIDATED', f'stability {sst:.2f} over threshold settings ({short(r.sweep_classes, 60)})', f'sweep_stability={sst};classes={r.sweep_classes}', 'architecture_v49/loci.tsv', 'one-at-a-time threshold sweep', 'unresolved if < 0.9',
           failure='class depends on a single threshold' if sst < 0.9 else '', nxt='report class per threshold; check the switching measurement' if sst < 0.9 else '')
        if G == 'Gar':
            if l_ in gdelta.index:
                d = gdelta.loc[l_]
                same = d.class_v49 == d.class_fasta_gaps
                ev(l_, 'L504', 'OBSERVED_NOT_VALIDATED' if same else 'UNRESOLVED', f'class {d.class_v49} (detgaps) vs {d.class_fasta_gaps} (FASTA gaps)', f'gaps_v49={d.n_assembly_gaps_v49};gaps_fasta={d.n_assembly_gaps_fasta};runs_eff_v49={d.n_runs_eff_v49};runs_eff_fasta={d.n_runs_eff_fasta}', 'thursday GAR_GAP_CORRECTION_CLASS_DELTA', 'scratch rerun (not applied)',
                   failure='' if same else 'class changes with FASTA-matching gaps', nxt='' if same else 'apply gaps.fromFASTA.bed in architecture (v4.9b)')
            elif nv49 == 0 and ng == 0:
                ev(l_, 'L504', 'OBSERVED_NOT_VALIDATED', 'no gap in either bed: class unaffected', '', 'loci.tsv + gaps.fromFASTA.bed')
            else:
                ev(l_, 'L504', 'UNRESOLVED', f'gaps v49 {nv49} / FASTA {ng}; locus not in the delta table', '', 'thursday GAR_GAP_CORRECTION_CLASS_DELTA', nxt='rerun with gaps.fromFASTA.bed')
        else:
            ev(l_, 'L504', 'OBSERVED_NOT_VALIDATED', 'Mac detgaps.bed matches the FASTA (320/320 gaps): class unaffected', '', 'thursday COORDINATE_CHECKS (Mac)', 'gap bed vs FASTA N check')
        # X01
        el = ae_by.get(l_)
        if el is not None and len(el):
            tot = int(el.observed.astype(int).sum()); top = el.assign(o=el.observed.astype(int)).sort_values('o', ascending=False).head(3)
            ev(l_, 'X01', 'OBSERVED_NOT_VALIDATED', f'{len(el)} directed edges, {tot} transitions; top ' + '; '.join(f'{e} ({o})' for e, o in zip(top.edge, top.o)), f'edges={len(el)};transitions={tot}', 'architecture_v49/assoc_edges_per_locus_fine.tsv', 'ordered adjacent pairs (fine level)', outcome='observed counts; null-model enrichment only genome-wide (assoc_edges_fine)', figure=FG['assoc'])
        else:
            ev(l_, 'X01', 'NOT_APPLICABLE', 'no adjacent element pair', '', 'assoc_edges_per_locus_fine.tsv')
        # X02
        if n_units >= 1:
            cs = core_shared.get(l_, []); gsr = geo_shared.get(l_, [])
            if cs or gsr:
                ev(l_, 'X02', 'OBSERVED_NOT_VALIDATED', f'core shared with {max([n for _, n in cs], default=1) - 1} other loci; geometry strings shared: {len(gsr)}', f'core_strings_shared={len(cs)};geometry_strings_shared={len(gsr)}', 'core_units_across_loci.tsv; geometry_shared_across_loci.tsv', 'exact string match across loci')
            else:
                ev(l_, 'X02', 'TESTED_NOT_DETECTED', 'core / geometry string not found in another locus', '', 'core_units_across_loci.tsv; geometry_shared_across_loci.tsv', 'exact string match', failure='exact-string match only (near matches not scored)', nxt='approximate string / alignment comparison of unit grammars across loci')
        else:
            ev(l_, 'X02', 'NOT_APPLICABLE', 'no composite unit', '', 'core_units_across_loci.tsv')
        # X03
        ol = fam_loci.get((G, df), set()) - {l_}; oc = fam_chroms.get((G, df), set()) - {c}
        ev(l_, 'X03', 'OBSERVED_NOT_VALIDATED', f'{df} makes runs in {len(ol)} other loci on {len(oc)} other chromosomes' + (f'; seq_cluster {sc_}' if sc_ not in ('none', '', 'na', 'unassigned') else ''), f'other_loci={len(ol)};other_chromosomes={len(oc)}', 'architecture_v49/level1_runs.tsv', 'family membership')
        # X04 runpair
        famc = rr[rr.kind == 'RUN'].groupby('family').size()
        pairs_fams = famc[famc >= 2]
        if not len(pairs_fams):
            ev(l_, 'X04', 'NOT_APPLICABLE', 'no family with >= 2 tandem runs in the locus', '', 'architecture_v49/level1_runs.tsv')
        elif l_ in RP_by:
            rp = RP_by[l_]
            callc = [c_ for c_ in rp.columns if 'combined' in c_.lower()]
            cc_ = collections.Counter(rp[callc[0]]) if callc else collections.Counter()
            sigs = [c_ for c_ in rp.columns if re.match(r'^S\d+_call$', c_)]
            sigtxt = '; '.join(f'{c_[:-5]} {rp.iloc[0][c_]}' for c_ in sigs)
            decided = cc_ and all(k in ('within-array-like', 'independent-array-like') for k in cc_)
            ev(l_, 'X04', 'OBSERVED_NOT_VALIDATED' if decided else 'UNRESOLVED', ('combined: ' + ', '.join(f'{k} x{v}' for k, v in cc_.most_common(3)) + (f' ({sigtxt})' if sigtxt else '')) if cc_ else 'run-pair rows without a combined call',
               f'pairs={len(rp)};families={";".join(sorted(set(rp.family))) if "family" in rp.columns else ""}', rp_file, 'runpair concordance signatures + POS-/NEG- controls', n_tested=len(rp),
               outcome='junction read support NOT_ANALYZED in that lane', failure='' if decided else 'signatures disagree (MIXED / UNRESOLVED)', nxt='' if decided else 'junction read support across the run-interruption junctions (long reads)')
        else:
            ev(l_, 'X04', 'NOT_ANALYZED', f'{int(pairs_fams.sum())} runs in {len(pairs_fams)} families with >= 2 runs; run-pair lane output ' + ('absent' if RP is None else 'has no row for this locus'), f'families_with_pairs={";".join(pairs_fams.index[:5])}', rp_file, nxt='run-pair concordance signatures (runpair_concordance lane)')
        # X05
        if ol:
            ev(l_, 'X05', 'NOT_ANALYZED', f'{df} also in {len(ol)} other loci; copy-level comparison not run', '', '-', nxt='per-locus consensus / variant-profile distance between loci of the same family (letters + diagnostic positions)')
        else:
            ev(l_, 'X05', 'NOT_APPLICABLE', f'{df} occurs in this locus only', '', 'level1_runs.tsv')
        # X06
        ev(l_, 'X06', 'OBSERVED_NOT_VALIDATED', f'{int(f(ra.distance_to_chromosome_end_bp))/1e6:.2f} Mb to the nearest chromosome end' + ('; in candidate centromere interval' if r.in_candidate_centromere_interval == '1' else ''), f'distance_to_end={ra.distance_to_chromosome_end_bp}', 'architecture_v49/axes_loci.tsv', 'coordinates')
        # Q01-Q03
        ev(l_, 'Q01', 'NOT_ANALYZED', 'no read-level / assembly support check of runs and junctions', '', '-', nxt='map long reads (HiFi / ONT) to the locus; count reads spanning each run-interruption junction; Merqury k-mer QV per locus')
        if l_ in mm.index:
            ev(l_, 'Q02', 'OBSERVED_NOT_VALIDATED', f'listed in mismatch_check: {short(mm.loc[l_].reasons, 120)}', f'legacy_letter={mm.loc[l_].legacy_letter};letter_round1={mm.loc[l_].letter_round1}', 'architecture_v49/mismatch_check.tsv', 'rule class vs Ward grouping (ARI 0.50)')
        else:
            ev(l_, 'Q02', 'OBSERVED_NOT_VALIDATED', 'not listed in mismatch_check (rule class consistent)', '', 'architecture_v49/mismatch_check.tsv', 'rule class vs Ward grouping (ARI 0.50)')
        if r.candidate_centromere_array == '1':
            ev(l_, 'Q03', 'NOT_ANALYZED', 'candidate centromere array; no experimental confirmation', '', '-', nxt='CENP-A ChIP-seq / CUT&RUN or FISH on metaphase chromosomes')
        else:
            ev(l_, 'Q03', 'NOT_APPLICABLE', 'not a candidate centromere array', '', 'loci.tsv')
        # loci row
        LOCROWS.append(dict(locus_id=l_, species=G, species_name='C. gariepinus' if G == 'Gar' else 'C. macrocephalus', assembly=f'fClaHyb_{G} (LG)', coord_version=CV,
                            chrom=c, start0=s0, end=e0, span_bp=span, strand_major=r.strand_major, arch_class=r.arch_class, class_name=r.class_name, class_subtype=r5.class_subtype,
                            margin=r.margin, borderline=r.borderline, classifier='array_axes.py (architecture_v49, 2026-11-20)', candidate_centromere_array=r.candidate_centromere_array,
                            in_candidate_centromere_interval=r.in_candidate_centromere_interval, gene_array_flag=int(r.arch_class == 'G' or gsh > 0), gene_share=r.gene_share,
                            dominant_family=df, dominant_family_share=r.dominant_family_share, seq_cluster=sc_, n_families=r.n_families, n_runs=n_runs, run_bp=r.run_bp, rel_span=r.rel_span,
                            n_parts=len(parts), n_units=n_units, n_unit_types=int(f(r5.L4_unit_types)), n_E_copies=0 if El is None else len(El), n_monomer_copies=0 if cpl is None else int(cpl.copies.sum()),
                            fasta_gaps=ng, gaps_v49=nv49, in_thursday_window=int(l_ in win_loci), source='architecture_v49/loci.tsv + level5_loci.tsv + axes_loci.tsv'))

    EVC = ['locus_id', 'species', 'feature_code', 'state', 'spec_code', 'value', 'measures', 'source_file', 'method', 'parameters', 'n_tested', 'n_validated',
           'validation_outcome', 'failure_reason', 'next_analysis', 'analysis_version', 'coord_version', 'figure']
    ev_df = pd.DataFrame(EV, columns=EVC); ev_df.insert(0, 'evidence_id', [f'EV{i+1:06d}' for i in range(len(ev_df))])
    locdf = pd.DataFrame(LOCROWS)
    fd = pd.DataFrame(FD, columns=FDCOLS)
    fd['allowed_states'] = ';'.join(ST)
    fd['cell_rule'] = 'cell = UNRESOLVED if any UNRESOLVED row, else VALIDATED if any, else OBSERVED_NOT_VALIDATED, TESTED_NOT_DETECTED, NOT_ANALYZED, NOT_APPLICABLE (first present)'
    # cell projection
    PRI = ['UNRESOLVED', 'VALIDATED', 'OBSERVED_NOT_VALIDATED', 'TESTED_NOT_DETECTED', 'NOT_ANALYZED', 'NOT_APPLICABLE']
    cell = {}
    for (l_, k), g in ev_df.groupby(['locus_id', 'feature_code']):
        s = set(g.state); st_ = next(p for p in PRI if p in s)
        row = g[g.state == st_].iloc[0]
        cell[(l_, k)] = (st_, row.value, row.next_analysis, row.failure_reason, row.evidence_id)
    codes = [x[0] for x in FD]
    # write outputs
    locdf.to_csv(RES + '/loci.tsv', sep='\t', index=False)
    fd.to_csv(RES + '/feature_dictionary.tsv', sep='\t', index=False)
    with gzip.open(RES + '/evidence.tsv.gz', 'wt', newline='\n') as fh:
        fh.write(f'# evidence ledger (authoritative), supermatrix_all_loci_2026-11-23; {len(ev_df)} rows; coordinates {CV} (v4.9b stopped at gdefs); states {";".join(ST)}; no synthetic observations, no mechanism.\n')
        ev_df.to_csv(fh, sep='\t', index=False)
    wide = locdf[['locus_id', 'species', 'chrom', 'start0', 'end', 'arch_class', 'dominant_family']].copy()
    for k in codes: wide[k] = [CODE[cell[(l_, k)][0]] for l_ in wide.locus_id]
    with open(RES + '/coverage_locus_x_feature.tsv', 'w', newline='\n') as fh:
        fh.write('# coverage matrix (projection of evidence.tsv.gz; spec codes VAL/OBS/ABS/UNR/TODO/NA; cell rule in feature_dictionary.tsv); v4.9 coordinates\n')
        wide.to_csv(fh, sep='\t', index=False)
    # coverage by species x class x scale group
    rows = []
    grp = {x[0]: (x[1], x[2], x[9]) for x in FD}
    for (G, cl_), sub_ in locdf.groupby(['species', 'arch_class']):
        for gnum in sorted(set(v[0] for v in grp.values())):
            ks = [k for k in codes if grp[k][0] == gnum]
            cnt = collections.Counter(cell[(l_, k)][0] for l_ in sub_.locus_id for k in ks)
            tot = sum(cnt.values()); app = tot - cnt['NOT_APPLICABLE']
            assessed = cnt['VALIDATED'] + cnt['OBSERVED_NOT_VALIDATED'] + cnt['TESTED_NOT_DETECTED'] + cnt['UNRESOLVED']
            tested = cnt['VALIDATED'] + cnt['OBSERVED_NOT_VALIDATED'] + cnt['TESTED_NOT_DETECTED']
            req = [k for k in ks if grp[k][2] == 'yes']
            if req:
                rc = collections.Counter(cell[(l_, k)][0] for l_ in sub_.locus_id for k in req); rapp = sum(rc.values()) - rc['NOT_APPLICABLE']
                comp = f"{(rapp - rc['NOT_ANALYZED']) / rapp:.3f}" if rapp else ''
            else:
                comp = 'no required analyses defined'
            rows.append(dict(species=G, arch_class=cl_, n_loci=len(sub_), group=gnum, group_name=grp[ks[0]][1], features=';'.join(ks), cells=tot, applicable=app,
                             VAL=cnt['VALIDATED'], OBS=cnt['OBSERVED_NOT_VALIDATED'], ABS=cnt['TESTED_NOT_DETECTED'], UNR=cnt['UNRESOLVED'], TODO=cnt['NOT_ANALYZED'], NA=cnt['NOT_APPLICABLE'],
                             share_with_state=f'{(tot)/max(tot,1):.3f}', share_assessed_of_applicable=f'{assessed/app:.3f}' if app else '',
                             share_validated_among_tested=f'{cnt["VALIDATED"]/tested:.3f}' if tested else '', share_unresolved_of_applicable=f'{cnt["UNRESOLVED"]/app:.3f}' if app else '',
                             completion_required_features=comp))
    with open(RES + '/coverage_by_species_class_scale.tsv', 'w', newline='\n') as fh:
        fh.write('# coverage by species x architecture class x scale group; assessed = VAL+OBS+ABS+UNR; validated among tested = VAL / (VAL+OBS+ABS); completion only over features with required=yes (applicable cells not NOT_ANALYZED); coverage is not accuracy\n')
        pd.DataFrame(rows).to_csv(fh, sep='\t', index=False)
    # unresolved cells
    span_of = dict(zip(locdf.locus_id, locdf.span_bp))
    cat_map = {'UNRESOLVED': 'unresolved/ambiguous', 'NOT_ANALYZED': 'unmeasured', 'TESTED_NOT_DETECTED': 'negative tested'}
    ur = []
    for (l_, k), (st_, val, nx, fail, eid) in cell.items():
        if st_ in cat_map:
            cat_ = cat_map[st_]
            if st_ == 'NOT_ANALYZED' and k in ('X04',) and RP is None: cat_ = 'missing inputs (lane output not yet present)'
            ur.append(dict(locus_id=l_, species=G_of[l_], feature_code=k, group=grp[k][0], state=st_, category=cat_, span_bp=span_of[l_], value=val, failure_reason=fail, next_analysis=nx, evidence_id=eid))
    urd = pd.DataFrame(ur)
    pri = {'unresolved/ambiguous': 0, 'missing inputs (lane output not yet present)': 1, 'unmeasured': 2, 'negative tested': 3}
    urd['p'] = urd.category.map(pri); urd = urd.sort_values(['p', 'span_bp'], ascending=[True, False]).drop(columns='p')
    with open(RES + '/unresolved_cells.tsv', 'w', newline='\n') as fh:
        n_na = sum(1 for v in cell.values() if v[0] == 'NOT_APPLICABLE')
        fh.write(f'# unresolved / unmeasured / negative-tested cells (NOT_APPLICABLE cells not listed: {n_na}); sorted by category then locus span\n')
        urd.to_csv(fh, sep='\t', index=False)
    # research gaps ranked: (feature, next_analysis) over UNR + TODO cells
    unl = {x[0]: [u for u in x[12].split(';') if u] for x in FD}

    def downstream(k, seen=None):
        seen = seen or set()
        for u in unl.get(k, []):
            if u not in seen: seen.add(u); downstream(u, seen)
        return seen
    gp = urd[urd.state.isin(['UNRESOLVED', 'NOT_ANALYZED'])].copy()
    gp['next_analysis'] = gp.next_analysis.replace('', '(no next analysis written)')
    gg_ = gp.groupby(['feature_code', 'state', 'next_analysis']).agg(n_loci=('locus_id', 'nunique'), bp_affected=('span_bp', 'sum'),
                                                                     n_Gar=('species', lambda s: (s == 'Gar').sum()), n_Mac=('species', lambda s: (s == 'Mac').sum()),
                                                                     example_loci=('locus_id', lambda s: ';'.join(list(s)[:5]))).reset_index()
    gg_['scales_unlocked'] = [len(downstream(k)) for k in gg_.feature_code]
    gg_['unlocks'] = [';'.join(sorted(downstream(k))) for k in gg_.feature_code]
    for c_ in ('n_loci', 'bp_affected', 'scales_unlocked'): gg_['rank_' + c_] = gg_[c_].rank(ascending=False, method='min')
    gg_['rank_mean'] = gg_[['rank_n_loci', 'rank_bp_affected', 'rank_scales_unlocked']].mean(axis=1)
    gg_ = gg_.sort_values(['rank_mean', 'bp_affected'], ascending=[True, False]); gg_.insert(0, 'rank', range(1, len(gg_) + 1))
    gg_['feature'] = gg_.feature_code.map({x[0]: x[4] for x in FD})
    with open(RES + '/research_gaps_ranked.tsv', 'w', newline='\n') as fh:
        fh.write('# research gaps = UNRESOLVED + NOT_ANALYZED cells grouped by (feature, state, next analysis); rank = mean of the ranks by loci affected, bp affected (sum of locus spans) and scales unlocked (features downstream in feature_dictionary.unlocks)\n')
        gg_.to_csv(fh, sep='\t', index=False)
    # ------------------------------------------------------------------ entities / relations
    ENT = []; REL = []
    def ent(eid, typ, inst, G, c='', a='', b='', strand='', label='', parent='', src='', extra=''):
        ENT.append([eid, typ, inst, G, c, a, b, strand, label, parent, src, extra, CV])
    def rel(s, rl, t, G, c='', a='', b='', direction='', evid='', src=''):
        REL.append([s, rl, t, G, c, a, b, direction, evid, src, CV])
    for x in sorted(set(loci.arch_class)): ent(f'CLASS:{x}', 'architecture_class', 'type', 'both', label=x, src='architecture_v49/METHODS_architecture_classes.md')
    for r in loci.itertuples():
        ent(f'LOC:{r.locus_id}', 'locus', 'instance', r.genome, r.chrom, r.start0, r.end, r.strand_major, r.locus_id, '', 'architecture_v49/loci.tsv', f'class={r.arch_class}')
        rel(f'LOC:{r.locus_id}', 'classified_as', f'CLASS:{r.arch_class}', r.genome, r.chrom, r.start0, r.end, '', f'margin={r.margin};borderline={r.borderline}', 'architecture_v49/loci.tsv')
    for G in ('Gar', 'Mac'):
        used = set(l1[l1.genome == G].family) | set(cp[cp.genome == G].family) - {''}
        for fm in sorted(used):
            if not fm: continue
            ent(f'FAM:{G}:{fm}', 'family', 'type', G, label=fm, src=f'denovo_final_v49/{G}/families.tsv', extra=f'status={fam[G].at[fm, "status"] if fm in fam[G].index else "not in families.tsv"}')
            scl = seqcl.get((G, fm), 'none')
            if scl not in ('none', 'unassigned', 'na', ''):
                rel(f'FAM:{G}:{fm}', 'member_of', f'SUPER:{scl}', G, evid='catalogue seq_cluster (k-mer clustering)', src='satellite_family_nomenclature.tsv')
            if fm in xw[G].index:
                x = xw[G].loc[fm]; x = x.iloc[0] if isinstance(x, pd.DataFrame) else x
                if x['name_before'] != fm: rel(f'FAM:{G}:{fm}', 'alias_of', f'FAMv48:{G}:{x["name_before"]}', G, evid=x['decision'], src='name_crosswalk.tsv')
        sb = sub[G]; sb = sb[sb.family.isin(used)]
        for r in sb.itertuples():
            ent(f'SUB:{G}:{r.subfamily}', 'subfamily', 'type', G, label=r.subfamily, src=f'denovo_final_v49/{G}/subfamilies.tsv', extra=f'rep_bp={r.rep_length_bp}')
            rel(f'SUB:{G}:{r.subfamily}', 'member_of', f'FAM:{G}:{r.family}', G, evid='de novo subfamily', src='subfamilies.tsv')
        lt = letters[G]; lt = lt[lt.family.isin(used)]
        for r in lt.itertuples():
            ent(f'LET:{G}:{r.letter}', 'monomer_variant', 'type', G, label=r.letter, src=f'denovo_final_v49/{G}/letters.tsv', extra=f'rep_bp={r.rep_length_bp}')
            rel(f'LET:{G}:{r.letter}', 'variant_of', f'SUB:{G}:{r.subfamily}', G, evid='de novo letter', src='letters.tsv')
    for s_ in sorted(set(seqcl.values()) - {'none', 'unassigned', 'na', ''}): ent(f'SUPER:{s_}', 'superfamily', 'type', 'both', label=s_, src='satellite_family_nomenclature.tsv seq_cluster', extra='k-mer sequence cluster used as superfamily tier')
    # monomer classes per locus (aggregated copies)
    for r in cp.itertuples():
        eid = f'MCLS:{r.locus_id}:{r.array_id}:{r.monomer_class}'
        ent(eid, 'monomer_class', 'instance-aggregate', r.genome, label=f'{r.array_id}|{r.monomer_class}', parent=f'LOC:{r.locus_id}', src='03_monomer_copies (streamed aggregate)', extra=f'copies={r.copies};class_bp={r.class_len}')
        rel(eid, 'part_of', f'LOC:{r.locus_id}', r.genome, evid=f'copies={r.copies}', src='03_monomer_copies')
        if r.letter: rel(eid, 'member_of', f'LET:{r.genome}:{r.letter}', r.genome, evid=f'confidence={r.confidence}', src='classes_families.tsv')
    # runs + parts with precedes in reading order
    l1['eid'] = 'RUN:' + l1.locus_id + ':' + l1.order_in_reading
    l2['eid'] = 'PART:' + l2.locus_id + ':' + l2.order_in_reading
    for r in l1.itertuples():
        ent(r.eid, 'run', 'instance', r.genome, r.chrom, r.start0, r.end, r.strand_on_chromosome, r.name, f'LOC:{r.locus_id}', 'architecture_v49/level1_runs.tsv', f'call={r.level1_call};copies={r.copies}')
        rel(r.eid, 'part_of', f'LOC:{r.locus_id}', r.genome, r.chrom, r.start0, r.end, r.strand_relative_to_satellite, 'level1', 'level1_runs.tsv')
        if r.subfamily: rel(r.eid, 'member_of', f'SUB:{r.genome}:{r.subfamily}', r.genome, evid=f'letter={r.letter}', src='level1_runs.tsv')
        if r.unit_index: rel(r.eid, 'part_of', f'UNIT:{r.locus_id}:{r.unit_index}', r.genome, r.chrom, r.start0, r.end, evid='unit_index', src='level1_runs.tsv')
    for r in l2.itertuples():
        ent(r.eid, 'part', 'instance', r.genome, r.chrom, r.start0, r.end, r.strand_on_chromosome, r.name, f'LOC:{r.locus_id}', 'architecture_v49/level2_parts.tsv', f'kind={r.kind};class={r.feature_class}')
        rel(r.eid, 'part_of', f'LOC:{r.locus_id}', r.genome, r.chrom, r.start0, r.end, r.strand_relative_to_satellite, 'level2', 'level2_parts.tsv')
        if r.unit_index: rel(r.eid, 'part_of', f'UNIT:{r.locus_id}:{r.unit_index}', r.genome, r.chrom, r.start0, r.end, evid='unit_index', src='level2_parts.tsv')
        if r.interruption: rel(r.eid, 'interrupts', f'LOC:{r.locus_id}', r.genome, r.chrom, r.start0, r.end, evid=f'interruption={r.interruption}', src='level2_parts.tsv')
    both = pd.concat([l1[['locus_id', 'genome', 'order_in_reading', 'eid', 'start0', 'end', 'chrom']], l2[['locus_id', 'genome', 'order_in_reading', 'eid', 'start0', 'end', 'chrom']]])
    both['o'] = both.order_in_reading.astype(int)
    n_prec = 0
    for l_, g in both.sort_values(['locus_id', 'o']).groupby('locus_id'):
        e_ = list(g.eid); oo = list(g.o)
        for i in range(len(e_) - 1):
            if oo[i + 1] == oo[i] + 1: rel(e_[i], 'precedes', e_[i + 1], g.genome.iloc[0], g.chrom.iloc[0], '', '', 'reading direction (dominant-family strand)', 'order_in_reading', 'level1_runs + level2_parts'); n_prec += 1
    # run-part overlaps (coordinate)
    l2e_by = {k: v for k, v in l2.groupby('locus_id')}
    for l_, rr_ in l1.groupby('locus_id'):
        pp = l2e_by.get(l_)
        if pp is None: continue
        ri = list(zip(rr_.start0.astype(int), rr_.end.astype(int), rr_.eid))
        for a, b, pe in zip(pp.start0.astype(int), pp.end.astype(int), pp.eid):
            for x0, x1, re_ in ri:
                if x1 > a and x0 < b: rel(pe, 'overlaps', re_, G_of[l_], '', max(a, x0), min(b, x1), '', f'overlap_bp={min(b, x1) - max(a, x0)}', 'coordinate overlap (this lane)')
    for r in l3.itertuples():
        eid = f'UNIT:{r.locus_id}:{r.unit_index}'
        ent(eid, 'unit_instance', 'instance', r.genome, '', '', '', '', r.grammar[:80], f'LOC:{r.locus_id}', 'architecture_v49/level3_units.tsv', f'unit_bp={r.unit_bp};has_gap={r.has_gap}')
        rel(eid, 'part_of', f'LOC:{r.locus_id}', r.genome, evid='level3', src='level3_units.tsv')
        if r.unit_type: rel(eid, 'classified_as', f'UTYPE:{r.locus_id}:{r.unit_type}', r.genome, evid=f'edit_to_modal={r.edit_distance_to_modal}', src='level3_units.tsv')
    for r in l4.itertuples():
        eid = f'UTYPE:{r.locus_id}:{r.unit_type}'
        ent(eid, 'unit_type', 'type', r.genome, label=r.modal_string[:80], parent=f'LOC:{r.locus_id}', src='architecture_v49/level4_unit_types.tsv', extra=f'n_units={r.n_units};share={r.share_of_units}')
        rel(eid, 'part_of', f'LOC:{r.locus_id}', r.genome, evid='level4', src='level4_unit_types.tsv')
    for r in geo.itertuples():
        eid = f'GEO:{r.locus_id}:{r.geometry}'
        ent(eid, 'geometry_group', 'type', r.genome, label=r.geometry_string[:80], parent=f'LOC:{r.locus_id}', src='architecture_v49/geometry_types.tsv', extra=f'n_units={r.n_units}')
        rel(eid, 'part_of', f'LOC:{r.locus_id}', r.genome, evid='geometry', src='geometry_types.tsv')
    # E copies (motif occurrences) + E families + module instances
    Ein = E[E.locus_id != '']
    for fam_ in sorted(set(Ein.E_family)): ent(f'EFAM:{fam_}', 'E_family', 'type', fam_.split('_')[0], label=fam_, src='E_PERIOD_TABLE (compounds_v4)', extra='provisional v4')
    for i, r in enumerate(Ein.itertuples()):
        eid = f'E:{r.species}:{r.LG}:{r.E_start}'
        ent(eid, 'motif_occurrence', 'instance', r.species, r.LG, r.E_start, r.E_end, r.strand, r.E_family, f'LOC:{r.locus_id}', 'E_PERIOD_TABLE_2026-11-23', f'host={r.host_primitive_motif};supported={r.supported}')
        rel(eid, 'member_of', f'EFAM:{r.E_family}', r.species, evid=f'identity={r.E_identity}', src='E_PERIOD_TABLE')
        rel(eid, 'part_of', f'LOC:{r.locus_id}', r.species, r.LG, r.E_start, r.E_end, evid='midpoint in span', src='E_PERIOD_TABLE + loci.tsv')
    for r in MT[MT.locus_id != ''].itertuples():
        eid = f'MOD:{r.species}:{r.SAT_run}:{r.E_family}:{r.direct_run_overlap}'
        ent(eid, 'module_instance', 'instance', r.species, r.LG, r.span_start0, r.span_end, '', f'{r.E_family} in {r.SAT_run}', f'LOC:{r.locus_id}', 'MODULE_TEST_RUNS_2026-11-23', f'call={r.module_call};copies={r.copies};M={r.module_length_start_to_start_median}')
        rel(eid, 'part_of', f'LOC:{r.locus_id}', r.species, r.LG, r.span_start0, r.span_end, evid=r.module_call, src='MODULE_TEST_RUNS')
        rel(eid, 'member_of', f'EFAM:{r.E_family}', r.species, evid='module of this E family', src='MODULE_TEST_RUNS')
    ENTC = ['entity_id', 'entity_type', 'instance_or_type', 'species', 'chrom', 'start0', 'end', 'strand', 'label', 'parent_locus', 'source', 'detail', 'coord_version']
    RELC = ['source_id', 'relation', 'target_id', 'species', 'chrom', 'start0', 'end', 'direction', 'evidence', 'source', 'coord_version']
    entd = pd.DataFrame(ENT, columns=ENTC).drop_duplicates('entity_id'); reld = pd.DataFrame(REL, columns=RELC)
    with gzip.open(RES + '/entities.tsv.gz', 'wt', newline='\n') as fh:
        fh.write('# typed entities (instances and types); monomer copies are aggregated per locus x step-03 class (monomer_class); coordinates v4.9 0-based half-open\n'); entd.to_csv(fh, sep='\t', index=False)
    with gzip.open(RES + '/relations.tsv.gz', 'wt', newline='\n') as fh:
        fh.write('# typed relations; part_of / member_of / variant_of / classified_as / precedes (reading order) / overlaps (coordinate) / interrupts / alias_of; several relations per entity expected; no containment inferred without coordinates\n'); reld.to_csv(fh, sep='\t', index=False)
    imp('entities written', 'RESULTS/entities.tsv.gz', None, len(entd), '; '.join(f'{k}:{v}' for k, v in entd.entity_type.value_counts().items()))
    imp('relations written', 'RESULTS/relations.tsv.gz', None, len(reld), '; '.join(f'{k}:{v}' for k, v in reld.relation.value_counts().items()))
    # import reconciliation vs manifest
    man = pd.read_csv(RES + '/source_manifest.tsv', sep='\t', comment='#', dtype=str, keep_default_na=False)
    mrows = {}
    for r in man.itertuples():
        p = r.path.replace('\\', '/'); mrows[p] = r.data_rows
    out = []
    for t, src, _, n, note in IMPORTS:
        full = src.replace('\\', '/') if src.startswith('F:') else None
        if full is None:
            suf = '/' + src.split(' ')[-1]
            cand = [p for p in mrows if p.endswith(suf)]
            full = cand[0] if len(cand) == 1 else ''
        sr = mrows.get(full, '')
        verdict = ''
        if sr != '' and str(sr).isdigit():
            verdict = 'MATCH' if int(sr) == int(n) else f'DIFF ({int(n) - int(sr):+d})'
        out.append(dict(table=t, source=full or src, source_rows_manifest=sr, imported_rows=n, verdict=verdict or 'n/a (derived / placement)', note=note))
    pd.DataFrame(out).to_csv(RES + '/import_row_counts.tsv', sep='\t', index=False)
    # state matrix for sm04
    with open(WORK + '/state_matrix.pkl', 'wb') as fh:
        pickle.dump(dict(codes=codes, cell=cell, loci=locdf, fd=fd, rp_present=RP is not None), fh)
    print('evidence', len(ev_df), 'cells', len(cell), 'entities', len(entd), 'relations', len(reld))
    print(ev_df.state.value_counts().to_string())


if __name__ == '__main__':
    main()
