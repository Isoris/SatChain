# Step register, ticked for v5.0

Every line of `09_STEP_REGISTER.md` (handoff of 2026-11-25), with its state in v5.0: **wired** (a stage of `dag/stages.toml`, on),
**optional** (a stage, off, with the reason), **decision** (waits for the author), **external** (stays outside the chain, named),
**retired** (with the reason). Per file: `docs/SCRIPT_REGISTER.tsv` (all files). Stage ids are those of `satchain_v5.py list`.

## A. Driver 1, `pipeline_v4_5_fixed/run_all.sh`

| label | script | v5.0 |
|---|---|---|
| 00 | `00_env_check.sh` | retired as a step (tool checks belong to the WSL launcher); file kept in `code/upstream_v45/` |
| 1 | `01_trf_calls_extended.py` | **wired**: `up01_trf` (only for genomes without a pinned 02 table; WSL, needs trf) |
| 2 | `02_satellite_arrays.py` | **wired**: `up02_arrays`; for Gar and Mac the table is an input of record, `pin_arrays_sat` (byte-identical in v4.5, v4.7, v4.8, v4.9b) |
| 21 | `02_compare_array_strategies.py` | optional, no stage: comparison only, read by nothing in the chain |
| 28 | `28_array_context_overlays.py` | retired: was not run (no overlays given); the catalogue has its own overlays |
| 3 | `03_monomer_copies.py` (old) | retired: superseded by the frozen repository step 03 |
| option | `16`, `23`, `17` | retired: single-array prototypes; `monomer_community_graph.py` replaces 16 |
| 4, 5 | `03b_alt_decompose.py`, `03b_builtin_decomposer.py`, `03c_concordance.py` | optional, no stage: second decomposer as a validation; kept in `code/upstream_v45/` |
| option | `25_monomer_stability_pilot.py` | retired: pilot |
| 6, 61 | `04_family_consensus.py`, `04b` | retired as stages; the v4.5 library is an input of record (`pin_inputs`, names only) |
| option | `18`, `19`, `20`, `21` | retired (18, 19, 21: opt-in experiments); 20 kept as optional outside the chain (marker specificity for FISH) |
| 7, 8 | `05`, `06` | retired: label HOR screen, failed its sequence check |
| 16, 14, 9 | `07b`, `06b`, `07` | retired: v4.5 QC, superseded by the gates and the catalogue classes |
| 36 | `36_monomer_final.py` | input of record `36_characterized_intervals.bed` (`pin_inputs`); recompute or keep = decision D5; file kept in `code/upstream_v45/` |
| 62, 37, 38 | `04c`, `37`, `38` | retired: family alternatives superseded by the definitions |
| 10 | `11_telomere_blocks.py` | retired from SatChain (telomere rule of 2026-11-19 is the method of record); its table is still read by the IGV and ideogram stages (config `telomere_blocks`) |
| 11b | `12_scaffoldkit_export.py` | retired |
| 12, 15, 13, 17 | `09`, `15`, `13`, `13b` | retired: `export_library_v1.py`, `igv_tracks_v47.py`, `satchain_export.py` replace them |
| 31 | `31_array_monomer_profiles.py` | **dependency removed**: the catalogue reads the centromere BED of the config (identical coordinates) |
| 32, 33, 34 | `32`, `33`, `34` | retired: sweeps and tracks on v4.5 tables |
| 45, 30te, 34te, 47 | `45`, `30`, `34`, `47` | retired: 59c + step 54 replace 45; 30 / 47 are the failed label HOR screen |
| 35 | `35_array_definition_sweep.py` | optional, no stage: array-definition benchmark; kept in `code/upstream_v45/` |
| end | `ckpt.py` | retired: the driver's fingerprints replace it (same idea: scripts + inputs + parameters) |
| `LAUNCH_ALL.sh` | `10_make_ideograms.sh`, `plot_ideogram_v1_UNMODIFIED.py` | retired: `ideogram_share_v48.py` (stage `H_plots`) |

Not run by any driver: `39` retired (superseded by the cross-species step); `40`, `40c` optional outside the chain (rare k-mer
anchors between arrays), `40b` retired (assumes Gar / Mac LG homology); `26` kept for stage `rearrangement` (decision D13); `22`,
`23b`, `03d`, `21b`, `24`, `27`, `29`, `41`, `44`, `48` retired; `20b`, `42`, `43`, `46` optional outside the chain (FISH branch, TE age).

## B. Driver 2, `run_fresh_v48.sh U`

**wired**: `scan57` > `cal58` > `new58b` (imports `val58_new.py`) > `new58c`, for genomes without pinned tables; Gar and Mac use the
tables of record (`pin_scan57`, `pin_arrays_new`). The recall column of 58 read an interim v4.8 tree; in a fresh run it is empty.
Modes `S` and `N` (`wsl_03.sh`, `wsl_famnew.sh`): retired.

## C. Driver 3, `wsl_03_v49b.sh`

**wired**: `s03_sat`, `s03_new` (launcher `wsl_03_v50.sh`: md5 of the frozen files and of the seed table, switches recorded, per-genome
arguments), gate `g03`, then `stage03` (working copies). Step-03 behaviour and files unchanged. Output goes to `s03_pristine/`.

## D. Driver 4, `run_all_v49.sh`

| old stage | v5.0 stages | note |
|---|---|---|
| check03 | the driver's input check + `g03` | "pending although done" disappears: no separate stage |
| g03all | `g03all` | |
| famnew | `fam_export`, `satlib` | BLAST part retired (`retired_famnew_blast`); no WSL needed |
| famcirc | `famcirc` | |
| defs0-defs5 | `defs0_support`, `defs1_families`, `defs2_gapcut`, `defs3_final`, `defs3b_names`, `hand_decisions`, `defs4_homogeneity`, `defs5_apply` | defs5 writes `class_assignments.tsv`; rewrites only working copies |
| gdefs | `gdefs` | same checks; last result FAIL (decision D3) |
| A, gA | `A_runs`, `gA` | gap file and parameters from config |
| B | `B_unit` | two-pass design, not a loop |
| C | `C_catalogue`, `C_te_min`, `C_names_int` | |
| D | `D_clusters`, `D_apply` | the catalogue is final after `D_apply`; every reader is placed after it |
| E, T, gcat | `E_runs`, `T_tiled`, `gcat` | |
| F | `F_segments`, `F_o2` | moved before G / H / P (H and P read its output); 0-copy bug fixed |
| G | `G_axis_metrics`, `G_library_igv` | |
| H | `H_band`, `H_plots` | after F |
| P, gprod | `P_pair`, `gprod` | pair stage |
| after | `numbers`, `compare` | |
| famgal | `family_gallery` (optional) | needs only the definitions |
| arch | `arch_tables`, `arch_axes`; `mono_graph` moved to the definitions | `multi_family_units.py` and `arch_detector_tables.py` added |
| archsum, archfull, levgal | `galleries` (optional) | |
| satout | `satout` (optional) | never run |
| compare, compare9, gfinal | `compare`, `gfinal` | |

Helper modules, all in `code/`: `satpaths.py` (now config-aware), `unit_reduction.py`, `v49_fixes.py`, `kmer_rescue.py`,
`faidx_fast.py`, `faidx_lite.py`, `denovo_graph.py`, `copy_variants.py`, `famtest.py`, `memguard.py`; `te_path.py`,
`v4_array_utils.py` in `code/upstream_v45/`. `preflight_v49b.sh`: retired (the dry-run does its job from the DAG). The accepted gate
item `g03all_copies_Gar` is not built in: `SATCHAIN_GATE_ACCEPT=g03all_copies_Gar` reproduces the decision.

## E. `workflow/run_satchain.sh` and `STEP_METHOD.md`

| STEP_METHOD step | v5.0 |
|---|---|
| 1 sweep (57, 58, 58b) | wired |
| 2 copies (03) | wired, frozen |
| 3 array inference (56, val56) | wired (`A_runs`) |
| 4 catalogue (59, 59b, 59c, 59d, 59f) | wired |
| 5 topology (53, 53b) | wired (`F_segments`, `F_o2`) |
| 6 interruptions (59e) | wired (`C_names_int`) |
| 7 chains, junctions, composite units (61, 61b, chains.py) | **decision** (`chains`): code in the tree; the topology-compatibility rule is defined, not coded |
| 8 cycles (62, 65, 63, 64) | **decision** (`hor`, `chains`) |

`03b_dedup_copies.py`: retired (only for pre-2026-11-01 tables). `53c_library_pool.py`, `60a`: decision (`chains`).
Tests: `satutils/test_satutils.py` passes; the repository tests were not run (see OPEN_DECISIONS B9).

## F. Inputs that no driver produced

| input | v5.0 |
|---|---|
| `02_satellite_arrays.tsv` (main set) | stage `up02_arrays`, or pinned with md5 (`pin_arrays_sat`) |
| `31_centromere_summary.tsv` | no longer read: config `centromeres` BED |
| `36_characterized_intervals.bed` | pinned (`pin_inputs`); decision D5 |
| `04_satellite_family_consensuses.fa` (v4.5) | pinned as `*.v45` (`pin_inputs`), never overwritten |
| step-57 scan, new-candidate arrays | stages `scan57` ... `new58c`, or pinned |
| seed units | pinned, md5 checked by the launcher; no producer script (decision D6) |
| step-56 HMM parameters | pinned (config `hmm56_params`); decision D4 |
| v4.8 definitions (names) | settings `names_prev`, read by `defs3b_names` |
| hand decisions | settings `hand_decisions`; mapped copy by `defs3b_names` / `hand_decisions` |
| annotation overlays, gap BED, EDTA, TRF, genes | config per genome; checked by stages `genome` and `annotation` |
| step-54 insertion tables | settings `step54` (stage `step54`, external: cannot run as shipped) |
| RTE and insert hits, v4.6 array types | settings `rte_hits`, `insert_hits`, `v46_index`, `v46_types` (inputs of `arch_tables`; Gar / Mac lanes) |
| array-definition benchmarks | settings `array_levels` (input of `E_runs`) |

## G. Layers outside every driver

| layer | v5.0 |
|---|---|
| E / compound path | **wired as stages**: `e_scan` (from the fork table), `e_guided`, `e_sweep`, `e_calibrate`, `e_catalogue`, `e_hosts`, `e_modules`; `e_periodic`, `e_hmm` optional; older scans (`compound_scan*.py`, `compound_elements.py`, `e_survey_*`, `element_*`, `e1_flank_test.py`) lanes, kept |
| under-detected repeats | detector **wired** (`detector`); analysis scripts lanes |
| unknown interruptions; micro(AC) x TE x E; E boundary audit; TE identity check | lanes, kept in the tree |
| H2, H3, H4 hypotheses | lanes |
| large-monomer validation, step-03 pilots and regression | lanes (validation of the frozen step 03) |
| pipeline loss audit | decision (`v48_layers`): v4.8 only; its common file cannot run in a v4.9 layout |
| pattern lanes P1 ... P9 | decision (`v48_layers`); the manuscript rests on P3 |
| letter trees, versions, subfamily level 2, positional variants | decision (`v48_layers`); they read only copies and definitions, so they would sit right after `gdefs` |
| mutation rates, substitution spectrum, origin painting | lanes (need copies + definitions) |
| monomer order (`module_order`, `junction_phase`, `copied_block`, `neighbour_similarity`) | lanes; `multi_family_units.py` **wired** (`arch_axes`) |
| chromosome and context | lanes (`chromosome_satellite_types.py` needs the P3 table) |
| architecture decision tables | `arch_detector_tables.py` **wired**; `ppa_*` lanes |
| levels table | `docs/levels/SatChain_levels.tsv` moved into the tree; `build_levels_table.py` decision (`v48_layers`) |
| manuscript level figures | `ed_levels_figures.py`: decision (`v48_layers`); on a v4.9-style tree 10 panels disappear without an error (its globs) |
| multiscale, supermatrix, validation, recurrence, run pairs | `merge` **wired** (new); `supermatrix` optional; `recurrence` external; run pairs lane |
| assembly repair flags | lane (`misc/assembly_flags.py`) |
| shared library `satutils`, `satutils_contrib` | in the tree; the E path, the detector and the scanner import `satutils` from the tree; `satutils_contrib` is a production dependency (`denovo_final.py`); merging the two is still to do (duplicate helpers) |
| HOR prototype | decision (`hor`) |
| RTE / LINE, TE bridge, TE lineage screens | external side projects |
| rDNA 45S, centromere composition, CENP-B motif, FISH primers | external |
| manuscript figure and table producers | external: `docs/MANUSCRIPT_COVERAGE.tsv` (200 statements, each with its producer and a recommendation) |

## H. Designed or planned, not implemented

E-family HMM v2 (`e_hmm`, optional); boundary / TE / TSD module and junctions from reads (not started); descriptor bank (not
started); outgroup panel (not for this manuscript); homogeneity profile inside arrays, version order, mutation rates from single-copy
changes, methylation dip (roadmap, not started); "one driver for all detectors" (the DAG now holds them); minisatellites missed by
step 02 and units above 1 kb (documented limit; the detector scan is now produced by a stage, so the gap can be measured each run);
family vs species architecture (the cross-species library and the merge give the tables).

## I. Checks owed after any new run

Listed in `OPEN_DECISIONS.md`, section D.

## New in v5.0 (not in the old register)

`prep_genome`, `genome`, `annotation` (inputs checked before anything runs); `stage03` (untouched step-03 tables kept apart);
**`fork`**, `gfork`; **`xsp_export`, `xsp_update`, `gxsp`** (cross-species library); **`merge`**; report-only `amb_*` / `abl_*`
stages (ambiguity rule, evidence state of I and S, ablation).

## Added 2026-12-20: array context (lane WL143; author: "yes add the three steps to SatChain")

| step | script | v5.0 |
|---|---|---|
| genes near arrays | `code/array_context.py genes` | **optional**: `arch_genes_near_arrays` (port of `genes_near_arrays.py`, r73; all-loci table of the run of record byte-identical) |
| major satellite array per chromosome | `code/array_context.py major` | **optional**: `arch_major_arrays` (rule of lanes L35 / L61; 51 arrays of the run of record with the given cluster BED) |
| arrays at corresponding positions of two genomes | `code/array_context.py correspond` | **optional**: `arch_array_correspondence` (port of lanes L26 l07_03 / l07_14 and L35 s02v2; flank genes by gene id, not symbol) |

Off by default: a default run is unchanged. Columns: `docs/ARRAY_CONTEXT_COLUMNS.tsv`. Tests: `tests/test_array_context.py`.
