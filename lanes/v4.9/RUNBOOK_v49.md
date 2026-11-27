# SatChain v4.9: runbook for everything after step 03

Prepared 2026-11-18, while step 03 was still running. Nothing in this runbook had been run when it was written. The scripts were checked for syntax only (`bash -n`, `py_compile`). The new comparison script was also tested once on v4.8 against itself.

- Root: `F:\data\satellite_FISH\satchain_v4.9_2026-11-18` (called V9 below).
- v4.8 tree: `F:\data\satellite_FISH\satchain_v4.8_fresh_2026-11-15` (called V8). It is only read, never written.
- Shared pipeline code: `F:\data\SatChain_classify\satchain`. It was not changed for v4.9.

## 0. Before you start
1. Step 03 must be finished for both sets (sat, then new). Check that `V9\logs\wsl_03_v49_driver.log` (or another `wsl_03_v49*.log`) ends with the lines `WSL03_V49_sat_DONE` and `WSL03_V49_new_DONE`. Stage `check03` checks this, and it also checks:
   - the step-03 tables of all 4 sets;
   - that no array has the status FAILED or NOT_PROCESSED;
   - that the inputs of record in `out\fClaHyb_<G>_satellites` are there: `02`, `31`, `36` and the v4.5 `04` library (the launcher copies them in);
   - that the step-57 scan of record exists in V8;
   - that F: has at least 6 GB free.
2. Use one Git Bash window and no other heavy job. Every Python step runs under `memguard.py` (1 GB cap while less than 3 GB of RAM is free).

## 1. One command
    bash F:/data/satellite_FISH/satchain_v4.9_2026-11-18/code/run_all_v49.sh

- Run it with no arguments. It prints what it picked: the root, the v4.8 tree, the definitions folder and the architecture folder.
- It runs every unfinished stage in order and stops at the first error. The error message names the stage and its log.
- Each stage writes a log to `V9\logs\v49_<stage>.log`.
- When a stage finishes without error, the script writes `V9\logs\done_v49\<stage>.done`. Stages with a `.done` file are skipped, so running the same command again resumes the run.
- `bash .../run_all_v49.sh --list` shows the status of every stage.
- `bash .../run_all_v49.sh C D` runs only the stages you name.
- `SATCHAIN_FORCE=1` reruns stages that are already done.
- `SATCHAIN_SKIP="famgal levgal"` leaves stages out.

## 2. Stages, in order (times measured on the v4.8 run, from V8\logs)

| stage | what it does | v4.8 time |
|---|---|---|
| check03 | checks that step 03 is finished and the inputs are in place (see section 0) | < 1 min |
| famnew | **WSL, needs the author's go.** Writes `class_consensus.fa` for each set and `satlib\satlib.fa` (the v4.5 library), then runs BLAST. The BLAST families are replaced at defs5. | 15 min |
| famcirc | `famcirc.py`: circular identity of each class consensus to the v4.5 library, written to `famcirc.tsv` in each set. denovo_v3 names the families from these tables. | ~5 min (est.) |
| defs0 | builds `support.tsv` per haplotype in `denovo_graph_v49\<G>` (new in v4.9: rebuilt from the v4.9 step-03 tables) | ~3 min (est.) |
| defs1 | denovo_v3: families at 75 % | 1.3 min |
| defs2 | family gap cut, **recomputed** (the families change) | ~2 min |
| defs3 | denovo_final with `SATCHAIN_LENGTHFIRST=2`, `SATCHAIN_ANCHOR=0`, `SATCHAIN_SUBDEPTH=1`, 0.02 group-count rule unchanged | 2 min |
| defs3b | `stable_names.py` (added 2026-11-19): keeps the v4.8 family names where the sequence is the same; writes `name_crosswalk.tsv` and `name_crosswalk_v48.tsv` in `denovo_final_v49\<G>` and `run_inputs\hand_decisions_v49.tsv` | ~2 min (est.) |
| defs4 | letter / subfamily / family homogeneity | 1 min |
| defs5 | hand-over to the chain: famnew files, `family_id` of the copies, de novo representatives. Kept copies of the old files: `*.blast_pass3` and `*.v45`. | 5 min |
| A B C D E | catalogue: 56, val56, 59 pass 1/2, 59c, 59d, 59e, 55, 59f, runs of record. Stage E runs with `SATCHAIN_GENEARRAY_ELIGIBLE=0` and `--version v4.9`. | 40 min |
| T | tiled runs flag (`tiled_runs_flag.py` → `run\tiled_flag`) | 4 min |
| G H | run axis, 59h, library v1.0.1, IGV, band test, benchmark plots, ideograms | 6 min |
| F | 53 / 53b / o2 (array segmentation) | 60 min |
| P | library pair check (it reads cat53, so it runs after F) | 6 min |
| after | `NUMBERS_v49.tsv` (with `SATCHAIN_TILEDFLAG=1`), numbers v4.8 vs v4.9, family crosswalk v4.8 → v4.9 | 2 min |
| famgal | family gallery per haplotype (`denovo_final_v49\<G>\gallery`) | 12 min |
| arch | architecture tables (`architecture_v49`; the profiles step takes ~40 min) | 70 min |
| archsum | architecture summary only: largest satellite DNA region of each chromosome | 1 min |
| archfull | full architecture gallery | 13 min |
| levgal | levels gallery | 27 min |
| compare | `compare_v49_v48.py` → `run\compare\v49_vs_v48` | 2 min |

- Total after step 03: about 4.5 h at the v4.8 table sizes.
- Plan for 5-6 h. With hidden multiples split, the step-03 copy tables hold more (shorter) copies, which slows 56, 53/53b and 55.
- The famnew wait is not included.

The chain stage order for v4.9 is `A B C D E T G H F P`:
- T needs `cat59` (from C and D) and the step-03 copy tables.
- G and the ideograms (H) need the runs of record (E).
- P needs cat53, so F must come before P.

## 3. The WSL step (author's go)
The driver stops at famnew and prints this command. Run it in Git Bash when WSL is free:

    MSYS_NO_PATHCONV=1 wsl.exe -e bash /mnt/f/data/satellite_FISH/satchain_v4.9_2026-11-18/code/wsl_famnew.sh > F:/data/satellite_FISH/satchain_v4.9_2026-11-18/logs/v49_famnew_wsl.log 2>&1

Then run `run_all_v49.sh` again. Instead of running the command yourself, you can:
- set `SATCHAIN_WSL_GO=1` to let the driver call WSL itself; or
- set `SATCHAIN_FAMNEW=export` for a Windows-only variant without BLAST. It writes the only two outputs that later steps read: `class_consensus.fa` and `satlib\satlib.fa`. The BLAST families are replaced at defs5 anyway (the de novo definitions). The only difference: the `*.blast_pass3` copies are missing.

## 4. Inputs read from outside V9 (read only, same as v4.8)
- Genome, gaps and annotation: `F:\data\fClaHyb_func_annotation_v1.0`
- Overlays: `F:\data\satellite_FISH\annotation_overlays`
- Step-54 insertions: `F:\data\satellite_FISH\docs\design\step54_insertions`
- v4.5 TRF and telomere tables: `pipeline_v4_5_fixed\out`
- Hand decisions: `F:\data\SatChain_classify\docs\decisions\hand_decisions.tsv`. It is keyed by family name (MacSat06).
- Levels: `SatChain_classify\benchmarks\array_definition_2026-10-27`
- Step-57 scan of record: `V8\scan57` (145 MB, not copied; override with `SATCHAIN_SCAN57`)
- For the architecture layer: RTE, insert and v4.6 tables under `satellite_FISH\LTR_MacSat03_2026-10-22` and `SatChain\benchmarks`
- For the comparison only: V8 `run\`, `denovo_final_2026-11-17`, `denovo_final_lengthfirst_test2`, `architecture_run_2026-11-17`, `monomer_levels_2026-11-17`

Nothing else needs copying:
- `gapcut_v49` is recomputed at defs2.
- `support.tsv` is rebuilt at defs0.
- `famcirc.tsv` is recomputed at famcirc.
- `satlib` is rebuilt at famnew.
- `02_new_candidates.bed` is written by chain stage A.

## 5. What to look at afterwards
`run\compare\v49_vs_v48\summary.txt`, then the tables in the same folder:
- `counts.tsv`: classes, sub-unit classes, copies, families, subfamilies, letters, satellite Mb.
- `family_map.tsv`: each v4.8 family → its v4.9 family. Reduced classes are followed through `03_unit_reduction.tsv`.
- `known_pairs.tsv`: the six known pairs, plus MacSat06 and MacSat168, compared with the expected outcome of the test build `denovo_final_lengthfirst_test2`.
- `candidate_regions.tsv`: synteny-inferred interval and largest satellite DNA region per chromosome, v4.8 next to v4.9.
- `pilot_arrays.tsv`: the 9 pilot arrays.

Also look at:
- `run\compare\v49_vs_v48_numbers.tsv` (headline numbers)
- `run\compare\family_crosswalk_v48_v49.tsv`
- `run\NUMBERS_v49.tsv`
- the galleries: `denovo_final_v49\<G>\gallery`, and `architecture_v49\architecture_summary_<G>_v2.png` / `.pdf`, `architecture_gallery_<G>.pdf`, `levels_gallery_<G>.pdf`

## 6. Known risks to check in the results (found by reading the code; none of them is a crash)
1. FIXED 2026-11-19 (family names). Definitions step 3b, `code\stable_names.py`, keeps the v4.8 name of every v4.9 family whose sequence is the same:
   - Matching: classes are matched array by array (same consensus at >= 90 % circular identity, or reduced to sub-units by step 03). A name is kept only when the two families are each other's best partner.
   - Merges get a new number when a second v4.8 family gives >= 25 % of the bp. Genuinely new families keep their own name, or get a number from 30001 when that name is a v4.8 name.
   - Simple repeats keep their content names.
   - n-mer note: when the v4.8 family was an n-mer of the v4.9 monomer, the note says so (e.g. `MacSat168: 3-mer of 214 bp`). It is in `families.tsv`, column `v48_name_note`.
   - Crosswalks: `denovo_final_v49\<G>\name_crosswalk.tsv` (per v4.9 family) and `name_crosswalk_v48.tsv` (where each v4.8 family went).
   - Hand decisions: they are looked up in the final names and, when a name is gone, mapped through the crosswalk into `run_inputs\hand_decisions_v49.tsv`. `run_chain_fresh.sh` uses that file when it exists (override: `SATCHAIN_HAND_DECISIONS`). Check its `mapping` column after defs3b.
   - Still check `family_map.tsv` and `known_pairs.tsv` of the comparison.
   - Tested on v4.8 data:
     - unchanged build: all 2792 / 2855 names kept, and the tables are byte-identical;
     - scrambled build (5 names swapped): all 5 names restored; reruns give the same result.
     - The path through reduced sub-units (`03_unit_reduction.tsv`) has not run on real data yet.
   - CHECK after defs3b: in v4.8, MacSat06 has a 216-bp representative and MacSat168 a 641-bp one (3 × 214). If v4.9 reduces MacSat168 to 214-bp sub-units, they may join MacSat06. Then MacSat168 is listed as "absorbed into MacSat06" (`name_crosswalk_v48.tsv`), and the MacSat06 hand decision (gene_array, a 5S gene + spacer) would also cover those runs.
     - `stable_names.py` writes `absorbed_v48_families` in `hand_decisions_v49.tsv` and prints a WARNING. Decide by hand before chain stage C.
2. FIXED 2026-11-19 (unit length of reduced arrays). New shared helper `F:\data\SatChain_classify\satchain\unit_reduction.py`. It is empty without `03_unit_reduction.tsv`, so the v4.8 code path runs unchanged.
   - `59_final_catalogue.py`: a run whose dominant class is a sub-unit class gets `unit_bp` = that class's consensus length (and `unit_class` from it). The catalogue gets the columns `unit_bp_02` (old value), `hor_n` (sub-units per parent unit), `hor_slots`, `hor_label`, `parent_class` and `parent_unit_bp`, only when reductions exist.
   - `56_path_hmm.py`: the gap rule of a reduced array uses its main sub-unit length.
   - `59h_family_metrics.py`, `53_array_segmentation.py` and `53b` take the unit from the catalogue (`unit_bp` of the runs), so they follow without a code change.
   - Proof that v4.8 is unchanged: original and patched 56 and 59 (pass 1, Gar) were run on the v4.8 tables into a scratch folder. Outputs and stdout are byte-identical. A synthetic and pilot-table test of the helper passed.
   - Remaining effect: `n_conf` counts sub-unit copies (n times more on reduced arrays). That is now consistent with `unit_bp`.
3. Higher-order units whose slot classes fall into different families look "not tandem" to `tiled_runs_flag.py`, because the tandem share counts the same family on adjacent copies. Expect "run of a higher-order unit" calls on them (this reading is correct).
4. Sub-units of 8-9 bp (e.g. Gar_SAT00063 C03s1-s5) pass the `length_bp >= 8` filter (`denovo_v3.py:75`, `denovo_graph.py:77`, `famtest.py:96`). They fall in the shortest chance stratum (8-29 bp), so their families are cut at the chance threshold. A synthetic check gave `simple()` = complex, stratum 8-29, `subunits()` = 1 (no crash).
5. Class names such as `C01s1` / `P02s3` are used only as opaque keys (array_id, monomer_class) in famnew, denovo_graph / v3 / final, letter_homogeneity, apply, 59*, 55a, 53 and tiled_runs_flag. `denovo_graph.py:64` takes `kind` = the first letter (C / P / K), which still works. No code parses the class number.
6. `03_subunit_slots.tsv` is not read by any downstream step yet: the n-mer slots are kept only as a table.

## 7. Files changed for v4.9 (all in V9\code; V8 untouched)
- `run_all_v49.sh` (new): the driver.
- `compare_v49_v48.py` (new): the v4.8 / v4.9 comparison.
- `run_definitions.sh`:
  - root = parent of `code\`;
  - default tag v49;
  - new step 0 (`support.tsv`);
  - "final" now means LENGTHFIRST=2 / ANCHOR=0 / SUBDEPTH=1;
  - `SATCHAIN_SUP` option.
- `run_chain_fresh.sh`:
  - root;
  - V8 / scan57 read-only variables;
  - E with `SATCHAIN_GENEARRAY_ELIGIBLE=0 --version v4.9`;
  - new stage T;
  - ideogram version.
- `run_after_chain.sh`: root; numbers with `SATCHAIN_TILEDFLAG=1` into `NUMBERS_v49.tsv`; compared with the v4.8 run of record.
- `run_architecture.sh`: root; `--defs` passed explicitly; `SATCHAIN_ARCH_GALLERIES=0` option.
- `wsl_famnew.sh`: root (WSL path); v4.5 library taken from `*.v45` when defs5 has already replaced the `04` file.
- `run_fresh_v48.sh`, `wsl_03.sh`: root only. They are not used in v4.9. In `run_fresh_v48.sh`, stages S and N refuse to run without `SATCHAIN_ALLOW_V48_03=1`.
- `compare_v47_v48.py`, `family_crosswalk_v47_v48.py`: option `SATCHAIN_COMPARE_LABELS` (default v47,v48 = output unchanged).
- `ideogram_share_v48.py`:
  - version from `SATCHAIN_VERSION` (default v4.9);
  - banner 2: "Largest satellite DNA region of each chromosome: the synteny-inferred interval ...";
  - right-hand label: "synteny-inferred interval a-b Mb";
  - "no synteny-inferred interval";
  - legend entry: "synteny-inferred interval (holds the largest satellite DNA region)";
  - title: "... satellite runs, synteny-inferred intervals, telomeres ...".
- `levels_gallery.py`:
  - page header: "largest satellite DNA region of this chromosome";
  - table column header: "cen" → "LR";
  - table key: "LR = largest satellite DNA region of the chromosome (in the synteny-inferred interval)".
- `loss_common.py`, `inspect_monomer_checks.py`, `inspect_array_checks.py`, `inspect_patterns_gallery.py`, `inspect_ledger.py`: root = parent of `code\` (these exploratory scripts wrote into V8).

Added 2026-11-19 (risks 1 and 2):
- `stable_names.py` (new, V9): definitions step 3b.
- `run_definitions.sh`: new step 3b, which is in the default steps; step 3 clears `prerename\` before rebuilding.
- `run_all_v49.sh`: new stage defs3b.
- `run_chain_fresh.sh`: HD = `run_inputs\hand_decisions_v49.tsv` when it exists.
- Shared code in `F:\data\SatChain_classify\satchain` (uncommitted; v4.8 outputs byte-identical):
  - `unit_reduction.py` (new);
  - `59_final_catalogue.py` (import; `RED = unit_reduction.load([P, N03])` after the argument block; sub-unit unit and the `hor_*` columns in `stats()` after the `domcls` line; `cols` + `unit_reduction.COLS` when reductions exist);
  - `56_path_hmm.py` (import; `RED` in `paths()`; period override of reduced arrays).

Not changed, because they are shared code:
- `plot_benchmarks.py:91`: banner "candidate centromeric arrays".
- `igv_tracks_v47.py:110`: track name "candidate centromere intervals" (not a figure), plus the "v4.7" track labels.

Change them in the repository if wanted.
