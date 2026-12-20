# SatChain v5.0

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24596470.svg)](https://doi.org/10.5281/zenodo.24596470)

Built 2026-11-25 from the handoff `satchain_v5.0_handoff_2026-11-25`. v5.0.0 was run on the deposited fClaHyb v1.0.2 haplotypes (Gar, Mac)
in the final run of 3 Dec 2026 (configuration L); this release, 5.0.1, adds the fixes made during and after that run (`CHANGES.md`).
Satellite DNA discovery and architecture, genome to tables, as one code tree and one execution DAG. Unpublished research data.

> In this git repository: v4.7-v4.9 are in the history (tags `v4.7`, `v4.9`). The internal review records (`review/`), the open
> decisions (`OPEN_DECISIONS*`) and the small inputs of record (`inputs/`) are kept outside git; the inputs go to Zenodo.
> Run of record: v5.0.0 on the fClaHyb v1.0.2 haplotypes, configuration L, run of 3 Dec 2026.
> Incomplete layers of that run (`release/RELEASE_LAYERS.tsv` of the run, as of 7 Dec 2026): recurrence phase A is partial (4257 pairs and
> 648 planted pairs not finished at the wall-time budget; they are unresolved or not tested, never negative); recurrence phases B and C
> and the cross-species TE link were not run; the cross-species profile pairs and the non-B DNA scan failed.

## Method overview

![SatChain method, level 1](docs/figures/method_diagram/method_diagram_level1.png)

PDF: [level 1](docs/figures/method_diagram/method_diagram_level1.pdf)

Level 1: detection and monomer recovery, the two library builders (monomer way and E way), one coordinate map of feature layers,
and the analyses read from it; every step validated with planted POS- / NEG- controls. Caption: `docs/figures/method_diagram/method_diagram_caption.md`
(vector versions: `.pdf`, `.svg`).

<details><summary>Level 2: method details and the control behind each step (two pages)</summary>

![SatChain method, level 2a: rows 1-2](docs/figures/method_diagram/method_diagram_level2a.png)

PDF: [level 2a](docs/figures/method_diagram/method_diagram_level2a.pdf)

![SatChain method, level 2b: rows 3-4 and validation](docs/figures/method_diagram/method_diagram_level2b.png)

PDF: [level 2b](docs/figures/method_diagram/method_diagram_level2b.pdf)

</details>

## Read in this order

| file | what it is |
|---|---|
| `OPEN_DECISIONS.md` | START HERE: the state on 2026-11-26 (section 0: the fork, who checked what, what has and has not run), the decisions, what could not be resolved |
| `tests/CLAIMS_RESULTS.tsv` | every claim of these documents as a test with its result (`python tests/run_claims.py --run <tree>`) |
| `review/INDEPENDENT_wiring_read.md`, `review/INDEPENDENT_patch_review.md` | two independent reads (code and DAG only): wiring; patch diffs and new code |
| `review/DIFFS_edited_scripts.patch` | every edit of a copied script, as one diff bundle (`tools/verify_tree.py`) |
| `docs/DAG.html` (or `DAG.svg`, `DAG.mmd`, `DAG.tsv`) | the execution DAG, generated from the same data the driver reads |
| `STEP_REGISTER_v5.md` | every line of the old step register, ticked: wired, optional, decision, external, retired |
| `CHANGES.md` | for every file: where it came from, md5, what changed |
| `docs/SCRIPT_REGISTER.tsv` | all code files with their state and the stage that calls them |
| `docs/ADD_A_GENOME.md` | how a new species enters (config only) |
| `docs/SPEC_ambiguity_ablation_v5.0.md` | the ambiguity rule at every level, the evidence state of I and S, the ablation test |
| `review/*_REPORT.md` | the code review of 2026-11-25: six reports, findings with file and line |

## Layout

| path | role |
|---|---|
| `code/` | all code of the chain, one copy per script, each from its latest real version; no call into an older tree |
| `code/satchain_v5.py` | the one driver |
| `dag/stages.toml` | the DAG as data: stage, scope (per genome / joint / pair), inputs, outputs, commands, state |
| `config/genomes.toml` | the genomes (Gar, Mac ready; *C. fuscus*, *Ch. apus* declared, `use = false`) and every genome path; the gate baselines |
| `config/settings.toml` | run root, shared inputs, switches (size rule, definitions settings, cross-species thresholds) |
| `inputs/` | small inputs of record with md5 (02 tables, 36 intervals, v4.5 library, seed units, step-56 parameters) |
| `tools/` | how the tree was made: `assemble_v5.py`, `patch_*.py` (every edit), `build_register.py`, `scan_literals.py` |
| `tests/` | unit tests of the new modules |
| `retired/` | retired v4.5 scripts, unchanged, in one zip |

A run writes to the **run root** (`settings.toml`, default `D:/satchain_v5.0_run_2026-11`), never into this tree.

## Commands (Git Bash or PowerShell; no WSL except the stages marked `wsl`)

```text
python -B -P -X utf8 code/satchain_v5.py list                     every stage and its state
python -B -P -X utf8 code/satchain_v5.py check-config             genomes, missing files per genome
python -B -P -X utf8 code/satchain_v5.py dry-run                  per genome: every input exists or is produced upstream
python -B -P -X utf8 code/satchain_v5.py dry-run --genome Cap -v  what a new genome lacks, with the commands
python -B -P -X utf8 code/satchain_v5.py run                      every wired stage, in order; resumable; stops at a failed gate
python -B -P -X utf8 code/satchain_v5.py run A_runs gA            only these stages
python -B -P -X utf8 code/satchain_v5.py run --jobs 2             the genomes of one stage side by side (python stages)
python -B -P -X utf8 code/satchain_v5.py dag                      regenerate docs/DAG.*
python -B -P -X utf8 code/results_folder.py --run RUN [--mask soft]  the final files in one folder, with a guide
python -B -P -X utf8 code/timing_report.py --run RUN              time per step and per script
python -B -P -X utf8 tools/pin_scripts.py verify                  is every script the pinned one?
python -B -P -X utf8 tools/speed_scan.py --run RUN --out DIR      slow patterns in all scripts
```

**Results.** The last step of a run writes `<run>/RESULTS/`. Open its `README.md` first: it shows the main numbers and says which file answers which question (summary, GFF3, RepeatMasker `.out`, libraries,
tables), laid out like an EDTA output. `--mask soft` also writes the genome with satellite DNA in lower case.

**Time, CPU and memory.** Every command is measured: `<run>/logs/receipts/RUN_RECEIPT_*_scripts.tsv` has clock time, CPU time, cores used, peak memory and the sha256 of the script, for each script of each
step. `--profile-functions` adds the time of every function (slower; for tests). `--no-profile` turns the measurement off.

**Script pins.** `docs/SCRIPT_PINS.tsv` holds the sha256 of every script. Each run compares the tree with it and writes the result in the receipt; `--require-pins` refuses a run when a script differs.
After a tested change: `tools/pin_scripts.py write`, and commit both.

Stages that run in WSL (`up01_trf`, `s03_sat`, `s03_new`) stop and print their command unless `--wsl-go` is given: that is the
author's go. A finished stage is skipped; if its scripts, commands, switches or inputs changed since, the driver stops and says so.

## The order, resolved from what each script reads and writes

```text
genome, annotation, detector
  |
candidate arrays      01 > 02 (main set)   57 > 58 > 58b > 58c (new set)      [Gar, Mac: tables of record, pinned]
  |
STEP 03 (frozen)      copies, class consensuses, 03c         gate g03, g03all     -> s03_pristine/ (never rewritten)
  |
  +---- FORK: not exclusive, no mode, unit length decides nothing ----------+     gates gfork, gsplit
  |  size bins + evidence labels = columns; every copy stays on the left    |
  |  MONOMER WAY (all copies)                            E WAY (all tracts of all arrays)
  |  definitions: support > families > gap cut >         exact tracts + seeds > compound scan >   gate gseeds
  |    family / subfamily / letter > names > apply         guided, sweep, calibration > catalogue
  |    gate gdefs > satDNA LIBRARY (labelled)              > E LIBRARY
  |  + letter-level monomer graph (copies + letters only)           |
  |  + CROSS-SPECIES: export > joint library (incremental) > gate gxsp
  |                                                                 |
  |  runs (56) > catalogue pass 1 > unit content > pass 2 >         |
  |    TE layer > names, interruptions > sequence clusters          |
  |    > runs of record, tiled flag     gates gA, gcat              |
  |  segments and topology (53, 53b) > metrics, library,     element hosts by coordinate >
  |    benchmarks, pair check           gate gprod            module and period tests
  |  architecture tables and axes                                   |
  +---- REJOIN: both libraries + feature layers by coordinate (gate grejoin) > architecture join > locus table > optional views
  numbers, comparison with v4.8 and v4.9                      gate gfinal
```

Monomer analyses are placed by what they read: copies only (the fork, the detector, the compound scan) run after step 03; copies and
letters (the monomer transition graph, the cross-species library) after the definitions; runs and transitions after the catalogue;
loci after the architecture. The four-level hierarchy of the slides presents results; it is not this order.

## Elements and modules: three optional tests (2026-12-18)

Never part of the default chain; run them on an overlay, the run of record stays read only:

```
python -B -P -X utf8 code/n_series/run_overlay.py --run RUN --overlay OUT --genomes-toml config/genomes_v102.toml --stages n00_inventory n10 n11 n12 --set n_species_paf=A_vs_B.paf [--plan]
```

- **n10, copied spacing**: finds a stretch that returns inside an array from the distances between the elements alone, up- or downstream;
  the element sequences are the independent check. Arrays with both strands are counted, not tested.
- **n11, modules across chromosomes**: the same ordered series on two chromosomes, against the same steps in another order inside each block.
  For a module read the rows with three or more different elements: two elements in turn (A B A B) can arise on each chromosome alone.
- **n12, modules between species**: what corresponding loci share at growing scales, from one element to three in order, against loci on
  other chromosomes with the same host repeat. Needs an alignment of the two genomes.

Tests with planted truth: `tests/test_n10_n12.py`.

## Array context: genes, major arrays, corresponding positions (2026-12-20)

Three optional stages of the architecture layer (never in the default chain), one script `code/array_context.py`. Through the driver:

```
python -B -P -X utf8 code/satchain_v5.py run arch_major_arrays arch_genes_near_arrays arch_array_correspondence --with arch_major_arrays arch_genes_near_arrays arch_array_correspondence --run-root RUN --genomes-toml config/genomes_v102.toml
```

or by hand, on any output folder (the run stays read only):

```
python -B -X utf8 code/array_context.py major --loci RUN/architecture_v50/loci.tsv --catalogue A=RUN/run/cat59/59_catalogue_A.tsv B=RUN/run/cat59/59_catalogue_B.tsv --fai A=A.fa.fai B=B.fa.fai [--clusters A=A_clusters.bed B=B_clusters.bed] --out-dir OUT
python -B -X utf8 code/array_context.py genes --loci RUN/architecture_v50/loci.tsv --major OUT/major_arrays.tsv --gff A=A.gff3 B=B.gff3 --flank 200000 --out-dir OUT
python -B -X utf8 code/array_context.py correspond --major OUT/major_arrays.tsv --loci RUN/architecture_v50/loci.tsv --fasta A=A.fa B=B.fa --catalogue A=... B=... --gff A=A.gff3 B=B.gff3 [--pairs chroms.tsv] [--orthologs genes.tsv] --out-dir OUT
```

- **major** (`major_arrays.tsv`, `major_arrays_trace.tsv`): per chromosome, the main cluster = runs with a period of 200-240 bp merged within 500 kb holding
  >= 20 kb (settings `major_period_min`, `major_period_max`, `major_merge_bp`, `major_min_bp`; or given clusters, genome key `major_clusters`); the major array =
  the array with the most satellite sequence inside it. A cluster of RNA-gene array runs only (5S rDNA, tRNA) gives no major array: status `rna_gene_array_cluster`.
- **genes** (`genes_within_200kb_all_loci.tsv`, `summary_all_loci.tsv`, and the same for the major arrays): every gene inside or within the flank of an array,
  side, overlap, distance; per array the counts within 50 / 100 / 200 kb and the nearest gene on each side. Joins by coordinates; gene names are only copied.
- **correspond** (`array_correspondence.tsv`, `array_correspondence_pairs.tsv`): the 200-kb flanks of each major array placed on the corresponding chromosome
  of the other genome by colinear 20-mers that occur once in the flank, else by single-copy flank genes joined by gene id (Dbxref GeneID of the lift-over, or an
  ortholog table), never by name. Position H (the major array of that chromosome is there), O (another array: >= 20 kb of satellite runs), N (less),
  U (not placed), X (no corresponding chromosome). Reciprocal pair = two major arrays that are H of each other. Corresponding chromosomes from a table
  (`chrom`, `corresponding_chrom`; setting `ac_corresponding_chromosomes`) or derived from shared single-copy gene ids. With one genome the step is skipped and says so.

First lines (run of record, clusters from the annotation BED):

```
major_arrays.tsv
haplotype  chrom       array_id      array_start0  array_end  array_kb  array_family  array_main_family_in_cluster  architecture_class  cluster_start0  cluster_end  cluster_kb  array_satellite_bp_in_cluster  satellite_share_of_cluster  n_satellite_arrays_in_cluster
Gar        C_gar_LG01  Gar_SAT00053  29709247      30629801   921       GarSat04      GarSat04                      C                   29710543        30629463     918.9       913793                         0.994                       1
major_arrays_trace.tsv (chromosome without a major array)
Gar        C_gar_LG04  ...  rna_gene_array_cluster  bed  1  21610447  22000152  389.7  ...  gene_array:5S_rRNA  ...  the cluster holds no satellite run; its runs are gene_array:5S_rRNA
genes_within_200kb_all_loci.tsv
haplotype  locus_id      chrom       array_start0  array_end  family     architecture_class  gene_id            transcript_id       gene_name     gene_biotype    gene_description            gene_start0  gene_end  strand  side  overlap  distance_bp
Gar        Gar_SAT00019  C_gar_LG01  4404772       4534338    GarSat277  G                   gene-LOC128527163  rna-XM_053499491.1  LOC128527163  protein_coding  C-C motif chemokine 3-like  4290887      4291985   +       left           112787
summary_all_loci.tsv
haplotype  locus_id      chrom       array_start0  array_end  family     architecture_class  genes_inside  genes_within_50kb  genes_within_100kb  genes_within_200kb  nearest_left_gene_id  nearest_left_gene_name  nearest_left_distance_bp  nearest_right_gene_id  nearest_right_gene_name  nearest_right_distance_bp
Gar        Gar_SAT00042  C_gar_LG01  20547129      20606301   GarSat4249 G                   112           124                133                 140                 gene-trnak-cuu-161    trnak-cuu               241                       gene-trnan-guu-159     trnan-guu                13301
array_correspondence.tsv (columns 1-20 of 24)
haplotype  chrom       array_id      array_start0  array_end  array_kb  array_family  architecture_class  corresponding_genome  corresponding_chrom  corresponding_major_array  placement_method  left_flank_placement  right_flank_placement                         placement_note               window_start0  window_end  position_configuration  satellite_kb_in_window  top_family_in_window
Mac        C_mac_LG07  Mac_SAT00530  13990988      14283460   292       MacSat03      P                   Gar                   C_gar_LG10           Gar_SAT00658               20-mers           not placed            19657663-19895828 - share 0.032 of 38650 words  only the right flank placed  19557663       19995828    H                       69.3                    GarSat03
Mac        C_mac_LG04  Mac_SAT00318  27720921      28092463   372       MacSat03      P                   Gar                   C_gar_LG08           Gar_SAT00533               flank genes       genes GeneID:128518882,...  genes GeneID:128529499,...         wide: the genes of the two flanks are not adjacent there  28281085  33317450  H  687.9  GarSat03
array_correspondence_pairs.tsv
haplotype_1  array_id_1    chrom_1     haplotype_2  array_id_2    chrom_2     chroms_correspond_both_ways  position_configuration_1  position_configuration_2  reciprocal_pair  same_family  same_architecture_class
Gar          Gar_SAT00658  C_gar_LG10  Mac          Mac_SAT00530  C_mac_LG07  yes                          H                         H                         yes              no           yes
```

Every column with its meaning and unit: `docs/ARRAY_CONTEXT_COLUMNS.tsv`. Tests with planted truth: `tests/test_array_context.py`.

## What changed against v4.9b, in short

- **One driver, DAG as data**, genomes and paths from one configuration; dry-run per genome.
- **The fork** after step 03 is NOT a split (corrected 2026-11-26; `docs/SPEC_fork_evidence_layers_v5.0.md`). There is no fork mode
  and no 100-bp cut: every copy stays on the satDNA path (`fork_split.py`; gate `gsplit` compares by md5). `fork_route.py` gives size
  bins and `fork_evidence.py` gives evidence labels (motif_tract / compound_module / monomer_satellite / unresolved) as columns only.
- **Two library builders in parallel**: the monomer way (definitions -> satDNA library, `satlib_labels.py`) and the E way
  (`e_seed_tracts.py` -> `e_compound_scan.py` -> `e_library.py`), which reads every exact (motif)n tract of every array, also inside
  large arrays, and needs no definition stage. **Rejoin** (`rejoin_layers.py`): both libraries and one coordinate table of feature
  layers, overlap kept; read by the locus table (`locus_table.py`) and the architecture join (`arch_layers.py`). Optional filtered
  copies of the final tables: `report_views.py`. Numbers and limits: `OPEN_DECISIONS.md` section 0. The family numbers further down
  that come from the removed split (459 / 499 families, the cross-species counts on them) are superseded.
- **The cross-species step** (`xsp_library.py`): incremental joint library, typed edges, global ids by a founder rule (no chaining),
  ambiguous links and bridges kept, threshold sweep. Run on the test tree (satellite-lane
  definitions, both genomes, after the review fixes of 2026-11-26): of 499 Mac families 49 join a Gar family, 1 is ambiguous and 449
  are new.
- **The merge**: one locus table by coordinates (`locus_table.py`).
- **Step-03 tables are never rewritten**: kept untouched in `s03_pristine/`; family names go into working copies and into their own
  table `class_assignments.tsv`.
- **Defects fixed** (each in `CHANGES.md`): gap-split runs had 0 copies in steps 53 / 53b (646 Gar and 2,626 Mac runs in v4.9); the
  Gar gap file; the benchmark figures ran before the table they read; the higher-order-unit axis of the architecture was silently
  empty (missing producer); a table-key mismatch in 59g; a silent fall-back to a test span in the E calibration; a gate check that
  could not fail.
- **Gates**: same checks and thresholds, baselines as data; three new gates (`gfork`, `gxsp`, 0-copy runs in `gprod`).
