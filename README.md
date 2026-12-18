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
