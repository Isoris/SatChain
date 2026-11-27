# SatChain v5.0: the fork as evidence layers (replaces the 100-bp lane split)

2026-11-26. Governing sources: author decision 2026-11-21 (handoff file `10_FROM_architecture_chat_2026-11-26.md`),
`SatChain_hierarchy_v2` (Downloads, `SatChain_hierarchy_v2_REDOWNLOAD.md`), research log 2026-11-20 (file 13, lines 32 and 114),
spec file 12 (cumulative architecture + MSSP). This file replaces `03_FORK_SPEC.md` where the two disagree.

## 1. What was wrong in the first v5.0 fork
- `fork_mode = "split"`: 100 bp decided the path; each copy was in exactly one lane; the satDNA path saw only units >= 100 bp.
- The E scan was seeded only from small-repeat segments, so short-motif tracts inside large arrays were never seeds.
- The compound scan read motifs up to 6 bp only; 10-99-bp compound units were listed, not tested.
The author's design: **the fork is non-exclusive, and 100 bp is a reporting column, not a path separator.**

Author, 2026-11-26: "100 bp we don't care, it should work on everything; we have 2 ways to make libraries, run in parallel: the E way
and the monomer way." So there is **no fork mode**. After step 03 the chain runs two library builders side by side on the same full input:
- **the monomer way**: step-03 copies of every class -> families -> the satDNA library;
- **the E way**: every short-motif tract and its interruptions, in every array of both sets -> E elements and compound modules -> the E library.
They meet again in the rejoin tables (section 5), which the architecture layer reads. A subset (for example units of 100 bp or more) is an
optional filtered copy of the final tables (`report_views`), never an upstream cut.

## 2. Rules
1. Every step-03 copy stays on the satDNA path (definitions, catalogue, architecture read ALL copies, as v4.9b).
2. The small-repeat / E path reads the same coordinates in parallel. One interval can carry several descriptions
   (primitive motif, E element, compound module, monomer); none replaces another.
3. A label is decided by sequence evidence, never by unit length. Size bin (micro / mini / >= 100 bp, both rule sets of `sizerule.py`)
   is a report column.
4. Segments are classified, not whole arrays. An array-level value is a summary of its segments.
5. Missing evidence is `untestable` or `not_scanned` with a reason. It is never written as zero or as absence.
6. Labels are descriptive. No evolutionary mechanism, no HOR inference at this stage (HOR stays its own later, optional stage).
7. MSSP (mp01-mp07) stays characterisation: its local-recurrence call fired on 0 of 240 planted arrays. It does not decide a label
   until recalibrated (file 12 section 5).

## 3. Evidence label (one per class and per segment; fields below are independent columns)
| label | condition |
|---|---|
| `motif_tract` | periodicity explained by a primitive motif: minimal period <= micro motif max (6 legacy / 9 design), or test R3 within delta. Any unit length. |
| `compound_module` | unit = (motif)n + a non-periodic E part, with module support (module test). Module period recorded, never used as a monomer. |
| `monomer_satellite` | R3 not explained AND R2 periodic AND R4 support AND R1 distinct. Any unit length from 10 bp. |
| `unresolved` | everything else, with the failing test(s) named (`label_reason`). |

Tests (calibrated in lane `gdefs_gate_redesign_2026-11-23`, `gr2_seed_evidence.py`; module test in `epm_modules.py`):
- **R3 motif-explained**: lag identity at the unit length (max of L-1, L, L+1) minus the best lag identity at 1..micro motif max bp.
  `<= delta` = explained. delta = 99th percentile over NEG-microsat synthetic stretches, recomputed in every run with a fixed seed
  (v4.9 value 0.0041 for motifs 1-6 bp; it must be recomputed for 1-9 bp under `design`).
- **R2 periodic**: lag identity at the unit length above the maximum of 50 base shuffles of the same stretch.
- **R4 support**: >= 8 copies at >= 80 % identity, and a stretch >= 300 bp with >= 5 copies.
- **R1 distinct**: the unit is not a 2-6x multiple of a shorter period that explains the stretch equally well (lag at L/k), and is
  not the same unit as a class already labelled at a shorter length in the same array. A failing R1 gives `unresolved` with
  `decision_status = ambiguous_keep_parent` or `supported_monomer_reduction` (hierarchy v2); the fork never rewrites step 03.
- **Module test**: positions of the E part in the stretch against NEG-uniform and NEG-phase (BH q <= 0.05) and >= 95 % robust to
  +-2-bp shifts (`epm_modules.test_unit`).
Controls written with every run: NEG-shuffled, NEG-microsat, POS-synthetic; and on real data POS- = classes of the MacSat03 / GarSat04
families of the baseline (expected `monomer_satellite`), NEG- = classes of baseline Micro / LowC families (expected `motif_tract` or
`compound_module`), read from the baseline class table when the genome has one.

Extra descriptive columns (characterisation, not part of the label): lag spectrum at 1..9 bp, at L/2..L/6, at 2L; best period of the
stretch; dinucleotide entropy; copies / arrays / chromosomes of the class; hierarchy-v2 segment label
(`simple_LowC, interrupted_LowC, compound_LowC, complex_monomer, mixed, unresolved`) and `decision_status`.

## 4. Tables (all under `<run>/fork/<G>/`)
| file | writer | rows |
|---|---|---|
| `route_segments.tsv`, `route_classes.tsv` | `fork_route.py` (kept) | size bins under both rule sets: report columns only |
| `evidence_classes.tsv` | `fork_evidence.py` | one per (set, array_id, monomer_class): tests, label, reason |
| `evidence_segments.tsv` | `fork_evidence.py` | one per stretch of consecutive copies of one class: own test when testable, else the class label with `label_source = class` |
| `evidence_controls.tsv`, `evidence_summary.tsv` | `fork_evidence.py` | synthetic controls, delta, counts per label |
| `evidence_validation.tsv` | `fork_evidence.py` | POS- / NEG- real classes: expected against observed label |
| `evidence_disagreement.tsv` | `fork_evidence.py` | label against size bin under `legacy_v49` and under `design`: classes, copies, bp per cell; and the classes that the old split moved off the satDNA path |
| `e_seeds.tsv` | `e_seed_tracts.py` | every short-motif tract: `seed_source` = `motif_tract_segment`, `block_03c`, `tract_in_array` (sequence scan inside every step-02 interval of both sets, padded), `compound_unit` |
| `seeds_not_scanned.tsv` | E scan | every seed not scanned, with the reason |

Key columns shared by every table: `genome, set, array_id, monomer_class, chrom, start0, end` (0-based, half-open).

## 5. The two libraries and the rejoin
- **satDNA library**: the family library of the definitions (all families), with `evidence_label`, `size_bin_legacy_v49`,
  `size_bin_design`, `n_classes_by_label` added as columns. Reports filter on the label; the library is not cut.
- **E library** (`<run>/epath/library/`): primitive motifs, E elements (reference sequence, copies, status from the calibrated
  catalogue), compound modules (motif, E, module period, test result). FASTA + TSV + manifest with md5.
- **Rejoin** (`<run>/rejoin/`): `feature_layers_<G>.tsv`, one row per feature occurrence in genome coordinates with
  `layer` in `monomer_run, class_segment, motif_tract, E_element, compound_block, compound_module, interruption, gap`, the id in its
  library, and the evidence label. Overlapping rows are expected (non-exclusive). `interval_labels_<G>.tsv` gives, per interval,
  every layer present. `library_manifest.tsv` names both libraries with versions and md5.
- The architecture layer and the locus table (`locus_table.py`) read the rejoin tables; architecture classes P/C/V/I/S/R/G and
  their thresholds are not changed; the E layers arrive as new columns / tables with documented join keys (file 12 section 4).

## 6. Must-pass cases (hierarchy v2; checked by `tests/run_claims.py`)
Mac_SAT01280 (675 -> ~225), Gar_SAT01022 (639 -> ~213), Mac_SAT01422 / MacSat168 (641 -> ~214): R1 reports the submultiple, status
`supported_monomer_reduction` or `ambiguous_keep_parent`, copies untouched. Mac_SAT01513: AC tracts = `motif_tract`, the 21-40-bp
(AC)n-E classes = `compound_module` (or `unresolved` with the module test result), never `monomer_satellite` by length.
MacSat03 / GarSat04 classes = `monomer_satellite`, unchanged copies.

## 7. Gates
`gfork`: every copy and class has one size-bin row and one evidence row; no copy leaves the satDNA path (copies in the path tables =
copies of step 03); every `unresolved` has a reason; controls inside their limits (NEG- pass rate, POS- recovery) or the gate stops.
`gseeds`: every `motif_tract` segment and every tract inside an array is in `e_seeds.tsv` or in `seeds_not_scanned.tsv` with a reason.
`grejoin`: feature rows = rows of their sources; both library md5 match the manifest.
