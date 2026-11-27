# SPEC: ambiguity rule, evidence state of I / S, structural ablation (SatChain v5.0)

Date 2026-11-25. Status: PROPOSAL for the author. All stages are report-only and optional (off by default): they read finished
tables and write new tables; no definition, class or name is changed. Every threshold below is a named parameter with a default
and is a proposal. Code: `code/amb_rule.py`, `amb_subfamily.py`, `amb_levels.py`, `abl_evidence_state.py`, `abl_ablation.py`.
DAG: the six stages `amb_selftest`, `amb_subfamily`, `amb_levels`, `amb_clusters`, `abl_evidence_state`, `abl_ablation` of `dag/stages.toml` (optional). Wiring tests: `D:\satchain_v5.0_tests_2026-11-25\ambiguity_ablation\`.

## A. The ambiguity rule (stated once, used at every level)

**Inputs.** (1) Candidate partitions of one object, ordered from broad to fine (for example k = 2..12, or the partitions at three
cut heights). (2) The primary score of each candidate (the quantity the production rule uses: silhouette, stretch width, margin).
(3) The candidate chosen by the production rule. (4) Optional: the choice of the production rule in independent resamples.

**Step 1, detect.** The object is AMBIGUOUS when two or more candidates have a primary score within `TOL_EQ` of the best one, or
when the production rule picks its modal candidate in fewer than `SEL_MIN` of the resamples. Two failure modes are kept apart:

| failure mode | meaning | test |
|---|---|---|
| `poor_separation` | low, similar scores: the groups are not well separated at any candidate | best primary score < `SEP_MIN` |
| `unstable_selection` | high scores for several candidates, or a choice that moves with the sample | ambiguous and best score >= `SEP_MIN` |

The column `selection_changes_with_sample` is reported next to the failure mode, because a family can show both (low scores and a
moving choice). A positive score alone is never taken as proof of a group.

**Step 2, test against a second, independent source of evidence.** Each candidate is tested, from broad to fine, as a refinement
of the last accepted partition. The tests use evidence that the primary score did not use:

| test | what is asked | result |
|---|---|---|
| resampling | do independent half-samples of the copies give the same groups (adjusted Rand index, ARI)? | support when median ARI >= `STAB_MIN` |
| length / indel events | is there an event fixed between every pair of new sister groups? One event = ONE character, whatever its length (a 30-bp indel is one event, never 30 differences); events used to build the partition are excluded | support / no_support |
| linked substitutions | positions divided in two halves: groups built on one half must show a fixed position on the other half (both directions) | support / no_support / not_computable (< 6 positions) |
| arrays | does every new group hold >= `MIN_IN_UNIT` copies in >= `ARR_MIN` arrays (it recurs outside one local array)? | support / no_support / not_computable (one array) |
| unit phase (veto) | are two groups one sequence read k sub-units later? | against / no_conflict / not_applicable |
| nesting (veto) | do the groups cut across the lower-level units (monomer classes)? | against when purity < `PURITY_MIN` |

Fixed = carried by >= `FIX` of one group and <= 1 - `FIX` of the other. Groups below `MINOR` of the copies or `MIN_GROUP` copies
are minor groups: not tested, not counted.

**Step 3, promote.** A finer partition is accepted only when no veto test is `against`, every REQUIRED test is `support`, and at
least `N_EVID_MIN` of the other tests are `support`.

**Step 4, keep broad.** Otherwise the broader partition stays and the finer candidates are listed as unresolved (`unresolved_k`).
"Not accepted" means that no second evidence was found for the finer groups; it does not show that the groups are absent.

**Starting partition.** Under `poor_separation`: the unsplit object. Under `unstable_selection`: the broadest candidate, kept on
its primary score when the required test (resampling) supports it and no veto test is against it; otherwise the unsplit object,
and the candidates are tested from there. When the production outcome is the unsplit object (its own later checks
rejected the split), the rule also starts from the unsplit object, so nothing finer than the production outcome is accepted without
second evidence. The rule is never "smallest k on a plateau" and never "largest k".

**Decision values.** `resolved_primary` (not ambiguous: the production choice stands) / `resolved_second_evidence` (at least one
refinement accepted) / `unresolved_kept_broad` (no refinement accepted; fine structure reported as unresolved).

**Controls.** NEG-: shuffled or random labels (expected: ARI near 0, no fixed character, unsplit kept). POS-: synthetic partitions
with a known answer (planted groups with fixed characters in every array; expected: the planted k is returned, every test
supports). `amb_rule.py` run alone executes 10 such checks; each gallery page of `amb_subfamily.py` shows both controls.

| parameter | default | meaning |
|---|---|---|
| `TOL_EQ` | 0.05 | scores this close to the best are nearly equivalent (production `KTOL` is 0.02) |
| `SEP_MIN` | 0.50 | best score below this = poor separation (the "clear" limit of `denovo_final.py`) |
| `SEL_MIN` | 0.80 | minimum share of resamples in which the production rule picks its modal candidate |
| `CAND_MIN_SHARE` | 0.10 | a candidate picked in this share of the resamples is tested as well |
| `STAB_MIN` | 0.80 | minimum median ARI between independent half-samples |
| `FIX` | 0.80 | fixed difference (same value as `lengthfirst_utils.FIX`) |
| `MINOR`, `MIN_GROUP` | 0.02, 8 | minor group (share of copies, number of copies) |
| `ARR_MIN`, `MIN_IN_UNIT` | 2, 5 | arrays in which a group must be present, copies per array |
| `N_EVID_MIN` | 2 | supporting tests needed besides the required ones |
| `PURITY_MIN` | 0.80 | nesting veto (same value as `MINPUR`) |
| `NEG_N` | 200 | label shuffles of the NEG- control |
| `N_SPLITS` | 10 | half-sample divisions per family (20 half-samples); seed = md5 of the family name |

## A2. The rule at each level

| level | cut today (file:line) | candidate partitions | primary score | second evidence | status in v5.0 |
|---|---|---|---|---|---|
| family, 75 % cut | `denovo_v3.py:28` (BASE), `:121` (cut) | the family alone / joined with its second family | identity margin of each class to the two representatives (`flexible`, `denovo_v3.py:16`) | copies of both families: linked positions, events, arrays | `amb_levels.py`: FLAG only (share of confident bp in flexible classes >= `FLEX_MIN`); tests specified, they need the copies of both families |
| family, gap cut | `family_gap_cut.py:21` (75 / 88 / 3 points), `:50-51` | the flat stretches of the family tree (whole / split at each stretch) | stretch width | arrays per piece (computed); jackknife over classes and copy-level characters (specified) | `amb_levels.py --gapcut`: computed; one test only, so the rule cannot promote (`evidence_complete = no`) |
| subfamily, k | `denovo_final.py:53` (KTOL, MINSIL), `:206-213` (k = 2..12, finest within 0.02), `:280-306` (one shared random generator) | the trees cut at k = 2..12 | silhouette | all six tests of the table above | `amb_subfamily.py`: COMPUTED in full |
| letter, 90 % | `denovo_final.py:337-338` (`denovo_v3.py:133-134`) | partitions at cut - `LET_BAND`, cut, cut + `LET_BAND` | distance of the cut to the nearest join; widest join-free stretch | length events of the sampled copies; arrays | `amb_levels.py`: computed; complete only for families with sampled copies |
| sequence clusters, K | `55c_cluster_kmer.py:100-109` | K = 2..8 | mean silhouette | resampling is already in `55_K_choice.tsv` (ARI between restart seeds, across k); cluster-level characters (specified) | `amb_levels.py --k55`: computed; one test only |
| architecture class | `array_architecture.py:67` (BORDER), `:525` (margin); `array_axes.py:54` (AMBIG) | the class and its runner-up | class margin; share of threshold settings keeping the class | unit recurrence beyond its null, boundary stability | `abl_evidence_state.py` (part B) |
| cross-species link | `xsp_library.py:48` (ambig_margin), `:230-235`, `:258-262` | the best and second-best partner family | identity difference | copy support, synteny of the arrays | already kept as `ambiguous` by `xsp_library.py`; no cross-species run exists yet: SPECIFIED only |

Failure modes at the levels without a silhouette: letter: `poor_separation` when no join-free stretch >= `LET_GAP_MIN` lies within
`LET_WIN` points of the cut (identities form a continuum), else `unstable_selection`. Gap cut: `poor_separation` when the widest
stretch is < 3 points, else `unstable_selection` (two stretches of nearly the same width). 75 % cut: `poor_separation`.

| parameter | default | meaning |
|---|---|---|
| `LET_BAND` | 2.0 points | a join this close to the letter cut makes the letter count depend on the cut |
| `LET_WIN`, `LET_GAP_MIN` | 5.0, 3.0 points | window around the cut; smallest join-free stretch that counts as a flat stretch |
| `GAP_TOL` | 1.0 point | two stretch widths (or a width and the 3-point limit) this close are nearly equivalent |
| `FLEX_MIN` | 0.10 | share of the confident bp of a family in flexible classes |

How `amb_subfamily.py` rebuilds the partitions: it imports `denovo_final.project`, `denovo_final.diag` and
`lengthfirst_utils.prepare_restricted / subunits / phase_pair`. The clustering lines are a nested function of
`denovo_final.subfam` and cannot be imported; they are repeated in `amb_subfamily.tree()` and checked: the rebuilt curve must equal
the `silhouette_by_k` column (column `curve_max_abs_difference`).

## B. I and S are descriptive categories, not validated classes

P (composite, regular units) and C (continuous) are defined by a positive property. I (interrupted; I.irr = no recurrent
spacer, I.rs = recurrent spacer with uneven blocks) and S (scattered) are defined by what the locus does not show, so they can
also hold loci that the detector did not organise. `abl_evidence_state.py` writes, per locus: class, class margin, nearest
boundary, runner-up class in the threshold sweep, sweep stability, axis gaps, unit-recurrence evidence, largest gap between runs,
number of pieces at 5 / 10 / 20 / 50 kb regrouping (computed from the run coordinates: the tables hold no regrouping sweep), and:

| state | rule |
|---|---|
| `supported` | P: margin >= `MARGIN_MIN`, sweep stability >= `SWEEP_MIN`, and unit recurrence beyond its own null (grammar z <= -`Z_MIN`, or core conservation - null >= `CORE_DELTA`, or unit-period z >= `Z_MIN`). C, V, R, G: margin and sweep stability above the limits, no ambiguous axis |
| `descriptive_pending` | I and S by default: "descriptive category, pending recurrence and boundary analyses". Also P with a stable class but no recurrence beyond the null |
| `unresolved` | margin < `MARGIN_MIN`, or sweep stability < `SWEEP_MIN`, or an ambiguous axis |

Wording rule for tables and figures: "irregular" = unit lengths outside the tolerance (a measured property), never "random";
"scattered" = low run density, never "unrelated runs". I and S can leave `descriptive_pending` only through new analyses
(recurrence of the same arrangement in other loci or in the other haplotype; boundaries stable under regrouping): not in v5.0.

Parameters: `MARGIN_MIN` 0.05 (= BORDER), `SWEEP_MIN` 0.90, `Z_MIN` 2.0, `CORE_DELTA` 0.10, `REGROUP_BP` 20 kb, sweep 5 / 10 / 20 / 50 kb.

## C. Structural ablation (leave one component out)

Component f = one feature (kind + name, strand ignored) with >= `MIN_OCC` occurrences in a locus. The feature string of a locus is
built with the production functions (`feature_association_graph.tokens / orient`, level fine). Unit = tokens from one run of the
dominant family (anchor) to the next. Two separate experiments:

**Experiment 1: f hidden from the analysis (sequence unchanged).** The tokens of f are hidden in every locus; the two neighbours
of a hidden token are not treated as neighbours. Asks whether the architectural description depends on f.

**Experiment 2: simulated deletion of f (in silico).** The intervals of f are removed from the coordinates. Every new junction
A-C is listed as SIMULATED and is never counted as an observed association; the table says whether the same junction is observed
elsewhere in the genome. Fingerprint measures after deletion equal those of experiment 1 by construction (not repeated).

| measure S | experiment | definition |
|---|---|---|
| order conservation (selected measurement) | 1 | mean similarity of the unit strings to the modal unit string |
| unit recurrence | 1 | share of units equal to the modal string |
| association-graph connectivity | 1 | share of the features of the locus in the largest connected piece |
| similarity to other loci | 1 | mean Jaccard similarity of the edge fingerprint to loci of the same genome and class |
| subclass membership (proxy) | 1 | does the nearest locus by fingerprint change |
| organisation (axis A, proxy from coordinates) | 1 (satellite f only), 2 | run share of span, unit-length regularity, class by the axis-A rule |

delta S_f = S_original - S_without_f. **Mandatory control (NEG-random matched):** the same number of occurrences hidden at random
among the non-anchor tokens that are not f, `N_CTRL` times (frequency-matched; seed keyed by locus and component). **POS-anchor:**
the anchor hidden; order conservation must fall to 0.

Component classes, always "under the selected measurement" (not a statement about biological necessity):
`core` (delta >= `D_MIN` and above the 95th percentile of the control), `accessory` (delta <= -`D_MIN` and below the 5th
percentile: hiding f raises the measure, f is present in some units only), `redundant` (|delta| < `D_MIN`, f in >= `REC_MIN` of the
units, connectivity unchanged), `unresolved` (the rest, including loci with < `MIN_UNITS` units).

Limit of the selected measurement: a feature that sits identically in every unit leaves the units as similar as before when it
is hidden (delta near 0), so order conservation classes it `redundant`, not `core`; only the anchor (POS- control) removes the
units. Whether a feature is needed for the similarity between loci is read from `delta_similarity_class` and `delta_connectivity`.

Parameters: `MIN_OCC` 2, `MIN_UNITS` 4, `N_CTRL` 100, `D_MIN` 0.10, `REC_MIN` 0.50.

**Not computed (specified only).** The full class and the class subtype after ablation: they need `array_architecture.classify`
and `array_levels` on re-measured loci (spacer-sequence test, parts, grammar), i.e. the locus sequences and the level tables
rebuilt per ablation. A length-matched control (random interval of the same bp) for experiment 2. Ablation of a whole family across
the definitions (hide a family, rebuild families): that is a pipeline rerun.

## D. Decisions for the author

1. The thresholds of the tables above (all are proposals).
2. Is the array test REQUIRED (a group present in one array only is then never a subfamily), or one of the countable tests (default)?
3. Starting partition under `unstable_selection`: the broadest candidate when it is reproducible between half-samples (default),
   the broadest candidate in every case, or always the unsplit family?
4. Half-samples hold half of the copies, so the choice of the production rule moves more than in the full sample: keep `SEL_MIN`
   0.80, or measure the choice on resamples of the full size (needs the step-03 copies, not only the sampled copies)?
5. The upper limit of the scan (k = 12) is reached by the production rule in many families: raise the limit, or treat "k at the
   limit" as unresolved by definition?
6. Install the rule in `denovo_final.py` (together with the per-family random seed of the famseed pilot), or keep it as a report.
7. Use `descriptive_pending` for I and S in the manuscript tables and figure keys (wording of part B).
8. Which measurement defines core / accessory / redundant (default: order conservation), and whether experiment 2 is worth the
   re-measurement of loci.
