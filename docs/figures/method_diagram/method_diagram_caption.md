# Caption stub: SatChain v5.0 methodological diagram (2026-11-27)

Written for: manuscript readers (Methods overview); level 2 for the Extended Data.

**Level 1 (main text).** Every box gives the key step (bold) and its key method. (1) Candidate tandem arrays are detected in the
assembly, monomer copies are recovered and oriented, multiple units are reduced to their sub-units, and each class is labelled from
periodicity and motif evidence (unit length is reported, not used to route). (2) Two library builders read the same copies: the
monomer way defines classes, families, subfamilies (V), letters (L) and variants; the E way scans every (motif)n tract, its
interruptions, recurrent E elements and compound modules. (3) Both rejoin in one coordinate map of feature layers that the runs,
higher-order units, composite units, recurrence tests and locus architecture read. (4) Profiles, the cross-species library and the
composition report are computed from the same map. Every analysis is validated with planted POS- / NEG- controls; only results
with status SUPPORTED enter the catalogue and the classes.

**Level 2 (Extended Data, two pages: level2a = rows 1-2 and the label strip; level2b = rows 3-4 and validation).** As level 1, with the
method details, the control that validates each step, and the Extended Data figure it refers to. The small pictures in every box are
schematics (drawn, not data).

ED pointers to number (placeholders in the figure, by topic):
- class separation (per-class 4-mer profiles, Jensen-Shannon distance, leakage matrix): [COLLABORATOR: ED figure number?]
- family hierarchy (family > subfamily V > level 2 > letter L > variant; e.g. MacSat03, contrast GarSat03 / GarSat04): [COLLABORATOR: ED figure number?]
- block structure (composite units: block start / end classes, spacer types, class transitions): [COLLABORATOR: ED figure number?]
- evidence labels, copy recovery, unit reduction, E-way seeds, module guard, E elements, E modules, HOR, recurrence, architecture,
  profiles, cross-species, composition: [COLLABORATOR: ED figure numbers?]

Numbers shown in the level-2 controls are test-tree values of 2026-11-26 / 27 (not a production run): evidence labels POS- 600 / 600,
NEG- 4 / 936; recurrence local POS- 421 / 424. Update them from the run of record before submission.
Code: docs/figures/method_diagram/build_method_diagram.py of the SatChain repository (content table CONTENT at the top; layout presets LAYOUTS,
page-height bound H_BOUND_MM, measured sizes in method_diagram_layout_check.tsv).
