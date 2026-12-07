# Adding a genome to SatChain v5.0

No stage code is edited. The joint library is what appears, and grows, when a genome is added: the genomes already in it are not
recomputed and keep their names.

## 1. Declare it

Add a `[genome.<id>]` table to `config/genomes.toml` (copy the `Cap` block). `<id>` is a short tag without spaces; it becomes the
prefix of array ids (`<id>_SAT00001`) and family names (`<id>Sat01`). Set `use = false` until step 3 is clean.

| key | needed for | note |
|---|---|---|
| `source_fasta` | stage `prep_genome` | the FASTA as downloaded; sequence names with `\|` or blanks are rewritten with `_` |
| `fasta`, `gaps` | everything | written by `prep_genome` (gaps = runs of N in the FASTA) or given directly. There is no default gap file |
| `func_dir`, `prefix`, `overlays` | the catalogue | annotation folder in the standard layout (below) |
| `species`, `assembly`, `name_abbr` | labels | |
| `seeds_detector`, `seeds` | step-03 seeds | `seeds_detector = "{run}/epath/detector/detector_scan_<id>.tsv.gz"` and `seeds = "{run}/seeds/<id>/seeds_built.tsv"`: stage `seeds_build` builds the seed table from the detector scan and the 02 array tables of the run (rules in `config/settings.toml` `[seed_build]`). Both absent: step 03 runs without seeds. `seeds_source` (an older table re-keyed by stage `seeds_rekey`) is superseded for new runs |
| `hmm56_params` | optional | absent: the step-56 HMM is trained on the run |
| `[genome.<id>.baseline]` | optional | absent: gates make the structural checks and write INFO for each regression check |

## 2. What a FASTA alone allows

`prep_genome` > `genome` > `detector` > `up01_trf` > `up02_arrays` > `scan57` > `cal58` > `new58b` > `new58c` > `seeds_build` > `s03_*` > `g03` >
`stage03` > `fork` > the definitions > `xsp_export` > `xsp_update` (the joint library and the family x species matrix) > `e_scan`.
`cal58` and `new58b` read the TE and TRF annotation for their null: without it, give the annotation first or leave the new set out.

The catalogue (`A_runs` onward), the architecture and the merge need the annotation layers that stage `annotation` lists.

## 3. Annotation folder (standard layout)

```text
<func_dir>/<prefix>_genome/<prefix>_LG.fa (+ .fai), <prefix>_LG.gaps.fromFASTA.bed
<func_dir>/<prefix>_repeats_EDTA/<prefix>.TEanno.sorted.gff3.gz, <prefix>.TElib.fa
<func_dir>/<prefix>_TR/TRF/<prefix>.TRF.bed.gz, .TRF.mini_7-60bp.bed.gz, .TRF.sat_gt60bp.bed.gz
<func_dir>/<prefix>_genes_lifton/<prefix>.lifton.sorted.gff3.gz          (gene models; the file name is fixed, the method is not)
<func_dir>/<prefix>_rRNA_barrnap/, _tRNA_tRNAscan/, _ncRNA_rfam/, _miRNA/
<overlays>/<prefix>.rRNA / tRNA / miRNA.curated / rfam.all_classes / ncRNA_all .sorted.gff3.gz
```

Transposable-element annotation is annotation: no stage masks with it or absorbs satellite units into it. For *C. fuscus* the
existing joint TE library was built from the old assembly; say so wherever it is used on the new one.

## 4. Check, then run

```text
python -B -P -X utf8 code/satchain_v5.py check-config
python -B -P -X utf8 code/satchain_v5.py dry-run --genome <id>
python -B -P -X utf8 code/satchain_v5.py run --genome <id> ...          per-genome stages of the new genome only
python -B -P -X utf8 code/satchain_v5.py run xsp_update gxsp            the joint library takes the new genome in
```

Joint stages (`B_unit`, `D_clusters`, `G_*`, the architecture, the merge) run over all genomes with `use = true`. Two of them make a
genome's result depend on the others: the sequence clusters of stage D are pooled, and the unit-content references of stage B hold
the family consensuses of every genome. The cross-species library does not: an old genome's rows never change when a genome is added.
