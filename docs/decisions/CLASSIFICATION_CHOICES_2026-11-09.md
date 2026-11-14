# Classification choices — author decision 2026-11-09

The author took all five recommended options of the classification review page (https://claude.ai/artifact/2h4Kxfgv9QvvmWnx1YQzF6). A local copy of the page is at `C:\Users\quent\.claude\projects\f--data\04ba7c6c-1398-4a5d-9982-13fedcd6fd2a\tool-results\artifact-0db0f092-1794170758-a9da.html`.

| Choice | Decision |
|---|---|
| A. Label of record | The 59g decision plus `docs/decisions/hand_decisions.tsv`. The catalogue (59_final_catalogue.py) reads them instead of 59b, and 59b stays as a column. Rerun 59 and every step after it. |
| B. Gene-derived satellites (GarSat04 5.80 Mb, GarSat4234, MacSat6314) | They stay **satellite**, in the satellite totals, and may be centromere candidates. A new `sequence_origin` column records "5S-derived" or "tRNA-derived". |
| C. Unresolved families | **Fix cause B in the 59g rule:** an intact gene that the annotation agrees with is a gene array, whatever the 59b ratio (MacSat6328 becomes a gene array). Causes A and C go on a separate **unresolved** line: not satellite Mb, not gene-array Mb, never centromere candidates. |
| D. Long gene-carrying units (33 families) | They remain **one class, gene array**, with a `unit_subtype` column: `gene_plus_spacer` or `long_unit_carrying_gene`. The text calls the long ones "tandem units carrying an intact gene". The TE fraction is reported next to it. |
| E. 45S rDNA | **One explicit library record per genome:** "45S rDNA, collapsed in the assembly, n copies, copy number not estimable from the assembly", with the barrnap coordinates. No new method. |

Expected effects:
- Gene-array Mb drops by the cause-A families: Gar 0.61 Mb, Mac 0.48 Mb.
- Satellite Mb drops by GarSat4243 (0.01 Mb) and MacSat108 (0.12 Mb).
- All of these move to the unresolved line.
- GarSat04 stays satellite.

The same night the author asked for:
- the full per-script review;
- all 20 SC worklanes (pack in `F:\data\SatChain_worklanes_2026-11-09\spec_pack\`);
- families, monomer variants and subfamilies, with MSAs checked by eye;
- HMMs and consensus FASTA;
- synteny matching and extension to other catfish for polarisation;
- by the next day, the regenerated final figure "comprehensive annotation of satDNAs and large tandem repeat loci in the F1 hybrid catfish". It must add a satellitome overview, shared vs species-specific families, a per-chromosome map (candidate centromeres vs gene arrays) and the Mac LG20 HOR.
