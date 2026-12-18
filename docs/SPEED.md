# Where the time goes, and what can be faster

**Newer: [SPEED_AUDIT_2026-12-18.md](SPEED_AUDIT_2026-12-18.md).** It replaces the order of gains below. Two points here did not hold in the final run: most of the 53b time is the clustering at the
end, not the loop over runs (item 1), and famcirc still took 26 min.

Date 2026-11-26. Times are from the logs of the last full runs (v4.9 chain of 2026-11-20, v4.9b step 03 of 2026-11-22) and from
the v5.0 test tree. Machine: 20 logical cores, 15.6 GB RAM. Nothing below changes a result unless it says so.

## Measured

| part | time | note |
|---|---|---|
| **Step 03** (WSL, 8 threads) | main set Gar 3 h 17 min, Mac 4 h 45 min; new set 28 + 20 min: **8 h 50 min** | frozen code; one genome after the other |
| **53b topology** (stage F) | Mac 2 h 05 min, Gar 54 min, one process each: **3 h** of the 3 h 09 min of stage F | single-threaded loop over runs |
| architecture | 36 min (profiles 23 min, levels 9 min) | |
| famcirc | 26 min | all 47,700 classes against the library |
| catalogue C | 21 min (59e 12 min, 59 pass 2 and TE layers 9 min) | |
| famnew BLAST | 21 min | retired in v5.0 |
| A (56, val56, 59) | 15 min | |
| levels gallery | 14 min | optional in v5.0 |
| D (55 clusters) | 7 min | |
| everything else | under 5 min each | |
| compound scan guided step | 1 h 46 min (Mac) | hand-run in v4.9 |

v5.0 test tree: fork 2 min and split 1 min per genome; cross-species update (Mac into a library holding Gar) 2 min; satellite-lane
definitions, all steps, both genomes: about 10 min.

## Already gained in v5.0

| change | effect |
|---|---|
| famnew BLAST retired | 21 min and one WSL session less |
| `--jobs N`: the genomes of one stage run side by side (python stages; each keeps its memory cap) | with two genomes, stage F goes from about 3 h to about 2 h 05 min (the Mac time), A and C to their slower genome. Measured: fork + split + gate for both genomes in 6 min with `--jobs 2` |
| `fork_mode = "split"`: the satellite DNA lane holds 1,920 + 1,340 classes instead of 20,742 + 26,984 | famcirc 26 min to under 1 min (measured). The definition steps themselves took about 11 min in v4.9 and about 10 min on the test tree, so no gain there. Catalogue, clusters and architecture will read far smaller copy tables (424 MB to about 35 MB for Gar): expected, not measured. This is a consequence of decision D1b, not a speed trick |
| resume after an in-place rewrite | a stopped run (gate `gdefs`) continues without recomputing the definitions |

## Next gains, in order of return

1. **53b in parallel over runs** (about 3 h, the largest python stage). Each run is processed on its own; a worker pool over runs
   inside `53b_topology_compare.py` should bring it under 30 min on this machine. It needs a code change in a script that is not
   frozen, and an equality test of the output tables against the serial version (`tests/equiv_*.sh` pattern). Not done yet.
2. **Independent branches side by side.** The detector, the compound scan with its calibration, and the definitions do not depend on
   each other after the fork. The driver runs one stage at a time; a scheduler over the DAG (run every stage whose upstream is done,
   up to N at once) would hide the 1 h 46 min guided step and the calibration behind the catalogue. Driver change only.
3. **A slim copy table.** `03_monomer_copies.tsv` carries every copy's sequence and is read in full by about twelve stages. A second
   table without the sequence column is about one third of the size; the stages that only need coordinates, class and identity
   (56, 59, 59c, 53, tiled flag, gates, fork) would read it. Saves roughly a minute per reader per genome; small, but it also
   lowers the memory caps. Needs each reader pointed at the slim file: a per-script change.
4. **Step 03 for the two genomes at the same time** would cut 8 h 50 min to about 5 h (the Mac time). The launcher refuses when
   another step-03 process runs, and WSL has 6 GB; peak memory was 1.9 GB per genome. This is a WSL stability decision, not a code
   question: it stays off unless you say so.
5. **Step 03 only where something changed.** A run with unchanged step-03 code, switches, seeds and 02 tables can reuse
   `s03_pristine/` of the earlier run root: the driver already skips a finished step-03 unit. For a new run root, copy
   `s03_pristine/` and its done files instead of recomputing (the gate `g03` then confirms the tables).
6. **59e interruptions** (12 min) and the **architecture profiles** (23 min) are per-run or per-locus loops as well; same pattern as
   53b once that one is proven.

Not worth doing: the fork and split read the copy table twice (3 min per genome in total); merging them would save about a minute.
