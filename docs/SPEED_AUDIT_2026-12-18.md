# Speed audit, 18 December 2026

Where SatChain can be faster **with the same result**. Base: commit 2e94c08 and the final two-genome run (133 steps, 57.3 hours of clock time, units added up).
"After" is ESTIMATED from code and recorded phase times unless the table says tested. No script has been changed yet.

How it was done: the scripts behind about 90 % of the recorded time were read by two separate reviewers; all 551 python scripts of `code/` were scanned for slow patterns (`tools/speed_scan.py`, 2,344 places to look at, not proven losses).

**Estimate for all rows that are not frozen: about 27 of the 57 hours less.** The rows were estimated one by one and not run together.

## Tested on copies outside the repository

| Step | Change | Test |
|---|---|---|
| F_segments, `53b_topology_compare.py:492-505` | the clustering starts again for each of four cuts and recomputes every pair at every merge; cluster once and recompute only the merged cluster. 261 min now | identical in 12 of 12 subsets of 90 segments. All 1,455 and 1,810 segments take 46 s and 70 s. Equality on the full set is OPEN: the run keeps only rounded distances, so it must be tested inside the script |
| e_guided, `c4_guided.py:236` | `str.find` loop in place of a regular expression | identical for 30 pieces on 4 Mb; CPU 5.0 s to 0.6 s |
| detector, `underdetected_detector.py:50` | stable sort of 16-bit codes | identical order for 4 million 8-mers; CPU 4.6 s to 0.2 s |

## Proposals, upstream and E path

| Step, place | Change | Minutes now | After | Risk | Size |
|---|---|---|---|---|---|
| F_segments, 53b:492-505 | see above | 262 | 2 | low | S-M |
| up01_trf, 01_trf:183 | 8 workers; the slow chromosome first | 343 | 170 | memory of TRF not measured | S |
| e_guided, c4_guided:236 | see above | 121 | 20 | low | S |
| scan57, 57:76-89 | shuffles in the parent, histograms in 4 workers | 127 | 35 | medium: one random stream | M |
| detector, :50 and :199-201 | see above, and 4 workers | 79 | 15 | low | S+M |
| e_scan, e_compound_scan:743-759 | all shuffles first, then `cluster()` in 4 workers | 107 | 45 | medium | M |
| up02_arrays, 02:195-197 | 4 workers (`--threads` is read and never used) | 60 | 17 | low | S-M |
| e_modules, epm_build:101-158 | vectorised `lag_profile`, 4 workers | 50 | 13 | low | S+M |
| e_calibrate, c4_calibrate:55 | 4 workers in place of 2 | 76 | 42 | breaks the memory rule of the script | S |
| F_segments, 53b:389-470 and 473-481 | workers over runs; one pair loop in place of two | 49 | 19 | low | M |

## Proposals, recurrence, profiles and architecture

| Step, place | Change | Minutes now | After | Risk | Size |
|---|---|---|---|---|---|
| rec_sequence, rec04:124-134, 204-221 | pool over null loci, faster kernels | 325 | 50 | medium | M |
| xsp_profile_pairs, sat_profiles:1275 | 6 workers in order | 178 | 40 | low | M |
| rec_profile, rec01:457-480 | 10 workers; do not repeat the first 99 draws in round 2 | 126 | 70 | medium | S-M |
| arch_evidence :293-313, arch_planted :505-610 | two control blocks in their own process | 93 | 63 | low | M |
| arch_tables, array_profiles:336-338 | folds and loci in workers | 54 | 25 | low | S+M |
| sat_profiles:1097 | 4 to 5 workers in place of 2 | 69 | 40 | low | S |
| g03cf, g03_counterfactual:128-131 | two pairs side by side | 42 | 22 | low | S |
| rec_controls, rec02:366 | 10 workers | 44 | 25 | low | S |
| fork_evidence | 6 workers in place of 2 | 39 | 16 | memory to measure at 4 | S |
| hor_strand:461, 765, 874 | three loops in a pool | 23 | 4 | low | S |
| famcirc:27, 37-39 | 10 workers; the doubled sequence built once | 26 | 9 | row order is not fixed today | S |
| e_measures:582-592 | pool over blocks | 24 | 7 | low | S |
| rec_assemble, rec05:243, 312-376 | two values kept in place of recomputed | 32 | 16 | low | S |
| runpair:389-405 | distances in workers | 22 | 8 | low | M |
| hor_detect:811 | 12 workers in place of 8 | 39 | 28 | low | S |

## Step 03 (frozen code: needs the author's word)

390 recorded minutes, but the Mac record covers only a resumed pass, so the true cost is higher.
1. `03_monomer_copies.py:513-514` decomposes each array again with the library it has just used: 6.6 % of the array time.
2. `sd_fast.py:76-81` scores the same tile and class many times.
3. `03_monomer_copies.py:344-347` reads a whole chromosome for every array.

## Would change results (the author decides)

- rec_tokens stopped at its time limit with 4,257 pairs not finished. A faster version, or more time, finishes more pairs and can change decisions.
- Fewer random draws anywhere; a separate random seed per chromosome or locus; splitting chromosomes for TRF; approximate clustering.

## Before a change

- Memory is the limit on the 15.6 GB machine: about 100 to 300 MB per worker, one wide step at a time.
- Test: old and new script on the same small part with `PYTHONHASHSEED=0`, then compare the tables byte by byte (sorted rows for step 03 and famcirc, whose row order is already free).
- A changed script makes old checkpoints invalid and needs new pins (`tools/pin_scripts.py write`) and a new freeze.
- Measure first: CPU per script is recorded since today, and `cores_used` near 1 in a long step shows where workers can help.

## Not read

The `dp` program of step 03, `seedfix.py`, parts of `v49_fixes.py`, `03c_architecture.py`, parts of `rec03_tokens.py` and `sat_profiles.py`, and the scripts of steps under about 20 minutes (scan only).
