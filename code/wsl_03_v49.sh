#!/usr/bin/env bash
# v4.9 run (2026-11-18), WSL: step 03 with the v4.8 settings of record (--pool-low --kmer-rescue all) plus the v4.9 switches
# (03_monomer_copies.py docstring 2026-11-17, v49_fixes.py; pilot: satchain_v4.8_fresh_2026-11-15/v49_pilot_2026-11-17).
# Same shape as wsl_03.sh: staged on WSL's own disk (ext4): genome from ~/genomes, outputs in ~/v49/<set>_<G>/ during the run
# (resumable by 03's checkpoint: rerun the same command with the same switches), copied to F: when a haplotype finishes.
# INPUT  arrays of record (step 02 is not rerun): satchain_v4.8_fresh_2026-11-15/out/fClaHyb_<G>_satellites/02_satellite_arrays.tsv (sat)
#        and satchain_v4.8_fresh_2026-11-15/new03_<G>/02_satellite_arrays.tsv (new). The v4.8 tree is only read.
# OUTPUT a NEW tree: satchain_v4.9_2026-11-18/out/fClaHyb_<G>_satellites/ (sat) and satchain_v4.9_2026-11-18/new03_<G>/ (new):
#        the 02 table (copy), 03_* tables, and with SPLIT on 03_unit_reduction.tsv + 03_subunit_slots.tsv; logs in satchain_v4.9_2026-11-18/logs.
#        For set sat the small inputs of record 31_centromere_summary.tsv, 36_characterized_intervals.bed (from the v4.8 tree) and
#        04_satellite_family_consensuses.fa (v4.5 library, pipeline_v4_5_fixed) are put there too when missing.
# SWITCHES (environment; defaults = the recommendation of the pilot v49_pilot_2026-11-17, PILOT_REPORT.md: edge on, split clear):
#        EDGE=1|0             --edge-fix (batch-edge copies)
#        SPLIT=all|clear|off  --split-multiples (hidden multiples; clear = only calls with A_n >= 0.85)
# Time (pilot CPU time x v4.8 run of record): about 1.6-1.9 x v4.8, i.e. sat Gar ~3.5 h, sat Mac ~6.5 h, new ~1.5 h with THREADS=8.
# Memory: pilot peak 1.9 GB (9 arrays); --mem-cap-mb CAP admits arrays while their estimated memory fits (WSL has ~11 GB; other jobs share it).
# usage: bash wsl_03_v49.sh sat|new
set -eo pipefail
source ~/mambaforge/etc/profile.d/conda.sh; conda activate assembly; set -u
R8=/mnt/f/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15; R=/mnt/f/data/satellite_FISH/satchain_v4.9_2026-11-18
SC=/mnt/f/data/SatChain_classify/satchain; FA=/mnt/f/data/fClaHyb_func_annotation_v1.0; O45=/mnt/f/data/satellite_FISH/pipeline_v4_5_fixed/out
SET=$1; W=~/v49; mkdir -p ~/genomes $W $R/logs
THREADS=${THREADS:-8}; CAP=${CAP:-4000}; EDGE=${EDGE:-1}; SPLIT=${SPLIT:-clear}
SW=""; [ "$EDGE" = 1 ] && SW="$SW --edge-fix"; [ "$SPLIT" != off ] && SW="$SW --split-multiples $SPLIT"
echo "== v4.9 step 03, set $SET, switches:${SW:- none} $(date '+%F %T')"
df -h ~ | tail -1; free -m | sed -n 2p
AVF=$(df -Pm /mnt/f | awk 'NR==2{print $4}'); [ "$AVF" -ge 4000 ] || { echo "!! less than 4 GB free on F: ($AVF MB): stop (outputs need about 1.5 GB)"; exit 3; }
for G in Gar Mac; do
  for f in fClaHyb_${G}_LG.fa fClaHyb_${G}_LG.fa.fai; do
    [ -s ~/genomes/$f ] && [ ~/genomes/$f -nt $FA/fClaHyb_$G/fClaHyb_${G}_genome/$f ] || cp $FA/fClaHyb_$G/fClaHyb_${G}_genome/$f ~/genomes/
  done
  if [ $SET = sat ]; then A=$R8/out/fClaHyb_${G}_satellites/02_satellite_arrays.tsv; DEST=$R/out/fClaHyb_${G}_satellites
  else A=$R8/new03_$G/02_satellite_arrays.tsv; DEST=$R/new03_$G; fi
  L=$W/${SET}_$G; mkdir -p $L $DEST; cp $A $L/02_satellite_arrays.tsv
  echo "== 03 $SET $G $(date '+%F %T') ($(($(wc -l < $A) - 1)) arrays)"
  RUN_ID=v49_${SET}_$G /usr/bin/time -v python3 $SC/03_monomer_copies.py --genome ~/genomes/fClaHyb_${G}_LG.fa --arrays $L/02_satellite_arrays.tsv \
     --tag $G --out $L --threads $THREADS --min-array-bp 500 --pool-low --kmer-rescue all --sd-big-threads 2 --mem-cap-mb $CAP $SW \
     > $R/logs/03_${SET}_$G.log 2>&1
  tail -4 $R/logs/03_${SET}_$G.log | head -2; grep -E "Elapsed|Maximum resident" $R/logs/03_${SET}_$G.log
  NF=$(awk -F'\t' 'NR>1 && $5 ~ /^(FAILED|NOT_PROCESSED)/' $L/03_array_status.tsv | wc -l)
  [ "$NF" = 0 ] || echo "!! $NF arrays FAILED or NOT_PROCESSED in $SET $G (see 03_array_status.tsv; rerun the same command to retry them)"
  cp $A $DEST/02_satellite_arrays.tsv
  if [ $SET = sat ]; then          # small inputs of record the chain reads from the out folder (as stage U of run_fresh_v48.sh); never overwritten
    for f in 31_centromere_summary.tsv 36_characterized_intervals.bed; do [ -s $DEST/$f ] || cp $R8/out/fClaHyb_${G}_satellites/$f $DEST/$f; done
    [ -s $DEST/04_satellite_family_consensuses.fa ] || cp $O45/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa $DEST/
  fi
  for f in 03_monomer_copies.tsv 03_array_consensus.tsv 03_array_status.tsv 03_decomposition_iterations.tsv 03_rebuild_ledger.tsv 03k_candidates.tsv 03k_library.tsv \
           03_unit_reduction.tsv 03_subunit_slots.tsv; do
    if [ -e $L/$f ]; then cp $L/$f $DEST/$f; fi
  done
  echo "== copied $SET $G to F: $(date '+%F %T')"
done
echo WSL03_V49_${SET}_DONE
