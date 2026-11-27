#!/usr/bin/env bash
# SatChain v4.8 FRESH run of record (2026-11-15; plan satchain_v4.8_2026-11-10/PLAN_v48_FRESH_RUN_2026-11-14.md).
# One folder, everything recomputed with the repo code (F:/data/SatChain_classify, branch classify-2026-11-09) from these inputs of record:
#   existing arrays  satchain_v4.7_2026-11-01/out/fClaHyb_<G>_satellites/{02_satellite_arrays,31_centromere_summary}.tsv, 36_characterized_intervals.bed
#   family library   pipeline_v4_5_fixed/out/fClaHyb_<G>_satellites/04_satellite_family_consensuses.fa  (famnew target for ALL classes)
#   genome, gaps, annotation, overlays, step-54 insertions, array levels, hand decisions  (as the v4.8 interim manifest)
# Stages (each resumable; Windows Git-Bash unless marked WSL):
#   U   57 scan (both haplotypes in parallel) -> 58 -> 58b -> 58c                         -> scan57/, cal58_<G>/, new03_<G>/02_satellite_arrays.tsv
#   S   WSL: 03 on the existing arrays (--pool-low --kmer-rescue all), ext4 staging      -> out/fClaHyb_<G>_satellites/03_*
#   N   WSL: 03 on the new candidates, then famnew for ALL classes (BLAST), apply to the existing copies, all-vs-all (both sets)
#   then the chain (code/run_chain_fresh.sh A..H) and the numbers.
# usage: bash run_fresh_v48.sh U | S | N        (S and N call WSL themselves)
# v4.9 copy (2026-11-18): ROOT = parent of the folder holding this script (override SATCHAIN_ROOT). NOT USED for v4.9: step 03 of v4.9 is
# code/wsl_03_v49.sh (switches --edge-fix --split-multiples clear), stage U is not rerun (arrays of record from v4.8), famnew is stage
# 'famnew' of code/run_all_v49.sh. Stages S and N here would rerun step 03 WITHOUT the v4.9 switches over the v4.9 tables, so they refuse
# unless SATCHAIN_ALLOW_V48_03=1.
set -eo pipefail
R=${SATCHAIN_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd)}; RW=/mnt/$(echo "${R:0:1}" | tr 'A-Z' 'a-z')${R:2}; V47=F:/data/satellite_FISH/satchain_v4.7_2026-11-01; O45=F:/data/satellite_FISH/pipeline_v4_5_fixed/out
FA=F:/data/fClaHyb_func_annotation_v1.0; SC=F:/data/SatChain_classify/satchain; INTERIM=F:/data/satellite_FISH/satchain_v4.8_2026-11-10/final
export PYTHONIOENCODING=utf-8 PYTHONDONTWRITEBYTECODE=1; mkdir -p $R/logs
step() { echo "== $1 $(date '+%F %T')"; }
for st in "$@"; do case $st in
U) mkdir -p $R/scan57
   for G in Gar Mac; do                               # existing-array inputs of record (02/31/36) + family library -> fresh OUT
     D=$R/out/fClaHyb_${G}_satellites; mkdir -p $D
     for f in 02_satellite_arrays.tsv 31_centromere_summary.tsv 36_characterized_intervals.bed; do [ -s $D/$f ] || cp $V47/out/fClaHyb_${G}_satellites/$f $D/; done
     [ -s $D/04_satellite_family_consensuses.fa ] || cp $O45/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa $D/
   done
   for G in Gar Mac; do
     F=$FA/fClaHyb_$G; GN=$F/fClaHyb_${G}_genome/fClaHyb_${G}_LG.fa
     ( [ -s $R/scan57/scan57_${G}_job0.tsv.done ] || { step "57 $G"; python -E -P $SC/57_genome_tandem_scan.py $GN $G $R/scan57/scan57_${G}_job0.tsv all && touch $R/scan57/scan57_${G}_job0.tsv.done; } ) > $R/logs/57_$G.log 2>&1 &
   done; wait
   for G in Gar Mac; do
     F=$FA/fClaHyb_$G; GN=$F/fClaHyb_${G}_genome/fClaHyb_${G}_LG.fa; mkdir -p $R/new03_$G
     step "58 $G"; python -E -P $SC/58_scan_calibrate.py $G $R/scan57 $F $R/out $INTERIM/hmm56_$G $R/cal58_$G --null lag7   # hmm56 = recall column only
     step "58b $G"; python -E -P $SC/58b_new_candidates.py $G $R/cal58_$G $F $R/out $GN
     step "58c $G"; python -E -P $SC/58c_new_arrays_02format.py $G $R/cal58_$G/58b_new_candidates.bed $R/new03_$G/02_satellite_arrays.tsv --route chain_or_trf --trf-field cover
   done;;
S|N) [ "${SATCHAIN_ALLOW_V48_03:-0}" = 1 ] || { echo "stage $st reruns step 03 without the v4.9 switches: refused (set SATCHAIN_ALLOW_V48_03=1 to force)"; exit 2; };;&
S) MSYS_NO_PATHCONV=1 wsl.exe -e bash $RW/code/wsl_03.sh sat;;
N) MSYS_NO_PATHCONV=1 wsl.exe -e bash $RW/code/wsl_03.sh new
   MSYS_NO_PATHCONV=1 wsl.exe -e bash $RW/code/wsl_famnew.sh;;
esac; done
