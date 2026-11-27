#!/usr/bin/env bash
# v4.8 fresh run, WSL: step 03 (--pool-low --kmer-rescue all) on one array set, staged on WSL's own disk (ext4): genome from ~/genomes,
# outputs in ~/v48fresh/<set>_<G>/ during the run (resumable by 03's checkpoint), copied to F: when a haplotype finishes.
# Memory: --mem-cap-mb 4000 admits arrays while their estimated memory fits (WSL has 6-11 GB; other jobs share it).
# usage: bash wsl_03.sh sat|new
# v4.9 copy (2026-11-18): ROOT = parent of the folder holding this script. v4.9 step 03 is wsl_03_v49.sh, not this file (no v4.9 switches here).
set -eo pipefail
source ~/mambaforge/etc/profile.d/conda.sh; conda activate assembly; set -u
R=${SATCHAIN_ROOT_WSL:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}; SC=/mnt/f/data/SatChain_classify/satchain; FA=/mnt/f/data/fClaHyb_func_annotation_v1.0
SET=$1; W=~/v48fresh; mkdir -p ~/genomes $W $R/logs
THREADS=${THREADS:-8}; CAP=${CAP:-4000}
df -h ~ | tail -1; free -m | sed -n 2p
for G in Gar Mac; do
  for f in fClaHyb_${G}_LG.fa fClaHyb_${G}_LG.fa.fai; do
    [ -s ~/genomes/$f ] && [ ~/genomes/$f -nt $FA/fClaHyb_$G/fClaHyb_${G}_genome/$f ] || cp $FA/fClaHyb_$G/fClaHyb_${G}_genome/$f ~/genomes/
  done
  if [ $SET = sat ]; then A=$R/out/fClaHyb_${G}_satellites/02_satellite_arrays.tsv; DEST=$R/out/fClaHyb_${G}_satellites
  else A=$R/new03_$G/02_satellite_arrays.tsv; DEST=$R/new03_$G; fi
  L=$W/${SET}_$G; mkdir -p $L; cp $A $L/02_satellite_arrays.tsv
  echo "== 03 $SET $G $(date '+%F %T') ($(($(wc -l < $A) - 1)) arrays)"
  RUN_ID=v48fresh_${SET}_$G /usr/bin/time -v python3 $SC/03_monomer_copies.py --genome ~/genomes/fClaHyb_${G}_LG.fa --arrays $L/02_satellite_arrays.tsv \
     --tag $G --out $L --threads $THREADS --min-array-bp 500 --pool-low --kmer-rescue all --sd-big-threads 2 --mem-cap-mb $CAP \
     > $R/logs/03_${SET}_$G.log 2>&1
  tail -4 $R/logs/03_${SET}_$G.log | head -2; grep -E "Elapsed|Maximum resident" $R/logs/03_${SET}_$G.log
  for f in 03_monomer_copies.tsv 03_array_consensus.tsv 03_array_status.tsv 03_decomposition_iterations.tsv 03_rebuild_ledger.tsv 03k_candidates.tsv 03k_library.tsv; do
    cp $L/$f $DEST/$f
  done
  echo "== copied $SET $G to F: $(date '+%F %T')"
done
echo WSL03_${SET}_DONE
