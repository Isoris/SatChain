#!/usr/bin/env bash
# wsl_03_pilot_f13.sh (2026-11-21; as wsl_03_pilot_evidence.sh plus SATCHAIN_F1=1 SATCHAIN_F3=1, output pilot_f13/): step 03 on the 4 pilot arrays only (Mac_SAT01513, Mac_SAT01280, Mac_SAT01422 = MacSat168,
# Gar_SAT01022) with the v4.9 settings of record (--pool-low --kmer-rescue all --edge-fix --split-multiples clear) and the 2026-11-20
# evidence rule of v49_fixes.py (SATCHAIN_SPLIT_EVIDENCE=1, no length floor). Staged on WSL's disk, copied to
# satchain_v4.9_2026-11-18/pilot_evidence_2026-11-20/pilot/<G>/. The v4.9 tree of record is only read. One attempt; do not retry on error.
set -eo pipefail
source ~/mambaforge/etc/profile.d/conda.sh; conda activate assembly; set -u
R=/mnt/f/data/satellite_FISH/satchain_v4.9_2026-11-18; P=$R/pilot_evidence_2026-11-20; SC=/mnt/f/data/SatChain_classify/satchain
W=~/v49pilot_f13; mkdir -p $W
df -h ~ | tail -1; free -m | sed -n 2p
export SATCHAIN_SPLIT_EVIDENCE=1 SATCHAIN_SPLIT_MINSUB=0 SATCHAIN_F1=1 SATCHAIN_F3=1
for G in Mac Gar; do
  L=$W/$G; mkdir -p $L $P/pilot_f13/$G; cp $P/inputs/02_arrays_$G.tsv $L/02_satellite_arrays.tsv
  echo "== 03 pilot $G $(date '+%F %T')"
  RUN_ID=pilot_f13_$G /usr/bin/time -v python3 $SC/03_monomer_copies.py --genome ~/genomes/fClaHyb_${G}_LG.fa --arrays $L/02_satellite_arrays.tsv \
     --tag $G --out $L --threads 4 --min-array-bp 500 --pool-low --kmer-rescue all --sd-big-threads 2 --mem-cap-mb 4000 --edge-fix --split-multiples clear \
     > $P/03_pilot_f13_$G.log 2>&1
  grep -E "Elapsed|Maximum resident" $P/03_pilot_f13_$G.log
  for f in 03_monomer_copies.tsv 03_array_consensus.tsv 03_array_status.tsv 03_unit_reduction.tsv 03_subunit_slots.tsv 03_rebuild_ledger.tsv 02_satellite_arrays.tsv; do
    [ -e $L/$f ] && cp $L/$f $P/pilot_f13/$G/$f
  done
  echo "== copied $G $(date '+%F %T')"
done
echo PILOT_F13_03_DONE
