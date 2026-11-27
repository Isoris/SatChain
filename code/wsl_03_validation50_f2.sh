#!/usr/bin/env bash
# wsl_03_validation50.sh (2026-11-21, preproduction audit G2): FROZEN step-03 code (md5 checked first) on the 48 stratified validation arrays
# (run/preproduction_audit_2026-11-21/large_monomers/SELECTION.tsv; inputs pilot_evidence_2026-11-20/validation50/inputs/02_arrays_<G>.tsv, made by
# code/lm_select.py). Copy of wsl_03_pilot_frozen.sh: same switches (SATCHAIN_SPLIT_EVIDENCE=1 SATCHAIN_SPLIT_MINSUB=0 F1=0 F3=0, detector seeds,
# --pool-low --kmer-rescue all --edge-fix --split-multiples clear), own work dir ~/v49val50f2, --threads 6; output validation50/<G>/. One attempt; no retry.
set -eo pipefail
source ~/mambaforge/etc/profile.d/conda.sh; conda activate assembly; set -u
R=/mnt/f/data/satellite_FISH/satchain_v4.9_2026-11-18; P=$R/pilot_evidence_2026-11-20; SC=/mnt/f/data/SatChain_classify/satchain
W=~/v49val50f2; mkdir -p $W; V=$P/validation50_f2; mkdir -p $V/inputs; cp $P/validation50/inputs/02_arrays_*.tsv $V/inputs/
df -h ~ | tail -1; free -m | sed -n 2p
(cd $SC && md5sum -c $R/run/step03_freeze2_2026-11-21/FROZEN_MD5.txt) || { echo "!! frozen code changed: stop"; exit 4; }
export SATCHAIN_SPLIT_EVIDENCE=1 SATCHAIN_SPLIT_MINSUB=0 SATCHAIN_F1=0 SATCHAIN_F3=0
for G in Mac Gar; do
  L=$W/$G; mkdir -p $L $V/$G; cp $V/inputs/02_arrays_$G.tsv $L/02_satellite_arrays.tsv
  echo "== 03 validation50 $G $(date '+%F %T')"
  SATCHAIN_SEED_UNITS=$R/run/detector_seeds_2026-11-21/seeds_v2_$G.tsv RUN_ID=val50_f2_$G /usr/bin/time -v python3 $SC/03_monomer_copies.py --genome ~/genomes/fClaHyb_${G}_LG.fa --arrays $L/02_satellite_arrays.tsv \
     --tag $G --out $L --threads 6 --min-array-bp 500 --pool-low --kmer-rescue all --sd-big-threads 2 --mem-cap-mb 4000 --edge-fix --split-multiples clear \
     > $V/03_val50_$G.log 2>&1
  grep -E "Elapsed|Maximum resident" $V/03_val50_$G.log
  for f in 03_monomer_copies.tsv 03_array_consensus.tsv 03_array_status.tsv 03_unit_reduction.tsv 03_subunit_slots.tsv 03_rebuild_ledger.tsv 02_satellite_arrays.tsv; do
    [ -e $L/$f ] && cp $L/$f $V/$G/$f
  done
  echo "== copied $G $(date '+%F %T')"
done
echo VALIDATION50_03_F2_DONE
