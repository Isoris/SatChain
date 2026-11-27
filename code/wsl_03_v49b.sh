#!/usr/bin/env bash
# wsl_03_v49b.sh (2026-11-22, SatChain v4.9b production, PREPARED, NOT LAUNCHED): step 03 + 03c in WSL for the v4.9b tree on D:.
# Derived from satchain_v4.8_fresh_2026-11-15/code/wsl_03_v49.sh (v4.9 run) and code/wsl_03_pilot_frozen2.sh (freeze-2 pilot).
# Differences to wsl_03_v49.sh:
#   - root T = this tree (D:), never F:. The F: trees (v4.8, v4.9, SatChain_classify) are only read.
#   - pipeline code from F:/data/SatChain_classify/satchain; FROZEN_MD5 (freeze 2, copy in run/step03_freeze2/) is verified before EVERY
#     step-03 and 03c call; stop on mismatch (exit 4). The seed table md5 (run/detector_seeds/SEEDS_MD5.txt) is verified too.
#   - switches exported explicitly: SATCHAIN_SPLIT_EVIDENCE=1 SATCHAIN_SPLIT_MINSUB=0 SATCHAIN_F1=0 SATCHAIN_F3=0
#     SATCHAIN_SEED_UNITS=<T>/run/detector_seeds/seeds_v2_<G>.tsv (RISKS A4, review findings 1-2).
#   - fresh WSL work dir ~/v49b: refuses to start when it holds a checkpoint of another release or one made under other switches
#     (RISKS blocker 4); the switches are recorded in ~/v49b/SWITCHES_v49b.txt and in logs/LAUNCH_v49b_03_<set>_<date>.txt.
#   - refuses to start when another 03_monomer_copies.py process runs.
#   - 02 tables read from the tree (copies of the v4.8 arrays of record, md5 checked by the preflight).
#   - 03c_architecture.py (metadata) after step 03 of each haplotype; 03_architecture.tsv copied with the 03 tables.
#   - after each haplotype: gate g03 (code/gates_v49b.py); FAIL stops the launcher (V49B_ACCEPT=<item ids> accepts named items).
#   - python3 -B: no __pycache__ written into F:/data/SatChain_classify.
# Same 03 options as v4.9: --min-array-bp 500 --pool-low --kmer-rescue all --sd-big-threads 2 --edge-fix --split-multiples clear,
# THREADS=8, CAP (mem cap MB) default 3000 (v4.9 Mac resume; pilot peak 1.9 GB).
# usage (Git Bash, author's go only):
#   MSYS_NO_PATHCONV=1 wsl.exe -e bash /mnt/c/satchain_v4.9b_2026-11-22/code/wsl_03_v49b.sh sat [Gar|Mac|both] >> C:/satchain_v4.9b_2026-11-22/logs/wsl_03_v49b_sat_driver.log 2>&1
#   MSYS_NO_PATHCONV=1 wsl.exe -e bash /mnt/c/satchain_v4.9b_2026-11-22/code/wsl_03_v49b.sh new [Gar|Mac|both] >> .../logs/wsl_03_v49b_new_driver.log 2>&1
#   only 03c again on finished step-03 output: ... wsl_03_v49b.sh 03c-sat|03c-new [Gar|Mac|both]
# resume after an interruption: the SAME command (checkpoint of 03; switches must be identical, else refused). Do not edit code in between.
set -eo pipefail
source ~/mambaforge/etc/profile.d/conda.sh; conda activate assembly; set -u
T=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)                       # /mnt/c/satchain_v4.9b_2026-11-22
SC=/mnt/f/data/SatChain_classify/satchain; FA=/mnt/f/data/fClaHyb_func_annotation_v1.0
MODE=${1:?usage: wsl_03_v49b.sh sat|new|03c-sat|03c-new [Gar|Mac|both]}; WHICH=${2:-both}
case $MODE in sat|new) SET=$MODE; DO03=1;; 03c-sat|03c-new) SET=${MODE#03c-}; DO03=0;; *) echo "bad mode $MODE"; exit 2;; esac
case $WHICH in both) GS="Gar Mac";; Gar|Mac) GS=$WHICH;; *) echo "bad haplotype $WHICH"; exit 2;; esac
case $T in /mnt/f/*) echo "!! tree on F: ($T): refused (outputs go to D:)"; exit 3;; esac
RELEASE=v4.9b_2026-11-22; W=~/v49b; SWF=$W/SWITCHES_v49b.txt
THREADS=${THREADS:-8}; CAP=${CAP:-3000}
SW="--edge-fix --split-multiples clear"
FROZEN=$T/run/step03_freeze2/FROZEN_MD5.txt; SEEDMD5=$T/run/detector_seeds/SEEDS_MD5.txt
export PYTHONDONTWRITEBYTECODE=1 SATCHAIN_SPLIT_EVIDENCE=1 SATCHAIN_SPLIT_MINSUB=0 SATCHAIN_F1=0 SATCHAIN_F3=0
PY="python3 -B"
mkdir -p $T/logs ~/genomes
echo "== v4.9b $MODE ($GS) root $T $(date '+%F %T')"; df -h ~ | tail -1; free -m | sed -n 2p

check_frozen() { (cd $SC && md5sum --quiet -c $FROZEN) || { echo "!! FROZEN_MD5 mismatch in $SC (freeze 2): stop"; exit 4; }
                 (cd $T/run/detector_seeds && md5sum --quiet -c $SEEDMD5) || { echo "!! seed table md5 mismatch: stop"; exit 4; }; }
check_frozen
if pgrep -f "[0]3_monomer_copies[.]py" > /dev/null; then echo "!! a 03_monomer_copies.py process is running in WSL: stop"; pgrep -af "[0]3_monomer_copies[.]py"; exit 5; fi
AVD=$(df -Pm $T | awk 'NR==2{print $4}'); [ "$AVD" -ge 4000 ] || { echo "!! less than 4 GB free on the tree disk ($AVD MB): stop"; exit 3; }
AVH=$(df -Pm ~ | awk 'NR==2{print $4}'); [ "$AVH" -ge 8000 ] || { echo "!! less than 8 GB free in WSL home ($AVH MB): stop"; exit 3; }

# switches record (one per work dir); checkpoint of another release or other switches -> refuse
switches_text() { echo "RELEASE=$RELEASE"; echo "TREE=$T"; echo "SATCHAIN_SPLIT_EVIDENCE=$SATCHAIN_SPLIT_EVIDENCE"; echo "SATCHAIN_SPLIT_MINSUB=$SATCHAIN_SPLIT_MINSUB"
  echo "SATCHAIN_F1=$SATCHAIN_F1"; echo "SATCHAIN_F3=$SATCHAIN_F3"; echo "SATCHAIN_SEED_UNITS=$T/run/detector_seeds/seeds_v2_<G>.tsv"
  echo "OPTIONS=--min-array-bp 500 --pool-low --kmer-rescue all --sd-big-threads 2 $SW"; echo "FROZEN:"; cat $FROZEN; echo "SEEDS:"; cat $SEEDMD5; }
mkdir -p $W
if [ -e $SWF ]; then
  if ! diff -q <(switches_text) $SWF > /dev/null; then echo "!! $SWF records other switches / release / code: refused (RISKS A4)"; diff <(switches_text) $SWF; exit 6; fi
else
  n=$(find $W -name .03_done_arrays.txt 2>/dev/null | wc -l)
  [ "$n" = 0 ] || { echo "!! $W holds $n step-03 checkpoint(s) without $SWF (another release?): refused"; exit 6; }
  switches_text > $SWF
fi
LAUNCH=$T/logs/LAUNCH_v49b_03_${MODE}_$(date +%F).txt
{ echo "launch $(date '+%F %T') mode $MODE haplotypes $GS host $(hostname) threads $THREADS cap $CAP"; switches_text; echo "sha256 of frozen files:"; (cd $SC && sha256sum 03_monomer_copies.py v49_fixes.py kmer_rescue.py unit_reduction.py 56_path_hmm.py 03c_architecture.py faidx_fast.py faidx_lite.py); } >> $LAUNCH

for G in $GS; do
  for f in fClaHyb_${G}_LG.fa fClaHyb_${G}_LG.fa.fai; do
    [ -s ~/genomes/$f ] && [ ~/genomes/$f -nt $FA/fClaHyb_$G/fClaHyb_${G}_genome/$f ] || cp $FA/fClaHyb_$G/fClaHyb_${G}_genome/$f ~/genomes/
  done
  if [ $SET = sat ]; then DEST=$T/out/fClaHyb_${G}_satellites; else DEST=$T/new03_$G; fi
  A=$DEST/02_satellite_arrays.tsv; [ -s $A ] || { echo "!! missing $A"; exit 3; }
  L=$W/${SET}_$G; mkdir -p $L; [ -s $L/02_satellite_arrays.tsv ] && cmp -s $A $L/02_satellite_arrays.tsv || cp $A $L/02_satellite_arrays.tsv
  SEED=$T/run/detector_seeds/seeds_v2_$G.tsv
  if [ $DO03 = 1 ]; then
    check_frozen
    echo "== 03 $SET $G $(date '+%F %T') ($(($(wc -l < $A) - 1)) arrays) seeds $SEED"
    SATCHAIN_SEED_UNITS=$SEED RUN_ID=v49b_${SET}_$G /usr/bin/time -v $PY $SC/03_monomer_copies.py --genome ~/genomes/fClaHyb_${G}_LG.fa --arrays $L/02_satellite_arrays.tsv \
       --tag $G --out $L --threads $THREADS --min-array-bp 500 --pool-low --kmer-rescue all --sd-big-threads 2 --mem-cap-mb $CAP $SW \
       >> $T/logs/03_${SET}_$G.log 2>&1
    tail -4 $T/logs/03_${SET}_$G.log | head -2; grep -E "Elapsed|Maximum resident" $T/logs/03_${SET}_$G.log | tail -2
    NF=$(awk -F'\t' 'NR>1 && $5 ~ /^(FAILED|NOT_PROCESSED)/' $L/03_array_status.tsv | wc -l)
    [ "$NF" = 0 ] || { echo "!! $NF arrays FAILED or NOT_PROCESSED in $SET $G: rerun the same command to retry them (stop)"; exit 7; }
  fi
  check_frozen
  echo "== 03c $SET $G $(date '+%F %T')"
  if $PY $SC/03c_architecture.py --genome ~/genomes/fClaHyb_${G}_LG.fa --out $L > $T/logs/03c_${SET}_$G.log 2>&1; then echo "03c ok"
  else echo "!! 03c failed for $SET $G (metadata; see logs/03c_${SET}_$G.log; rerun with mode 03c-$SET $G). Step-03 tables are still copied."; fi
  for f in 03_monomer_copies.tsv 03_array_consensus.tsv 03_array_status.tsv 03_decomposition_iterations.tsv 03_rebuild_ledger.tsv 03k_candidates.tsv 03k_library.tsv \
           03_unit_reduction.tsv 03_subunit_slots.tsv 03_architecture.tsv; do
    [ -e $L/$f ] && cp $L/$f $DEST/$f
  done
  cp $SWF $DEST/SWITCHES_v49b.txt
  echo "== copied $SET $G to $DEST $(date '+%F %T')"
  $PY $T/code/gates_v49b.py g03 --tree $T --set $SET --genome $G || { echo "!! gate g03 $SET $G FAILED: stop (see logs/gate_g03_${SET}_$G.txt)"; exit 8; }
done
ok=1; for G in Gar Mac; do [ $SET = sat ] && D=$T/out/fClaHyb_${G}_satellites || D=$T/new03_$G
  [ -s $D/03_array_status.tsv ] && [ -s $D/SWITCHES_v49b.txt ] || ok=0; done
[ $ok = 1 ] && echo WSL03_V49_${SET}_DONE v4.9b $MODE $GS || echo "== set $SET: not both haplotypes finished yet (no DONE line)"
