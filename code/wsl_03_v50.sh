#!/usr/bin/env bash
# wsl_03_v50.sh (SatChain v5.0, 2026-11-25): step 03 + 03c for ONE genome and ONE array set, in WSL. Called by the driver
# (code/satchain_v5.py, stages s03_sat / s03_new) with every path as an argument: no species name and no tree path in this file.
# Derived from wsl_03_v49b.sh (2026-11-22). The step-03 code is FROZEN (freeze 2): the md5 list is verified before every 03 and 03c
# call and the launcher stops on a mismatch. v5.0 also verifies faidx_fast.py and faidx_lite.py, which step 03 imports but the v4.9b
# list did not cover (review G1 no. 1): their md5 are in code/step03_freeze/FROZEN_MD5_v50.txt next to the six frozen entries.
# 2026-12-03: every step-03 option and switch comes from config/selected_configuration.toml through step03_config.py, which refuses when the
# code, a default or the approval differs (configuration L; the options of configuration B are in step03_defaults.py CONFIG_B). A
# development run root (DEVELOPMENT_RUN_ROOT.txt) is the only exception. No cache of decomposition rows (SATCHAIN_SD_CACHE is unset).
# Resume safety (RISKS A3, A4; review G1 no. 8): step 03's own checkpoint fingerprint does not cover the switches or the seed table, so the
# work dir carries SWITCHES_v50.txt (release, switches, md5 of the frozen files and of the seed table); a work dir with another record is
# refused. The work dir is per release, genome and set. Step 03 renames 04_* files in its --out folder to *.stale: the work dir holds
# only the 02 table, never a pinned input.
# usage: wsl_03_v50.sh <mode: run|03c> <set: sat|new> <genome id> <genome fasta> <02 table> <dest folder (pristine)> <seed table or -> <code dir> <release> <run root>
# environment: THREADS (8), CAP (mem cap MB, 3000), SATCHAIN_WSL_WORK (default ~/satchain_work), SATCHAIN_CONDA_ENV (assembly)
set -eo pipefail
source ~/mambaforge/etc/profile.d/conda.sh; conda activate "${SATCHAIN_CONDA_ENV:-assembly}"; set -u
MODE=${1:?mode}; SET=${2:?set}; G=${3:?genome}; FA=${4:?fasta}; A=${5:?02 table}; DEST=${6:?dest}; SEED=${7:?seed table or -}; SC=${8:?code dir}; RELEASE=${9:?release}; RUNROOT=${10:?run root}
case $MODE in run) DO03=1;; 03c) DO03=0;; *) echo "bad mode $MODE"; exit 2;; esac
case $SET in sat|new) ;; *) echo "bad set $SET"; exit 2;; esac
THREADS=${THREADS:-8}; CAP=${CAP:-3000}
CFG=$(python3 -B "$SC/step03_config.py" env --code "$SC" --run-root "$RUNROOT") || { echo "!! the selected configuration of step 03 refuses this run: stop"; exit 11; }
eval "$CFG"; unset SATCHAIN_SD_CACHE || true
for t in "dp_md5:$TOOL_DP_MD5:build/bin/dp" "model_md5:$TOOL_MODEL_MD5:models/ont_logreg_model.txt"; do IFS=: read -r tn tm tf <<< "$t"; [ -n "$tm" ] || continue
  now=$(md5sum "$(python3 -B -c 'import stringdecomposer,os;print(os.path.dirname(os.path.abspath(stringdecomposer.__file__)))')/$tf" | cut -d" " -f1); [ "$now" = "$tm" ] || { echo "!! StringDecomposer $tn is $now, the record says $tm: stop"; exit 11; }; done
# the work dir carries the configuration: a checkpoint of another configuration (or the v5.0 work dirs of configuration B) can never be resumed
W=${SATCHAIN_WSL_WORK:-$HOME/satchain_work}/$RELEASE/cfg_${CONFIG_NAME}_${CONFIG_FP:0:12}/${SET}_$G; SWF=$W/SWITCHES_v50.txt
FROZEN=$SC/step03_freeze/FROZEN_MD5_v50.txt
export PYTHONDONTWRITEBYTECODE=1
PY="python3 -B"; mkdir -p "$W" "$DEST" ~/genomes
echo "== v5.0 step 03 $MODE set $SET genome $G $(date '+%F %T')"; df -h ~ | tail -1; free -m | sed -n 2p
[ -s "$A" ] || { echo "!! missing 02 table $A"; exit 3; }
[ -s "$FA" ] && [ -s "$FA.fai" ] || { echo "!! missing genome FASTA or its .fai: $FA"; exit 3; }
check_frozen() { (cd "$SC" && md5sum --quiet -c "$FROZEN") || { echo "!! FROZEN_MD5 mismatch in $SC (freeze 2): stop"; exit 4; }; }
check_frozen
SEEDMD5=none; if [ "$SEED" != - ]; then [ -s "$SEED" ] || { echo "!! seed table $SEED missing"; exit 3; }; SEEDMD5=$(md5sum "$SEED" | cut -d' ' -f1); fi
if pgrep -f "[0]3_monomer_copies[.]py" > /dev/null; then echo "!! a 03_monomer_copies.py process is running in WSL: stop"; pgrep -af "[0]3_monomer_copies[.]py"; exit 5; fi
AVH=$(df -Pm ~ | awk 'NR==2{print $4}'); [ "$AVH" -ge 8000 ] || { echo "!! less than 8 GB free in WSL home ($AVH MB): stop"; exit 3; }
switches_text() { echo "RELEASE=$RELEASE"; echo "GENOME=$G"; echo "SET=$SET"; echo "CONFIG=$CONFIG_NAME"; echo "CONFIG_FINGERPRINT=$CONFIG_FP"
  for k in $SWITCH_KEYS; do echo "$k=${!k}"; done; echo "SATCHAIN_SEED_UNITS=$SEED"; echo "SEED_MD5=$SEEDMD5"
  echo "OPTIONS=$S03_OPTIONS"; echo "FROZEN:"; cat "$FROZEN"; }
if [ -e "$SWF" ]; then
  if ! diff -q <(switches_text) "$SWF" > /dev/null; then echo "!! $SWF records other switches / release / code / seeds: refused"; diff <(switches_text) "$SWF" || true; exit 6; fi
else
  n=$(find "$W" -name .03_done_arrays.txt 2>/dev/null | wc -l)
  [ "$n" = 0 ] || { echo "!! $W holds a step-03 checkpoint without $SWF (another release?): refused"; exit 6; }
  switches_text > "$SWF"
fi
LF=~/genomes/$(basename "$FA")
for f in "$FA" "$FA.fai"; do l=~/genomes/$(basename "$f"); [ -s "$l" ] && [ "$l" -nt "$f" ] || cp "$f" ~/genomes/; done
[ -s "$W/02_satellite_arrays.tsv" ] && cmp -s "$A" "$W/02_satellite_arrays.tsv" || cp "$A" "$W/02_satellite_arrays.tsv"
if [ $DO03 = 1 ]; then
  check_frozen
  echo "== 03 $SET $G $(date '+%F %T') ($(($(wc -l < "$A") - 1)) arrays) seeds $SEED"
  if [ "$SEED" != - ]; then export SATCHAIN_SEED_UNITS=$SEED; else unset SATCHAIN_SEED_UNITS || true; fi
  RUN_ID=${RELEASE}_${SET}_$G /usr/bin/time -v $PY "$SC/03_monomer_copies.py" --genome "$LF" --arrays "$W/02_satellite_arrays.tsv" \
     --tag "$G" --out "$W" --threads "$THREADS" --mem-cap-mb "$CAP" $S03_OPTIONS
  NF=$(awk -F'\t' 'NR>1 && $5 ~ /^(FAILED|NOT_PROCESSED)/' "$W/03_array_status.tsv" | wc -l)
  [ "$NF" = 0 ] || { echo "!! $NF arrays FAILED or NOT_PROCESSED in $SET $G: run the same command again to retry them (stop)"; exit 7; }
fi
check_frozen
echo "== 03c $SET $G $(date '+%F %T')"
$PY "$SC/03c_architecture.py" --genome "$LF" --out "$W" || { echo "!! 03c failed for $SET $G (metadata of the fork stage): stop; rerun with mode 03c"; exit 9; }
for f in 02_satellite_arrays.tsv 03_monomer_copies.tsv 03_array_consensus.tsv 03_array_status.tsv 03_decomposition_iterations.tsv 03_rebuild_ledger.tsv 03k_candidates.tsv 03k_library.tsv \
         03_unit_reduction.tsv 03_subunit_slots.tsv 03_architecture.tsv 03_profile.tsv; do
  [ -e "$W/$f" ] && cp "$W/$f" "$DEST/$f"
done
cp "$SWF" "$DEST/SWITCHES_v50.txt"
(cd "$DEST" && md5sum 0*.tsv > MANIFEST_step03.md5)
echo "WSL03_V50_${SET}_${G}_DONE $RELEASE $(date '+%F %T')"
