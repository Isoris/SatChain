#!/usr/bin/env bash
# wsl_03_patch_v50.sh (SatChain v5.0, 2026-12-04, lane WL45 L13; author decision WL45.RESTART.SCOPE): step 03 + 03c for ONE genome and ONE array
# set on a SUBSET of the 02 table, in WSL. Called by the driver (stage s03_patch_run) with every path as an argument.
# It is wsl_03_v50.sh with a subset: the same frozen code (md5 list verified before every 03 and 03c call), the same switches and OPTIONS (from
# config/selected_configuration.toml through step03_config.py, which refuses when the code, a default or the approval differs), the same
# RUN_ID <release>_<set>_<genome>, the same genome copy in WSL, THREADS and CAP from the environment with the same defaults. Step 03 keeps no
# state across arrays (lane WL45 L10), so the rows of an array computed here are the rows a full run gives for it.
# wsl_03_v50.sh itself is NOT changed: it is part of the fingerprint of the finished step-03 units.
# Differences from wsl_03_v50.sh:
#   - the work dir is per run root, label, set and genome; it carries PATCH_GUARD.txt (label, md5 of the subset 02 table, the SWITCHES text):
#     a work dir with another guard is refused, so a checkpoint of other arrays or other seeds is never resumed;
#   - the WSL genome copy is compared with the FASTA of the run by md5 (once per patch work root and genome);
#   - a subset without arrays writes only the done file;
#   - the destination is a folder of the patch work area (never s03_pristine: a destination with that name is refused).
# labels: affected = the arrays to patch, with the FRESH seed table | control = unaffected arrays with the seed table step 03 USED (gate g03patch
# compares them with the pristine rows) | repeat = two or three affected arrays a second time (gate g03patch: same rows as 'affected').
# usage: wsl_03_patch_v50.sh <label: affected|control|repeat> <set: sat|new> <genome id> <genome fasta> <subset 02 table> <dest folder> <seed table or -> <code dir> <release> <run root>
# environment: THREADS (8), CAP (mem cap MB, 3000), SATCHAIN_WSL_WORK (default ~/satchain_work), SATCHAIN_CONDA_ENV (assembly)
set -eo pipefail
source ~/mambaforge/etc/profile.d/conda.sh; conda activate "${SATCHAIN_CONDA_ENV:-assembly}"; set -u
LABEL=${1:?label}; SET=${2:?set}; G=${3:?genome}; FA=${4:?fasta}; A=${5:?subset 02 table}; DEST=${6:?dest}; SEED=${7:?seed table or -}; SC=${8:?code dir}; RELEASE=${9:?release}; RUNROOT=${10:?run root}
case $LABEL in affected|control|repeat) ;; *) echo "bad label $LABEL"; exit 2;; esac
case $SET in sat|new) ;; *) echo "bad set $SET"; exit 2;; esac
case "$DEST" in *s03_pristine*) echo "!! the destination $DEST names the pristine folder: refused"; exit 2;; esac
THREADS=${THREADS:-8}; CAP=${CAP:-3000}
DONEF=$DEST/PATCH_RUN_DONE.txt
[ -s "$A" ] || { echo "!! missing subset 02 table $A"; exit 3; }
NARR=$(($(wc -l < "$A") - 1)); AMD5=$(md5sum "$A" | cut -d' ' -f1)
echo "== v5.0 step 03 PATCH $LABEL set $SET genome $G $(date '+%F %T'): $NARR arrays"
mkdir -p "$DEST"; rm -f "$DONEF"
if [ "$NARR" -le 0 ]; then
  { echo "label=$LABEL"; echo "set=$SET"; echo "genome=$G"; echo "arrays=0"; echo "subset_02_md5=$AMD5"; echo "note=no array in this subset: step 03 was not called"; echo "finished=$(date '+%F %T')"; } > "$DONEF"
  echo "WSL03_PATCH_${LABEL}_${SET}_${G}_DONE $RELEASE (no array)"; exit 0
fi
CFG=$(python3 -B "$SC/step03_config.py" env --code "$SC" --run-root "$RUNROOT") || { echo "!! the selected configuration of step 03 refuses this run: stop"; exit 11; }
eval "$CFG"; unset SATCHAIN_SD_CACHE || true
for t in "dp_md5:$TOOL_DP_MD5:build/bin/dp" "model_md5:$TOOL_MODEL_MD5:models/ont_logreg_model.txt"; do IFS=: read -r tn tm tf <<< "$t"; [ -n "$tm" ] || continue
  now=$(md5sum "$(python3 -B -c 'import stringdecomposer,os;print(os.path.dirname(os.path.abspath(stringdecomposer.__file__)))')/$tf" | cut -d" " -f1); [ "$now" = "$tm" ] || { echo "!! StringDecomposer $tn is $now, the record says $tm: stop"; exit 11; }; done
WROOT=${SATCHAIN_WSL_WORK:-$HOME/satchain_work}/$RELEASE/cfg_${CONFIG_NAME}_${CONFIG_FP:0:12}/patch_$(basename "$RUNROOT")
W=$WROOT/${LABEL}_${SET}_$G; SWF=$W/SWITCHES_v50.txt; GUARD=$W/PATCH_GUARD.txt
FROZEN=$SC/step03_freeze/FROZEN_MD5_v50.txt
export PYTHONDONTWRITEBYTECODE=1
PY="python3 -B"; mkdir -p "$W" ~/genomes
df -h ~ | tail -1; free -m | sed -n 2p
[ -s "$FA" ] && [ -s "$FA.fai" ] || { echo "!! missing genome FASTA or its .fai: $FA"; exit 3; }
check_frozen() { (cd "$SC" && md5sum --quiet -c "$FROZEN") || { echo "!! FROZEN_MD5 mismatch in $SC (freeze 2): stop"; exit 4; }; }
check_frozen
SEEDMD5=none; if [ "$SEED" != - ]; then [ -s "$SEED" ] || { echo "!! seed table $SEED missing"; exit 3; }; SEEDMD5=$(md5sum "$SEED" | cut -d' ' -f1); fi
if pgrep -f "[0]3_monomer_copies[.]py" > /dev/null; then echo "!! a 03_monomer_copies.py process is running in WSL: stop"; pgrep -af "[0]3_monomer_copies[.]py"; exit 5; fi
AVH=$(df -Pm ~ | awk 'NR==2{print $4}'); [ "$AVH" -ge 8000 ] || { echo "!! less than 8 GB free in WSL home ($AVH MB): stop"; exit 3; }
# the SWITCHES text is the one of wsl_03_v50.sh, line for line (gate g03 and the splice read it)
switches_text() { echo "RELEASE=$RELEASE"; echo "GENOME=$G"; echo "SET=$SET"; echo "CONFIG=$CONFIG_NAME"; echo "CONFIG_FINGERPRINT=$CONFIG_FP"
  for k in $SWITCH_KEYS; do echo "$k=${!k}"; done; echo "SATCHAIN_SEED_UNITS=$SEED"; echo "SEED_MD5=$SEEDMD5"
  echo "OPTIONS=$S03_OPTIONS"; echo "FROZEN:"; cat "$FROZEN"; }
guard_text() { echo "LABEL=$LABEL"; echo "SUBSET_02_MD5=$AMD5"; echo "ARRAYS=$NARR"; switches_text; }
if [ -e "$GUARD" ]; then
  if ! diff -q <(guard_text) "$GUARD" > /dev/null; then echo "!! $GUARD records another subset / switches / release / code / seeds: refused (remove $W to compute this subset again)"; diff <(guard_text) "$GUARD" || true; exit 6; fi
else
  n=$(find "$W" -name .03_done_arrays.txt 2>/dev/null | wc -l)
  [ "$n" = 0 ] || { echo "!! $W holds a step-03 checkpoint without $GUARD: refused"; exit 6; }
  guard_text > "$GUARD"; switches_text > "$SWF"
fi
LF=~/genomes/$(basename "$FA")
for f in "$FA" "$FA.fai"; do l=~/genomes/$(basename "$f"); [ -s "$l" ] && [ "$l" -nt "$f" ] || cp "$f" ~/genomes/; done
# the WSL genome copy must be the FASTA of the run (md5; kept per patch work root and genome, made again when a file is newer than the record)
MC=$WROOT/fasta_md5_$G.txt
if [ ! -s "$MC" ] || [ "$LF" -nt "$MC" ] || [ "$FA" -nt "$MC" ] || [ "$LF.fai" -nt "$MC" ] || [ "$FA.fai" -nt "$MC" ]; then
  { md5sum "$LF" | cut -d' ' -f1; md5sum "$FA" | cut -d' ' -f1; md5sum "$LF.fai" | cut -d' ' -f1; md5sum "$FA.fai" | cut -d' ' -f1; } > "$MC"
fi
[ "$(sed -n 1p "$MC")" = "$(sed -n 2p "$MC")" ] && [ "$(sed -n 3p "$MC")" = "$(sed -n 4p "$MC")" ] || { echo "!! the WSL genome copy $LF differs from $FA (md5 in $MC): stop"; rm -f "$MC"; exit 3; }
FAMD5=$(sed -n 2p "$MC")
[ -s "$W/02_satellite_arrays.tsv" ] && cmp -s "$A" "$W/02_satellite_arrays.tsv" || cp "$A" "$W/02_satellite_arrays.tsv"
check_frozen
echo "== 03 $LABEL $SET $G $(date '+%F %T') ($NARR arrays) seeds $SEED md5 $SEEDMD5 threads $THREADS cap $CAP"
if [ "$SEED" != - ]; then export SATCHAIN_SEED_UNITS=$SEED; else unset SATCHAIN_SEED_UNITS || true; fi
T0=$(date +%s)
RUN_ID=${RELEASE}_${SET}_$G /usr/bin/time -v $PY "$SC/03_monomer_copies.py" --genome "$LF" --arrays "$W/02_satellite_arrays.tsv" \
   --tag "$G" --out "$W" --threads "$THREADS" --mem-cap-mb "$CAP" $S03_OPTIONS
NF=$(awk -F'\t' 'NR>1 && $5 ~ /^(FAILED|NOT_PROCESSED)/' "$W/03_array_status.tsv" | wc -l)
[ "$NF" = 0 ] || { echo "!! $NF arrays FAILED or NOT_PROCESSED in $LABEL $SET $G: run the same command again to retry them (stop)"; exit 7; }
check_frozen
echo "== 03c $LABEL $SET $G $(date '+%F %T')"
$PY "$SC/03c_architecture.py" --genome "$LF" --out "$W" || { echo "!! 03c failed for $LABEL $SET $G: stop"; exit 9; }
T1=$(date +%s)
for f in 02_satellite_arrays.tsv 03_monomer_copies.tsv 03_array_consensus.tsv 03_array_status.tsv 03_decomposition_iterations.tsv 03_rebuild_ledger.tsv 03k_candidates.tsv 03k_library.tsv \
         03_unit_reduction.tsv 03_subunit_slots.tsv 03_architecture.tsv 03_profile.tsv; do
  rm -f "$DEST/$f"; [ -e "$W/$f" ] && cp "$W/$f" "$DEST/$f"
done
cp "$SWF" "$DEST/SWITCHES_v50.txt"; cp "$GUARD" "$DEST/PATCH_GUARD.txt"
(cd "$DEST" && md5sum 0*.tsv > MANIFEST_step03.md5)
{ echo "label=$LABEL"; echo "set=$SET"; echo "genome=$G"; echo "arrays=$NARR"; echo "subset_02_md5=$AMD5"; echo "seed_table=$SEED"; echo "seed_md5=$SEEDMD5"; echo "fasta=$FA"; echo "fasta_md5=$FAMD5"
  echo "run_id=${RELEASE}_${SET}_$G"; echo "threads=$THREADS"; echo "cap_mb=$CAP"; echo "config=$CONFIG_NAME"; echo "config_fingerprint=$CONFIG_FP"; echo "work_dir=$W"; echo "seconds_03_and_03c=$((T1 - T0))"; echo "finished=$(date '+%F %T')"; } > "$DONEF"
echo "WSL03_PATCH_${LABEL}_${SET}_${G}_DONE $RELEASE $(date '+%F %T') ($((T1 - T0)) s)"
