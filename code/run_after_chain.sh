#!/usr/bin/env bash
# run_after_chain.sh (2026-11-17; v4.9 copy 2026-11-18): numbers (with the tiled-flag rows), comparison with the v4.8 run of record,
# family crosswalk v4.8 -> v4.9. usage: bash code/run_after_chain.sh   (no arguments)
# The detailed v4.9-vs-v4.8 checks (compare_v49_v48.py) run as their own last stage of run_all_v49.sh (after the architecture layer).
# ROOT = parent of the folder holding this script (override SATCHAIN_ROOT); the v4.8 tree (SATCHAIN_V48) is only read.
# v4.8 version of this script compared with v4.7 and the 75 % run of 2026-11-16; v4.9 compares with the v4.8 run of record instead.
set -eo pipefail
V=${SATCHAIN_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd)}
V8=${SATCHAIN_V48:-F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15}; VER=${SATCHAIN_VERSION:-v4.9}; VN=${VER//./}
PY="python -B -E -P"; C=$V/code; mkdir -p $V/run/compare $V/logs
echo "== after-chain: root $V | run $V/run | compared with $V8/run | numbers file $V/run/NUMBERS_$VN.tsv"
SATCHAIN_TILEDFLAG=1 NUMBERS_OUT=$V/run/NUMBERS_$VN.tsv $PY $C/regenerate_numbers_v48.py $V/run > $V/logs/numbers_final.log 2>&1
tail -1 $V/logs/numbers_final.log
SATCHAIN_COMPARE_LABELS=v48,$VN $PY $C/compare_v47_v48.py $V8/run $V/run $V8/run/NUMBERS_v48.tsv $V/run/NUMBERS_$VN.tsv /dev/null $V/run/compare/${VN}_vs_v48_numbers.tsv | tail -1
SATCHAIN_COMPARE_LABELS=v48,$VN $PY $C/family_crosswalk_v47_v48.py $V8/run/cat59 $V/run/cat59 $V/run/compare/family_crosswalk_v48_$VN.tsv | tail -4
echo "after-chain done $(date '+%F %T')"
