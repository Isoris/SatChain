#!/usr/bin/env bash
# run_architecture.sh (2026-11-17, round 2): the whole array architecture layer in one go (annotation / measured / predicted only;
# reads the run, writes <out dir>). usage: bash code/run_architecture.sh <run dir> <out dir>
# one process at a time, each under memguard (1 GB). About 1.5 h in total (profiles ~35 min, levels ~15 min, gallery ~20 min).
# v4.9 copy (2026-11-18): ROOT = parent of the folder holding this script (override SATCHAIN_ROOT); the definitions folder is passed
# explicitly (SATCHAIN_DEFS, default <root>/denovo_final_v49; the scripts' own default is denovo_final_2026-11-17 of the v4.8 tree layout).
# SATCHAIN_ARCH_GALLERIES=0 skips the two galleries (run_all_v49.sh runs them as their own stages).
set -euo pipefail
V=${SATCHAIN_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd)}; RUN=${1:?run dir}; OUT=${2:?out dir}
DEFS=${SATCHAIN_DEFS:-$V/denovo_final_v49}; [ -d "$DEFS/Gar" ] || { echo "definitions folder $DEFS/Gar missing (set SATCHAIN_DEFS)"; exit 2; }
echo "== architecture: root $V | run $RUN | out $OUT | definitions $DEFS"
PY="python -B -E -P $V/code/memguard.py 1000"
$PY arch  -- python -B -E -P $V/code/array_architecture.py "$RUN" "$OUT" --defs "$DEFS"   # loci, features, letters P C V I S R G, sweep
$PY prof  -- python -B -E -P $V/code/array_profiles.py "$OUT"                     # label-free profile, deviation features, de novo types, kind predictor
$PY lev   -- python -B -E -P $V/code/array_levels.py "$OUT" --perm 100            # levels 1-5, unit grammar, unit types, composition as frequency
python -B -E -P $V/code/array_axes.py "$OUT" --defs "$DEFS"                       # axes A-D, membership scores, new classes, mismatch checks, eligibility, Methods text
$PY var   -- python -B -E -P $V/code/array_variability.py "$OUT"                  # part variability per unit shape, local blocks
$PY assoc -- python -B -E -P $V/code/feature_association_graph.py "$OUT"          # round 1: feature association graph
for G in Gar Mac; do $PY mono -- python -B -E -P $V/code/monomer_community_graph.py "$OUT/monomer_graph" --genome $G --level letter --defs "$DEFS"; done
[ "${SATCHAIN_ARCH_GALLERIES:-1}" = 0 ] && { echo "galleries skipped (SATCHAIN_ARCH_GALLERIES=0)"; exit 0; }
$PY gal   -- python -B -E -P $V/code/architecture_gallery.py "$OUT"               # round 1 gallery (summary page per genome + one page per locus)
$PY gal2  -- python -B -E -P $V/code/levels_gallery.py "$OUT"                     # round 2 gallery (levels, profile, membership scores, ambiguous list)
