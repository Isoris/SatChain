#!/usr/bin/env bash
# resume of run_architecture.sh after the 'arch' step (array_architecture.py done) when memguard killed 'prof' (1000 MB limit, low free RAM).
# usage: bash code/run_architecture_resume_2026-11-24.sh <out dir>   (same steps and arguments as run_architecture.sh from 'prof' on)
set -euo pipefail
V=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd); OUT=${1:?out dir}; DEFS=${SATCHAIN_DEFS:-$V/denovo_final_v49}
PY="python -E -P $V/code/memguard.py ${MEMGUARD_MB:-1000}"
$PY prof  -- python -E -P $V/code/array_profiles.py "$OUT"
$PY lev   -- python -E -P $V/code/array_levels.py "$OUT" --perm 100
python -E -P $V/code/array_axes.py "$OUT" --defs "$DEFS"
$PY var   -- python -E -P $V/code/array_variability.py "$OUT"
$PY assoc -- python -E -P $V/code/feature_association_graph.py "$OUT"
for G in Gar Mac; do $PY mono -- python -E -P $V/code/monomer_community_graph.py "$OUT/monomer_graph" --genome $G --level letter --defs "$DEFS"; done
$PY gal   -- python -E -P $V/code/architecture_gallery.py "$OUT"
$PY gal2  -- python -E -P $V/code/levels_gallery.py "$OUT"
echo RESUME_DONE
