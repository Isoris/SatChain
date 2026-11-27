#!/usr/bin/env bash
# second resume 2026-11-24 (paused for drive unplug during assoc): steps assoc, mono Gar, mono Mac, gal, gal2. prof, lev, axes, var are DONE.
# usage: bash code/run_architecture_resume_2026-11-24.sh <out dir>   (same steps and arguments as run_architecture.sh from 'prof' on)
set -euo pipefail
V=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd); OUT=${1:?out dir}; DEFS=${SATCHAIN_DEFS:-$V/denovo_final_v49}
PY="python -E -P $V/code/memguard.py ${MEMGUARD_MB:-1000}"
$PY assoc -- python -E -P $V/code/feature_association_graph.py "$OUT"
for G in Gar Mac; do $PY mono -- python -E -P $V/code/monomer_community_graph.py "$OUT/monomer_graph" --genome $G --level letter --defs "$DEFS"; done
$PY gal   -- python -E -P $V/code/architecture_gallery.py "$OUT"
$PY gal2  -- python -E -P $V/code/levels_gallery.py "$OUT"
echo RESUME_DONE
