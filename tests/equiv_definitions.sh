#!/usr/bin/env bash
# equiv_definitions.sh (2026-11-26): "ran and matched". The ORIGINAL v4.9b definition code (C:/satchain_v4.9b_2026-11-22/code, its own
# driver run_definitions.sh) and the v5.0 stages are run on THE SAME input tables, and every output table is compared byte for byte.
# Input = the satellite-lane step-03 tables that fork_split writes from the test tree's untouched step-03 copies (both genomes).
# A difference that is not on the list of intended changes is a bug or an undeclared change.
# usage (Git Bash): bash tests/equiv_definitions.sh <v5.0 test tree, already run to defs5_apply> <work folder>
set -eo pipefail
T=${1:?v5.0 test tree}; E=${2:?work folder}; V5=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W); ORIG=C:/satchain_v4.9b_2026-11-22/code
PY="python -B -P -X utf8"; mkdir -p $E; rm -rf $E/code; cp -r $ORIG $E/code; rm -rf $E/code/__pycache__
echo "== original code: $ORIG -> $E/code ($(ls $E/code | wc -l) files); v5.0 tree $V5; inputs from $T/s03_pristine"
for G in Gar Mac; do
  $PY $V5/code/fork_split.py --genome $G --mode split --pristine $T/s03_pristine/$G --route $T/fork/$G/route_segments.tsv \
      --sat existing=$E/out/fClaHyb_${G}_satellites --sat new=$E/new03_$G --small $E/fork/$G/small_lane --sink $E/fork/$G | tail -1
  cp $T/out/fClaHyb_${G}_satellites/02_satellite_arrays.tsv $T/out/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa.v45 $E/out/fClaHyb_${G}_satellites/
  cp $T/out/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa.v45 $E/out/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa
  cp $T/new03_$G/02_satellite_arrays.tsv $E/new03_$G/
done
mkdir -p $E/satlib
for G in Gar Mac; do sed "s/^>/>${G}|/" $E/out/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa.v45; done > $E/satlib/satlib.fa      # the sed loop of run_all_v49.sh
export SATCHAIN_ROOT=$E PYTHONIOENCODING=utf-8 PYTHONDONTWRITEBYTECODE=1
for G in Gar Mac; do for D in $E/out/fClaHyb_${G}_satellites $E/new03_$G; do
  python -B -E -P F:/data/SatChain_classify/satchain/famnew.py export $G $D $D/class_consensus.fa > /dev/null
  python -B -E -P $E/code/famcirc.py $G $D/class_consensus.fa $E/satlib/satlib.fa $D/famcirc.tsv 3 > /dev/null
done; done
bash $E/code/run_definitions.sh v49 "0 1 2 3 3b 4 5" final > $E/run_definitions_original.log 2>&1 || { echo "!! original run_definitions.sh failed: $E/run_definitions_original.log"; tail -5 $E/run_definitions_original.log; exit 1; }
echo "== original code finished; comparing with the v5.0 outputs in $T"
n=0; d=0
cmpf() { n=$((n+1)); if cmp -s "$1" "$2"; then echo "same      $3"; else d=$((d+1)); echo "DIFFERENT $3   ($(wc -l < "$1") vs $(wc -l < "$2") lines)"; fi; }
{
for G in Gar Mac; do
  cmpf $E/satlib/satlib.fa $T/satlib/satlib.fa "satlib/satlib.fa"
  for S in out/fClaHyb_${G}_satellites new03_$G; do for f in class_consensus.fa famcirc.tsv famnew_set.tsv 03_monomer_copies.tsv; do [ -e $E/$S/$f ] && cmpf $E/$S/$f $T/$S/$f "$S/$f"; done; done
  cmpf $E/new03_$G/famnew.tsv $T/new03_$G/famnew.tsv "new03_$G/famnew.tsv"
  cmpf $E/out/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa $T/out/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa "out/.../04_satellite_family_consensuses.fa (after defs5)"
  cmpf $E/denovo_graph_v49/$G/support.tsv $T/denovo_graph_v50/$G/support.tsv "defs0 support.tsv $G"
  for f in $(cd $E/denovo_v3_v49/$G && ls *.tsv *.fa 2>/dev/null); do cmpf $E/denovo_v3_v49/$G/$f $T/denovo_v3_v50/$G/$f "defs1 $G/$f"; done
  for f in $(cd $E/gapcut_v49/$G && ls *.tsv 2>/dev/null); do cmpf $E/gapcut_v49/$G/$f $T/gapcut_v50/$G/$f "defs2 $G/$f"; done
  for f in $(cd $E/denovo_final_v49/$G && ls *.tsv *.fa 2>/dev/null); do cmpf $E/denovo_final_v49/$G/$f $T/denovo_final_v50/$G/$f "defs3-5 $G/$f"; done
done
cmpf $E/run_inputs/hand_decisions_v49.tsv $T/run_inputs/hand_decisions_mapped.tsv "hand decisions mapped"
echo "== $n files compared, $d different"
} | sort -u | tee $E/EQUIVALENCE_definitions.txt
