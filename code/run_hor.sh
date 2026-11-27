#!/usr/bin/env bash
# run_hor.sh (2026-11-25): HOR stage, placed AFTER stage F (53 / 53b segmentation and topology; itself after 56 and the catalogue),
# where v4.6 put the higher-order reading. satDNA path only: satellite runs with unit >= 100 bp and >= 40 confident copies.
#   hor01 runs + copies  ->  hor02 lag (62, decides)  ->  hor02 mine (65, cross-check)  ->  hor03 merge (+ 53b topology, step-03 split)
# Reads <run>/cat59, <run>/cat53/o2, the step-03 tables of <tree> and the genome FASTA; writes only <dest>. 62 / 65 are the unchanged
# repo scripts. Resumable.  Annotation layer: nothing here changes runs, families or the catalogue.
# usage: bash code/run_hor.sh [Gar Mac]        env: SATCHAIN_HOR_RUN (<root>/run), SATCHAIN_HOR_TREE (<root>), SATCHAIN_HOR_DEST (<run>/hor)
#        also as the opt-in stage 'hor' of run_all_v49.sh (after F):  SATCHAIN_HOR=1 bash code/run_all_v49.sh hor
set -eo pipefail
V=${SATCHAIN_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd)}; C=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -W 2>/dev/null || pwd)
RUN=${SATCHAIN_HOR_RUN:-$V/run}; TREE=${SATCHAIN_HOR_TREE:-$V}; DEST=${SATCHAIN_HOR_DEST:-$RUN/hor}; W=${SATCHAIN_WORKERS:-2}
FA=F:/data/fClaHyb_func_annotation_v1.0
export PYTHONIOENCODING=utf-8 PYTHONDONTWRITEBYTECODE=1; PY="python -B -E -P"; mkdir -p $DEST
echo "== HOR stage: run $RUN | step-03 tree $TREE | out $DEST"
for G in ${*:-Gar Mac}; do
  GN=$FA/fClaHyb_$G/fClaHyb_${G}_genome/fClaHyb_${G}_LG.fa
  echo "== HOR $G runs $(date '+%F %T')"
  [ -s $DEST/$G/o62/b000.done ] && [ -s $DEST/$G/hor_arrays.tsv ] || $PY $C/hor01_runs.py --run $RUN --tree $TREE --genome $G --dest $DEST
  echo "== HOR $G lag identity (62) $(date '+%F %T')"
  $PY $C/hor02_lag_mine.py lag --genome $G --dest $DEST --fasta $GN --workers $W
  echo "== HOR $G pattern mining (65) $(date '+%F %T')"
  $PY $C/hor02_lag_mine.py mine --genome $G --dest $DEST --fasta $GN --workers $W
  echo "== HOR $G merge $(date '+%F %T')"
  $PY $C/hor03_merge.py --genome $G --dest $DEST
done
echo "HOR stage done $(date '+%F %T') -> $DEST"
