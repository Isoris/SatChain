#!/usr/bin/env bash
# run_definitions.sh (2026-11-17; v4.9 copy 2026-11-18): the de novo satellite definitions, in order, then the hand-over to the chain
# (run_chain_fresh.sh). Sequence only: no library, no BLAST, no annotation (annotation layers are separate scripts run on the finished definitions).
#   0 support.tsv         per class: copies, copies >= 80 %, consensus (denovo_graph.support_table; written once, reused when present)
#                         (v4.9: added here; in v4.8 support.tsv came from the full denovo_graph.py run of 2026-11-15)
#   1 denovo_v3.py        support filter, simple repeats apart, chance thresholds, families at 75 % (average linkage on circular identity)
#   2 family_gap_cut.py   one cut per family: middle of its widest flat stretch (75-88 %, >= 3 points, not the first stretch)
#   3 denovo_final.py     family (1 + 2) > subfamily (positional variant groups, silhouette) > letter (90 % identity inside a subfamily)
#   3b stable_names.py    (v4.9, 2026-11-19) v4.8 family names kept where the sequence is the same; name_crosswalk*.tsv; hand decisions
#                         mapped to the final names (run_inputs/hand_decisions_v49.tsv, read by run_chain_fresh.sh)
#   4 letter_homogeneity.py   homogeneity of letters, subfamilies and families
#   5 denovo_apply_v3.py  hand-over: famnew files, family_id / subfamily_id (= letter) of the copies, family representatives
# usage: bash code/run_definitions.sh [tag, default v49] [steps, default "0 1 2 3 3b 4 5"] [final]
# Settings of step 3 are read from the environment and passed on (2026-11-17, length first). With nothing set the behaviour is the old one:
#   SATCHAIN_LENGTHFIRST  0 (default) = old subfamily step; 1 = length first (insertion-keeping alignment, length events as one character)
#                         2 = restricted length first: old projection kept, only events as characters + masking + labels
#   SATCHAIN_ANCHOR       1 (code default) = copy-end repair; 0 = off (not used when SATCHAIN_LENGTHFIRST=1)
#   SATCHAIN_SUBDEPTH     2 (code default) = one further split inside a subfamily; 1 = one split per family
#   SATCHAIN_LF_W / SATCHAIN_LF_MINCAR   length first only: neighbourhood of an event in bp (10), fewest copies of a called event (5)
# Third argument "final" = the settings of the final build. v4.9 (author decision 2026-11-18): SATCHAIN_LENGTHFIRST=2 SATCHAIN_ANCHOR=0
# SATCHAIN_SUBDEPTH=1 (the v4.8 copy of this script set LENGTHFIRST=1 there). The 0.02 group-count rule (KTOL) is not changed.
# Input / output folders can be given when they do not follow the tag: SATCHAIN_D3 (step 1 folder), SATCHAIN_GC (step 2 folder),
# SATCHAIN_DF (step 3 folder; also read by steps 4 and 5), SATCHAIN_SUP (folder holding <G>/support.tsv).
# Default: denovo_v3_<tag>, gapcut_<tag>, denovo_final_<tag>, denovo_graph_<tag>.
# ROOT: the project folder = the parent of the folder holding this script (override: SATCHAIN_ROOT), so a copy of code/ in a new tree
# works there without edits.
set -eo pipefail
V=${SATCHAIN_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd)}
TAG=${1:-v49}; STEPS=${2:-"0 1 2 3 3b 4 5"}; PY="python -B -E -P"; W=${SATCHAIN_WORKERS:-3}
if [ "${3:-}" = "final" ]; then SATCHAIN_LENGTHFIRST=2; SATCHAIN_ANCHOR=0; SATCHAIN_SUBDEPTH=1; fi
export SATCHAIN_LENGTHFIRST=${SATCHAIN_LENGTHFIRST:-0} SATCHAIN_ANCHOR=${SATCHAIN_ANCHOR:-1} SATCHAIN_SUBDEPTH=${SATCHAIN_SUBDEPTH:-2}
D3=${SATCHAIN_D3:-$V/denovo_v3_$TAG}; GC=${SATCHAIN_GC:-$V/gapcut_$TAG}; DF=${SATCHAIN_DF:-$V/denovo_final_$TAG}; SUP=${SATCHAIN_SUP:-$V/denovo_graph_$TAG}
export PYTHONIOENCODING=utf-8 PYTHONDONTWRITEBYTECODE=1
# 2026-11-29 (RUN1): the genomes come from the config (SATCHAIN_GENOMES, else every genome with use = true in config/genomes.toml or
# $SATCHAIN_CONFIG), no longer a fixed "Gar Mac". THE DRIVER OF RECORD IS code/satchain_v5.py (stages defs0_support .. defs5_apply): this
# script is kept only to reproduce the v4.9 definitions; it is not called by any stage.
GENOMES=${SATCHAIN_GENOMES_LIST:-$($PY -c "import sys; sys.path.insert(0, r'$V/code'); import sc5; print(' '.join(sc5.genomes()))")}
[ -n "$GENOMES" ] || { echo "no genome: set SATCHAIN_GENOMES or use = true in the genome config"; exit 2; }
echo "== definitions: genomes $GENOMES | root $V | tag $TAG | steps $STEPS | support $SUP | step1 $D3 | step2 $GC | step3 $DF | workers $W"
for s in $STEPS; do case $s in
0) for G in $GENOMES; do echo "== 0 support $G $(date +%T)"; mkdir -p $SUP/$G
     # v4.9b (2026-11-22, RISKS A7): support_table() reuses an existing support.tsv; always rebuild: an old one is moved aside, not deleted
     [ -e $SUP/$G/support.tsv ] && { mv $SUP/$G/support.tsv $SUP/$G/support.tsv.prev_$(date +%Y%m%d_%H%M%S); echo "   old support.tsv moved aside"; }
     $PY -c "import sys; sys.path.insert(0, r'$V/code'); import denovo_graph as g; r = g.support_table('$G', r'$SUP/$G'); print('$G', len(r), 'classes in', r'$SUP/$G/support.tsv')"; done;;
1) for G in $GENOMES; do echo "== 1 denovo_v3 $G $(date +%T)"; $PY $V/code/denovo_v3.py $G $SUP/$G/support.tsv $D3/$G $W 8 | tail -4; done;;
2) echo "== 2 gap cut $(date +%T)"; $PY $V/code/family_gap_cut.py $D3 $GC $W | grep "^=="; ;;
3) echo "== 3 settings: SATCHAIN_LENGTHFIRST=$SATCHAIN_LENGTHFIRST SATCHAIN_ANCHOR=$SATCHAIN_ANCHOR SATCHAIN_SUBDEPTH=$SATCHAIN_SUBDEPTH -> $DF"
   for G in $GENOMES; do echo "== 3 denovo_final $G $(date +%T)"; rm -rf $DF/$G/prerename; $PY $V/code/denovo_final.py $G $D3/$G $GC/$G $DF/$G $W | sed -n "1,7p"; done;;
3b) echo "== 3b stable names $(date +%T) (v4.8 names kept where the sequence is the same; prev ${SATCHAIN_PREV_DEFS:-default})"
   $PY $V/code/stable_names.py --defs $DF --root $V ${SATCHAIN_PREV_DEFS:+--prev $SATCHAIN_PREV_DEFS} --hand-out $V/run_inputs/hand_decisions_v49.tsv;;
4) for G in $GENOMES; do echo "== 4 homogeneity $G $(date +%T)"; $PY $V/code/letter_homogeneity.py $G $DF/$G | head -1; done;;
5) for G in $GENOMES; do echo "== 5 apply $G $(date +%T)"; $PY $V/code/denovo_apply_v3.py $G $DF/$G; done;;
*) echo "unknown step $s"; exit 2;;
esac; done; echo "definitions done $(date '+%F %T')"
