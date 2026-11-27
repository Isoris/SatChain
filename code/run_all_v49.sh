#!/usr/bin/env bash
# run_all_v49.sh (2026-11-18): SatChain v4.9, everything AFTER step 03, in order, with no arguments (Windows Git Bash).
# Runbook: <root>/RUNBOOK_v49.md. Step 03 itself = code/wsl_03_v49.sh (WSL, --edge-fix --split-multiples clear), not run here.
#
# STAGES (in this order; each writes logs/v49_<stage>.log and, when it ends without error, logs/done_v49/<stage>.done; a stage with a
# .done file is skipped, so a rerun of this script resumes at the first unfinished stage):
#   check03   step 03 finished for sat + new and both haplotypes; no FAILED / NOT_PROCESSED array; inputs of record in place; disk space
#   famnew    WSL (author's go needed): class_consensus.fa of every set, satlib/satlib.fa (v4.5 library), BLAST families (superseded by defs5)
#             runs only with SATCHAIN_WSL_GO=1; otherwise the script stops here and prints the exact command.
#             SATCHAIN_FAMNEW=export instead: Windows only, no BLAST (writes class_consensus.fa + satlib/satlib.fa, the two files read later)
#   famcirc   circular identity of every class consensus to the v4.5 library (famcirc.tsv per set; denovo_v3 names families from it)
#   defs0..5  run_definitions.sh v49 <step> final  (LENGTHFIRST=2, ANCHOR=0, SUBDEPTH=1): 0 support.tsv, 1 denovo_v3, 2 family gap cut
#             (recomputed: families change), 3 denovo_final, 3b stable names (v4.8 names kept where the sequence is the same,
#             name_crosswalk*.tsv, hand decisions mapped -> run_inputs/hand_decisions_v49.tsv), 4 homogeneity, 5 hand-over to the chain
#   A B C D E T G H F P   run_chain_fresh.sh, one stage each (E with SATCHAIN_GENEARRAY_ELIGIBLE=0, T = tiled runs flag)
#   after     run_after_chain.sh: NUMBERS_v49.tsv (with SATCHAIN_TILEDFLAG=1), numbers v4.8 vs v4.9, family crosswalk
#   famgal    family_gallery.py per haplotype on denovo_final_v49 (PDF + PNG)
#   arch      run_architecture.sh run/ -> architecture_v49/ (tables only, galleries are the next stages)
#   archsum   architecture_gallery.py --summary-only (one page per haplotype: largest satellite DNA region of each chromosome)
#   archfull  architecture_gallery.py (summary + one page per locus)
#   levgal    levels_gallery.py
#   compare   compare_v49_v48.py: families, subfamilies, satellite Mb, candidate-region table, the six known subfamily pairs, pilot arrays
#
# usage: bash code/run_all_v49.sh                 run every unfinished stage in order (stops at famnew without the WSL go)
#        bash code/run_all_v49.sh --list          status of every stage
#        bash code/run_all_v49.sh C D             only these stages (in the order given; .done files still skip them)
# environment: SATCHAIN_FORCE=1 (rerun stages even when done), SATCHAIN_SKIP="famgal levgal" (leave out), SATCHAIN_WSL_GO=1,
#        SATCHAIN_FAMNEW=export, SATCHAIN_V48 (v4.8 tree, read only), SATCHAIN_ROOT (default: parent of this script's folder),
#        SATCHAIN_WORKERS (definitions, default 3), SATCHAIN_NOWAIT / SATCHAIN_CAP (chain RAM rules, see run_chain_fresh.sh)
# v4.9b (2026-11-22): copy in C:/satchain_v4.9b_2026-11-22/code (root = parent of code/, so D:). Step 03 = code/wsl_03_v49b.sh (WSL).
#   Gate stages (code/gates_v49b.py; FAIL stops the driver; V49B_ACCEPT="<item ids>" accepts named items on the author's decision):
#   g03all after check03, gdefs after defs5 (needs V49B_HAND_OK=1 after the MacSat06 / MacSat168 hand review), gA after A,
#   gcat after T, gprod after P, gfinal after compare9. compare9 = second comparison against the v4.9 tree (RERUN_PLAN 5.2).
#   check03 prints decision counts per value (RISKS B1) and checks 03_architecture.tsv (03c). python -B (no __pycache__ on F:).
set -o pipefail
V=${SATCHAIN_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd)}; C=$V/code; L=$V/logs; DONE=$L/done_v49
V8=${SATCHAIN_V48:-F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15}; SC=F:/data/SatChain_classify/satchain
TAG=v49; DF=$V/denovo_final_$TAG; ARCH=$V/architecture_$TAG; RW=/mnt/$(echo "${V:0:1}" | tr 'A-Z' 'a-z')${V:2}
export SATCHAIN_ROOT=$V SATCHAIN_V48=$V8 SATCHAIN_VERSION=v4.9 PYTHONIOENCODING=utf-8 PYTHONDONTWRITEBYTECODE=1
PY="python -B -E -P"; MG="$PY $C/memguard.py ${SATCHAIN_CAP:-1000}"
ALL="check03 g03all famnew famcirc defs0 defs1 defs2 defs3 defs3b defs4 defs5 gdefs A gA B C D E T gcat G H F P gprod after famgal arch archsum archfull levgal compare compare9 gfinal"
V9=F:/data/satellite_FISH/satchain_v4.9_2026-11-18   # v4.9 tree of record, read only (compare9)
[ "${SATCHAIN_EXPORT:-0}" = 1 ] && ALL="$ALL satout"   # opt-in: satchain.out export (libraries, gff3/bed, summary, tree sets); 2026-11-19
mkdir -p $L $DONE
WSLCMD="MSYS_NO_PATHCONV=1 wsl.exe -e bash $RW/code/wsl_famnew.sh > $L/v49_famnew_wsl.log 2>&1"

freegb() { df -Pm "$V" | awk 'NR==2{print int($4/1024)}'; }
sets() { for G in Gar Mac; do echo "$V/out/fClaHyb_${G}_satellites"; echo "$V/new03_$G"; done; }

run_stage() {   # the body of one stage; output goes to its log
  case $1 in
  check03)
    bad=0
    for D in $(sets); do
      for f in 02_satellite_arrays.tsv 03_monomer_copies.tsv 03_array_consensus.tsv 03_array_status.tsv; do
        [ -s $D/$f ] || { echo "MISSING $D/$f"; bad=1; }; done
      [ -s $D/03_array_status.tsv ] && { nf=$(awk -F'\t' 'NR>1 && $5 ~ /^(FAILED|NOT_PROCESSED)/' $D/03_array_status.tsv | wc -l); [ "$nf" = 0 ] || { echo "$nf arrays FAILED / NOT_PROCESSED in $D (rerun the same wsl_03_v49.sh command)"; bad=1; }; }
      [ -s $D/03_unit_reduction.tsv ] && echo "ok $D: decisions $(awk -F'	' 'NR==1{for(i=1;i<=NF;i++)if($i=="decision")c=i; next}{n[$c]++}END{for(k in n)printf "%s=%d ",k,n[k]}' $D/03_unit_reduction.tsv)" || echo "note: no 03_unit_reduction.tsv in $D (no class reduced, or the split switch was off)"
      [ -s $D/03_architecture.tsv ] || { echo "MISSING $D/03_architecture.tsv (03c; rerun wsl_03_v49b.sh 03c-<set>)"; bad=1; }
      [ -s $D/SWITCHES_v49b.txt ] || { echo "MISSING $D/SWITCHES_v49b.txt (step 03 not run by wsl_03_v49b.sh)"; bad=1; }
    done
    for G in Gar Mac; do for f in 31_centromere_summary.tsv 36_characterized_intervals.bed 04_satellite_family_consensuses.fa; do
      [ -s $V/out/fClaHyb_${G}_satellites/$f ] || { echo "MISSING input of record $V/out/fClaHyb_${G}_satellites/$f (wsl_03_v49.sh copies it at the end of set sat)"; bad=1; }; done; done
    for s in sat new; do   # wsl_03_v49.sh prints WSL03_V49_<set>_DONE at its end; its output goes to logs/wsl_03_v49*.log
      grep -qs "WSL03_V49_${s}_DONE" $L/wsl_03_v49*.log || { echo "step 03 set $s: end line not found in $L/wsl_03_v49*.log, so not finished (if its log is elsewhere, check it and create $DONE/check03.done by hand)"; bad=1; }; done
    for G in Gar Mac; do [ -s $V8/scan57/scan57_${G}_job0.tsv ] || { echo "MISSING step-57 scan of record $V8/scan57/scan57_${G}_job0.tsv"; bad=1; }; done
    [ -s F:/data/SatChain_classify/docs/decisions/hand_decisions.tsv ] || { echo "MISSING hand_decisions.tsv"; bad=1; }
    echo "free on the tree disk: $(freegb) GB (the run after step 03 writes about 3-5 GB)"; [ "$(freegb)" -ge 6 ] || { echo "less than 6 GB free on the tree disk"; bad=1; }
    [ $bad = 0 ];;
  famnew)
    n=0; for D in $(sets); do [ -s $D/class_consensus.fa ] && [ $D/class_consensus.fa -nt $D/03_array_consensus.tsv ] && n=$((n + 1)); done
    if [ $n = 4 ] && [ -s $V/satlib/satlib.fa ]; then echo "class_consensus.fa of all 4 sets and satlib/satlib.fa present: nothing to do"; return 0; fi
    if [ "${SATCHAIN_FAMNEW:-}" = export ]; then
      echo "SATCHAIN_FAMNEW=export: Windows only, no BLAST (the BLAST families are replaced by defs5 anyway)"; mkdir -p $V/satlib
      for D in $(sets); do G=$(basename $D | sed -E 's/.*(Gar|Mac).*/\1/'); $PY $SC/famnew.py export $G $D $D/class_consensus.fa || return 1; echo "exported $D/class_consensus.fa"; done
      for G in Gar Mac; do L4=$V/out/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa; [ -s $L4.v45 ] && L4=$L4.v45; sed "s/^>/>${G}|/" $L4; done > $V/satlib/satlib.fa
      echo "satlib/satlib.fa: $(grep -c '^>' $V/satlib/satlib.fa) consensuses"; return 0
    fi
    if [ "${SATCHAIN_WSL_GO:-0}" != 1 ]; then
      echo "STOP: stage famnew runs in WSL and needs the author's go. Run (Git Bash, nothing else in WSL competing for RAM):"
      echo "    $WSLCMD"
      echo "then rerun: bash $C/run_all_v49.sh     (or set SATCHAIN_WSL_GO=1 to let this script call it; or SATCHAIN_FAMNEW=export for the Windows-only variant)"
      return 10
    fi
    echo "SATCHAIN_WSL_GO=1: $WSLCMD"; MSYS_NO_PATHCONV=1 wsl.exe -e bash $RW/code/wsl_famnew.sh > $L/v49_famnew_wsl.log 2>&1; rc=$?
    tail -5 $L/v49_famnew_wsl.log; [ $rc = 0 ] && grep -q WSL_FAMNEW_DONE $L/v49_famnew_wsl.log;;
  famcirc)
    [ -s $V/satlib/satlib.fa ] || { echo "satlib/satlib.fa missing: stage famnew first"; return 1; }
    for D in $(sets); do G=$(basename $D | sed -E 's/.*(Gar|Mac).*/\1/')
      if [ -s $D/famcirc.tsv ] && [ $D/famcirc.tsv -nt $D/class_consensus.fa ]; then echo "kept $D/famcirc.tsv"; continue; fi
      echo "== famcirc $D $(date +%T)"; $MG famcirc_$G -- $PY $C/famcirc.py $G $D/class_consensus.fa $V/satlib/satlib.fa $D/famcirc.tsv.tmp ${SATCHAIN_WORKERS:-3} && mv $D/famcirc.tsv.tmp $D/famcirc.tsv || return 1
    done;;
  defs[0-5]|defs3b) bash $C/run_definitions.sh $TAG "${1#defs}" final;;
  A|B|C|D|E|T|G|H|F|P) bash $C/run_chain_fresh.sh $1;;
  after) bash $C/run_after_chain.sh;;
  famgal) for G in Gar Mac; do echo "== family gallery $G $(date +%T)"; $MG famgal_$G -- $PY $C/family_gallery.py $G $DF/$G || return 1; done;;
  arch) SATCHAIN_DEFS=$DF SATCHAIN_ARCH_GALLERIES=0 bash $C/run_architecture.sh $V/run $ARCH;;
  archsum) $MG archsum -- $PY $C/architecture_gallery.py $ARCH --summary-only;;
  archfull) $MG archfull -- $PY $C/architecture_gallery.py $ARCH;;
  levgal) $MG levgal -- $PY $C/levels_gallery.py $ARCH;;
  satout) $MG satout -- $PY $C/satchain_export.py --root $V --defs $DF --arch $ARCH;;
  compare) $MG compare -- $PY $C/compare_v49_v48.py --v48 $V8 --v49 $V --defs49 $DF --arch49 $ARCH;;
  compare9) $MG compare9 -- $PY $C/compare_v49_v48.py --v48 $V9 --defs48 $V9/denovo_final_v49 --arch48 $V9/architecture_v49 --v49 $V --defs49 $DF --arch49 $ARCH --out $V/run/compare/vs_v49;;
  g03all|gdefs|gA|gcat|gprod|gfinal) $PY $C/gates_v49b.py $1 --tree $V;;
  *) echo "unknown stage $1 (stages: $ALL)"; return 2;;
  esac
}

if [ "${1:-}" = "--list" ]; then
  for s in $ALL; do [ -e $DONE/$s.done ] && echo "done     $s  ($(cat $DONE/$s.done))" || echo "pending  $s"; done; exit 0
fi
STAGES=${*:-$ALL}
echo "== run_all_v49.sh $(date '+%F %T') | root $V | v4.8 tree (read only) $V8 | definitions $DF | architecture $ARCH"
echo "   stages: $STAGES | skip: ${SATCHAIN_SKIP:-none} | force: ${SATCHAIN_FORCE:-0} | free on F: $(freegb) GB"
for s in $STAGES; do
  case " $ALL " in *" $s "*) ;; *) echo "unknown stage $s (stages: $ALL)"; exit 2;; esac
  case " ${SATCHAIN_SKIP:-} " in *" $s "*) echo "-- $s skipped (SATCHAIN_SKIP)"; continue;; esac
  if [ -e $DONE/$s.done ] && [ "${SATCHAIN_FORCE:-0}" != 1 ]; then echo "-- $s done before ($(cat $DONE/$s.done)), skipped"; continue; fi
  [ "$(freegb)" -ge 3 ] || { echo "!! less than 3 GB free on the tree disk before stage $s: stop"; exit 3; }
  t0=$(date +%s); echo "== $s start $(date '+%F %T') -> log $L/v49_$s.log"
  { echo "== stage $s $(date '+%F %T') root $V"; run_stage $s; } > $L/v49_$s.log 2>&1; rc=$?
  tail -n 15 $L/v49_$s.log | sed 's/^/   | /'
  if [ $rc != 0 ]; then
    [ $rc = 10 ] && { echo "== stopped before $s: author's WSL go needed (see above)"; exit 10; }
    echo "!! stage $s FAILED (exit $rc) after $(( ($(date +%s) - t0) / 60 )) min; log $L/v49_$s.log. Fix, then rerun this script (finished stages are skipped)."; exit $rc
  fi
  echo "$(date '+%F %T') $(( ($(date +%s) - t0) / 60 )) min" > $DONE/$s.done; echo "== $s done in $(( ($(date +%s) - t0) / 60 )) min"
done
echo "== run_all_v49.sh finished $(date '+%F %T')"
