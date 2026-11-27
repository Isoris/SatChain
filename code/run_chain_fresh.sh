#!/usr/bin/env bash
# SatChain v4.8 FRESH run of record (2026-11-15), v4.9 copy (2026-11-18): chain on the fresh 03 tables (out/, new03_<G>/); 59g / 59h / run axis / pair check read
# the fresh 03 tables ($OUT) instead of the v4.5 ones; band test and IGV keep $O45 (TRF / telomere tables of the v4.5 pipeline).
# Derived from satchain_v4.8_2026-11-10/code/run_v48_chain.sh (2026-11-10), Windows Git-Bash. Mirrors the v4.7 final chain (satchain_v4.7_2026-11-01/wsl/run_final_chain.sh
# + the 2026-11-07..09 steps 59g / 59h / run axis / library / IGV) with the fixed code of F:/data/SatChain_classify (branch classify-2026-11-09)
# and the R5 two-pass catalogue (workflow/run_satchain.sh). Upstream (57/58/03, famnew for all classes) = fresh (run_fresh_v48.sh).
# usage: bash run_v48_chain.sh <stage> ; stages: A (56/val56/59 pass1/59d per G), B (59g both), C (59 pass 2/59c/59c min/59d/59e per G),
#        D (55 pooled + 59f), E (runs of record), F (53/53b/o2), G (run axis, 59h, library, IGV, pair check), H (band test + figures, ideograms)
# v4.9 (2026-11-18): ROOT = parent of the folder holding this script (override SATCHAIN_ROOT); stage E with SATCHAIN_GENEARRAY_ELIGIBLE=0 and
#        --version $SATCHAIN_VERSION (default v4.9); new stage T (tiled runs flag, code/tiled_runs_flag.py; reads cat59 + the 03 copy tables,
#        run it after C, D, E); the step-57 scan is an input of record read from the v4.8 tree (SATCHAIN_SCAN57, default <V8>/scan57; 145 MB,
#        not copied); order of record for v4.9: A B C D E T G H F P (F before P: the pair check reads cat53).
# v4.9b (2026-11-22): copy in C:/satchain_v4.9b_2026-11-22/code; stage A calls 56 with --continuity evidence --genome <fa> --params
#        <root>/run/hmm56_params_v49/<G>/56_hmm_params.tsv (author decision: fixed v4.9 HMM parameters); python -B (no __pycache__ on F:).
set -eo pipefail
V47=F:/data/satellite_FISH/satchain_v4.7_2026-11-01; V=${SATCHAIN_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd)}; FN=$V/run
V8=${SATCHAIN_V48:-F:/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15}; S57=${SATCHAIN_SCAN57:-$V8/scan57}; VER=${SATCHAIN_VERSION:-v4.9}   # V8 / S57: read only
FA=F:/data/fClaHyb_func_annotation_v1.0; SC=F:/data/SatChain_classify/satchain; I=F:/data/satellite_FISH/docs/design/step54_insertions
A=F:/data/satellite_FISH/annotation_overlays; O45=F:/data/satellite_FISH/pipeline_v4_5_fixed/out; OUT=$V/out
HD=F:/data/SatChain_classify/docs/decisions/hand_decisions.tsv; [ -s $V/run_inputs/hand_decisions_v49.tsv ] && HD=$V/run_inputs/hand_decisions_v49.tsv   # v4.9: names mapped by stable_names.py
HD=${SATCHAIN_HAND_DECISIONS:-$HD}; PY="python -B -E -P"; mkdir -p $FN; export PYTHONIOENCODING=utf-8 PYTHONDONTWRITEBYTECODE=1
waitram() {  # wait (up to 480 min) for >= 3 GB free; used after a memguard kill
  [ -n "$SATCHAIN_NOWAIT" ] && { echo "   [SATCHAIN_NOWAIT: no RAM wait $(date +%T)]"; return 0; }  # 2026-11-16: author asked to run now
  for i in $(seq 1 480); do
    f=$(powershell.exe -NoProfile -Command "(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory" | tr -dc '0-9');
    [ "${f:-0}" -ge 3000000 ] && { echo "   [ram ok ${f} kB $(date +%T)]"; return 0; }
    [ $i = 1 ] && echo "   [ram low ${f} kB, waiting $(date +%T)]"; sleep 60
  done; echo "   [ram still < 3 GB after 480 min: stop]"; exit 3; }
# every python step runs under code/memguard.py (1 GB cap while < 3 GB free); a killed step waits for 3 GB and reruns once
echo "== chain: root $V | run $FN | step-57 scan $S57 | version $VER | hand decisions $HD | stages $*"
PYG() { local tag=$1; shift; python -B -E -P $V/code/memguard.py ${SATCHAIN_CAP:-1000} $tag -- python -B -E -P "$@" && return 0 || { rc=$?; [ $rc = 99 ] || return $rc; }
        waitram; python -B -E -P $V/code/memguard.py 100000 $tag -- python -B -E -P "$@"; }
step() { echo "== $1 $(date '+%F %T')"; }
for st in "$@"; do case $st in
A) for G in Gar Mac; do
     F=$FA/fClaHyb_$G; GN=$F/fClaHyb_${G}_genome/fClaHyb_${G}_LG.fa; GAPS=$F/fClaHyb_${G}_genome/fClaHyb_${G}_LG.gaps.detgaps.bed; N=$V/new03_$G
     HP=$V/run/hmm56_params_v49/$G/56_hmm_params.tsv; [ -s $HP ] || { echo "!! fixed v4.9 HMM parameters $HP missing: stop"; exit 4; }   # v4.9b: fixed v4.9 parameters
     step "56 $G (v4.9b: --continuity evidence --genome --params fixed v4.9)"; PYG 56_path_hmm $SC/56_path_hmm.py --out $OUT/fClaHyb_${G}_satellites $N --dest $FN/hmm56_$G --gaps $GAPS        --continuity evidence --genome $GN --params $HP
     awk -F'\t' 'NR>1{print $2"\t"$3"\t"$4"\t"$1}' $N/02_satellite_arrays.tsv > $N/02_new_candidates.bed
     step "val56 $G"; PYG val56_runfilter $SC/val56_runfilter.py --tag $G --runs $FN/hmm56_$G/56_runs_post0.95.bed --bed36 $OUT/fClaHyb_${G}_satellites/36_characterized_intervals.bed \
       --a02 $OUT/fClaHyb_${G}_satellites/02_satellite_arrays.tsv --dest $FN/hmm56_$G --scan57 $S57/scan57_${G}_job0.tsv --exclude $N/02_new_candidates.bed
     step "59 pass 1 $G"; PYG 59_final_catalogue $SC/59_final_catalogue.py $G $OUT $FN/hmm56_$G $N - $N/famnew.tsv - $F $GN $FN/cat59_pass1 --overlays $A/$G
     step "59d pass 1 $G"; PYG 59d_family_names $SC/59d_family_names.py $G $FN/cat59_pass1 $N | cut -c1-300
   done;;
B) step "59g both"; PYG 59g_unit_content $SC/59g_unit_content.py $FN/cat59_pass1 $FA $OUT "$V/new03_{G}" $FN/unit59g --no-pca;;
C) for G in Gar Mac; do
     F=$FA/fClaHyb_$G; GN=$F/fClaHyb_${G}_genome/fClaHyb_${G}_LG.fa; GAPS=$F/fClaHyb_${G}_genome/fClaHyb_${G}_LG.gaps.detgaps.bed; N=$V/new03_$G
     step "59 pass 2 $G"; PYG 59_final_catalogue $SC/59_final_catalogue.py $G $OUT $FN/hmm56_$G $N - $N/famnew.tsv - $F $GN $FN/cat59 --overlays $A/$G \
       --unit-content $FN/unit59g --hand-decisions $HD --family-v46-from $FN/cat59_pass1/59_catalogue_$G.tsv
     step "59c $G"; PYG 59c_te_layer $SC/59c_te_layer.py $G $FN/cat59/59_catalogue_$G.tsv $OUT $N $F $I $FN/cat59
     step "59c min $G"; SATCHAIN_59C_CARRY=min PYG 59c_te_layer $SC/59c_te_layer.py $G $FN/cat59/59_catalogue_$G.tsv $OUT $N $F $I $FN/cat59_minrule
     step "59d $G"; PYG 59d_family_names $SC/59d_family_names.py $G $FN/cat59 $N | cut -c1-300
     step "59e $G"; PYG 59e_interruptions $SC/59e_interruptions.py $G $FN/cat59 $F $I --gaps $GAPS --sweep
   done;;
D) step "55 pooled"
   PYG 55a_cluster_sample $SC/55a_cluster_sample.py $FN/lin55 150 "Gar=$OUT|$FN/cat59/59_catalogue_Gar.tsv|$V/new03_Gar" "Mac=$OUT|$FN/cat59/59_catalogue_Mac.tsv|$V/new03_Mac"
   PYG 55b_gene_overlap $SC/55b_gene_overlap.py $FN/lin55 Gar=$A/Gar Mac=$A/Mac
   PYG 55c_cluster_kmer $SC/55c_cluster_kmer.py $FN/lin55 && PYG 55d_family_cluster $SC/55d_family_cluster.py $FN/lin55
   for G in Gar Mac; do PYG 59f_apply_clusters $SC/59f_apply_clusters.py $G $FN/cat59 $FN/lin55/55d_family_cluster.tsv; done;;
E) step "runs of record"; SATCHAIN_GENEARRAY_ELIGIBLE=0 PYG runs_of_record $SC/runs_of_record.py $FN/cat59 $FA $FN/runs_of_record --levels F:/data/SatChain_classify/benchmarks/array_definition_2026-10-27 --version $VER;;
T) step "tiled runs flag"; PYG tiled_flag $V/code/tiled_runs_flag.py --project $V --run $FN --out $FN/tiled_flag;;
F) mkdir -p $FN/cat53
   for G in Gar Mac; do
     F=$FA/fClaHyb_$G; GN=$F/fClaHyb_${G}_genome/fClaHyb_${G}_LG.fa; GAPS=$F/fClaHyb_${G}_genome/fClaHyb_${G}_LG.gaps.detgaps.bed
     awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; print; next} $h["source"]=="existing" && $h["element_class"]=="satellite"' $FN/cat59/59_catalogue_$G.tsv > $FN/cat53/runs_${G}_existing.tsv
     step "53 $G"; PYG 53_array_segmentation $SC/53_array_segmentation.py --out $OUT/fClaHyb_${G}_satellites --genome $GN --runs $FN/cat53/runs_${G}_existing.tsv --dest $FN/cat53/${G}_existing
     step "53b $G"; PYG 53b_topology_compare $SC/53b_topology_compare.py --out $OUT/fClaHyb_${G}_satellites --run $FN/cat53/${G}_existing --func $F --overlays $A/$G --genome-tag $G --runs $FN/cat53/runs_${G}_existing.tsv --gaps $GAPS
   done
   step "53b o2"; PYG 53b_o2_summary $SC/53b_o2_summary.py --topologies Gar:existing=$FN/cat53/Gar_existing/53b/53b_topologies.tsv Mac:existing=$FN/cat53/Mac_existing/53b/53b_topologies.tsv \
     --catalogue Gar=$FN/cat59/59_catalogue_Gar.tsv Mac=$FN/cat59/59_catalogue_Mac.tsv --sources existing --dest $FN/cat53/o2;;
G) step "59g run axis"; PYG 59g_run_axis $SC/59g_run_axis.py $FN $OUT "$V/new03_{G}" $FN/run_axis --unit-content $FN/unit59g --catalogue $FN/cat59
   step "59h"; PYG 59h_family_metrics $SC/59h_family_metrics.py $FN/cat59 $FN/unit59g $OUT "$V/new03_{G}" $FA $FN/metrics59h
   step "library v1.0.1"; PYG export_library_v1 $SC/export_library_v1.py $FN $FA $FN/library_release --version 1.0.1 --catalogue $FN/cat59 --unit-content $FN/unit59g --metrics $FN/metrics59h \
     --run-axis $FN/run_axis --hand-decisions $HD --nomenclature $FN/runs_of_record/satellite_family_nomenclature.tsv
   step "IGV"; PYG igv_tracks_v47 $SC/igv_tracks_v47.py $FN $FA $O45 - $FN/igv_tracks --catalogue $FN/cat59 --unit-content $FN/unit59g --metrics $FN/metrics59h --runs-of-record $FN/runs_of_record;;
P) step "library pair check"; PYG library_pair_check $SC/library_pair_check.py $FN $OUT "$V/new03_{G}" $FN/library_pair_check --unit-content $FN/unit59g --metrics $FN/metrics59h --catalogue $FN/cat59 --cat53 $FN/cat53;;
H) mkdir -p $FN/benchmarks
   for G in Gar Mac; do F=$FA/fClaHyb_$G; step "band test $G"; PYG benchmark_band_test $SC/benchmark_band_test.py $O45/fClaHyb_${G}_satellites $F/fClaHyb_${G}_genome/fClaHyb_${G}_LG.fa $G $FN/cat59/59_catalogue_$G.tsv $F/fClaHyb_${G}_TR/TRF/fClaHyb_${G}.TRF.bed.gz $FN/benchmarks/threshold_band_test_$G > /dev/null; done
   step "plot benchmarks"; PYG plot_benchmarks $SC/plot_benchmarks.py $FN $FN/benchmarks/figures
   step "ideograms"; SATCHAIN_RUN=$FN SATCHAIN_VERSION=$VER PYG ideogram $V/code/ideogram_share_v48.py;;
*) echo "unknown stage $st"; exit 2;;
esac; done
echo "stages $* done $(date '+%F %T')"
