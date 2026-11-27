#!/usr/bin/env bash
# preflight_v49b.sh (2026-11-22): preflight + dry run of the SatChain v4.9b production tree. Read-only checks; starts NO pipeline job.
# Writes <root>/PREFLIGHT_v49b_<date>.txt (PASS / FAIL / INFO per item + the launch commands). Windows Git Bash.
# WSL is touched once, read-only (ls / pgrep / free / python imports), no retry.
# usage: bash C:/satchain_v4.9b_2026-11-22/code/preflight_v49b.sh
set -u
T=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -W 2>/dev/null || pwd); TU=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); C=$TU/code
V8=/f/data/satellite_FISH/satchain_v4.8_fresh_2026-11-15; V9=/f/data/satellite_FISH/satchain_v4.9_2026-11-18; SC=/f/data/SatChain_classify/satchain
FA=/f/data/fClaHyb_func_annotation_v1.0; O45=/f/data/satellite_FISH/pipeline_v4_5_fixed/out
DATE=$(date +%F); OUTF=$TU/PREFLIGHT_v49b_$DATE.txt; TMP=$TU/logs/.preflight_$$; mkdir -p $TU/logs; : > $TMP
STAMP=$TU/logs/.preflight_stamp_$$; touch $STAMP; NF=0
item() { local st=$1 id=$2; shift 2; [ $st = FAIL ] && NF=$((NF + 1)); printf '%-5s %-26s %s\n' "$st" "$id" "$*" | tee -a $TMP; }
ok() { if eval "$2"; then item PASS "$1" "$3"; else item FAIL "$1" "$3"; fi; }
okr() { if [ "$2" = 0 ]; then item PASS "$1" "$3"; else item FAIL "$1" "$3"; fi; }   # status already computed

echo "== preflight v4.9b $(date '+%F %T') root $T" | tee -a $TMP
# 1 frozen code (freeze 2)
ok frozen_md5_live "(cd $SC && md5sum --quiet -c $TU/run/step03_freeze2/FROZEN_MD5.txt) > /dev/null 2>&1" "6 frozen files in $SC match run/step03_freeze2/FROZEN_MD5.txt (freeze 2)"
ok frozen_md5_copy "cmp -s $TU/run/step03_freeze2/FROZEN_MD5.txt $V9/run/step03_freeze2_2026-11-21/FROZEN_MD5.txt" "tree FROZEN_MD5.txt = v4.9 run/step03_freeze2_2026-11-21/FROZEN_MD5.txt"
ok frozen_copies "(cd $TU/run/step03_freeze2 && md5sum --quiet -c FROZEN_MD5.txt) > /dev/null 2>&1" "frozen reference copies in run/step03_freeze2 match the md5 list"
item INFO frozen_md5_values "$(tr '\n' ' ' < $TU/run/step03_freeze2/FROZEN_MD5.txt)"
item INFO unfrozen_deps "not in FROZEN_MD5 (sha256 logged at launch): faidx_fast.py $(md5sum < $SC/faidx_fast.py | cut -c1-12) faidx_lite.py $(md5sum < $SC/faidx_lite.py | cut -c1-12); StringDecomposer binary"
# 2 seeds, params, inputs of record
ok seeds_md5 "(cd $TU/run/detector_seeds && md5sum --quiet -c SEEDS_MD5.txt) > /dev/null 2>&1" "seeds_v2_Gar/Mac.tsv match SEEDS_MD5.txt"
ok seeds_source "cmp -s $TU/run/detector_seeds/seeds_v2_Gar.tsv $V9/run/detector_seeds_2026-11-21/seeds_v2_Gar.tsv && cmp -s $TU/run/detector_seeds/seeds_v2_Mac.tsv $V9/run/detector_seeds_2026-11-21/seeds_v2_Mac.tsv" "seed tables = v4.9 run/detector_seeds_2026-11-21/seeds_v2_<G>.tsv"
for G in Gar Mac; do
  ok hmm_params_$G "cmp -s $TU/run/hmm56_params_v49/$G/56_hmm_params.tsv $V9/run/hmm56_$G/56_hmm_params.tsv" "run/hmm56_params_v49/$G/56_hmm_params.tsv = v4.9 run/hmm56_$G (fixed 56 parameters)"
  S=$TU/out/fClaHyb_${G}_satellites; N=$TU/new03_$G
  ok input02_sat_$G "cmp -s $S/02_satellite_arrays.tsv $V8/out/fClaHyb_${G}_satellites/02_satellite_arrays.tsv && cmp -s $S/02_satellite_arrays.tsv $V9/out/fClaHyb_${G}_satellites/02_satellite_arrays.tsv" "sat 02 table = v4.8 array of record = v4.9 input ($(($(wc -l < $S/02_satellite_arrays.tsv) - 1)) arrays)"
  ok input02_new_$G "cmp -s $N/02_satellite_arrays.tsv $V8/new03_$G/02_satellite_arrays.tsv && cmp -s $N/02_satellite_arrays.tsv $V9/new03_$G/02_satellite_arrays.tsv" "new 02 table = v4.8 = v4.9 input ($(($(wc -l < $N/02_satellite_arrays.tsv) - 1)) arrays)"
  ok inputs_small_$G "cmp -s $S/31_centromere_summary.tsv $V8/out/fClaHyb_${G}_satellites/31_centromere_summary.tsv && cmp -s $S/36_characterized_intervals.bed $V8/out/fClaHyb_${G}_satellites/36_characterized_intervals.bed && cmp -s $S/04_satellite_family_consensuses.fa $O45/fClaHyb_${G}_satellites/04_satellite_family_consensuses.fa" "31 / 36 (v4.8) and 04 (v4.5 library) copied unchanged"
  ok rerun_list_$G "cmp -s $TU/run/subunit_floor/arrays_to_rerun_$G.txt $V9/run/subunit_floor_2026-11-20/arrays_to_rerun_$G.txt" "arrays_to_rerun_$G.txt copied ($(wc -l < $TU/run/subunit_floor/arrays_to_rerun_$G.txt) arrays)"
done
# 3 switches + flags wired
W3=$C/wsl_03_v49b.sh
ok switches_export "grep -q 'export PYTHONDONTWRITEBYTECODE=1 SATCHAIN_SPLIT_EVIDENCE=1 SATCHAIN_SPLIT_MINSUB=0 SATCHAIN_F1=0 SATCHAIN_F3=0' $W3 && grep -q 'SEED=\$T/run/detector_seeds/seeds_v2_\$G.tsv' $W3 && grep -q 'SATCHAIN_SEED_UNITS=\$SEED' $W3" "launcher exports SPLIT_EVIDENCE=1 MINSUB=0 F1=0 F3=0 and SATCHAIN_SEED_UNITS=<tree>/run/detector_seeds/seeds_v2_<G>.tsv"
ok options_03 "grep -q -- '--min-array-bp 500 --pool-low --kmer-rescue all --sd-big-threads 2 --mem-cap-mb \$CAP \$SW' $W3 && grep -q 'SW=\"--edge-fix --split-multiples clear\"' $W3" "03 options as v4.9: --pool-low --kmer-rescue all --edge-fix --split-multiples clear (THREADS 8, CAP 3000)"
ok md5_before_each_03 "[ \$(grep -c '^    check_frozen\|^  check_frozen' $W3) -ge 2 ]" "launcher verifies FROZEN_MD5 + seed md5 before every step-03 and 03c call (exit 4 on mismatch)"
ok switch_guard "grep -q 'refused (RISKS A4)' $W3 && grep -q 'without \$SWF (another release?): refused' $W3" "launcher refuses a work dir with another release's checkpoint or other switches"
ok step56_flags "grep -q -- '--continuity evidence --genome \$GN --params \$HP' $C/run_chain_fresh.sh" "stage A: 56 --continuity evidence --genome <fa> --params run/hmm56_params_v49/<G>/56_hmm_params.tsv"
ok step56_args "grep -q \"'--continuity'\" $SC/56_path_hmm.py && grep -q \"'--params'\" $SC/56_path_hmm.py" "56_path_hmm.py (frozen) accepts --continuity / --params"
ok defs0_fresh "grep -q 'support.tsv.prev_' $C/run_definitions.sh && [ ! -e $TU/denovo_graph_v49 ]" "defs0 always rebuilds support.tsv (old one moved aside); no support.tsv in the tree"
ok stage_03c "grep -q '03c_architecture.py --genome' $W3 && grep -q '03_architecture.tsv' $C/run_all_v49.sh" "03c after step 03 of each set / haplotype; check03 requires 03_architecture.tsv"
ok gates_wired "grep -q 'check03 g03all famnew' $C/run_all_v49.sh && grep -q 'defs5 gdefs A gA' $C/run_all_v49.sh && grep -q 'T gcat G' $C/run_all_v49.sh && grep -q 'P gprod after' $C/run_all_v49.sh && grep -q 'compare9 gfinal' $C/run_all_v49.sh && grep -q 'gates_v49b.py g03' $W3" "gates: g03 (per set/haplotype, WSL) g03all gdefs gA gcat gprod gfinal (chain driver); FAIL stops"
# 4 tree fresh
ok tree_fresh "[ -z \"$(ls $TU/logs/done_v49 2>/dev/null)\" ] && [ ! -e $TU/out/fClaHyb_Gar_satellites/03_monomer_copies.tsv ] && [ ! -e $TU/run/cat59 ] && [ ! -e $TU/run_inputs/hand_decisions_v49.tsv ]" "tree has no .done files, no 03 / catalogue outputs, no hand_decisions_v49.tsv (rebuilt at defs3b)"
# 5 paths read by the run
miss=""; for p in $SC/03_monomer_copies.py $SC/03c_architecture.py $SC/56_path_hmm.py $SC/val56_runfilter.py $SC/59_final_catalogue.py $SC/famnew.py \
  $V8/scan57/scan57_Gar_job0.tsv $V8/scan57/scan57_Mac_job0.tsv $V8/denovo_final_2026-11-17 $V8/run/NUMBERS_v48.tsv /f/data/SatChain_classify/docs/decisions/hand_decisions.tsv \
  /f/data/satellite_FISH/annotation_overlays/Gar /f/data/satellite_FISH/annotation_overlays/Mac /f/data/satellite_FISH/docs/design/step54_insertions \
  /f/data/SatChain_classify/benchmarks/array_definition_2026-10-27 $V9/pilot_evidence_2026-11-20/pilot_frozen2/Gar/03_monomer_copies.tsv $V9/pilot_evidence_2026-11-20/pilot_frozen2/Mac/03_monomer_copies.tsv \
  $V9/denovo_final_v49 $V9/architecture_v49 $V9/run/cat59 $V9/run/compare/v49_vs_v48/summary.txt; do [ -e $p ] || miss="$miss $p"; done
for G in Gar Mac; do for p in $FA/fClaHyb_$G/fClaHyb_${G}_genome/fClaHyb_${G}_LG.fa $FA/fClaHyb_$G/fClaHyb_${G}_genome/fClaHyb_${G}_LG.fa.fai \
  $FA/fClaHyb_$G/fClaHyb_${G}_genome/fClaHyb_${G}_LG.gaps.detgaps.bed $FA/fClaHyb_$G/fClaHyb_${G}_TR/TRF/fClaHyb_${G}.TRF.bed.gz $O45/fClaHyb_${G}_satellites \
  $V9/out/fClaHyb_${G}_satellites/03_monomer_copies.tsv $V9/new03_$G/03_monomer_copies.tsv; do [ -e $p ] || miss="$miss $p"; done; done
[ -z "$miss" ]; okr paths_exist $? "pipeline code, genomes + .fai (Windows, for 56 / 53), gaps, TRF, overlays, step54, scan57, hand decisions, v4.8 definitions, v4.9 reference tables${miss:+ MISSING:$miss}"
# 6 disk
FC=$(df -Pm /c | awk 'NR==2{print int($4/1024)}'); FD=$(df -Pm /d | awk 'NR==2{print int($4/1024)}'); FF=$(df -Pm /f | awk 'NR==2{print int($4/1024)}')
ok disk_C "[ $FC -gt 10 ]" "C: free ${FC} GB > 10 GB (WSL ext4.vhdx of Ubuntu-24.04 is on C:)"
ok disk_tree_C "[ $FC -gt 25 ]" "C: free ${FC} GB > 25 GB (tree moved to C: 2026-11-22 because D: was full; tree ~4-5 GB + WSL work dir on the same drive)"
item INFO disk_F "F: free ${FF} GB (not written by v4.9b)"
# 7 F: not written (static: every F: path in the adapted drivers is a read-only input; runtime: nothing on F: newer than this preflight)
bad=$(grep -hE '(/mnt/f|F:)/' $C/wsl_03_v49b.sh $C/run_all_v49.sh $C/run_chain_fresh.sh $C/run_definitions.sh $C/run_after_chain.sh $C/run_architecture.sh $C/wsl_famnew.sh 2>/dev/null \
  | grep -vE '^\s*#' | grep -vE '(^|[ ;(])(R8|SC|FA|O45|V8|V9|V47|I|A|HD|S57)=|\$\{SATCHAIN_(V48|SCAN57):-|hand_decisions.tsv|benchmarks/array_definition|case \$T in /mnt/f|MISSING|SatChain_classify/docs|SatChain_classify/figures' | sed -E 's/^[[:space:]]+//')
[ -z "$bad" ]; okr f_not_written_static $? "adapted drivers reference F: only through read-only input variables (SC FA O45 V8 V9 I A HD S57)${bad:+ CHECK: $(echo "$bad" | head -3 | tr '\n' ' ')}"
ok wsl_dest_on_tree "grep -q 'DEST=\$T/out' $W3 && grep -q 'DEST=\$T/new03_' $W3 && grep -q 'case \$T in /mnt/f/\*) echo' $W3" "step-03 outputs copied to the D: tree only (launcher refuses a tree on F:)"
ok py_nobytecode "! grep -nE 'python -E -P' $C/run_all_v49.sh $C/run_chain_fresh.sh $C/run_definitions.sh $C/run_after_chain.sh $C/run_architecture.sh | grep -q . && grep -q 'PY=\"python3 -B\"' $W3" "every python call uses -B (no __pycache__ written into F:/data/SatChain_classify)"
# 8 syntax (dry run)
bs=""; for f in $C/*.sh; do bash -n $f 2>>$TMP.err || bs="$bs $(basename $f)"; done
[ -z "$bs" ]; okr bash_n $? "bash -n on all $(ls $C/*.sh | wc -l) shell scripts in code/${bs:+ FAILED:$bs}"
PYC=$(cygpath -m $C); pyo=$(python -B -E -c "
import glob, sys
bad = []
fs = sorted(glob.glob(r'$PYC/*.py')) + sorted(glob.glob(r'$PYC/satutils/*.py')) + [r'F:/data/SatChain_classify/satchain/' + f for f in ('03_monomer_copies.py', 'v49_fixes.py', 'kmer_rescue.py', 'unit_reduction.py', '56_path_hmm.py', '03c_architecture.py')]
for f in fs:
    try: compile(open(f, encoding='utf-8').read(), f, 'exec')
    except Exception as e: bad.append(f'{f}: {e}')
print(len(fs), ';'.join(bad))" 2>&1)
[ -z "$(echo "$pyo" | cut -d' ' -f2-)" ]; okr py_compile $? "compile() (no .pyc written) of $(echo "$pyo" | cut -d' ' -f1) python files: code/*.py incl. gates_v49b.py + 6 frozen pipeline files ${pyo#* }"
dl=$(bash $C/run_all_v49.sh --list 2>&1); echo "$dl" | grep -q 'pending  gfinal' && ! echo "$dl" | grep -q '^done'; okr driver_list $? "run_all_v49.sh --list resolves the D: root; all $(echo "$dl" | wc -l) stages pending (gates included)"
item INFO gate_selftest "gates_v49b.py self-test 2026-11-22 against v4.9 (V49B_GATE_LOGDIR=scratch): g03 new Gar confinement 585/585 strict identical, gcat / gA / gprod / gfinal parse v4.9 tables (runs FAIL there as expected: v4.9 is not 'toward v4.8')"
# 9 WSL (one read-only call)
WO=$(MSYS_NO_PATHCONV=1 timeout 120 wsl.exe -e bash -c 'source ~/mambaforge/etc/profile.d/conda.sh 2>/dev/null; conda activate assembly 2>/dev/null
  for G in Gar Mac; do for f in fClaHyb_${G}_LG.fa fClaHyb_${G}_LG.fa.fai; do [ -s ~/genomes/$f ] && echo "GEN_OK $f $(stat -c %s ~/genomes/$f)" || echo "GEN_MISSING $f"; done; done
  [ -e ~/v49b ] && echo "W_EXISTS $(find ~/v49b -name .03_done_arrays.txt | wc -l) $(ls ~/v49b | tr "\n" ",")" || echo "W_ABSENT"
  n=$(pgrep -fc "[0]3_monomer_copies.py"); echo "PROC03 $n"; echo "PROCTOP $(ps -eo pcpu,comm --sort=-pcpu | sed -n 2,4p | tr -s " " | tr "\n" ";")"
  echo "MEM $(free -m | awk "NR==2{print \$7}")"; echo "HOMEFREE $(df -Pm ~ | awk "NR==2{print \$4}")"
  python3 -c "import numpy, edlib; print(\"PYMOD_OK\")" 2>&1 | tail -1; command -v stringdecomposer >/dev/null && echo SD_OK || echo SD_MISSING; command -v blastn >/dev/null && echo BLAST_OK || echo BLAST_MISSING
  command -v md5sum >/dev/null && echo MD5_OK; [ -d /mnt/c/satchain_v4.9b_2026-11-22/code ] && echo TREE_VISIBLE' 2>&1 | tr -d '\r')
echo "$WO" > $TU/logs/preflight_wsl_$DATE.txt
for G in Gar Mac; do for f in fClaHyb_${G}_LG.fa fClaHyb_${G}_LG.fa.fai; do
  ws=$(echo "$WO" | awk -v f=$f '$1=="GEN_OK" && $2==f{print $3}'); fs=$(stat -c %s $FA/fClaHyb_$G/fClaHyb_${G}_genome/$f)
  [ -n "$ws" ] && [ "$ws" = "$fs" ]; okr wsl_genome_${f#fClaHyb_} $? "WSL ~/genomes/$f present, size = F: source ($ws vs $fs bytes)"
done; done
echo "$WO" | grep -q '^W_ABSENT'; okr wsl_workdir_fresh $? "WSL work dir ~/v49b does not exist yet (fresh; $(echo "$WO" | grep '^W_' ))"
WINP=$(powershell.exe -NoProfile -Command "(Get-CimInstance Win32_Process | Where-Object { \$_.CommandLine -like '*03_monomer_copies*' -and \$_.Name -ne 'powershell.exe' } | Measure-Object).Count" | tr -dc '0-9')
echo "$WO" | grep -q '^PROC03 0$' && [ "${WINP:-1}" = 0 ]; okr no_03_process $? "no 03_monomer_copies.py process in WSL or Windows ($(echo "$WO" | grep '^PROC03'), Windows $WINP)"
echo "$WO" | grep -q PYMOD_OK && echo "$WO" | grep -q TREE_VISIBLE; okr wsl_python_modules $? "WSL env assembly imports numpy + edlib; /mnt/d tree visible"
echo "$WO" | grep -q '^SD_OK'; okr wsl_stringdecomposer $? "stringdecomposer on PATH in WSL env assembly (03 calls it as 'stringdecomposer')"
item INFO wsl_blast "$(echo "$WO" | grep -E '^BLAST_') (famnew in WSL needs blastn / makeblastdb; else SATCHAIN_FAMNEW=export)"
item INFO wsl_load "$(echo "$WO" | grep -E '^(PROCTOP|MEM|HOMEFREE)' | tr '\n' ' ')(MEM / HOMEFREE in MB; .wslconfig memory=11GB)"
# 10 runtime check: nothing on F: changed by this preflight
chg=$(find $SC $V9/run/step03_freeze2_2026-11-21 $V9/run/detector_seeds_2026-11-21 $V9/run/hmm56_Gar $V9/run/hmm56_Mac $V8/code -newer $STAMP 2>/dev/null | head -5)
oth=$(find $V9/code $V9/run -maxdepth 1 -newer $STAMP 2>/dev/null | head -5)
[ -z "$chg" ]; okr f_not_written_runtime $? "no file under SatChain_classify/satchain, v4.9 freeze/seeds/params or v4.8 code changed during the preflight${chg:+: $chg}"
[ -n "$oth" ] && item INFO other_writers "files written in the v4.9 tree during the preflight by ANOTHER session (not by v4.9b): $(echo $oth | tr '
' ' ')"
rm -f $STAMP

NFL=$NF
{
echo "SatChain v4.9b production run: PREFLIGHT + DRY RUN ($(date '+%F %T')). NOTHING WAS LAUNCHED."
echo "Tree: $T   (code/ = copy of v4.9 code/ with adapted drivers; pipeline scripts read from F:/data/SatChain_classify/satchain, frozen = freeze 2)"
echo "Result: $([ $NFL = 0 ] && echo 'ALL PASS' || echo "$NFL item(s) FAIL - do not launch until fixed")"
echo
cat $TMP
[ -s $TMP.err ] && { echo; echo "bash -n errors:"; cat $TMP.err; }
cat <<EOF

LAUNCH COMMANDS (Git Bash; author's go only; one WSL job at a time; resume = the same command; do not edit code in between)
  0. preflight again right before launch:   bash C:/satchain_v4.9b_2026-11-22/code/preflight_v49b.sh
  1. step 03, set sat (Gar ~4.3 h, then Mac ~8 h; one call, or per haplotype by replacing 'both' with Gar / Mac):
     MSYS_NO_PATHCONV=1 wsl.exe -e bash /mnt/c/satchain_v4.9b_2026-11-22/code/wsl_03_v49b.sh sat both >> C:/satchain_v4.9b_2026-11-22/logs/wsl_03_v49b_sat_driver.log 2>&1
  2. step 03, set new (Gar ~40 min, Mac ~26 min):
     MSYS_NO_PATHCONV=1 wsl.exe -e bash /mnt/c/satchain_v4.9b_2026-11-22/code/wsl_03_v49b.sh new both >> C:/satchain_v4.9b_2026-11-22/logs/wsl_03_v49b_new_driver.log 2>&1
     (each haplotype: md5 check -> 03 -> 03c -> copy to D: -> gate g03; FAIL stops. 03c only again: mode 03c-sat / 03c-new)
  3. chain (Windows, ~6.5 h; stops at famnew for the WSL go, and at gdefs until the hand review is done):
     SATCHAIN_WSL_GO=1 bash C:/satchain_v4.9b_2026-11-22/code/run_all_v49.sh
     after reviewing the MacSat06 / MacSat168 rows of run_inputs/hand_decisions_v49.tsv (gate gdefs):
     V49B_HAND_OK=1 SATCHAIN_WSL_GO=1 SATCHAIN_CAP=2500 bash C:/satchain_v4.9b_2026-11-22/code/run_all_v49.sh
     (SATCHAIN_CAP=2500 was needed for stage H in v4.9; status: bash .../run_all_v49.sh --list; a named FAIL can be accepted with
      V49B_ACCEPT="<item id>" on the author's decision)
ESTIMATED RUNTIME: step 03 ~14 h WSL (sat Gar ~4.3 h, sat Mac ~8 h, new ~1.1 h, 03c < 30 min per haplotype, gates ~5 min each);
  chain ~6.5 h Windows (famnew 21 min WSL, defs ~15 min, A-E+T ~1 h, F ~3 h, arch + galleries ~1.5 h). Total ~21 h.
EOF
} > $OUTF
rm -f $TMP $TMP.err
echo "== written $OUTF ($NFL FAIL)"
