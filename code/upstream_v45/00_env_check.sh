#!/usr/bin/env bash
# COMPARISON RECOMMENDATION [DESIGN_ONLY]: retain this entry-point/helper for legacy comparability; log inputs, hashes, strategy versions and per-subgenome outputs.
# 00_env_check.sh  -- fail early and say exactly what is missing
set -uo pipefail
miss=0
need_bin() {
  if command -v "$1" >/dev/null 2>&1; then
    printf "  ok    %-22s %s\n" "$1" "$($2 2>&1 | head -1 | cut -c1-60)"
  else
    printf "  MISS  %-22s %s\n" "$1" "$3"; miss=1
  fi
}
need_py() {
  if python3 -c "import $1" 2>/dev/null; then
    v=$(python3 -c "import $1;print(getattr($1,'__version__','?'))" 2>/dev/null)
    printf "  ok    %-22s %s\n" "python:$1" "$v"
  else
    printf "  MISS  %-22s pip install %s\n" "python:$1" "$2"; miss=1
  fi
}
echo "--- 00  environment"
need_bin trf              "trf -v"                 "https://github.com/Benson-Genomics-Lab/TRF  (or: conda install -c bioconda trf)"
if [[ "${DECOMPOSER:-both}" != "alt" ]]; then
  need_bin stringdecomposer "stringdecomposer --help" "https://github.com/ablab/stringdecomposer  (git clone; make; make install)"
fi
if [[ "${DECOMPOSER:-both}" != "sd" && "${ALT_TOOL:-trash}" == "trash" ]]; then
  if command -v TRASH_run.sh >/dev/null 2>&1 || command -v TRASH >/dev/null 2>&1; then
    printf "  ok    %-22s %s\n" "TRASH" "Method B available"
  else
    printf "  --    %-22s %s\n" "TRASH" "not found; Method B skipped, gate G5 not evaluable"
  fi
fi
# samtools is optional: FASTA is read in Python, nothing in the pipeline shells out to it
if command -v samtools >/dev/null 2>&1; then
  printf "  ok    %-22s %s\n" "samtools" "$(samtools --version 2>&1 | head -1)"
else
  printf "  --    %-22s %s\n" "samtools" "optional, not used by this pipeline"
fi
need_py numpy numpy
need_py edlib edlib
need_py Bio biopython

if [[ $miss -eq 1 ]]; then
  cat <<'EOF'

One-liner for a clean laptop env:

  conda create -n satv2 -c conda-forge -c bioconda -y \
      python=3.11 trf samtools numpy biopython
  conda activate satv2
  pip install edlib
  git clone https://github.com/ablab/stringdecomposer.git
  cd stringdecomposer && make && make install && cd ..
  # verify the build reproduces the shipped reference:
  make test_launch

EOF
  exit 1
fi
echo "  environment ok"
