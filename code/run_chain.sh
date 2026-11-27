#!/bin/bash
# one sequential chain; run once: bash code/run_chain.sh  (cwd = lane folder)
set -e
for s in mp01_recurrence mp05_profile_calls_controls mp03_token_nulls mp04_sequence_indices mp06_assemble_graph_json mp07_figures; do
  echo "=== $s $(date +%H:%M:%S)"; python -u code/$s.py > RESULTS/_${s}_stdout.txt 2>&1
done
echo CHAIN_DONE $(date +%H:%M:%S)
