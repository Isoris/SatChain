#!/usr/bin/env bash
# stop the fresh-run step-03 jobs in WSL (the wrapper first, then the workers and StringDecomposer); 03 resumes from its checkpoint
pkill -f wsl_03.sh; sleep 1
pkill -f 03_monomer_copies.py; pkill -f stringdecomposer; sleep 3
echo "left: $(pgrep -fc '03_monomer_copies.py|stringdecomposer' || true)"; free -m | sed -n 2p
