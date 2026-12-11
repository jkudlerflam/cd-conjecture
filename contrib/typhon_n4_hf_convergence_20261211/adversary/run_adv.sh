#!/bin/bash
# Adversary wrapper: run one python script with args, stdout -> $TYPHON_RESULTS/<OUTNAME>
# Usage (from src/): bash contrib/typhon_n4_hf_convergence_20261211/adversary/run_adv.sh OUTNAME script.py args...
set -euo pipefail
out=$1; shift
mkdir -p contrib/d8_chiral_stability_20261211/velocity_scaling/data
python "$@" > "$TYPHON_RESULTS/$out"
# hf_shift.py writes its json beside itself; copy any such file
cp contrib/d8_chiral_stability_20261211/velocity_scaling/data/hf_*.json "$TYPHON_RESULTS/" 2>/dev/null || true
