#!/bin/bash
# Typhon wrapper: run the adversary's independent HF check on the n=4 e=14 chiral member at one grid.
# Usage (from src/): bash contrib/typhon_n4_hf_convergence_20261211/run_hf.sh NODES PANELS
set -euo pipefail
A=contrib/d8_chiral_stability_20261211
python "$A/adversary/adv_hf_check.py" \
  "$A/nscaling/data/fermi_chiral_n4_e14_bpi_3.json" \
  "$A/nscaling/data/model_chiralrail_n4_arb.json" "$1" "$2" \
  > "$TYPHON_RESULTS/advhf_n4_e14_${1}_${2}.json"
