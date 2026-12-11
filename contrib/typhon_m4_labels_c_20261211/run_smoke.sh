#!/bin/bash
# Typhon smoke job (from src/), 8 CPUs: ED cross-checks at L=32, 48, DMRG of the same K3 model, L=64 timing probe.
# The L=48 ED (pure Python build, single thread) runs in the background alongside the DMRG steps.
set -uo pipefail
D=contrib/typhon_m4_labels_c_20261211
R="${TYPHON_RESULTS:-../results}"; mkdir -p "$R"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python $D/smoke_ed.py --L 48 --J 0.1 --out "$R/smoke_ed_L48.json" > "$R/smoke_ed_L48.log" 2>&1 &
EDPID=$!
export OMP_NUM_THREADS=6 OPENBLAS_NUM_THREADS=6 MKL_NUM_THREADS=6
python $D/smoke_ed.py --L 32 --J 0.1 --out "$R/smoke_ed_L32.json"
python $D/m4c_dmrg.py --L 32 --J 0.1 --sectors 0,2,4 --chis 64,128 --bs 8 --E-tol 1e-11 --out "$R/smoke_dmrg_L32_bs8.json"
python $D/m4c_dmrg.py --L 32 --J 0.1 --sectors 0 --start product --chis 64,128 --bs 8 --E-tol 1e-11 --out "$R/smoke_dmrg_L32_bs8_product.json"
python $D/m4c_dmrg.py --L 48 --J 0.1 --sectors 2,0 --chis 64,128,256 --bs 8 --max-sweeps 8 --out "$R/smoke_dmrg_L48_bs8.json"
python $D/m4c_dmrg.py --L 48 --J 0.1 --sectors 2 --chis 64,128 --bs 12 --max-sweeps 8 --out "$R/smoke_dmrg_L48_bs12.json"
python $D/m4c_dmrg.py --L 64 --J 0.25 --sectors 0 --chis 128,256 --bs 8 --max-sweeps 6 --out "$R/smoke_timing_L64_J0.25.json"
wait $EDPID; cat "$R/smoke_ed_L48.log"
python $D/smoke_check.py "$R"
