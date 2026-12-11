#!/bin/bash
# random-seed composite scans (1 core). Usage: bash run_scans.sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for spec in "3 15 6 5" "3 15 6 4" "3 15 6 3" "3 15 7 5" "3 15 7 4" "3 15 7 3" "1 16 7 5" "1 16 7 4" "1 16 7 3" "1 16 8 5" "1 16 8 4" "1 16 8 3"; do
  set -- $spec
  python scan_random.py $1 $2 $3 $4 1e-3 2 > logs/scan_q$1_L$2_R$3_a$4.log 2>&1
done
