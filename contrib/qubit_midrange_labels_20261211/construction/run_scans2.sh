#!/bin/bash
# second batch: a=3 reruns (P2-level counter-jets), a=2 (adjacent-pair-only seeds), and multi-order seeds at larger lam
# (lam=0.05: quadratic/cross terms visible) incl. grading-breaking seeds.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
while pgrep -f run_scans.sh > /dev/null; do sleep 20; done
for spec in "3 15 6 3 1e-3" "3 15 7 3 1e-3" "3 15 6 2 1e-3" "3 15 7 2 1e-3" "1 16 7 2 1e-3" "1 16 8 2 1e-3" \
            "3 15 7 2,3,4,5 0.05" "1 16 8 2,3,4,5 0.05"; do
  set -- $spec
  python scan_random.py $1 $2 $3 $4 $5 2 > logs/scan_q$1_L$2_R$3_a$4_lam$5.log 2>&1
done
for spec in "3 15 7 3,4,5 0.05" "1 16 8 3,4,5 0.05"; do
  set -- $spec
  python scan_random.py $1 $2 $3 $4 $5 2 anyparity > logs/scan_q$1_L$2_R$3_a$4_lam$5_anyparity.log 2>&1
done
