#!/bin/bash
# worker A: q=1, nu=1/8, L=64 (N=8): balanced / imbalanced / two-residue / single, J=0.25 then 0.1, 1.0
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
for J in 0.25 0.1 1.0; do
  timeout 2400 python prod.py 1 64 $J "2222;3122;3212;0044;4040;0008" 128,256,512 data/q1_L64_J$J.json >> logs/q1_L64.log 2>&1
done
