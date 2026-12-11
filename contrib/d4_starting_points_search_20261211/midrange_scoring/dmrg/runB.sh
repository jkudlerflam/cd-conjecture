#!/bin/bash
# worker B: q=3, nu=1/6, L=72 (N=12)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
for J in 0.25 0.1 1.0; do
  timeout 2400 python prod.py 3 72 $J "444;534;543;066;0012" 128,256,512 data/q3_L72_J$J.json >> logs/q3_L72.log 2>&1
done
