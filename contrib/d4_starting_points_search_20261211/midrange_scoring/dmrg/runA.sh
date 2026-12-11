#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
for J in 0.25 0.1; do
  timeout 2400 python prod.py 1 64 $J "2222;3122;0044;0008" 96,192 data/q1_L64_J$J.json >> logs/q1_L64.log 2>&1
done
timeout 2400 python prod.py 1 64 1.0 "2222;0044" 96,192 data/q1_L64_J1.0.json >> logs/q1_L64.log 2>&1
