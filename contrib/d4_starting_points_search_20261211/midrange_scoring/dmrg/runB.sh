#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
for J in 0.25 0.1; do
  timeout 2400 python prod.py 3 72 $J "444;534;066;0012" 96,192 data/q3_L72_J$J.json >> logs/q3_L72.log 2>&1
done
timeout 2400 python prod.py 3 72 1.0 "444;066" 96,192 data/q3_L72_J1.0.json >> logs/q3_L72.log 2>&1
