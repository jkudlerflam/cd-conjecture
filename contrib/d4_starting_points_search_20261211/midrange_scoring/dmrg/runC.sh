#!/bin/bash
# small sizes for N-scaling and entanglement vs L (q=1 L=32,48; q=3 L=36,54)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
python validate.py > logs/validate_open2.log 2>&1
for J in 0.25 0.1 1.0; do
  timeout 1200 python prod.py 1 32 $J "1111;2011;0022;0004" 96,192 data/q1_L32_J$J.json >> logs/q1_L32.log 2>&1
  timeout 1200 python prod.py 3 36 $J "222;312;033;006" 96,192 data/q3_L36_J$J.json >> logs/q3_L36.log 2>&1
done
for J in 0.25 0.1 1.0; do
  timeout 1800 python prod.py 1 48 $J "1212;2112;0033;0006" 96,192 data/q1_L48_J$J.json >> logs/q1_L48.log 2>&1
  timeout 1800 python prod.py 3 54 $J "333;423;045;009" 96,192 data/q3_L54_J$J.json >> logs/q3_L54.log 2>&1
done
