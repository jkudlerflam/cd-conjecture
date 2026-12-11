#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
while pgrep -f runB.sh > /dev/null; do sleep 10; done
timeout 1500 python prod.py 3 72 0.25 "444;534" 192,384 data/q3_L72chi_J0.25.json >> logs/q3_L72chi.log 2>&1
timeout 900 python prod.py 3 72 0.25 "0,0,12" 96,192 data/q3_L72_J0.25.json >> logs/q3_L72.log 2>&1
python validate.py > logs/validate_open2.log 2>&1
