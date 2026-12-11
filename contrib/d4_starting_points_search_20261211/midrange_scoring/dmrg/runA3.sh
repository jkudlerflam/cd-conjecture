#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
while pgrep -f calib.py > /dev/null; do sleep 10; done
timeout 1500 python prod.py 1 96 0.25 "3333;4233" 128,256 data/q1_L96_J0.25.json >> logs/q1_L96.log 2>&1
timeout 1500 python prod.py 1 64 0.25 "2222;3122" 256,384 data/q1_L64chi_J0.25.json >> logs/q1_L64chi.log 2>&1
