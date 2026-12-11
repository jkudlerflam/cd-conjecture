#!/bin/bash
# chi refinement for the all-residue states (q=1 L=64), then q=1 L=96 balanced / two / single at J=0.25
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
while pgrep -f runA.sh > /dev/null; do sleep 10; done
timeout 900 python calib.py > logs/calib.log 2>&1
timeout 1500 python prod.py 1 64 0.25 "2222;3122" 192,384 data/q1_L64chi_J0.25.json >> logs/q1_L64chi.log 2>&1
timeout 1500 python prod.py 1 96 0.25 "3333;0066;0,0,0,12" 192,384 data/q1_L96_J0.25.json >> logs/q1_L96.log 2>&1
