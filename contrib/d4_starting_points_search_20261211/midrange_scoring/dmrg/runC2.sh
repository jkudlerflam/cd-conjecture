#!/bin/bash
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
while pgrep -f "prod.py 1 48 0.1" > /dev/null; do sleep 5; done
timeout 900 python prod.py 1 48 1.0 "1212;0033" 96,192 data/q1_L48_J1.0.json >> logs/q1_L48.log 2>&1
for L in 32 64; do timeout 1200 python prod.py 1 $L 0.5 "$( [ $L = 32 ] && echo '1111;2011;0022' || echo '2222;3122;0044')" 96,192 data/q1_L${L}_J0.5.json >> logs/q1_J05.log 2>&1; done
timeout 1500 python prod.py 3 54 0.1 "333;423;009" 96,192 data/q3_L54_J0.1.json >> logs/q3_L54.log 2>&1
timeout 1500 python prod.py 1 128 0.25 "4444;5344" 128,256 data/q1_L128_J0.25.json >> logs/q1_L128.log 2>&1
