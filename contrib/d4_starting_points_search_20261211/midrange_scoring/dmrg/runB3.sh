#!/bin/bash
# q=3 content landscape: all 28 compositions at L=36 (exact chi), J=0.25 and 0.1; selected at L=54 (chi 96)
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
ALL36=$(python -c "import itertools;print(';'.join(''.join(map(str,c)) for c in itertools.product(range(7),repeat=3) if sum(c)==6))")
timeout 1200 python prod.py 3 36 0.25 "$ALL36" 96,192 data/scan_q3_L36_J0.25.json >> logs/scan_q3.log 2>&1
timeout 1500 python prod.py 3 54 0.25 "531;135;513;315;153;351;432;234;522;612;441" 64,96 data/scan_q3_L54_J0.25.json >> logs/scan_q3.log 2>&1
timeout 1200 python prod.py 3 36 0.1 "$ALL36" 96,192 data/scan_q3_L36_J0.1.json >> logs/scan_q3.log 2>&1
python validate.py > logs/validate_open2.log 2>&1
