#!/bin/bash
# worker: class A, exactly 9 active configurations, length-4 labels; 16 chunks claimed via mkdir locks
cd "$(dirname "$0")"
mkdir -p .locks
while pgrep -f "run_C4.sh" > /dev/null; do sleep 5; done
for c in $(seq 0 15); do
  if mkdir .locks/A9_$c 2>/dev/null; then
    OMP_NUM_THREADS=1 timeout 595 python monoid_search4.py A 9 $c 16 9 >> log4_A9.txt 2>&1
  fi
done
