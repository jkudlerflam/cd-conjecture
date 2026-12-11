#!/bin/bash
# worker for search_P.py: run_P.sh <pi> <wl> <nchunks>; chunks claimed via mkdir locks; waits for run_C4.sh
cd "$(dirname "$0")"
mkdir -p .locks
while pgrep -f "run_C4.sh" > /dev/null; do sleep 5; done
for c in $(seq 0 $(($3 - 1))); do
  if mkdir .locks/P$1w$2_$c 2>/dev/null; then
    OMP_NUM_THREADS=1 timeout 595 python search_P.py $1 $2 $c $3 >> log_P$1w$2.txt 2>&1
  fi
done
