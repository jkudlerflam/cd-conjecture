#!/bin/bash
# worker: claims chunks of the class-C length-4 search via mkdir locks (2 workers max)
cd "$(dirname "$0")"
mkdir -p .locks
for c in $(seq 0 23); do
  if mkdir .locks/C$c 2>/dev/null; then
    OMP_NUM_THREADS=1 timeout 590 python monoid_search4.py C $c 24 >> log4_C.txt 2>&1
  fi
done
