#!/bin/bash
# Production queue for task B(i); one thread.  ~40 min on a loaded 4-core box.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
for m in 32 64 128; do python3 wall_dmrg.py logical 3 $m 128; done
for m in 24 48 96; do python3 wall_dmrg.py logical 4 $m 256; done
python3 wall_dmrg.py embed 3 32 64 128 0.0
python3 wall_dmrg.py embed 4 24 128 256 1.0
for m in 24 48 96; do python3 wall_dmrg.py logical 4 $m 256; done
