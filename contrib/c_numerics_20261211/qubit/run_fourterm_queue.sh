#!/bin/bash
# Production queue for task B(ii)/(iii); one thread.
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
python3 fourterm.py idmrg 0.1875 1.783 32,48,64,96,128,192,256
python3 fourterm.py idmrg 0.125 1.755 32,48,64,96,128,192,256
