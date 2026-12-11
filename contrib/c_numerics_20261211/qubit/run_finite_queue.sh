#!/bin/bash
# Task B(ii): open-chain chi ladder at delta=1/8, h=1.755 (real MPS, no pin, as in qubit_chiral_unpinned_20261207).
# (trimmed for the shared machine: L=48 to chi=384, L=80 to 256, L=160 to 256)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
[ -n "$WAITPID" ] && while kill -0 $WAITPID 2>/dev/null; do sleep 10; done
[ -z "$WAITPID" ] && python3 fourterm.py finite 0.125 1.755 48 1 64,128,256,384
python3 fourterm.py finite 0.125 1.755 80 1 64,128,256
python3 fourterm.py finite 0.125 1.755 160 0 64,128,256
