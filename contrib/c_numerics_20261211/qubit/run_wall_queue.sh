#!/bin/bash
# Task B(i) as actually run (one thread).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
python3 wall_ed.py                                            # sector selection on open chains, p = 3..7 reduction
# logical SU(2) (p=3) and SU(3) (p=4) open chains: the exact reduction of the qubit chain at aligned cuts
for m in 32 64 128; do python3 wall_dmrg.py logical 3 $m 128; done
for m in 12 24; do python3 wall_dmrg.py logical 4 $m 256; done
python3 wall_dmrg.py logical 4 48 128
python3 wall_dmrg.py logical 4 96 160
# qubit chain (range-10 MPO) started from the exactly embedded logical ground state, then qubit two-site DMRG + mixer
python3 wall_dmrg.py embed 3 32 64 128 0.0
python3 wall_dmrg.py embed 4 12 64 192 1.0
# direct qubit DMRG from a product state in the tiled sector (stalls 4.7e-4 above the ground energy)
python3 wall_dmrg.py qubit 4 16 128 1.0
