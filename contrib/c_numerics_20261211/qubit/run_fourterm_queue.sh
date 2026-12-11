#!/bin/bash
# Tasks B(ii)/(iii) as actually run (one thread each; ~1.5 h in total on the shared 4-core box).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
python3 fourterm.py check                                                    # real frame == Pauli Hamiltonian
python3 fourterm.py idmrg 0.1875 1.783 32,48,64,96,128,192,256               # (iii), real MPS, no pin
python3 fourterm.py idmrg 0.125 1.755 32,48,64,96,128,192,256 0.02          # (ii), complex MPS, chirality pinned at chi=32 then released
python3 fourterm.py calib xx2 48,64,96,128,192                              # c = 2 control (two decoupled XXZ chains)
python3 fourterm.py calib xxz 48,64,96,128,192                              # c = 1 control (XXZ, Delta = 0.5)
