#!/bin/bash
# L=8,12 checks of period-4 points of the SU(2)xSU(2) spin-orbital sphere, plus 2 decoupled XX legs calibration.
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")"
python confirm.py so_sphere "al=0,be=1.5707963" --Ls 8,12 --entL 12 --tag SSTT_only --out data/confirm_so.jsonl --ks '12:0;6;5;7;3'
python confirm.py so_sphere "al=-0.633,be=1.185" --Ls 8,12 --entL 12 --tag so_p4a --out data/confirm_so.jsonl --ks '12:0;6;5;7;3'
