#!/bin/sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 free.py chiral11 8192 80 500
python3 free.py wall6 8192 60 1000
python3 free.py wall3 16384 40 2000
