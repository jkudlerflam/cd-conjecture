#!/bin/sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 free.py chiral11 8192 80 2000
python3 free.py wall10 16384 90 4000
python3 free.py dyadic11 8192 60 2000
python3 free.py wall5 65536 55 10000
