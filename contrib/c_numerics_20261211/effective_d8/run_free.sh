#!/bin/sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 free.py wall3 65536 40 8000
python3 free.py wall6 32768 60 12000
