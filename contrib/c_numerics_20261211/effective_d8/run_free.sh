#!/bin/sh
# free-model queue: member N dps lmax (cells); ring of N=32768 cells approximates the infinite chain
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 free.py coef2 32768 30 1000
python3 free.py control:0.412580655414,2.717873090274 32768 0 1000
python3 free.py wall2 32768 30 4000
python3 free.py wall3 32768 40 2600
python3 free.py wall6 32768 60 1300
python3 free.py wall4 32768 50 2000
python3 free.py wall5 32768 55 1600
python3 free.py wall10 16384 90 700
