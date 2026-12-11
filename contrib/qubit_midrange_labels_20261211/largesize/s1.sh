#!/bin/bash
# stream 1 (revised): q=1 nu=1/8 J=J2=0.25, convergence-first
export OMP_NUM_THREADS=1
python prod.py 1 96 3,3,3,3 0.25 64,128,256,400 0
python prod.py 1 128 4,4,4,4 0.25 64,128,256,400 1
python prod.py 1 96 0,0,6,6 0.25 64,128,256,400 0
python prod.py 1 96 4,2,3,3 0.25 64,128,256,400 0
python prod.py 1 128 0,0,8,8 0.25 64,128,256,400 0
