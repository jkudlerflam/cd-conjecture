#!/bin/sh
# band proxies with the certified members' Fermi momenta: F=2 (wall n=2), F=3 (wall n=3), F=4 (wall n=6)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
K2=0.809417375509,2.33217528746
K3=0.388825241685,1.570796327806,2.752767414022
K4=0.587479955077,1.257302378964,1.88429027465,2.554112698538
for N in 32 64; do
 for V in 0.5 -0.5 2; do
  for K in $K2 $K3 $K4; do
   python3 -W ignore dmrg.py band $V $N 300 $K | tail -1
  done
 done
done
