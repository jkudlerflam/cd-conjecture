#!/bin/sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for V in $2; do
  echo "== F=$1 var=$3 V=$V"; timeout 1500 python3 idmrg.py $1 $3 $V ${4:-64,128,256,384}
done
