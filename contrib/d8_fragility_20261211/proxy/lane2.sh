#!/bin/sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "$1" | tr ';' '\n' | while read F V chis ne no; do
  [ -z "$F" ] && continue
  echo "== F=$F V=$V ne=$ne no=$no"; timeout 1500 python3 idmrg2.py $F $V $chis $ne $no 2>&1 | grep --line-buffered -v canonical
done
