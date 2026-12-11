#!/bin/sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "$1" | tr ';' '\n' | while read F var V L chi; do
  [ -z "$F" ] && continue
  echo "== F=$F var=$var V=$V L=$L chi=$chi"; timeout 1500 python3 fin.py $F $var $V $L $chi 2>&1 | grep --line-buffered -v canonical
done
