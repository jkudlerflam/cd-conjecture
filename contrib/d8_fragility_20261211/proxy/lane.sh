#!/bin/sh
# usage: lane.sh "F var V chis; F var V chis; ..."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "$1" | tr ';' '\n' | while read F var V chis; do
  [ -z "$F" ] && continue
  echo "== F=$F var=$var V=$V"; timeout 1500 python3 idmrg.py $F $var $V ${chis:-64,128,256,384} 2>&1 | grep --line-buffered -v canonical
done
