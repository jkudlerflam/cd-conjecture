#!/bin/bash
# usage: gapper_suite.sh NAME RP "Ls" "bonds" OUT
export OMP_NUM_THREADS=1
for L in $3; do for b in $4; do
  timeout 3000 python3 gapper_literal.py $1 $2 $L $b 1 0.25,0.5,1,2,3,4,5 >> $5 2>>$5.err
done; done
