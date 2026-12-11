#!/bin/bash
# usage: runopt.sh d l r iters seeds...
d=$1; l=$2; r=$3; it=$4; shift 4
for s in "$@"; do OMP_NUM_THREADS=1 timeout 1500 python3 optimize.py $d $l $r $s $it $EXTRA >> logs/opt_d${d}_l${l}_r${r}${TAG}.log 2>&1; done
