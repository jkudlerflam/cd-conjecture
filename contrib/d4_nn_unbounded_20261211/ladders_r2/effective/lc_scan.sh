#!/bin/bash
# uniform label chain: A=[x,0,..], G=[0,-1,..]; usage: lc_scan.sh m N chi x1 x2 ...
m=$1; N=$2; chi=$3; shift 3
for x in "$@"; do
  A=$(python3 -c "print([$x]+[0]*($m-1))"); G=$(python3 -c "print([0]+[-1]*($m-1))")
  echo -n "x=$x "; OMP_NUM_THREADS=1 python3 lc_dmrg.py $m $N $chi "$A" "$G"
done
