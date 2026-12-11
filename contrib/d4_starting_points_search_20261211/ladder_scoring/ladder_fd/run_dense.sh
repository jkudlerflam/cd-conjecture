#!/bin/sh
# m=3 mixing point at denser fillings rho = 1/3 and 2/9 (more particles per size): Luttinger zero modes + k spectra.
. ./env.sh
P=${1:-m3}
for LN in "12 4" "18 6" "24 8" "30 10" "18 4" "27 6" "36 8"; do
  set -- $LN; L=$1; N=$2; h=$((N/2))
  python3 lutt.py $P $L 0$h$h 12
  python3 lutt.py $P $L 00$N -
  python3 spectra.py $P $L $N 0$h$h,1$((h-1))$h,00$N,$(( (N+2)/3 ))$(( (N+1)/3 ))$((N/3)) 0,1,$((N/2)) 4
done
