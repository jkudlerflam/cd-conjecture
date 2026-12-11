#!/bin/bash
# L=8,12 confirmation of SU(4)-like (period-4) spin-3/2 points. mu = (lam1-lam0, lam2-lam0, lam3-lam0).
# (su4 point was run first with all 12 momenta; P3-only point is frustration-free with a huge zero-energy GS manifold: skipped)
export NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$(dirname "$0")"
for p in "l1=-0.382,l2=-0.830,l3=-0.406:p4top" \
         "l1=-0.077,l2=-0.945,l3=-0.317:p4b" "l1=0.711,l2=-0.644,l3=-0.283:p4c" "l1=-0.527,l2=-0.775,l3=0.350:p4d"; do
  python confirm.py spin32_lam "${p%%:*}" --Ls 8,12 --entL 12 --tag "${p##*:}" --out data/confirm_p4.jsonl --ks '12:0;6;5;3'
done
