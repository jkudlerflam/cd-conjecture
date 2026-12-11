#!/bin/bash
# n=2 PR8 thresholds, N=6 Lsq=10 (squeezed density 0.6), s=1..2 all contents; plus U=0 free control
cd "$(dirname "$0")"
for U in 0 0.5 1 2 4 8 16; do python pr8.py 2 6 10 1 $U; done
for U in 0.25 0.5 1 2 4 8; do python pr8.py 2 6 10 2 $U; done
