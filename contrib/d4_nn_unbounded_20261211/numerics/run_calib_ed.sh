#!/bin/bash
# Ring-ED calibration runs (regenerate data/ed/*.json). ~15 min total on 1 core.
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd "$(dirname "$0")"
for m in two_xx two_xx_v03 xx_spec ladder; do
  python tools/edscan.py $m 6 7 8 9 10 --nev 4 --Q half --out data/ed/$m.json > data/ed/$m.log 2>&1
done
for m in ising2 aklt; do
  python tools/edscan.py $m 6 7 8 9 10 --nev 4 --out data/ed/$m.json > data/ed/$m.log 2>&1
done
