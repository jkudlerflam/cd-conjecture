#!/bin/bash
# iDMRG finite-entanglement-scaling calibration (data/fes/*.json); ~10-30 min per model on one core
export OMP_NUM_THREADS=1
cd "$(dirname "$0")"
for m in ising2 xx_spec two_xx two_xx_v03 ladder; do
  python tools/fes.py $m --cell 2 --chis 16,24,32,48,64,96 --out data/fes/$m.json > data/fes/$m.out 2>&1
done
