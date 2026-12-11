#!/bin/bash
# Ring-ED ground-state entanglement for the calibration models (output data/ent/*.txt)
export OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1
cd "$(dirname "$0")"; mkdir -p data/ent
python tools/entring.py two_xx 6 10 --n 0 --Q half > data/ent/two_xx.txt
python tools/entring.py two_xx_v03 6 10 --n 0 --Q half > data/ent/two_xx_v03.txt
python tools/entring.py xx_spec 6 10 --Q half > data/ent/xx_spec.txt
python tools/entring.py ising2 8 10 --n 0 > data/ent/ising2.txt
python tools/entring.py ladder 8 10 --n 0 --Q half > data/ent/ladder.txt
python tools/entring.py aklt 8 10 --n 0 > data/ent/aklt.txt
python tools/entring.py su4 8 --n 0 > data/ent/su4.txt
python tools/entring.py su4 12 --n 6 >> data/ent/su4.txt
