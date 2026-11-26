#!/bin/bash
cd "$(dirname "$0")"
until grep -q "^done" out/f8_L128_P0.log 2>/dev/null && grep -q "^done" out/f8_L128_P1.log 2>/dev/null; do sleep 15; done
export MKL_NUM_THREADS=6 OMP_NUM_THREADS=6
PY=~/opt/anaconda3/bin/python
for t in f8_L64_P0 f8_L64_P1 f8_L128_P0 f8_L128_P1; do (cd meas && nice -n 5 $PY meas_real.py run ../out/$t.json ../out/ckpt/$t.npz m/${t}_meas.json --numpy >> m/$t.log 2>&1); done
for t in f8_L256_P0 f8_L256_P1; do
  nice -n 5 $PY run_fam.py cfg/$t.json out >> out/$t.log 2>&1
done
for t in f8_L256_P0 f8_L256_P1; do (cd meas && nice -n 5 $PY meas_real.py run ../out/$t.json ../out/ckpt/$t.npz m/${t}_meas.json --numpy >> m/$t.log 2>&1); done
echo CHAIN1 DONE
