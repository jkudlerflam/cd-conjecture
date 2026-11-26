#!/bin/bash
cd "$(dirname "$0")"
until grep -q "CHAIN1 DONE" chain1.log 2>/dev/null; do sleep 30; done
PY=~/opt/anaconda3/bin/python
export MKL_NUM_THREADS=3 OMP_NUM_THREADS=3
run2() { for t in "$@"; do nice -n 5 $PY run_fam.py cfg/$t.json out >> out/$t.log 2>&1; (cd meas && nice -n 5 $PY anom4.py ../out/$t.json ../out/ckpt/$t.npz m/${t}_anom.json >> m/anom_$t.log 2>&1; nice -n 5 $PY meas_real.py run ../out/$t.json ../out/ckpt/$t.npz m/${t}_meas.json --numpy >> m/$t.log 2>&1); done; }
run2 f8_L192_P0 f8_L96_P0 f8_L160_P0 a40_L64_P0 a40_L128_P0 a4_L64_P0 a4_L128_P0 &
run2 f8_L192_P1 f8_L96_P1 f8_L160_P1 a40_L64_P1 a40_L128_P1 a4_L64_P1 a4_L128_P1 &
wait
echo CHAIN2 DONE
