#!/bin/bash
# solo.sh <threads> <tag>: one run plus its anomalous correlators and C193 measurement
cd "$(dirname "$0")"; export MKL_NUM_THREADS=$1 OMP_NUM_THREADS=$1; PY=~/opt/anaconda3/bin/python; t=$2
nice -n 5 $PY run_fam.py cfg/$t.json out >> out/$t.log 2>&1
cd meas && nice -n 5 $PY anom4.py ../out/$t.json ../out/ckpt/$t.npz m/${t}_anom.json >> m/anom_$t.log 2>&1
nice -n 5 $PY meas_real.py run ../out/$t.json ../out/ckpt/$t.npz m/${t}_meas.json --numpy >> m/$t.log 2>&1
nice -n 5 $PY kappa.py ../out/ckpt/$t.npz m/${t}_kappa.json >> m/kappa_$t.log 2>&1
echo SOLO DONE $t
