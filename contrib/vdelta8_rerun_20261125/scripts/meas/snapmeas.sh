#!/bin/bash
# snapmeas.sh: measure every new snapshot (out/ckpt/<tag>_chi<N>.npz) with anom4.py once
cd "$(dirname "$0")"
while true; do
  for f in ../out/ckpt/*_chi*.npz; do
    t=$(basename $f .npz)
    case $t in f8_*|a40_L128_P0_chi384|a4_*) continue;; esac
    [ -s m/${t}_anom.json ] && continue
    [ -s ../out/$t.json ] || continue
    MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 nice -n 5 ~/opt/anaconda3/bin/python anom4.py ../out/$t.json $f m/${t}_anom.json >> m/snapmeas.log 2>&1
  done
  sleep 30
done
