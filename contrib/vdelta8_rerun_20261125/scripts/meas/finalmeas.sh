#!/bin/bash
# finalmeas.sh tag ...: when a run's json says done, measure its final state with anom4.py once
cd "$(dirname "$0")"
for t in "$@"; do
  until grep -q '"status": "done"' ../out/$t.json 2>/dev/null; do sleep 30; done
  MKL_NUM_THREADS=2 VECLIB_MAXIMUM_THREADS=2 nice -n 5 ~/opt/anaconda3/bin/python anom4.py ../out/$t.json ../out/ckpt/$t.npz m/${t}_final_anom.json >> m/finalmeas.log 2>&1
done
