"""Finite-entanglement scaling with iDMRG (TeNPy): S vs ln xi.
python fes.py MODEL --cell 2 --chis 16,32,48,64,96 --out ../data/fes/NAME.json
Reports c_fit (6 x slope, last 4 chi) and consecutive slopes.  Calibrated in README."""
import os, sys, json, time, argparse
os.environ.setdefault('OMP_NUM_THREADS', '1')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from dmrg import idmrg_scan, fit_fes
from edscan import load_model
ap = argparse.ArgumentParser(); ap.add_argument('model'); ap.add_argument('--cell', type=int, default=2)
ap.add_argument('--chis', default='16,24,32,48,64,96'); ap.add_argument('--out'); ap.add_argument('--seed', type=int, default=0)
a = ap.parse_args()
h, info = load_model(a.model)
chis = [int(x) for x in a.chis.split(',')]
t = time.time()
rows, psi = idmrg_scan(h, 4, chis, cell=a.cell, seed=a.seed, verbose=True)
c, slopes = fit_fes(rows)
print('c_fit', c, 'slopes', np.round(slopes, 3), 'time', time.time() - t)
if a.out:
    json.dump(dict(model=a.model, cell=a.cell, rows=rows, c_fit=c, slopes=slopes, info={k: v for k, v in info.items() if k != 'charges'}),
              open(a.out, 'w'), default=float)
