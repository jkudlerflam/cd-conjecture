"""iDMRG finite-entanglement scaling for one family point (TeNPy wrapper from the sibling team's dmrg.py).
python fes_point.py FAMILY 'k=v,...' --cell 4 --chis 16,24,32,48,64 --out data/fes.jsonl --tag NAME"""
import os, sys, json, time, argparse
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
from core import TOOLS
sys.path.insert(0, TOOLS)
from dmrg import idmrg_scan, fit_fes
from families import FAMILIES
ap = argparse.ArgumentParser(); ap.add_argument('family'); ap.add_argument('params')
ap.add_argument('--cell', type=int, default=4); ap.add_argument('--chis', default='16,24,32,48,64')
ap.add_argument('--out', default='data/fes.jsonl'); ap.add_argument('--tag', default=''); ap.add_argument('--sweeps', type=int, default=60)
a = ap.parse_args()
kw = {kv.split('=')[0]: float(kv.split('=')[1]) for kv in a.params.split(',')}
h, _ = FAMILIES[a.family](**kw)
t = time.time()
rows, psi = idmrg_scan(h, 4, [int(x) for x in a.chis.split(',')], cell=a.cell, max_sweeps=a.sweeps, min_sweeps=10, verbose=True)
c, slopes = fit_fes(rows)
print('c_fit(last4)', round(c, 3), 'consecutive', np.round(slopes, 3), f'{time.time()-t:.0f}s', flush=True)
with open(a.out, 'a') as f:
    f.write(json.dumps(dict(family=a.family, params=kw, tag=a.tag, cell=a.cell, rows=rows, c_fit=c, slopes=slopes, t=time.time() - t), default=float) + '\n')
