"""iDMRG finite-entanglement scaling (TeNPy, via ../../numerics/tools/dmrg.py) for the Pauli-channel label chains
H = -sum_{J in A} w_J Pi_J of effmodel_pauli_channels.py, with U(1) Sz conservation, unit cell = 2S+1.
usage: OMP_NUM_THREADS=1 python3 fes_pauli.py S r chis      e.g. 2 0.5 24,32,48,64,96"""
import os, sys, json, time
os.environ.setdefault('OMP_NUM_THREADS', '1')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../numerics/tools')); sys.path.insert(0, HERE)
import numpy as np
from dmrg import idmrg_scan, fit_fes
from spinS import antisym_channels, charges
from effmodel_pauli_channels import bond_pauli

S = float(sys.argv[1]); r = float(sys.argv[2]); chis = [int(x) for x in sys.argv[3].split(',')]
A = antisym_channels(S); n = int(round(2 * S + 1))
w = {J: 1.0 for J in A}; w[A[0]] = r
h = bond_pauli(S, w)
t = time.time()
rows, psi = idmrg_scan(h, n, chis, cell=n, qloc=charges(S).reshape(n, 1), init=list(range(n)), verbose=True)
c, slopes = fit_fes(rows)
print('S', S, 'r', r, 'c_fit', round(c, 3), 'slopes', np.round(slopes, 3), 'time', round(time.time() - t), flush=True)
json.dump(dict(S=S, r=r, w={int(k): v for k, v in w.items()}, rows=rows, c_fit=c, slopes=slopes),
          open(os.path.join(HERE, f'data_fes_S{S}_r{r}.json'), 'w'), default=float)
