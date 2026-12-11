"""Validation of the blocked DMRG model: open-chain DMRG vs independent open ED (ed_open.py), two penalties U."""
import sys, os, json, time, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from dmrgrun import run
from ed_open import ground
from occmodel import params
rows = []
cases = [(3, 36, (2, 2, 2), 0.1), (3, 36, (0, 3, 3), 1.0), (3, 45, (3, 2, 2), 0.25)]
rows = json.load(open('data/validate_open.json'))  # first rows (L=32, L=48 (2,1,1,1)) from the earlier pass
for q, L, c, J in cases:
    t = params(q)['t']
    t0 = time.time(); e, n = ground(q, L, c, J)
    for U in ((10.0,) if q == 3 and J == 0.1 else (5.0, 10.0)):
        r, psi, M = run(q, L, c, J, U=U, chis=(128, 256), max_sweeps=12, E_tol=1e-10)
        rows.append(dict(q=q, L=L, compo=c, J=J, U=U, E_ed_t=e[0] / t, E_dmrg_t=r['E'] / t, diff_t=(r['E'] - e[0]) / t,
                         dim=n, chi=r['hist'][-1]['maxchi'], Smax=max(r['S'])))
        print(rows[-1], flush=True)
        json.dump(rows, open('data/validate_open.json', 'w'), indent=1)
