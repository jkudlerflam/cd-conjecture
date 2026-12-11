"""dmrg_rank1.py -- iDMRG finite-entanglement scaling of the FULL UV chain of rank1_universal.py
(bond lam*A(x)B + H0(x)1, connected OSR 1) and of its second-order target (SU(m) Heisenberg) as calibrator.
README section 3.3.  Claude Opus 5.5 for Sal Pace, 2026-12-11.
Run: nohup python dmrg_rank1.py m eps chis... > log_dmrg_m{m}_eps{eps}.txt   (m = 2: a few minutes)
  eps = lam * ||A|| ||B||  (second-order relative corrections ~ eps^2 / D_min^2 ... see README)
Output: data_dmrg_m{m}_eps{eps}.json
"""
import sys, os, json, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'numerics', 'tools'))
from dmrg import idmrg_scan, fit_fes
import rank1_universal as R
from osr import swap

m = int(sys.argv[1]); eps = float(sys.argv[2])
chis = [int(x) for x in sys.argv[3:]] or [16, 32, 48, 64, 96]
M = R.build(m)
lam = eps / (np.linalg.norm(M['A'], 2) * np.linalg.norm(M['B'], 2))
h = R.uv_bond(M, lam) / lam ** 2          # overall rescaling: effective J = 1
n = M['n']
out = dict(m=m, n=n, eps=eps, lam=lam, chis=chis)
t0 = time.time()
rows, psi = idmrg_scan(h, n, chis, cell=m, verbose=True, inits=[[0] * m, list(range(m))])
c, slopes = fit_fes(rows)
# low-space weight: probability that a site is in the low block (should be 1 - O(eps^2))
P = np.zeros(n); P[:m] = 1
w = [float(np.real(psi.expectation_value(np.diag(P).astype(complex), [i])[0])) for i in range(m)] if False else None
out.update(uv=dict(rows=rows, c_fes=c, slopes=slopes, time=time.time() - t0))
print('UV chain: c_fes =', c, 'slopes', slopes, flush=True)
P, _ = swap(m)
t0 = time.time()
rows2, _ = idmrg_scan(P, m, chis, cell=m, verbose=True, inits=[list(range(m))])
c2, slopes2 = fit_fes(rows2)
out.update(target=dict(rows=rows2, c_fes=c2, slopes=slopes2, time=time.time() - t0))
print('target SU(m) Heisenberg: c_fes =', c2, 'slopes', slopes2, flush=True)
json.dump(out, open(f'data_dmrg_m{m}_eps{eps}.json', 'w'), indent=1)
