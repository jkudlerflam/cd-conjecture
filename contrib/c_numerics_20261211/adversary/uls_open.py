"""Adversary: open SU(3) ULS chain J sum (P-1) of m sites, own model (uls_fes.su3_site), two-site DMRG,
chi ladder, cut entropies; c via qubit/fit_c.open_fits (q=3) for a like-for-like comparison.
Usage: python3 uls_open.py m chi1,chi2 out.json"""
import sys, json, time
import numpy as np
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from uls_fes import ULS
sys.path.insert(0, '../qubit'); import fit_c

m, chis, out = int(sys.argv[1]), [int(c) for c in sys.argv[2].split(',')], sys.argv[3]
M = ULS(dict(L=m, bc_MPS='finite', lattice='Chain', bc_x='open'))
psi = MPS.from_product_state(M.lat.mps_sites(), [str(i % 3) for i in range(m)], bc='finite')
res = []
for chi in chis:
    t0 = time.time()
    E, psi = dmrg.TwoSiteDMRGEngine(psi, M, dict(mixer=True, max_E_err=1e-12, max_S_err=1e-8, min_sweeps=6, max_sweeps=40,
                                                 trunc_params=dict(chi_max=chi, svd_min=1e-12))).run()
    S = [float(s) for s in psi.entanglement_entropy()]
    f = fit_c.open_fits(S, m, 3)
    r = dict(m=m, chi=chi, E_minus_bonds=float(E) - (m-1), S=S, c=f['c'], err=f['err'], t=time.time()-t0)
    res.append(r); print({k: v for k, v in r.items() if k != 'S'}, flush=True)
    json.dump(res, open(out, 'w'), indent=1)
