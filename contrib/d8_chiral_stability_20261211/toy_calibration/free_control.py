"""V = 0 control at phi != 0: does the iDMRG ansatz (U(1), unit cell Lu, cold start) reach the exact free-fermion
energy density of the chiral band? Direct <H> (canonical form, H_MPO.expectation_value) vs exact.
Usage: python free_control.py phi Lu chis out.json"""
import sys, json, os
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from toy_dmrg import Toy
from band import eps
phi, Lu = float(sys.argv[1]), int(sys.argv[2]); chis = [int(c) for c in sys.argv[3].split(",")]
N = 8 * 200000; k = 2 * np.pi * np.arange(N) / N; Eex = float(np.sort(eps(k, phi))[:N // 4].sum() / N)
M = Toy(dict(L=Lu, bc_MPS="infinite", phi=phi, V=0.0))
st = ["full" if i % 4 == 0 else "empty" for i in range(Lu)]
psi = MPS.from_product_state(M.lat.mps_sites(), st, bc="infinite", dtype=complex)
out = []
for chi in chis:
    pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), mixer=(chi == chis[0]), max_E_err=1e-11,
                max_S_err=1e-6, min_sweeps=8, max_sweeps=80)
    if chi == chis[0]:
        pars["mixer_params"] = dict(amplitude=1e-4, decay=1.5, disable_after=12)
    E, psi = dmrg.TwoSiteDMRGEngine(psi, M, pars).run()
    psi.canonical_form()
    Ed = float(np.real(M.H_MPO.expectation_value(psi)))
    out.append(dict(chi=chi, E_dmrg=float(np.real(E)), E_direct=Ed, E_exact=Eex))
    print(phi, Lu, out[-1], flush=True)
json.dump(dict(phi=phi, Lu=Lu, runs=out), open(sys.argv[4], "w"), indent=1)
