"""Metastability check (seed = V0, default 0 = unlocked; use V0=-2 for a locked seed): start iDMRG at (phi, V) from the converged V = 0 (unlocked, c = 2) state at chi = 64,
then run at chi = 96 without mixer. Compare energy / xi_1 with the cold-start run in data/idmrg_*.json.
Usage: python warm.py phi V"""
import sys, json, os
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from toy_dmrg import Toy

phi, V = float(sys.argv[1]), float(sys.argv[2])
V0 = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
Lu = 8
st = ["full" if i % 4 == 0 else "empty" for i in range(Lu)]
M0 = Toy(dict(L=Lu, bc_MPS="infinite", phi=phi, V=V0))
psi = MPS.from_product_state(M0.lat.mps_sites(), st, bc="infinite", dtype=complex)
dmrg.TwoSiteDMRGEngine(psi, M0, dict(trunc_params=dict(chi_max=64, svd_min=1e-12), mixer=True,
                                     mixer_params=dict(amplitude=1e-4, decay=1.5, disable_after=12),
                                     max_E_err=1e-10, max_S_err=1e-5, min_sweeps=6, max_sweeps=60)).run()
out = []
for Vs in ((V / 2, V) if V0 == 0 else (V,)):
    M = Toy(dict(L=Lu, bc_MPS="infinite", phi=phi, V=Vs))
    E, psi = dmrg.TwoSiteDMRGEngine(psi, M, dict(trunc_params=dict(chi_max=96, svd_min=1e-12), mixer=False,
                                                max_E_err=1e-10, max_S_err=1e-5, min_sweeps=6, max_sweeps=60)).run()
    xi1 = float(psi.correlation_length2(target=1, charge_sector=[1], tol_ev0=None))
    xi2 = float(psi.correlation_length2(target=1, charge_sector=[2], tol_ev0=None))
    out.append(dict(V=Vs, E=float(np.real(E)), Smean=float(np.mean(psi.entanglement_entropy())), xi1=xi1, xi2=xi2))
    print(phi, out[-1], flush=True)
json.dump(dict(phi=phi, V=V, V0=V0, warm=out), open(f"data/warm_phi{phi:.3f}_V{V:+.2f}_seed{V0:+.1f}.json", "w"))
