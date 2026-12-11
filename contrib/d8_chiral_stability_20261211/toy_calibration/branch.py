"""Ground-state selection between the locked (c=1, finite xi_1) and unlocked (c=2) iDMRG branches near g_c(q).
Seed: converged iDMRG at (phi, V0) with chi=64 (V0 = 0: unlocked seed; V0 = -2: locked seed); then at the target V
run chi = 64, 96, 128 without mixer (the branch is kept), and extrapolate E(chi) = E_inf + a / xi_chi^2 per branch.
Usage: python branch.py phi V V0   -> data/branch_phi.._V.._seed...json"""
import sys, json, os
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from toy_dmrg import Toy

phi, V, V0 = map(float, sys.argv[1:4])
chis = [int(c) for c in sys.argv[4].split(",")] if len(sys.argv) > 4 and sys.argv[4] != "-" else [64, 96, 128]
phi0 = float(sys.argv[5]) if len(sys.argv) > 5 else phi   # seed phase (default: same phi)
Lu = 8
st = ["full" if i % 4 == 0 else "empty" for i in range(Lu)]
M0 = Toy(dict(L=Lu, bc_MPS="infinite", phi=phi0, V=V0))
psi = MPS.from_product_state(M0.lat.mps_sites(), st, bc="infinite", dtype=complex)
dmrg.TwoSiteDMRGEngine(psi, M0, dict(trunc_params=dict(chi_max=64, svd_min=1e-12), mixer=True,
                                     mixer_params=dict(amplitude=1e-4, decay=1.5, disable_after=12),
                                     max_E_err=1e-10, max_S_err=1e-5, min_sweeps=6, max_sweeps=60)).run()
M = Toy(dict(L=Lu, bc_MPS="infinite", phi=phi, V=V))
out = []
for chi in chis:
    E, psi = dmrg.TwoSiteDMRGEngine(psi, M, dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), mixer=False,
                                                max_E_err=1e-11, max_S_err=1e-6, min_sweeps=8, max_sweeps=80)).run()
    xi0 = float(psi.correlation_length())
    xi1 = float(psi.correlation_length2(target=1, charge_sector=[1], tol_ev0=None))
    xi2 = float(psi.correlation_length2(target=1, charge_sector=[2], tol_ev0=None))
    out.append(dict(chi=chi, E=float(np.real(E)), Smean=float(np.mean(psi.entanglement_entropy())), xi0=xi0, xi1=xi1, xi2=xi2))
    print(phi, V, V0, out[-1], flush=True)
xc = np.array([max(r["xi0"] if r["xi0"] < 1e4 else 0, r["xi2"]) for r in out]); E = np.array([r["E"] for r in out])
A = np.c_[np.ones(len(E)), xc ** -2.0]
Einf = float(np.linalg.lstsq(A, E, rcond=None)[0][0])
json.dump(dict(phi=phi, V=V, V0=V0, phi0=phi0, runs=out, E_inf=Einf), open(f"data/branch_phi{phi:.3f}_V{V:+.2f}_seed{V0:+.1f}" + (f"_p{phi0:.2f}" if phi0 != phi else "") + ".json", "w"))
print("E_inf", Einf)
