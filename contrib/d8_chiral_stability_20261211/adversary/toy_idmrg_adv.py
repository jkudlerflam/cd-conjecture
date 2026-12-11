"""Adversary: own iDMRG (tenpy) for the toy chain, cold start, chi ramp; reports E/site, xi in charge sectors 0 and 1.
usage: python3 toy_idmrg_adv.py phi V chis(comma) out.json"""
import sys, json, time, numpy as np
from tenpy.networks.site import FermionSite
from tenpy.models.model import CouplingMPOModel
from tenpy.models.lattice import Chain
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
phi, V = float(sys.argv[1]), float(sys.argv[2]); chis = [int(x) for x in sys.argv[3].split(",")]; out = sys.argv[4]
class Toy(CouplingMPOModel):
    def init_sites(self, p): return FermionSite(conserve="N")
    def init_lattice(self, p):
        return Chain(8, self.init_sites(p), bc="periodic", bc_MPS="infinite")
    def init_terms(self, p):
        self.add_coupling(-1.0, 0, "Cd", 0, "C", 1, plus_hc=True)
        self.add_coupling(np.exp(-1j * phi), 0, "Cd", 0, "C", 2, plus_hc=True)
        self.add_coupling(V, 0, "N", 0, "N", 1)
M = Toy({})
psi = MPS.from_product_state(M.lat.mps_sites(), [1, 0, 0, 0, 1, 0, 0, 0] , bc="infinite", dtype=complex)
res = []
for i, chi in enumerate(chis):
    t0 = time.time()
    p = {"trunc_params": {"chi_max": chi, "svd_min": 1e-12}, "max_E_err": 1e-11, "max_S_err": 1e-7,
         "max_sweeps": 200, "min_sweeps": 20, "mixer": (i == 0), "N_sweeps_check": 4}
    info = dmrg.run(psi, M, p)
    E = float(np.real(info["E"]))
    xi0 = psi.correlation_length(charge_sector=[0])
    try: xi1 = psi.correlation_length(charge_sector=[1])
    except Exception as ex: xi1 = float("nan"); print(ex)
    try: xi2 = psi.correlation_length(charge_sector=[2])
    except Exception: xi2 = float("nan")
    S = float(np.mean(psi.entanglement_entropy()))
    r = dict(chi=chi, E=E, xi0=float(xi0), xi1=float(xi1), xi2=float(xi2), S=S, t=time.time() - t0)
    print(phi, V, r, flush=True); res.append(r)
    json.dump(dict(phi=phi, V=V, res=res), open(out, "w"), indent=1)
