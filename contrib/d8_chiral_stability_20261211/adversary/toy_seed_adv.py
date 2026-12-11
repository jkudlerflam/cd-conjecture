"""Adversary: two-seed test. Seed U = unlocked state converged at phi_seed (cold, chi 32->64), seed L = cold start at
phi_target (chi 32->64, lands locked). Then both are continued at phi_target, V with chi = 96, 128 (no mixer).
usage: python3 toy_seed_adv.py phi_seed phi_target V out.json"""
import sys, json, time, numpy as np
from tenpy.networks.site import FermionSite
from tenpy.models.model import CouplingMPOModel
from tenpy.models.lattice import Chain
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
ps, pt, V, out = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
class Toy(CouplingMPOModel):
    def init_sites(self, p): return FermionSite(conserve="N")
    def init_lattice(self, p): return Chain(8, self.init_sites(p), bc="periodic", bc_MPS="infinite")
    def init_terms(self, p):
        self.add_coupling(-1.0, 0, "Cd", 0, "C", 1, plus_hc=True)
        self.add_coupling(np.exp(-1j * p["phi"]), 0, "Cd", 0, "C", 2, plus_hc=True)
        self.add_coupling(p["V"], 0, "N", 0, "N", 1)
def run(psi, M, chi, mixer):
    p = {"trunc_params": {"chi_max": chi, "svd_min": 1e-12}, "max_E_err": 1e-11, "max_S_err": 1e-7,
         "max_sweeps": 200, "min_sweeps": 20, "mixer": mixer, "N_sweeps_check": 4}
    info = dmrg.run(psi, M, p)
    return dict(chi=chi, E=float(np.real(info["E"])), xi0=float(psi.correlation_length(charge_sector=[0])),
                xi1=float(psi.correlation_length(charge_sector=[1])), S=float(np.mean(psi.entanglement_entropy())))
res = {}
Ms, Mt = Toy({"phi": ps, "V": V}), Toy({"phi": pt, "V": V})
for name, M0 in [("U", Ms), ("L", Mt)]:
    psi = MPS.from_product_state(Mt.lat.mps_sites(), [1, 0, 0, 0, 1, 0, 0, 0], bc="infinite", dtype=complex)
    r = [run(psi, M0, 32, True), run(psi, M0, 64, False)]
    r[-1]["note"] = f"seed at phi={ps if name=='U' else pt}"
    for chi in [96, 128]:
        r.append(run(psi, Mt, chi, False))
    res[name] = r
    print(name, r, flush=True)
    json.dump(dict(phi_seed=ps, phi_target=pt, V=V, res=res), open(out, "w"), indent=1)
