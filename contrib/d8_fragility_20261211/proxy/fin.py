"""Open-chain DMRG ground energies in particle-number sectors N0 + {-2,-1,0,1,2} for the band proxies.
Charge gap  D1 = E(N0+1) + E(N0-1) - 2 E(N0);  pair gap  D2 = [E(N0+2) + E(N0-2) - 2 E(N0)] / 2.
Exact free values (same chain, V=0) are the control.  N0 = round(nu * L).
Usage: python3 fin.py F VAR V L CHI
"""
import json, sys, time, os
import numpy as np
import warnings
warnings.filterwarnings("ignore")
from tenpy.networks.site import FermionSite
from tenpy.models.lattice import Chain
from tenpy.models.model import CouplingMPOModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from idmrg import band

HERE = os.path.dirname(os.path.abspath(__file__))


class M(CouplingMPOModel):
    def init_sites(self, p):
        return FermionSite(conserve="N")

    def init_lattice(self, p):
        return Chain(p["L"], self.init_sites(p), bc="open", bc_MPS="finite")

    def init_terms(self, p):
        tt = p["tt"]
        self.add_onsite(float(tt[0].real), 0, "N")
        for r in range(1, len(tt)):
            if abs(tt[r]) > 1e-14:
                self.add_coupling(complex(tt[r]) if abs(tt[r].imag) > 1e-15 else float(tt[r].real), 0, "Cd", 0, "C", r, plus_hc=True)
        if p["V"]:
            self.add_coupling(p["V"], 0, "N", 0, "N", 1)


def free_levels(tt, L):
    h = np.zeros((L, L), complex)
    for x in range(L):
        h[x, x] = tt[0].real
        for r in range(1, len(tt)):
            if x + r < L:
                h[x, x+r] += tt[r]; h[x+r, x] += np.conj(tt[r])
    return np.linalg.eigvalsh(h)


def free_S_mid(tt, L, N0):
    h = np.zeros((L, L), complex)
    for x in range(L):
        h[x, x] = tt[0].real
        for r in range(1, len(tt)):
            if x + r < L:
                h[x, x+r] += tt[r]; h[x+r, x] += np.conj(tt[r])
    w, U = np.linalg.eigh(h)
    C = U[:, :N0] @ U[:, :N0].conj().T
    nu = np.clip(np.linalg.eigvalsh(C[:L//2, :L//2]), 1e-14, 1-1e-14)
    return float(-np.sum(nu*np.log(nu) + (1-nu)*np.log(1-nu)))


def run(F, var, V, L, chi):
    tt, d = band(F, var)
    N0 = int(round(d["nu"]*L)) if F != 3 else L//2
    e = free_levels(tt, L)
    Ef = {dn: float(np.sum(e[:N0+dn])) for dn in (-2, -1, 0, 1, 2)}
    S_free_mid = free_S_mid(tt, L, N0)
    model = M(dict(L=L, tt=tt, V=V))
    out = dict(F=F, var=var, V=V, L=L, chi=chi, N0=N0, E_free=Ef, S_free_mid=S_free_mid, E={}, trunc={}, S_mid={})
    for dn in (0, -1, 1, -2, 2):
        n = N0 + dn
        occ = np.zeros(L, int)
        if F % 2 == 0:   # N_even, N_odd separately conserved: balanced start (even sublattice gets the extra one)
            ne, no = (n+1)//2, n//2
            ev, od = np.arange(0, L, 2), np.arange(1, L, 2)
            occ[ev[np.round(np.linspace(0, len(ev)-1, ne)).astype(int)]] = 1
            if no:
                occ[od[np.round(np.linspace(0, len(od)-1, no)).astype(int)]] = 1
        else:
            occ[np.round(np.linspace(0, L-1, n)).astype(int)] = 1
        psi = MPS.from_product_state(model.lat.mps_sites(), ["full" if o else "empty" for o in occ], bc="finite")
        params = dict(mixer=True, max_E_err=1e-11, max_S_err=1e-7, min_sweeps=6, max_sweeps=30,
                      chi_list={0: 32, 3: chi//2, 6: chi}, max_trunc_err=1.0, trunc_params=dict(chi_max=chi, svd_min=1e-11))
        t0 = time.time()
        info = dmrg.run(psi, model, params)
        out["E"][dn] = float(info["E"]); out["trunc"][dn] = float(info["sweep_statistics"]["max_trunc_err"][-1])
        out["S_mid"][dn] = float(psi.entanglement_entropy()[L//2-1])
        print(dn, out["E"][dn], out["trunc"][dn], "%.0fs" % (time.time()-t0), flush=True)
    E, Efr = out["E"], Ef
    out["D1"] = E[1]+E[-1]-2*E[0]; out["D2"] = (E[2]+E[-2]-2*E[0])/2
    out["D1_free"] = Efr[1]+Efr[-1]-2*Efr[0]; out["D2_free"] = (Efr[2]+Efr[-2]-2*Efr[0])/2
    json.dump(out, open(os.path.join(HERE, "data", f"fin_F{F}_{var}_V{V:g}_L{L}.json"), "w"))
    print(json.dumps({k: out[k] for k in ("F", "var", "V", "L", "D1", "D2", "D1_free", "D2_free", "S_free_mid")}))


if __name__ == "__main__":
    run(int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
