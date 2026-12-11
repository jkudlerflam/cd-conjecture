"""Even-F proxies with both sublattice charges conserved (U(1) x U(1)): only even-range hoppings, so the chain is two
chains (even/odd sites) coupled only by V n_x n_{x+1}.  Fixed (N_even, N_odd) per unit cell via the initial state.
Usage: python3 idmrg2.py F V CHIS NE NO   (unit cell 14 for F=4: NE, NO particles on its 7 even / 7 odd sites)
"""
import json, sys, time, os
import numpy as np
import warnings
warnings.filterwarnings("ignore")
from tenpy.networks.site import FermionSite, set_common_charges
from tenpy.models.lattice import Lattice
from tenpy.models.model import CouplingMPOModel
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from idmrg import band, xi_sectors

HERE = os.path.dirname(os.path.abspath(__file__))
LU = {4: 14, 2: 30}


class M2(CouplingMPOModel):
    def init_sites(self, p):
        s0, s1 = FermionSite(conserve="N"), FermionSite(conserve="N")
        set_common_charges([s0, s1], "independent")
        return [s0, s1]

    def init_lattice(self, p):
        sites = self.init_sites(p)
        return Lattice([p["Lu"]//2], sites, bc="periodic", bc_MPS="infinite", basis=[[1.]], positions=[[0.], [0.5]])

    def init_terms(self, p):
        tt = p["tt"]
        for u in (0, 1):
            self.add_onsite(float(tt[0].real), u, "N")
            for r in range(2, len(tt), 2):
                if abs(tt[r]) > 1e-14:
                    self.add_coupling(float(tt[r].real), u, "Cd", u, "C", [r//2], plus_hc=True)
        assert all(abs(tt[r]) < 1e-12 for r in range(1, len(tt), 2))
        self.add_coupling(p["V"], 0, "N", 1, "N", [0])
        self.add_coupling(p["V"], 1, "N", 0, "N", [1])


def run(F, V, chis, ne, no):
    tt, d = band(F, "base")
    Lu = LU[F]
    model = M2(dict(Lu=Lu, tt=tt, V=V))
    h = Lu//2
    ev = np.round(np.linspace(0, h-1, ne)).astype(int) if ne else []
    od = (np.round(np.linspace(0, h-1, no)).astype(int) + h//2) % h if no else []
    pat = np.zeros(Lu, int)
    for c in ev: pat[2*c] = 1
    for c in od: pat[2*c+1] = 1
    psi = MPS.from_product_state(model.lat.mps_sites(), ["full" if o else "empty" for o in pat], bc="infinite")
    res = dict(F=F, var="base", V=V, NE=ne, NO=no, Lu=Lu, band=d, runs=[])
    for chi in chis:
        t0 = time.time()
        params = dict(mixer=True, max_E_err=1e-10, max_S_err=1e-6, min_sweeps=10, max_sweeps=60,
                      trunc_params=dict(chi_max=chi, svd_min=1e-10))
        if chi == chis[0]:
            params["chi_list"] = {0: max(16, chi//4), 4: max(16, chi//2), 8: chi}
        info = dmrg.run(psi, model, params)
        S = psi.entanglement_entropy()
        n = psi.expectation_value("N")
        secs = psi.correlation_length_charge_sectors()
        xi = {}
        for s in secs:
            try:
                x = np.atleast_1d(psi.correlation_length(target=2, charge_sector=list(map(int, s)), tol_ev0=None))
                if not any(s): x = x[1:]
                xi[str(list(map(int, s)))] = float(x[0]) if len(x) else None
            except Exception as e:  # noqa
                pass
        r = dict(chi=chi, E=float(info["E"]), S=float(np.mean(S)), trunc=float(info["sweep_statistics"]["max_trunc_err"][-1]),
                 n_even=float(np.mean(n[0::2])), n_odd=float(np.mean(n[1::2])), xi=xi, time=time.time()-t0)
        res["runs"].append(r)
        print(json.dumps(r), flush=True)
    json.dump(res, open(os.path.join(HERE, "data", f"idmrg2_F{F}_V{V:g}_ne{ne}_no{no}.json"), "w"))


if __name__ == "__main__":
    run(int(sys.argv[1]), float(sys.argv[2]), [int(c) for c in sys.argv[3].split(",")], int(sys.argv[4]), int(sys.argv[5]))
