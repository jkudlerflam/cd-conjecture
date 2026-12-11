"""iDMRG on the band proxies: H = sum_x sum_r (t_r c^dag_x c_{x+r} + h.c.) + t0 n_x + V n_x n_{x+1}, fixed filling.
For each chi: energy/site, entropy (mean over unit-cell bonds), transfer-matrix correlation lengths in charge sectors
q = 0 (density), 1 (single particle), 2 (pair).  At the largest chi: G(r) = <c^dag_0 c_r>, density and pair correlators.
Usage: python3 idmrg.py F VAR V CHIS [tag]     e.g. python3 idmrg.py 3 base 0.5 64,128,256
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
import pts

# Even F: the proxy has only even-range hoppings (eps(k+pi) = eps(k)), so N_even and N_odd are separately conserved
# (two chains coupled only by V).  Unit cells are even and the initial state is sublattice-balanced.
FILL = {2: (30, [1 if i in (0, 4, 8, 12, 16, 20, 24, 1, 5, 9, 13, 17, 21, 25) else 0 for i in range(30)]), 3: (2, [1, 0]),
        4: (14, [1 if i in (0, 4, 8, 3, 7, 11) else 0 for i in range(14)])}
HERE = os.path.dirname(os.path.abspath(__file__))


def band(F, var):
    cache = os.path.join(HERE, "data", "bands.json")
    db = json.load(open(cache)) if os.path.exists(cache) else {}
    key = f"{F}_{var}"
    if key not in db:
        tt, p, nu, v = pts.info(F, var)
        db[key] = dict(t_re=list(np.real(tt)), t_im=list(np.imag(tt)), p=list(map(float, p)), nu=nu, v=v,
                       margins=pts.margins(p, v))
        json.dump(db, open(cache, "w"), indent=1)
    d = db[key]
    return np.array(d["t_re"]) + 1j*np.array(d["t_im"]), d


class M(CouplingMPOModel):
    def init_sites(self, p):
        return FermionSite(conserve="N")

    def init_lattice(self, p):
        return Chain(p["Lu"], self.init_sites(p), bc="periodic", bc_MPS="infinite")

    def init_terms(self, p):
        tt = p["tt"]
        self.add_onsite(float(tt[0].real), 0, "N")
        for r in range(1, len(tt)):
            if abs(tt[r]) > 1e-14:
                self.add_coupling(complex(tt[r]) if abs(tt[r].imag) > 1e-15 else float(tt[r].real), 0, "Cd", 0, "C", r, plus_hc=True)
        if p["V"]:
            self.add_coupling(p["V"], 0, "N", 0, "N", 1)


def xi_sectors(psi, Lu):
    out = {}
    for q in (0, 1, 2):
        try:
            x = psi.correlation_length(target=3 if q == 0 else 2, charge_sector=[q], tol_ev0=None)
            x = np.atleast_1d(x)
            if q == 0:
                x = x[1:] if len(x) > 1 else x   # drop the identity eigenvector (xi = inf)
            out[str(q)] = [float(v) for v in x]
        except Exception as e:  # noqa
            out[str(q)] = [repr(e)[:80]]
    return out


def measure(psi, rmax=120):
    G = psi.correlation_function("Cd", "C", sites1=[0], sites2=list(range(0, rmax+1)))[0]
    NN = psi.correlation_function("N", "N", sites1=[0], sites2=list(range(0, rmax+1)))[0]
    n = psi.expectation_value("N")
    out = dict(G_re=list(np.real(G)), G_im=list(np.imag(G)), NN=list(np.real(NN)), n=list(np.real(n)))
    # pair correlator <(c_0 c_d)^dag (c_r c_{r+d})> for d = 1,2,3 via 4-point term
    pc = {}
    for dd in (1, 2, 3):
        vals = []
        for r in (8, 16, 24, 32, 48, 64, 80):
            ops = [("Cd", dd), ("Cd", 0), ("C", r), ("C", r+dd)]  # (c_0 c_d)^dag = c_d^dag c_0^dag
            vals.append(complex(psi.expectation_value_term(ops)))
        pc[str(dd)] = [[float(v.real), float(v.imag)] for v in vals]
    out["pair"] = pc
    return out


def run(F, var, V, chis, tag=""):
    tt, d = band(F, var)
    Lu, pat = FILL[F]
    model = M(dict(Lu=Lu, tt=tt, V=V))
    psi = MPS.from_product_state(model.lat.mps_sites(), ["full" if o else "empty" for o in pat], bc="infinite")
    res = dict(F=F, var=var, V=V, band=d, Lu=Lu, runs=[])
    for chi in chis:
        t0 = time.time()
        params = dict(mixer=True, max_E_err=1e-10, max_S_err=1e-6, min_sweeps=10, max_sweeps=60,
                      trunc_params=dict(chi_max=chi, svd_min=1e-10),
                      chi_list={0: max(16, chi//4), 4: max(16, chi//2), 8: chi} if chi == chis[0] else None)
        if params["chi_list"] is None:
            del params["chi_list"]
        info = dmrg.run(psi, model, params)
        S = psi.entanglement_entropy()
        r = dict(chi=chi, E=float(info["E"]), S=float(np.mean(S)), S_bonds=list(map(float, S)),
                 max_bond=int(max(psi.chi)), trunc=float(info["sweep_statistics"]["max_trunc_err"][-1]),
                 xi=xi_sectors(psi, Lu), time=time.time()-t0)
        res["runs"].append(r)
        print(json.dumps({k: r[k] for k in ("chi", "E", "S", "trunc", "xi", "time")}), flush=True)
    res["meas"] = measure(psi)
    fn = os.path.join(HERE, "data", f"idmrg_F{F}_{var}_V{V:g}{tag}.json")
    json.dump(res, open(fn, "w"))
    return res


if __name__ == "__main__":
    F, var, V = int(sys.argv[1]), sys.argv[2], float(sys.argv[3])
    chis = [int(c) for c in sys.argv[4].split(",")]
    run(F, var, V, chis, sys.argv[5] if len(sys.argv) > 5 else "")
