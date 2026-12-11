"""iDMRG (TeNPy 1.1.1, parity conserved, real rot frame, 2-site cell) for the period-2 chain
   H = sum_{bonds b=(i,i+1)} [ d_b (s+s- + h.c.) + p_b (s+s+ + h.c.) + J_b Z Z ] - h sum Z,
   b odd (i even in MPS index) uses (d_o,p_o,J_o), b even uses (d_e,p_e,J_e).  Uniform candidate: d=3/16, p_o=1, p_e=-1, h=1.783.
usage: python idmrg_p2.py do=0.1875 de=0.1875 po=1 pe=-1 Jo=1 Je=1 h=1.783 chis=32,64,128 tag=x
prints chi, E, S(bond0,bond1), xi (TeNPy correlation_length, sites), <Z>."""
import sys, time, warnings
import numpy as np
from tenpy.models.model import CouplingMPOModel
from tenpy.networks.site import SpinHalfSite
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
warnings.filterwarnings("ignore")


class P2(CouplingMPOModel):
    def init_sites(self, p):
        return SpinHalfSite(conserve="parity")

    def init_terms(self, p):
        for i in range(2):
            s = "o" if i == 0 else "e"
            d, pp, J = p.get("d" + s, 0.), p.get("p" + s, 0.), p.get("J" + s, 1.)
            self.add_onsite_term(-p.get("h", 1.783), i, "Sigmaz")
            self.add_coupling_term(J, i, i + 1, "Sigmaz", "Sigmaz")
            for o1, o2, c in (("Sp", "Sm", d), ("Sm", "Sp", d), ("Sp", "Sp", pp), ("Sm", "Sm", pp)):
                if c != 0:
                    self.add_coupling_term(c, i, i + 1, o1, o2)


if __name__ == "__main__":
    kw = dict(a.split("=", 1) for a in sys.argv[1:])
    P = {k: float(kw.get(k, v)) for k, v in dict(do=3 / 16, de=3 / 16, po=1.0, pe=-1.0, Jo=1.0, Je=1.0, h=1.783).items()}
    chis = [int(x) for x in kw.get("chis", "32,64,128").split(",")]
    q = dict(P); q.update(L=2, bc_MPS="infinite")
    M = P2(q)
    psi = MPS.from_product_state(M.lat.mps_sites(), ["up", "down"], bc="infinite", dtype=float)
    t0 = time.time()
    for chi in chis:
        par = {"trunc_params": {"chi_max": chi, "svd_min": 1e-12}, "mixer": True,
               "mixer_params": {"amplitude": 1e-4, "decay": 1.5, "disable_after": 30},
               "max_E_err": 1e-12, "max_S_err": 1e-8, "max_sweeps": 300, "min_sweeps": 60}
        eng = dmrg.TwoSiteDMRGEngine(psi, M, par)
        E, _ = eng.run()
        S = psi.entanglement_entropy(); xi = psi.correlation_length()
        Z = np.mean(psi.expectation_value("Sigmaz"))
        print("RES %s chi=%d E=%.10f S=%.5f,%.5f xi=%.2f Z=%.4f t=%.0f" % (kw.get("tag", ""), chi, E, S[0], S[1], xi, Z,
                                                                          time.time() - t0), flush=True)
