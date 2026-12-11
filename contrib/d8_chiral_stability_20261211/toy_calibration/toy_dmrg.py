"""iDMRG for the toy (band.py): H = sum_x [-t1 (c+_{x+1}c_x + h.c.) + tau (e^{-i phi} c+_x c_{x+2} + h.c.) + V n_x n_{x+1}]
eps(k) = -2 t1 cos k + 2 tau cos(2k - phi).  U(1) conserved, unit cell Lu sites with filling nu*Lu particles.
Usage: python toy_dmrg.py phi V nu chis(comma) out.json"""
import sys, json, time, os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import warnings; warnings.filterwarnings("ignore")
from tenpy.models.model import CouplingMPOModel
from tenpy.networks.site import FermionSite
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
import logging; logging.disable(logging.WARNING)


class Toy(CouplingMPOModel):
    def init_sites(self, p):
        return FermionSite(conserve="N")

    def init_terms(self, p):
        t1, tau, phi, V = p.get("t1", 1.0), p.get("tau", 1.0), p.get("phi", 0.0), p.get("V", 0.0)
        self.add_coupling(-t1, 0, "Cd", 0, "C", 1, plus_hc=True)
        self.add_coupling(tau * np.exp(-1j * phi), 0, "Cd", 0, "C", 2, plus_hc=True)
        if V:
            self.add_coupling(V, 0, "N", 0, "N", 1)


def run(phi, V, nu=0.25, Lu=8, chis=(32, 64, 128, 256), seed_state=None, max_sweeps=60):
    M = Toy(dict(L=Lu, bc_MPS="infinite", phi=phi, V=V, t1=1.0, tau=1.0))
    Np = int(round(nu * Lu))
    st = ["empty"] * Lu
    for j in range(Np):
        st[int(j * Lu / Np)] = "full"
    psi = MPS.from_product_state(M.lat.mps_sites(), st, bc="infinite", dtype=complex)
    out = []
    for chi in chis:
        t0 = time.time()
        pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), mixer=True if chi == chis[0] else False,
                    max_E_err=1e-10, max_S_err=1e-5, min_sweeps=6, max_sweeps=max_sweeps)
        if chi == chis[0]:
            pars["mixer_params"] = dict(amplitude=1e-4, decay=1.5, disable_after=12)
        eng = dmrg.TwoSiteDMRGEngine(psi, M, pars)
        E, psi = eng.run()
        S = psi.entanglement_entropy()
        xi = psi.correlation_length()
        xs = {}
        for q in (1, 2):
            try:
                xs[q] = float(psi.correlation_length2(target=1, charge_sector=[q], tol_ev0=None))
            except Exception as e:
                xs[q] = None
        out.append(dict(chi=chi, E=float(np.real(E)), S=S.tolist(), Smean=float(np.mean(S)), xi=float(xi), xi1=xs[1], xi2=xs[2],
                        n=np.real(psi.expectation_value("N")).tolist(), time=time.time() - t0))
        print(f"phi={phi} V={V} chi={chi} E={np.real(E):.10f} Smean={np.mean(S):.4f} xi={xi:.2f} xi1={xs[1]} xi2={xs[2]} t={time.time()-t0:.0f}s", flush=True)
    return out


if __name__ == "__main__":
    phi, V, nu = map(float, sys.argv[1:4])
    chis = [int(c) for c in sys.argv[4].split(",")]
    res = run(phi, V, nu, chis=chis)
    if len(sys.argv) > 5:
        json.dump(dict(phi=phi, V=V, nu=nu, runs=res), open(sys.argv[5], "w"))
