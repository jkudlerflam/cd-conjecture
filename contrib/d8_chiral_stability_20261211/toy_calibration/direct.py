"""Direct-energy rerun of a seeded branch (same protocol as branch.py), answering adversary/ATTACK.md B2.
Seed: converged iDMRG at (phi, V0), chi = 64 with mixer (V0 = 0: unlocked seed, V0 = -2: locked seed); then at the
target (phi, V) run chi = 64, 96, 128 (...) without mixer. After every chi the MPS is brought to canonical form
(psi.canonical_form(); norm_test recorded before/after) and the energy per site is evaluated directly, twice:
  E_mpo   = H_MPO.expectation_value(psi)  (transfer-matrix density, tenpy)
  E_terms = (1/8) sum_x [-2 Re<c+_x c_x+1> + 2 Re(e^{-i phi}<c+_x c_x+2>) + V <n_x n_x+1>]   (local terms)
Also stores tenpy's dmrg energy estimate E_dmrg for comparison, and density, xi_0, xi_1, xi_2.
V0 = "cold": cold start at the target (product state, mixer at the first chi), as toy_dmrg.py.
Convergence: after each chi, further rounds of <= 80 sweeps are run (up to NROUND) until |E_dmrg - E_mpo| < 1e-7;
'converged' records whether this happened. A state that never converges is not a stationary iDMRG point and its
E_dmrg is meaningless; its E_mpo is still a variational upper bound for the energy density.
Usage: python direct.py phi V V0|cold [chis] [nround]   -> data/direct_phi.._V.._seed...json"""
import sys, json, os, time
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from toy_dmrg import Toy


def e_terms(psi, phi, V, Lu=8):
    tot = 0.0
    for x in range(Lu):
        h1 = psi.expectation_value_term([("Cd", x), ("C", x + 1)])
        h2 = psi.expectation_value_term([("Cd", x), ("C", x + 2)])
        nn = psi.expectation_value_term([("N", x), ("N", x + 1)])
        tot += -2 * np.real(h1) + 2 * np.real(np.exp(-1j * phi) * h2) + V * np.real(nn)
    return float(tot / Lu)


def direct(psi, M, phi, V):
    nt0 = float(np.max(psi.norm_test()))
    psi.canonical_form()
    nt1 = float(np.max(psi.norm_test()))
    return dict(norm_err_before=nt0, norm_err_after=nt1, E_mpo=float(np.real(M.H_MPO.expectation_value(psi))),
                E_terms=e_terms(psi, phi, V), density=float(np.mean(np.real(psi.expectation_value("N")))))


if __name__ == "__main__":
    phi, V = map(float, sys.argv[1:3])
    cold = sys.argv[3] == "cold"
    V0 = None if cold else float(sys.argv[3])
    chis = [int(c) for c in sys.argv[4].split(",")] if len(sys.argv) > 4 else [64, 96, 128]
    nround = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    Lu = 8
    st = ["full" if i % 4 == 0 else "empty" for i in range(Lu)]
    M = Toy(dict(L=Lu, bc_MPS="infinite", phi=phi, V=V))
    psi = MPS.from_product_state(M.lat.mps_sites(), st, bc="infinite", dtype=complex)
    if not cold:
        M0 = Toy(dict(L=Lu, bc_MPS="infinite", phi=phi, V=V0))
        dmrg.TwoSiteDMRGEngine(psi, M0, dict(trunc_params=dict(chi_max=64, svd_min=1e-12), mixer=True,
                                             mixer_params=dict(amplitude=1e-4, decay=1.5, disable_after=12),
                                             max_E_err=1e-10, max_S_err=1e-5, min_sweeps=6, max_sweeps=60)).run()
    out = []
    fn = f"data/direct_phi{phi:.3f}_V{V:+.2f}_" + ("cold" if cold else f"seed{V0:+.1f}") + ".json"
    for chi in chis:
        t0 = time.time()
        hist = []
        for rnd in range(nround):
            pars = dict(trunc_params=dict(chi_max=chi, svd_min=1e-12), mixer=False, max_E_err=1e-11,
                        max_S_err=1e-6, min_sweeps=8, max_sweeps=80)
            if cold and chi == chis[0] and rnd == 0:
                pars.update(mixer=True, mixer_params=dict(amplitude=1e-4, decay=1.5, disable_after=12))
            E, psi = dmrg.TwoSiteDMRGEngine(psi, M, pars).run()
            d = direct(psi, M, phi, V)
            hist.append((float(np.real(E)), d["E_mpo"]))
            if abs(np.real(E) - d["E_mpo"]) < 1e-7:
                break
        r = dict(chi=chi, E_dmrg=float(np.real(E)), rounds=len(hist), history=hist,
                 converged=bool(abs(np.real(E) - d["E_mpo"]) < 1e-7))
        r.update(d)
        r.update(xi0=float(psi.correlation_length()),
                 xi1=float(psi.correlation_length2(target=1, charge_sector=[1], tol_ev0=None)),
                 xi2=float(psi.correlation_length2(target=1, charge_sector=[2], tol_ev0=None)),
                 Smean=float(np.mean(psi.entanglement_entropy())), time=time.time() - t0)
        out.append(r)
        print(phi, V, V0, {k: r[k] for k in r if k != 'history'}, flush=True)
        json.dump(dict(phi=phi, V=V, V0=V0 if not cold else "cold", runs=out), open(fn, "w"), indent=1)
        os.makedirs("/tmp/toy_mps", exist_ok=True)   # MPS kept locally only (not in the repo; ~MB each)
        import pickle
        pickle.dump(psi, open(f"/tmp/toy_mps/{os.path.basename(fn)[:-5]}_chi{chi}.pkl", "wb"))
