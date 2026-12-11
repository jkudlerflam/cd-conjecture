"""Finite DMRG for the literal eight-state bond on an open chain in the exact wall sector.
Usage: python3 run_dmrg.py '<json params>' out.json
params: n, N, a, D, w, g, lam, U, [termination, field, wall_mu], chis (list), nf (fermions)
"""
import sys, json, time, warnings
import numpy as np
warnings.filterwarnings("ignore")
from tenpy.networks.mps import MPS
from tenpy.algorithms import dmrg
from micro_model import MicroD8

def initial_state(n, N, nf, shift=0):
    # distribute nf ones over the N*n interior bits as evenly as possible
    bits = np.zeros(N*n, int)
    pos = np.round((np.arange(nf)+0.5)*N*n/nf - 0.5).astype(int) if nf else []
    bits[(np.asarray(pos, int) + shift) % (N*n)] = 1
    st = []
    for c in range(N):
        st += ["P", "0"] + [str(b) for b in bits[c*n:(c+1)*n]] + ["0"]
    st.append("P")
    return st

def main(p, out):
    n, N = p["n"], p["N"]
    nf = p.get("nf", (n*N)//2)
    M = MicroD8(p)
    psi = MPS.from_product_state(M.lat.mps_sites(), initial_state(n, N, nf, p.get("shift", 0)), bc="finite")
    res = dict(p=p, nf=nf, runs=[])
    for chi in p.get("chis", [64, 128]):
        opts = dict(mixer=True, max_E_err=1e-15, max_S_err=1e-7, min_sweeps=4, max_sweeps=p.get("sweeps", 30),
                    trunc_params=dict(chi_max=chi, svd_min=1e-14),
                    lanczos_params=dict(N_max=40, E_tol=1e-16, P_tol=1e-14), combine=True, max_N_sites_per_ring=100000)
        t0 = time.time()
        eng = dmrg.TwoSiteDMRGEngine(psi, M, opts)
        E, psi = eng.run()
        S = psi.entanglement_entropy().tolist()
        occ = {x: psi.expectation_value("K_%s_%s" % (x, x), sites=[i for i, k in enumerate(M.kinds) if k == "B"]).sum()
               for x in ("1", "A", "B", "XA", "XB")}
        occ["Q"] = psi.expectation_value("K_Q_Q", sites=[i for i, k in enumerate(M.kinds) if k == "W"]).sum()
        n1 = psi.expectation_value("K_1_1", sites=[i for i, k in enumerate(M.kinds) if k == "B"]).tolist()
        nhead = sum(psi.expectation_value("K_%s_%s" % (x, x), sites=[i for i, k in enumerate(M.kinds) if k == "B"]) for x in ("A", "B", "XA", "XB")).tolist()
        res["runs"].append(dict(chi=chi, n1=n1, nhead=nhead, E=E, S=S, trunc=float(np.max(psi.chi)), max_chi=int(max(psi.chi)),
                                trunc_err=float(eng.sweep_stats["max_trunc_err"][-1]), seconds=time.time()-t0,
                                occ={k: float(v) for k, v in occ.items()},
                                sweeps=len(eng.sweep_stats["E"])))
        print("chi=%d E=%.15f Smax=%.5f t=%.0fs occ=%s" % (chi, E, max(S), time.time()-t0, res["runs"][-1]["occ"]), flush=True)
        json.dump(res, open(out, "w"), indent=1)

if __name__ == "__main__":
    main(json.loads(sys.argv[1]), sys.argv[2])
