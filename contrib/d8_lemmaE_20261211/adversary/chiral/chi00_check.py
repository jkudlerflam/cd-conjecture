"""Independent static orbital-0 Lindhard susceptibility chi00(q) of the n=2 COEFFICIENT member
(both orderings, i.e. response normalisation), to check chiral_numerics/chi00.json. Adversary, Dec 11 2026."""
import json, numpy as np
from pathlib import Path
HERE = Path(__file__).resolve().parent
d = json.load(open(HERE.parents[2] / "d8_fragility_20261211" / "vertices" / "model_coef_n2.json"))
T = np.array([[float(x) for x in r] for r in d["T_over_absT00_str"]]); u = d["u_over_absT00"]; chi = d["chi_over_absT00"]
def h(k):
    H = np.exp(1j*k)[:, None, None]*T + np.exp(-1j*k)[:, None, None]*T.T + 0j
    H[:, 0, 0] += u; H[:, 1, 1] += u; H[:, 0, 1] += 1j*chi; H[:, 1, 0] -= 1j*chi
    return np.linalg.eigh(H)
out = {}
for N in (2**16, 2**18):
    ks = 2*np.pi*(np.arange(N)+0.5)/N - np.pi
    E, Q = h(ks)
    res = {}
    for q in (2*np.pi/N*4, 0.5, 1.0, np.pi):   # q -> 0 approximated by 4 grid steps
        E2, Q2 = h(ks+q); s = 0.0
        for m in range(2):
            for m2 in range(2):
                w = np.abs(np.conj(Q[:, 0, m])*Q2[:, 0, m2])**2
                occ, emp = E[:, m] < 0, E2[:, m2] > 0
                s += np.sum(np.where(occ & emp, w/(E2[:, m2]-E[:, m]), 0))
                s += np.sum(np.where((~occ) & (~emp), w/(E[:, m]-E2[:, m2]), 0))
        res["%.4g" % q] = s/N
    out[N] = res; print(N, res)
json.dump(out, open(HERE/"chi00_check.json", "w"), indent=1)
