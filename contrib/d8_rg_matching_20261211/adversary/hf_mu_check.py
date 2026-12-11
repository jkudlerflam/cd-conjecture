"""Adversary: is the HF F=2 -> F=1 transition at mu=0 (numerics/hf_scan.py) removable by retuning
the one physical chemical-potential-like control (the data field u)?  Scan mu at fixed t, from two
starts (free sea and the F=1 solution); record filling, #Fermi points, grand potential per cell."""
import sys, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "numerics"))
import model as M
from rg_hf import fermi_points
NK = 4000
ks = 2 * np.pi * (np.arange(NK) + 0.5) / NK

def run(tt, mu, G=None, mix=0.3, maxit=800):
    if G is None:
        G, _ = M.make_G(lambda k: M.h_free(k) - mu * np.eye(2), nk=NK)
    for it in range(maxit):
        hs = lambda k, G=G: M.h_free(k) - mu * np.eye(2) + tt**2 * (M.h4_onebody_symbol(k) + M.hf_symbol(k, G))
        Gn, fill = M.make_G(hs, nk=NK)
        diff = max(np.abs(Gn(d) - G(d)).max() for d in (-1, 0, 1))
        G = lambda d, Gn=Gn, Go=G: (1 - mix) * Go(d) + mix * Gn(d)
        if diff < 1e-10:
            break
    e, v = np.linalg.eigh(hs(ks)); occ = e < 0
    P = np.einsum('kin,kn,kjn->kij', v, occ, v.conj())
    h01 = M.h_free(ks) - mu * np.eye(2) + tt**2 * M.h4_onebody_symbol(ks)
    sig = tt**2 * M.hf_symbol(ks, Gn)
    Om = float(np.real(np.einsum('kij,kji->', h01 + 0.5 * sig, P)) / NK)
    nfp = len(fermi_points(hs, ngrid=100001))
    return dict(t=tt, mu=mu, conv=bool(diff < 1e-10), fill=float(fill), nfp=nfp, Omega=Om), Gn

out = []
for tt in (2.5e-4, 3e-4):
    for mu in (-2e-4, -1e-4, -5e-5, -2e-5, 0.0, 2e-5, 5e-5, 1e-4, 2e-4):
        r, _ = run(tt, mu)
        print(r, flush=True); out.append(r)
json.dump(out, open(HERE / "hf_mu_check.json", "w"), indent=1)
