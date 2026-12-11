"""[numerical, mean field] Self-consistent Hartree-Fock Fermi points of the toy at fixed filling 1/4.
V n_x n_{x+1} -> Fock self-energy Sigma(k) = -2V Re[e^{ik} conj(g)]... with g = <c+_{x+1} c_x> = (1/N) sum_occ e^{-ik}.
Sigma(k) = -2V [cos k <cos k'> + sin k <sin k'>] (Hartree is a constant). Returns the HF pair-sum mismatch q_HF."""
import json
import numpy as np
from band import eps, mismatch

def hf(phi, V, nu=0.25, N=2**16, it=200):
    k = 2 * np.pi * np.arange(N) / N - np.pi
    e0 = eps(k, phi)
    sig = np.zeros(N)
    nocc = int(round(nu * N))
    for _ in range(it):
        e = e0 + sig
        occ = np.argsort(e)[:nocc]
        c, s = np.cos(k[occ]).sum() / N, np.sin(k[occ]).sum() / N
        new = -2 * V * (np.cos(k) * c + np.sin(k) * s)
        if np.abs(new - sig).max() < 1e-13:
            break
        sig = 0.5 * sig + 0.5 * new
    e = e0 + sig
    occ = np.zeros(N, bool); occ[np.argsort(e)[:nocc]] = True
    edges = np.where(occ != np.roll(occ, 1))[0]
    ks = np.sort(k[edges] - np.pi / N)   # boundaries between occupied/empty
    return ks, s, c

if __name__ == '__main__':
  out = []
  for phi in (0.05, 0.1, 0.2, 0.3, 0.45):
    for V in (-2.0, -1.5, -1.0, 1.0, 2.0, 3.0):
        ks, s, c = hf(phi, V)
        ks0, _, _ = hf(phi, 0.0)
        r = dict(phi=phi, V=V, q0=abs(mismatch(ks0)), qHF=abs(mismatch(ks)) if len(ks) == 4 else None, nk=len(ks))
        out.append(r); print(r)
  json.dump(out, open("data/hf.json", "w"), indent=1)
