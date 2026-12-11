"""Adversary: independent band/Fermi data for the toy eps(k) = -2cos k + 2cos(2k - phi) at filling 1/4."""
import numpy as np
from scipy.optimize import brentq
def eps(k, p): return -2*np.cos(k) + 2*np.cos(2*k - p)
def fermi(p):
    occ = lambda mu: np.mean(eps(np.linspace(-np.pi, np.pi, 400001)[:-1], p) < mu)
    mu = brentq(lambda m: occ(m) - 0.25, -4, 4, xtol=1e-13)
    ks = np.linspace(-np.pi, np.pi, 200001)
    f = eps(ks, p) - mu
    roots = [brentq(lambda k: eps(k, p) - mu, ks[i], ks[i+1], xtol=1e-14) for i in range(len(ks)-1) if f[i]*f[i+1] < 0]
    v = [2*np.sin(k) - 4*np.sin(2*k - p) for k in roots]
    return mu, np.array(roots), np.array(v)
for p in [0, 0.05, 0.1, 0.2, 0.25, 0.3, 0.45]:
    mu, k, v = fermi(p)
    # exact occupied measure check
    q = abs(k[0] + k[3] - k[1] - k[2])
    print(f"phi={p:5.3f} mu={mu:+.5f} k={np.round(k,4)} v={np.round(v,3)} q={q:.4f} q/phi={q/p if p else 0:.4f}")
