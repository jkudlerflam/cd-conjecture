"""PR8 over-the-barrier / U = 0 reference: n free fermion species (hopping t = 1), total density rho, self-energies
eps_a = a D/(n-1) (linear) or (0,...,0,D) (one).  Exact thermodynamic threshold D_c for all n species occupied.
usage: python ff_pr8.py -> data/ff_pr8.json"""
import numpy as np, json
from scipy.optimize import brentq
def dens_lin(D, n):
    a = np.arange(n); x = 1 - D * (n - 1 - a) / (n - 1) / 2
    return np.sum(np.arccos(np.clip(x, -1, 1))) / np.pi
out = []
for rho in [0.1, 0.3, 0.6]:
    for n in [2, 3, 4, 6, 8, 16, 32, 64]:
        if rho / (n - 1) > 1: continue
        Dl = brentq(lambda D: dens_lin(D, n) - rho, 1e-12, 4.0 * (n - 1) / max(1, n - 1) * 2)
        Do = 2 * (1 - np.cos(np.pi * rho / (n - 1)))
        out.append(dict(rho=rho, n=n, Dc_lin=Dl, Dc_one=Do, Dc_lin_n2=Dl * n * n))
        print(f'rho={rho} n={n:3d}  Dc_lin={Dl:.4e}  Dc_lin*n^2={Dl*n*n:.3f}   Dc_one={Do:.4e}')
json.dump(out, open('data/ff_pr8.json', 'w'), indent=0)
