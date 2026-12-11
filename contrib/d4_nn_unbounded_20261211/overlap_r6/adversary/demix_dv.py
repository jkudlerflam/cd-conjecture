"""Demixing threshold vs label-dependent overlap cost dV (like pairs pay U+dV). Heuristic (manybody/contact.py):
Gamma/J = slope*dV/U, demix at Gamma/J ~ -2.  Own ED: find dV where E(N,0) = E(N/2,N/2) (OBC, N=4)."""
import numpy as np
from rods_own import energy
from scipy.optimize import brentq
slopes = {2: 0.58333, 3: 5.1080, 4: 25.705}
U = 1.0; N = 4
for s, Lsq in [(2, 14), (3, 14), (4, 12)]:
    L = Lsq + (s-1)*N
    f = lambda dv: energy(L, N, 0, s, U, dv)[0] - energy(L, N//2, N//2, s, U, dv)[0]
    grid = [0.0, -0.01, -0.03, -0.1, -0.3, -1.0, -3.0, -6.0]
    vals = [f(g) for g in grid]
    print(f's={s} L={L}', ' '.join(f'{g}:{v:.3e}' for g, v in zip(grid, vals)), flush=True)
    root = None
    for i in range(len(grid)-1):
        if vals[i] > 0 and vals[i+1] <= 0:
            root = brentq(f, grid[i+1], grid[i], xtol=1e-6); break
    print(f'   ED crossing dV/U = {root}, heuristic Gamma/J=-2 at {-2/slopes[s]:.4f}', flush=True)
