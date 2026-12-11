import numpy as np, itertools, sys
sys.path.insert(0, '/tmp/audit/sweep7/b')
from dw_map import phiH
def literal_ring(n, J, G, L):
    d = 4; dim = d**L; H = np.zeros((dim, dim))
    confs = list(itertools.product(range(d), repeat=L)); ix = {c: i for i, c in enumerate(confs)}
    for i, c in enumerate(confs):
        for j in range(L):
            a = c[j]
            if a < n and c[(j+1) % L] == a: H[i, i] -= J
            if a >= n: H[i, i] += 10.0
            if a < n:
                for b in range(n):
                    if b != a:
                        m = list(c); m[j] = b; H[ix[tuple(m)], i] -= G   # (G/2) from each of two bonds
    return H
L = 5
for n in (4, 3):
    for G in (0.02, 0.01, 0.005):
        E = np.linalg.eigvalsh(literal_ring(n, 1.0, G, L)); out = []
        for N in (2, 3, 4):
            ee = np.linalg.eigvalsh(phiH(n, L, N, 'potts', 1.0, 1.0, -1)); c = -(L-N)
            band = np.sort(E[np.abs(E-c) < 0.4]); err = np.abs(band-(c+G*ee)).max() if band.size == ee.size else np.nan
            out.append(f"N={N} dim {band.size}/{ee.size} err*J/G^2={err/G**2:.2f}")
        print(f"n={n} L={L} G={G}:", "; ".join(out))
