"""Literal d = 4 Potts-kink bond (candidates/r3_dw_potts_kinks.py) vs the first-order kink model, ring L = 6.
For each N-kink band: max |E_literal - (-J(L-N) + Gamma * e_eff)| over the band, for two Gamma (error ~ Gamma^2/J).
Claude Opus 5.5, 2026-12-11."""
import os, sys, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, scipy.sparse as sp
from effmodel_kinks import phi_hamiltonian
spec = importlib.util.spec_from_file_location('c', os.path.join(HERE, '..', '..', 'candidates', 'r3_dw_potts_kinks.py'))
cand = importlib.util.module_from_spec(spec); spec.loader.exec_module(cand)


def ring(h, d, L):
    H = sp.csr_matrix((d ** L, d ** L))
    for j in range(L - 1):
        H = H + sp.kron(sp.kron(sp.eye(d ** j), h), sp.eye(d ** (L - j - 2)))
    # wrap bond (L-1, 0): permute
    T = h.reshape(d, d, d, d)
    rows, cols, vals = [], [], []
    for s in range(d ** L):
        dig = [(s // d ** (L - 1 - i)) % d for i in range(L)]
        a, b = dig[L - 1], dig[0]
        for a2 in range(d):
            for b2 in range(d):
                v = T[a2, b2, a, b]
                if v != 0:
                    new = dig.copy(); new[L - 1] = a2; new[0] = b2
                    rows.append(sum(x * d ** (L - 1 - i) for i, x in enumerate(new))); cols.append(s); vals.append(v)
    return (H + sp.csr_matrix((vals, (rows, cols)), shape=H.shape)).toarray()


L, J = 6, 1.0
for n in (3, 4):
    for G in (0.02, 0.01):
        E = np.linalg.eigvalsh(ring(cand.bond(n, J, G), 4, L))
        for N in (2, 3, 4):
            He, cf = phi_hamiltonian(n, L, N, 'potts', t=1.0, sign=-1)
            ee = np.sort(np.linalg.eigvalsh(He.toarray()))
            centre = -J * (L - N)
            band = np.sort(E[np.abs(E - centre) < 0.4 * J])
            err = np.abs(band - (centre + G * ee)).max() if band.size == ee.size else np.nan
            print(f'n={n} Gamma={G} N={N}: band size literal {band.size} eff {ee.size}  max err {err:.2e}  err*J/Gamma^2 {err*J/G**2:.2f}')
