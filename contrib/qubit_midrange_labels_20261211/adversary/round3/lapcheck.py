"""Round-3 adversary: at J=0, equal contacts, is each residue-composition block of med.py (PBC) t x graph Laplacian?
Checks diag == sum of |offdiag| row-wise and offdiag <= 0, and the zero eigenvalue.  Open chains: diag - degree =
t x (number of end particles that cannot hop outward) >= 0 (shown by the identity in REVIEW3; checked here for the
single-residue chain, which is the spin-1/2 Heisenberg ferromagnet with boundary fields)."""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'round2'))
import med
for q, L, comps in ((1, 32, [(1, 1, 1, 1), (0, 0, 2, 2), (2, 1, 1, 0), (4, 0, 0, 0)]), (3, 36, [(1, 1, 1), (2, 2, 2), (0, 3, 3)])):
    t = med.PAR[q]['t']
    for c in comps:
        for k in (0, 1):
            H = med.build(q, L, c, k).toarray() / t
            off = H - np.diag(np.diag(H))
            dev = np.abs(np.diag(H) - np.abs(off).sum(1)).max()
            print(q, L, c, 'k', k, 'max|diag-degree|', dev, 'max offdiag', off.max(), 'E0', np.linalg.eigvalsh(H)[0])
# Dicke-state (single residue, J=0, ring) entanglement -> c_fit in the open-chain CC form
from math import lgamma, exp, log
def S_dicke(Lb, N, l):
    p = [exp(lgamma(l + 1) - lgamma(k + 1) - lgamma(l - k + 1) + lgamma(Lb - l + 1) - lgamma(N - k + 1) - lgamma(Lb - l - N + k + 1)
             - (lgamma(Lb + 1) - lgamma(N + 1) - lgamma(Lb - N + 1))) for k in range(max(0, N - Lb + l), min(l, N) + 1)]
    return -sum(x * log(x) for x in p if x > 0)
for Lb, N in ((32, 16), (128, 64), (1024, 512)):
    ls = np.arange(Lb // 6, 5 * Lb // 6 + 1)
    x = np.log((2 * Lb / np.pi) * np.sin(np.pi * ls / Lb)); y = np.array([S_dicke(Lb, N, l) for l in ls])
    print('Dicke Lb', Lb, 'N', N, 'c_fit (S = c/6 ln chord + b):', round(6 * np.polyfit(x, y, 1)[0], 3))
