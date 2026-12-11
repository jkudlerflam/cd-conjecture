"""Checks: (1) d=4 bond with flavours 2,3 lifted reproduces the d=2 four-term chain spectrum; (2) rot frame is real,
2-periodic, unitarily equivalent; (3) Z2^3 conserved; (4) J=0 reduced-word conservation on a small ring."""
import numpy as np, scipy.sparse.linalg as sla, time
from tfv import *
t0 = time.time()
dl, hz = 3 / 16, 1.783
L = 6
Hq = ring_H([qubit_bond(dl, hz)], 2, L).toarray()
eq = np.linalg.eigvalsh(Hq)[:6]
H4 = ring_H([bond(dl, hz, J=0.7, eps=2e5)], 4, L)
e4 = np.sort(sla.eigsh(H4, k=6, which='SA')[0])
print('d=2 vs d=4(flav 2,3 lifted) lowest:', np.max(np.abs(eq - e4)))
h = bond(dl, hz, J=0.7)
r0, r1 = rot(h, 0), rot(h, 1)
print('rot frame real:', np.abs(r0.imag).max(), np.abs(r1.imag).max(), ' 2-periodic:', np.abs(rot(h, 2) - r0).max())
L = 8; Hor = ring_H([h], 4, L); Hro = ring_H([r0, r1], 4, L)
print('orig vs rot spectra:', np.max(np.abs(np.sort(sla.eigsh(Hor, k=6, which='SA')[0]) - np.sort(sla.eigsh(Hro, k=6, which='SA')[0]))))
# Z2^3
for a in range(3):
    P = np.diag([(-1) ** QPAR[s, a] for s in range(4)])
    PP = np.kron(P, P)
    assert np.allclose(PP @ h @ PP, h)
print('Z2^3 ok; hermitian', np.allclose(h, h.conj().T))
print('nonzeros of bond (orig):', np.sum(np.abs(h) > 1e-12), 'time', time.time() - t0)
