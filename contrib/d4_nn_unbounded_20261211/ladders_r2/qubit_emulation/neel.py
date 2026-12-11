"""Can a period-2 (Neel) background make a one-site-invariant range-3 chain emulate the period-2 residue ladder?

Twisted ladder H' = U H_ladder U, U = X on every B (odd) qubit: legs are P(2x,2x+2) and Pt(2x+1,2x+3),
Pt = XX P XX (B particles are 0s on a 1 background). H' is still period 2.
Range-3 one-site-invariant attempt: H'' = sum_j [ n_{j+1} P(j,j+2) + (1-n_{j+1}) Pt(j,j+2) ]: each leg picks its parent
from the middle (other-leg) qubit, which is 1 on B and 0 on A in the background. H'' commutes with T X (T: one-site
translation, X: global flip), so its two Neel vacua are related by T.
Compare the lowest levels of H' and H'' (parents only, no r^6 terms) on rings of n qubits, and the one-defect energies.
Usage: python3 neel.py n r
"""
import sys
import numpy as np
from zz import ring_H, ZZ

n = int(sys.argv[1]); r = float(sys.argv[2])
P = ZZ.parent(4, r)
X2 = np.kron([[0, 1], [1, 0]], [[0, 1], [1, 0]])
Pt = X2 @ P @ X2
Hp = ring_H(n, [(1.0, (j, (j + 2) % n), P if j % 2 == 0 else Pt) for j in range(n)]).toarray()
n1 = np.diag([0., 1.]); n0 = np.diag([1., 0.])
terms = []
for j in range(n):
    # three-qubit operator on (j, j+1, j+2): mid projector times outer parent
    for proj, M in ((n1, P), (n0, Pt)):
        Mo = M.reshape(2, 2, 2, 2)              # [a',c',a,c]
        O = np.einsum('acxz,by->abcxyz', Mo, proj).reshape(8, 8)
        terms.append((1.0, (j, (j + 1) % n, (j + 2) % n), O))
Hpp = ring_H(n, terms).toarray()
e1 = np.linalg.eigvalsh(Hp); e2 = np.linalg.eigvalsh(Hpp)
print(f'n={n} r={r}: lowest 10 of period-2 twisted ladder H\' :', np.round(e1[:10], 6))
print(f'           lowest 10 of one-site conditional H\'\':', np.round(e2[:10], 6))
print('  # levels below r^2 :', (e1 < r * r).sum(), (e2 < r * r).sum())
# exact matrix element: background (A_x, B_x, A_{x+1}) = (0, 0, 0) [B particle between two A background sites]
O = terms[1][2] + terms[0][2]
v = np.zeros(8); v[0] = 1.0
print('  window 000 (B defect between A background): <000|h|000> =', O[0, 0],
      ' <001|h|000> =', O[1, 0], ' <100|h|000> =', O[4, 0])
