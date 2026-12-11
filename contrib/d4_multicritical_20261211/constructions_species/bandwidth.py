"""Bandwidth of tightly bound n-clusters in the truncated Bose-Hubbard bond (t=1, U2=U, U3=3U, V):
W_n = E_n(pi) - E_n(0) for the lowest n-body level, n = 1..7, ring L = 14 (bound states converged to ~1e-6).
Dipole counting: moving an n-cluster by one site changes D = sum_j j q_j by n; one bond term changes D by <= 3,
so the cluster hop is of order >= ceil(n/3) in the transfer amplitudes."""
import numpy as np, sys
from fb import bond, basis
L = 14
for U, V in [(-4.0, -3.0), (-8.0, -4.0), (-12.0, -6.0)]:
    h = bond(U2=U, U3=3 * U, V=V)
    W = []
    for n in range(1, 8):
        B = basis(L, n)
        W.append(B.levels(h, L // 2, 1)[0] - B.levels(h, 0, 1)[0])
    print(f'U={U} V={V} W_n:', ' '.join(f'{w:.2e}' for w in W), flush=True)
