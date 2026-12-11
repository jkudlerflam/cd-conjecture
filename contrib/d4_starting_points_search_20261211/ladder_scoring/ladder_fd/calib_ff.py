"""Calibration: hard-core bosons on a ring (= free fermions, BC (-1)^(N-1)), H = -sum (b+_i b_j + h.c.).
Applies the same estimators as used for the ladder at the same N, L: two-size Casimir at fixed density, k=1 level
velocity, and Luttinger Delta*C velocity.  Exact c = 1."""
import numpy as np
def E0(N, L, phi=0.0):
    sh = 0.0 if N % 2 else np.pi        # bosons PBC -> fermions APBC for even N
    k = (2 * np.pi * np.arange(L) + sh + phi) / L
    return np.sort(-2 * np.cos(k))[:N].sum()
def casimir(N1, L1, N2, L2, v):
    e1, e2 = E0(N1, L1) / L1, E0(N2, L2) / L2
    A = (e2 - e1) / (1 / L1 ** 2 - 1 / L2 ** 2)
    return 6 * A / (np.pi * v)
for rho, sizes in [(1 / 6, [(4, 24), (6, 36), (8, 48)]), (1 / 9, [(4, 36), (6, 54)])]:
    vF = 2 * np.sin(np.pi * rho)
    for (N1, L1), (N2, L2) in zip(sizes, sizes[1:]):
        print('rho=%.3f N,L=%d,%d / %d,%d  Casimir c(v_F) = %.3f' % (rho, N1, L1, N2, L2, casimir(N1, L1, N2, L2, vF)))
    for N, L in sizes:
        D = E0(N + 1, L) + E0(N - 1, L) - 2 * E0(N, L); ph = 0.25
        C = 2 * (E0(N, L, ph) - E0(N, L)) / ph ** 2
        print('   N=%d L=%d  v(Delta*C)=%.3f  K=%.3f  v_F=%.3f' % (N, L, L * np.sqrt(D * C), np.pi * L * C / (L * np.sqrt(D * C)), vF))
