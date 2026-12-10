"""Independent check of exchange_order item 4 (q=1, P=0): ratio R=|s|/|phi_r - phi_-r| for two gap half-lines
A: g=5,9,... (contact V(5)=10/3) and B: g=7,11,... (no potential), relative hop 2t (t=1), joined by the
derived exchange link 5<->7 of amplitude lambda=2*J*eps^2 with J=-1 (two paths). Own Green-function code."""
import numpy as np
def S(k, lam, VA=10/3, VB=0.0, n=60, hop=2.0):
    E = -2 * hop * np.cos(k); Sig = -hop * np.exp(1j * k)
    N = 2 * n; H = np.zeros((N, N), complex)
    for i in range(n - 1):
        H[i, i + 1] = H[i + 1, i] = -hop; H[n + i, n + i + 1] = H[n + i + 1, n + i] = -hop
    H[0, 0] = VA; H[n, n] = VB; H[0, n] = H[n, 0] = lam
    H[n - 1, n - 1] += Sig; H[N - 1, N - 1] += Sig
    G = np.linalg.inv(E * np.eye(N) - H); Gam = -2 * Sig.imag
    a, b = n - 1, N - 1
    SAA = -1 + 1j * Gam * G[a, a]; SBB = -1 + 1j * Gam * G[b, b]; SAB = 1j * Gam * G[a, b]
    return SAA, SBB, SAB
for eps in (0.1,):
    lam = 2 * (-1.0) * eps ** 2
    for k in (0.02, 0.01, 0.005):
        SAA, SBB, SAB = S(k, lam)
        dphi = abs(np.angle(SAA / SBB))
        print(f"k={k}: |s|/eps^2={abs(SAB)/eps**2:.6f}  dphi={dphi:.6f}  R/eps^2={abs(SAB)/dphi/eps**2:.6f}")
