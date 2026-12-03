"""Free-fermion (Jordan-Wigner) machinery for the XX ring  H = sum_j (Sx Sx + Sy Sy) = (1/2) sum_j (c_j^dag c_{j+1} + h.c.).

Conventions: band eps(k) = J cos k, velocity v = J, bond half-spread M = J/2, e_0 = -J/pi.
A spin ring of length n carrying N fermions has fermionic boundary sign s = (-1)^(N+1)
(the hopping across the closing bond is multiplied by s).  The doubled state Omega = psi_L (x) psi_L
is a Slater determinant of the 2L-ring Jordan-Wigner fermions (the string of copy A gives a global sign).
"""
import numpy as np

def hop_matrix(n, s, J=1.0):
    h = np.zeros((n, n))
    for j in range(n - 1):
        h[j, j + 1] = h[j + 1, j] = 0.5 * J
    h[n - 1, 0] += 0.5 * J * s
    h[0, n - 1] += 0.5 * J * s
    return h

def shift_matrix(n, s):
    """Fermionic one-site translation c_j -> c_{j+1}, c_{n-1} -> s c_0 (equals the spin translation in the N sector)."""
    T = np.zeros((n, n))
    for j in range(n - 1):
        T[j + 1, j] = 1.0
    T[0, n - 1] = s
    return T

def ring_ground(n, N, J=1.0):
    """Occupied orbitals (n x N) and energy of the N-fermion ground state of the spin ring of length n."""
    s = (-1) ** (N + 1)
    e, U = np.linalg.eigh(hop_matrix(n, s, J))
    return U[:, :N], e[:N].sum(), e, U, s

def seam_orbitals(L, J=1.0):
    """Orbitals of Omega = psi_L (x) psi_L on the 2L ring (half filling, L even)."""
    N = L // 2
    UL, EL, _, _, _ = ring_ground(L, N, J)
    W = np.zeros((2 * L, 2 * N))
    W[:L, :N] = UL
    W[L:, N:] = UL
    return W, EL

def purity_from_corr(C):
    nu = np.clip(np.linalg.eigvalsh(C), 0.0, 1.0)
    return np.prod(nu ** 2 + (1 - nu) ** 2)

def logpurity_from_corr(C):
    nu = np.clip(np.linalg.eigvalsh(C), 0.0, 1.0)
    return np.sum(np.log(nu ** 2 + (1 - nu) ** 2))

def infinite_corr(l):
    """Half-filled infinite XX chain: C_ij = sin(pi (i-j)/2) / (pi (i-j))."""
    i = np.arange(l)
    d = i[:, None] - i[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        C = np.sin(np.pi * d / 2) / (np.pi * d)
    C[d == 0] = 0.5
    return C
