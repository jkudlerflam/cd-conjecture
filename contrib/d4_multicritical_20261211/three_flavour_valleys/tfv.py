"""Three-flavour two-valley proposal at d = 4 (vacancy 0, flavours 1, 2, 3).

Bond (orig frame), S3-symmetric among flavours, conserves the three flavour parities Z2^3:
  h = sum_a [ A X_a(x)Y_a + B Y_a(x)X_a ] + Z(x)Z - (hz/2)(Z(x)1 + 1(x)Z) + J sum_{a!=b} |ab><ba| + (eps/2) sum_{a>=2}(n_a(x)1 + 1(x)n_a)
  X_a = |a><0| + |0><a|,  Y_a = i|a><0| - i|0><a|,  Z = 1 - 2n,  n = n_1 + n_2 + n_3,  A = (1+dl)/2, B = (1-dl)/2.
With flavours 2, 3 absent (eps -> inf) this is exactly the d = 2 four-term chain  sum[A XY + B YX + ZZ] - hz sum Z.
Rot frame: site j rotated by u_j = diag(1, i^j, i^j, i^j) -> real bonds, 2-periodic.
"""
import numpy as np
D = 4

def E(i, j):
    m = np.zeros((D, D), complex); m[i, j] = 1; return m

I4 = np.eye(D)
n = np.diag([0., 1, 1, 1]).astype(complex)
Z = I4 - 2 * n
QPAR = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]])   # Z2^3 flavour parities

def bond(dl, hz, J=0.0, eps=0.0, nf=3, Vzz=1.0, delta_cross=0.0):
    A, B = (1 + dl) / 2, (1 - dl) / 2
    h = Vzz * np.kron(Z, Z) - hz / 2 * (np.kron(Z, I4) + np.kron(I4, Z))
    for a in range(1, nf + 1):
        X = E(a, 0) + E(0, a); Y = 1j * E(a, 0) - 1j * E(0, a)
        h += A * np.kron(X, Y) + B * np.kron(Y, X)
    for a in range(1, 4):
        for b in range(1, 4):
            if a != b:
                h += J * np.kron(E(a, b), E(b, a))
    for a in range(2, 4):
        na = E(a, a)
        h += eps / 2 * (np.kron(na, I4) + np.kron(I4, na))
    return h

def rot(h, j):
    u = lambda k: np.diag([1, 1j ** k, 1j ** k, 1j ** k])
    U = np.kron(u(j), u(j + 1))
    return U @ h @ U.conj().T

def qubit_bond(dl, hz):
    X = np.array([[0, 1], [1, 0]], complex); Y = np.array([[0, -1j], [1j, 0]]); Zq = np.diag([1., -1]).astype(complex)
    I2 = np.eye(2)
    A, B = (1 + dl) / 2, (1 - dl) / 2
    return A * np.kron(X, Y) + B * np.kron(Y, X) + np.kron(Zq, Zq) - hz / 2 * (np.kron(Zq, I2) + np.kron(I2, Zq))

def su4():
    P = np.zeros((16, 16), complex)
    for a in range(4):
        for b in range(4):
            P[b * 4 + a, a * 4 + b] = 1
    return P

def ring_H(hs, d, L):
    """dense/sparse ring Hamiltonian, hs: list of bonds for j mod len(hs)."""
    import scipy.sparse as sp
    H = sp.csr_matrix((d ** L, d ** L), dtype=complex)
    for j in range(L):
        h = sp.csr_matrix(hs[j % len(hs)])
        k = (j + 1) % L
        if k == j + 1:
            op = sp.kron(sp.kron(sp.identity(d ** j), h), sp.identity(d ** (L - j - 2)))
        else:  # wrap bond (L-1, 0): permute
            M = np.asarray(hs[j % len(hs)]).reshape(d, d, d, d)  # (a'(site L-1) b'(site 0) a b)
            mid = sp.identity(d ** (L - 2))
            op = sp.csr_matrix((d ** L, d ** L), dtype=complex)
            for a2 in range(d):
                for a in range(d):
                    Bm = M[a2, :, a, :]
                    if np.abs(Bm).max() == 0: continue
                    Ea = np.zeros((d, d), complex); Ea[a2, a] = 1
                    op = op + sp.kron(sp.kron(sp.csr_matrix(Bm), mid), sp.csr_matrix(Ea))
        H = H + op
    return H.tocsr()
