"""Real parameter counts of d=4 nearest-neighbour bonds, with and without symmetry.

For each symmetry class S (a set of on-site Lie generators X, acting as X(x)1 + 1(x)X on a bond,
and/or discrete on-site unitaries U acting as U(x)U) we report
  sym   : real dim of S-invariant Hermitian bonds h on C^4 (x) C^4
  red   : dim after removing the constant and the S-invariant telescoping terms x(x)1 - 1(x)x
  norm  : red - 1 (overall positive scale)
  gauge : dim of the orbit of the connected on-site gauge group u(x)u, u in the centraliser of S
          (tangent i[x(x)1+1(x)x, h], x Hermitian commuting with S), at a random symmetric h
  phys  : norm - gauge  = number of physical real parameters (generic point)
Runtime: ~100 s (SVDs of 512 x 256 matrices).
"""
import numpy as np
from numpy.linalg import matrix_rank

rng = np.random.default_rng(1)
d = 4
I4 = np.eye(d)


def herm_basis(n):
    B = []
    for a in range(n):
        for b in range(a, n):
            if a == b:
                M = np.zeros((n, n), complex); M[a, a] = 1; B.append(M)
            else:
                M = np.zeros((n, n), complex); M[a, b] = M[b, a] = 1; B.append(M / np.sqrt(2))
                M = np.zeros((n, n), complex); M[a, b] = -1j; M[b, a] = 1j; B.append(M / np.sqrt(2))
    return B


def vec(M):
    return np.concatenate([M.real.ravel(), M.imag.ravel()])


def null_space(A, tol=1e-9):
    if A.shape[0] == 0:
        return np.eye(A.shape[1])
    u, s, vt = np.linalg.svd(A)
    r = (s > tol * max(1, s[0] if len(s) else 1)).sum()
    return vt[r:].T


def invariant_herm(n, lie_gens, disc):
    """Real basis (list of matrices) of Hermitian n x n M with [X,M]=0, U M U^+ = M."""
    B = herm_basis(n)
    rows = []
    cols = []
    for M in B:
        c = [vec(X @ M - M @ X) for X in lie_gens] + [vec(U @ M @ U.conj().T - M) for U in disc]
        cols.append(np.concatenate(c) if c else np.zeros(0))
    if len(cols[0]) == 0:
        return B
    A = np.array(cols).T
    N = null_space(A)
    return [sum(N[i, k] * B[i] for i in range(len(B))) for k in range(N.shape[1])]


def count(lie1, disc1):
    lie2 = [np.kron(X, I4) + np.kron(I4, X) for X in lie1]
    disc2 = [np.kron(U, U) for U in disc1]
    sym = invariant_herm(16, lie2, disc2)
    S = np.array([vec(M) for M in sym]).T            # 512 x sym
    # removed subspace: constant + telescoping with on-site invariant x
    onsite = invariant_herm(4, lie1, disc1)
    rem = [np.eye(16, dtype=complex)] + [np.kron(x, I4) - np.kron(I4, x) for x in onsite]
    R = np.array([vec(M) for M in rem]).T
    rR = matrix_rank(R, 1e-9)
    # dimension of quotient sym / (sym cap rem): rank([S R]) - rank(R)
    red = matrix_rank(np.hstack([S, R]), 1e-9) - rR
    # gauge tangent at random symmetric h
    h = sum(rng.normal() * M for M in sym)
    T = [vec(1j * ((np.kron(x, I4) + np.kron(I4, x)) @ h - h @ (np.kron(x, I4) + np.kron(I4, x)))) for x in onsite]
    T = np.array(T).T
    gauge = matrix_rank(np.hstack([T, R]), 1e-8) - rR
    return len(sym), red, red - 1, gauge, red - 1 - gauge


# ---- generators ----
def diag(*q):
    return np.diag(np.array(q, float)).astype(complex)

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1]).astype(complex)
I2 = np.eye(2)
def spin(s):
    m = np.arange(s, -s - 1, -1)
    n = len(m)
    Sz = np.diag(m).astype(complex)
    Sp = np.zeros((n, n), complex)
    for i in range(1, n):
        Sp[i - 1, i] = np.sqrt(s * (s + 1) - m[i] * (m[i] + 1))
    return [(Sp + Sp.T.conj()) / 2, (Sp - Sp.T.conj()) / 2j, Sz]
S32 = spin(1.5)
# Sp(4): Hermitian X with X^T J + J X = 0, J_{m,-m} = (-1)^{3/2-m}
J = np.zeros((4, 4))
ms = [1.5, 0.5, -0.5, -1.5]
for i, m in enumerate(ms):
    J[i, 3 - i] = (-1) ** int(1.5 - m)
HB = herm_basis(4)
A = np.array([vec(X.T @ J + J @ X) for X in HB]).T
N = null_space(A)
sp4 = [sum(N[i, k] * HB[i] for i in range(16)) for k in range(N.shape[1])]
su4 = [X - np.trace(X) / 4 * np.eye(4) for X in HB]
qubit1 = [np.kron(s, I2) for s in (sx, sy, sz)]
qubit2 = [np.kron(I2, s) for s in (sx, sy, sz)]
clock = np.diag(np.exp(2j * np.pi * np.arange(4) / 4))
shift = np.roll(np.eye(4), 1, axis=0).astype(complex)

classes = [
    ("none", [], []),
    ("U(1) q=(0,1,2,3)  [spin-3/2 Sz]", [diag(0, 1, 2, 3)], []),
    ("U(1) q=(0,1,1,2)  [two qubits, total Sz]", [diag(0, 1, 1, 2)], []),
    ("U(1) q=(0,1,1,1)  [one particle, 3 colours]", [diag(0, 1, 1, 1)], []),
    ("U(1) q=(0,0,1,1)  [Sz of one qubit]", [diag(0, 0, 1, 1)], []),
    ("U(1)^2 (0,1,0,1),(0,0,1,1)", [diag(0, 1, 0, 1), diag(0, 0, 1, 1)], []),
    ("U(1)^3 full Cartan (q Sidon 0,1,3,7)", [diag(0, 1, 3, 7)], []),
    ("Z4 clock (Z(x)Z invariance)", [], [clock]),
    ("Z4 x Z4 (clock and shift)", [], [clock, shift]),
    ("SU(2) spin-3/2", S32, []),
    ("SU(2) on one qubit of two", qubit1, []),
    ("SU(2) x U(1) (qubit1 spin, qubit2 Sz)", qubit1 + [np.kron(I2, sz)], []),
    ("SU(2) x SU(2) spin-orbital", qubit1 + qubit2, []),
    ("Sp(4)=Spin(5) on spin-3/2", sp4, []),
    ("SU(4)", su4, []),
]

if __name__ == "__main__":
    print("dim sp(4) generators found:", len(sp4))
    print(f"{'symmetry':48s} {'sym':>4s} {'red':>4s} {'norm':>4s} {'gauge':>5s} {'phys':>4s}")
    for name, lie, disc in classes:
        s, r, n, g, p = count(lie, disc)
        print(f"{name:48s} {s:4d} {r:4d} {n:4d} {g:5d} {p:4d}")
