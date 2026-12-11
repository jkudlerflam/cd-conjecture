"""Independent recount of counting P1 (adversary). Real dims of symmetric Hermitian d=4 bonds."""
import numpy as np
from sp4ops import Sx, Sy, Sz, proj
rng = np.random.default_rng(3)
I2 = np.eye(2); I4 = np.eye(4)
sx = np.array([[0, 1], [1, 0]]); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1])
def hb(n):
    B = []
    for a in range(n):
        for b in range(a, n):
            E = np.zeros((n, n), complex)
            if a == b: E[a, a] = 1; B.append(E)
            else:
                E[a, b] = E[b, a] = 1; B.append(E)
                F = np.zeros((n, n), complex); F[a, b] = 1j; F[b, a] = -1j; B.append(F)
    return B
B16, B4 = hb(16), hb(4)
def vec(M): return np.concatenate([M.real.ravel(), M.imag.ravel()])
def null_herm(basis, conds):
    # real coefficient vectors c with sum c_k B_k satisfying all linear conds (functions M -> matrix that must vanish)
    A = np.array([np.concatenate([vec(f(E)) for f in conds]) if conds else np.zeros(1) for E in basis]).T
    if not conds: return np.eye(len(basis))
    u, s, vt = np.linalg.svd(A)
    r = (s > 1e-9).sum()
    return vt[r:].T
def analyse(cont, disc):
    c2 = [lambda M, X=X: M @ (np.kron(X, I4) + np.kron(I4, X)) - (np.kron(X, I4) + np.kron(I4, X)) @ M for X in cont]
    c2 += [lambda M, g=g: np.kron(g, g) @ M @ np.kron(g, g).conj().T - M for g in disc]
    N = null_herm(B16, c2); sym = N.shape[1]
    sym_ops = [sum(c * E for c, E in zip(col, B16)) for col in N.T]
    c1 = [lambda x, X=X: x @ X - X @ x for X in cont] + [lambda x, g=g: g @ x @ g.conj().T - x for g in disc]
    # telescoping x(x)1 - 1(x)x that are symmetric: x Hermitian with (x(x)1 - 1(x)x) satisfying c2
    tele_conds = [lambda x, f=f: f(np.kron(x, I4) - np.kron(I4, x)) for f in c2]
    Nt = null_herm(B4, tele_conds)
    tel = [np.kron(x, I4) - np.kron(I4, x) for x in [sum(c * E for c, E in zip(col, B4)) for col in Nt.T]]
    removed = [np.eye(16)] + tel
    Rm = np.array([vec(M) for M in removed]).T
    rem_rank = np.linalg.matrix_rank(Rm, tol=1e-9)
    red = sym - rem_rank; norm = red - 1
    # gauge: centraliser Lie algebra x (Hermitian) commuting with cont and fixed by disc
    Nc = null_herm(B4, c1)
    cent = [sum(c * E for c, E in zip(col, B4)) for col in Nc.T]
    h = sum(rng.normal() * M for M in sym_ops)
    tang = [1j * ((np.kron(x, I4) + np.kron(I4, x)) @ h - h @ (np.kron(x, I4) + np.kron(I4, x))) for x in cent]
    if tang:
        T = np.array([vec(M) for M in tang + removed]).T
        gauge = np.linalg.matrix_rank(T, tol=1e-8) - rem_rank
    else: gauge = 0
    return sym, red, norm, gauge, norm - gauge
J = None
w, v = np.linalg.eigh(proj[0]); omega = v[:, -1].reshape(4, 4)   # |Omega> = sum J_ab |ab>
def sp4_gens():
    conds = [lambda x: x.T @ omega + omega @ x]
    N = null_herm(B4, conds)
    return [sum(c * E for c, E in zip(col, B4)) for col in N.T]
Z = np.diag([1, 1j, -1, -1j]); X = np.roll(np.eye(4), 1, axis=0)
rows = [
 ("none", [], []),
 ("U1 0123", [np.diag([0, 1, 2, 3.])], []),
 ("U1 0112", [np.diag([0, 1, 1, 2.])], []),
 ("U1 0111", [np.diag([0, 1, 1, 1.])], []),
 ("U1 0011", [np.diag([0, 0, 1, 1.])], []),
 ("U1^2", [np.diag([0, 1, 0, 1.]), np.diag([0, 0, 1, 1.])], []),
 ("U1^3", [np.diag([1, 0, 0, 0.]), np.diag([0, 1, 0, 0.]), np.diag([0, 0, 1, 0.])], []),
 ("Z4 clock", [], [Z]),
 ("Z4xZ4", [], [Z, X]),
 ("SU2 s=3/2", [Sx, Sy, Sz], []),
 ("SU2 qubitA", [np.kron(s, I2) for s in (sx, sy, sz)], []),
 ("SU2xU1", [np.kron(s, I2) for s in (sx, sy, sz)] + [np.kron(I2, sz)], []),
 ("SU2xSU2", [np.kron(s, I2) for s in (sx, sy, sz)] + [np.kron(I2, s) for s in (sx, sy, sz)], []),
 ("Sp4", None, []),
 ("SU4", [E for E in B4], []),
]
if __name__ == "__main__":
    print("usp(4) generator count:", len(sp4_gens()))
    for name, cont, disc in rows:
        if cont is None: cont = sp4_gens()
        print(f"{name:12s}", analyse(cont, disc), flush=True)
