"""Adversary check of counting M1 (modulated charges freeze NN chains). Own code.
(a) dimension of real space of Hermitian bonds h (d=4) with [sum_i h_{i,i+1}, Q] = 0 on a ring,
    Q = sum_j w^j q_j, for Hermitian q (M1 hypothesis) and for NON-Hermitian q (ladder operator),
(b) explicit non-frozen spiral counterexample to the 'any periodic modulation freezes' corollary:
    Hermitian charge Q = sum_j (cos(th j) Sx_j + sin(th j) Sy_j) conserved by a translation-invariant NN chain."""
import numpy as np
from sp4ops import Sx, Sy, Sz, Sp, Sm, SWAP, proj
from scipy.linalg import expm, null_space
rng = np.random.default_rng(7)
d = 4
def site_op(o, j, L):
    out = np.array([[1.0]])
    for k in range(L):
        out = np.kron(out, o if k == j else np.eye(d))
    return out
def bond_op(h, i, L):
    # h on sites (i, i+1 mod L)
    j = (i + 1) % L
    H = np.zeros((d ** L, d ** L), complex)
    h4 = h.reshape(d, d, d, d)
    # build via basis action
    dims = [d] * L
    for idx in range(d ** L):
        digs = list(np.unravel_index(idx, dims))
        a, b = digs[i], digs[j]
        for a2 in range(d):
            for b2 in range(d):
                amp = h4[a2, b2, a, b]
                if amp != 0:
                    dd = digs.copy(); dd[i] = a2; dd[j] = b2
                    H[np.ravel_multi_index(dd, dims), idx] += amp
    return H
def herm_basis():
    B = []
    for a in range(16):
        for b in range(16):
            E = np.zeros((16, 16), complex)
            if a == b: E[a, a] = 1; B.append(E)
            elif a < b:
                E[a, b] = 1; E[b, a] = 1; B.append(E.copy())
                E = np.zeros((16, 16), complex); E[a, b] = 1j; E[b, a] = -1j; B.append(E)
    return B
HB = herm_basis()
def sol_dim(q, w, L):
    Q = sum(w ** j * site_op(q, j, L) for j in range(L))
    cols = []
    for E in HB:
        H = sum(bond_op(E, i, L) for i in range(L))
        C = H @ Q - Q @ H
        cols.append(np.concatenate([C.real.ravel(), C.imag.ravel()]))
    A = np.array(cols).T
    return 256 - np.linalg.matrix_rank(A, tol=1e-8)
if __name__ == "__main__":
    import sys
    L = 3; w = np.exp(2j * np.pi / L)
    qh = rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)); qh = qh + qh.conj().T
    print("Hermitian generic q, L=3, w=e^{2pi i/3}: dim =", sol_dim(qh, w, L), "(M1 predicts 28 = 16+12? see README)")
    print("q = Sz, L=3:", sol_dim(Sz, w, L))
    print("q = S^- (non-Hermitian ladder), L=3:", sol_dim(Sm, w, L), "; uniform S^- (w=1):", sol_dim(Sm, 1.0, L))
    # (b) spiral counterexample, any L, theta = 2 pi / L
    for L in (3, 4, 5):
        th = 2 * np.pi / L
        R = expm(-1j * th * Sz)
        hX = SWAP.astype(complex)   # SU(4)-swap; also try spin-3/2 Heisenberg
        hH = (np.kron(Sx, Sx) + np.kron(Sy, Sy) + np.kron(Sz, Sz)).astype(complex)
        for name, h0 in (("Heisenberg S=3/2", hH), ("Sp4 P+K/3", (SWAP + 4 * proj[0] / 3).astype(complex))):
            U2 = np.kron(np.eye(4), R)
            h = U2 @ h0 @ U2.conj().T
            H = sum(bond_op(h, i, L) for i in range(L))
            Q = sum(np.cos(th * j) * site_op(Sx, j, L) + np.sin(th * j) * site_op(Sy, j, L) for j in range(L))
            Q1 = site_op(Sx, 0, L)
            print(f"L={L} spiral {name}: ||[H,Q]|| = {np.abs(H@Q-Q@H).max():.1e}, "
                  f"||[H,Sx_0]|| = {np.abs(H@Q1-Q1@H).max():.2f} (nonzero: local q NOT conserved), "
                  f"bond hermitian {np.allclose(h,h.conj().T)}")
