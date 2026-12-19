"""Small dense check of the signed channel before and after fast-band projection."""
import numpy as np
from flint import ctx
from quarter import coeff
from two_rates import wall

I = np.eye(2)
X = I[::-1]
Z = np.diag([1., -1.])
Y = 1j*X@Z
K = np.kron
P = K(Z, Z)
beta1, beta2 = K(Y, I), K(Z, Y)


def path():
    d = np.eye(4)
    H = K(np.eye(3), K(-5*Z, d))
    for j, a in enumerate([K(X, I), K(Z, X)]):
        p, q = slice(8*j, 8*j+8), slice(8*j+8, 8*j+16)
        H[q, p] = np.block([[2*d, 4*a], [-6*a, 6*d]])
        H[p, q] = H[q, p].T
    E, T = np.linalg.eigh(H)
    W = T[:, :4]@T[:4, :4].T
    W /= np.linalg.norm(W[:, 0])
    assert np.linalg.norm(W.T@W-d) < 1e-12 and E[4]-E[0] > 1e-3
    return E-E[0], T, W


def channel(mix, g, gap, E, T, W):
    d = np.eye(8)
    L0, R0 = np.diag([0, 0, 1]), np.diag([1, 0, 0])
    def insert(terminal, turn):
        return {0: K(np.eye(3)-terminal, d),
                **{s: K(terminal, (d+s*turn)/2) for s in [-1, 1]}}
    left, right = insert(L0, K(X, P)), insert(R0, K(Y, np.eye(4)))
    def f(x, y):
        return g*float(coeff(x, y, 1)-mix*coeff(x, y, 0))
    raw = sum(f(x, y)*K(A, B) for x, A in left.items() for y, B in right.items())
    ext = g*np.sqrt(2)/7*K(K(np.eye(3)-L0, K(I, 1j*P@beta2)),
                          K(np.eye(3)-R0, K(-Z, beta1)))
    denom = (gap+E[:, None]+E[None, :]).reshape(-1, 1)
    def columns(O):
        return K(T, T).T@(O@K(W, W))
    R, S = columns(raw), columns(ext)
    def second(A, B):
        return -A.conj().T@(B/denom)
    return (second(R, R), second(S, S), second(S, R)+second(R, S))


def centered(M):
    return M-np.eye(len(M))*np.trace(M)/len(M)


def ring(n):
    # n cells here, with two bits apiece
    def put(A, site):
        return K(K(np.eye(4**site), A), np.eye(4**(n-site-1)))
    def bonds(A):
        B = K(A, np.eye(4**(n-2))).reshape((4,)*(2*n))
        def order(i):
            s = [(j-i) % n for j in range(n)]
            return s+[j+n for j in s]
        return sum(B.transpose(order(i)).reshape((4**n,)*2) for i in range(n))
    F = sum(put(1j*beta1@beta2, j) for j in range(n))+bonds(K(1j*beta2@P, beta1))
    E, V = np.linalg.eigh(F)
    r = 2**(n-1)
    assert E[r]-E[0] > 1e-3 and E[r-1]-E[0] < 1e-12
    G = V[:, :r]
    parity = np.diag([(-1)**j.bit_count() for j in range(4**n)])
    assert np.linalg.norm(parity@G-G) < 1e-12
    return G, bonds


def run():
    u, g2 = wall()
    g = np.sqrt(float(g2))
    E, T, W = path()
    R, S, mix = channel(u, g, 1., E, T, W)
    assert np.linalg.norm(centered(S)) < 1e-13
    assert np.linalg.norm(mix) > 1e-8
    PP = K(P, P)
    link = K(1j*beta2@P, beta1)
    even = (mix+PP@mix@PP)/2
    assert np.linalg.norm(even-link*np.vdot(link, even)/16) < 1e-13
    old, _, uncanceled = channel(0*u, np.sqrt(2), 1., E, T, W)
    # Old column 2q and new r q_* have identical joint determinants.
    assert np.linalg.norm(centered(R-old)) < 1e-12
    even = (uncanceled+PP@uncanceled@PP)/2
    assert np.linalg.norm(even-link*np.vdot(link, even)/16) > 1e-10
    for n in (3, 4):
        G, bonds = ring(n)
        def project(M):
            return np.linalg.norm(centered(G.conj().T@bonds(M)@G))
        assert project(R+S+mix-old) < 1e-12
        assert project(uncanceled) > 1e-10
        print(n, "cells, rank", G.shape[1], "signed return error < 1e-12",
              "original mixed obstruction", "%.5g" % project(uncanceled))


if __name__ == "__main__":
    ctx.prec = 200
    run()
