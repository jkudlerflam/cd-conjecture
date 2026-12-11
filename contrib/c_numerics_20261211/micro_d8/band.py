"""Float version of the leading logical band (DERIVATION.md / check_finite.py)."""
import numpy as np


def carrier(m, D, a, w, termination=0.0):
    N = 2*m
    h = np.zeros((N, N))
    for j in range(N):
        h[j, j] = a + (D if j >= m else 0)
    h[m, m] += termination
    for start, hop in ((0, w), (m, 1.0)):
        for j in range(start, start+m-1):
            h[j, j+1] = h[j+1, j] = -hop
    h[0, m] = h[m, 0] = -1
    return h


def transfer(n, D, a=4.0, w=0.125, termination=0.0):
    """T_ij in units of lambda^2 g^2 (H_eff = l^2 g^2 sum_j c_j^dag T c_{j+1} + h.c.)."""
    h = carrier(n+2, D, a, w, termination)
    N = h.shape[0]
    I = np.eye(N)
    pair = np.kron(h, I) + np.kron(I, h)
    src = np.zeros(N*N); src[(N-1)*N] = 1
    x = np.linalg.solve(pair, src)
    L = np.zeros((N*N, n)); R = np.zeros((N*N, n))
    for b in range(n):
        for o in range(N):
            l, r = (b+1)*N+o, o*N+b
            L[l, b] = x[l]; R[r, b] = x[r]
    return -2*L.T @ np.linalg.solve(pair, R)


def fermi_points(T, level=0.0, nk=200001):
    ks = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    n = T.shape[0]
    ev = np.array([np.linalg.eigvalsh(np.exp(1j*k)*T+np.exp(-1j*k)*T.T - level*np.eye(n)) for k in ks])
    pts = []
    for b in range(n):
        s = np.sign(ev[:, b])
        idx = np.nonzero(s != np.roll(s, -1))[0]
        for i in idx:
            j = (i+1) % nk
            k0 = ks[i] - ev[i, b]*(ks[1]-ks[0])/(ev[j, b]-ev[i, b])
            pts.append((b, k0, (ev[j, b]-ev[i, b])/(ks[1]-ks[0])))
    return pts, ks, ev


def open_chain_h(T, N):
    n = T.shape[0]
    H = np.zeros((n*N, n*N))
    for j in range(N-1):
        H[j*n:(j+1)*n, (j+1)*n:(j+2)*n] = T
        H[(j+1)*n:(j+2)*n, j*n:(j+1)*n] = T.T
    return H


def free_entropies(H, nf=None, n=1):
    """Entanglement entropies at every bond of a quadratic open chain (sites ordered)."""
    e, v = np.linalg.eigh(H)
    if nf is None:
        nf = int(np.sum(e < 0))
    C = v[:, :nf] @ v[:, :nf].conj().T
    S = []
    for l in range(1, H.shape[0]):
        z = np.linalg.eigvalsh(C[:l, :l]).clip(1e-15, 1-1e-15)
        S.append(float(-np.sum(z*np.log(z)+(1-z)*np.log(1-z))))
    return np.array(S), e
