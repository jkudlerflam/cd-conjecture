"""Referee ED library (independent of the authors' scripts).

Spin-1/2 ring, basis bit b=0 is spin up (Z=+1), b=1 is spin down.
General two-site bond h (4x4, basis |b_i b_j> with index 2*b_i+b_j) on a ring
H_N = sum_{x=1}^N h_{x,x+1}, sites mod N. For N=2 both oriented terms are kept.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
from scipy.optimize import minimize

X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def xyz_bond(J):
    Jx, Jy, Jz = J
    return Jx*np.kron(X, X) + Jy*np.kron(Y, Y) + Jz*np.kron(Z, Z)


def ring_matrix(h, N, real=None):
    """Sparse ring Hamiltonian for a general 4x4 bond h."""
    dim = 1 << N
    s = np.arange(dim, dtype=np.int64)
    rows, cols, vals = [], [], []
    hr = np.asarray(h)
    if real is None:
        real = np.allclose(hr.imag, 0)
    for x in range(N):
        i, j = x, (x+1) % N
        # bit of site i: position N-1-i (site 0 is most significant)
        pi_, pj = N-1-i, N-1-j
        bi = (s >> pi_) & 1
        bj = (s >> pj) & 1
        col = 2*bi+bj
        base = s & ~((1 << pi_) | (1 << pj))
        for row in range(4):
            ri, rj = row >> 1, row & 1
            amp = hr[row, col]
            mask = np.abs(amp) > 0
            if not mask.any():
                continue
            new = base | (ri << pi_) | (rj << pj)
            rows.append(new[mask]); cols.append(s[mask]); vals.append(amp[mask])
    rows = np.concatenate(rows); cols = np.concatenate(cols); vals = np.concatenate(vals)
    if real:
        vals = vals.real
    return sp.csr_matrix((vals, (rows, cols)), shape=(dim, dim))


def parity_sectors(N):
    s = np.arange(1 << N)
    pop = np.array([bin(v).count('1') for v in s]) if N <= 12 else \
        np.unpackbits(s.astype('>u4').view(np.uint8).reshape(-1, 4), axis=1).sum(1)
    return [np.where(pop % 2 == 0)[0], np.where(pop % 2 == 1)[0]]


_PAR = {}


def lowest(Hs, k=1):
    n = Hs.shape[0]
    if n <= 600:
        return np.linalg.eigvalsh(Hs.toarray())[:k]
    v = eigsh(Hs, k=k, which='SA', tol=1e-12, return_eigenvectors=False)
    return np.sort(v)


def ring_energy(h, N, use_parity=None):
    """Ground energy of the ring. use_parity: block by Z-parity (valid if h commutes with ZZ)."""
    H = ring_matrix(h, N)
    if use_parity is None:
        P = np.kron(Z, Z)
        use_parity = np.allclose(P @ h @ P, h)
    if not use_parity:
        return lowest(H)[0]
    if N not in _PAR:
        _PAR[N] = parity_sectors(N)
    es = []
    for idx in _PAR[N]:
        es.append(lowest(H[idx][:, idx])[0])
    return min(es)


def M_gauge(h, starts=6, seed=0):
    """Gauge-optimized half spread: min over Hermitian o of (lmax-lmin)/2 of h + o x 1 - 1 x o.
    Convex in o; o parametrized by Pauli coefficients (identity part cancels)."""
    rng = np.random.default_rng(seed)
    def f(c):
        o = c[0]*X+c[1]*Y+c[2]*Z
        w = np.linalg.eigvalsh(h + np.kron(o, I2) - np.kron(I2, o))
        return (w[-1]-w[0])/2
    best = f(np.zeros(3))
    for t in range(starts):
        c0 = np.zeros(3) if t == 0 else rng.normal(size=3)*np.abs(h).max()
        r = minimize(f, c0, method='Nelder-Mead',
                     options=dict(xatol=1e-12, fatol=1e-13, maxiter=20000))
        best = min(best, r.fun)
    return best


def Q(h, L, M=None):
    if M is None:
        M = M_gauge(h)
    return L*(ring_energy(h, 2*L)-2*ring_energy(h, L))/M
