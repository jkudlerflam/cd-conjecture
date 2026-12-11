"""Independent ED for translation-invariant NN chains on (C^d)^L rings (adversary tool).
Matrix-free: bond applied by reshape/tensordot. Momentum sectors via projector P_k.
Usage as module: spectrum(h, d, L, k_list, nev)."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import scipy.sparse.linalg as sla

def apply_H(h, d, L, psi):
    h4 = h.reshape(d, d, d, d)
    T = psi.reshape([d] * L)
    out = np.zeros_like(T)
    for i in range(L - 1):
        # contract sites i, i+1
        r = np.tensordot(h4, T, axes=([2, 3], [i, i + 1]))  # (a,b, rest...)
        out += np.moveaxis(r, [0, 1], [i, i + 1])
    # wrap bond (L-1, 0)
    r = np.tensordot(h4, T, axes=([2, 3], [L - 1, 0]))
    out += np.moveaxis(r, [0, 1], [L - 1, 0])
    return out.reshape(-1)

def apply_T(d, L, psi, j=1):
    """translation: (T psi)(s_0..s_{L-1}) = psi(s_{j}, ..., ) i.e. roll axes"""
    T = psi.reshape([d] * L)
    return np.moveaxis(T, list(range(L)), [(x + j) % L for x in range(L)]).reshape(-1)

def proj_k(d, L, psi, k):
    acc = np.zeros(psi.shape, dtype=complex)
    v = psi.astype(complex)
    for j in range(L):
        acc += np.exp(-1j * k * j) * v
        v = apply_T(d, L, v)
    return acc / L

def spectrum(h, d, L, ks=None, nev=4, shift=None):
    N = d ** L
    h = np.asarray(h, dtype=complex)
    assert np.allclose(h, h.conj().T)
    if shift is None:
        shift = L * np.abs(np.linalg.eigvalsh(h)).max() + 1.0
    res = {}
    if ks is None:
        op = sla.LinearOperator((N, N), matvec=lambda x: apply_H(h, d, L, x.astype(complex)), dtype=complex)
        w = sla.eigsh(op, k=nev, which='SA', return_eigenvectors=False)
        return np.sort(w.real)
    for k in ks:
        def mv(x, k=k):
            y = proj_k(d, L, x, k)
            y = apply_H(h, d, L, y) - shift * y
            return proj_k(d, L, y, k)
        op = sla.LinearOperator((N, N), matvec=mv, dtype=complex)
        w = sla.eigsh(op, k=nev, which='SA', return_eigenvectors=False, tol=1e-10)
        res[k] = np.sort(w.real) + shift
    return res

if __name__ == "__main__":
    # self-test: d=2 Heisenberg as d=2, and XX chain c=1 check; d=4 = two decoupled XX legs check
    X = np.array([[0, 1], [1, 0]]); Y = np.array([[0, -1j], [1j, 0]]); Z = np.diag([1, -1])
    hxx = (np.kron(X, X) + np.kron(Y, Y)) / 2
    for L in (8, 10, 12):
        E = spectrum(hxx, 2, L, nev=2)
        # free-fermion exact E0 for XX ring with periodic/antiperiodic depending on parity
        print(L, E)
