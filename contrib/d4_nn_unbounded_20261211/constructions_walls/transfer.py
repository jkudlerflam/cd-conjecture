"""Leading-order two-carrier transfer T_ij for wall constructions (generic tool).

T_ij = -2 x^T (Pi^L_i (x) I) R2 (I (x) Pi^R_j) x,  x = R2 |sL, sR>,  R2 = (hL (x) I + I (x) hR)^{-1}
(the formula of contrib/d8_wall_band_20261204/DERIVATION.md, with arbitrary single-carrier
trees hL, hR, sources sL, sR and readout sites).  Bloch symbol H(k) = e^{ik} T + e^{-ik} T^T - e.
"""
import numpy as np

def chain(m, a, w, Dx=None, wx=1.0):
    """ordinary rail D_0..D_{m-1}: diag a, hop -w.  If Dx given, add express rail X_0..X_{m-1}
    (diag a+Dx, hop -wx) and switch D_0--X_0 (-1). Returns h, index maps."""
    if Dx is None:
        h = a*np.eye(m) - w*(np.eye(m, k=1)+np.eye(m, k=-1))
        return h
    h = np.zeros((2*m, 2*m))
    h[:m, :m] = a*np.eye(m) - w*(np.eye(m, k=1)+np.eye(m, k=-1))
    h[m:, m:] = (a+Dx)*np.eye(m) - wx*(np.eye(m, k=1)+np.eye(m, k=-1))
    h[0, m] = h[m, 0] = -1.0
    return h

def transfer(hL, sL, readL, hR, sR, readR):
    nL, nR = hL.shape[0], hR.shape[0]
    H2 = np.kron(hL, np.eye(nR)) + np.kron(np.eye(nL), hR)
    R2 = np.linalg.inv(H2)
    src = np.zeros(nL*nR); src[sL*nR+sR] = 1
    x = R2 @ src
    X = x.reshape(nL, nR)
    n = len(readL)
    T = np.zeros((n, n))
    for i, p in enumerate(readL):
        u = np.zeros((nL, nR)); u[p, :] = X[p, :]
        Ru = (R2 @ u.ravel()).reshape(nL, nR)
        for j, q in enumerate(readR):
            T[i, j] = -2*np.sum(Ru[:, q]*X[:, q])
    return T

def count_fermi(T, e, mu=None, nk=4001):
    n = T.shape[0]
    ks = np.linspace(0, 2*np.pi, nk, endpoint=False)
    D = np.diag(mu) if mu is not None else 0
    cnt = 0
    prev = None
    for k in list(ks)+[ks[0]]:
        H = np.exp(1j*k)*T + np.exp(-1j*k)*T.T + D - e*np.eye(n)
        neg = (np.linalg.eigvalsh(H) < 0).sum()
        if prev is not None:
            cnt += abs(neg-prev)
        prev = neg
    return cnt  # total number of zero crossings over the circle (= 2 x Fermi pairs if simple)

def endpoint_sig(T):
    ev = np.linalg.eigvalsh(T+T.T)
    return int((ev > 0).sum()-(ev < 0).sum())
