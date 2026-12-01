"""Leading transfer matrix of the literal seven-state bond (float exploration).
T_ij = -2 U_i^T R V_j, R=(H(x)1+1(x)H)^-1, H = a - w Adj(path_{n+1}), source |n,0>.
"""
import numpy as np

def path_modes(n, a, w=1.0):
    m = n + 1
    H = a*np.eye(m) - w*(np.eye(m, k=1) + np.eye(m, k=-1))
    eps, phi = np.linalg.eigh(H)   # phi[:,b]
    return eps, phi

def T_literal(n, a, w=1.0):
    eps, phi = path_modes(n, a, w)
    m = n + 1
    den = 1.0/(eps[:, None] + eps[None, :])          # 1/(eps_a+eps_b)
    # A[b,i] = sum_a phi_a(n) phi_a(i)/(eps_a+eps_b)
    A = np.einsum('a,ia,ab->bi', phi[n, :], phi, den)
    B = np.einsum('d,jd,cd->cj', phi[0, :], phi, den)
    T = -2*np.einsum('bi,ic,c,b,jb,cj,bc->ij', A, phi, phi[n, :], phi[0, :], phi, B, den, optimize=True)
    return T[:n, :n]

def T_direct(n, a, w=1.0):
    m = n + 1
    H = a*np.eye(m) - w*(np.eye(m, k=1) + np.eye(m, k=-1))
    K = np.kron(H, np.eye(m)) + np.kron(np.eye(m), H)
    R = np.linalg.inv(K)
    e = np.zeros(m*m); e[n*m + 0] = 1
    x = (R @ e).reshape(m, m)
    T = np.zeros((n, n))
    for i in range(n):
        U = np.zeros((m, m)); U[i, :] = x[i, :]
        RU = (R @ U.reshape(-1)).reshape(m, m)
        for j in range(n):
            T[i, j] = -2*np.dot(RU[:, j], x[:, j])
    return T

def count_fermi(T, M, nk=20001):
    """count sign changes of eigenvalues of H(k)=M+e^{ik}T+e^{-ik}T^H on a k grid (rough)."""
    n = T.shape[0]
    ks = np.linspace(-np.pi, np.pi, nk)
    prev = None; cnt = 0
    for k in ks:
        Hk = M + np.exp(1j*k)*T + np.exp(-1j*k)*T.conj().T
        npos = int((np.linalg.eigvalsh(Hk) > 0).sum())
        if prev is not None:
            cnt += abs(npos - prev)
        prev = npos
    return cnt

def unit_roots(T, M, tol=1e-7):
    """roots of det(T z^2 + M z + T^H) on the unit circle via companion linearisation."""
    n = T.shape[0]
    Z = np.zeros((n, n)); I = np.eye(n)
    A = np.block([[Z, I], [-T.conj().T, -M]])
    B = np.block([[I, Z], [Z, T]])
    import scipy.linalg as sl
    ev = sl.eigvals(A, B)
    ev = ev[np.isfinite(ev)]
    return ev

if __name__ == "__main__":
    T = T_literal(2, 2.0)
    print(T, [-4071/1404928, -1367/702464, -12343/702464, -9/1024])
    print(np.abs(T_literal(4, 2.3) - T_direct(4, 2.3)).max())
