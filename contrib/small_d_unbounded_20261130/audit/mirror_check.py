# Independent check of the mirror form (README eq. 2): with both carriers born at one junction,
# M_ab := -T_{n-a, b} should be a symmetric positive semidefinite (Gram) matrix.
import numpy as np, scipy.linalg as sl
def T_of(n, a, w):
    N = n + 1
    h = a*np.eye(N) - w*(np.eye(N, k=1) + np.eye(N, k=-1))
    I = np.eye(N)
    K = np.kron(h, I) + np.kron(I, h)
    e = lambda p: I[:, p]
    x = np.linalg.solve(K, np.kron(e(n), e(0)))
    T = np.zeros((N, N))
    for i in range(N):
        Ui = np.kron(np.outer(e(i), e(i)), I) @ x
        for j in range(N):
            Vj = np.kron(I, np.outer(e(j), e(j))) @ x
            T[i, j] = -2 * Ui @ np.linalg.solve(K, Vj)
    return T
for n in (4, 6, 8):
    for a in (2.1, 3.0, 6.0):
        T = T_of(n, a, 1.0)
        M = -T[::-1, :]
        asym = np.abs(M - M.T).max() / np.abs(M).max()
        ev = np.linalg.eigvalsh((M + M.T) / 2)
        S = (T + T.T) / 2; es = np.linalg.eigvalsh(S)
        print(f"n={n} a={a}: mirror asym {asym:.1e}  min eig/max {ev.min()/ev.max():.1e}  "
              f"sym(T) signature (+{(es>1e-14*abs(es).max()).sum()},-{(es<-1e-14*abs(es).max()).sum()})")
