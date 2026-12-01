"""Path model with the birth node and the last spine node kept (finite Db), floats."""
import numpy as np
def T_path_full(n, Delta, D, Db, w=1.0, wt=1.0):
    # nodes: x=0 birth (tooth n) ... x=n-1 tooth 1, x=n root, x=n+q spine q (q=1..n)
    N = 2*n + 1
    h = np.zeros((N, N))
    for x in range(N):
        h[x, x] = Delta + (D if x < n else 0.0) + (Db if x in (0, 2*n) else 0.0)
    for x in range(N-1):
        h[x, x+1] = h[x+1, x] = -(wt if x < n else w)
    eps, phi = np.linalg.eigh(h); den = 1.0/(eps[:, None] + eps[None, :])
    tip, root = 0, n
    X = np.einsum('pa,a,qb,b,ab->pq', phi, phi[tip], phi, phi[root], den)
    T = np.zeros((n, n))
    for i in range(n):
        a = n + 1 + i
        ua = phi.T @ X[a, :]
        RU = np.einsum('pc,c,qd,d,cd->pq', phi, phi[a], phi, ua, den)
        for j in range(n):
            b = n + 1 + j
            T[i, j] = -2*np.dot(RU[:, b], X[:, b])
    return T
