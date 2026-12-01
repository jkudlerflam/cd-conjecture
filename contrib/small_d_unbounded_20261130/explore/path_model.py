"""Limiting 'wall-walker' model (floats): each charged walker lives on one path
   tip(tooth n-1) ... tooth 1 - root - spine 1 ... spine n-1
tooth nodes cost Delta+D, hop wt; root/spine cost Delta, hop w; conversion of bit i at spine node i+1.
Walker 1 starts at the tip, walker 2 at the root.  T_ij = -2 U_i^T R V_j, m=n-1 active bits."""
import numpy as np
def single(n, Delta, D, w=1.0, wt=1.0):
    N = 2*n - 1
    h = np.zeros((N, N))
    for x in range(N):
        h[x, x] = Delta + (D if x < n-1 else 0.0)
    for x in range(N-1):
        h[x, x+1] = h[x+1, x] = -(wt if x < n-1 else w)
    return h
def T_path(n, Delta, D, w=1.0, wt=1.0, normalize=True):
    h = single(n, Delta, D, w, wt); N = h.shape[0]; m = n-1
    eps, phi = np.linalg.eigh(h)
    den = 1.0/(eps[:, None] + eps[None, :])
    tip, root = 0, n-1
    # X[p,q] = sum_ab phi_a(p)phi_a(tip) phi_b(q) phi_b(root)/(eps_a+eps_b)
    X = np.einsum('pa,a,qb,b,ab->pq', phi, phi[tip], phi, phi[root], den)
    T = np.zeros((m, m))
    for i in range(m):
        a = n + i
        # U_i = row a of X (walker1 at a): vector over q ; apply R: (R U)[p,q] = sum_cd phi_c(p)phi_c(a) phi_d(q) (phi_d . X[a,:])/(eps_c+eps_d)
        ua = phi.T @ X[a, :]                      # coefficients in d
        RU = np.einsum('pc,c,qd,d,cd->pq', phi, phi[a], phi, ua, den)
        for j in range(m):
            b = n + j
            T[i, j] = -2*np.dot(RU[:, b], X[:, b])
    if normalize: T = T/np.abs(T).max()
    return T
def gram_limit(n, Delta, w=1.0):
    """D->infinity limit: both walkers start at the root of the bare spine path (n nodes)."""
    m = n-1; N = n
    h = Delta*np.eye(N) - w*(np.eye(N, k=1)+np.eye(N, k=-1))
    eps, phi = np.linalg.eigh(h); den = 1.0/(eps[:, None]+eps[None, :])
    X = np.einsum('pa,a,qb,b,ab->pq', phi, phi[0], phi, phi[0], den)
    G = np.zeros((m, m))
    for i in range(m):
        a = i+1; ua = phi.T @ X[a, :]
        RU = np.einsum('pc,c,qd,d,cd->pq', phi, phi[a], phi, ua, den)
        for j in range(m):
            G[i, j] = 2*np.dot(RU[:, j+1], X[:, j+1])
    return G
if __name__ == "__main__":
    np.set_printoptions(linewidth=200, precision=4)
    for n in (3, 5, 8, 12):
        for Delta in (2.2, 3.0, 6.0):
            G = gram_limit(n, Delta); ev = np.linalg.eigvalsh(G)
            print(f"n={n} Delta={Delta}: Gram sym err {abs(G-G.T).max():.1e}  eig ratio max/min {ev[-1]/ev[0]:.3e}  min>0 {ev[0]>0}")
            for D in (5.0, 50.0, 500.0):
                T = T_path(n, Delta, D); S = (T+T.T)/2; A = (T-T.T)/2
                es = np.linalg.eigvalsh(S)
                Gn = -G/np.abs(G).max()
                print(f"    D={D}: |T+G|max {abs(T-Gn).max():.2e} |A|/|S| {np.linalg.norm(A)/np.linalg.norm(S):.2e}  sym(T) neg-def {bool(es[-1]<0)} (max eig {es[-1]:.2e})")
