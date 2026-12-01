"""Exact (rational) leading transfer matrix of the wall-walker bond in the inert-wall limit.

Each charged walker lives on one path (README eq. (4)):
    tooth n-1, ..., tooth 1, root, spine 1, ..., spine n-1
tooth nodes: energy Delta+D, hop wt (the non-converting transit rail, typing L^b C R^(n-b));
root and spine nodes: energy Delta, hop w (typing R^q C R^(n-q)); bit i (0<=i<=n-2) is converted
on spine node i+1.  Walker 1 (left cell) starts at the tooth tip, walker 2 (right cell) at the root.
    T_ij = -2 U_i^T R V_j,   R = (h x 1 + 1 x h)^(-1),  x = R|tip,root>,
    U_i = (P_(i+1) x 1) x,  V_j = (1 x P_(j+1)) x.                                   README eq. (5)
All arithmetic is exact (fractions.Fraction); the Sylvester equations are solved by banded
Gaussian elimination without pivoting (the Kronecker sum is symmetric positive definite).
"""
from fractions import Fraction as F

def path_matrix(n, Delta, D, w=F(1), wt=F(1), tooth=True):
    """Returns (h, tip, root, [conversion nodes]) as dense list-of-lists of Fractions."""
    m = n - 1
    if tooth:
        N = 2*n - 1; root = n - 1
        h = [[F(0)]*N for _ in range(N)]
        for x in range(N):
            h[x][x] = F(Delta) + (F(D) if x < root else F(0))
        for x in range(N-1):
            h[x][x+1] = h[x+1][x] = -(F(wt) if x < root else F(w))
        return h, 0, root, [root + 1 + i for i in range(m)]
    N = n; h = [[F(0)]*N for _ in range(N)]
    for x in range(N):
        h[x][x] = F(Delta)
        if x + 1 < N: h[x][x+1] = h[x+1][x] = -F(w)
    return h, 0, 0, [1 + i for i in range(m)]

class Sylvester:
    """Solves h Y + Y h = C exactly for a symmetric tridiagonal h (banded LDL^T of the Kronecker sum)."""
    def __init__(self, h):
        N = len(h); self.N = N; M = N*N; bw = N
        self.bw = bw
        # band storage of the lower triangle: A[r][d] = K[r][r-d], d=0..bw
        A = [[F(0)]*(bw+1) for _ in range(M)]
        for p in range(N):
            for q in range(N):
                r = p*N + q
                A[r][0] = h[p][p] + h[q][q]
                if q > 0: A[r][1] = h[q][q-1]
                if p > 0: A[r][N] = h[p][p-1]
        # LDL^T in band
        Dg = [F(0)]*M
        for j in range(M):
            s = A[j][0]
            for d in range(1, min(bw, j)+1):
                s -= A[j][d]*A[j][d]*Dg[j-d]
            if s <= 0: raise ValueError('Kronecker sum is not positive definite')
            Dg[j] = s
            for i in range(j+1, min(M, j+bw+1)):
                d0 = i - j
                t = A[i][d0]
                for d in range(d0+1, min(bw, i)+1):
                    k = i - d
                    if j - k <= bw and k >= 0 and j - k >= 1:
                        t -= A[i][d]*A[j][j-k]*Dg[k]
                A[i][d0] = t/s
        self.L = A; self.Dg = Dg; self.M = M
    def solve(self, C):
        N, M, bw, L, Dg = self.N, self.M, self.bw, self.L, self.Dg
        y = [C[p][q] for p in range(N) for q in range(N)]
        for i in range(M):
            s = y[i]
            for d in range(1, min(bw, i)+1):
                if L[i][d] != 0: s -= L[i][d]*y[i-d]
            y[i] = s
        for i in range(M): y[i] = y[i]/Dg[i]
        for i in range(M-1, -1, -1):
            s = y[i]
            for d in range(1, min(bw, M-1-i)+1):
                if L[i+d][d] != 0: s -= L[i+d][d]*y[i+d]
            y[i] = s
        return [[y[p*N+q] for q in range(N)] for p in range(N)]

def transfer(n, Delta, D=None, w=F(1), wt=F(1)):
    """Exact T (m x m, m=n-1).  D=None gives the D->infinity Gram matrix Gamma = -T with both walkers at the root."""
    h, tip, root, conv = path_matrix(n, Delta, D if D is not None else 0, w, wt, tooth=(D is not None))
    N = len(h); m = n - 1
    S = Sylvester(h)
    E = [[F(0)]*N for _ in range(N)]; E[tip][root] = F(1)
    X = S.solve(E)
    # residual check of the first solve (exact)
    for p in range(N):
        for q in range(N):
            r = sum(h[p][k]*X[k][q] for k in range(N) if h[p][k] != 0) + sum(X[p][k]*h[k][q] for k in range(N) if h[k][q] != 0)
            assert r == E[p][q]
    T = [[F(0)]*m for _ in range(m)]
    for i in range(m):
        a = conv[i]
        C = [[X[p][q] if p == a else F(0) for q in range(N)] for p in range(N)]
        Y = S.solve(C)
        for j in range(m):
            b = conv[j]
            T[i][j] = -2*sum(Y[p][b]*X[p][b] for p in range(N))
    return T

def ldl_pivots(A):
    """Exact LDL^T pivots of a symmetric rational matrix (no pivoting)."""
    n = len(A); A = [row[:] for row in A]; piv = []
    for j in range(n):
        d = A[j][j]; piv.append(d)
        if d == 0: return piv
        for i in range(j+1, n):
            f = A[i][j]/d
            if f != 0:
                for k in range(j, n): A[i][k] -= f*A[j][k]
    return piv

if __name__ == "__main__":
    import sys, time
    for n in (3, 4, 5):
        t0 = time.time()
        G = [[-x for x in row] for row in transfer(n, F(21, 10))]
        sym = all(G[i][j] == G[j][i] for i in range(n-1) for j in range(n-1))
        piv = ldl_pivots(G)
        T = transfer(n, F(21, 10), F(20))
        S = [[-(T[i][j]+T[j][i])/2 for j in range(n-1)] for i in range(n-1)]
        print(n, 'Gram symmetric', sym, 'pivots>0', all(p > 0 for p in piv), 'finite-D -sym(T) pivots>0', all(p > 0 for p in ldl_pivots(S)),
              'T00', float(T[0][0]), 'asym', float((T[0][1]-T[1][0])/T[0][1]) if n > 2 else None, '%.1fs' % (time.time()-t0))
