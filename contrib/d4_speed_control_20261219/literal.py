"""Check the in-cell matrix against every column of a gauged spin path."""
from functools import reduce
import numpy as np
from split import C, ctx, skew, polys


def check(n):
    h, mass, field = (34, 32, -24, 48), -13, 1
    I = np.eye(2)
    X, Z = I[::-1], np.diag([1., -1.])
    Y = 1j*X@Z
    kron = lambda *args: reduce(np.kron, args)
    N = 2**n
    data = np.eye(N)
    alpha = [kron(*([Z]*i + [X] + [I]*(n-1-i))) for i in range(n)]
    bond = [kron(*([I]*i + [Y, X] + [I]*(n-2-i))) for i in range(n-1)]
    K = np.zeros((2*N*(n+1),)*2)
    J = [slice(2*N*i, 2*N*(i+1)) for i in range(n+1)]
    a, b, c, d = h
    for j in range(n+1):
        K[J[j], J[j]] = kron(mass*Z+(2*j-n)*field*I, data)
        if j > 0:
            u = alpha[j-1]
            step = np.block([[a*data, b*u], [c*u, d*data]])
            K[J[j], J[j-1]] = step
            K[J[j-1], J[j]] = step.T
    w, V = np.linalg.eigh(K)
    B, e = C.transfer(n, h, mass, field)
    assert abs(w[0]-float(e)) < 1e-10 and w[N]-w[N-1] > 1
    V = V[:, :N]@V[:N, :N].T
    V /= np.linalg.norm(V[:, 0])
    assert np.linalg.norm(V.T@V-data) < 1e-10
    H = np.zeros((N, N), complex)
    for j, sl in enumerate(J):
        A = sum((t for i, t in enumerate(bond, 1) if j != i), np.zeros_like(H))
        H += V[sl].T@kron(I, A)@V[sl]
    M = skew(n, h, mass, field, e)
    T = sum(1j*float(M[i, k])*alpha[i]@alpha[k] for i in range(n) for k in range(i+1, n))
    err = np.max(abs(H-T))
    print('n', n, 'spin entry error', '%.3g' % err)
    assert err < 1e-10
    q, d = polys(B, M/17)
    A = lambda R: np.array(R.tolist(), float)
    F = A(B)
    for k in [0.2, 0.63, 1.4, 1.81, 2.28, 2.7]:
        x = np.cos(k)
        p = np.exp(-1j*k)
        R = 0.5j*(p*F-p.conjugate()*F.T+A(M)/17)
        vals = np.linalg.eigvalsh(R)
        assert abs(float(q(x))/np.prod(vals)-1) < 1e-8
        adj = sum(np.linalg.det(np.delete(np.delete(R, j, 0), j, 1)) for j in range(n))
        assert abs(float(d(x))*np.sin(k)/adj-1) < 1e-8


if __name__ == '__main__':
    ctx.prec = 640
    for n in (2, 4, 6):
        check(n)
