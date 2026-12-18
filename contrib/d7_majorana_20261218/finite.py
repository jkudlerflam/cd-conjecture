"""Exact Gaussian coefficients by path cofactors and a small Lyapunov solve."""
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mat as Mat


def path(m, t, diag):
    z = Poly([0, 1])
    out = [Poly([1])]
    for j in range(m):
        p = (z+diag(j))*out[-1]
        if j:
            p -= t**2*out[-2]
        out.append(p)
    return out


def moments(q):
    d = q.degree()
    assert q[d] == 1
    system = Mat([[q[2*k-i] if 0 <= 2*k-i <= d else 0 for k in range(d)]
                  for i in range(d)])
    mu = system.solve(Mat(d, 1, [0]*(d-1)+[Q((-1)**(d-1), 2)]))
    return Mat([[0 if (i+j) % 2 else (-1)**i*mu[(i+j)//2, 0]
                 for j in range(d)] for i in range(d)])


def exact(n, w, R, rho, xi, a=4):
    m = n+2
    A = path(m, w, lambda j: a)
    X = path(m, R, lambda j: a+2*R)
    B = path(m, R, lambda j: a+R*(2+(rho-1)*(j in (0, m-1))))
    H = A[m]*X[m]-A[m-1]*X[m-1]
    q = H*B[m]
    G = moments(q)

    def rows(polys):
        assert all(p.degree() < q.degree() for p in polys)
        return Mat([[p[j] for j in range(q.degree())] for p in polys])

    left = [xi*R**(m-1)*w**(i+1)*A[m-i-2]*R**(m-2-i)*B[i+1] for i in range(n)]
    right = [w**j*A[m-1-j]*X[m]*R**j*B[m-1-j] for j in range(n)]
    T = 2*rows(left)*G*rows(right).transpose()
    x_end = A[m]*X[m-1]-A[m-1]*X[m-2]
    a_start = A[m-1]*X[m]
    F = (rows([(xi**2*x_end+a_start)*B[m]])*G*rows([B[m-1]*H]).transpose())[0, 0]
    f = lambda k: (1+rho*(k-1))/(rho*(2+rho*(k-1))) if k else Q(0)
    kappa = (1+xi**2)*(f(m+1)-f(m-1))/2
    margin = (1+xi**2)*(2*f(m)-f(m+1)-f(m-1))/2
    loss = (1+xi**2)*f(m)-R*F
    nu = F-kappa*(m+1)/R
    scale = xi*(w/(2*a))**(2*n-2)/(a*(m+1)*R*(2*rho*R)**2)
    return T, F, nu, margin, loss, scale


if __name__ == '__main__':
    from model import Params, transfer, scalar
    import numpy as np
    for n in range(1, 6):
        args = (Q(3, 4), Q(3), Q(1, 4), Q(1, 2))
        T, F, *_ = exact(n, *args)
        f = lambda x: int(x.p)/int(x.q)
        par = Params(*map(f, args))
        approx = np.array([[f(t) for t in row] for row in T.tolist()])
        err = np.max(abs(transfer(n, par)/approx-1))
        err2 = abs(scalar(n+2, n+2, par)-f(F))
        print(n, err, err2)
        assert err < 5e-5 and err2 < 1e-12
