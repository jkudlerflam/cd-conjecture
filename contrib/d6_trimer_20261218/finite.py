"""Exact six-state return in the leading band. Uses the seven-state moment routine."""
from pathlib import Path

from flint import fmpq as Q, fmpq_mat as Mat

# Import under its own name to avoid the two modules named finite.
import importlib.util
base = Path(__file__).resolve().parents[1]/'d7_majorana_20261218'
spec = importlib.util.spec_from_file_location('d7_moments', base/'finite.py')
d7 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(d7)
path, moments = d7.path, d7.moments


def exact(n, w, R, rho, xi, a=4):
    """T, F, nu, slope, margin, deficit, minimum endpoint and u reference scale."""
    A = path(n, w, lambda i: a)
    X = path(n, R, lambda i: a+2*R)
    B = path(n+1, R, lambda i: a+R*(2+(rho-1)*(i in (0, n))))
    q = A[n]*X[n]*B[n+1]
    G = moments(q)

    def rows(polys):
        assert all(p.degree() < q.degree() for p in polys)
        return Mat([[p[j] for j in range(q.degree())] for p in polys])

    l = [xi*R**n*w**i*A[n-1-i]*R**(n-i)*B[i] for i in range(n)]
    r = [w**j*A[n-1-j]*X[n]*R**j*B[n-j] for j in range(n)]
    T = 2*rows(l)*G*rows(r).transpose()
    left = rows([(xi**2*X[n-1]*A[n]+A[n-1]*X[n])*B[n+1]])
    right = rows([B[n]*A[n]*X[n]])
    F = (left*G*right.transpose())[0, 0]
    f = lambda k: (1+xi**2)*(1+rho*k)/(rho*(2+rho*k))
    slope = (f(n+1)-f(n-1))/2
    margin = (2*f(n)-f(n+1)-f(n-1))/2
    loss = f(n)-R*F
    nu = (R*F-slope*(n+3))/(3*R)
    scale = xi*(w/(2*a))**(2*n-3)/(a*(n+1)*R**2*(rho*(2+rho*n))**2)
    return T, F, nu, slope, margin, loss, f(0), scale


def geometry(n, w, R, rho, xi):
    """Separate real path inverses for both transfer functions at sample frequencies."""
    import numpy as np
    a = 4.
    tridiag = lambda m, d, v: d*np.eye(m)-v*(np.eye(m,k=1)+np.eye(m,k=-1))
    A = tridiag(n, a, w)
    X = tridiag(n, a+2*R, R)
    B = tridiag(n+1, a+2*R, R)
    B[0,0] -= R*(1-rho)
    B[-1,-1] -= R*(1-rho)
    return A, X, B


if __name__ == '__main__':
    from scipy.integrate import quad_vec
    import numpy as np
    for n in range(1, 6):
        args = Q(3,4), Q(3), Q(1,4), Q(1,2)
        T, F, *_ = exact(n, *args)
        cast = lambda x: int(x.p)/int(x.q)
        w, R, rho, xi = map(cast, args)
        A, X, B = geometry(n, w, R, rho, xi)

        def integrand(omega):
            V, D, U = [np.linalg.inv(1j*omega*np.eye(len(m))+m) for m in [A, X, B]]
            l = xi*R*D[-1, 0]*V[0, :]*U[-1, :-1]
            r = V[0, :]*U[0, :-1]
            coeff = 2*np.outer(l, r.conj())
            scalar = (xi**2*D[-1, -1]+V[0, 0])*U[0, 0].conj()
            return np.append(coeff.ravel(), scalar).real/np.pi

        direct, _ = quad_vec(integrand, 0., np.inf, epsabs=1e-15, epsrel=1e-13)
        err = max(abs(direct/np.array([cast(t) for t in list(T.entries())+[F]])-1))
        assert err < 5e-10
        print(f'n={n} transfer and energy, maximum relative difference {err:.3g}')
