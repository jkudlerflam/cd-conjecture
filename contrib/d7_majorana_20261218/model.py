"""Literal seven-state bond, carrier matrices, scalar cost and Majorana transfer."""
from dataclasses import dataclass
import numpy as np
from scipy.linalg import solve_sylvester

ZERO, ONE, A, B, X, P, Q = range(7)
DATA = (ZERO, ONE)
HEADS = (A, B, X)
WALL = (P, Q)
CHARGE = np.array([0, 2, -1, 1, -1, 0, 1])


@dataclass(frozen=True)
class Params:
    w: float
    R: float
    rho: float
    xi: float
    a: float = 4.0


def bond(t, u, nu, par):
    """h in H=sum h. Energies of single sites are shared equally."""
    w, R, rho, a = par.w, par.R, par.rho, par.a
    lam = t**4
    chem = 2*lam + (nu-2*a-2*R)*lam**2
    site = np.array([0., 0., a, a+2*R, a+2*R, chem, chem+1/lam])
    diag = (site[:, None]+site[None, :])/2
    h = np.diag(diag.ravel()).astype(complex).reshape([7]*4)

    def add(x, y, z, v, amplitude):
        h[z, v, x, y] += amplitude
        h[x, y, z, v] += np.conj(amplitude)

    for b in DATA:
        add(A, b, b, A, -w*(-1)**b)
        add(X, b, b, X, -R*(-1)**b)
        add(B, b, b, B, -R)
        add(A, b, B, 1-b, t)
    for s in WALL:
        h[s, B, s, B] -= (1-rho)*R
        h[B, s, B, s] -= (1-rho)*R
    add(P, A, P, X, -1.)
    add(0, P, X, Q, 1.)
    add(B, P, 0, Q, -1j)
    add(P, 0, Q, A, 1.)
    add(P, B, Q, 0, par.xi)
    add(0, 1, 1, 0, 2j*u*lam**2*t**2)
    return h.reshape(49, 49)


def path(m, t):
    return t*(np.eye(m, k=1)+np.eye(m, k=-1))


def walkers(m, par):
    """The A,X tree (ordinary rail first) and the fast B path."""
    a, R, rho = par.a, par.R, par.rho
    h = np.zeros((2*m, 2*m))
    h[:m, :m] = a*np.eye(m)-path(m, par.w)
    h[m:, m:] = (a+2*R)*np.eye(m)-path(m, R)
    h[m, 0] = h[0, m] = -1.
    lap = -path(m, 1.)
    lap -= np.diag(lap.sum(axis=0))
    lap[0, 0] += rho
    lap[-1, -1] += rho
    return h, a*np.eye(m)+R*lap


def pair(h, b, x, y):
    v = np.zeros((len(h), len(b)))
    v[x, y] = 1.
    return solve_sylvester(h, b, v)


def scalar(m, l, par):
    if not m or not l:
        return 0.
    hl, bl = walkers(m, par)
    hr, br = walkers(l, par)
    return par.xi**2*pair(hl, br, -1, 0)[-1, 0] + pair(bl, hr, -1, 0)[-1, 0]


def transfer(n, par):
    """Two time orderings followed by the sum of the two adjoint source orientations."""
    m = n+2
    h, b = walkers(m, par)
    start = pair(h, b, -1, 0)
    finish = pair(b, h, -1, 0)
    result = np.zeros((n, n))
    for i in range(n):
        p = i+1
        # First convert the left head A->B. Then on the right B->A.
        v = np.zeros_like(b)
        v[p, :] = start[p, :]
        tmp = solve_sylvester(b, b, v)
        first = np.sum(tmp[:, :n]*finish[:, :n], axis=0)
        # Reverse time from the finish, first converting the left head B->A.
        v = np.zeros_like(h)
        v[p, :] = finish[p, :]
        tmp = solve_sylvester(h, h, v)
        second = np.sum(tmp[:, :n]*start[:, :n], axis=0)
        result[i, :] = 2*(first+second)
    return par.xi*result


def static(m, rho):
    return (1+rho*(m-1))/(rho*(2+rho*(m-1))) if m else 0.


def controls(n, par, h):
    m = n+2
    f = lambda k: static(k, par.rho)
    kappa = (1+par.xi**2)*(f(m+1)-f(m-1))/2
    margin = (1+par.xi**2)*(2*f(m)-f(m+1)-f(m-1))/2
    loss = (1+par.xi**2)*f(m)-par.R*scalar(m, m, par)
    nu = ((1+par.xi**2)*f(m)-loss-kappa*(m+1))/par.R
    scale = par.xi/(par.a*(m+1)*par.R*(2*par.rho*par.R)**2)
    u = scale*(par.w/(2*par.a))**(2*n-2)*h
    return u, nu, kappa, margin, loss
