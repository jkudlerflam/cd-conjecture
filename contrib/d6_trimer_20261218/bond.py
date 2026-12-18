"""Six physical states. Each matrix acts on one directed bond in lexicographic order."""
from dataclasses import dataclass
from itertools import product
import numpy as np

ZERO, ONE, A, B, X, W = range(6)
DATA = ZERO, ONE
HEADS = A, B, X


@dataclass(frozen=True)
class Controls:
    w: float
    R: float
    rho: float
    xi: float
    a: float = 4.


def terms(par):
    """Matrices before the powers of the small parameter are inserted."""
    w, R, rho, xi = par.w, par.R, par.rho, par.xi
    out = {}

    def new(name):
        out[name] = np.zeros([6]*4, dtype=complex)
        return out[name]

    def edge(bond, x, y, z, v, amp):
        bond[z, v, x, y] += amp
        bond[x, y, z, v] += np.conj(amp)

    U = new('CC')
    for i, j in product(HEADS, repeat=2):
        U[i, j, i, j] = 1.
    D = new('penalty')
    D[W, X, W, X] = D[A, W, A, W] = 1.
    walk = new('walk')
    onsite = np.array([0., 0., par.a, par.a+2*R, par.a+2*R, 0.])
    for i, j in product(range(6), repeat=2):
        walk[i, j, i, j] = (onsite[i]+onsite[j])/2
    walk[W, B, W, B] -= (1-rho)*R
    walk[B, W, B, W] -= (1-rho)*R
    for b in DATA:
        edge(walk, A, b, b, A, -w*(-1)**b)
        edge(walk, X, b, b, X, -R*(-1)**b)
        edge(walk, B, b, b, B, -R)
    conv = new('read')
    for b in DATA:
        edge(conv, A, b, B, 1-b, 1.)
    edge(new('switch'), W, X, W, A, -1.)
    new('counter')[W, A, W, A] = 1.
    port = new('bridge')
    edge(port, A, W, W, B, xi)
    edge(port, W, X, B, W, 1j)
    edge(new('emit'), W, W, X, A, 1.)
    edge(new('exchange'), 0, 1, 1, 0, 2j)
    wall = new('wall')
    wall[W, :, W, :] += np.eye(6)/2
    wall[:, W, :, W] += np.eye(6)/2
    new('pair')[W, W, W, W] = 1.
    return out


def bond(t, u, nu, par):
    """Return the repeated 36 by 36 Hermitian matrix. h=R^2 is tied."""
    R, h = par.R, par.R**2
    k, D, U = t**-3, t**-6, t**-13
    tau = (k*h/U)**2
    mu = 2*k*k*D/U**2 + tau*nu
    J = k*k/U-(4*D+2*par.a+2*R)*k*k/U**2
    coeff = dict(CC=U, penalty=D, walk=1., read=t, switch=k,
                 counter=1., bridge=h, emit=k, exchange=u*tau*t**5,
                 wall=mu, pair=J)
    mats = terms(par)
    assert coeff.keys() == mats.keys()
    return sum(coeff[name]*mat for name, mat in mats.items()).reshape(36, 36)


def charge(word):
    """For even material and even head count this is cyclically well-defined."""
    j = 0
    s = 0
    for x in word:
        if x in HEADS:
            s += 2*j + (1 if x != B else -1)
        elif x == ONE:
            s += 2
        if x not in DATA:
            j += 1
    return s % 4
