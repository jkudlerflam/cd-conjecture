"""Check the limiting determinant and test the finite scalar inequalities."""
from math import comb
from itertools import product

import numpy as np
from flint import fmpq as Q, fmpq_mat as Mat

from model import Params, scalar, static


def pascal(n):
    L = Mat([[comb(i, j) for j in range(n)] for i in range(n)])
    C = Mat([[comb(i+j+1, j) for j in range(n)] for i in range(n)])
    N = Mat([[int(i == j or i+1 == j) for j in range(n)] for i in range(n)])
    last = Mat(n, n)
    last[n-2, n-1], last[n-1, n-2] = 1, -1
    assert C == L*N*L.transpose()
    assert last == L*last*L.transpose()
    z, h = Q(5, 4), Q(1, 10)
    actual = (C*z-C.transpose()*(1/z)+last*h).det()
    assert actual == ((z**(n+1)+z**(-n-1)) +
                      (h*(z+1/z)+h**2)*(z**(n-1)+z**(1-n)))/(z+1/z)


def scalar_test():
    par = Params(.5, 8., .25, .125)
    for m, l in product(range(1, 9), repeat=2):
        f = lambda k: static(k, par.rho)
        v = par.R*scalar(m, l, par)
        j = np.arange(m)
        col = (1+par.rho*j)/(par.rho*(2+par.rho*(m-1)))
        assert f(m)-2*par.a*(col@col)/par.R <= v <= f(m)+par.xi**2*f(l)
    # Rotation of the Q-wall at one site, arbitrary neighbour wall masks.
    from model import P, bond
    h = bond(1., 0, -2+2*par.a+2*par.R, par).reshape([7]*4)
    for left, right in product((True, False), repeat=2):
        # A bulk flank has five states, a missing flank is a spectator.
        dims = [5 if left else 1, 2, 5 if right else 1]
        I, _, J = map(np.eye, dims)
        X = np.zeros((np.prod(dims),)*2, complex)
        if left:
            X += np.kron(h[:5, P:, :5, P:].reshape(10, 10), J)
        if right:
            X += np.kron(I, h[P:, :5, P:, :5].reshape(10, 10))
        q = np.kron(np.kron(I, np.diag([0., 1.])), J)
        p = np.eye(len(X))-q
        c = q@X@p
        v, s = c+c.T.conj(), c-c.T.conj()
        hc = X-v
        # Only the direct second-order data block is tested. A physical
        # three-site slice contains half each flank energy and, for each
        # present flank, half the central excited-wall energy.
        comm = lambda a, b: a@b-b@a
        assert np.max(abs(comm(s, q)+v)) == 0
        d2 = comm(s, comm(s, v))/3 + comm(s, comm(s, hc))/2
        cost = (left*(par.a+2*par.R)+right*par.a)/2 + (left+right)**2/2
        assert abs(d2[0, 0]-cost) < 1e-14


if __name__ == '__main__':
    for size in (2, 4, 14, 16, 42, 46, 58):
        pascal(size)
    scalar_test()
    print('Pascal congruence, endpoint bounds and wall rotation passed')
