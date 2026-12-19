"""Rational joint determinants and a direct check of the simpler source."""
from fractions import Fraction as F
from itertools import product


def coeff(x, y, second):
    # The two rows use p and sqrt(2) q on the returning side.
    if x == y == 0:
        return F(4, 7) if second else F(1)
    a, b = (1+F(s, 2) if s else F(0) for s in (x, y))
    u = (1/(a+F(1, 2))+1/(b+F(1, 2)))/16
    h = F(3, 2)+a+b-u
    f = u*u/(h*h-F(1, 4))
    d = F(3, 2)-u-f*h
    return (d-(f+second)/2)/(d*d-(1+f*f)/4)


def det(second):
    def joint(i, j):
        def f(x, y):
            return coeff(x, y, second)
        return sum(x**i*y**j*(f(x, y)-f(x, 0)-f(0, y)+f(0, 0))
                   for x, y in product((1, -1), repeat=2))/4
    return (joint(0, 0)*joint(1, 1)-joint(1, 0)*joint(0, 1))/(1+second)


def direct():
    import sys
    from pathlib import Path
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"d4_domain_reader_20261219"))
    from junction import I, X, Y, V, both, place, bad, cost, p as heads
    Q = np.diag(np.exp(1j*np.pi*np.array([-1, 1])/8))
    U, W = both(Q, I), both(I, Q)
    A, B = U@bad@U.conj().T, W@cost@W.conj().T/2
    assert np.allclose(B, (np.eye(4)+both(X, Y))/4)
    rt = np.sqrt(2.)
    p = np.exp(1j*np.pi*np.array([-1, 1])/4)/rt
    q = np.ones(2)/rt
    allowed = W@np.array([[1, 0], [0, 1], [0, -np.exp(-1j*np.pi/4)],
                          [-np.exp(1j*np.pi/4), 0]])/rt
    assert np.linalg.norm(B@allowed) < 1e-14
    source = rt*U@V@np.column_stack([p, q, np.zeros((2, 2))])@W.conj().T
    assert np.count_nonzero(source) == 4
    assert np.linalg.norm(source@allowed-U@V@np.column_stack([p, q])) < 1e-14
    head = U@heads
    err = 0.
    for l, r in product((0, 1), repeat=2):
        D = place(1, B)+place(2, A)+place(3, B)+l*place(0, A)+r*place(4, A)
        left, right = (head if l else np.eye(4)), (head if r else np.eye(4))
        def embed(j):
            col = (source@allowed)[:, j:j+1]
            return both(left, col, right)
        res = np.linalg.solve(D, embed(0))
        def sectors(k, op):
            if k:
                return [(a, (I+a*op)/2) for a in (-1, 1)]
            return [(0, np.eye(4))]
        for second in (0, 1):
            mat = (rt**second)*embed(second).conj().T@res
            pred = sum(float(coeff(x, y, second))*both(L, R)
                       for x, L in sectors(l, X) for y, R in sectors(r, Y))
            if not l and not r and second:
                pred = pred + rt/7*both(I, X, Y, I)
            err = max(err, np.linalg.norm(mat-pred))
    assert err < 1e-12
    print('six-site error < 1e-12')


if __name__ == '__main__':
    a, b = det(0), det(1)
    assert a > 0 > b
    for label, val in [('D_p', a), ('D_q', b), ('eta at r=2', -4*b/a)]:
        print(label, val, float(val))
    direct()
