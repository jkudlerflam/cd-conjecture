"""Independent quadrature checks of the appendix. Run with python3 check_counting.py."""

import sys
sys.dont_write_bytecode = True
from check_bethe import centered, solve_roots

from math import acos, pi, sqrt
import numpy as np
from scipy.linalg import solve
from scipy.optimize import brentq
from scipy.special import roots_legendre


def split_rule(breaks, order):
    """Product of two one-dimensional arrays gives a rule on each subinterval."""
    nodes, weights = roots_legendre(order)
    a, b = np.asarray(breaks[:-1])[:, None], np.asarray(breaks[1:])[:, None]
    return ((a+b+(b-a)*nodes)/2).ravel(), ((b-a)*weights/2).ravel()


def check(N, m, c):
    s, d = sqrt(1-c*c), 1-2*c*c
    lam = 2*c*s/pi
    b = pi/(pi-acos(c))
    nu = m/N

    def a(x):
        return s/(pi*(np.cosh(2*x)+c))

    def ap(x):
        return -2*np.sinh(2*x)*a(x)/(np.cosh(2*x)+c)

    def app(x):
        return 2*ap(x)**2/a(x) - 4*np.cosh(2*x)*a(x)/(np.cosh(2*x)+c)

    def T(x):
        return lam/(np.cosh(2*x)+d)

    def Tp(x):
        return -2*np.sinh(2*x)*T(x)/(np.cosh(2*x)+d)

    def theta(x):
        return np.arctan(c/s*np.tanh(x))/pi

    def w(x):
        return b/(2*pi*np.cosh(b*x))

    E, y, _, _ = solve_roots(N, centered(N, m), c)
    A = pi*s
    # A finite cutoff is used only to quadrature-check full-line formulas.
    nodes, wg = split_rule(np.arange(-32., 33.), 16)
    test = np.array([0., .71, 2.2, 5.])
    conv = T(test[:, None] - nodes) @ (wg*w(nodes))
    fullerr = np.max(abs(conv + a(test) - w(test)))

    if 2*m == N:
        Q = 32.
        X, W = nodes, wg
        r = w(X)
        t = b*np.tanh(b*X)
        U = A*t*r
        minbulk = 0.
    else:
        rule, weights = roots_legendre(128)

        def density(Q):
            X, W = rule*Q, weights*Q
            M = np.eye(len(X)) - T(X[:, None]-X)*W
            r = solve(M, a(X))
            return X, W, M, r

        def mass_error(Q):
            X, W, M, r = density(Q)
            return W @ r - nu

        Q = brentq(mass_error, 0., 5., xtol=1.e-14)
        X, W, M, r = density(Q)
        U = solve(M, -A*ap(X))
        minbulk = np.min((U/(A*r))**2 - solve(M, app(X))/r)

    assert minbulk > -1.e-9 and np.max(abs(y)) <= Q + 1.e-11
    bulk = -c/4 - A*(W @ (a(X)*r))
    actual = E/N - bulk
    sector_coeff = (1.4 if c <= 1/3 else 1.5)*pi*s
    assert abs(N*N*actual) <= 2*sector_coeff/3 + 1.e-8  # (A6)
    # Split at jumps of the empirical count for integration of (A2).
    # Additional breaks resolve the long exterior cells at half filling.
    ends = np.unique(np.r_[-Q, y, Q, np.arange(-int(Q), int(Q)+1)])
    x, weights = split_rule(ends, 16)
    base = nu/2 + np.arctan(s/(1+c)*np.tanh(x))/pi
    delta = x[:, None] - y
    z = base + theta(delta).sum(axis=1)/N
    sigma = a(x) + T(delta).sum(axis=1)/N
    g = np.searchsorted(y, x, side="right")/N
    if 2*m == N:
        Z = np.arctan(np.exp(b*x))/pi
        rr = w(x)
        v = A*b*np.tanh(b*x)
        vp = A*b*b/np.cosh(b*x)**2
    else:
        diff = x[:, None] - X
        Z = base + theta(diff) @ (W*r)
        K, Kp = T(diff)*W, Tp(diff)*W
        rr = a(x) + K @ r
        dr = ap(x) + Kp @ r
        v = (-A*ap(x) + K @ U)/rr
        vp = (-A*app(x) + Kp @ U - dr*v)/rr
    gap, u = g-Z, z-Z
    assert np.max(abs(gap)) <= 1/N + 2.e-10
    assert np.max(abs(u)) <= .5/N + 2.e-10
    H = gap*u - gap**2/2
    predicted = weights @ (vp*H + v*gap*(sigma-rr))
    assert weights @ abs(vp) <= 4*A*pi/(2*acos(c)) + 2.e-8
    return fullerr, abs(predicted-actual), abs(N*N*actual)


if __name__ == "__main__":
    errors = [check(N, m, c)
              for c in (0., .09, 1/3, .57, 1/sqrt(2))
              for N, m in [(8, 1), (8, 3), (8, 4), (17, 5), (17, 8),
                           (32, 7), (32, 15), (32, 16), (64, 31), (64, 32)]]
    conv, identity, scaled = np.max(errors, axis=0)
    print(f"{len(errors)} cases, max full-line convolution discrepancy={conv:.3g}")
    print(f"max (A2) discrepancy per site / J={identity:.3g}, max N^2 error / J={scaled:.10f}")
    assert conv < 1.e-11 and identity < 1.e-10
