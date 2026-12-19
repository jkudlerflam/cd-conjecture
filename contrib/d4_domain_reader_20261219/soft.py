"""Exact moment thresholds and independent short-time derivative checks."""
from fractions import Fraction
from math import factorial
import numpy as np
from scipy.linalg import expm
from scipy.special import roots_laguerre


def threshold(r):
    powers = [1]+list(range(2, 2*r, 2))
    m = [[Fraction(factorial(i+j)) for j in powers+[2*r]] for i in powers]
    for k in range(r):
        assert m[k][k] > 0
        m[k] = [x/m[k][k] for x in m[k]]
        for j in range(r):
            if k != j:
                m[j] = [x-m[j][k]*y for x, y in zip(m[j], m[k])]
    return m[0][-1]*2/factorial(2*r)


def block(r, b, delta):
    """Only the exponential channel, omitting a vanishing ordinary term."""
    n = 2*r
    d = delta/b**(n-1)
    angle = np.pi/(n+2)
    ratio = np.sin(angle*np.arange(1, n+2))/np.sin(angle)
    # Compute d times the terminal resolvent without dividing by a small gap.
    p = [1., 2*np.cos(angle)+d]
    for i in range(n-1):
        p.append(p[1]*p[-1]-p[-2])
    a = np.array(p[::-1])
    a /= ratio@a/(ratio@ratio)
    a *= 2*np.sin(angle)**2/(n+2)
    A = ratio[1:]*a[:-1]+ratio[:-1]*a[1:]
    plus, minus = A[:r]+A[::-1][:r], A[:r]-A[::-1][:r]
    # At short times use a triangular heat matrix to compute each insertion.
    T = np.diag(np.ones(n), 1)
    T = T+T.T-2*np.cos(angle)*np.eye(n+1)
    K = np.kron(np.eye(2), T)
    K[n+1:, n+1:] -= d*np.eye(n+1)
    M = np.zeros((r, r))
    for x, w in zip(*roots_laguerre(48)):
        s = x/b
        u = -np.expm1(-d*s)*expm(T*s)[0, 0]/d
        R = []
        for i in range(n):
            K[i, n+2+i] = K[i+1, n+1+i] = 1.
            R.append(expm(K*s)[0, n+1])
            K[i, n+2+i] = K[i+1, n+1+i] = 0.
        R = np.array(R)
        C = R[:r]+R[::-1][:r]
        P = np.r_[b*(u-C[-1]/plus[-1]),
                  b**np.arange(2, n, 2)*(plus[:-1]*C[-1]/plus[-1]-C[:-1])]
        Q = b**np.arange(2, n+1, 2)*(u*minus-R[:r]+R[::-1][:r])
        M += w*np.outer(P, Q)
    return np.linalg.det(M)


if __name__ == '__main__':
    for r in range(1, 11):
        a = threshold(r)
        print('n', 2*r, 'signed delta', a)
        assert (-1)**(r-1)*a > 0
    for r in (1, 2, 3):
        for b in (20., 40., 80.):
            d = abs(float(threshold(r)))
            y = [block(r, b, d*scale) for scale in (0.5, 1.5)]
            print('n', 2*r, 'gap', b, 'bracket determinants', *(f'{v:.6g}' for v in y))
            if b == 80:
                assert y[1]*(-1)**(r-1) > 0 and y[0] < 0
