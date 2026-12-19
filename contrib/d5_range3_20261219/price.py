"""Exact supporting price by integer block continuants and Cramer's rule."""
from fractions import Fraction
import sys

import numpy as np

from model import diagonal_return


def det(a):
    # Bareiss with row pivoting.
    z = a.copy()
    last, sign = 1, 1
    for i in range(len(a)-1):
        if z[i, i] == 0:
            k = next((j for j in range(i+1, len(a)) if z[j, i]), None)
            if k is None:
                return 0
            z[[k, i]] = z[[i, k]]
            sign = -sign
        t = z[i+1:, i+1:]*z[i, i] - np.outer(z[i+1:, i], z[i, i+1:])
        assert (t % last == 0).all()
        z[i+1:, i+1:] = t//last
        last = z[i, i]
    return sign*z[-1, -1]


def exact(d):
    n = d+1
    eye = np.identity(n, dtype=int).astype(object)
    m = 8*eye-np.eye(n, k=1, dtype=int).astype(object)-np.eye(n, k=-1, dtype=int).astype(object)
    m[-1, -1] += 1
    prev, now = 0*eye, eye
    for _ in range(d):
        prev, now = now, m@now-prev
    end = (m+eye)@now-prev
    den = det(end)
    end[:, 0] = now[:, 0]
    num = det(end)
    assert type(num) is int and type(den) is int
    return Fraction(num, den)


def price(n):
    lo, center, hi = [exact(d) for d in [n-1, n, n+1]]
    assert 0 < 19*(hi-center) <= 2*(center-lo)
    slope = hi-lo
    return 2*center-(n+4)*slope, slope, 2*center-hi-lo


if __name__ == "__main__":
    for n in range(10):
        assert abs(float(exact(n))-diagonal_return(n)) < 2e-15
    for n in [2, 4, 6, 8, 12, 16, 20]:
        nu, slope, slack = price(n)
        print(n, f"nu~{float(nu):.15f} slope~{float(slope):.6g} slack~{float(slack):.6g}")
    if len(sys.argv) > 1:
        n = int(sys.argv[1])
        assert n >= 2 and n % 2 == 0
        print("exact nu", price(n)[0])
