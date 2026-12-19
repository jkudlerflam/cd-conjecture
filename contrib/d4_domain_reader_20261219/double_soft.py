"""Rational projection checks for the two-crossing mechanism."""
from fractions import Fraction as F
from math import factorial
from soft import threshold


def dot(a, b):
    return sum(i*j*factorial(k+l)
               for k, i in a.items() for l, j in b.items())


def sub(a, b, f=1):
    return {k: a.get(k, 0)-f*b.get(k, 0) for k in a.keys() | b.keys()}


def residual(v, basis):
    for q in basis:
        v = sub(v, q, dot(v, q)/dot(q, q))
    return v


def check(r):
    basis = []
    for i in range(1, r):
        basis.append(residual({2*i: F(-2, factorial(2*i))}, basis))
    x, y = {1: F(1)}, {2*r: F(2, factorial(2*r))}
    u = residual(x, basis)
    s = residual(y, basis)
    t = sub(x, u)[2]
    j = sub(y, s)[2]/t
    h = dot(u, s)/dot(u, u)
    R = sub(s, u, h)
    B = dot(R, R)/dot(u, u)
    assert h == threshold(r) and j*h < 0 and B > 0
    if r % 2 == 0:
        root = j
    else:
        root = h+B/(h-j)
    assert root > 0 and root != h
    vals = []
    for factor in (F(999, 1000), F(1), F(1001, 1000)):
        d = root*factor
        v = (d-j)/(d-h)
        m = 1+B/(d-h)**2
        a, b, c = F(1), v*v/m, v
        vals.append(((a-c)*(b-c), c))
    assert vals[1][0] == 0 and vals[1][1] != 1
    assert vals[0][0]*vals[2][0] < 0
    print(2*r, 'h %.9g j %.9g B %.9g boundary %.12g' % (h, j, B, root))
    if r <= 4:
        print('    exact boundary', root)


if __name__ == '__main__':
    for r in range(2, 13):
        check(r)
