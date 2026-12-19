"""Literal dressed vacuum to four-atom source, divided by alpha squared."""
from itertools import product

import sympy as sp

u, lam = sp.symbols("u l")
mu = lam+1/lam
b = -2*mu-sp.Rational(2, 3)+2*lam


def r(i, j):
    return (-1)**abs(i)*lam**((j-i-3)//2) if (j-i) % 2 else 0


def s(i, j):
    return b*(-1)**abs(i) if j-i == 3 else 0


def match(x):
    a, b0, c, d = x
    P, J = 0, 0
    for i, j, k, h in ((a, b0, c, d), (a, c, b0, d), (a, d, b0, c)):
        P += r(i, j)*r(k, h)
        J += s(i, j)*r(k, h)+r(i, j)*s(k, h)
    return P, J


def entry(i, j, k):
    x = [0, i, i+j, i+j+k]
    p, t = match(x)
    v = -4*mu+sum({2: -2, 3: -sp.Rational(2, 3)}.get(q, 0) for q in (i, j, k))
    h = v*p-t
    for a in range(4):
        for step in (-1, 1, -2, 2):
            y = x[:]
            y[a] += step
            if min(w-v for v, w in zip(y, y[1:])) >= 2:
                h += (-u if abs(step) == 1 else 1)*match(y)[0]
    return sp.expand(h)


def seed(d):
    return d if d <= 5 else 4+d % 2


if __name__ == "__main__":
    seeds = {ijk: entry(*ijk) for ijk in product(range(2, 6), repeat=3)}
    for v in product(range(2, 10), repeat=3):
        y = tuple(map(seed, v))
        w = sum((i-j)*h//2 for i, j, h in zip(v, y, (1, 2, 1)))
        assert sp.expand(entry(*v)-lam**w*seeds[y]) == 0
    F = sum(f/((1-lam)**(int(i >= 4)+int(k >= 4))*(1-lam**2)**int(j >= 4))
            for (i, j, k), f in seeds.items())
    print("all spacings 2..9 passed")
    print("F(2,2,3)/alpha^2", sp.factor(seeds[2, 2, 3]))
    print("sum F/alpha^2", sp.factor(F))
    print("at z=0", sp.factor(F.subs(u, 1-mu/2)))
