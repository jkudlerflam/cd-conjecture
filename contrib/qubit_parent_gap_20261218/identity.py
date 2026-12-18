"""Check the bosonic norm identity on integer polynomials without roundoff."""
from itertools import product
from math import factorial, prod
from random import Random


def add(out, poly, factor=1):
    for word, c in poly.items():
        out[word] = out.get(word, 0) + factor*c
    return out


def inner(a, b):
    return sum(c*b.get(w, 0)*prod(map(factorial, w)) for w, c in a.items())


def act(terms, poly, raising=False):
    out = {}
    for var, c in terms:
        for word, d in poly.items():
            v = list(word)
            factor = c*d
            for i in var:
                if not raising:
                    factor *= v[i]
                v[i] += 1 if raising else -1
            if factor:
                w = tuple(v)
                out[w] = out.get(w, 0) + factor
    return out


def derivative(quad, i):
    return [((b,), c) for (a, b), c in quad if a == i] + [
        ((a,), c) for (a, b), c in quad if b == i]


def check(sizes, closing, psi):
    rng = Random(93452)
    g = len(sizes)
    pairs = [(i, (i+1) % g) for i in range(g-1+int(closing))]
    q = [[((2*s+a, 2*t+b), psi[2*a+b]) for a, b in product(range(2), repeat=2)]
         for s, t in pairs]
    x = {tuple(j for u, n in zip(occ, sizes) for j in [n-u, u]): rng.randint(-7, 7)
         for occ in product(*(range(n+1) for n in sizes))}
    y = [act(quad, x) for quad in q]
    dstar = {}
    for quad, vec in zip(q, y):
        add(dstar, act(quad, vec, True))
    fourth = sum(inner(v, v) for v in (act(a, b) for a in q for b in y))
    first = 0
    for i in range(2*g):
        u = {}
        for a, b in zip(q, y):
            add(u, act(derivative(a, i), b, True))
        first += inner(u, u)
    vacuum = {(0,)*(2*g): 1}
    constants = [act(a, vacuum, True) for a in q]
    second = sum(inner(a, b)*inner(c, d)
                 for a, c in zip(constants, y) for b, d in zip(constants, y))
    assert inner(dstar, dstar) == fourth + first - second > 0
    print(sizes, "cycle" if closing else "path", "passed")


if __name__ == "__main__":
    # m=4, r=1/2, rescaled by 4
    for sizes in [[11], [6, 6], [3, 3, 3, 3], [4, 4, 3, 3]]:
        check(sizes, len(sizes) < 4, [1, -2, 2, 4])
    # m=6, r=1, rescaled by 3
    check([5, 5, 5], True, [1, -3, 3, 3])
