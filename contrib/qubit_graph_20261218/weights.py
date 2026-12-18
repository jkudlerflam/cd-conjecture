"""Endpoint weight recursion on an open interval, exact or floating point."""
from functools import lru_cache
from itertools import combinations
from math import pi, tan


def recursion(m, q, reduce=lambda x: x):
    """Return the backward row weight and the short cotangent coefficients."""
    a = (m-1).bit_length()
    c = {1: q*0+1}
    for d in range(2, m):
        c[d] = reduce((c[d-1]-q)/(c[d-1]+1))

    @lru_cache(None)
    def weight(h, vertices, i, j):
        if h == 0:
            return c[1]
        radius = 1 << (h-1)
        total = q*0
        for middle in range(max(i+1, j-radius), min(i+radius, j-1)+1):
            if middle in vertices:
                continue
            t = tuple(sorted(vertices+(middle,)))
            edges = [(u, v) for u, v in combinations(t, 2) if v-u <= radius]
            pins = [(u, v) for u, v in edges if 2*(v-u) <= radius]
            left, right = (i, middle), (middle, j)
            if pins:
                cost = q*0
                if left in pins:
                    cost += weight(h-1, t, *right)
                if right in pins:
                    cost += weight(h-1, t, *left)
                cost /= len(pins)
            else:
                costs = {e: weight(h-1, t, *e) for e in edges}
                denom = reduce(sum(costs.values()))
                cost = costs[left]*costs[right]/denom if denom else 0
            u, v = c[middle-i], c[j-middle]
            factor = u*v-q if j-i == m else u+v
            total += cost*factor**2
        return reduce(total)

    return weight, c


def weights(m, q, reduce=lambda x: x):
    """Return t_m and the coefficient eta of the companion field per unit slope."""
    weight, _ = recursion(m, q, reduce)
    return weight((m-1).bit_length(), (0, m), 0, m), reduce(m/(2*q*(1+q)))


def potential(m, q, reduce=lambda x: x):
    """Diagonal per consecutive gap in (D, 2D]. All others have zero cost."""
    weight, c = recursion(m, q, reduce)
    a = (m-1).bit_length()
    radius = 1 << a
    values = {}
    for d in range(radius+1, 2*radius+1):
        value = q*0
        if d != 2*m:
            for u in range(d-radius, radius+1):
                v = d-u
                t = (0, u, d)
                left = weight(a, t, 0, u) if 2*u > radius else 0
                right = weight(a, t, u, d) if 2*v > radius else 0
                if u == m or v == m:
                    value += left if u == m else right
                    continue
                if 2*u <= radius:
                    cost = right
                elif 2*v <= radius:
                    cost = left
                else:
                    cost = left*right/(left+right)
                value += cost*(c[u % m]+c[v % m])**2
        values[d] = reduce(value)
    return values


def exact():
    import sympy as sp

    for m, q, target in (
        (3, sp.Integer(3), sp.Rational(128, 3)),
        (4, sp.Integer(1), sp.Integer(1)),
        (5, 5-2*sp.sqrt(5), 20992-sp.Rational(28160, 3)*sp.sqrt(5)),
        (6, sp.Rational(1, 3), sp.Rational(832, 2187)),
    ):
        t, eta = weights(m, q, lambda x: sp.radsimp(sp.cancel(x)).expand())
        print(m, "t =", t, "eta =", eta, "kappa =", sp.simplify(t*eta**2))
        assert sp.simplify(t-target) == 0


if __name__ == "__main__":
    exact()
    for m in range(3, 17):
        t, eta = weights(m, tan(pi/m)**2)
        assert t > 0
        print(f"m={m:2d}   t={t:.12g}   eta={eta:.10g}")
