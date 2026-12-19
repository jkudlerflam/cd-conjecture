"""Integer directed paths and exact Schur differences of the two-walker graph."""
from itertools import combinations
from math import comb

import sympy as sp


def cat(a):
    return comb(2*a, a)//(a+1)


def hit(i):
    return cat(i+1)+cat(i)


def cross(i, j):
    return cat(i+j+2)-cat(i+1)*cat(j+1)+hit(i)*hit(j)


def det_h(n):
    return ((n+1)*(n+2)**2*(n+3)**2*(n+4)*(3*n*n+15*n+20)//2880)


def graph(n, left=(), right=()):
    enabled = {0, 1} | {-i-1 for i in left} | {i+2 for i in right}
    return [(p, q) for p, q in combinations(range(-n-1, n+4), 2)
            if q-p > 1 or p in enabled]


def near(a, b):
    return abs(a[0]-b[0])+abs(a[1]-b[1]) == 1


def monotone(vertices, start):
    ways = {}
    for p, q in sorted(vertices, key=sum):
        if (p, q) == start:
            ways[p, q] = 1
        else:
            ways[p, q] = ways.get((p-1, q), 0)+ways.get((p, q-1), 0)
    return ways


def valuation(z):
    return (z & -z).bit_length()-1


def paths(n):
    H = sp.zeros(n)
    for i in range(1, n+1):
        start = (-i-1, -i)
        ways = monotone(graph(n, [i]), start)
        assert ways[0, 2] == hit(i)
        for j in range(1, n+1):
            # At the opposite adjacent pair only one predecessor survives.
            H[i-1, j-1] = ways[j+1, j+3]
            assert H[i-1, j-1] == cross(i, j)
    assert H.det(method="domain-ge") == det_h(n)


def adj(vertices):
    return sp.Matrix(len(vertices), len(vertices),
                     lambda i, j: int(near(vertices[i], vertices[j])))


def check(n):
    a = n+2
    X = 4**((a-1).bit_length())
    u = sp.Rational(X, 4*X+1)
    base = graph(n)
    G = (sp.eye(len(base))-u*adj(base)).inv(method="DM")
    root = base.index((0, 2))
    bn = lambda p: sp.Matrix([int(near(v, p)) for v in base])*u
    b = [bn((-i-1, -i)) for i in range(1, n+1)]
    bstar = [bn((i+2, i+3)) for i in range(1, n+1)]
    f = [(G*col)[root] for col in b]
    piv = [1-(col.T*G*col)[0] for col in b]
    V = sp.zeros(n)
    for i in range(n):
        for j in range(n):
            k = (b[i].T*G*bstar[j])[0]
            ai, aj, fi, fj = piv[i], piv[j], f[i], f[j]
            M = ((2*fi*fj*k+(fi**2/ai+fj**2/aj)*k**2)
                 / (ai*aj-k*k))
            if i == 0 and j == n-1:
                vs = graph(n, [i+1], [j+1])
                e = sp.eye(len(vs))[:, vs.index((0, 2))]
                val = (e.T * (sp.eye(len(vs))-u*adj(vs)).inv(method="DM") * e)[0]
                assert val-G[root, root]-fi**2/ai-fj**2/aj == M
            V[i, j] = M/(2*fi*fj*u**(2*i+2*j+10))
            p, q = map(int, sp.fraction(V[i, j]-cross(i+1, j+1)))
            assert q % 2 and p % X**2 == 0
    p, q = map(int, sp.fraction(V.det(method="domain-ge")))
    assert p and q % 2 and valuation(abs(p)) == valuation(det_h(n))
    print("n", n, "X", X, "states", len(base), "rank", n,
          "leading determinant", det_h(n), flush=True)


if __name__ == "__main__":
    for n in range(1, 41):
        paths(n)
    print("Shortest path counts and determinants through n=40 verified.")
    for n in range(1, 7):
        check(n)
