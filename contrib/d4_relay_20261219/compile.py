"""Exact column check for the two-species edge compiler.

Use w=5, g=3 in the physical X basis, with integer arithmetic.
"""
from collections import defaultdict
from itertools import product

C, W = 2, 3
w, g = 5, 3


def a(s, x):
    return -w if s == x else g*(-1)**x


def b(s, x):
    return -w if s != x else g*(-1)**x


D = [(a(s, 0)+a(s, 1))//2 for s in range(2)]
F = [(a(s, 0)-a(s, 1))//2 for s in range(2)]


def tables():
    hops = defaultdict(list)
    for s in range(2):
        hops[C, s].append(((0, W), -F[s], -1))
        hops[C, s].append(((W, s), (-1)**s, 1))
        for x in range(2):
            hops[s, x].append(((W, 1-x), -b(s, x), -1))
    hops[1, C].append(((C, W), 1, 1))
    return hops


def change(word, i, *entries):
    out = list(word)
    for d, bit in enumerate(entries):
        out[(i+d) % len(word)] = bit
    return tuple(out)


def allowed(word):
    return all(s != C or word[i-1] != C for i, s in enumerate(word))


def audit(length):
    full = list(product(range(3), repeat=length))
    sources = list(filter(allowed, full))
    hp = tables()
    reverse = defaultdict(list)
    forward = defaultdict(list)
    for u in full:
        for i in range(length):
            for (y, z), c, p in hp[u[i], u[(i+1) % length]]:
                v = change(u, i, y, z)
                reverse[v].append((u, i, c, p))
                forward[u].append((v, i, c, p))
    count = defaultdict(int)
    for u in sources:
        val = defaultdict(int)
        for v, i, c, p in forward[u]:
            for q, j, d, r in reverse[v]:
                if i != j:   # Same-bond square exactly subtracted
                    val[q, p+r] -= c*d
        for i in range(length):
            x, y, z = (u[(i+r) % length] for r in range(3))
            if x == C and y < C:
                val[change(u, i, 0, C), 0] += D[y]
            if x == 0 and y == C:
                for s in range(2):
                    val[change(u, i, C, s), 0] += D[s]
            if x == C and y < C and z < C:
                val[change(u, i, 0, C, z), 0] -= a(y, z)
                val[change(u, i, 1, C, 1-z), 0] -= b(y, z)
            if x < C and y == C and z < C:
                for s in range(2):
                    val[change(u, i, C, s, x ^ z), 0] -= a(s, z) if x == 0 else b(s, 1-z)
        for (v, p), entry in val.items():
            if allowed(v) and entry:
                assert p == -2
                count['small'] += 1
            if p == 2 and entry:
                assert not allowed(v)
                count['leak'] += 1
    print(length, len(sources), count['leak'], count['small'])


if __name__ == '__main__':
    print("length columns quadratic_leaks inverse_square_remainders")
    for L in range(4, 9):
        audit(L)
