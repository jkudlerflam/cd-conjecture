"""Check the release bond through its first high Schur returns."""
from collections import Counter, defaultdict
from itertools import product
from compile import C, W, change
from wall import triples

w, M, e = 3, 5, 7  # symbolic powers of r, sample integer coefficients


def counts(u):
    return Counter((x, y, z) for i, x, y, z in triples(u))


def regular(u):
    c = counts(u)
    return not (c[C, 1, C]+c[C, C, 1]+c[1, C, C]+c[C, C, C])


def rows():
    hp = defaultdict(list)
    hp[1, C].append(((C, W), 2, 2))
    hp[C, C].append(((0, W), 1, 1))
    hp[C, 0].append(((1, W), -M, 0))
    hp[0, C].append(((W, C), e, 0))
    for x in range(2):
        hp[0, x].append(((W, 1-x), w, -2))
    hp[C, 1].append(((W, W), 1, 3))
    return hp


def audit(L):
    words = tuple(product(range(3), repeat=L))
    table = rows()
    inv, forward = defaultdict(list), defaultdict(list)
    for u in words:
        for i, x, y, z in triples(u):
            for pair, val, p in table[x, y]:
                q = change(u, i, *pair)
                den = q.count(W)+sum({j, q[k-1]} == {C, W} for k, j in enumerate(q))
                forward[u].append((q, val, p))
                inv[q].append((u, val*(12//den), p))
    # Work in units of 1/12.
    diag = {(1, C): (24, 4), (C, C): (12, 2), (C, 0): (12*M*M, 0),
            (0, C): (6*e*e, 0), (C, 1): (6, 6)}
    contact = {u: counts(u) for u in words}
    high = {u: contact[u][C, 1, C]+contact[u][C, C, 1] for u in words}
    mid = {u: contact[u][1, C, C] for u in words}
    last = {u: contact[u][C, C, C] for u in words}
    low = {u for u in words if not (high[u]+mid[u]+last[u])}
    blocked, allowed = 0, 0
    for u in words:
        diff = defaultdict(int)
        for q, val, p in forward[u]:
            for v, vval, vp in inv[q]:
                if p+vp >= 0:
                    diff[v, p+vp] -= val*vval
        for i, x, y, z in triples(u):
            if (x, y) in diag:
                val, p = diag[x, y]
                diff[u, p] += val
            if (x, y) == (C, 1):
                k = int(u[i-1] == C)+int(z == C)
                diff[u, 6] -= 6-12//(2+k)
            t = (x, y, z)
            if t == (1, C, C):
                diff[u, 4] -= 8
                diff[change(u, i, C, 0, C), 2] += 8*e
            elif t == (C, 0, C):
                diff[u, 0] -= 6*M*M+2*e*e
                diff[change(u, i, 1, C, C), 2] += 8*e
                diff[change(u, i, 1, 0, C), 0] -= 6*M*e
                if u in low:
                    v = change(u, i, 1, C, C)
                    if high[v]:
                        blocked += 1
                    else:
                        allowed += 1
                        assert mid[v] == 1
            elif t == (1, 0, C):
                diff[change(u, i, C, 0, C), 0] -= 6*M*e
            elif t == (C, C, C):
                diff[u, 2] -= 6
                diff[change(u, i, 0, 0, C), 1] += 6*e
            elif t == (0, 0, C):
                diff[change(u, i, C, C, C), 1] += 6*e
            elif x == 1 and y == C and z < C:
                diff[change(u, i, C, 0, 1-z), 0] += 12*w
            elif x == C and y == 0 and z < C:
                diff[change(u, i, 1, C, 1-z), 0] += 12*w
        assert all(t == 0 for t in diff.values()), (u, diff)
    print(L, len(words), len(low), allowed, blocked)


if __name__ == '__main__':
    print("L columns regular allowed_1CC blocked_1CC")
    for length in range(5, 9):
        audit(length)
