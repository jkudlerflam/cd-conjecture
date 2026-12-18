"""Exhaust the period-three endpoint charges on small cyclic gap words."""
from fractions import Fraction as F
from itertools import product

b = F(3, 35)
a = 1+b


def allowed(d):
    return d == 3 or d >= 5


def move(g, i, dl, dr):
    """Change the two neighboring gaps, preserving the ring size."""
    out = list(g)
    out[i-1] += dl
    out[(i+1) % len(g)] += dr
    out[i] -= dl+dr
    return tuple(out) if all(map(allowed, out)) else None


def active(g, i):
    return g[i] == 5 and move(g, i, -1, -1) is not None


def neighbors(g, i):
    return [(i-1) % len(g), (i+1) % len(g)]


def check(g):
    # The 5/7 budgets after paying available increases 5 -> 8.
    budget = sum(2 + b*sum(allowed(g[j]-3) for j in neighbors(g, i))
                 if d == 5 else 2 if d == 7 else 0 for i, d in enumerate(g))
    long = short = 0
    demands = set()
    for i, d in enumerate(g):
        if d == 5:
            for side, j in zip([(2, -4), (-4, 2)], neighbors(g, i)):
                h = move(g, i, *side)
                if h:
                    long += a/(1-b) if g[j] == 3 else a
            h = move(g, i, -1, -1)
            if h:
                k = 0
                for side, j in zip([-1, 1], neighbors(g, i)):
                    if active(h, j):
                        k += 1
                        outer = (i + 2*side) % len(g)
                        assert g[j] == 6 and g[outer] != 5
                        assert (j, outer) not in demands
                        demands.add((j, outer))
                short += 4*a/(2-k*b)-F(k, 4)
            else:
                # Reserve half a unit per neighboring 3 for incoming demands.
                short += F(sum(g[j] == 3 for j in neighbors(g, i)), 2)
        if d == 7:
            for side, j in zip([(-2, 4), (4, -2)], neighbors(g, i)):
                if move(g, i, *side):
                    long += 1-b if g[j] == 5 else 1
            if move(g, i, 1, 1):
                short += 2-b*sum(active(g, j) for j in neighbors(g, i))
    assert long <= budget and short <= budget, (g, budget, long, short)


if __name__ == "__main__":
    assert (1-b)*(1+F(3, 32)) == 1
    assert F(1, 4) >= a*b/(1-b)
    count = 0
    # Include one long representative, since changing a neighbor
    # by up to four sees no further exclusion beyond eight.
    for n in range(3, 7):
        for g in product([3, 5, 6, 7, 8, 9], repeat=n):
            if sum(g) <= 24:
                continue
            check(g)
            count += 1
    print(count, "cyclic words passed both endpoint budgets")
