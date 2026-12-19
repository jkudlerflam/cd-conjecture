"""Cyclic column checks from the literal pair list. All displayed errors use floats."""

from collections import defaultdict
from itertools import product
from math import sqrt
from table import alphabet, species, left, right, ell, rho, scale, prices, d

weight = {s: sqrt(float(a)) for s, a in scale.items()}
high = defaultdict(float)
v, z = [], []


def row(rows, x, y, a):
    if a != 0:
        rows.append((x, y, float(a)))


high["AB"] = 1
for x in alphabet:
    high[x+"W"] = high["W"+x] = float(d[x])
row(v, "BA", "WW", 1)
for i, s in enumerate(species):
    for x in alphabet:
        row(v, x+s, x+"W", weight[s]*left[x][i])
        row(v, s+x, "W"+x, weight[s]*right[x][i])
    for t in species:
        for x, a in ell.items():
            if x in "01" or t != s:
                row(z, x+s, x+t, weight[s]*weight[t]*a)
        for x, a in rho.items():
            if x in "01" or t != s:
                row(z, s+x, t+x, weight[s]*weight[t]*a)
for p, a in prices.items():
    row(z, p, p, a)
vd = [(b, a, c) for a, b, c in v]


def matrix(rows):
    out = defaultdict(list)
    for a, b, c in rows:
        out[a].append((b, c))
    return out


v, vd, z = map(matrix, (v, vd, z))


def pairs(x):
    for j in range(len(x)):
        yield j, x[j] + x[(j + 1) % len(x)]


def moves(x, m):
    for j, pair in pairs(x):
        for p, a in m[pair]:
            y = list(x)
            y[j], y[(j + 1) % len(x)] = p
            yield "".join(y), a


def permitted(x):
    if "0" not in x and "1" not in x:
        return False
    for i, p in pairs(x):
        if p[0] not in "01" or p[1] in "01":
            continue
        y = x[i:] + x[:i] + x[i]
        j = 1
        while y[j] in species:
            j += 1
        if j != 2 and y[:j+1] not in ("0BA0", "1BA1", "0BBAA1"):
            return False
    return True


def test(n):
    count = low = 0
    err = 0
    for xs in product(alphabet, repeat=n):
        x = "".join(xs)
        if "AB" in x + x[0] or any(x[i:]+x[:i] < x for i in range(1, n)):
            continue
        count += 1
        col = defaultdict(float)
        for y, a in moves(x, z):
            col[y] += a
        for y, a in moves(x, v):
            denom = sum(high[p] for _, p in pairs(y))
            for w, b in moves(y, vd):
                col[w] -= a*b/denom
        if permitted(x):
            low += 1
        else:
            assert col[x] > .02, (x, col)
            col[x] = 0
        for w, value in col.items():
            if "W" not in w and "AB" not in w + w[0]:
                err = max(err, abs(value))
    assert err < 1e-12
    print(n, count, low, f"{err:.3g}")


if __name__ == "__main__":
    print("length input-orbits zero-orbits max-vanishing-entry")
    for n in range(4, 10):
        test(n)
