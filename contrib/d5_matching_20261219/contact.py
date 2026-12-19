"""Direct check of the two trimer inverses in the limiting word spaces."""

from collections import Counter
from itertools import product
from walking import C, D, permitted, tables


def weights(two):
    a, x = (1, 2j) if two else (1/8, 2)
    b = 1/8
    bb = 1/(a+b) - 1/(1+b)
    run, h, p, vertex = tables(1, a, b, x, bb)
    for eta in (.015, .001, .00001):
        bb0 = eta if two else bb-eta
        aa0 = 1/(1+b)-.5+eta
        run0 = tables(1, a, b, x, bb0, aa0)[0]
        assert abs(run0("0BAA0") - eta) < 1e-12
        assert abs(run0("0BBAA1") - (2*eta if two else 0)) < 1e-12
        if two:
            assert abs(run0("0BBA1") - eta) < 1e-12
    print("two channels", two, "root", vertex.root)
    for s in C:
        assert p[s+s] + h(s*3) > .05
    for w in ["A", "B", "AA", "BB", "BA", "BAA", "BBA", "BBAA"]:
        val = run("0"+w+"1")
        if w in ("AA", "BB") or (w == "BBA" and not two):
            assert val > .05
        else:
            assert abs(val) < 1e-10


def pairs(x):
    for i, a in enumerate(x):
        yield i, a+x[(i+1) % len(x)]


def mask(x):
    return tuple((i, p) for i, p in pairs(x) if p in ("BA", "BB", "AA"))


def low(x, two):
    return permitted(x) and (not two or "BB" not in x+x[0])


def transitions(x, two):
    for i, p in pairs(x):
        for pair in ["AA", "BB"] if two else ["AA"]:
            for src in ("A0", "A1", "0B", "1B"):
                if p not in (pair, src):
                    continue
                y = list(x)
                y[i], y[(i+1) % len(x)] = src if p == pair else pair
                yield i, pair, p != pair, "".join(y)


def runs(x):
    if not any(d in x for d in D):
        return None
    y = next(x[i:] + x[:i] for i, d in enumerate(x) if d in D)
    return [w for w in y.replace("1", "0").split("0") if w]


def test(two, n):
    count = retained = flips = 0
    for xs in product(D+C, repeat=n):
        x = "".join(xs)
        if not low(x, two) or any(x[i:]+x[:i] < x for i in range(1, n)):
            continue
        count += 1
        got, want = Counter(), Counter()
        for i, pair, create, y in transitions(x, two):
            if "AB" in y+y[0]:
                continue
            rs = runs(y)
            if rs is None:
                continue
            bad = [w for w in rs if w not in ("B", "A", "BA", "BBAA")]
            assert bad, (x, y)
            if bad not in ([["BAA"], ["BBA"]] if two else [["BAA"]]):
                continue
            retained += 1
            assert create and (pair == ("AA" if bad == ["BAA"] else "BB"))
            for j, other, _, u in transitions(y, two):
                if low(u, two):
                    assert i == j and pair == other, (x, y, u)
                    got[u] -= 1
        for i, p in pairs(x):
            if p not in ("A0", "A1", "0B", "1B"):
                continue
            left, right = x[i-1] in C, x[(i+2) % n] in C
            for q in ("A0", "A1", "0B", "1B"):
                u = list(x)
                u[i], u[(i+1) % n] = q
                u = "".join(u)
                if not low(u, two):
                    continue
                if ((x[i-1] == "B" and not right) or
                        (two and x[(i+2) % n] == "A" and not left)):
                    want[u] -= 1
                    if mask(x) != mask(u):
                        flips += 1
        assert got == want, (x, got, want)
    print(n, count, retained, flips)


if __name__ == "__main__":
    for two in [False, True]:
        weights(two)
        print("length  inputs   intermediate   changing-mask")
        for n in range(5, 10):
            test(two, n)
