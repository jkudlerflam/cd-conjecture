"""Four-letter returns, with independent extension prices and conditional sources."""

from collections import Counter, defaultdict
from itertools import product
from walking import C, D, tables
from contact import pairs, runs, mask, low


def parameters(eta=0, mu=1, nu=7, r=1):
    a, b, x = 1, 1/8, 2j
    _, _, p, q = tables(1, a, b, x, bb=0)
    weight = q.weights["B"]**2
    w = q("A", "A", "A")*(1/2+b)
    e = abs(w)**2 / (p["AA"] + (1-mu)*eta) - b
    f = 2*weight / (p["BB"] - 4*weight/3 + (1-nu)*eta) - 1
    run, h, price, vertex = tables(r, a, b, x, eta, 7/18+eta, e, f)
    assert e+b > .08 and f > .4
    if r == 1:
        for s, k in [("A", mu), ("B", nu)]:
            assert abs(price[s+s]+h(s*3)-k*eta) < 1e-12
        for s in ("AA", "BB"):
            assert run("0"+s+"0") > .18
        for s, k in [("BAA", 1), ("BBA", 1), ("BAAA", 1+mu), ("BBBA", 1+nu)]:
            assert abs(run("0"+s+"0")-k*eta) < 1e-12
    return vertex


def replace(u, i, p):
    v = list(u)
    v[i], v[(i+1) % len(u)] = p
    return "".join(v)


def sources(x):
    for i, p in pairs(x):
        if p in ("A0", "A1", "0B", "1B"):
            for out in ["AA", "BB"]:
                side = x[(i+2) % len(x)] if out == "AA" else x[i-1]
                special = side == out[0]
                if special and (p[0] in D) == (out == "AA"):
                    continue
                key = out[0], p, special
                yield replace(x, i, out), key


def check(n):
    inputs = 0
    images = defaultdict(list)
    for word in product(D+C, repeat=n):
        x = "".join(word)
        if not low(x, True):
            continue
        inputs += 1
        for y, key in sources(x):
            if "AB" in y+y[0]:
                continue
            segs = runs(y)
            if segs is None:
                continue
            bad = [w for w in segs if w not in ("B", "A", "BA")]
            assert bad, (x, y)
            if any(w[0] == w[-1] for w in bad):
                continue
            assert len(bad) == 1 and bad[0] in ("BAA", "BBA", "BAAA", "BBBA"), (x, y)
            images[y, bad[0]].append((x, key))
    tally = Counter()
    for (y, run), inputs_here in images.items():
        i = (y+y).index(run)
        assert i < n
        if run == "BAAA":
            bit = y[i-1]
            strings = {replace(y, (i+2) % n, bit+s) for s in C}
            keys = {("A", "A"+bit, True), ("A", bit+"B", False)}
        elif run == "BBBA":
            bit = y[(i+4) % n]
            strings = {replace(y, i, s+bit) for s in C}
            keys = {("B", bit+"B", True), ("B", "A"+bit, False)}
        else:
            j = (i+1) % n if run == "BAA" else i
            strings = {u for p in ("A0", "A1", "0B", "1B")
                       if low(u := replace(y, j, p), True)}
            keys = {(run[1], u[j]+u[(j+1) % n], False) for u in strings}
        assert len(inputs_here) == len(strings)
        assert strings == {v for v, _ in inputs_here}, (y, strings, inputs_here)
        assert keys == {k for _, k in inputs_here}, (y, keys, inputs_here)
        if len(run) == 4:
            assert len({mask(u) for u in strings}) == 1
        tally[run] += 1
    print(n, inputs, *(tally[w] for w in ("BAA", "BBA", "BAAA", "BBBA")))


if __name__ == "__main__":
    for eta in (0, 1e-4, 1e-3):
        v = parameters(eta)
        print("eta", eta, "two special source differences",
              v("A", "A", "A"), v("B", "B", "B") - v("1", "B", "B"))
    print("length inputs BAA BBA BAAA BBBA")
    for n in range(5, 10):
        check(n)
