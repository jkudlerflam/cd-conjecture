"""Literal cyclic, all-word elimination through second order in the trimer walk."""
from collections import defaultdict
from fractions import Fraction as F
import sys

HIGH = {"AB", "BA", "BB"}
BAD = {"AA0", "0AA", "A0A", "A0B", "B0A"}
TERMS = ({"0A": "BB", "A0": "BA"}, {"AA": "AB"}, {"1A": "AB", "A1": "BB"})
G = F(67, 119)


def cut(w, i, n):
    return (w+w)[i:i+n]


def put(w, i, x):
    y = list(w)
    for j, c in enumerate(x):
        y[(i+j) % len(w)] = c
    return "".join(y)


def count(w, x):
    return sum(cut(w, i, len(x)) == x for i in range(len(w)))


def active(w):
    return "0" not in w and "B" not in w and w.count("A") == 3*count(w, "1AAA1")


def price(w):
    return F(w.count("A")+w.count("B"), 4)-F(3, 8)*count(w, "AA")+G*w.count("0")


def regular(L):
    def gen(w):
        if len(w) == L:
            if w[-1]+w[0] not in HIGH:
                yield w
        else:
            for c in "01AB":
                if not w or w[-1]+c not in HIGH:
                    yield from gen(w+c)
    yield from gen("")


def rows(L):
    emissions = defaultdict(list)
    good, fast = set(), set()
    for w in regular(L):
        wrong = any(cut(w, i, 3) in BAD for i in range(L))
        (fast if wrong else good).add(w)
        for j in ([0] if wrong else ([1, 2] if active(w) else [1])):
            for i in range(L):
                term = TERMS[j].get(cut(w, i, 2))
                if term:
                    out = put(w, i, term)
                    if (cut(out, (i-1) % L, 2) in HIGH or cut(out, (i+1) % L, 2) in HIGH):
                        emissions[out].append(((j, w), i, -1 if j == 1 else 1))
    # U limit. Subtract the mean on every charged word.
    gram = defaultdict(lambda: defaultdict(F))
    for out, a in emissions.items():
        n = sum(cut(out, i, 2) in HIGH for i in range(L))
        assert n >= 2
        for col, i, s in a:
            for row, j, t in a:
                gram[col][row] += s*t*(int(i == j)-F(1, n))
    # Tied fast limit. Check all fast columns independently.
    for w in fast:
        label = (0, w)
        d = gram[label].pop(label)
        assert d >= F(1, 2)
        for (i, x), value in gram[label].items():
            assert i > 0
            gram[i, x].pop(label)
            for key, other in gram[label].items():
                gram[i, x][key] -= value*other/d
        del gram[label]
    return good, fast, gram


def predicted(x):
    L = len(x)
    n = x.count("A")//3
    z = defaultdict(F)
    z[x] = -G*L+(5*G-F(1, 2))*n
    for i in range(L):
        word = cut(x, i, 4)
        if word not in ("AAA1", "1AAA"):
            continue
        y = put(x, i, word[::-1])
        if active(y):
            z[y] -= F(1, 4)
    return z


def test(L):
    good, fast, gram = rows(L)
    E = {}
    for w in good:
        diagonal = price(w)
        for (kind, v), value in gram[1, w].items():
            if kind == 1 and value:
                assert w == v
                diagonal += value
        assert diagonal >= 0 and (diagonal == 0) == active(w)
        E[w] = diagonal
    low = {w for w in good if E[w] == 0}
    links, effective = defaultdict(dict), defaultdict(lambda: defaultdict(F))
    for x in low:
        for (j, v), value in gram[2, x].items():
            if not value:
                continue
            if j == 1:
                assert E[v] > 0
                links[v][x] = value
            else:
                assert j == 2 and v in low
                effective[x][v] += value
        for i in range(L):
            if x[i] == "1":
                v = put(x, i, "0")
                if v in good:
                    assert E[v] == G and x not in links[v]
                    links[v][x] = G
    for v, a in links.items():
        for x, s in a.items():
            for y, t in a.items():
                effective[x][y] -= s*t/E[v]
    clean = lambda z: {x: v for x, v in z.items() if v}
    for x in low:
        assert clean(effective[x]) == clean(predicted(x)), x
    print("L", L, "regular", len(good)+len(fast), "fast", len(fast),
          "ground", len(low), "gap", min(e for e in E.values() if e),
          "largest count", max(w.count("A") for w in low)//3, flush=True)


if __name__ == "__main__":
    for L in range(5, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 10):
        test(L)
