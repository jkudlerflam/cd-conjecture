"""Exact local charge rows for the four-state tied guard."""
from itertools import product
import sympy as sp

PAIRS = ("AB", "BA", "BB")
FAST = {"0A": "BB", "A0": "BA"}
BAD = ("0AA", "AA0", "A0A", "B0A", "A0B")


def rows(k):
    out = []
    for x in map("".join, product("AB", repeat=k)):
        charged = [i for i in range(k-1) if x[i:i+2] in PAIRS]
        out.extend((x, i) for i in charged)
    return out


def column(table, w, terms):
    z = sp.zeros(len(table), 1)
    for i in range(len(w)-1):
        ab = w[i:i+2]
        if ab in terms:
            v = w[:i]+terms[ab]+w[i+2:]
            z[table.index((v, i))] += 1
    return z


def solve(k):
    a = rows(k)
    words = sorted(set(w for w, _ in a))
    high = sp.Matrix([[int(w == x) for w in words] for x, i in a])
    bad = ["A"*i+"0"+"A"*(k-1-i) for i in range(k)]
    bad.extend(["B0"+"A"*(k-2), "A"*(k-2)+"0B"])
    M = high.row_join(sp.Matrix.hstack(*(column(a, w, FAST) for w in bad)))
    assert M.rank() == len(words)+len(bad)
    P = sp.eye(len(a))-M*(M.T*M).inv()*M.T
    T = []
    for w, key in (("A"*k, "AA"), ("1"+"A"*(k-1), "1A"), ("A"*(k-1)+"1", "A1")):
        for x in PAIRS:
            T.append(column(a, w, {key: x}))
    T = sp.Matrix.hstack(*T)
    B = T.T*P*T
    print("sites", k, "rows", len(a), "high", len(words), "guard", len(bad),
          "remaining", len(a)-M.cols, "tested rank", B.rank())
    delta = sp.Matrix([1, -1, 1, 0, 0, 0, 0, 0, 0])
    expected = sp.zeros(9)
    for i in range(3, k):
        x = delta.copy()
        if i == 3:
            x[3] = 1
        if i == k-1:
            x[8] = 1
        expected += x*x.T*(sp.Rational(1, 4) if i == k-1 else sp.Rational(2, 7))
    assert B == expected


if __name__ == "__main__":
    for k in range(3, 7):
        solve(k)
