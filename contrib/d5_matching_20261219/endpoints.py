"""Check the limiting rule on every state with one head and one matched dimer."""

from itertools import product
from collections import defaultdict
from fractions import Fraction as Q
from walking import D, C, permitted
from contact import pairs, low

g = Q(1, 5)
l = Q(2, 3)
h = Q(3, 7)


def rows(s, i):
    z = (-1)**int(i)
    yield i+s, -z if s == "A" else -1
    yield str(1-int(i))+("B" if s == "A" else "A"), g if s == "A" else -g*z


left = {"A0": l, "A1": l, "0B": g/(2*l), "1B": g/(2*l)}
right = {"A0": -g/(2*h), "A1": g/(2*h), "0B": h, "1B": -h}


def calculate(w):
    col = defaultdict(Q)
    for k, p in pairs(w):
        x, y = w[k-1], w[(k+2) % len(w)]

        def add(q, value):
            u = list(w)
            u[k], u[(k+1) % len(w)] = q
            u = "".join(u)
            if low(u, True):
                col[u] += value

        for s, i in product(C, D):
            for to, a in [*rows(s, i), *([(i+"B", Q(0))] if s == "A" else [])]:
                if s == "A" and to[1] == "B":
                    a -= right[s+i]*right[to]*(x == "B") + left[s+i]*left[to]*(y == "A")
                else:
                    a *= 1 - (x in C) - (y in C)
                if p == s+i:
                    add(to, a)
                if p == to:
                    add(s+i, a)
        for ok, ket in [(x == "B" and y in D, left), (x in D and y == "A", right)]:
            if ok and p in ket:
                for q in ket:
                    add(q, -ket[p]*ket[q])
    return {u: a for u, a in col.items() if a}


def test(n):
    cases = 0
    for xs, level, s, i in product(product(D, repeat=n), D, C, range(n+1)):
        data = "".join(xs)

        def render(a):
            return "BA"+level+a+level

        w = render(data[:i]+s+data[i:])
        assert permitted(w)
        expected = {w: -l*l-h*h+l*l*(i == 0)+h*h*(i == n)}
        if i < n:
            for pair, value in rows(s, data[i]):
                expected[render(data[:i]+pair+data[i+1:])] = value
        if i > 0:
            for t, b in product(C, D):
                for pair, value in rows(t, b):
                    if pair == data[i-1]+s:
                        expected[render(data[:i-1]+t+b+data[i:])] = value
        got = calculate(w)
        assert got == expected, (w, got, expected)
        cases += 1
    print(n, cases)


if __name__ == "__main__":
    print("bits one-head-columns")
    for n in range(1, 7):
        test(n)
