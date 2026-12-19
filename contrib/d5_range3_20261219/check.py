"""Finite column checks of the two eliminations on the physical triples."""
from collections import defaultdict
from functools import lru_cache
from itertools import product

import numpy as np

from model import C, D, LETTERS, TABLE, bond, controls, paths


@lru_cache(maxsize=200000)
def bad(x):
    r = x+x[:2]
    return sum(TABLE[r[i:i+3]][0][0] for i in range(len(x)))


def mobile(x):
    tot = 0
    for j, c in enumerate(x):
        if c not in C or x[j-1] == "W":
            continue
        if (x+x[:2])[j:j+3] != "AWA":
            tot += 1
    return tot


def check_global():
    h = bond(.37, .12, .04)
    assert np.allclose(h, h.conj().T)
    counts = defaultdict(int)
    for x in TABLE:
        for _, ty, y in TABLE[x][1]:
            assert [i for i, t in enumerate(x) if t == "W"] == [i for i, t in enumerate(y) if t == "W"]
            counts[ty] += 1
    print("directed off-diagonal triples", dict(counts))
    for l in range(4, 8):
        count = zeros = 0
        for row in product(LETTERS, repeat=l):
            x = "".join(row)
            if bad(x):
                continue
            count += 1
            k = mobile(x)
            j = sum((x+x[0]).count("W"+s) for s in D)
            (_, e, _), terms = paths(x)
            r = 0
            for (ty, y), a in terms.items():
                if ty == "relay":
                    assert bad(y), (x, y)
                elif ty in ("walk", "mix") and not bad(y):
                    assert all(x[i+1-l] == y[i+1-l] for i in range(l) if x[i] == "W")
                    assert mobile(y) == k
                    r += abs(a)*(1 if ty == "walk" else 1/6)
            assert e-r+1e-12 >= .5*k+2*j, (x, e, r, k, j)
            if k+j == 0:
                zeros += 1
                assert e == r == 0
        print(f"L={l} low={count} neutral={zeros}")


def insert(w, i, h):
    return w[:i]+h+w[i:]


def word(l, r, tag, a, b):
    return (
        "W"+tag+insert(r, *b)+"AWA0"+insert(l, *a))


def neutral(l, r):
    x = "WA0"+r+"AWA0"+l+"A"
    (_, cost, markers), terms = paths(x)
    assert bad(x) == cost == 0 and markers == 2
    got = defaultdict(complex)
    for (ty, y), a in terms.items():
        if ty == "relay":
            assert bad(y) == 1
            for (kind, z), b in paths(y)[1].items():
                if kind == "relay" and not bad(z):
                    got[z] += a*b
    want = {x: 4}
    for tag, name in [("0", "B"), ("1", "A")]:
        want[word(l, r, tag, (len(l), name), (0, name))] = 1
        # The coordinate frame must stay fixed.
        y = word(r, l, tag, (len(r), name), (0, name))
        j = 4+len(l)
        want[y[j:]+y[:j]] = 1
    assert got == want, (x, got, want)
    beta = {y: a for (ty, y), a in terms.items() if ty == "beta" and not bad(y)}
    expect = {}
    for start, tape in [(3, r), (7+len(r), l)]:
        for i in range(len(tape)-1):
            j = start+i
            y = x[:j]+"".join(str(1-int(t)) for t in x[j:j+2])+x[j+2:]
            expect[y] = -1j*(-1)**int(tape[i+1])
    assert beta == expect, (x, beta, expect)


def virtual(l, r, tag, a, b):
    x = word(l, r, tag, a, b)
    (_, e, _), terms = paths(x)
    assert bad(x) == 0
    assert e == 8+(a[0] == len(l))+(b[0] == len(r)), (x, a, b, e)
    got = {(ty, y): z for (ty, y), z in terms.items()
           if ty in ("walk", "mix") and not bad(y)}
    want = {}

    def add(left, w, j, h, ty, v):
        y = word(w, r, tag, (j, h), b) if left else word(l, w, tag, a, (j, h))
        want[ty, y] = v

    for left, tape, (j, s) in [(True, l, a), (False, r, b)]:
        opp = "B" if s == "A" else "A"
        for step in (-1, 1):
            if 0 <= j+step <= len(tape):
                passed = tape[min(j, j+step)]
                add(left, tape, j+step, s, "walk", 1 if s == "A" and passed == "1" else -1)
        if j < len(tape):
            w = tape[:j]+str(1-int(tape[j]))+tape[j+1:]
            add(left, w, j, opp, "mix", 1)
        if (left and j == 0) or (not left and j == len(tape)):
            value = 1 if left else (1j if s == "A" else -1j)
            add(left, tape, j, opp, "mix", value)
    assert got == want, (x, a, b, got, want)


def check_pair(max_bits):
    count = cols = 0
    for total in range(max_bits+1):
        for d in range(total+1):
            for bits in product(D, repeat=total):
                l, r = "".join(bits[:d]), "".join(bits[d:])
                neutral(l, r)
                count += 1
                for tag, i, a, j, b in product(D, range(d+1), C, range(total-d+1), C):
                    virtual(l, r, tag, (i, a), (j, b))
                    cols += 1
    print("neutral two-wall columns", count, "virtual columns", cols)


if __name__ == "__main__":
    check_global()
    check_pair(5)
    for n in (2, 4):
        print(n, "approximate nu and supporting slope", *controls(n))
