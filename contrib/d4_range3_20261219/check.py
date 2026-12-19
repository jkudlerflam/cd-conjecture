"""Physical column check for both eliminations. Only NumPy and Python 3."""
from itertools import product

import numpy as np

from model import C, D, LETTERS, R, S, TABLE, bond, counts, high, paths


def pieces(w):
    # Count maximal runs by cyclic starts in a legal word.
    u = w+w[:4]
    runs = [next(k for k in range(1, 5) if u[i+k] in D)
            for i in range(len(w)) if w[i] in C and w[i-1] in D]
    return runs.count(4), runs.count(2), runs.count(1)


def small():
    m = bond(.4, .126, .03, .4)
    assert np.allclose(m, m.conj().T)
    for name in ("walk", "mix", "contact", "source", "beta"):
        print(name, sum(ty == name for _, row in TABLE.values() for ty, _, _ in row))
    print("diagonal", sum(any(diag) for diag, _ in TABLE.values()))
    for length in range(5, 10):
        good = 0
        for row in product(LETTERS, repeat=length):
            x = "".join(row)
            if counts(x)[1]:
                continue
            good += 1
            m, a, h = pieces(x)
            assert counts(x) == (0, 0, m, 2*a+3*h)
            out = high(x)
            assert all(k or z == x for k, z in out)
            shift = 3*m+2*out.get((0, x), 0).real
            assert abs(shift) <= 4*(a+h)+1e-12
            weights = {"walk": 0, "mix": 0}
            for (ty, z), v in paths(x, weights).items():
                if not counts(z)[1]:
                    weights[ty] += abs(v)
                    assert pieces(z) == (m, a, h)
            assert weights["walk"] <= 2*h and weights["mix"] <= 3*h
        print(length, good)


def active(l, r, de, a, b):
    def put(w, j, name):
        return w[:j]+name+w[j:]
    return de[0]+"BA"+de[1]+put(r, *b)+"0AABB1"+put(l, *a)


def neutral(l, r):
    x = "AABB1"+r+"0AABB1"+l+"0"
    assert counts(x) == (0, 0, 2, 0)
    expected = {(0, x): -3, (2, x): -4}
    for d, e in product(range(2), repeat=2):
        w = str(d)+str(e)
        weight = -R[d]*R[e]*(1/(2+2*d)+1/(2+2*e))
        y = active(l, r, w, (len(l), S[d]), (0, S[e]))
        expected[2, y] = weight
        z = active(r, l, w, (len(r), S[d]), (0, S[e]))
        j = 6+len(l)
        expected[2, z[j:]+z[:j]] = weight
    out = high(x)
    assert out.keys() == expected.keys(), (x, out, expected)
    assert max(abs(v-expected[k]) for k, v in out.items()) < 1e-13
    beta = {y: a for (ty, y), a in paths(x, ["beta"]).items() if not counts(y)[1]}
    want = {}
    for start, w in [(5, r), (11+len(r), l)]:
        for k in range(len(w)-1):
            i = start+k
            y = x[:i]+"".join(str(1-int(b)) for b in x[i:i+2])+x[i+2:]
            want[y] = -1j*(-1)**int(w[k+1])
    assert beta == want, (x, beta, want)


def virtual(l, r, de, a, b):
    x = active(l, r, de, a, b)
    assert counts(x) == (0, 0, 1, 8)
    cost = high(x, ("contact",))
    assert cost == {(0, x): (-3+(a[0] == 0)-(b[0] == len(r)))/2}, (x, a, b, cost)
    out = {(k, y): z for (k, y), z in paths(x, ("walk", "mix")).items()
           if not counts(y)[1]}
    expected = {}

    def add(left, w, j, h, ty, v):
        y = active(w, r, de, (j, h), b) if left else active(l, w, de, a, (j, h))
        expected[ty, y] = v

    for left, tape, (j, s) in [(True, l, a), (False, r, b)]:
        opp = "B" if s == "A" else "A"
        for step in (-1, 1):
            if 0 <= j+step <= len(tape):
                bit = tape[min(j, j+step)]
                add(left, tape, j+step, s, "walk", 1 if s == "A" and bit == "1" else -1)
        if j < len(tape):
            w = tape[:j]+str(1-int(tape[j]))+tape[j+1:]
            add(left, w, j, opp, "mix", 1)
        if (left and j == 0) or (not left and j == len(tape)):
            add(left, tape, j, opp, "mix", 1 if left else (1j if s == "A" else -1j))
    assert out == expected, (x, l, r, de, a, b, out, expected)


def two_intervals(max_bits):
    targets = virtuals = 0
    for total in range(max_bits+1):
        for n in range(total+1):
            for bits in product(D, repeat=total):
                l = "".join(bits[:n])
                r = "".join(bits[n:])
                neutral(l, r)
                targets += 1
                for de, i, a, j, b in product(["00", "01", "10", "11"],
                                              range(n+1), C, range(total-n+1), C):
                    virtual(l, r, de, (i, a), (j, b))
                    virtuals += 1
    print("neutral", targets, "active", virtuals)


if __name__ == "__main__":
    small()
    two_intervals(5)
