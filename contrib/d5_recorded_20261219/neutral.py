"""Check the alternating bond on neutral windows, including bad guard bits."""
from collections import Counter
from itertools import product

from gates import D, U, Y, changes, edges, put, regular
from low import MOVES, neutral

V = set(U) | {"AW"}
CC = {"AA", "AB", "BA", "BB"}
BAD = CC | {"BW", "WA"}
BA_IMAGES = {"AW": "BAWB", "0A": "BAWWB", "B1": "AWWBA"}
FOUR = {"AAAB", "ABBB", "BBAB", "ABAA"}


def charged(x):
    return [(i, p) for i, p in edges(x) if p in BAD]


def block(x, i):
    j = i + len(x)
    line = x * 3
    while line[j-1] not in D:
        j -= 1
    k = j
    while line[k] not in D:
        k += 1
    return line[j:k]


def check_four():
    reached = {"AAAB"}
    for _ in range(len(FOUR)):
        for x in list(reached):
            assert x.count("AB") == 1
            for i in range(3):
                p = x[i:i+2]
                if p in {"AA", "BB"}:
                    q = "BB" if p == "AA" else "AA"
                    reached.add(x[:i] + q + x[i+2:])
                if p == "AB":
                    for q in Y:
                        assert not regular("0" + x[:i] + q + x[i+2:] + "0")
    assert reached == FOUR


def check(x, counts):
    assert neutral(x)
    assert not any(p in Y for _, p in edges(x))
    for i, p in edges(x):
        if p in V:
            assert p in BA_IMAGES
            y = put(x, i, "BA")
            counts[p] += 1
            assert charged(y) == [(i, "BA")]
            assert block(y, i) == BA_IMAGES[p]
            assert not any(q in Y for _, q in edges(y))
            for j, q in edges(y):
                if q in V or q == "WW":
                    z = put(y, j, "BA" if q in V else "AA")
                    assert len(charged(z)) >= 2, (x, y, z)
            for q in V:
                z = put(x, i, q)
                assert all(r != "BA" for _, r in charged(z)), (x, z)
        if p == "WW":
            y = put(x, i, "AA")
            counts[p] += 1
            assert block(y, i) == "AAAB"
    for y, _ in changes(x, MOVES):
        assert regular(y), (x, y)


if __name__ == "__main__":
    check_four()
    print("all-C component", sorted(FOUR))
    for m in (2, 3, 4):
        tally = Counter()
        count = 0
        for bits in product(D, repeat=2*m):
            word = "AWWB" + "".join(bits[:m]) + "AWWB" + "".join(bits[m:])
            check(word, tally)
            count += 1
        print("gap", m, "words", count, "emissions", sorted(tally.items()))
