"""Exact two-step elimination on short rings. C and bits all look like '.' here."""

import collections
import functools
from fractions import Fraction as Q
from itertools import product

MEM = "ab"


def replace(word, j, x):
    return word[:j] + x + word[j + 1:]


def positions(word):
    return range(len(word))


def pairs(word):
    return zip(word, word[1:] + word[:1])


@functools.lru_cache(maxsize=32768)
def mm(word):
    return sum(x in MEM and y in MEM for x, y in pairs(word))


def t_moves(word):
    for j, (x, y) in enumerate(pairs(word)):
        if y in MEM and x in "Fa":
            yield replace(word, j, "F" if x == "a" else "a")


@functools.lru_cache(maxsize=32768)
def price(word):
    total = 0
    for j, x in enumerate(word):
        if x == "F":
            r = word[(j + 1) % len(word)]
            k = (word[j - 1] in MEM) + (r in MEM)
            total += (k != 1) + (r == "F")
    return total


def w_moves(word):
    for j, x in enumerate(word):
        k = (word[j - 1] == "F") + (word[(j + 1) % len(word)] == "F")
        if x == "." or k == 1:
            continue
        for y in "F" if x in MEM else MEM:
            v = replace(word, j, y)
            if not mm(v):
                yield v, 1 - k


def check_u(word):
    value = word.count("F")
    for x, y in pairs(word):
        value += (x == y == "F") - (x in MEM and y == "F") + 3 * (x == "F" and y in MEM)
    out = collections.Counter({word: Q(value)})
    for v in t_moves(word):
        assert mm(v)
        for u in t_moves(v):
            if not mm(u):
                out[u] -= Q(4, mm(v))
    out[word] -= price(word)
    assert not any(out.values()), (word, out)


def check_n(word):
    out = collections.Counter()
    for v, a in w_moves(word):
        assert price(v)
        for u, b in w_moves(v):
            if not price(u):
                out[u] -= Q(5 * a * b, 12 * price(v))
    for j, x in enumerate(word):
        if x in MEM:
            k = (word[j - 1] == "F") + (word[(j + 1) % len(word)] == "F")
            for y in MEM:
                out[replace(word, j, y)] += Q(5 * (1 - k), 12) + Q(k == 2, 2)
    assert not any(out.values()), (word, out)


if __name__ == "__main__":
    print("length  no-MM  regular")
    for length in range(4, 9):
        first = second = 0
        for xs in product(".Fab", repeat=length):
            w = "".join(xs)
            if mm(w):
                continue
            check_u(w)
            first += 1
            if price(w) == 0:
                check_n(w)
                second += 1
        print(f"{length:6} {first:6} {second:8}")
