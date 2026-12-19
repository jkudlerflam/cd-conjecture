"""Literal physical triples for the five-state wall construction."""
from collections import defaultdict
from itertools import product

import numpy as np

LETTERS = "01ABW"
D, C = "01", "AB"


def local(x):
    """One term starting here. Return diagonal counts and directed transitions.

    Diagonal indices give the high penalty, bounded cost and marker count.
    Transitions carry coefficient, power label and replacement word.
    """
    a, b, c = x
    high = sum([x[:2] == "WW", a == c == "W", x[:2] == "WB",
                x[:2] == "WA" and c != "0", x[1:] == "WA" and a != "A"])
    diag = 3*((a in C)-(a == "W" and b in C)-(x == "AWA"))
    diag += 2*(a == "W" and b in D)
    diag += (a in C and b == "W" and c in D)+(a in C and x[1:] == "AW")
    terms = []
    opposite = {"0": "1", "1": "0", "A": "B", "B": "A"}
    if a != "W":
        if (b in C and c in D) or (b in D and c in C):
            terms.append((1 if set([b, c]) == set("A1") else -1, "walk", a+c+b))
        if b in C and c in D:
            terms.append((1, "mix", a+opposite[b]+opposite[c]))
    if x[:2] == "A0" and c in C:
        terms.append((1, "mix", a+b+opposite[c]))
    if a in C and x[1:] == "AW":
        terms.append((1j if a == "A" else -1j, "mix", opposite[a]+b+c))
    for lo, hi in (("AWA", "BWB"), ("WA0", "WBA"),
                   ("WB0", "W0B"), ("AWB", "AW1")):
        if x in (lo, hi):
            terms.append((1, "relay", hi if x == lo else lo))
    if a in D and b in D:
        terms.append((-1j if b == "0" else 1j, "beta", opposite[a]+opposite[b]+c))
    return (int(high), int(diag), int(a == "W")), terms


TRIPLES = ["".join(row) for row in product(LETTERS, repeat=3)]
TABLE = {x: local(x) for x in TRIPLES}


def bond(t, g, nu):
    """125-by-125 repeated physical interaction in lexicographic product order."""
    h = np.zeros((125, 125), complex)
    scale = {"walk": 1., "mix": g, "relay": t**-3, "beta": t**4*g**4}
    for j, x in enumerate(TRIPLES):
        (q, k, w), terms = TABLE[x]
        h[j, j] += t**-8*q+k+(2*t*t+nu*t**4)*w
        for m, key, y in terms:
            h[TRIPLES.index(y), j] += m*scale[key]
    return h


def paths(word):
    out = defaultdict(complex)
    high = cost = markers = 0
    for i in range(len(word)):
        rest = word[i:]+word[:i]
        (q, k, w), terms = TABLE[rest[:3]]
        high += q
        cost += k
        markers += w
        for m, key, y in terms:
            r = y+rest[3:]
            dest = r[-i:]+r[:-i] if i else r
            out[key, dest] += m
    return (high, cost, markers), out


def free(d):
    h = 4*np.eye(d+1)-np.eye(d+1, k=1)-np.eye(d+1, k=-1)
    h[-1, -1] += 1
    return h


def diagonal_return(d):
    a, v = np.linalg.eigh(free(d))
    return (v[-1]**2) @ (1/(a[:, None]+a[None, :])) @ (v[0]**2)


def controls(n):
    v = [diagonal_return(d) for d in [n-1, n, n+1]]
    kappa = v[2]-v[0]
    return 2*v[1]-(n+4)*kappa, kappa
