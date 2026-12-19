"""Four physical symbols. Directed triples and the first two compressions."""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import sqrt

import numpy as np

C, D, LETTERS = "AB", "01", "01AB"
TRIPLES = ["".join(p) for p in product(LETTERS, repeat=3)]
S = "AB"
R = [1., sqrt(2.)]


def rule(x):
    a, b, c = x
    # Hard constraints and a secondary scale on all forbidden words.
    if b in C and a in C and c in C:
        forbidden = x not in ("AAB", "ABB")
    elif b in C and c in C:
        forbidden = x != "0AA" and x[1:] != "BA"
    elif a in C and b in C:
        forbidden = x != "BB1" and x[:2] != "BA"
    else:
        forbidden = False
    large = int(x in ("AAA", "BBB", "BBA", "ABA"))
    if a in D and x[1:] == "AB":
        large = 1
    if a in D and x[1:] == "BB":
        large = 1+2*int(a)
    if c in D and x[:2] == "AA":
        large = 1+2*int(c)
    assert not large or forbidden
    neutral = int(x[:2] == "AA")
    short = int(x[:2] == "BA")
    mobile = int(a in C)-4*neutral-2*short
    diag = 3*mobile+2*short
    terms = []
    opp = dict(zip(LETTERS, "10BA"))

    def pair(v, w, kind, coeff):
        if x == v:
            terms.append((kind, w, coeff))
        if x == w:
            terms.append((kind, v, coeff.conjugate()))

    # The two ways of placing a spectator add to 1 - C_left - C_right.
    for j in (0, 1):
        h, f = x[j:j+2]
        if (h in C) != (f in C):
            y = x[:j]+f+h+x[j+2:]
            factor = 0.5-int(x[2-2*j] in C)
            value = 1 if set([h, f]) == set("A1") else -1
            terms.append(("walk", y, factor*value))
    if a in C and b in D and c in D:
        terms.append(("mix", opp[a]+opp[b]+c, 1))
    pair("B1A", "B1B", "mix", 1)
    pair("A0A", "B0A", "mix", 1j)
    pair("0AA", "ABA", "contact", 1)
    pair("BB1", "BBB", "contact", 1)
    for j, s in enumerate(S):
        pair("0AA", s+str(j)+"B", "source", R[j])
        pair("BB1", "A"+str(j)+s, "source", R[j])
    if a in D and b in D:
        terms.append(("beta", opp[a]+opp[b]+c, -1j*(-1)**int(b)))
    return (large, int(forbidden), neutral, diag), terms


TABLE = {x: rule(x) for x in TRIPLES}


@lru_cache(maxsize=300000)
def counts(x):
    r = x+x[:2]
    p = q = w = e = 0
    for i in range(len(x)):
        a, b, c, d = TABLE[r[i:i+3]][0]
        p += a
        q += b
        w += c
        e += d
    return p, q, w, e


def paths(x, kinds=None):
    out = defaultdict(complex)
    for i in range(len(x)):
        r = x[i:]+x[:i]
        for name, y, coeff in TABLE[r[:3]][1]:
            if kinds is not None and name not in kinds:
                continue
            temp = y+r[3:]
            out[name, temp[-i:]+temp[:-i] if i else temp] += coeff
    return {u: v for u, v in out.items() if v != 0}


def high(x, kinds=("contact", "source")):
    """Coefficients of the negative high return, before scales and counterterms."""
    assert counts(x)[1] == 0
    out = defaultdict(complex)
    for (kind, y), a in paths(x, kinds).items():
        p, q, _, _ = counts(y)
        assert p > 0, (kind, x, y, p, q)
        for (name, z), b in paths(y, kinds).items():
            if not counts(z)[1]:
                out[(kind == "source")+(name == "source"), z] -= a*b/p
    return {u: v for u, v in out.items() if abs(v) > 1e-13}

def bond(t, g, eta, nu):
    """Repeated matrix on three sites in lexicographic product order."""
    h = np.zeros((64, 64), complex)
    scale = {"walk": 1, "mix": g, "beta": t**4*g**4,
             "contact": sqrt(2*eta)*t**-6, "source": t**-5}
    for j, x in enumerate(TRIPLES):
        (p, q, w, e), row = TABLE[x]
        h[j, j] = t**-12*p+t**-7*q+e+(3*eta+2*t*t+t**4*nu)*w
        for name, y, a in row:
            h[TRIPLES.index(y), j] += a*scale[name]
    return h


def path(d, a=0., b=0.):
    m = 4*np.eye(d+1)-np.eye(d+1, k=1)-np.eye(d+1, k=-1)
    m[0, 0] += a
    m[-1, -1] += b
    return m
