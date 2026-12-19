"""Exact directed-path weights for the local penalty rotations through degree six."""
from collections import Counter
from functools import lru_cache
from fractions import Fraction as Q
from itertools import accumulate
from math import factorial
import sys

import sympy as sp


def multiply(a, b):
    out = Counter()
    for (i, k), x in a.items():
        if x:
            for (l, j), y in b.items():
                if l == k and y:
                    out[i, j] += x*y
    return out


@lru_cache(None)
def weight(charges, steps):
    # Lower triangular formal path algebra, product running from column to row.
    m = len(steps)
    degree = [0]+list(accumulate(steps))
    X = Counter({(i, i): Q(d) for i, d in enumerate(charges)})
    for i in range(m):
        X[i+1, i] = Q(1)
    I = Counter({(i, i): Q(1) for i in range(m+1)})
    for k in range(1, degree[-1]+1):
        S = {(i, j): x/(charges[i]-charges[j]) for (i, j), x in X.items()
             if x and degree[i]-degree[j] == k and charges[i] != charges[j]}
        if not S:
            continue
        left, right, P = I.copy(), I.copy(), I
        for h in range(1, m+1):
            P = multiply(P, S)
            if not P:
                break
            for key, x in P.items():
                left[key] += x/factorial(h)
                right[key] += (-1)**h*x/factorial(h)
        X = multiply(left, multiply(X, right))
    return X[m, 0]


x, y = sp.symbols("x y")


def collect(L, order, start, endN):
    masks = [(1 << i, 1 << ((i+1) % L)) for i in range(L)]
    cnt = Counter()
    full = (1 << L)-1

    def visit(w, r, charges, steps, hops, sites, amp):
        n = w.bit_count()
        d = (w & (((w << 1) & full) | (w >> (L-1)))).bit_count()
        if r < abs(n-endN)//2 or (n-endN-2*r) % 4:
            return
        charges += (d,)
        if not r:
            if d:
                return
            if endN == 2:
                i = (w & -w).bit_length()-1
                j = w.bit_length()-1
                if 2*(j-i) > L:
                    dist, first = L+i-j, j
                else:
                    dist, first = j-i, i
                if first % 2:
                    amp = -amp
            else:
                dist = 0
            cnt[dist, hops, sites, charges, steps] += amp
            return
        if r >= 2 and n and abs(n-endN) <= 2*(r-2):
            visit(w, r-2, charges, steps+(2,), hops, sites+1, n*amp)
        create = n+2 <= endN+2*(r-1)
        hop = r >= 2 and abs(n-endN) <= 2*(r-2)
        for i, (p, q) in enumerate(masks):
            b = w & (p+q)
            if b == p+q or (not b and create):
                # T has coefficient -(-1)^i in the positive-B convention.
                visit(w ^ (p+q), r-1, charges, steps+(1,), hops, sites,
                      amp if i % 2 else -amp)
            elif hop and b in (p, q):
                visit(w ^ (p+q), r-2, charges, steps+(2,), hops+1, sites, amp)

    if start:
        visit(start, order, (), (), 0, 0, 1)
    else:
        # All translates of the first T give the same contracted term.
        visit(3, order-1, (0,), (1,), 0, 0, -L)
    acc = Counter()
    for (d, a, b, charges, steps), amp in cnt.items():
        if amp:
            acc[d, a, b] += 2*amp*weight(charges, steps)
    out = Counter()
    for (d, a, b), val in acc.items():
        if val:
            out[d] += sp.Rational(val.numerator, val.denominator)*x**a*y**b
    return out


def main(L):
    assert L >= 56 and L % 4 == 0
    c0 = collect(L, 4, 0, 0)[0]/L
    print("C vacuum", c0, flush=True)
    assert sp.expand(c0-(4*y+sp.Rational(22, 3))) == 0
    b = collect(L, 3, 0, 2)
    assert b == {3: 4*L*sp.Rational(1, 3)}
    c4 = collect(L, 6, 0, 0)[0]/L
    print("F4 vacuum", c4, flush=True)
    f = collect(L, 5, 0, 2)
    print("F3", {i: f[i]/L for i in sorted(f) if f[i]}, flush=True)
    for d in range(3, 16, 2):
        row = collect(L, 4, 1+(1 << d), 2)
        row[d] = sp.expand(row[d]-L*c0)
        print("C", d, {j: row[j] for j in sorted(row) if row[j]}, flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 56)
