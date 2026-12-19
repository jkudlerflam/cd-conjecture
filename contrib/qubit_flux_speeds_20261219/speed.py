"""Exact checks for two by two probe pairs, using integer quartics."""
from pathlib import Path
import json
from fractions import Fraction
from itertools import permutations
from math import gcd, lcm

HERE = Path(__file__).resolve().parent
SCALE = 10**14
N = 10**7


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def sturm(p):
    """Count distinct strictly positive roots by signed remainders."""
    a = trim(p[:])
    assert a
    b = trim([j*x for j, x in enumerate(a)][1:])
    seq = [a]
    while b:
        seq.append(b)
        c = list(a)
        while len(c) >= len(b):
            t = Fraction(c[-1], b[-1])
            for i in range(1, len(b)+1):
                c[-i] -= t*b[-i]
            trim(c)
        s = lcm(*(x.denominator for x in c))
        a, b = b, [-int(s*x) for x in c]
    def variations(v):
        return sum(x*y < 0 for x, y in zip(v, v[1:]))
    return (variations([next(x for x in f if x) for f in seq])
            - variations([f[-1] for f in seq]))


def det(A):
    """Polynomial determinant of a matrix of (constant, slope) pairs."""
    n = len(A)
    out = [0]*(n+1)
    for perm in permutations(range(n)):
        term = [(-1)**sum(i > j for h, i in enumerate(perm) for j in perm[h+1:])]
        for row, j in enumerate(perm):
            a, b = A[row][j]
            term = [a*x+b*y for x, y in zip(term+[0], [0]+term)]
        out = [x+y for x, y in zip(out, term)]
    g = gcd(*out)
    assert g
    return [v//g for v in out]


def pos(A):
    for n in range(1, len(A)+1):
        d = sum(det([row[:n] for row in A[:n]]))
        assert d != 0
        if d < 0:
            return False
    return True


def combine(A, x, U, y):
    return [[x*a+y*b for a, b in zip(u, v)] for u, v in zip(A, U)]


def constant(A):
    return [[(v, 0) for v in row] for row in A]


def join(L, R, M, factor):
    return [constant(L)[i]+[(factor*m, 0) for m in M[i]] for i in range(2)]+[
        [(factor*M[j][i], 0) for j in range(2)]+constant(R)[i] for i in range(2)]


def fits(data, a, b, flux=True):
    assert 0 < a < b
    A, U, _, _, B, V, _, _, M, _ = data
    low = [combine(G, b, H, -N) for G, H in [(A, U), (B, V)]]
    high = [combine(G, -a, H, N) for G, H in [(A, U), (B, V)]]
    if any(not pos(constant(Z)) for Z in low+high):
        return False
    if not flux:
        return True
    L, R = [[[(a*a*l, b*b*h) for l, h in zip(row, row2)]
             for row, row2 in zip(X, Y)] for X, Y in zip(low, high)]
    m = N*N*(b-a)
    # The bottom two rows are multiplied by z to clear inverse powers.
    P = [L[i]+[(m*x, 0) for x in M[i]] for i in range(2)]+[
         [(0, m*M[j][i]) for j in range(2)]+[(h, l) for l, h in R[i]] for i in range(2)]
    if not pos(P):
        return False
    roots = sturm(det(P))
    if roots:
        # A simple root gives a sign change. Multiple roots need a different test.
        assert not repeated(det(P))
        return False
    return True


def repeated(p):
    a = trim([Fraction(x) for x in p])
    b = trim([j*x for j, x in enumerate(a)][1:])
    while b:
        while len(a) >= len(b):
            t = a[-1]/b[-1]
            for i in range(1, len(b)+1):
                a[-i] -= t*b[-i]
            trim(a)
        a, b = b, a
    return len(a) > 1


def bracket(fn, lo=1, hi=N-1):
    """First false of a decreasing Boolean test."""
    assert fn(lo) and not fn(hi)
    while lo+1 < hi:
        m = (lo+hi)//2
        if fn(m):
            lo = m
        else:
            hi = m
    return lo


def report(data):
    A, U, _, _, B, V, _, _, M, _ = data
    for Z in [A, B, U, V]:
        assert Z[0][1] == Z[1][0] and pos(constant(Z))
    def max_ok(b):
        return all(pos(constant(combine(X, b, Y, -N))) for X, Y in ((A, U), (B, V)))
    top = bracket(lambda b: not max_ok(b))+1
    # Upper endpoint forced by the direct data already exceeds the flux bound.
    scaled = [combine(T, top-1, T, 0) for T in (U, V)]
    assert pos(join(*scaled, M, N))
    vals = [bracket(lambda a: fits(data, a, N, False)), top]
    for cap in (top, 35*N//100, N//2, N):
        vals.append(bracket(lambda a: fits(data, a, cap), hi=cap-1))
    return vals


if __name__ == "__main__":
    print("denominator", N)
    print("strip set | direct_floor_lower direct_cap_upper | floor_lower at cap, .35, .50, 1")
    for label, data in json.loads((HERE/"inputs.json").read_text()).items():
        print(label, *report(data))
