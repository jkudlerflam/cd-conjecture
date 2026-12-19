"""Rational price and interval Gram test, independent of the physical word checks."""
from functools import lru_cache
from itertools import combinations
import sys

from flint import arb, arb_mat, ctx, fmpq, fmpq_mat


def pair(n, eta):
    m = n+1
    h = fmpq_mat(m*m, m*m)
    for i in range(m):
        for j in range(m):
            k = m*i+j
            h[k, k] = 8 + eta*(int(i == 0)+2*int(i == n)+int(j == n))
            for x in (-1, 1):
                if 0 <= i+x < m:
                    h[k, k+m*x] = -1
                if 0 <= j+x < m:
                    h[k, k+x] = -1
    return h.inv()


def price(n, eta):
    def f(j):
        k = j*(j+1)
        return pair(j, eta)[k, k]

    a, b, c = (f(j) for j in [n-1, n, n+1])
    factor = 2
    slack = factor*(2*b-a-c)/2
    kappa = factor*(c-a)/2
    assert kappa > 0 and slack > 0
    return factor*b-(n+4)*kappa, kappa, slack


def transfer(n, eta):
    m = n+1
    h = arb_mat(pair(n, eta))
    p = (m*n,)
    left = [tuple(i*m+j for j in range(m)) for i in range(m)]
    right = [tuple(j*m+i for j in range(m)) for i in range(m)]

    @lru_cache(None)
    def sub(a, b):
        return arb_mat([[h[i, j] for j in b] for i in a])

    def entry(i, j):
        total = arb(0)
        for places in combinations(range(4), 2):
            a = iter([left[0], left[i]])
            b = iter([right[n], right[j]])
            events = [next(a) if k in places else next(b) for k in range(4)]
            v = sub(p, events[0])
            for x, y in zip(events, events[1:]+[p]):
                v = v*sub(x, y)
            total += v[0, 0]
        return total

    return arb_mat([[entry(i, j) for j in range(n)] for i in range(n)])


def pivots(t):
    a = t+t.transpose()
    n = a.nrows()
    out = []
    for i in range(n):
        v = a[i, i]
        if not v > 0:
            return out
        out.append(v/2)
        for j in range(i+1, n):
            factor = a[j, i]/v
            for k in range(i+1, n):
                a[j, k] = a[j, k]-factor*a[i, k]
    return out


def run(n, m):
    eta = fmpq(1, 2**m)
    assert 0 < eta <= fmpq(1, 16)
    t = transfer(n, eta)
    ps = pivots(t)
    print("n", n, "eta", eta, "positive pivots", len(ps), "of", n, flush=True)
    if len(ps) == n:
        nu, slope, slack = price(n, eta)
        print("approximate nu", arb(nu).str(45), "slope", arb(slope).str(5),
              "slack", arb(slack).str(5))
        print("last pivot", ps[-1].str(5), flush=True)
        return True
    return False


if __name__ == "__main__":
    ctx.prec = 1024
    for arg in sys.argv[1:] or [str(j) for j in range(2, 18, 2)]:
        n = int(arg)
        assert run(n, 3*n+2)
