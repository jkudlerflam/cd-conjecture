"""Certify ratio vs. error with an adaptive cover of all possible speed scales."""
import numpy as np
from flint import arb
from scipy.optimize import minimize_scalar, brentq

from band import problem
from reference import archived, BRANCHES


def cover(p, r, tolerance, high, depth=25):
    # All bands with lowest visible speed >= high lie on this half-line.
    assert p(high, None)[0] > tolerance
    def visit(a, b, n):
        if p(a, r*b)[0] > tolerance:
            return 1, n
        assert n < depth, (a, b, r, tolerance)
        m = (a+b)/2
        left = visit(a, m, n+1)
        right = visit(m, b, n+1)
        return left[0]+right[0], max(left[1], right[1])
    return visit(arb(0), high, 0)


def best(p, r, high):
    return minimize_scalar(lambda a: p(a, a*r, False), bounds=(1.e-7, high),
                           method="bounded", options={"xatol": 1.e-8})


def common(p, high=1):
    sol = best(p, 1., high)
    speed = arb(round(sol.x*10**8))/10**8
    # Leave at least .00010 clearance for interval exclusion.
    unit = 10**4
    k = int(sol.fun*unit)
    lo, hi = arb(k-1)/unit, arb(k+1)/unit
    assert p(speed, speed)[1] < hi
    leaves, depth = cover(p, arb(1), lo, arb(str(high)))
    print("common", (k-1)/unit, (k+1)/unit, "witness", round(sol.x, 8),
          "pieces", leaves, "depth", depth, flush=True)


def ratio(p, budget, high=1, rmax=10, unit=100):
    def diff(r):
        return best(p, r, high).fun-budget
    v = brentq(diff, 1., rmax, xtol=1.e-6)
    k = int(v*unit)
    lo, hi = arb(k-1)/unit, arb(k+1)/unit
    t = best(p, float(hi), high).x
    speed = arb(round(t*10**8))/10**8
    eps = arb(str(budget))
    assert p(speed, hi*speed)[1] < eps
    leaves, depth = cover(p, lo, eps, arb(str(high)))
    print("ratio", budget, (k-1)/unit, (k+1)/unit, "witness", round(t, 8),
          "pieces", leaves, "depth", depth, flush=True)


def summary(L, rows, average=True, budgets=(.05, .1), high=1, rmax=10):
    for metric in ("raw", "unit"):
        print(metric, flush=True)
        p = problem(L, rows, "all", metric, average)
        for eps in budgets:
            ratio(p, eps, high=high, rmax=rmax)
        common(p, high=high)


if __name__ == "__main__":
    for key in BRANCHES:
        print(key)
        summary(*archived(key), average=False)
