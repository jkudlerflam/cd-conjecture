"""Side-specific reciprocal speed thresholds. All printed brackets use exact endpoints."""
import numpy as np
from scipy.optimize import brentq
from flint import arb

from band import problem
from reference import archived, BRANCHES


def boundary(p, eps, floor, unit, maxv=1.):
    def side(x, verify=False):
        return p(x, None, verify) if floor else p(0, x, verify)
    sign = 1 if floor else -1
    fun = lambda x: sign*(side(x)-eps)
    assert fun(0.) < 0 and fun(maxv) > 0
    z = brentq(fun, 0., maxv, xtol=1.e-11)
    n = int(z*unit)
    budget = arb(str(eps))
    for i in (0, 1, 2, 5, 10, 100):
        a, b = n-i, n+1+i
        A, B = side(arb(a)/unit, True), side(arb(b)/unit, True)
        feasible, infeasible = (A, B) if floor else (B, A)
        if feasible[1] < budget and infeasible[0] > budget:
            return a, b
    raise ArithmeticError("bracket not certified")


def unrestricted(p):
    lb, ub = p(0, None)
    k = int(float(lb)*1.e8)-1
    j = int(float(ub)*1.e8)+1
    assert lb > arb(k)/10**8 and ub < arb(j)/10**8
    assert j-k < 30
    return k/10**8, j/10**8


def summary(L, rows, average=True, budgets=(.03, .05, .10, .15), unit=100000,
            regions=("all",)):
    for region in regions:
        for metric in ("raw", "unit"):
            p = problem(L, rows, region, metric, average)
            a, b = unrestricted(p)
            print(region, metric, "unrestricted", f"{a:.8f} {b:.8f}", flush=True)
            for eps in budgets:
                if eps < a:
                    continue
                assert eps > b
                left = boundary(p, eps, True, unit)
                right = boundary(p, eps, False, unit)
                ratio = (1000*right[0])//left[1]
                print(f"{eps:.4g} slow", *(str(z/unit) for z in left),
                      "fast", *(str(z/unit) for z in right), "ratio >", ratio/1000,
                      flush=True)


if __name__ == "__main__":
    for name in BRANCHES:
        print(name)
        summary(*archived(name), average=False)
