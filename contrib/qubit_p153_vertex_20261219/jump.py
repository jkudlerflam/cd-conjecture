"""Exact joint-error limit as the within-pair speed ratio decreases to one."""
from flint import arb
from band import problem
from reciprocal import data, sq
from audit import archived
from reference import archived as four, BRANCHES


def bracket(a, b):
    k = int(float(a)*10**8)-1
    j = int(float(b)*10**8)+1
    assert a > arb(k)/10**8 and b < arb(j)/10**8
    assert j-k < 30
    return f"[{max(0,k)/10**8:.8f}, {j/10**8:.8f}]"


def report(L, rows, average=True):
    for m in ("raw", "unit"):
        obs, _ = data(L, rows, "all", m, average)
        parts = []
        for y in obs:
            Y = y.reshape(-1, 3, 3, 4, 4)
            diff = (Y-Y[::-1].transpose(0, 2, 1, 4, 3))/2
            parts.append(sq(diff))
        floor = (sum(parts)/3).sqrt()
        F = parts[2].sqrt()
        a, b = problem(L, rows, "all", m, average, False)(0, None)
        c, d = problem(L, rows, "all", m, average, True)(0, None)
        def limit(x):
            return ((2*x*x+parts[2])/3).sqrt()
        assert limit(b) < c
        print(m, "PT joint", bracket(floor, floor), "flux", bracket(F, F))
        print(m, "C,H reciprocal", bracket(a, b))
        print(m, "joint reciprocal", bracket(c, d), "one-sided limit",
              bracket(limit(a), limit(b)))


if __name__ == "__main__":
    for key in BRANCHES:
        print(key)
        report(*four(key), False)
    print("phase 1.53 even128")
    report(*archived(128))
