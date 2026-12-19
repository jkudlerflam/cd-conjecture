"""Check exact operator closure at finite mixing on small tapes."""
import numpy as np
from check import literal


def verify(n, g):
    d = 2**n
    a = []
    for i in range(n):
        op = np.zeros((d, d))
        for x in range(d):
            op[x ^ (1 << i), x] = (-1)**((x % (1 << i)).bit_count())
        a.append(op)
    p = np.diag([(-1)**x.bit_count() for x in range(d)])
    raw, = literal(n, g)
    remainder = raw-np.eye(d*d)*np.trace(raw)/d**2
    t = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            f = -1j*np.kron(a[i], p@a[j])
            t[i, j] = np.vdot(f, raw).real/d**2
            remainder -= t[i, j]*f
    print("n", n, "g", g, "closure", abs(remainder).max(),
          "max transfer", abs(t).max(), "asymmetry", abs(t-t.T).max())
    assert abs(remainder).max() < 1e-14
    # The asymmetry test is only for these parameters.
    assert abs(t-t.T).max() > 1e-19


if __name__ == "__main__":
    verify(2, .8)
    verify(3, .8)
