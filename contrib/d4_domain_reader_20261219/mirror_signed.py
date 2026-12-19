"""Splitting of the signed mirror thresholds in the weak-read derivative."""
import numpy as np
from scipy.linalg import eigh
from mirror import derivative, limit


def thresholds(a, b):
    # a - eta b
    return eigh(a, b)


def check(n, d, gap):
    r = n//2
    s = np.s_[:r, :r]
    Q, T = limit(n), limit(n, gap)
    centers, v = thresholds(Q[s], T[s])
    width = np.array([2*p[-1]*(Q-e*T)[r, :r]@p for e, p in zip(centers, v.T)])
    x = np.eye(n)[:r]
    y = x[:, ::-1]*d**(2*np.arange(r)[:, None]+1-n)
    G, H = derivative(n, d), derivative(n, d, gap)
    local = thresholds(G[s], H[s])[0]
    lo, hi = (thresholds(z@G@z.T, z@H@z.T)[0] for z in (x-y, x+y))
    middle = np.linalg.eigvals(np.linalg.solve((x+y)@H@(x-y).T, (x+y)@G@(x-y).T))
    assert np.all(np.isreal(middle))
    middle = np.sort(middle.real)
    assert np.all(np.minimum(lo, hi) < middle) and np.all(middle < np.maximum(lo, hi))
    assert np.all(np.maximum(lo, hi)[:-1] < np.minimum(lo, hi)[1:])
    print("n", n, "D", int(d), "wall gap", gap)
    for i in range(r):
        print("  limit %.7g  D*halfwidth %.7g predicted %.7g  zero %.10g  D*offset %.3g" %
              (centers[i], (hi[i]-lo[i])*d/2, width[i], middle[i],
               d*(middle[i]-local[i])))


if __name__ == "__main__":
    for n in (2, 4, 6, 8):
        for d in (1e3, 1e4):
            check(n, d, 1.)
