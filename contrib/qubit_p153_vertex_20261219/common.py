"""Global exclusion of one common reciprocal speed at any multiplicity."""
from math import comb
import numpy as np
from flint import arb, arb_poly
from scipy.optimize import minimize_scalar
from reciprocal import data, mid, projection, split, sq
from reference import archived, BRANCHES


def objective(obs, rays):
    G, B = [], []
    for y, d in zip(obs[:2], rays[:2]):
        G.append(d.T@d)
        B.append(d.T@split(y)[0].reshape(len(y), -1))
    g, h = G
    a, b = B

    def col(x, z):
        return arb_poly([x, 0, z])

    def dot(i, j):
        return arb_poly([a[i]@a[j], a[i]@b[j]+a[j]@b[i], b[i]@b[j]])

    p, q, r = col(g[0, 0], h[0, 0]), col(g[0, 1], h[0, 1]), col(g[1, 1], h[1, 1])
    det = p*r-q*q
    assert all(det[i] > 0 for i in (0, 2, 4))
    captured = r*dot(0, 0) - 2*q*dot(0, 1) + p*dot(1, 1)
    return det*(3-projection(obs, rays))-captured, det*3


def positive(f, maxdepth=42):
    # Homogenize x=t/(1-t), divide by binomial coefficients and bisect.
    def bern(b, depth):
        if all(z > 0 for z in b):
            return depth
        assert depth < maxdepth and b[0] > 0 and b[-1] > 0
        a = [b]
        while len(b) > 1:
            b = [(u+v)/2 for u, v in zip(b, b[1:])]
            a.append(b)
        return max(bern([z[0] for z in a], depth+1),
                   bern([z[-1] for z in reversed(a)], depth+1))
    return bern([f[k]/comb(4, k) for k in range(5)], 0)


def interval(obs, rays):
    num, den = objective(obs, rays)
    # Numerical trial is only used to find two numbers to certify.
    def trial(x):
        return float(num(x)/den(x))
    levels = np.logspace(-5, 2, 60)
    candidates = [minimize_scalar(trial, bounds=(a, b), method="bounded",
                                  options={"xatol": 1.e-14})
                  for a, b in zip(levels, levels[1:])]
    best = min(candidates, key=lambda z: z.fun)
    grid = 10**8
    k = int(np.sqrt(best.fun)*grid)
    lo, hi = arb(k-1)/grid, arb(k+2)/grid
    depth = positive(num-den*lo**2)
    v = arb(float(best.x))
    assert num(v) < den(v)*hi**2
    # Check the quadratic problem by a separate solve at this speed.
    d, e, _ = map(mid, rays)
    y = mid(np.concatenate([split(q)[0] for q in obs[:2]]))
    y = y.reshape(len(y), -1)
    z = np.vstack((d, e*best.x))
    proj = z@np.linalg.lstsq(z, y, rcond=None)[0]
    assert abs(1-(sq(proj)+float(projection(obs, rays)))/3-best.fun) < 1.e-12
    return (k-1)/grid, (k+2)/grid, best.x, depth


def summary(L, rows, average=True):
    for region in ("all", "inner", "central"):
        for metric in ("raw", "unit"):
            a, b, speed, depth = interval(*data(L, rows, region, metric, average))
            print(region, metric, f"{a:.8f} {b:.8f} at {speed:.8g} depth {depth}")


if __name__ == "__main__":
    for name in BRANCHES:
        print(name)
        summary(*archived(name), average=False)
