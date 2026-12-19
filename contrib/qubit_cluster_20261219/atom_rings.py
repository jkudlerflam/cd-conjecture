"""Independent periodic check without subtracting the pair profile analytically."""
from itertools import combinations
from math import sqrt

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from atom_bound import coefficient, critical
from flint import arb


def states(L, n):
    return [w for w in combinations(range(L), n)
            if all(w[i]-w[i-1]+(L if not i else 0) >= 2 for i in range(n))]


def energy(L, u, z, N):
    mu = 2-2*u+z
    space = states(L, N+2)
    ix = {w: i for i, w in enumerate(space)}
    # Build the pi momentum isometry, retaining short even orbits.
    cols, rows, vals, seen = [], [], [], set()
    num = 0
    for w in space:
        if w in seen:
            continue
        orbit = []
        v = w
        while v not in seen:
            orbit.append(v)
            seen.add(v)
            v = tuple(sorted((p+1) % L for p in v))
        if len(orbit) % 2:
            continue
        for j, v in enumerate(orbit):
            rows.append(ix[v])
            cols.append(num)
            vals.append((-1)**j/sqrt(len(orbit)))
        num += 1
    Q = sp.csr_matrix((vals, (rows, cols)), shape=(len(space), num))
    rows, cols, vals = [], [], []
    for i, w in enumerate(space):
        a = -(N+2)*mu+N*z
        for j, p in enumerate(w):
            gap = p-w[j-1]+(L if j == 0 else 0)
            a -= {2: 2., 3: 2/3}.get(gap, 0.)
            for d in (-1, 1, -2, 2):
                v = tuple(sorted((*w[:j], (p+d) % L, *w[j+1:])))
                if v in ix:
                    rows.append(i)
                    cols.append(ix[v])
                    vals.append(-u if abs(d) == 1 else 1.)
        rows.append(i)
        cols.append(i)
        vals.append(a)
    K = sp.csr_matrix((vals, (rows, cols)), shape=(len(space),)*2)
    y = np.zeros(len(space))
    for w in combinations(range(L), N):
        for p in range(L):
            v = tuple(sorted((*w, p, (p+3) % L)))
            if v in ix:
                y[ix[v]] += (-1)**p*4/3/sqrt(L**N)
    assert np.linalg.norm(Q@(Q.T@y)-y) < 1e-11
    x = Q@spsolve((Q.T@K@Q).tocsr(), Q.T@y)
    assert np.linalg.norm(K@x-y) < 1e-10
    return y@x


if __name__ == "__main__":
    for value, z in [(critical(), 0.), (arb(9)/2, .01)]:
        u = float(value)
        sigma = float(coefficient(value, 38, arb(z))[0])
        for L in (12, 16, 20, 24, 32):
            finite = (26-16*u+8*z+energy(L, u, z, 0)-energy(L, u, z, 1))
            print(f"u={u:.9f} z={z} L={L} sigma={finite:.13f} diff={finite-sigma:.3g}")
        assert abs(finite-sigma) < 1e-10
