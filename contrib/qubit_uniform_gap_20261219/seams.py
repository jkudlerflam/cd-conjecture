"""Cyclic trial with open-cut averaging and shortest-pair correction."""
from functools import lru_cache
from itertools import combinations
from math import pi, gcd

import numpy as np


def trial(m, L, mode, maxsize=None):
    g = gcd(m, L)
    assert 1 < g < m and 0 < mode < g
    p = 1+(m-1).bit_length()
    D = 1 << (p-1)
    assert L > 2*D
    u = np.exp(2j*pi/m)
    f = np.exp(2j*pi*mode*np.arange(m)/g)
    T = 1/(1-.5*u**(np.arange(m)[None, :]-np.arange(m)[:, None]))
    coeff = np.linalg.solve(T, f)
    cuts = np.arange(L)
    factors = np.array([T[np.where(j < cuts, j+L, j) % m] for j in range(L)])
    if maxsize is None:
        maxsize = L
    worst = 0.

    def dist(i, j):
        return (j-i+L//2) % L-L//2

    @lru_cache(None)
    def amplitude(U):
        if len(U) == 1:
            return f[next(iter(U)) % m]
        if len(U) == 0:
            return 0.
        close = [(abs(dist(i, j)), i, j) for i, j in combinations(sorted(U), 2)
                 if abs(dist(i, j)) <= D and dist(i, j) % m]
        if not close:
            return (np.prod(factors[list(U)], axis=0) @ coeff).mean()
        _, i, j = min(close)
        w = u**(-dist(i, j))
        return (amplitude(U-{j})-w*amplitude(U-{i}))/(1-w)

    def forest(U):
        left = set(U)
        components = 0
        while left:
            active = {left.pop()}
            components += 1
            while active:
                h = active.pop()
                found = {k for k in left if abs(dist(h, k)) <= D}
                active.update(found)
                left.difference_update(found)
        return len(U)-components

    energy = 0.
    seen = hits = 0
    for size in range(2, maxsize+1):
        for w in combinations(range(L), size):
            U = frozenset(w)
            for i in w:
                j = (i+1) % L
                if j not in U:
                    continue
                seen += 1
                z = abs(amplitude(U-{j})-amplitude(U-{i})/u+(1/u-1)*amplitude(U))
                if size <= p+1 or forest(U) < p:
                    worst = max(worst, z)
                else:
                    hits += int(z > 1e-9)
                    if size == p+2:
                        energy += z*z
    assert worst < 1e-9 and hits > 0
    # The leading contribution divided by |alpha|^(2p+2)/L, without physical prefactor.
    print(f'm={m} L={L} mode={mode} through {maxsize}, {seen} rows, '
          f'max predicted zero {worst:.3g}, hits {hits}, scaled leading sum {energy:.5g}')


if __name__ == '__main__':
    trial(4, 10, 1)
    trial(4, 14, 1)
    trial(4, 18, 1, 6)
    trial(4, 26, 1, 5)
    trial(6, 20, 1, 6)
    trial(6, 21, 1, 6)
    trial(6, 21, 2, 6)
