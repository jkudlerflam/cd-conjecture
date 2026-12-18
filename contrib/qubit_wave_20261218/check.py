"""Small exhaustive low-flip tests. Run with Python 3 and NumPy."""
from functools import lru_cache
from itertools import combinations
import cmath
import math

import numpy as np


def trial(m, k, length, r=0.03125):
    theta = math.pi*k/m
    h = math.tan(theta)
    rho = r*h
    z = r/(1-rho**2)
    psi = np.array([rho**2, -r, r, 1.])
    unitary = np.array([[1., 1j*rho], [1j*rho, 1.]])/math.sqrt(1+rho**2)
    row = psi @ np.kron(unitary, unitary)
    assert np.allclose(row, [0, r*(-1+1j*h), r*(1+1j*h), 1-rho**2])
    p = 1 + (m-1).bit_length()
    cutoff = 1 << (p-1)
    n = round(length*k/m) + int(length % m == 0)
    assert n*m % length != 0
    phase = cmath.exp(2j*math.pi*n/length)
    singles = [phase**j/math.sqrt(length) for j in range(length)]
    assert length > 2*cutoff+2
    c = {d: h/math.tan(d*theta) for d in range(1, cutoff+1) if d % m}
    c.update({-d: -v for d, v in c.items()})

    @lru_cache(None)
    def amplitude(t):
        if len(t) == 1:
            return singles[next(iter(t))]
        if not t or len(t) > p:
            return 0.
        pairs = []
        for i, j in combinations(sorted(t), 2):
            d = j-i
            if d > length//2:
                d -= length
            if d in c:
                pairs.append((abs(d), i, j, d))
        if not pairs:
            return 0.
        _, i, j, d = min(pairs)
        return -z*((c[d]+1j*h)*amplitude(t-{j}) -
                   (c[d]-1j*h)*amplitude(t-{i}))

    total = 0.
    for i in range(length):
        j = (i+1) % length
        rest = set(range(length))-{i, j}
        for count in range(p):
            for spectator in combinations(rest, count):
                s = frozenset(spectator)
                residual = (row[1]*amplitude(s | {j}) + row[2]*amplitude(s | {i}) +
                            row[3]*amplitude(s | {i, j}))
                if count < p-1:
                    assert abs(residual) < 2e-13
                else:
                    total += abs(residual)**2
    assert total > 0
    return total*length**2/r**(2*p)


if __name__ == "__main__":
    for m, k in [(3, 1), (4, 1), (5, 1), (5, 2), (6, 1), (7, 2), (8, 3)]:
        lengths = [4*m, 4*m+1]
        print(m, k, [(length, round(trial(m, k, length), 6)) for length in lengths])
