"""Compare every momentum block of the periodic trimer Hamiltonian.
Run with Python 3 and numpy. Energies omit scalar and chemical terms.
"""
from itertools import combinations
from math import cos, pi, sin, sqrt
import sys

import numpy as np

TAU = 0.25


def starts(L, M):
    for a in combinations(range(L), M):
        if all((x - a[i-1] + (L if i == 0 else 0)) >= 4
               for i, x in enumerate(a)):
            yield a


def translate(a, L):
    return tuple(sorted((x + 1) % L for x in a))


def physical(L, M):
    # Build J by moving a rod one physical site. Project using orbits
    # so short periods have only the allowed translation characters.
    orbits, loc = [], {}
    states = set(starts(L, M))
    for a in sorted(states):
        if a in loc:
            continue
        orbit = []
        b = a
        while b not in loc:
            loc[b] = (len(orbits), len(orbit))
            orbit.append(b)
            b = translate(b, L)
        assert b == a
        orbits.append(orbit)
    moves = []
    for orbit in orbits:
        a = orbit[0]
        choices = []
        for i, x in enumerate(a):
            for s in (-1, 1):
                b = tuple(sorted((*a[:i], (x+s) % L, *a[i+1:])))
                if b in states:
                    choices.append(loc[b])
        moves.append(choices)
    for ell in range(L):
        q = 2*pi*ell/L
        ind = {i: u for u, i in enumerate(
            i for i, o in enumerate(orbits) if ell*len(o) % L == 0)}
        h = np.zeros((len(ind), len(ind)), complex)
        for i, u in ind.items():
            for j, shift in moves[i]:
                if j in ind:
                    h[u, ind[j]] -= (TAU*np.exp(1j*q*shift)
                                      * sqrt(len(orbits[i])/len(orbits[j])))
        assert np.allclose(h, h.conj().T, atol=1e-12, rtol=0)
        yield np.linalg.eigvalsh(h)


def twisted_modes(L, M):
    # Store twice the integer or half-integer free mode index.
    n = L - 3*M
    bands = [[] for _ in range(L)]
    for ints in combinations(range((M-1) % 2, 2*n, 2), M):
        assert sum(ints) % 2 == 0
        for ell in range(sum(ints)//2 % n, L, n):
            P = 2*pi*ell/L
            bands[ell].append(-2*TAU*sum(cos((pi*i-3*P)/n) for i in ints))
    return [np.sort(e) for e in bands]


def verify(top):
    count = blocks = 0
    worst = 0
    for L in range(5, top + 1):
        for M in range(1, L//4 + 1):
            n = L - 3*M
            ans = twisted_modes(L, M)
            for ell, levels in enumerate(physical(L, M)):
                assert len(levels) == len(ans[ell])
                if levels.size:
                    count += len(levels)
                    blocks += 1
                    worst = max(worst, max(abs(levels-ans[ell])))
                if ell == 0:
                    assert abs(levels[0]+2*TAU*sin(M*pi/n)/sin(pi/n)) < 1e-11
    assert worst < 1e-11
    print(f"L=5..{top} M>0 blocks={blocks} levels={count} max error={worst:.3g}")


if __name__ == "__main__":
    verify(int(sys.argv[1]) if len(sys.argv) > 1 else 22)
