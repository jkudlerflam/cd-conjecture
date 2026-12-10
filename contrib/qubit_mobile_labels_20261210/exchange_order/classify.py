"""Translate-reduce and classify matrix elements of the effective coefficients."""
import numpy as np
from collections import defaultdict


def bits(s, L):
    return [j for j in range(L) if (int(s) >> j) & 1]


def mi(d, L):
    d %= L
    return d - L if d > L//2 else d


def two_body_key(x, y, L):
    """x,y two-particle configurations. Return (g, d1, d2) with g the short gap of x,
    x = {p, p+g}, y = {p+d1, p+g+d2}, assignment minimising |d1|+|d2|; None if ambiguous."""
    a, b = bits(x, L)
    g = (b - a) % L
    if g > L - g:
        a, b = b, a; g = L - g
    if 2*g == L:
        return None
    c, d = bits(y, L)
    opts = []
    for (u, v) in ((c, d), (d, c)):
        d1, d2 = mi(u - a, L), mi(v - b, L)
        opts.append((abs(d1)+abs(d2), d1, d2))
    opts.sort()
    if opts[0][0] == opts[1][0] and opts[0][1:] != opts[1][1:]:
        return None
    return (g, opts[0][1], opts[0][2])


def kind(key, m):
    g, d1, d2 = key
    if d1 == 0 and d2 == 0:
        return 'diagonal'
    if d1 % m == 0 and d2 % m == 0:
        return 'residue_conserving'
    if d1 == 0 or d2 == 0:
        return 'one_body_residue_change'
    before = sorted([0, g % m]); after = sorted([d1 % m, (g+d2) % m])
    if before == after:
        return 'two_body_exchange'
    return 'two_body_residue_change'


def table(words, M, L, N=2, tol=1e-8):
    """dict key -> list of amplitudes over all translates (rows y, columns x)."""
    nn = np.array([bin(int(s)).count('1') for s in words])
    idx = np.flatnonzero(nn == N)
    out = defaultdict(list)
    sub = M[np.ix_(idx, idx)]
    for jc, c in enumerate(idx):
        for jr, r in enumerate(idx):
            amp = sub[jr, jc]
            if abs(amp) < tol:
                continue
            key = two_body_key(words[c], words[r], L)
            if key is not None:
                out[key].append(amp)
    return out
