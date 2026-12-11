"""Own leg-state enumeration for the m=3 leading leg (blockade distances 1,2,4 forbidden, cyclic), restricted to
particles on residues in RES. Written by the adversary; no teammate imports."""
import numpy as np
from numba import njit

FORB = (1, 2, 4)

def enum_legs(L, res, nmax):
    """all valid cyclic leg states with particles only on sites j%3 in res, n<=nmax. returns sorted int64 array."""
    sites = [j for j in range(L) if j % 3 in res]
    out = []
    def rec(i, s, n):
        out.append(s)
        if n == nmax: return
        for k in range(i, len(sites)):
            j = sites[k]
            ok = True
            for r in FORB:
                if (s >> ((j + r) % L)) & 1 or (s >> ((j - r) % L)) & 1: ok = False; break
            if ok: rec(k + 1, s | (1 << j), n + 1)
    rec(0, 0, 0)
    return np.array(sorted(out), dtype=np.int64)

if __name__ == '__main__':
    import sys, itertools
    from math import comb
    L = int(sys.argv[1]); N = int(sys.argv[2])
    st = enum_legs(L, (1, 2), N)
    cnt = {}
    for s in st:
        c = (sum((int(s) >> j) & 1 for j in range(1, L, 3)), sum((int(s) >> j) & 1 for j in range(2, L, 3)))
        cnt[c] = cnt.get(c, 0) + 1
    for n1 in (N // 2 - 1, N // 2, N//2+1):
        n2 = N - n1
        D = sum(cnt.get((a1, a2), 0) * cnt.get((n1 - a1, n2 - a2), 0) for a1 in range(n1 + 1) for a2 in range(n2 + 1))
        print(L, N, (0, n1, n2), 'full dim', D, 'k-sector ~', D // (L // 3))
