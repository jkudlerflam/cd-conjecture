"""Independent spin-ring Schur test of the absolute sixth-order scalar."""
from itertools import combinations
from math import sqrt
import numpy as np

from atom_bound import critical


def direct(L, u):
    mu = 2-2*u
    # Full periodic pair profile on the legal two-particle fibre.
    ds = list(range(3, L-2, 2))
    M = np.diag([-2*mu-(2/3 if i in (3, L-3) else 0) for i in ds])
    M += 2*(np.eye(len(ds), k=1)+np.eye(len(ds), k=-1))
    sol = np.linalg.solve(M, [4/3 if i == 3 else -4/3 if i == L-3 else 0 for i in ds])
    r = dict(zip(ds, sol))
    r[1] = -1.
    r[L-1] = 1.
    gamma = -2*mu-14/3-(4/3)*r[3]
    # T has coefficient -(-1)^i.
    mask = [(1 << i)+(1 << ((i+1) % L)) for i in range(L)]
    D = lambda w: sum((w & m) == m for m in mask)

    def pair(i, j):
        return (-1)**i*r.get(j-i, 0.)

    def Wplus(v, n):
        result = 0.
        for w, amp in v.items():
            result += (L-n*(mu+6)/2)*amp**2
            for i, m in enumerate(mask):
                if (w & m).bit_count() == 1:
                    result -= (u/2)*amp*v.get(w ^ m, 0)
        return result

    v1 = {(1 << i)+(1 << j): -pair(i, j) for i, j in combinations(range(L), 2)}
    v4 = {}
    for i, j, k, h in combinations(range(L), 4):
        w = (1 << i)+(1 << j)+(1 << k)+(1 << h)
        d = D(w)
        if d:
            v4[w] = sum((-1)**p*v1[w ^ m] for p, m in enumerate(mask) if w & m == m)/d
        else:
            v4[w] = pair(i, j)*pair(k, h)+pair(i, k)*pair(j, h)+pair(i, h)*pair(j, k)
    value = Wplus(v4, 4)-gamma*L/2*sum(a*a for a in v1.values())
    # Positive-penalty two-particle rows of T v4 + (W+L) v1.
    for w in mask:
        v = (L-(mu+6))*v1[w]
        for p, m in enumerate(mask):
            if not w & m:
                v -= (-1)**p*v4[w | m]
            elif (w & m).bit_count() == 1:
                v -= u/2*v1[w ^ m]
        value -= v*v
    # All six-particle rows from T v4.
    for sites in combinations(range(L), 6):
        w = sum(1 << i for i in sites)
        at = [i for i in sites if w & (1 << ((i+1) % L))]
        if at:
            v = sum((-1)**i*v4[w ^ mask[i]] for i in at)
            value -= v*v/len(at)
    return 2*value/L


if __name__ == "__main__":
    from vacuum_sum import pieces, l
    p = sum(pieces())
    for u in (float(critical()), 4.5):
        x = (2-2*u+sqrt((2-2*u)**2-4))/2
        answer = float(p.subs(l, x))
        for L in (12, 16, 20, 24):
            value = direct(L, u)
            print(f"u={u:.8f} L={L} c={value:.12f} error={value-answer:.4g}")
        assert abs(value-answer) < 1e-6
