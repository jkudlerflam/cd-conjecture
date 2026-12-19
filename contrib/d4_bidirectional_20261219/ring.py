"""Physical tiling spectra against the two rotations on the compressed ring."""
from itertools import combinations, product
from math import comb

import numpy as np

t = 2/11
v = 17/143
phi = np.pi/3


def data(L, rods):
    return [x for x in range(L) if all((x-y) % L >= 4 for y in rods)]


def physical(L, J):
    d = L-4*J
    states = [(r, bits) for r in combinations(range(L), J) if len(data(L, r)) == d
              for bits in product((-1, 1), repeat=d)]
    index = {s: i for i, s in enumerate(states)}
    H = np.zeros((len(states), len(states)), complex)
    for i, (r, bits) in enumerate(states):
        fields = dict(zip(data(L, r), bits))
        for x in r:
            y = (x+4) % L
            if y in r:
                H[i, i] += v
            if y in fields:
                target = tuple(sorted((set(r)-{x}) | {(x+1) % L}))
                spins = fields.copy()
                spins[x] = spins.pop(y)
                j = index[target, tuple(spins[b] for b in sorted(spins))]
                H[j, i] -= t*np.exp(1j*phi*fields[y])
                H[i, j] = H[j, i].conjugate()
    return np.linalg.eigvalsh(H)


def phases(d, J):
    seen = set()
    for bits in product((-1, 1), repeat=d):
        if bits in seen:
            continue
        u = bits
        phase = 0.
        m = 0
        while u not in seen:
            phase += J*u[0]*phi
            seen.add(u)
            u = u[1:]+u[:1]
            m += 1
        for r in range(m):
            yield np.exp(-1j*phi*sum(bits)), np.exp(1j*(phase+2*np.pi*r)/m)


def compressed(L, J):
    d = L-4*J
    m = J+d
    words = [tuple(int(i in a) for i in range(m)) for a in combinations(range(m), J)]
    indices = {w:i for i,w in enumerate(words)}
    answer = []
    for a, b in phases(d, J):
        for k in range(L):
            z = np.exp(2j*np.pi*k/L)
            r, s = a*z**4, b*z
            assert abs(r**J*s**d-1) < 1e-12
            U = np.zeros((len(words), len(words)), complex)
            H = np.zeros_like(U)
            for i, w in enumerate(words):
                U[indices[w[1:]+w[:1]], i] = r if w[0] else s
                for x in range(m):
                    y = (x+1) % m
                    if w[x] and w[y]:
                        H[i, i] += v
                    if w[x] and not w[y]:
                        u = list(w)
                        u[x], u[y] = 0, 1
                        j = indices[tuple(u)]
                        H[j, i] -= t*(s/r if y == 0 else 1.)
                        H[i, j] = H[j, i].conjugate()
            assert np.linalg.norm(U@H-H@U) < 1e-12
            proj = np.eye(len(words), dtype=complex)
            for _ in range(m-1):
                proj = U@proj+np.eye(len(words))
            e, Q = np.linalg.eigh(proj/m)
            basis = Q[:, e > .5]
            answer.extend(np.linalg.eigvalsh(basis.conj().T@H@basis))
    assert len(answer)*m == L*comb(m, J)*2**d
    return np.sort(answer)


if __name__ == "__main__":
    for J, d in [(1,4), (1,5), (2,1), (2,2), (2,3), (2,4), (3,1), (3,2),
                 (3,3), (3,4), (4,1), (4,2), (4,3)]:
        L = 4*J+d
        f, g = physical(L, J), compressed(L, J)
        assert max(abs(f-g)) < 1e-11
        print("L", L, "J", J, len(g), "levels passed")
