"""Deterministic checks of the high-difference and rank-recentering algebra."""
from math import comb
from itertools import combinations
import numpy as np


def high_differences():
    rng = np.random.default_rng(1812)
    # Fixed left-count eigenspaces with multiplicity two in each rank.
    m = 17
    j = 4
    r = np.repeat(np.arange(m), 2)
    def mat():
        return rng.normal(size=(2*m, 2*m)) + 1j*rng.normal(size=(2*m, 2*m))
    x = (r[:, None] == r[None, :] + 1)*mat()/5
    y = x - .12*np.eye(len(r))
    v = mat()[:, :1]
    v /= np.linalg.norm(v)
    o = mat()
    comm = np.diag((r == j).astype(complex))
    xr = o
    errors = []
    for p in range(1, 11):
        comm = comm @ y - y @ comm
        xr = x @ xr
        diff = sum((-1)**i * comb(p, i) * ((r == j+i)[:, None]*xr)
                   for i in range(p+1))
        errors.append(np.max(abs(comm @ o - diff)))
        assert abs((v.conj().T @ (comm @ o - diff) @ v).item()) < 1.e-12
    print("nested commutators", len(errors), "max error", f"{max(errors):.2e}")
    assert max(errors) < 1.e-12


def pair_matrices():
    # Closed geometric sums on finite, widely spaced supports.
    supports = [6, 36, 216, 1296]
    sets = []
    for a in supports:
        sets += [np.arange(-2*a, -a), np.arange(a, 2*a)]
    g = np.zeros((len(sets), len(sets)), complex)
    for i, x in enumerate(sets):
        for j, y in enumerate(sets):
            d = np.subtract.outer(x, y)
            g[i, j] = (.5*np.sinc(d/2.)*np.exp(-.5j*np.pi*d)).sum()/np.sqrt(x.size*y.size)
    bounds = np.linalg.eigvalsh(g)[[0, -1]]
    cross = np.abs(np.diag(g, 1)[::2])
    assert bounds[0] > .15 and bounds[1] < .85 and np.min(cross) > .03
    print("two projection Gram bounds", bounds, "min transfer", f"{min(cross):.6f}")


def recenter():
    count = 0
    for L in range(5, 11):
        for n in range(2, L):
            for S in combinations(range(L), n):
                occ = np.zeros(L, int)
                occ[list(S)] = 1
                idx = np.cumsum(occ)
                for y in range(L):
                    for m in [1, 2, 4]:
                        if y+1 < m:
                            continue
                        ranks = idx[y-m+1:y+1][occ[y-m+1:y+1] == 1]
                        assert len(set(ranks)) == ranks.size
                        assert np.all((ranks <= idx[y]) & (idx[y] <= ranks + m))
                        count += 1
    print("recentered count windows", count)


if __name__ == "__main__":
    high_differences()
    pair_matrices()
    recenter()
