"""Check the direct bound with both exact endpoints and free neutral fits."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'd4_domain_reader_20261219'))
from neutral import factors, norm, target


def solve(E, T, free=False):
    L, R = factors(E)
    basis = np.eye(12).reshape(12, 2, 6)
    cols = [L@B for B in basis] + [B.T@R.conj().T for B in basis]
    if free:
        for B in np.eye(4).reshape(4, 2, 2):
            cols.append(target(0, 0, B))
    X = np.array(cols).reshape(-1, 36).T
    fit = X @ np.linalg.lstsq(X, T.ravel(), rcond=1.e-12)[0]
    return np.linalg.norm(T.ravel()-fit)**2


T = target(3, 2, np.zeros((2, 2)))/np.sqrt(13)
for x in (0., .1, .25, .5, .8, 1.):
    E = np.zeros((2, 2, 3))
    E[0, 1, 0] = E[1, 0, 1] = 1
    E[0, 0, 2], E[1, 1, 2] = np.sqrt(x), np.sqrt(1-x)
    p = x*(1-x)
    sol = solve(E, T)
    assert abs(sol-solve(E, T, True)) < 1.e-10
    assert abs(sol-(2+4*p)/(2+p)) < 1.e-10
    print('x', x, 'exact fit error^2', round(sol, 10),
          'bound', round(1+4*p/3, 10))


rng = np.random.default_rng(1912)
gaps = []
for _ in range(1024):
    E = np.linalg.qr(rng.normal(size=(4, 3))+1j*rng.normal(size=(4, 3)))[0]
    E = E.reshape(2, 2, 3)
    src = np.zeros_like(T)
    U = np.linalg.qr(rng.normal(size=(4, 4))+1j*rng.normal(size=(4, 4)))[0]
    src[[0, 1, 3, 4], :4] = U
    p = abs(np.linalg.det(E[:, :, 2]))**2
    gap = solve(E, src, True)-1-4*p/3
    assert gap > -1.e-10
    gaps.append(gap)
    assert abs(norm(E, src)**2-solve(E, src)) < 1.e-10
print('random complex frames and targets', len(gaps), 'smallest slack',
      round(min(gaps), 7))
