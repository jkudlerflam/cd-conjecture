"""Necessary ranks and splitting test for the three families of real matrices."""
import numpy as np
from numpy.linalg import norm, svd
from scipy.linalg import null_space
from folded import transform, normalize


def tail(x, cutoff):
    return norm(svd(x, compute_uv=False)[cutoff:])


def commutant(matrices):
    basis = null_space(np.eye(4).reshape(1, 16)).T.reshape(15, 4, 4)
    listing = []
    for q in basis:
        listing.append((q @ matrices - matrices @ q.T).ravel())
    sig = svd(np.stack(listing, axis=1), compute_uv=False)[-1]
    return sig/(np.sqrt(2)*norm(matrices))


def necessary(matrices, count):
    # All matrices use the same probe coordinates on the left and right.
    data = matrices/norm(matrices)
    both = np.concatenate([data, data.transpose(0, 2, 1)]).reshape(-1, 4)/np.sqrt(2)
    sym = (data+data.transpose(0, 2, 1))/2
    skew = data-sym
    rows = lambda x: x.reshape(len(x), 16)
    support = tail(both, 2*count)
    symmetric = tail(rows(sym), 3*count)
    antisymmetric = tail(rows(skew), count)
    split = 0.
    if count == 2:
        split = commutant(data)
    return np.array([support, symmetric, antisymmetric, split,
                     max(support, np.hypot(symmetric, antisymmetric), split)])


def report(rows):
    print("metric subset modes support symmetric skew commutant lower")
    for scale in ("raw", "unit"):
        for region in ("all", "inner", "central"):
            Z = transform(rows, normalize(rows, region, scale), region)
            for n in (1, 2):
                print(scale, region, n, *[f"{a:.7g}" for a in necessary(Z, n)])
