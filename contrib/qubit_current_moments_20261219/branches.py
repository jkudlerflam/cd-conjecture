"""Does each pair of estimated velocity eigenvectors predict the unused moments?"""
import sys
from pathlib import Path

import numpy as np
import analyse
import smoothfit
from speeds import norm


def branch(arr, ix, iy):
    a, d, dd = arr
    unroll = lambda x: x.reshape(-1, 4)
    A, B = unroll(d[:, :4, :4][ix]), unroll(-a[:, :4, 4:][ix])
    T = np.linalg.lstsq(A, B, rcond=None)[0]
    A1, B1 = unroll(d[:, :4, :4][iy]), unroll(-a[:, :4, 4:][iy])
    U, Y = unroll(dd[:, :4, :4][iy]), unroll(-a[:, 4:, 4:][iy])
    v, G = np.linalg.eig(T)
    order = np.argsort(abs(v))
    cond = np.linalg.cond(G)
    out, projected = [], []
    for pair in order.reshape(2, 2):
        Q = np.linalg.qr(G[:, pair])[0]
        # Compare both moments with the estimated invariant subspace on the right.
        y, u = Y@Q, U@Q
        fit = np.vdot(u, y).real / norm(u)**2
        r1 = norm((A1@T-B1)@Q)/norm(B1@Q)
        r2 = norm((U@T@T-Y)@Q)/norm(y)
        # Restrict both the left and right insertions to the same combinations.
        a1, b1, h1, y1 = [Q.T.conj()@x.reshape(-1, 4, 4)@Q for x in (A1, B1, U, Y)]
        t = Q.T.conj()@T@Q
        projected.extend([norm(a1@t-b1)/norm(b1), norm(h1@t@t-y1)/norm(y1),
                          np.vdot(h1, y1).real/norm(h1)**2])
        out.append([np.mean(v[pair]**2).real, r1, r2, fit, norm(y)/norm(Y)])
    # Remove the slower branch without refitting the other two eigenvalues.
    idx = order[2:]
    cut = (G[:, idx]*v[idx])@np.linalg.inv(G)[idx]
    return [*out[0], *out[1], norm(U@T@T-Y)/norm(Y), norm(U@cut@cut-Y)/norm(Y), cond, *projected]


def synthetic():
    rng = np.random.default_rng(410)
    G = rng.normal(size=(4, 4))
    v = np.array([-.07, .07, .3, -.3])
    T = (G*v)@np.linalg.inv(G)
    A, U = rng.normal(size=(2, 8, 4, 4))
    a = np.zeros((8, 8, 8))
    a[:, :4, 4:] = -A@T
    a[:, 4:, 4:] = -U@T@T
    r = np.array(branch([a, A, U], slice(4), slice(4, 8)))
    np.testing.assert_allclose(r[[0, 3, 5, 8]], v*v, atol=1e-11)
    assert max(r[[1, 2, 6, 7, 10]]) < 1e-11 and r[11] > 1e-4


def batches(path):
    if path.stem.endswith('_smooth'):
        grid, c = smoothfit.load(path)
        L = c.shape[1]
        groups = [(slice(1), slice(1, 2), 'Q'), (slice(1, 2), slice(1), 'T'),
                  (slice(2), slice(2), 'A')]
        for w in sorted(set(grid[:, 1])):
            ix, = np.where(grid[:, 1] == w)
            for r in (range(28, 57, 4) if L == 128 else range(32, 113, 8)):
                if r < 6*(w-1)+8:
                    continue
                data = [smoothfit.sample(c[a], *grid[a], r)[0] for a in ix]
                yield r, w, [np.stack([d[j] for d in data]) for j in (1, 2, 3)], groups
    else:
        c, i = analyse.load(path)
        windows = [(22, 5), (28, 7), (32, 9), (36, 9), (40, 9)]
        if c.shape[1] == 256:
            windows.extend([(48, 11), (56, 13), (64, 15), (72, 17), (80, 17), (88, 19)])
        for r, w in windows:
            yield r, w, analyse.stacked(c, i, r, w), analyse.GROUPS


if __name__ == '__main__':
    synthetic()
    for path in map(Path, sys.argv[1:]):
        print(path.name)
        print('r w train (v2 err1 err2 fitted_v2 weight) x slow,fast then full2 cut2 cond then both sides (err1 err2 fitted_v2) x slow,fast')
        for r, w, arr, groups in batches(path):
            for a, b, label in groups:
                print(r, w, label, *(f'{v:.5g}' for v in branch(arr, a, b)))
