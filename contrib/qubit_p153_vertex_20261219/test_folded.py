"""Nonreciprocal kernel checks against reciprocal sums, reflection, ranks and errors."""
import numpy as np
from numpy.linalg import norm
from folded import pair, model, normalize, transform
from lower import necessary
import sys
from detuned import ROOT
sys.path.insert(0, str(ROOT / 'qubit_energy_vertex_20261219'))
from fit import shapes
from flux_fit import middle


def equal(L):
    # Existing energy on bonds and flux on the site grid.
    lo = 46 if L == 128 else 90
    bonds = np.arange(lo, L-lo-1)
    centres = np.arange(lo+1, L-lo-1)
    d, b, p, q, fh = shapes(L, bonds)
    r, s, fj = middle(L, centres)
    C, H, J = pair(L, 0., False)
    plus = np.ones(2)
    minus = np.array([1., -1.])
    for index in (1, -1):
        v = np.array([1., float(index)])
        np.testing.assert_allclose(v@C@v, 2*L**2*(d+index*b).ravel(), rtol=1e-12)
        np.testing.assert_allclose(v@H@v, 2*L**4*(fh@(p+index*q).reshape(len(p), 9)).ravel(),
                                   rtol=1e-12)
        np.testing.assert_allclose(v@J@v, 0., atol=1e-10)
    np.testing.assert_allclose(plus@J@minus, 2*L**4*(fj@(r+s).reshape(len(r), 9)).ravel(), rtol=1e-12)
    print(L, "matches independent reciprocal energy and flux geometry")


def synthetic(L, rng):
    for count in (1, 2):
        F = rng.normal(size=(count, 4, 2))
        logs = rng.uniform(-1, 1, (count, 2))
        rows = model(L, F, logs)
        for i, row in enumerate(rows):
            z = row.reshape(-1, 3, 3, 4, 4)
            np.testing.assert_allclose(z, z[::-1].transpose(0, 2, 1, 4, 3), rtol=1e-10, atol=1e-10)
        for metric in ("raw", "unit"):
            A = transform(rows, normalize(rows, metric=metric))
            assert necessary(A, count)[-1] < 1e-12
            print(f"{L} {count} {metric} one-pair lower {necessary(A, 1)[-1]:.6g}")
            for err in (1e-8, 1e-3, .05, .4):
                noise = rng.normal(size=A.shape)
                noisy = A + err*noise/norm(noise)*norm(A)
                assert necessary(noisy, count)[-1] < norm(noisy-A)/norm(noisy)+1e-13
    # The two-pair splitting test must also hold for singular overlap matrices.
    F[:, 3] = F[:, 2]
    rows = model(L, F, logs)
    assert necessary(transform(rows, normalize(rows)), 2)[-1] < 1.e-12
    for data in (rng.normal(size=(60, 4, 4)), rng.normal(size=(6, 4, 4))):
        assert necessary(data, 2)[-1] > .02


if __name__ == "__main__":
    rng = np.random.default_rng(18111252)
    for L in (128, 256):
        equal(L)
        synthetic(L, rng)
