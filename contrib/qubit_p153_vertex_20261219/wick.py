"""Test the local Gaussian energy and flux forms without a reflected strip fit."""
import sys
import json
from pathlib import Path
import numpy as np
from numpy.linalg import norm, svd, lstsq, eigvalsh
from scipy.linalg import eigh
from audit import TAGS
from detuned import read
from folded import geometry, kernel
from arms import data

SIGNS = np.array([1., -1.])


def weights(L, y, degree):
    middle, w = geometry(L)[-1]
    ix = np.searchsorted(y, middle)
    np.testing.assert_allclose(y[ix], middle)
    rows = np.zeros((3, len(y)))
    for j, a in enumerate(w):
        s = 32*(middle-(.5+(j-1)/32))
        M = np.vander(s, degree+1, increasing=True).T
        unit = np.eye(degree+1)[0]
        W = a*(np.linalg.solve((M*a)@M.T, unit)@M)
        np.testing.assert_allclose(M@W, unit, atol=5.e-12)
        rows[j, ix] = W
    np.testing.assert_allclose(rows, rows[::-1, ::-1], atol=1.e-12)
    return rows


def raw(L):
    meta, arrays = read(TAGS[L])
    y = (np.asarray(meta["centres"])+.5)/L
    def arm(side):
        return -L**2*arrays["centre_"+side][:, 2:6].transpose(0, 2, 1)
    H, F = (2*np.pi*L**4*arrays["vertex"][:, i] for i in (0, 1))
    return y, (arm("left"), arm("right"), H, F)


def smooth(L, y, values, degree):
    W = weights(L, y, degree)
    return tuple(np.tensordot(W, a, axes=1) for a in values)


def strip(L, y, sol):
    # Ideal two-pair prediction including the adjacent-bond average.
    left, right = geometry(L)[:2]
    v = np.ravel(sol['speeds'])
    U = np.hstack(sol['F'])
    def through(edge, z):
        x, w = edge
        out = []
        for a, vs in zip(sol['F'], sol['speeds']):
            f = np.asarray(vs)[::-1]/sum(vs)
            k = (w@kernel(x, z, f)).transpose(3, 2, 0, 1)
            out.append((a@k).reshape(len(y), 12, 2))
        return np.concatenate(out, axis=-1)
    a, b = through(left, y), through(right, y)
    h = sum((through(left, y+s)*v)@through(right, y+s).transpose(0, 2, 1)
            for s in (-.5/L, .5/L))/2
    f = (a*(v*v*np.tile(SIGNS, 2)))@b.transpose(0, 2, 1)
    return a@U.T, b@U.T, h, f


def fit(A, B, R):
    # Least squares over all real symmetric forms. Use normalized off-diagonals.
    m = A.shape[-1]
    i, j = np.tril_indices(m)
    Q = np.zeros((len(i), m, m))
    Q[np.arange(len(i)), i, j] = np.where(i == j, 1., 1/np.sqrt(2))
    Q[np.arange(len(i)), j, i] = np.where(i == j, 1., 1/np.sqrt(2))
    D = (A[:, None]@Q@B.transpose(0, 2, 1)[:, None]).transpose(0, 2, 3, 1)
    D = D.reshape(-1, len(i))
    x, _, rank, singular = lstsq(D, R.ravel(), rcond=None)
    assert rank == len(i)
    g = np.tensordot(x, Q, axes=1)
    return g, norm(D@x-R.ravel())/norm(R), singular


def analyze(values):
    a, b, h, f = values
    g, eh, s = fit(a, b, h)
    j, ef, _ = fit(a, b, f)
    print("errors", f"{eh:.7f} {ef:.7f}", "cond", f"{s[0]/s[-1]:.6g}",
          "H eigenvalues", *(f"{v:.6g}" for v in eigvalsh(g)))
    if eigvalsh(g)[0] > 0:
        print("pencil", *(f"{v:.7g}" for v in eigh(j, g, eigvals_only=True)))
    return g, j


def report(L):
    y, vals = raw(L)
    arms, rows = data(L)
    a, b, h, f = smooth(L, y, vals, 0)
    for i, z in enumerate((a, b)):
        np.testing.assert_allclose(z.reshape(3, 3, 4, 4).swapaxes(0, 1), arms[i])
    for t, ref in zip((h, f), rows[1:]):
        pred = t.reshape(3, 3, 4, 3, 4).transpose(0, 1, 3, 2, 4).reshape(27, 4, 4)
        np.testing.assert_allclose(pred, ref)
    fits = json.loads(Path(f"two{L}.json").read_text())
    for mode in ("balanced", "free"):
        sol = fits["raw "+mode]
        theory = strip(L, y, sol)
        g, j = [fit(*theory[:2], R)[0] for R in theory[2:]]
        W = np.hstack(sol['F'])
        np.testing.assert_allclose(W.T@j@W,
            np.diag(np.ravel(sol['speeds'])**2*np.tile(SIGNS, 2)), atol=1e-11)
        print(L, "strip fixture", mode, "speeds", *np.ravel(sol['speeds']))
        for d in (0, 2, 4):
            print("filter degree", d)
            analyze(smooth(L, y, theory, d))
    print(L, "measurements")
    for d in (0, 2, 4):
        print("filter degree", d)
        analyze(smooth(L, y, vals, d))


if __name__ == "__main__":
    report(int(sys.argv[1]))
