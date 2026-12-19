"""Ball enclosures of the unequal-speed strip kernels via Chebyshev interpolation."""
from functools import lru_cache
from math import comb
import numpy as np
from flint import arb, arb_mat, ctx
from reciprocal import filtered, real, mid
from tilt import kernels

N = 64
RADIUS = "1e-15"
ctx.prec = 192


def ball_pair(L, t, average, flux=False, arms=False):
    left, right, h, jsite = filtered(L, average)
    a = [(1-t)/2, (1+t)/2]
    v = [1+t, 1-t]
    if arms:
        assert not flux
        h = jsite
    if flux:
        h = jsite
        v = [(1+t)**2, -(1-t)**2]
    assert left[0][-1]+1/64 < h[0][0] and h[0][-1]+1/64 < right[0][0]
    for x, w in (left, right, h):
        assert 1/32 < min(x) <= max(x) < 31/32
        assert np.min(mid(w)) >= 0

    def link(X, Y):
        x, W = X
        y = Y[0]
        W = arb_mat(W.tolist())
        out = {}
        for i, j in np.ndindex(2, 2):
            c = arb.pi()**2*a[i]*a[j]
            if i == j:
                @lru_cache(maxsize=None)
                def d(x):
                    return c/(real(x)*a[i]).sin_pi()**2
                M = arb_mat([[d(p-q) for q in y] for p in x])
            else:
                xp = [real(p)*a[i] for p in x]
                yq = [real(q)*a[j] for q in y]
                M = arb_mat([[c/(p+q).sin_pi()**2 for q in yq] for p in xp])
            out[i, j] = W*M
        return out

    c, l, r = link(left, right), link(left, h), link(right, h)
    rweight = arb_mat(right[1].T.tolist())
    w = arb_mat(h[1].tolist())
    if arms:
        rows = []
        for i, j in ((0, 0), (1, 1), (0, 1), (1, 0)):
            rows.append((c[i, j]*rweight).entries()+
                        (l[i, j]*w.transpose()).entries()+
                        (r[i, j]*w.transpose()).entries())
        return np.array(rows, dtype=object).T
    C, H = [], []
    for i, j in ((0, 0), (1, 1), (0, 1), (1, 0)):
        C.append((c[i, j]*rweight).entries())
        z = np.zeros((3, 3, len(h[0])), dtype=object)
        for k in range(2):
            x = np.array(l[i, k].tolist(), dtype=object)
            y = np.array(r[j, k].tolist(), dtype=object)
            z += x[:, None]*y[None, :]*v[k]
        H.append((w*arb_mat(z.reshape(9, -1).T.tolist())).entries())
    return np.vstack([np.array(C).T, np.array(H).T])


@lru_cache(maxsize=1)
def roots():
    return [(arb(2*j+1)/(2*N)).cos_pi()/2 for j in range(N)]


@lru_cache(maxsize=4)
def samples(L, average):
    tab = np.empty((N, 36, 4), dtype=object)
    for j, t in enumerate(roots()[:N//2]):
        tab[j] = ball_pair(L, t, average)
        tab[-1-j] = tab[j][:, [1, 0, 3, 2]]
    for j in [0, 7, 30, 33, 58, 63]:
        f = kernels(L, float(roots()[j]), average)
        np.testing.assert_allclose(mid(tab[j]), np.vstack(f[:2]), rtol=1.e-12, atol=1.e-12)
    return arb_mat(tab.reshape(N, -1).tolist())


@lru_cache(maxsize=1)
def conversion():
    # Chebyshev values at the roots, then degree n Bernstein coefficients
    # of T_k(2s-1) for all k, where n=N-1.
    n = N-1
    A = arb_mat([[((arb(2*j+1)*k)/(2*N)).cos_pi()*(2 if k else 1)/N
                  for j in range(N)] for k in range(N)])
    B = arb_mat([[arb(sum((-1)**(k-i)*comb(2*k, 2*i)*comb(n-k, j-i)
                          for i in range(max(0, j-n+k), min(k, j)+1)))/comb(n, j)
                  for k in range(N)] for j in range(N)])
    return B*A


def restrict(start, stop):
    # Rows are the blossom of a Bernstein polynomial at N-1 points,
    # with j copies of stop and the others start.
    n = N-1
    def binomial(t, k):
        return [comb(k, i)*t**i*(1-t)**(k-i) for i in range(k+1)]
    return arb_mat([np.convolve(binomial(start, n-j), binomial(stop, j)).tolist()
                    for j in range(N)])


@lru_cache(maxsize=4)
def interpolation(L, average):
    M = conversion()*samples(L, average)
    return M


def controls(L, average, T):
    # Parameterize t = s T and -s T on s in [0,1].
    half = arb(1)/2
    A = restrict(half, half+T)*interpolation(L, average)
    D = np.array(A.tolist(), dtype=object).reshape(N, 36, 4)
    D += arb(0, RADIUS)
    assert max(float(x.rad()) for x in D.flat) < 2.e-15
    return np.stack((D, D[:, :, [1, 0, 3, 2]]))


def test(L, average):
    for T in (arb(1)/2, arb(1)/3):
        D = controls(L, average, T)
        for i, f in enumerate(D):
            for s in (0., .21, .5, .89, 1.):
                col = [comb(N-1, j)*s**j*(1-s)**(N-1-j) for j in range(N)]
                value = np.tensordot(col, mid(f), axes=1)
                exact = np.vstack(kernels(L, (-1)**i*float(T)*s, average)[:2])
                np.testing.assert_allclose(value, exact, rtol=1.e-12, atol=1.e-12)
    print("kernel comparisons pass", L, average, flush=True)


if __name__ == "__main__":
    for L in (128, 256):
        for average in (False, True):
            test(L, average)
