"""Ball arithmetic for the common reciprocal strip model, any number of pairs."""
from functools import lru_cache
import numpy as np
from flint import arb, ctx
from folded import geometry, pair, subsets, normalize, transform

ctx.prec = 192


def real(x):
    return arb(float(x))


def as_ball(a):
    return np.vectorize(real, otypes=[object])(a)


def mid(a):
    return a.astype(float)


def filtered(L, average):
    den = 4*{128: 5, 256: 9}[L]**6
    for x, w in geometry(L, average):
        n = np.rint(den*w)
        assert np.max(abs(w-n/den)) < 2.e-15
        assert np.all(np.sum(n, axis=1) == den)
        yield x, as_ball(n)/den


@lru_cache(maxsize=6)
def exact(L, average):
    left, right, h, f = filtered(L, average)

    @lru_cache(maxsize=None)
    def fac(x):
        # Coordinates and their sums and differences are dyadic.
        return (arb.pi()/2/real(x/2).sin_pi())**2

    def folded(side, middle):
        x, a = side
        y, _ = middle
        m = np.vectorize(fac, otypes=[object])
        d = a@m(x[:, None]-y)
        b = a@m(x[:, None]+y)
        return np.stack([d+b, d-b])/2

    C = folded(left, right)@right[1].T
    l, r = folded(left, h), folded(right, h)
    H = (2*l[:, :, None]*r[:, None, :])@h[1].T
    l, r = folded(left, f), folded(right, f)
    J = (2*l[:, :, None]*r[::-1, None, :])@f[1].T
    # C,H multiply uu' and ww'. J multiplies uw' and wu'.
    A = (C.reshape(2, 9).T, H.transpose(3, 1, 2, 0).reshape(27, 2),
         J.transpose(3, 1, 2, 0).reshape(27, 2))
    P = np.array([[1, 1], [1, -1]])/2
    for degree, M in enumerate(pair(L, 0., average)):
        result = P@M@P
        if degree == 2:
            result = result[:, :, ::-1]
        np.testing.assert_allclose(np.diagonal(result, axis1=1, axis2=2),
                                   mid(A[degree]), rtol=1.e-12, atol=1.e-12)
        assert np.max(abs(result[:, 0, 1])) < 2.e-11
    return A


def sq(z):
    return (z*z).sum()


def split(z):
    t = z.swapaxes(-2, -1)
    return (z+t)/2, (z-t)/2


def data(L, rows, region="all", metric="raw", average=True):
    select = subsets(region)
    x = [as_ball(a[m]) for a, m in zip(rows, select)]
    if metric == "unit":
        w = (x[0][:, np.arange(4), np.arange(4)]**2).mean(axis=0)
        w = np.array([1/z.sqrt().sqrt() for z in w])
        x = [a*(w[:, None]*w) for a in x]
    scales = [1/sq(a).sqrt() for a in x]
    obs = tuple(a*s for a, s in zip(x, scales))
    np.testing.assert_allclose(mid(np.concatenate(obs)),
                               transform(rows, normalize(rows, region, metric), region),
                               rtol=1.e-12, atol=1.e-14)
    # Absorb the common endpoint congruence and the C scale into the overlaps.
    rays = tuple(d[m]*(s/scales[0]) for d, m, s in zip(exact(L, average), select, scales))
    return obs, rays


def projection(obs, rays):
    # Flux fit for completely free (symmetric, skew) second moments.
    T, A = split(obs[2])
    p, q = rays[2].T
    cost = arb(0)
    for z, d in zip((T, A), (p+q, p-q)):
        y = z.reshape(len(z), -1)
        if sq(d) > 0:
            cost += sq(d@y)/sq(d)
        else:
            assert np.max(abs(mid(d))) < 1e-35
            # A full-rank relaxation also works when the design degenerates.
            cost += sq(y)
    return cost
