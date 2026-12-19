"""Check the square differences and the ordered uniform average in (BD)."""
import numpy as np


def zeta(x):
    t = np.clip(x-1., 0, 1)
    return t**3 * (10-15*t+6*t*t)


def derivative(x):
    t = np.clip(x-1., 0, 1)
    return 30*t*t*(1-t)**2


def filling(m, rng):
    s = np.sort(rng.integers(2, 60, size=46))
    d = np.zeros(64)
    for a, b in zip(s, s[m:]):
        d[a:b+1] += 1/(b+1-a)
    X = np.r_[0., np.cumsum(d)] / m
    w = zeta(X[None, :] - X[:, None])
    g = np.triu(rng.normal(size=w.shape) + 1j*rng.normal(size=w.shape))
    g[0, :] = g[:, -1] = 0

    def current(a, b):
        return (a.conj()*b).imag

    horiz = current(g[:-1], g[1:])
    vert = current(g[:, :-1], g[:, 1:])
    circ = horiz[:, :-1]+vert[1:, :]-horiz[:, 1:]-vert[:-1, :]
    signed = np.sum(w[:-1, :-1]*circ)
    boundary = np.sum(np.diff(w[:-1, :], axis=1)*horiz[:, 1:])
    boundary -= np.sum(np.diff(w[:, :-1], axis=0)*vert[1:, :])
    np.testing.assert_allclose(signed, boundary, atol=1e-11)


def sample(m, x):
    i = len(x)//2
    val = 0.
    for j in range(i-3*m-1, i+3*m+2):
        if i == j:
            continue
        a, b = (x[i], x[j]) if i < j else (x[j], x[i])
        v = np.delete(x, [i, j])
        left, right = v[:-m], v[m:]
        spans = right-left
        integral = np.maximum(0, np.minimum(b,right)-np.maximum(a,left))@ (1./spans)
        density = np.sum(((left<x[j]) & (x[j]<right))/spans)
        val += density/m * derivative(integral/m)
    return val/(2*len(x))


if __name__ == "__main__":
    rng = np.random.default_rng(11981)
    for i in range(20):
        filling(8, rng)
    print("20 weighted square identities verified")
    print("m samples  mean(A/4BK)  rms(A/4BK)")
    for m in (8, 16, 32, 64):
        a = np.array([sample(m, np.sort(rng.uniform(size=44*m))) for _ in range(80)])
        print(f"{m:2d} {len(a)} {a.mean():.7f} {np.sqrt(np.mean(a*a)):.7f}")
