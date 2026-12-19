"""Test the exact identity off contact, and the actual filtering and derivatives."""
import numpy as np
from ward import parts, weight, shapes


def verify():
    x, y, z = np.sort(np.random.default_rng(841).uniform(.12, 3.02, (2000, 3)), axis=1).T
    def K(a):
        return 1/(2*np.sin(a/2))**2
    def u(a):
        return (.5/np.tan((a-y)/2)+.5/np.tan((a+y)/2))
    for s in [1, -1]:
        v = z-s*x
        D = (u(z)-s*u(x))*K(v)/np.tan(v/2)
        B = (K(x-y)+K(x+y)+K(z-y)+K(z+y))*K(v)
        G = K(y-s*x)*K(z-y)+K(y+s*x)*K(z+y)
        assert np.max(abs((D+B)/G-1)) < 1e-10


def test(L):
    W = weight(L)[2]
    lo = np.flatnonzero(W[-1])[-1]+2
    bonds = np.arange(lo, L-lo-1)
    d, b, p, q, f = shapes(L, bonds)
    k = np.pi/L
    x = np.arange(L)+.5
    fn = lambda t: (k/(2*np.sin(.5*k*np.where(t == 0, 1., t))))**2
    D = fn(x[None, :]-x[:, None])
    B = fn(x[None, :]+x[:, None])
    rng = np.random.default_rng(330)
    v = .273
    for s in (-1, 1):
        # Nonsymmetric left/right probe normalizations test index placement.
        a = rng.normal(size=(4, 4))
        corr = -(D+s*B)
        left = np.einsum('xi,ab->xiab', corr@W[:, ::-1].T, a.T).reshape(L, 12, 4)
        right = np.einsum('xi,ab->xiab', corr@W.T, a).reshape(L, 12, 4)
        vertex = v/(2*np.pi)*np.kron(p+s*q, a)
        errs = []
        for radius in (1, 2, 3):
            g, der, u, den = parts(L, bonds, vertex, left, right, radius)
            errs.append(np.max(abs(g/(der+u)-v)))
        assert errs[-1] < 1e-6 and errs[-1] < errs[1] < errs[0]
        print(L, s, "maximum absolute speed errors", *(f"{x:.4g}" for x in errs))


if __name__ == "__main__":
    verify()
    for size in [128, 256]:
        test(size)
