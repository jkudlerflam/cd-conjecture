"""Literal five-site contraction and conditioning-free spectator tradeoff."""
from functools import reduce
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'d4_domain_reader_20261219'))
from neutral import factors, target  # noqa: E402

rng = np.random.default_rng(219170)
I = np.eye(2)
norm = np.linalg.norm


def rand(*shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


def kron(*arrays):
    return reduce(np.kron, arrays)


def spectator_split(d):
    d = d.reshape(2, 6, 2, 2, 6, 2)
    base = np.einsum("axbayb->xy", d)/4
    err = norm(d-kron(I, base, I).reshape(d.shape))/2
    realign = base.reshape(2, 3, 3, 2).transpose(0, 2, 1, 3).reshape(6, 6)
    return realign, err


def sigma2(E, d):
    l, r = factors(E)
    residual = (np.eye(6)-l@np.linalg.pinv(l))@d@(np.eye(6)-r@np.linalg.pinv(r))
    return np.linalg.svd(residual, compute_uv=False)[1]


def literal(E, q, o, F, G, w):
    # Five physical sites. Contract each of the two intermediate group masks.
    X, Y = np.eye(4)[:, :2], np.eye(4)[:, 2:]
    XX, YY, XY, YX = [kron(a, b) for a, b in ((X, X), (Y, Y), (X, Y), (Y, X))]
    wall = YX@o.reshape(4, 1)
    head = XY@E.reshape(4, 3)
    wrong = XY@q.reshape(4, 1)
    D = wrong@wrong.T.conj()
    flip = wall@(F.reshape(1, 4)@YY.T)+(XX@G.reshape(4, 1))@wall.T.conj()
    swap = wall@(XY@w.reshape(4, 1)).T.conj()
    bond = flip+swap+(flip+swap).T.conj()

    def apply(bond, v):
        out = np.zeros_like(v)
        for i in range(4):
            a = v.reshape(4**i, 16, 4**(3-i)*v.shape[1])
            out += (bond@a).reshape(v.shape)
        return out

    first = kron(X, head, Y, Y)
    last = kron(X, X, head, Y)
    initial, final = (apply(bond, v) for v in (first, last))
    out = 0
    for mask in (kron(X, wall, Y, Y), kron(X, X, wall, Y)):
        energy = mask.T.conj()@apply(D, mask)
        out -= (final.T.conj()@mask)@np.linalg.solve(energy, mask.T.conj()@initial)
    # The stationary-wall condition in physical bases.
    local = kron(bond, np.eye(4))+kron(np.eye(4), bond)
    assert norm(kron(wall, X).T.conj()@local@kron(Y, wall)) < 1.e-10
    return out


def check(E, q, o, test):
    F, w = rand(2, 2), rand(2, 2)
    G = -np.linalg.solve(o.conj(), F@o)
    F, G = (x/(norm(F)+norm(G)) for x in (F, G))
    w /= norm(w)
    u, v = q@o.conj(), o@q.conj()
    L, R = u@u.T.conj(), v.T.conj()@v
    gap = kron(L, I)+kron(I, R)
    # SVD on the two factors avoids squaring their condition numbers before inversion.
    a, l, _ = np.linalg.svd(u)
    _, r, vh = np.linalg.svd(v)
    U = kron(a, vh.T.conj())
    inv = (U/(l[:, None]**2+r[None, :]**2).ravel())@U.T.conj()
    denom = np.trace(L+R)
    adj = lambda x: np.trace(x)*I-x
    det = abs(np.linalg.det(q)*np.linalg.det(o))**2
    factored = (np.eye(4)+kron(adj(L), adj(R))/det)/denom
    np.testing.assert_allclose(inv, factored, atol=1.e-8, rtol=3.e-8)
    assert norm(gap@inv-np.eye(4)) < 1.e-12*norm(gap)*norm(inv)
    d = np.zeros((2, 2, 3, 2, 2, 3, 2, 2), complex)
    for s, c in enumerate(E.transpose(2, 0, 1)):
        for t, b in enumerate(E.transpose(2, 0, 1)):
            left = np.vdot(w, c)*kron(kron(I, G@b.conj())@inv, I)
            right = np.vdot(b, w)*kron(I, inv@kron(c@F, I))
            d[:, :, t, :, :, s, :, :] = -(left+right).reshape([2]*6)
    d = d.reshape(24, 24)
    if test:
        np.testing.assert_allclose(d, literal(E, q, o, F, G, w), atol=1.e-8, rtol=2.e-9)
    mean, err = spectator_split(d)
    s = sigma2(E, mean)
    assert s < (1+2*np.sqrt(2))*err+1.e-8
    T = target(.8, .6, np.diag([.5, 1.]))
    assert sigma2(E, T) > .5-1.e-10
    return s/err if err > 1.e-10 else 0.


def frame(e):
    # Small prescribed singular ratio, independent rotations on both sides.
    u, v = (np.linalg.qr(rand(2, 2))[0] for _ in range(2))
    return u@np.diag([1., e])@v/np.sqrt(1+e*e)


if __name__ == '__main__':
    for e in (1., .7, .1, .01, .001):
        ratios = []
        for j in range(100):
            q, o = frame(e), frame(e)
            E = np.linalg.qr(np.column_stack((q.ravel(), rand(4, 3))))[0][:, 1:]
            ratios.append(check(E.reshape(2, 2, 3), q, o, j < 3 and e >= .01))
        print('singular ratio', e, 'max ratio', round(max(ratios), 6))
    print('500 tests, including 12 literal five-site contractions')
