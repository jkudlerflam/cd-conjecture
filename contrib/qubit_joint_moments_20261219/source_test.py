"""Check the rounded inputs, explicit completions and test invariances."""
import json
import numpy as np
import mpmath as mp
from observed import observed, rounded
from certificate import HERE, SCALE, DEN, verify
from moment import hankels, solve


def reconstruct(X, scale=1):
    H, K = [mp.matrix(np.asarray(M).tolist())/scale for M in hankels(np.asarray(X))]
    W = mp.cholesky(H)
    R = W**-1
    x, Q = mp.eigsy(R*K*R.T)
    assert min(x) > 0
    r = len(X[0])
    F = (W*Q)[:r, :] * mp.diag([mp.sqrt(t/8) for t in x])
    for k in range(6):
        M = mp.mpf(8)**(2-k)*F*mp.diag([(8*t)**(k-1) for t in x])*F.T
        assert mp.norm(M-mp.matrix(np.asarray(X[k]).tolist())/scale) < mp.mpf("1e-32")


def installed():
    entries = json.loads((HERE/"certs.json").read_text())
    err = 0
    keys = set()
    for v in entries:
        verify(v)
        label, r, M, X, hi = v[:5]
        k = tuple(label)
        assert k not in keys
        keys.add(k)
        dim, raw = observed(*k)
        assert dim == r
        for (i, j, T), (a, b, S) in zip(M, raw, strict=True):
            assert (i, j) == (a, b)
            err = max(err, np.max(abs(np.array(T)/SCALE-S)))
        reconstruct(X, SCALE)
    assert err < 3e-11
    print(len(keys), "exact intervals checked, converted back to oscillator coordinates")
    print("maximum absolute input difference %.3g" % err)


def generated():
    rng = np.random.default_rng(8184)
    for r in (2, 4):
        v = np.linspace(.06, .24, 6*r)
        F = rng.standard_normal((r, len(v)))*.06
        X = [8.**(2-k)*(F*v**(1-k))@F.T for k in range(6)]
        X = [0.5*(m+m.T) for m in X]
        reconstruct(X)
        raw = [(k, 0, X[k]) for k in [0, 1, 3, 4, 5]]
        assert abs(solve(r, raw)[0]) < 1e-6
        c = np.array([[1., -.4], [.3, .9]])
        B = np.kron(np.eye(r//2), c)
        for scale in (.15, 7.):
            data = [(k, i, A*(scale if k == 1 else 1.)) for k, i, A in raw]
            transform = [(k, i, B@A@B.T) for k, i, A in data]
            a, b = [solve(r, rows)[0] for rows in (data, transform)]
            assert a > .1 and abs(a-b) < 1e-5
    print("synthetic realization, inconsistency and basis changes checked")


if __name__ == "__main__":
    mp.mp.dps = 85
    installed()
    generated()
