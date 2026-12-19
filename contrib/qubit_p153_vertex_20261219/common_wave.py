"""Sharp simultaneous first-derivative errors for a single speed magnitude."""
from functools import lru_cache
from flint import arb, arb_mat, ctx
import numpy as np
from wave import dataset
from wave_bounds import mat, norm

# Speed and relative weight are proposal parameters only.
TESTS = {"even128": (.29869758293223553, 5.2176512607, 247732),
         "even256": (.286369663131242, 5.12483084, 293892),
         "odd256": (.28398538612901725, 4.83446265, 304124)}


def witness(A, B, v, w):
    P, Q = B+v*A, B-v*A
    c = (w-1)/(w+1)
    Y = Q
    def low(Z):
        L, s, R = np.linalg.svd(Z, full_matrices=False)
        return L[:, :2]*s[:2], R[:2]
    for _ in range(80):
        l, r = low(P+c*(Y-Q))
        X = l@r
        h, k = low(Q+c*(X-P))
        Y = h@k
    assert not mat(np.vstack([r, k])).det().contains(0)
    X, Y = mat(l)*mat(r), mat(h)*mat(k)
    a, b = mat(A), mat(B)
    v, w = arb(v), arb(w)
    error = max((norm((X-Y)/(2*v)-a)/norm(a)).upper(),
                (norm((X+Y)/2-b)/norm(b)).upper())
    # Translate the two targets in opposite directions to supply the lower bound.
    K = (X-Y-a*(2*v))*((w-1)/2)
    return error, K


def eigen_lower(G):
    # Inertia from signs of leading principal minors of G - x I.
    basis = mat(np.eye(G.nrows()))
    hints = np.linalg.eigvalsh(np.array(G.tolist(), dtype=float))
    for j, z in enumerate(hints):
        x = arb(float(z))-arb('1e-13')
        rows = (G-basis*x).tolist()
        prev, count = 1, 0
        for k in range(1, G.nrows()+1):
            h = arb_mat([row[:k] for row in rows[:k]]).det()
            assert not h.contains(0)
            sign = 1 if h > 0 else -1
            count += int(sign != prev)
            prev = sign
        assert count <= j
        yield x.lower()


def cover(A, B, eps, end, start=0, K=None, w=1):
    # Require the dual gap to be positive over every subinterval.
    a, b = norm(A)**2, norm(B)**2
    weight = arb(w)
    const = arb(0) if K is None else 2*weight/(weight-1)*norm(K)**2
    if K is None:
        K = A*arb(0)
        assert w == 1
    def parts(s):
        H = B-K*s
        T = H.transpose()*A
        return H.transpose()*H, (T+T.transpose())*s
    base = [parts(s) for s in (1, -1)]
    Z = A.transpose()*A

    @lru_cache(maxsize=None)
    def gap(x):
        v = arb(x)
        bounds = [l for G, J in base for l in eigen_lower(G+J*v+Z*(v*v))]
        tail = sum(sorted(bounds)[:4])
        return tail-const-2*eps*eps*(b+weight*v*v*a)

    def go(u, z, depth):
        assert depth < 38
        if all(gap(t) > a*arb(z-u)**2/2 for t in (u, z)):
            return 1
        c = (u+z)/2
        return go(u, c, depth+1)+go(c, z, depth+1)
    return go(start, end, 0)


def joint(A, B, C, Q, R):
    v = (norm(Q)/norm(R)).sqrt()
    cosine = sum(a*b for a,b in zip(Q.entries(), R.entries()))/(norm(Q)*norm(R))
    threshold = ((1-cosine)/2).sqrt()
    S = mat([[0, 0, 15, -4], [0, 0, 10, -4],
             [5, -5, 0, 0], [0, 0, 0, 0]])/arb(5)
    # Inverse of [[3,-4/5],[2,-4/5]] in exact real arithmetic.
    S[3, 0], S[3, 1] = arb(5)/2, -arb(15)/4
    T = S*v
    I = mat(np.eye(4))
    assert all(x.contains(0) for x in (S*S-I).entries())
    h = (norm(A)/norm(B))**2
    X = (A+(B*T.transpose())*h)*(I+(T*T.transpose())*h).inv()
    Y = (R+Q/(v*v))/2
    errs = [norm(X-A)/norm(A), norm(X*T-B)/norm(B), norm(Y*T-C)/norm(C)]
    print("joint threshold", threshold.str(10), "other errors", *(e.str(6) for e in errs))
    assert all(u < threshold for u in errs)


def check(key):
    v, w, m = TESTS[key]
    width, (A, B, C, Q, R) = dataset(key)
    eps = arb(m)/10**7
    err, K = witness(A, B, v, w)
    print(key, "width", width, "feasible", err.str(12), flush=True)
    assert err < eps+arb("1e-7")
    A, B = mat(A), mat(B)
    joint(A, B, mat(C), mat(Q), mat(R))
    counts = [cover(A, B, eps, .1875), cover(A, B, eps, 1, .1875, K, w),
              cover(B, A, eps, 1)]
    print("excluded", m/10**7, "intervals", *counts, flush=True)


if __name__ == "__main__":
    ctx.prec = 192
    for key in TESTS:
        check(key)
