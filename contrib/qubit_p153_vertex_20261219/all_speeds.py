"""Bound the full nonreciprocal current cone via compactified velocity shapes."""
import argparse
from functools import lru_cache
import numpy as np
from flint import arb, arb_mat

from audit import archived
from band import solve, pd
from cheb import N, roots, ball_pair, conversion
from endpoints import block
from reciprocal import as_ball, data, mid, sq
from reference import archived as four, BRANCHES
from tilt_bound import check_ops, float_ops


@lru_cache(maxsize=3)
def curve(L, average):
    # z^2=1-t. Scale left branch in energy by 1/z, which preserves its
    # individual cone for real z>0. Extend through z=0 by continuity.
    pieces = []
    for i in range(3):
        values = []
        for x in roots():
            z = (i+x+arb(1)/2)/3
            D = ball_pair(L, 1-z*z, average)
            D[9:, 1] /= z*z
            D[9:, 2:] /= z
            values.append(D.ravel().tolist())
        C = conversion()*arb_mat(values)
        B = np.array(C.tolist(), dtype=object).reshape(N, 36, 4)
        B += arb(0, "1e-13")
        assert max(float(x.rad()) for x in B.flat) < 1.01e-13
        pieces.append(B)
    return np.concatenate(pieces)


@lru_cache(maxsize=48)
def split_mat(n, part):
    # Subinterval [part/n,(part+1)/n] in degree N-1 Bernstein form.
    from cheb import restrict
    return restrict(arb(part)/n, arb(part+1)/n)


def refine(X, n):
    if n == 1:
        return X
    result = []
    for f in X.reshape(-1, N, 64):
        M = arb_mat(f.tolist())
        for i in range(n):
            result.append((split_mat(n, i)*M).tolist())
    return np.asarray(result, dtype=object).reshape(-1, 8, 8)


@lru_cache(maxsize=4)
def weights(m):
    from math import comb
    x = np.linspace(0., 1., m+1)
    return np.stack([comb(N-1, i)*x**i*(1-x)**(N-1-i) for i in range(N)], axis=1)


def active_grid(X, y, m):
    # Constraint generation on a fine grid. All proposals are subsequently
    # checked by a primal witness and a dual test over the whole continuum.
    Y = mid(y)
    g = 256*m
    curves = mid(X).reshape(3, N, -1)
    tab = weights(g)@curves
    D = np.vstack([tab[0], tab[1, 1:], tab[2, 1:]]).reshape(-1, len(y), 4)
    I = np.broadcast_to(np.eye(4), Y.shape)
    inv = np.linalg.inv(np.linalg.cholesky(float_ops(D, I)))
    nodes = np.arange(0, 3*g+1, 256)
    for step in range(14):
        factors = solve(Y, list(D[nodes]))
        R = Y.copy()
        for A, B in zip(D[nodes], factors):
            R -= (A@block(B@B.T).reshape(4, 16)).reshape(Y.shape)
        test = inv@float_ops(D, R)@inv.transpose(0, 2, 1)
        excess = np.linalg.eigvalsh(test)[:, -1]
        new = np.flatnonzero((excess > 1.e-11) &
                             (excess >= np.r_[-np.inf, excess[:-1]]) &
                             (excess >= np.r_[excess[1:], -np.inf]))
        new = np.setdiff1d(new, nodes)
        if not len(new) or step == 13:
            break
        strength = np.array([np.linalg.norm(q)**2*np.linalg.norm(z)
                             for q, z in zip(factors, D[nodes])])
        keep = np.argsort(-strength)[:9]
        nodes = np.unique(np.r_[0, 3*g, nodes[keep], new[np.argsort(-excess[new])[:5]]])

    m = g
    from math import comb
    d = []
    for q in nodes:
        k = min(int(q)//m, 2)
        j = int(q)-m*k
        row = [arb(comb(N-1, i)*j**i*(m-j)**(N-1-i))/m**(N-1) for i in range(N)]
        M = arb_mat(X.reshape(3, N, -1)[k].tolist())
        d.append((arb_mat([row])*M).entries())
    return np.array(d, dtype=object).reshape(-1, len(y), 4), factors


def check(y, X, points, parts):
    docs, f = active_grid(X, y, points)
    E = y.copy()
    for D, F in zip(docs, f, strict=True):
        G = as_ball(F)
        E -= (D@block(G@G.T).reshape(4, 16)).reshape(-1, 4, 4)
    hi = sq(E).sqrt()

    R = as_ball(mid(E))
    I = as_ball(np.broadcast_to(np.eye(4), y.shape))
    Q = refine(check_ops(X, R), parts)
    S = refine(check_ops(X, I), parts)
    # The identity test list is strictly interior on both compactified curves.
    A = np.linalg.inv(np.linalg.cholesky(mid(S)))
    shift = max(0, np.linalg.eigvalsh(A@mid(Q)@A.transpose(0, 2, 1))[:, -1].max())
    delta = arb(float(shift+1.e-11))
    for _ in range(12):
        if all(pd(q) for q in delta*S-Q):
            break
        delta *= 2
    else:
        raise ArithmeticError("dual sign")
    dual = R-delta*I
    lo = (dual*y).sum()/sq(dual).sqrt()
    assert lo > 0
    return lo, hi


def bracket(lo, hi):
    n = 10**7
    a, b = int(float(lo)*n)-1, int(float(hi)*n)+1
    assert lo > arb(a)/n and hi < arb(b)/n
    return f"{a/n:.7f} {b/n:.7f}"


def report(L, rows, average, points=3, parts=2):
    X = curve(L, average)
    for metric in ("raw", "unit"):
        obs, _ = data(L, rows, metric=metric, average=average)
        bounds = []
        for key, y, D in zip(("C", "H"), obs[:2], (X[:, :9], X[:, 9:])):
            lo, hi = check(y, D, points, parts)
            if hi-lo > arb("1e-5"):
                a, b = check(y, D, points+2, parts+8)
                lo = a if a > lo else lo
                hi = b if b < hi else hi
            assert lo < hi
            print(metric, key, bracket(lo, hi), flush=True)
            bounds.append((lo, hi))
        F = obs[2].reshape(3, 3, 3, 4, 4)
        f2 = sq(F-F[::-1].transpose(0, 2, 1, 4, 3))/4
        CH = [sum(z*z for z in side) for side in zip(*bounds)]
        print(metric, "two", bracket(*[(u/2).sqrt() for u in CH]), flush=True)
        print(metric, "three", bracket(*[((u+f2)/3).sqrt() for u in CH]), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("data", nargs="+", choices=(*BRANCHES, "128", "256"))
    p.add_argument("--points", type=int, default=3)
    p.add_argument("--parts", type=int, default=2)
    opt = p.parse_args()
    for label in opt.data:
        print(label, "points", opt.points, "parts", opt.parts, flush=True)
        avg = label.isdigit()
        L, rows = archived(int(label)) if avg else four(label)
        report(L, rows, avg, opt.points, opt.parts)
