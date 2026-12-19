"""Bound the smallest worst relative channel error on one common support."""
import numpy as np
from scipy.optimize import minimize
from flint import arb, arb_mat
from support import proposal, ball_gram, gram_bounds, dot
from reciprocal import data, mid
from reference import archived, BRANCHES
from grass import sos_lower


def choose(groups):
    def gram(y):
        y = mid(y)
        z = np.einsum("aik,ajl->ijkl", y, y).reshape(16, 16)
        return (z+z.T)/2
    G = np.stack([gram(y) for y in groups])
    n = len(G)
    def cost(weights):
        H = (weights@G.reshape(n, -1)).reshape(16, 16)
        P = np.eye(4)
        for _ in range(256):
            V = np.linalg.eigh((H@P.ravel()).reshape(4, 4))[1][:, -2:]
            Y = V@V.T
            err = np.linalg.norm(P-Y)
            P = Y
            if err < 2.e-14:
                break
        errors = 1-P.ravel()@G@P.ravel()
        return -(weights@errors), -errors
    if n == 1:
        return np.array([1.])
    solution = minimize(cost, np.ones(n)/n, jac=True, bounds=[(0, 1)]*n,
                        constraints=[{"type": "eq", "fun": lambda w: w.sum()-1,
                                      "jac": lambda w: np.ones(n)}],
                        method="SLSQP", options={"ftol": 1.e-14})
    return solution.x


def interval(groups):
    grid = 10**9
    coeff = np.rint(choose(groups)*grid).astype(int).tolist()
    assert min(coeff) >= 0 and sum(coeff) > 0
    weights = [arb(k)/sum(coeff) for k in coeff]
    M = np.concatenate([mid(y)*np.sqrt(float(w)) for y, w in zip(groups, weights)])
    vectors, shift = proposal(M)
    terms = [ball_gram(y) for y in groups]
    def phi(p):
        return sum((g(p)*w for w, g in zip(weights, terms)), arb_mat(4, 4))
    direct, _, gap = gram_bounds(phi, vectors, shift)
    sos = sos_lower(phi)
    lo = direct if direct > sos else sos
    V = arb_mat(vectors)
    P = V*(V.transpose()*V).inv()*V.transpose()
    top = [(1-dot(g(P), P)).sqrt() for g in terms]
    grid = 10**7
    a = max(0, int(float(lo)*grid)-1)
    b = int(max(map(float, top))*grid)+1
    assert (a == 0 or lo > arb(a)/grid) and all(x < arb(b)/grid for x in top)
    assert sos < arb(b)/grid
    return a/grid, b/grid, gap, coeff, float(sos)


def summary(L, rows, average=True):
    for metric in ("raw", "unit"):
        obs, _ = data(L, rows, "all", metric, average)
        for key in ("C", "H", "F", "CH", "CF", "HF", "CHF"):
            groups = [obs["CHF".index(ch)] for ch in key]
            a, b, gap, w, sos = interval(groups)
            print(metric, key, f"{a:.7f} {b:.7f}", "gap", gap,
                  f"sos {sos:.9f}", "weights", *w, flush=True)


if __name__ == "__main__":
    for k in BRANCHES:
        print(k)
        summary(*archived(k), average=False)
