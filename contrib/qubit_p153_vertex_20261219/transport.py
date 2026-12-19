"""Enclose the global minimax transport error by a shifted rank certificate."""
from pathlib import Path
import json

from flint import arb, arb_mat, ctx
import numpy as np

from wave import dataset
from wave_bounds import mat, norm
from common_wave import eigen_lower


THRESHOLDS = {"even128": 1046635, "even256": 911157, "odd256": 911260,
              "even256+odd256": 1238175}


def load(key):
    return json.loads(Path("transport.json").read_text())[key]


def reciprocal(T):
    S = np.diag([1., 1., -1., -1.])
    T = np.asarray(T)
    return (T-S@T@S)/2


def speeds(T):
    assert all(T[i,j].is_zero() for i in range(4) for j in range(4) if i//2 == j//2)
    H = arb_mat([r[:2] for r in (T*T).tolist()[:2]])
    tr = H[0,0]+H[1,1]
    disc = tr**2 - 4*H.det()
    assert disc > 0 and tr > 0 and H.det() > 0
    return [((tr+s*disc.sqrt())/2).sqrt() for s in (-1, 1)]


def rows(key, rank=2):
    A, B, P, Q, R = dataset(key, rank)[1]
    return list(map(mat, [A, B, R, P, Q]))


def project(Z, T, weights):
    """Normal equations with strictly positive weights for each data set."""
    I = mat(np.eye(4))
    c = [w/norm(z)**2 for w, z in zip(weights, Z)]
    def ls(offset, powers):
        rhs, gram = 0*Z[0], 0*I
        for i, p in enumerate(powers, offset):
            rhs += Z[i]*p.transpose()*c[i]
            gram += p*p.transpose()*c[i]
        return rhs*gram.inv()
    U, V = ls(0, [I, T]), ls(2, [I, T, T*T])
    return [U, U*T, V, V*T, V*T*T], c


def blockrows(A, B):
    return [a+b for a, b in zip(A.tolist(), B.tolist())]


def bound(data, T, weights, r, q):
    """Return the squared lower bound, singular Gram and rank-lift weights."""
    r, q = arb(r), arb(q)
    shift, factors = [], []
    total = sum(arb(w) for row in weights for w in row)
    const = arb(0)
    assert len(data) == len(weights)
    for Z, w in zip(data, weights):
        assert len(w) == 5 and min(w) > 0
        F, c = project(Z, T, [arb(x)/total for x in w])
        G = [(f-z)*u for f,z,u in zip(F,Z,c)]
        const += sum(norm(f-z)**2*u for f,z,u in zip(F,Z,c))
        a,b,d = [min(x.lower(), y.lower())*arb("0.999999") for x,y in (
            (c[0], c[1]/r**2), (c[2], q*c[3]/r**2), ((1-q)*c[3], c[4]/r**2))]
        assert min(a,b,d) > 0 and a < c[0] and a*r**2 < c[1]
        assert b < c[2] and b*r**2+d < c[3] and d*r**2 < c[4]
        factors.append((a,b,d))
        K = G[4]*T.transpose()
        for i, h, l, m in [(0,a,G[0],G[1]), (2,b,G[2],G[3]+K), (3,d,-K,G[4])]:
            N1, N2 = l/h.sqrt(), m/(h.sqrt()*r)
            const -= norm(N1)**2+norm(N2)**2
            shift.extend(blockrows(F[i]*h.sqrt()-N1, F[i+1]*(r*h.sqrt())-N2))
    Y = arb_mat(shift)
    gram = Y.transpose()*Y
    return const, gram, factors


def check(key):
    sol = load(key)
    data = [rows(k) for k in key.split("+")]
    T = mat(reciprocal(sol['T']))
    print(key, "witness speeds", *(x.str(10) for x in speeds(T)))
    errs = []
    for z, w in zip(data, sol['weights']):
        F, _ = project(z, T, list(map(arb, w)))
        e = [norm(x-y)/norm(y) for x,y in zip(F,z)]
        print("residuals", *(x.str(10) for x in e))
        errs.extend(e)
    upper = max(e.upper() for e in errs)
    r, q = (2.554288726872896, .47881) if key == "even128" else (4, .6)
    M = mat(sol.get("lower", sol["T"]))
    w = sol.get("lower_weights", sol["weights"])
    cost, gram, _ = bound(data, M, w, r, q)
    lower = (cost+sum(list(eigen_lower(gram))[:4])).sqrt()
    print("bounds", lower.str(12), upper.str(12))
    t = arb(THRESHOLDS[key])
    assert lower > t/10**8 and upper < (t+1)/10**8


if __name__ == "__main__":
    ctx.prec = 192
    for state in THRESHOLDS:
        check(state)
