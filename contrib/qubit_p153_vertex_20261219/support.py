"""One reflected pair on four probes, global lower and upper support witnesses."""
from itertools import combinations
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize_scalar
from flint import arb, arb_mat, ctx

from folded import normalize, transform
from reference import BRANCHES, archived

ctx.prec = 192


def proposal(M):
    M = M/np.linalg.norm(M)
    Mt = M.transpose(0, 2, 1)
    def phi(x):
        return np.sum(M@x@Mt+Mt@x@M, axis=0)/2
    def top(a):
        vec = np.linalg.eigh(a)[1][:, 2:]
        return vec, vec@vec.T
    ident = np.eye(4)
    V, P = top(phi(ident))
    for _ in range(512):
        V, Q = top(phi(P))
        err = np.linalg.norm(P-Q)
        P = Q
        if err < 2.e-14:
            break
    A = phi(P)
    basis = list(np.diag(q) for q in null_space(np.ones((1, 4))).T)
    for i, j in combinations(range(4), 2):
        w = np.zeros((4, 4))
        w[i, j] = w[j, i] = 1/np.sqrt(2)
        basis.append(w)
    values = np.array([phi(q) for q in basis])
    cols = np.array(basis)
    def quality(t):
        w = P@A@P-(ident-P)@A@(ident-P)-t*(2*P-ident)
        form = np.einsum("ijk,ljk->il", w@cols+cols@w-values, cols)
        return -np.linalg.eigvalsh(form)[0]
    res = minimize_scalar(quality, bounds=(-1, 1), method="bounded")
    return np.rint(10**14*V).astype(np.int64).tolist(), round(1.e8*res.x)


def dot(X, Y):
    return sum(X[i, j]*Y[i, j] for i, j in np.ndindex(4, 4))


def ball_gram(W):
    # A common rescaling of all inputs cancels.
    mats = [arb_mat(z) for z in W.tolist()]
    terms = [(z, z.transpose()) for z in mats]
    total = sum(dot(z, z) for z in mats)
    def phi(p):
        return sum((z*p*t+t*p*z for z, t in terms), arb_mat(4, 4)) * (1/(2*total))
    return phi


def bounds(M, vectors, shift):
    # The distance to a fixed union of linear subspaces is 1-Lipschitz.
    W = np.rint(10**13*M).astype(np.int64)
    change = np.max(abs(W/10**13-M))
    assert change < 5.1e-14 and 1.72 < np.linalg.norm(M) < 1.74
    # At most 1008 entries, each changed by < 5.1e-14.
    # Reserve 5e-12 in the *relative distance* for this and normalization.
    margin = arb("5e-12")
    return gram_bounds(ball_gram(W), vectors, shift, margin)


def gram_bounds(phi, vectors, shift, margin=arb(0)):
    I = arb_mat(np.eye(4, dtype=int).tolist())
    V = arb_mat(vectors)
    P = V*(V.transpose()*V).inv()*V.transpose()
    L = I-P
    A = phi(P)
    t = arb(shift)/10**8
    R = P*A*L+L*A*P
    X = P*A*P-L*A*L-(P-L)*t
    cost = 1-dot(A, P)
    base = []
    for i in range(3):
        q = arb_mat(4, 4)
        q[i, i], q[3, 3] = 1, -1
        base.append(q)
    for i, j in combinations(range(4), 2):
        q = arb_mat(4, 4)
        q[i, j], q[j, i] = 1, 1
        base.append(q)
    images = [X*u+u*X-phi(u) for u in base]
    for exponent in (2, 4, 6, 8, 10):
        gap = arb(1)/10**exponent
        cols = [a-b*gap for a, b in zip(images, base)]
        coeff = [[dot(u, v) for v in cols] for u in base]
        if all(arb_mat([r[:j] for r in coeff[:j]]).det() > 0 for j in range(1, 10)):
            low = cost-dot(R, R)/gap
            if low > 0:
                return low.sqrt()-margin, cost.sqrt()+margin, exponent
    return arb(0), cost.sqrt()+margin, -1


def print_bound(M, name):
    lo, hi, exponent = bounds(M, *proposal(M))
    rate = 10**8
    a = int(float(lo)*rate)-1
    b = int(float(hi)*rate)+1
    assert lo > arb(a)/rate and hi < arb(b)/rate
    print(name, f"{max(0,a)/rate:.8f} {b/rate:.8f}", "gap exponent", exponent)


def summary(rows):
    for subset in ("all", "inner", "central"):
        for metric in ("raw", "unit"):
            M = transform(rows, normalize(rows, subset, metric), subset)
            print_bound(M, f"{subset} {metric}")


if __name__ == "__main__":
    for label in BRANCHES:
        print(label)
        summary(archived(label)[1])
