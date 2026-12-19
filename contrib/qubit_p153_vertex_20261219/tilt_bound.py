"""Check continuum speed-ratio exclusions including unequal propagation speeds."""
import numpy as np
from flint import arb, arb_mat
from band import pd
from cheb import controls, N
from reciprocal import as_ball, data, exact, mid, sq
from tilt import prepare, project
from reference import archived, BRANCHES


def elevation(X, end=1):
    # Multiply the Bernstein polynomial by the linear function
    # going from 1 to end and represent it at one degree higher.
    A = np.zeros((X.shape[0], N+1, *X.shape[2:]), dtype=object)
    for i in range(N):
        A[:, i] += X[:, i]*(arb(N-i)/N)
        A[:, i+1] += X[:, i]*(end*(arb(i+1)/N))
    return A.reshape(-1, *X.shape[2:])


def check_ops(X, R):
    values = arb_mat(X.transpose(0, 2, 1).reshape(-1, len(R)).tolist())
    mult = values*arb_mat(R.reshape(len(R), 16).tolist())
    U, W, p, q = np.array(mult.tolist(), dtype=object).reshape(-1, 4, 4, 4).transpose(1, 0, 2, 3)
    Q = np.block([[U, p], [q, W]])
    return (Q+Q.transpose(0, 2, 1))/2


def float_ops(X, R):
    U, W, p, q = (X.transpose(0, 2, 1)@R.reshape(len(R), 16)).reshape(
        -1, 4, 4, 4).transpose(1, 0, 2, 3)
    Q = np.block([[U, p], [q, W]])
    return (Q+Q.transpose(0, 2, 1))/2


class Tilt:
    def __init__(self, L, rows, ratio, average=True, metric="raw", channels=3):
        assert channels in (2, 3)
        self.channels = channels
        r = arb(str(ratio))
        self.r = r
        self.T = (r-1)/(r+1)
        assert 1 < r <= 3
        self.task = prepare(L, rows, average, metric)
        obs, rays = data(L, rows, "all", metric, average)
        self.y = np.concatenate(obs[:2])
        scale = rays[1][0, 0]/exact(L, average)[1][0, 0]
        d = controls(L, average, self.T)
        self.lo = elevation(d[:, :, :9], 1-self.T)
        self.hi = elevation(d[:, :, :9], 1+self.T)
        self.H = elevation(d[:, :, 9:])*scale
        self.I = np.broadcast_to(np.eye(4), self.y.shape).copy()
        self.lo0, self.hi0, self.H0 = map(mid, [self.lo, self.hi, self.H])

    def proposal(self, a, b, samples):
        x = float(a)
        y = None if b is None else float(b)
        _, z = project(self.task, x, y, float(self.T), samples)
        d = np.concatenate([self.lo0, x*self.H0], axis=1)
        if b is None:
            e = np.concatenate([0*self.hi0, self.H0], axis=1)
        else:
            e = np.concatenate([self.hi0, y*self.H0], axis=1)
        D = np.concatenate([d, e])
        S = float_ops(D, self.I)
        Q = float_ops(D, z)
        A = np.linalg.inv(np.linalg.cholesky(S))
        slack = np.linalg.eigvalsh(A@Q@A.transpose(0, 2, 1))[:, -1].max()
        return z-(max(0, slack)+1.e-10)*self.I

    def verify(self, a, b, eps):
        for count in (1, 2):
            Z = self.proposal(a, b, count)
            if np.sum(mid(self.y)*Z) <= float(eps)*np.sqrt(self.channels*sq(Z)):
                continue
            R = as_ball(Z)
            dot = (R*self.y).sum()
            if not dot > eps*(self.channels*sq(R)).sqrt():
                continue
            P = check_ops(self.H, R[9:])
            D = check_ops(self.lo, R[:9])+P*a
            E = P if b is None else check_ops(self.hi, R[:9])+P*b
            if all(pd(-q) for q in np.concatenate((D, E))):
                return True
        return False

    def cover(self, eps, high, depth=16):
        eps = arb(str(eps))
        top = arb(str(high))
        assert self.verify(top, None, eps)
        def visit(a, b, n):
            if self.verify(a, self.r*b, eps):
                return 1, n
            assert n < depth, (a, b, eps)
            m = (a+b)/2
            L = visit(a, m, n+1)
            R = visit(m, b, n+1)
            return L[0]+R[0], max(L[1], R[1])
        return visit(arb(0), top, 0)


if __name__ == "__main__":
    for branch in BRANCHES:
        for r, eps in ((2, .1), (3, .05)):
            q = Tilt(*archived(branch), r, average=False)
            print(branch, "ratio", r, "budget", eps,
                  "pieces depth", *q.cover(eps, .25), flush=True)
