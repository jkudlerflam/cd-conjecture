"""Exact reciprocal identities on full-column supports, tested without fitting."""
import numpy as np
from numpy.linalg import norm


def power(M, exponent, r):
    e, V = np.linalg.eigh((M+M.T)/2)
    assert e[-r] > 0
    V = V[:, -r:]
    return (V*(e[-r:]**exponent))@V.T


def missing(U, W, T2, i, r):
    X = power(U, -.5, r)@T2@power(W, -.5, r)
    p = (1-2*i)/(2*(2-i))

    def infer(B, product):
        root = power(B, .5, r)
        return root@power(product, p, r)@root

    return infer(U, X@X.T), infer(W, X.T@X)


def test():
    rng = np.random.default_rng(1407)
    worst = 0.
    for r in range(1, 5):
        A = rng.normal(size=(4, r))
        B = rng.normal(size=(4, r))
        for v in (np.linspace(.053, .32, r), np.full(r, .2)):
            U = [(A*v**i)@A.T for i in range(2)]
            W = [(B*v**i)@B.T for i in range(2)]
            T = (A*v**2)@B.T
            for i in (0, 1):
                X, Y = missing(U[i], W[i], T, i, r)
                for output, target in ((X, U[1-i]), (Y, W[1-i])):
                    worst = max(worst, norm(output-target)/norm(target))
    assert worst < 1e-8
    print("ranks 1-4, distinct and repeated, worst relative error", f"{worst:.5g}")


if __name__ == "__main__":
    test()
