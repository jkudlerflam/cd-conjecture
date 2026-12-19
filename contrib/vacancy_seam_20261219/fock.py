"""Finite exterior-algebra tests of the charge insertion identities."""
from itertools import combinations
import numpy as np


def subsets(n):
    return [a for k in range(n+1) for a in combinations(range(n), k)]


def create(n):
    basis = subsets(n)
    idx = {a: i for i, a in enumerate(basis)}
    out = np.zeros((n, len(basis), len(basis)))
    for i in range(n):
        for j, a in enumerate(basis):
            if i not in a:
                b = tuple(sorted(a+(i,)))
                out[i, idx[b], j] = (-1)**b.index(i)
    return out


def exterior(v):
    m, n = v.shape
    return np.array([[np.linalg.det(v[np.ix_(i, j)]) if len(i) == len(j) else 0.
                      for j in subsets(n)] for i in subsets(m)])


def lift(h, c):
    return sum(h[i, j]*c[i] @ c[j].T for i in range(len(c)) for j in range(len(c)))


def check():
    n, m = 4, 6
    a, b = create(n), create(m)
    parity = np.array([(-1.)**len(t) for t in subsets(n)])
    for x in range(n+1):
        v = np.zeros((m, n))
        for j in range(n):
            v[j if j < x else j+2, j] = 1 if j < x else -1
        image = (b[x] @ exterior(v))*parity
        for j, cols in enumerate(subsets(n)):
            target = tuple(sorted([x]+[i if i < x else i+2 for i in cols]))
            assert image[subsets(m).index(target), j] == 1
    print("80 bare ordered insertions exact")
    rng = np.random.default_rng(421)
    for repeat in range(8):
        def mat(k):
            return rng.normal(size=(k, k))+1j*rng.normal(size=(k, k))

        h0 = np.zeros((n, n), dtype=complex)
        h1 = np.zeros((m, m), dtype=complex)
        w = h1.copy()
        for t in range(2):
            for h, size in ((h0, 2), (h1, 3)):
                z = mat(size)
                h[t*size:(t+1)*size, t*size:(t+1)*size] = (2*t-1)*(z @ z.conj().T)
            w[3*t:3*t+3, 3*t:3*t+3] = np.linalg.qr(mat(3))[0]
        v = w[:, [0, 1, 3, 4]]
        j = (sum(x*c for x, c in zip(w[:, 2], b)) @ exterior(v))*parity
        d = h1 @ v-v @ h0
        scalar = np.trace((v.conj().T @ d)[:2, :2])+w[:, 2].conj() @ h1 @ w[:, 2]
        lhs = lift(h1, b) @ j-j @ lift(h0, a)-scalar*j
        rhs = -sum(d[k, l].conj()*b[k].T @ j @ a[l] for k in range(3) for l in range(2))
        rhs += sum(d[k, l]*b[k] @ j @ a[l].T for k in range(3, m) for l in range(2, n))
        assert np.max(abs(lhs-rhs)) < 1e-12
    print("8 complex two-band kinetic identities agree to 1e-12")
    r = np.array([[0, -1], [1, 0]])
    assert np.linalg.det(r) == 1 and exterior(r)[-1, -1] == 1
    print("filled two-column displacement phase +1")


if __name__ == "__main__":
    check()
