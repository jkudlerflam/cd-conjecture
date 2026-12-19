"""Audit four-state virtual relay and both terminal gauges."""
from itertools import product
from collections import defaultdict
import numpy as np
from scipy.linalg import expm

I, X, Y, Z = np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
V = np.array([[1, 1], [1j, -1j]]) / np.sqrt(2)
G = np.kron(V, I) @ np.eye(4)[[0, 1, 3, 2]]
C, W = 2, 3


def change(word, j, *entries):
    out = list(word)
    for d, b in enumerate(entries):
        out[(j + d) % len(word)] = b
    return tuple(out)


def virtual(word):
    """B from the zero-W space to the one-W space."""
    for j, a in enumerate(word):
        if a != C:
            continue
        b = word[(j+1) % len(word)]
        if b == 1:
            for i in range(2):
                yield change(word, j, i, W), V[i, 1]
        if b < 2:
            yield change(word, j, W, 1-b), 1


def audit(length):
    words = tuple(product(range(3), repeat=length))
    neighbors = defaultdict(list)
    error = 0
    for w in words:
        for v, a in virtual(w):
            neighbors[v].append((w, a.conjugate()))
    for w in words:
        diff = defaultdict(complex)
        for v, a in virtual(w):
            for u, b in neighbors[v]:
                diff[u] -= a*b
        for j in range(length):
            a, b, c = [w[(j+d) % length] for d in range(3)]
            if a == C:
                diff[w] += int(b < 2) + int(b == 1)
                if b == 1 and c < 2:
                    for i in range(2):
                        diff[change(w, j, i, C, 1-c)] += V[i, 1]
            if a < 2 and b == C and c < 2:
                diff[change(w, j, C, 1, 1-c)] += V[a, 1].conjugate()
        error = max(error, max(map(abs, diff.values()), default=0))
    assert error < 1e-12
    print("ring", length, "columns", len(words), "virtual error < 1e-12")


def embed(a, j, n, width=1):
    return np.kron(np.kron(np.eye(2**j), a), np.eye(2**(n+1-j-width)))


def path(n, reverse):
    d = 2**(n+1)
    unit = np.eye(d)
    K = 3.2*np.eye(d*(n+1), dtype=complex)
    gauge = unit
    gammas = []
    order = list(range(n+1))[::(-1 if reverse else 1)]
    for r, j in enumerate(order):
        if r:
            i = min(j, order[r-1])
            hop = embed(G, i, n, 2)
            if reverse:
                hop = hop.conj().T
            gauge = hop @ gauge
            K[r*d:(r+1)*d, (r-1)*d:r*d] = -hop
            K[(r-1)*d:r*d, r*d:(r+1)*d] = -hop.conj().T
        obs = embed(Y, j, n)
        K[r*d:(r+1)*d, r*d:(r+1)*d] += 0.71*obs
        if not reverse or not r:
            gamma = obs.copy()
            for i in range(j if not reverse else 0):
                gamma = gamma @ embed(Z, i, n)
        else:
            gamma = embed(X, j, n) @ embed(X, n, n)
            for i in range(j+1, n):
                gamma = gamma @ embed(Z, i, n)
        assert np.max(abs(gauge.conj().T @ obs @ gauge - gamma)) < 1e-12
        for other in gammas:
            assert np.max(abs(gamma @ other + other @ gamma)) < 1e-12
        gammas.append(gamma)
    H = expm(-1.17*K)[:d, :d]
    basis = np.stack([unit] + gammas)
    coef = np.einsum('aij,ij->a', basis.conj(), H)/d
    assert np.max(abs(coef.imag)) < 1e-12
    assert np.max(abs(np.einsum('a,aij->ij', coef, basis)-H)) < 1e-12
    return coef.real


if __name__ == '__main__':
    for length in range(4, 8):
        audit(length)
    for n in range(1, 6):
        f, g = path(n, False), path(n, True)
        assert np.max(abs(f-g)) < 1e-12 and np.max(f[1:]) < 0
        print("n", n, "both gauges and heat agree to 1e-12, last coefficient %.7g" % f[-1])
