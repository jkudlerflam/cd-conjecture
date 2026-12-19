"""Dense finite tests of the complete graph and the symmetric-centre estimate."""
from itertools import combinations

import numpy as np


def rows(z, edges):
    n = len(z)
    out = np.zeros((len(edges)*2**(n-2), 2**n), complex)
    k = 0
    for i, j in edges:
        p, q = 1 << i, 1 << j
        for s in range(2**n):
            if s & (p | q):
                continue
            out[k, s | p], out[k, s | q], out[k, s | p | q] = 1, -1, z[i]-z[j]
            k += 1
    assert k == len(out)
    return out


def symmetric(m):
    """One column per normalized Dicke vector on m qubits."""
    V = np.zeros((2**m, m+1))
    for i in range(2**m):
        V[i, i.bit_count()] = 1.
    return V/np.linalg.norm(V, axis=0)


def run():
    rng = np.random.default_rng(6091)
    error = 0.
    for n in range(4, 9):
        m = n-2
        angles = rng.uniform(0., 2*np.pi, n)
        z = 1.3*np.exp(1j*angles)
        edges = list(combinations(range(n), 2))
        mat = rows(z, edges)
        K = mat.conj().T @ mat
        e = np.linalg.eigvalsh(K)
        assert np.max(abs(e[:n+1])) < 1e-10 < e[n+1]
        # The finite-size remainder is the sum of disjoint positive products.
        W = (n-3)*(K@K)
        for i in range(n):
            y = rows(z, [(a, b) for a, b in edges if i not in (a, b)])
            H = y.conj().T @ y
            W -= H@H
        for i, j in edges:
            y = rows(z, [(i, j)])
            W += (2+abs(z[i]-z[j])**2)*(y.conj().T @ y)
        assert min(np.linalg.eigvalsh(W)) > -1e-10
        z[:m] = z[0]
        y = rows(z, [(i, j) for i, j in edges if i < m])
        P = np.kron(np.eye(2**(n-m)), symmetric(m))
        band = y @ P
        d = np.linalg.eigvalsh(band.conj().T @ band)
        gram = [np.array([[0, -1], [1, z[0]-z[j]]]) for j in range(m, n)]
        lower = (m-1)*min(np.linalg.svd(C, compute_uv=False)[-1]**2 for C in gram)
        error = max(error, np.max(abs(d[:n+1])))
        assert d[n+1] >= lower-1e-10
        print(f'L {n}, complete gap {e[n+1]:.6f}, symmetric gap {d[n+1]:.6f}, bound {lower:.6f}')
    print(f'maximum symmetric kernel residual {error:.3g}')


if __name__ == '__main__':
    run()
