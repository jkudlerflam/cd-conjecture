"""Direct state-vector check in both parities, using the full open Hamiltonian."""
from itertools import product
import numpy as np

from scan import Z, MAT, scan


def dense(m):
    def coefficient(word):
        x, p = np.ones(1), 0
        for i, b in enumerate(word):
            block = m.A[i].get((p, b))
            if block is None:
                return 0.
            x = x @ block
            p ^= b
        return x[0]
    return np.array([coefficient(w) for w in product(range(2), repeat=m.L)])


def test(P):
    L = 12
    m = Z.MPS.random(L, P, 17, np.random.default_rng(532+P))
    m.schmidt_form()
    psi = dense(m)
    anchors = [2, 3, 4]
    means, c, err = scan(m, anchors, False)

    def pauli(x, j, w):
        z = x.reshape((2,)*L)
        for k, p in enumerate(w):
            z = np.moveaxis(np.tensordot(MAT[p], z, axes=(1, j+k)), 0, j+k)
        return z.ravel()

    def bond(x, i):
        return (19/32*pauli(x, i, 'XY') + 13/32*pauli(x, i, 'YX') + pauli(x, i, 'ZZ')
                - 1.783/2*(pauli(x, i, 'Z') + pauli(x, i+1, 'Z')))

    def ham(x):
        return (sum(bond(x, i) for i in range(L-1))
                - 1.783/2*(pauli(x, 0, 'Z') + pauli(x, L-1, 'Z')))

    def obs(x, j):
        return [-pauli(x, j, 'Z')/2,
                sum(pauli(x, k, 'XY')-pauli(x, k, 'YX') for k in [j-1, j])/4,
                sum(pauli(x, k, 'XX')+pauli(x, k, 'YY') for k in [j-1, j])/4,
                (pauli(x, j-1, 'XIY') - pauli(x, j-1, 'YIX'))/2]

    hp = ham(psi)
    rows = {}
    for j in range(2, L-2):
        a = obs(psi, j)
        d = [1j*(ham(x)-y) for x, y in zip(a, obs(hp, j))]
        e = (bond(psi, j-1)+bond(psi, j))/2
        current = 1j*(bond(bond(psi, j), j-1)-bond(bond(psi, j-1), j))
        z = np.stack(a+d+[e, current])
        mu = z @ psi.conj()
        err = max(err, max(abs(mu-means[j])))
        rows[j] = z-np.outer(mu, psi)
        for k, i in enumerate(anchors):
            if j-i >= 5:
                err = max(err, np.max(abs(rows[i].conj() @ rows[j].T - c[k, j])))
    assert err < 2e-12
    print(f"parity {P} maximum absolute error {err:.4g}")


if __name__ == '__main__':
    test(0)
    test(1)
