"""Full Pauli-outcome sum and pair contractions on a small random state."""
from itertools import combinations, product

import numpy as np

pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
vecs = np.linalg.eigh(pauli)[1]


def main():
    rng = np.random.default_rng(711)
    for k in (1, 2, 3, 4):
        v = rng.normal(size=(2**k, 2)) + 1j*rng.normal(size=(2**k, 2))
        v /= np.linalg.norm(v)
        dot = np.zeros((k+1, k+1))
        tensor = v.reshape((2,)*(k+1))
        for i, j in combinations(range(k+1), 2):
            dot[i, j] = 2*np.vdot(tensor, tensor.swapaxes(i, j)).real-1
        total = np.zeros(4)
        for outcome in product(range(6), repeat=k):
            bra, r = np.array([1.]), np.zeros(3)
            for label in outcome:
                i, a = divmod(label, 2)
                bra = np.kron(bra, vecs[i, :, a].conj()/np.sqrt(3))
                r[i] += 3*(2*a-1)/k
            y = bra @ v
            p = np.vdot(y, y).real
            s = np.array([np.vdot(y, Q@y).real for Q in pauli])/p
            z = r/np.linalg.norm(r) if np.linalg.norm(r) else np.array([0., 0., 1.])
            err = (1-z@s)/2
            assert err <= 1+r@r-2*r@s+1e-12
            total += p*np.array([1, r@r, r@s, err])
        want = [1, 9/k+2*dot[:k, :k].sum()/k**2, dot[:, k].sum()/k]
        assert np.max(abs(total[:3]-want)) < 1e-11
        print('reference sites', k, 'outcomes', 6**k,
              'max moment error', f'{np.max(abs(total[:3]-want)):.2g}')
    for _ in range(20):
        a, b = np.exp(1j*rng.uniform(0., 2*np.pi, 2))
        X, Y = [np.array([[1, z], [0, 1]]) for z in (a, b)]
        got = np.array([0, -1, 1, 0]) @ np.kron(np.linalg.inv(X), np.linalg.inv(Y))
        np.testing.assert_allclose(got, [0, -1, 1, a-b], atol=1e-12)


if __name__ == '__main__':
    main()
