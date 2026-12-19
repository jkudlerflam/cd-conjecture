"""Class-symmetric contraction from normalized occupation amplitudes."""
from itertools import combinations, product
from math import sqrt, prod

import numpy as np


def matrix(sizes, alpha):
    m = len(sizes)
    d = -np.exp((2j*np.pi/m)*np.arange(m))
    columns = list(product(*(range(n+1) for n in sizes)))
    def weights(s):
        return 1/sqrt(1+sum(sizes)*abs(alpha)**2+sum(s))
    gram = np.zeros((len(columns), len(columns)), complex)
    for i, j in combinations(range(m), 2):
        count = [n-int(a in (i, j)) for a, n in enumerate(sizes)]
        keys = list(product(*(range(n+1) for n in count)))
        assert len(keys) == prod(n+1 for n in count)
        index = {s: t for t, s in enumerate(keys)}
        D = np.zeros((len(keys), len(columns)), complex)
        for t, s in enumerate(columns):
            for p, q, f in ((1, 1, d[i]-d[j]), (1, 0, -alpha), (0, 1, alpha)):
                a = s[i] if p else sizes[i]-s[i]
                b = s[j] if q else sizes[j]-s[j]
                if a*b:
                    z = list(s)
                    z[i] -= p
                    z[j] -= q
                    D[index[tuple(z)], t] += weights(z)*sqrt(a*b)*f
        gram += D.conj().T @ D
    return gram


if __name__ == '__main__':
    for sizes in [(5, 5, 4), (4, 3, 3, 3), (3, 2, 2, 2, 2), (2, 2, 2, 2, 2, 1)]:
        results = []
        for r in [0., .01, .1, .5, 1.]:
            e = np.linalg.eigvalsh(matrix(sizes, r*(.6+.8j)))
            k = 1+sum(sizes)
            assert np.max(abs(e[:k])) < 1e-10
            results.append(e[k])
        assert min(results) > .001
        print(sizes, 'weighted gaps', ' '.join(f'{x:.5f}' for x in results))
