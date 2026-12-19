"""Direct cell spectra and exact length comparisons for the four-state selector."""
from fractions import Fraction as Q
from itertools import combinations, product

import numpy as np

W, C = 2, 3


def chemical(n, a=7):
    m = n + 1
    return Q(4, 3) - Q(a * (m + 1), 9**m)


def bond(n, a=7):
    h = np.zeros((4, 4, 4, 4))
    u = float(chemical(n, a))
    for i, j in product(range(4), repeat=2):
        h[i, j, i, j] = ((i == C) + (j == C) - 3 * (i == W and j == C)
                         + 0.5 * u * ((i == W) + (j == W)))
    for b in (0, 1):
        h[b, C, C, b] = h[C, b, b, C] = -1
    return h.reshape(16, 16)


def cell_matrix(l, n=2):
    """Two half-walls and l intervening sites, subtract chemical term."""
    h = bond(n)
    mu = float(chemical(n))
    words = [(W,) + word + (W,) for word in product((0, 1, C), repeat=l)]
    index = {word: j for j, word in enumerate(words)}
    result = -mu * np.eye(len(words))
    for j, word in enumerate(words):
        for i in range(l+1):
            col = word[i] * 4 + word[i+1]
            for row in np.flatnonzero(h[:, col]):
                y = word[:i] + divmod(row, 4) + word[i+2:]
                result[index[y], j] += h[row, col]
    return words, result


def spectral_tests():
    worst = 0.
    total = 0
    for l in range(1, 7):
        words, h = cell_matrix(l)
        single = 2*np.eye(l) - np.eye(l, k=1) - np.eye(l, k=-1)
        single[0, 0] -= 3
        e = np.linalg.eigvalsh(single)
        assert np.sum(e < 0) == 1
        for k in range(l + 1):
            target = np.sort([sum(sub) for sub in combinations(e, k)])
            for tape in product((0, 1), repeat=l-k):
                inds = [j for j, word in enumerate(words)
                        if tuple(x for x in word if x < W) == tape]
                assert len(inds) == len(target)
                assert np.count_nonzero(h[inds]) == np.count_nonzero(h[np.ix_(inds, inds)])
                actual = np.linalg.eigvalsh(h[np.ix_(inds, inds)])
                worst = max(worst, max(abs(actual - target)))
                total += len(inds)
    assert worst < 1e-12
    print(f"literal orbitals and all payloads: {total} levels, max error {worst:.3g}")


def bounds(l):
    if l == 0:
        return Q(0), Q(0)
    d = Q(8, 3*(9**l - 1))
    return Q(4, 3) - d, Q(4, 3) - Q(3, 4)*d


def selector_tests():
    count = 0
    for n in range(1, 129):
        m = n + 1
        gap = Q(1, 9**m)
        for a in (5, 9):
            u = chemical(n, a)
            assert 1 <= u < Q(4, 3)
            slope = (bounds(m)[0] - u) / (m+1)
            assert slope >= 4 * gap
            for l in range(257):
                if l == m:
                    continue
                assert u - bounds(l)[1] + slope * (l+1) >= abs(l-m) * gap
                count += 1
    print(f"rational selector comparisons: {count}")
    for n in (1, 2, 4, 8):
        print(f"n={n} mu={chemical(n)} price>={Q(1,9**(n+1))}")


if __name__ == "__main__":
    spectral_tests()
    selector_tests()
