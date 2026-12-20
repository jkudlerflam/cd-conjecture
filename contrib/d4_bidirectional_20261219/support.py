"""Exact support test for the two wall contractions, in the original basis."""
from itertools import combinations, product
from collections import Counter
from flint import fmpq_mat

# Tuples of Gaussian integers. Only +, *, conjugation on small integers.
w = ((1, -1j), (1j, -1))
v = tuple((-b, -a) for a, b in w)
pairs = ((w, w), (w, v), (v, w))


def column(side, a, b, c, d):
    # Outgoing labels a,b and incoming c,d on either bond.
    if side == 'A':
        return tuple(o[i][c]*f[a][b].conjugate()*(j == d)
                     for o, f in pairs for i, j in product(range(2), repeat=2))
    return tuple((i == a)*o[c][d]*f[b][j].conjugate()
                 for o, f in pairs for i, j in product(range(2), repeat=2))


def realify(row):
    # Relax the real part of w -> v (0,1) and imaginary part of v -> w (0,1).
    a = [x.real for x in row] + [x.imag for x in row]
    assert all(int(x) == x and abs(x) <= 4 for x in a)
    return [int(x) for i, x in enumerate(a) if i not in (5, 21)]


def main():
    classes = {}
    for side in "AB":
        for p in product(range(2), repeat=4):
            name = side + "".join(map(str, p))
            col = column(side, *p)
            u = next(t for t in col if t)
            key = tuple(z*u.conjugate() for z in col)
            classes.setdefault(key, []).append(name)
    assert len(classes) == 16 and all(len(v) == 2 for v in classes.values())
    cols = [(realify(a), realify([1j*t for t in a])) for a in classes]
    T = realify([-4, 0, 0, 4j] + [0]*8)
    S = realify([0]*4 + [0, 0, -4j, 0] + [0, 0, 4, 0])
    ranks = Counter()
    for indices in combinations(range(len(cols)), 7):
        rows = [a for i in indices for a in cols[i]]
        r = fmpq_mat(rows).rank()
        r2 = fmpq_mat(rows+[T, S]).rank()
        ranks[r, r2] += 1
        assert r2 == r+2, indices
    print("7-pair supports, (rank, augmented rank)", sorted(ranks.items()))
    # Full unrelaxed targets, with the literal support in OFFPIN.md.
    for tau, amp in ((1, 0), (0, 1)):
        x = (1-1j)*tau
        a = [-x-1j*amp, x-amp, x-amp, x+1j*amp]
        b = [x-1j*amp, x+amp, x+amp, -x+1j*amp]
        terms = [(t, column('A', i, 0, j, 0)) for t, (i, j) in zip(a, product(range(2), repeat=2))]
        terms += [(t, column('B', 1, i, j, 0)) for t, (i, j) in zip(b, product(range(2), repeat=2))]
        out = [sum(t*c[k] for t, c in terms) for k in range(12)]
        assert out == [-4*tau, 0, 0, 4j*tau, 0, 0, -4j*amp, 0, 0, 0, 4*amp, 0]
    print("Original eight pairs attain both exact target maps.")


if __name__ == "__main__":
    main()
